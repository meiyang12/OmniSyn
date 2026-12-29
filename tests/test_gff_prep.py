"""Unit tests for GFF3 + FASTA preprocessing, isoform selection, strand/phase, and CDS audit."""

from __future__ import annotations

import json
from pathlib import Path

from omnisyn.io.fasta import read_fasta, reverse_complement, translate_cds
from omnisyn.io.gff_prep import load_bed, prep_genome


def test_canonical_isoform_selection_and_cds_audit(tmp_path: Path) -> None:
    gff = tmp_path / "test.gff3"
    pep = tmp_path / "test.pep.fa"
    cds = tmp_path / "test.cds.fa"

    # Gene 1 has 2 isoforms: tx1a is longer (30 aa) but has internal '*', tx1b is 25 aa intact -> must pick tx1b
    # Gene 2 uses NCBI-style protein_id=XP_002.1 and has CDS frame error (not divisible by 3)
    # Gene 3 has exact CDS-PEP match
    # Gene 4 is too short (<20 aa) and must be filtered out
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t100\t500\t.\t+\t.\tID=gene-G1",
                "chr1\tsrc\tmRNA\t100\t500\t.\t+\t.\tID=rna-T1a;Parent=gene-G1",
                "chr1\tsrc\tmRNA\t100\t480\t.\t+\t.\tID=rna-T1b;Parent=gene-G1",
                "chr1\tsrc\tgene\t1000\t1500\t.\t-\t.\tID=G2",
                "chr1\tsrc\tmRNA\t1000\t1500\t.\t-\t.\tID=T2;Parent=G2",
                "chr1\tsrc\tCDS\t1000\t1500\t.\t-\t0\tID=cds-T2;Parent=T2;protein_id=XP_002.1",
                "chr1\tsrc\tgene\t2000\t2600\t.\t+\t.\tID=G3",
                "chr1\tsrc\tmRNA\t2000\t2600\t.\t+\t.\tID=T3;Parent=G3",
                "chr2\tsrc\tgene\t100\t200\t.\t+\t.\tID=G4_short",
                "chr2\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=T4;Parent=G4_short",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    cds_t1b = "ATG" + "GCT" * 24 + "TAA"  # 25 aa: M + 24*A
    pep_t1b = translate_cds(cds_t1b)
    assert len(pep_t1b) == 25

    cds_t3 = "ATG" + "TTT" * 21 + "TGA"  # 22 aa: M + 21*F
    pep_t3 = translate_cds(cds_t3)

    pep.write_text(
        "\n".join(
            [
                f">T1a\n{'M' + 'A' * 14 + '*' + 'A' * 14}",
                f">T1b\n{pep_t1b}*",
                f">XP_002.1\n{'M' + 'G' * 23}",
                f">T3\n{pep_t3}",
                f">T4\n{'M' + 'A' * 10}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    cds.write_text(
        "\n".join(
            [
                f">T1b\n{cds_t1b}",
                f">XP_002.1\n{'ATG' + 'GGT' * 23 + 'A'}",  # len % 3 == 1 (frame mismatch)
                f">T3\n{cds_t3}",
                f">T4\n{'ATG' + 'GCT' * 10}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    outdir = tmp_path / "out"
    summary = prep_genome(gff, outdir, species="spTest", pep_path=pep, cds_path=cds, min_pep_len=20)

    assert summary.total_genes_in_gff == 4
    assert summary.retained_genes == 3
    assert summary.skipped_too_short == 1
    assert summary.cds_checked == 3
    assert summary.cds_exact_match == 2
    assert summary.cds_frame_mismatch == 1

    bed = load_bed(outdir / "genes.bed")
    assert list(bed["gene_id"]) == ["gene-G1", "G2", "G3"]
    assert list(bed["gene_idx_on_chr"]) == [0, 1, 2]
    assert list(bed["transcript_id"]) == ["rna-T1b", "T2", "T3"]

    rep_pep = read_fasta(outdir / "representative.pep.fa")
    assert rep_pep["gene-G1"] == pep_t1b
    assert "*" not in rep_pep["gene-G1"]
    assert (outdir / "prep_summary.json").exists()
    loaded = json.loads((outdir / "prep_summary.json").read_text(encoding="utf-8"))
    assert loaded["retained_genes"] == 3


def test_genome_extraction_minus_strand_and_nonzero_phase(tmp_path: Path) -> None:
    # Build synthetic genome with:
    # 1) Plus-strand 2-exon gene with phase=1 on first CDS exon
    # 2) Minus-strand 2-exon gene spliced in reverse coordinate order
    cds_plus = "ATG" + "GCT" * 20 + "TAA"  # M + 20*A
    # Add 1 extra leading base 'C' to test phase=1 trimming
    exon1_plus = "C" + cds_plus[:30]
    exon2_plus = cds_plus[30:]
    intron = "NNNNNNNNNN"

    cds_minus = "ATG" + "TTT" * 21 + "TAG"  # M + 21*F
    # Split cds_minus into first 33 bp (upstream on minus strand -> larger genomic coord) and remaining 36 bp
    m_part1 = cds_minus[:33]
    m_part2 = cds_minus[33:]
    # Genomic sequence for minus strand stores reverse complement: [rc(m_part2)] [intron] [rc(m_part1)]
    g_minus_exon_low = reverse_complement(m_part2)
    g_minus_exon_high = reverse_complement(m_part1)

    spacer = "A" * 20
    chr1_seq = (
        spacer
        + exon1_plus
        + intron
        + exon2_plus
        + spacer
        + g_minus_exon_low
        + intron
        + g_minus_exon_high
        + spacer
    )

    # Compute 1-based inclusive coordinates
    p_e1_start = len(spacer) + 1
    p_e1_end = p_e1_start + len(exon1_plus) - 1
    p_e2_start = p_e1_end + len(intron) + 1
    p_e2_end = p_e2_start + len(exon2_plus) - 1

    m_low_start = p_e2_end + len(spacer) + 1
    m_low_end = m_low_start + len(g_minus_exon_low) - 1
    m_high_start = m_low_end + len(intron) + 1
    m_high_end = m_high_start + len(g_minus_exon_high) - 1

    genome_fa = tmp_path / "genome.fa"
    genome_fa.write_text(f">chr1\n{chr1_seq}\n", encoding="utf-8")

    gff = tmp_path / "genome.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                f"chr1\tsrc\tgene\t{p_e1_start}\t{p_e2_end}\t.\t+\t.\tID=G_plus",
                f"chr1\tsrc\tmRNA\t{p_e1_start}\t{p_e2_end}\t.\t+\t.\tID=T_plus;Parent=G_plus",
                f"chr1\tsrc\tCDS\t{p_e1_start}\t{p_e1_end}\t.\t+\t1\tParent=T_plus",
                f"chr1\tsrc\tCDS\t{p_e2_start}\t{p_e2_end}\t.\t+\t0\tParent=T_plus",
                f"chr1\tsrc\tgene\t{m_low_start}\t{m_high_end}\t.\t-\t.\tID=G_minus",
                f"chr1\tsrc\tmRNA\t{m_low_start}\t{m_high_end}\t.\t-\t.\tID=T_minus;Parent=G_minus",
                f"chr1\tsrc\tCDS\t{m_low_start}\t{m_low_end}\t.\t-\t0\tParent=T_minus",
                f"chr1\tsrc\tCDS\t{m_high_start}\t{m_high_end}\t.\t-\t0\tParent=T_minus",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    outdir = tmp_path / "out_genome"
    summary = prep_genome(gff, outdir, species="spG", genome_path=genome_fa, min_pep_len=20)
    assert summary.retained_genes == 2

    peps = read_fasta(outdir / "representative.pep.fa")
    assert peps["G_plus"] == "M" + "A" * 20
    assert peps["G_minus"] == "M" + "F" * 21
