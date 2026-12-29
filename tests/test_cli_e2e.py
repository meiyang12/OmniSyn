"""End-to-end CLI smoke tests for omnisyn prep / chain / dup / run."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from omnisyn.cli import main


def _write_synthetic_species(base: Path, prefix: str, n_genes: int = 40) -> tuple[Path, Path]:
    gff = base / f"{prefix}.gff3"
    pep = base / f"{prefix}.pep.fa"
    gff_lines = ["##gff-version 3"]
    pep_lines = []
    for i in range(n_genes):
        s = i * 1000 + 1
        e = s + 600
        gid = f"{prefix}_g{i:03d}"
        tid = f"{prefix}_t{i:03d}"
        gff_lines.append(f"{prefix}_chr1\tsim\tgene\t{s}\t{e}\t.\t+\t.\tID={gid}")
        gff_lines.append(f"{prefix}_chr1\tsim\tmRNA\t{s}\t{e}\t.\t+\t.\tID={tid};Parent={gid}")
        pep_lines.append(f">{tid}\n{'M' + 'A' * 30}")
    gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    pep.write_text("\n".join(pep_lines) + "\n", encoding="utf-8")
    return gff, pep


def test_cli_end_to_end_pairwise_and_self(tmp_path: Path) -> None:
    gff_a, pep_a = _write_synthetic_species(tmp_path, "spA", n_genes=60)
    gff_b, pep_b = _write_synthetic_species(tmp_path, "spB", n_genes=60)

    # Precomputed pairwise hits with a clean 20-anchor collinear block
    m8_ab = tmp_path / "ab.m8"
    lines = []
    for k in range(20):
        lines.append(f"spA_g{5 + k:03d}\tspB_g{10 + k:03d}\t95.0\t31\t1\t0\t1\t31\t1\t31\t1e-40\t220.0")
    m8_ab.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Test `omnisyn run --mode seq` end-to-end with precomputed hits
    run_out = tmp_path / "run_ab"
    rc = main(
        [
            "run",
            "--mode", "seq",
            "--gff-a", str(gff_a),
            "--pep-a", str(pep_a),
            "--gff-b", str(gff_b),
            "--pep-b", str(pep_b),
            "--hits", str(m8_ab),
            "--outdir", str(run_out),
            "--permutations", "200",
        ]
    )
    assert rc == 0
    blocks = pd.read_csv(run_out / "03_chain" / "synteny_blocks.tsv", sep="\t")
    assert len(blocks) == 1
    assert blocks.iloc[0]["n_anchors"] == 20

    # Test `omnisyn run --self` including automatic duplication classification
    m8_aa = tmp_path / "aa.m8"
    aa_lines = []
    for k in range(15):
        g1 = f"spA_g{k:03d}"
        g2 = f"spA_g{30 + k:03d}"
        aa_lines.append(f"{g1}\t{g2}\t90.0\t31\t2\t0\t1\t31\t1\t31\t1e-35\t200.0")
        aa_lines.append(f"{g2}\t{g1}\t90.0\t31\t2\t0\t1\t31\t1\t31\t1e-35\t200.0")
    # Add a tandem pair outside WGD
    aa_lines.append("spA_g020\tspA_g021\t88.0\t31\t3\t0\t1\t31\t1\t31\t1e-30\t190.0")
    m8_aa.write_text("\n".join(aa_lines) + "\n", encoding="utf-8")

    run_self = tmp_path / "run_self"
    rc2 = main(
        [
            "run",
            "--mode", "seq",
            "--gff-a", str(gff_a),
            "--pep-a", str(pep_a),
            "--self",
            "--hits", str(m8_aa),
            "--outdir", str(run_self),
            "--permutations", "200",
        ]
    )
    assert rc2 == 0
    dup_df = pd.read_csv(run_self / "04_dup" / "dup_genes.tsv", sep="\t")
    assert len(dup_df) == 60
    assert (dup_df["dup_class"] == "WGD").sum() == 30
    assert (dup_df["dup_class"] == "Tandem").sum() == 2


def test_cli_multi_species_from_only_genome_fasta_and_gff(tmp_path: Path) -> None:
    """User supplies ONLY genome.fa + gff3 for 3 species (zero .bed / .pep / .cds / .tsv hand-editing!)."""
    cds_unit = "ATG" + "GCT" * 24 + "TAA"  # 75 bp -> M + 24*A
    spacer = "A" * 200

    def write_genome_and_gff(prefix: str, n_genes: int = 25) -> tuple[Path, Path]:
        seq_parts = [spacer]
        gff_lines = ["##gff-version 3"]
        pos = len(spacer) + 1
        for i in range(n_genes):
            s = pos
            e = pos + len(cds_unit) - 1
            gid = f"{prefix}_g{i:02d}"
            gff_lines.append(f"Chr1\tsim\tgene\t{s}\t{e}\t.\t+\t.\tID={gid}")
            gff_lines.append(f"Chr1\tsim\tmRNA\t{s}\t{e}\t.\t+\t.\tID={gid}_t;Parent={gid}")
            gff_lines.append(f"Chr1\tsim\tCDS\t{s}\t{e}\t.\t+\t0\tParent={gid}_t")
            seq_parts.append(cds_unit)
            seq_parts.append(spacer)
            pos = e + len(spacer) + 1
        gfa = tmp_path / f"{prefix}.genome.fa"
        gff = tmp_path / f"{prefix}.gff3"
        gfa.write_text(f">Chr1\n{''.join(seq_parts)}\n", encoding="utf-8")
        gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
        return gfa, gff

    fa1, gff1 = write_genome_and_gff("Sp1")
    fa2, gff2 = write_genome_and_gff("Sp2")
    fa3, gff3 = write_genome_and_gff("Sp3")

    manifest = tmp_path / "species.tsv"
    manifest.write_text(
        "\n".join(
            [
                "species\tgff\tgenome",
                f"Sp1\t{gff1}\t{fa1}",
                f"Sp2\t{gff2}\t{fa2}",
                f"Sp3\t{gff3}\t{fa3}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    m8_12 = tmp_path / "h12.m8"
    m8_23 = tmp_path / "h23.m8"
    m8_12.write_text(
        "\n".join(f"Sp1_g{i:02d}\tSp2_g{i:02d}\t95\t25\t1\t0\t1\t25\t1\t25\t1e-30\t200" for i in range(2, 20)) + "\n",
        encoding="utf-8",
    )
    m8_23.write_text(
        "\n".join(f"Sp2_g{i:02d}\tSp3_g{i:02d}\t90\t25\t2\t0\t1\t25\t1\t25\t1e-25\t180" for i in range(2, 20)) + "\n",
        encoding="utf-8",
    )

    outdir = tmp_path / "multi_run"
    rc = main(
        [
            "multi",
            "--manifest", str(manifest),
            "--hits-list", str(m8_12), str(m8_23),
            "--outdir", str(outdir),
            "--permutations", "200",
            "--plot",
        ]
    )
    assert rc == 0
    assert (outdir / "multi_index.json").exists()
    assert (outdir / "03_plots" / "multi_species_macro_synteny.svg").exists()

    # Now re-plot micro-synteny across all 3 species using ONLY --multi-dir and --around-gene (zero .bed/.tsv!)
    rc2 = main(
        [
            "plot",
            "--type", "multi-micro",
            "--multi-dir", str(outdir),
            "--around-gene", "Sp1_g10",
            "--flank-genes", "4",
            "--theme", "nature",
        ]
    )
    assert rc2 == 0
    assert (outdir / "03_plots" / "multi_species_micro_synteny.svg").exists()


def test_cli_end_to_end_with_bundled_diamond(tmp_path: Path) -> None:
    """Real end-to-end test invoking bundled diamond.exe without any precomputed .m8 file."""
    import numpy as np
    from omnisyn.utils.runner import find_executable

    if find_executable(["diamond"]) is None:
        import pytest
        pytest.skip("diamond binary not installed")

    rng = np.random.default_rng(123)
    aas = list("ACDEFGHIKLMNPQRSTVWY")
    # Generate 25 distinct realistic 80-aa proteins conserved between spA and spB
    prots = ["M" + "".join(rng.choice(aas, size=79)) for _ in range(25)]

    def write_sp(prefix: str) -> tuple[Path, Path]:
        gff = tmp_path / f"{prefix}.gff3"
        pep = tmp_path / f"{prefix}.pep.fa"
        g_lines = ["##gff-version 3"]
        p_lines = []
        for i, seq in enumerate(prots):
            s = i * 2000 + 1
            e = s + 800
            gid = f"{prefix}_g{i:02d}"
            g_lines.append(f"{prefix}_chr1\tsim\tgene\t{s}\t{e}\t.\t+\t.\tID={gid}")
            g_lines.append(f"{prefix}_chr1\tsim\tmRNA\t{s}\t{e}\t.\t+\t.\tID={gid}_t;Parent={gid}")
            p_lines.append(f">{gid}_t\n{seq}")
        gff.write_text("\n".join(g_lines) + "\n", encoding="utf-8")
        pep.write_text("\n".join(p_lines) + "\n", encoding="utf-8")
        return gff, pep

    gff_a, pep_a = write_sp("spA")
    gff_b, pep_b = write_sp("spB")

    out_dia = tmp_path / "run_diamond_live"
    rc = main(
        [
            "run",
            "--mode", "seq",
            "--aligner", "diamond",
            "--gff-a", str(gff_a),
            "--pep-a", str(pep_a),
            "--gff-b", str(gff_b),
            "--pep-b", str(pep_b),
            "--outdir", str(out_dia),
            "--permutations", "200",
            "--threads", "4",
        ]
    )
    assert rc == 0
    blocks = pd.read_csv(out_dia / "03_chain" / "synteny_blocks.tsv", sep="\t")
    assert len(blocks) == 1
    assert blocks.iloc[0]["n_anchors"] == 25
