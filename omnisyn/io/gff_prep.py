"""Streaming GFF3 + FASTA standardization, canonical isoform selection & CDS-PEP audit."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from urllib.parse import unquote

import pandas as pd

from omnisyn.io.fasta import open_text, read_fasta, reverse_complement, translate_cds, write_fasta

_STRIP_PREFIXES = (
    "gene-",
    "rna-",
    "cds-",
    "mrna-",
    "transcript:",
    "gene:",
    "protein:",
    "cds:",
)


@dataclass
class GeneRecord:
    """Standardized gene coordinate record."""

    chrom: str
    start: int
    end: int
    gene_id: str
    gene_idx_on_chr: int
    strand: str
    transcript_id: str
    pep_len: int


@dataclass
class PrepSummary:
    """Diagnostic summary of GFF3 + FASTA preprocessing."""

    species: str
    gff_path: str
    pep_path: Optional[str]
    cds_path: Optional[str]
    genome_path: Optional[str]
    total_genes_in_gff: int = 0
    total_transcripts_in_gff: int = 0
    retained_genes: int = 0
    skipped_no_sequence: int = 0
    skipped_too_short: int = 0
    retained_with_internal_stop: int = 0
    cds_checked: int = 0
    cds_exact_match: int = 0
    cds_frame_mismatch: int = 0
    cds_seq_mismatch: int = 0
    cds_missing: int = 0
    chromosomes: int = 0
    warnings: List[str] = field(default_factory=list)


def _parse_gff_attributes(attr_str: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = unquote(v.strip())
    return attrs


def _candidate_keys(raw_id: str) -> List[str]:
    """Generate normalized lookup keys for common NCBI/Ensembl/BRAKER/Phytozome IDs."""
    keys = [raw_id]
    low = raw_id.lower()
    for pref in _STRIP_PREFIXES:
        if low.startswith(pref):
            keys.append(raw_id[len(pref) :])
    return keys


def _lookup_seq(seqs: Dict[str, str], candidates: List[str]) -> Tuple[Optional[str], Optional[str]]:
    for cand in candidates:
        for key in _candidate_keys(cand):
            if key in seqs:
                return key, seqs[key]
    return None, None


def _clean_protein(seq: str) -> Tuple[str, bool, bool]:
    """Clean protein sequence, returning (clean_seq, has_internal_stop, starts_with_M)."""
    s = seq.strip().upper()
    while s.endswith("*"):
        s = s[:-1]
    has_internal_stop = "*" in s
    starts_with_m = s.startswith("M")
    return s, has_internal_stop, starts_with_m


def _extract_cds_from_genome(
    chrom: str,
    strand: str,
    cds_exons: List[Tuple[int, int, int]],
    genome_seqs: Dict[str, str],
) -> Optional[str]:
    """Extract spliced CDS from genome FASTA honoring strand and GFF3 CDS phase."""
    if chrom not in genome_seqs or not cds_exons:
        return None
    gseq = genome_seqs[chrom]
    if strand == "-":
        # On minus strand, transcription starts at the largest genomic coordinate
        ordered = sorted(cds_exons, key=lambda x: (x[1], x[0]), reverse=True)
        parts = [reverse_complement(gseq[start - 1 : end]) for start, end, _ in ordered]
        first_phase = ordered[0][2]
    else:
        ordered = sorted(cds_exons, key=lambda x: (x[0], x[1]))
        parts = [gseq[start - 1 : end] for start, end, _ in ordered]
        first_phase = ordered[0][2]

    raw_cds = "".join(parts).upper()
    if first_phase in (1, 2) and len(raw_cds) > first_phase:
        raw_cds = raw_cds[first_phase:]
    return raw_cds


def prep_genome(
    gff_path: str | Path,
    outdir: str | Path,
    species: str,
    pep_path: Optional[str | Path] = None,
    cds_path: Optional[str | Path] = None,
    genome_path: Optional[str | Path] = None,
    min_pep_len: int = 20,
    prefix_species: bool = False,
) -> PrepSummary:
    """Standardize GFF3 + protein/CDS/genome FASTA into genes.bed and representative FASTAs.

    Parameters
    ----------
    gff_path : path to GFF3 (plain or .gz)
    outdir : directory where genes.bed, representative.pep.fa, optional representative.cds.fa,
             and prep_summary.json are written.
    species : species short label.
    pep_path : optional protein FASTA. If omitted, proteins are translated from cds_path or genome_path.
    cds_path : optional CDS FASTA for codon consistency audit (or protein translation if pep_path omitted).
    genome_path : optional genome FASTA to extract CDS directly from GFF3 coordinates when cds_path omitted.
    min_pep_len : minimum amino acid length to retain a gene.
    prefix_species : if True, prefix gene IDs with '{species}|' to prevent cross-species collisions.
    """
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)

    pep_seqs = read_fasta(pep_path) if pep_path is not None else {}
    cds_seqs = read_fasta(cds_path) if cds_path is not None else {}
    genome_seqs = read_fasta(genome_path) if genome_path is not None else {}

    if not pep_seqs and not cds_seqs and not genome_seqs:
        raise ValueError("At least one of pep_path, cds_path, or genome_path must be provided.")

    # Gene locus info: gene_id -> (chrom, start, end, strand)
    genes: Dict[str, Tuple[str, int, int, str]] = {}
    gene_aliases: Dict[str, List[str]] = {}
    # Transcript info: tx_id -> dict
    transcripts: Dict[str, dict] = {}
    # Gene -> list of tx_ids
    gene_to_txs: Dict[str, List[str]] = {}
    # CDS exons per transcript: tx_id -> list of (start, end, phase)
    tx_cds_exons: Dict[str, List[Tuple[int, int, int]]] = {}
    # Extra sequence ID aliases on transcript (protein_id, Name, CDS ID)
    tx_aliases: Dict[str, List[str]] = {}

    def _register_gene(gid: str, chrom: str, start: int, end: int, strand: str, aliases: List[str]) -> None:
        if gid not in genes:
            genes[gid] = (chrom, start, end, strand)
            gene_aliases[gid] = aliases
        else:
            c0, s0, e0, st0 = genes[gid]
            genes[gid] = (c0, min(s0, start), max(e0, end), st0)

    def _register_tx(
        tx_id: str,
        parent_gene: str,
        chrom: str,
        start: int,
        end: int,
        strand: str,
        aliases: List[str],
    ) -> None:
        if tx_id not in transcripts:
            transcripts[tx_id] = {
                "gene_id": parent_gene,
                "chrom": chrom,
                "start": start,
                "end": end,
                "strand": strand,
            }
            gene_to_txs.setdefault(parent_gene, []).append(tx_id)
            tx_aliases[tx_id] = list(aliases)
        else:
            tx_aliases[tx_id].extend(a for a in aliases if a not in tx_aliases[tx_id])
            tx = transcripts[tx_id]
            tx["start"] = min(tx["start"], start)
            tx["end"] = max(tx["end"], end)

    tx_types = {"mrna", "transcript", "primary_transcript"}
    gene_types = {"gene", "protein_coding_gene"}

    with open_text(gff_path, "rt") as fh:
        for raw_line in fh:
            if not raw_line or raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _source, ftype, start_s, end_s, _score, strand, phase_s, attr_s = parts[:9]
            ftype_l = ftype.lower()
            if ftype_l not in gene_types and ftype_l not in tx_types and ftype_l != "cds":
                continue

            start = int(start_s)
            end = int(end_s)
            if start > end:
                start, end = end, start
            strand = "-" if strand == "-" else "+"
            attrs = _parse_gff_attributes(attr_s)

            if ftype_l in gene_types:
                gid = attrs.get("ID") or attrs.get("Name")
                if not gid:
                    continue
                aliases = [x for x in (gid, attrs.get("Name"), attrs.get("gene"), attrs.get("locus_tag")) if x]
                _register_gene(gid, chrom, start, end, strand, aliases)

            elif ftype_l in tx_types:
                tx_id = attrs.get("ID") or attrs.get("Name")
                if not tx_id:
                    continue
                parent_raw = attrs.get("Parent")
                parent_gene = parent_raw.split(",")[0].strip() if parent_raw else tx_id
                if parent_gene not in genes:
                    _register_gene(parent_gene, chrom, start, end, strand, [parent_gene])
                aliases = [
                    x
                    for x in (
                        tx_id,
                        attrs.get("protein_id"),
                        attrs.get("Name"),
                        attrs.get("transcript_id"),
                    )
                    if x
                ]
                _register_tx(tx_id, parent_gene, chrom, start, end, strand, aliases)

            elif ftype_l == "cds":
                phase = int(phase_s) if phase_s in ("0", "1", "2") else 0
                parents_raw = attrs.get("Parent")
                parent_ids = [p.strip() for p in parents_raw.split(",") if p.strip()] if parents_raw else []
                if not parent_ids:
                    fallback = attrs.get("ID") or attrs.get("protein_id") or attrs.get("Name")
                    if not fallback:
                        continue
                    parent_ids = [fallback]

                cds_aliases = [
                    x for x in (attrs.get("protein_id"), attrs.get("Name"), attrs.get("ID")) if x
                ]
                for pid in parent_ids:
                    if pid not in transcripts:
                        # GFF3 may attach CDS directly to a gene without an mRNA feature
                        parent_gene = pid if pid in genes else pid
                        if parent_gene not in genes:
                            _register_gene(parent_gene, chrom, start, end, strand, [parent_gene])
                        _register_tx(pid, parent_gene, chrom, start, end, strand, [pid] + cds_aliases)
                    else:
                        for a in cds_aliases:
                            if a not in tx_aliases[pid]:
                                tx_aliases[pid].append(a)
                    tx_cds_exons.setdefault(pid, []).append((start, end, phase))

    summary = PrepSummary(
        species=species,
        gff_path=str(gff_path),
        pep_path=str(pep_path) if pep_path else None,
        cds_path=str(cds_path) if cds_path else None,
        genome_path=str(genome_path) if genome_path else None,
        total_genes_in_gff=len(genes),
        total_transcripts_in_gff=len(transcripts),
    )

    selected_rows: List[Tuple[str, int, int, str, str, str, str, Optional[str]]] = []
    # Tuple: (chrom, start, end, out_gene_id, strand, best_tx_id, best_pep, best_cds)

    for gid, (chrom, g_start, g_end, strand) in genes.items():
        tx_list = gene_to_txs.get(gid)
        if not tx_list:
            # Allow gene-only GFF3 where FASTA keys match gene ID directly
            tx_list = [gid]
            tx_aliases.setdefault(gid, gene_aliases.get(gid, [gid]))

        candidates: List[Tuple[Tuple[int, int, int, str], str, str, Optional[str], bool]] = []
        for tx_id in tx_list:
            aliases = list(tx_aliases.get(tx_id, [tx_id]))
            for ga in gene_aliases.get(gid, [gid]):
                if ga not in aliases:
                    aliases.append(ga)

            cds_seq: Optional[str] = None
            if cds_seqs:
                _, cds_seq = _lookup_seq(cds_seqs, aliases)
            elif genome_seqs and tx_id in tx_cds_exons:
                cds_seq = _extract_cds_from_genome(chrom, strand, tx_cds_exons[tx_id], genome_seqs)

            pep_seq: Optional[str] = None
            if pep_seqs:
                _, pep_seq = _lookup_seq(pep_seqs, aliases)
            if pep_seq is None and cds_seq is not None:
                pep_seq = translate_cds(cds_seq, strip_terminal_stop=True)

            if not pep_seq:
                continue

            clean_pep, has_internal_stop, starts_m = _clean_protein(pep_seq)
            if not clean_pep:
                continue

            # Prefer intact (no internal stop), canonical start M, longest ORF; tie-break deterministically
            # Invert tx_id lexicographical tie-break by sorting later or using rank key
            rank_key = (
                1 if not has_internal_stop else 0,
                1 if starts_m else 0,
                len(clean_pep),
                "",  # tie-breaker handled below
            )
            candidates.append((rank_key, tx_id, clean_pep, cds_seq, has_internal_stop))

        if not candidates:
            summary.skipped_no_sequence += 1
            continue

        # Sort descending by (intact, starts_m, pep_len), ascending by tx_id for determinism
        candidates.sort(key=lambda item: (-item[0][0], -item[0][1], -item[0][2], item[1]))
        _, best_tx, best_pep, best_cds, has_internal_stop = candidates[0]

        if len(best_pep) < min_pep_len:
            summary.skipped_too_short += 1
            continue

        if has_internal_stop:
            summary.retained_with_internal_stop += 1

        # CDS-PEP consistency check when both pep_seqs and cds (file or genome) exist
        if pep_seqs and (cds_seqs or genome_seqs):
            if best_cds is None:
                summary.cds_missing += 1
            else:
                summary.cds_checked += 1
                if len(best_cds) % 3 != 0:
                    summary.cds_frame_mismatch += 1
                else:
                    translated, _, _ = _clean_protein(translate_cds(best_cds, strip_terminal_stop=True))
                    if translated == best_pep:
                        summary.cds_exact_match += 1
                    else:
                        summary.cds_seq_mismatch += 1

        out_gene_id = f"{species}|{gid}" if prefix_species else gid
        selected_rows.append((chrom, g_start, g_end, out_gene_id, strand, best_tx, best_pep, best_cds))

    # Sort deterministically by chromosome, start, end, gene_id and assign 0-based gene_idx_on_chr
    selected_rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))

    chr_counter: Dict[str, int] = {}
    bed_records: List[GeneRecord] = []
    pep_out_records: List[Tuple[str, str]] = []
    cds_out_records: List[Tuple[str, str]] = []

    for chrom, start, end, out_gid, strand, best_tx, best_pep, best_cds in selected_rows:
        idx = chr_counter.get(chrom, 0)
        chr_counter[chrom] = idx + 1
        bed_records.append(
            GeneRecord(
                chrom=chrom,
                start=start,
                end=end,
                gene_id=out_gid,
                gene_idx_on_chr=idx,
                strand=strand,
                transcript_id=best_tx,
                pep_len=len(best_pep),
            )
        )
        pep_out_records.append((out_gid, best_pep))
        if best_cds is not None:
            cds_out_records.append((out_gid, best_cds))

    summary.retained_genes = len(bed_records)
    summary.chromosomes = len(chr_counter)

    if not bed_records:
        raise ValueError(f"No usable genes / 无可用基因，请核对 ID、染色体和序列长度: {gff_path}")
    if len({r.gene_id for r in bed_records}) != len(bed_records):
        raise ValueError("Duplicate gene IDs / 基因 ID 重复")
    print(f"[Prep] {species}: {len(bed_records)} genes; {summary.chromosomes} chromosomes; CDS mismatch: {summary.cds_seq_mismatch}, missing: {summary.cds_missing}", flush=True)
    bed_path = out / "genes.bed"
    with open(bed_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("chr\tstart\tend\tgene_id\tgene_idx_on_chr\tstrand\ttranscript_id\tpep_len\n")
        for rec in bed_records:
            fh.write(
                f"{rec.chrom}\t{rec.start}\t{rec.end}\t{rec.gene_id}\t"
                f"{rec.gene_idx_on_chr}\t{rec.strand}\t{rec.transcript_id}\t{rec.pep_len}\n"
            )

    write_fasta(pep_out_records, out / "representative.pep.fa")
    if cds_out_records:
        write_fasta(cds_out_records, out / "representative.cds.fa")

    with open(out / "prep_summary.json", "w", encoding="utf-8") as fh:
        json.dump(asdict(summary), fh, indent=2, ensure_ascii=False)

    return summary


def load_bed(bed_path: str | Path) -> pd.DataFrame:
    """Load an OmniSyn standardized genes.bed (or 6-column BED) into a DataFrame."""
    df = pd.read_csv(bed_path, sep="\t", dtype={"chr": str, "gene_id": str, "strand": str})
    expected = {"chr", "start", "end", "gene_id", "gene_idx_on_chr", "strand"}
    if not expected.issubset(df.columns):
        # Fallback for headerless 6-column BED: chr, start, end, gene_id, score/idx, strand
        df = pd.read_csv(
            bed_path,
            sep="\t",
            header=None,
            names=["chr", "start", "end", "gene_id", "gene_idx_on_chr", "strand"],
            dtype={"chr": str, "gene_id": str, "strand": str},
        )
        df = df.sort_values(["chr", "start", "end", "gene_id"]).reset_index(drop=True)
        df["gene_idx_on_chr"] = df.groupby("chr").cumcount()
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    df["gene_idx_on_chr"] = df["gene_idx_on_chr"].astype(int)
    return df
