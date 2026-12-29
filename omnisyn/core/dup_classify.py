"""Mutually exclusive 6-class gene duplication mode classifier (WGD/Tandem/Proximal/Transposed/Dispersed/Singleton)."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd


DUP_CLASSES = ("WGD", "Tandem", "Proximal", "Transposed", "Dispersed", "Singleton")


@dataclass
class DupClassifyResult:
    """Structured result of gene duplication mode classification."""

    genes: pd.DataFrame
    pairs: pd.DataFrame
    summary: Dict[str, object]


def classify_duplications(
    bed: pd.DataFrame,
    self_hits: pd.DataFrame,
    self_anchors: Optional[pd.DataFrame] = None,
    outgroup_anchors: Optional[Iterable[pd.DataFrame]] = None,
    max_proximal_gap: int = 10,
    evalue_cutoff: float = 1e-5,
    outdir: Optional[str | Path] = None,
) -> DupClassifyResult:
    """Classify every gene into 6 mutually exclusive duplication modes with strict priority.

    Priority order:
      1. WGD        : gene participates in an intra-species synteny anchor pair
      2. Tandem     : same-chromosome non-self homolog with |idx_a - idx_b| == 1
      3. Proximal   : same-chromosome non-self homolog with 2 <= |idx_a - idx_b| <= max_proximal_gap
      4. Transposed : non-WGD/Tandem/Proximal gene that is NOT in outgroup synteny but has a
                      homolog that IS conserved in outgroup synteny (ancestral locus)
      5. Dispersed  : remaining gene with >= 1 valid non-self homolog hit
      6. Singleton  : gene with 0 valid non-self homolog hits
    """
    bed_df = bed.sort_values(["chr", "gene_idx_on_chr", "gene_id"]).reset_index(drop=True)
    gene_set: Set[str] = set(bed_df["gene_id"].astype(str).tolist())
    gene_chr: Dict[str, str] = dict(zip(bed_df["gene_id"].astype(str), bed_df["chr"].astype(str)))
    gene_idx: Dict[str, int] = dict(
        zip(bed_df["gene_id"].astype(str), bed_df["gene_idx_on_chr"].astype(int))
    )

    # Deduplicate valid non-self homologous pairs (canonical unordered pair) keeping best bitscore
    pair_best: Dict[Tuple[str, str], Tuple[float, float]] = {}  # (g1, g2) -> (evalue, bitscore)
    if self_hits is not None and len(self_hits) > 0:
        has_ev = "evalue" in self_hits.columns
        has_bs = "bitscore" in self_hits.columns
        ev_vals = self_hits["evalue"].values if has_ev else [0.0] * len(self_hits)
        bs_vals = self_hits["bitscore"].values if has_bs else [100.0] * len(self_hits)

        for q, s, ev, bs in zip(
            self_hits["qseqid"].values, self_hits["sseqid"].values, ev_vals, bs_vals
        ):
            qs = str(q)
            ss = str(s)
            if qs == ss or qs not in gene_set or ss not in gene_set:
                continue
            ev_f = float(ev)
            if ev_f > evalue_cutoff:
                continue
            bs_f = float(bs)
            key = (qs, ss) if qs < ss else (ss, qs)
            prev = pair_best.get(key)
            if prev is None or bs_f > prev[1] or (bs_f == prev[1] and ev_f < prev[0]):
                pair_best[key] = (ev_f, bs_f)

    # Adjacency list: gene -> list of (partner, evalue, bitscore)
    adj: Dict[str, List[Tuple[str, float, float]]] = {}
    for (g1, g2), (ev_f, bs_f) in pair_best.items():
        adj.setdefault(g1, []).append((g2, ev_f, bs_f))
        adj.setdefault(g2, []).append((g1, ev_f, bs_f))

    # 1. WGD genes & pairs from intra-species synteny anchors
    wgd_genes: Set[str] = set()
    wgd_pairs: Set[Tuple[str, str]] = set()
    if self_anchors is not None and len(self_anchors) > 0:
        for ga, gb in zip(self_anchors["gene_a"].values, self_anchors["gene_b"].values):
            a_s = str(ga)
            b_s = str(gb)
            if a_s == b_s or a_s not in gene_set or b_s not in gene_set:
                continue
            wgd_genes.add(a_s)
            wgd_genes.add(b_s)
            key = (a_s, b_s) if a_s < b_s else (b_s, a_s)
            wgd_pairs.add(key)
            if key not in pair_best:
                pair_best[key] = (0.0, 100.0)
                adj.setdefault(a_s, []).append((b_s, 0.0, 100.0))
                adj.setdefault(b_s, []).append((a_s, 0.0, 100.0))

    # Outgroup syntenic ancestral loci
    outgroup_ancestral: Set[str] = set()
    has_outgroup = False
    if outgroup_anchors is not None:
        for og_df in outgroup_anchors:
            if og_df is not None and len(og_df) > 0:
                has_outgroup = True
                col = "gene_a" if "gene_a" in og_df.columns else og_df.columns[0]
                for g in og_df[col].values:
                    gs = str(g)
                    if gs in gene_set:
                        outgroup_ancestral.add(gs)

    # Classify pairs and collect gene-level candidate flags
    tandem_genes: Set[str] = set()
    proximal_genes: Set[str] = set()
    transposed_genes: Set[str] = set()
    transposed_parent: Dict[str, Tuple[str, float, float]] = {}

    pair_rows: List[dict] = []
    for (g1, g2), (ev_f, bs_f) in sorted(pair_best.items()):
        same_chr = gene_chr[g1] == gene_chr[g2]
        dist = abs(gene_idx[g1] - gene_idx[g2]) if same_chr else -1

        if (g1, g2) in wgd_pairs:
            pclass = "WGD"
            anc = ""
        elif same_chr and dist == 1:
            pclass = "Tandem"
            anc = ""
            tandem_genes.add(g1)
            tandem_genes.add(g2)
        elif same_chr and 2 <= dist <= max_proximal_gap:
            pclass = "Proximal"
            anc = ""
            proximal_genes.add(g1)
            proximal_genes.add(g2)
        else:
            # Check asymmetric outgroup synteny for Transposed
            g1_anc = g1 in outgroup_ancestral
            g2_anc = g2 in outgroup_ancestral
            if has_outgroup and (g1_anc ^ g2_anc):
                pclass = "Transposed"
                if g1_anc:
                    anc, derived = g1, g2
                else:
                    anc, derived = g2, g1
                transposed_genes.add(derived)
                prev_tp = transposed_parent.get(derived)
                if prev_tp is None or bs_f > prev_tp[2]:
                    transposed_parent[derived] = (anc, ev_f, bs_f)
            else:
                pclass = "Dispersed"
                anc = ""

        pair_rows.append(
            {
                "gene_1": g1,
                "gene_2": g2,
                "pair_class": pclass,
                "chr_1": gene_chr[g1],
                "chr_2": gene_chr[g2],
                "rank_dist": dist,
                "evalue": ev_f,
                "bitscore": bs_f,
                "ancestral_gene": anc,
            }
        )

    # Assign strict mutually exclusive gene-level class
    gene_rows: List[dict] = []
    counts: Dict[str, int] = {cls: 0 for cls in DUP_CLASSES}

    for rec in bed_df.itertuples(index=False):
        gid = str(rec.gene_id)
        neighbors = adj.get(gid, [])

        if gid in wgd_genes:
            dclass = "WGD"
        elif gid in tandem_genes:
            dclass = "Tandem"
        elif gid in proximal_genes:
            dclass = "Proximal"
        elif gid in transposed_genes:
            dclass = "Transposed"
        elif neighbors:
            dclass = "Dispersed"
        else:
            dclass = "Singleton"

        counts[dclass] += 1

        # Select most informative partner for provenance
        if dclass == "Transposed" and gid in transposed_parent:
            best_partner, best_ev, best_bs = transposed_parent[gid]
        elif neighbors:
            best_partner, best_ev, best_bs = max(neighbors, key=lambda t: (t[2], -t[1]))
        else:
            best_partner, best_ev, best_bs = "", float("nan"), float("nan")

        gene_rows.append(
            {
                "gene_id": gid,
                "chr": str(rec.chr),
                "start": int(rec.start),
                "end": int(rec.end),
                "gene_idx_on_chr": int(rec.gene_idx_on_chr),
                "strand": str(rec.strand),
                "dup_class": dclass,
                "is_outgroup_ancestral": gid in outgroup_ancestral,
                "best_partner": best_partner,
                "partner_evalue": best_ev,
                "partner_bitscore": best_bs,
            }
        )

    genes_df = pd.DataFrame(gene_rows)
    pair_cols = [
        "gene_1", "gene_2", "pair_class", "chr_1", "chr_2",
        "rank_dist", "evalue", "bitscore", "ancestral_gene",
    ]
    pairs_df = pd.DataFrame(pair_rows, columns=pair_cols)

    total = len(genes_df)
    percentages = {
        cls: round(100.0 * counts[cls] / total, 3) if total > 0 else 0.0
        for cls in DUP_CLASSES
    }

    summary: Dict[str, object] = {
        "total_genes": total,
        "total_homolog_pairs": len(pairs_df),
        "has_outgroup": has_outgroup,
        "n_outgroup_ancestral_genes": len(outgroup_ancestral),
        "max_proximal_gap": max_proximal_gap,
        "evalue_cutoff": evalue_cutoff,
        "counts": counts,
        "percentages": percentages,
    }

    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        genes_df.to_csv(out / "dup_genes.tsv", sep="\t", index=False)
        pairs_df.to_csv(out / "dup_pairs.tsv", sep="\t", index=False)
        with open(out / "dup_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, ensure_ascii=False)

    return DupClassifyResult(genes=genes_df, pairs=pairs_df, summary=summary)
