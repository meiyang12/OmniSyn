"""Multi-species pan-synteny orthogroup matrix and chromosome retention."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.plotting.style import CHROM_COLORS, apply_publication_style, save_figure


@dataclass
class PanSyntenyResult:
    """Reference-anchored multi-species syntenic orthogroup matrix and summary."""

    matrix: pd.DataFrame
    summary: Dict[str, object]


def build_pan_synteny_matrix(
    beds: Sequence[pd.DataFrame],
    anchors_list: Sequence[pd.DataFrame],
    species_names: Sequence[str],
    outdir: Optional[str | Path] = None,
) -> PanSyntenyResult:
    """Construct a reference-anchored multi-species syntenic orthogroup matrix (Pan-Synteny table).

    Propagates syntenic orthology chains from Reference Species 0 across Species 1..N-1 using
    adjacent anchor tables (Sp0<->Sp1, Sp1<->Sp2, ...). Missing orthologs are encoded as '.';
    multi-copy WGD syntenic paralogs are comma-separated.
    """
    n_sp = len(beds)
    if n_sp < 2:
        raise ValueError("Pan-synteny matrix requires at least 2 species.")
    if len(anchors_list) != n_sp - 1:
        raise ValueError(f"Expected {n_sp - 1} anchor tables for {n_sp} species.")

    ref_bed = beds[0].sort_values(["chr", "gene_idx_on_chr", "gene_id"]).reset_index(drop=True)

    # Build adjacency maps: layer t maps gene_a (on track t) -> ordered unique list of gene_b (on track t+1)
    adj_maps: List[Dict[str, List[str]]] = []
    for anc in anchors_list:
        amap: Dict[str, List[str]] = {}
        if len(anc) > 0:
            for ga, gb in zip(anc["gene_a"].astype(str).values, anc["gene_b"].astype(str).values):
                lst = amap.setdefault(ga, [])
                if gb not in lst:
                    lst.append(gb)
        adj_maps.append(amap)

    rows: List[dict] = []
    n_core = 0
    n_dispensable = 0
    n_ref_only = 0
    n_single_copy_core = 0

    for rec in ref_bed.itertuples(index=False):
        ref_g = str(rec.gene_id)
        row: Dict[str, object] = {
            "ref_chr": str(rec.chr),
            "ref_idx": int(rec.gene_idx_on_chr),
            species_names[0]: ref_g,
        }
        cur_genes: List[str] = [ref_g]
        present_species = 1
        all_single = True

        for t in range(1, n_sp):
            next_genes: List[str] = []
            seen: Set[str] = set()
            amap = adj_maps[t - 1]
            for cg in cur_genes:
                for ng in amap.get(cg, []):
                    if ng not in seen:
                        seen.add(ng)
                        next_genes.append(ng)

            if next_genes:
                present_species += 1
                if len(next_genes) > 1:
                    all_single = False
                row[species_names[t]] = ",".join(next_genes)
            else:
                all_single = False
                row[species_names[t]] = "."
            cur_genes = next_genes

        if present_species == n_sp:
            cat = "Core"
            n_core += 1
            if all_single:
                n_single_copy_core += 1
        elif present_species == 1:
            cat = "Ref_only"
            n_ref_only += 1
        else:
            cat = "Dispensable"
            n_dispensable += 1

        row["n_species_present"] = present_species
        row["category"] = cat
        rows.append(row)

    mat_df = pd.DataFrame(rows)
    summary: Dict[str, object] = {
        "n_species": n_sp,
        "species": list(species_names),
        "n_ref_loci": len(mat_df),
        "n_core": n_core,
        "n_single_copy_core": n_single_copy_core,
        "n_dispensable": n_dispensable,
        "n_ref_only": n_ref_only,
        "core_pct": round(100.0 * n_core / max(1, len(mat_df)), 2),
    }

    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        mat_df.to_csv(out / "pan_synteny_matrix.tsv", sep="\t", index=False)
        with open(out / "pan_synteny_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, ensure_ascii=False)

    return PanSyntenyResult(matrix=mat_df, summary=summary)


@dataclass
class FractionationResult:
    """Descriptive sliding-window gene retention."""

    windows: pd.DataFrame
    summary: Dict[str, object]


def compute_fractionation_bias(
    bed_ref: pd.DataFrame,
    blocks: pd.DataFrame,
    anchors: pd.DataFrame,
    ref_chrom: Optional[str] = None,
    window_genes: int = 100,
    step_genes: int = 20,
    max_subgenomes: int = 3,
    outdir: Optional[str | Path] = None,
) -> FractionationResult:
    """Describe target chromosome retention, not subgenome assignment or dominance."""
    if len(blocks) == 0 or len(anchors) == 0:
        raise ValueError("Non-empty blocks and anchors are required for fractionation bias analysis.")

    if "block_id" in blocks and "block_id" in anchors:
        anchors = anchors[anchors.block_id.isin(blocks.block_id)]
    if not len(anchors) or min(window_genes, step_genes, max_subgenomes) < 1:
        raise ValueError("Require retained anchors and positive window, step and chromosome counts.")
    # Choose reference with highest target chromosome coverage
    if ref_chrom is None:
        chr_counts = anchors.groupby("chr_a")["gene_a"].nunique()
        ref_chrom = str(chr_counts.idxmax())

    ref_genes = (
        bed_ref[bed_ref["chr"].astype(str) == str(ref_chrom)]
        .sort_values("gene_idx_on_chr")
        .reset_index(drop=True)
    )
    n_ref = len(ref_genes)
    if n_ref == 0:
        raise ValueError("Reference chromosome absent from gene table")
    if n_ref < window_genes:
        window_genes = min(n_ref, max(10, n_ref // 2))
        step_genes = max(2, window_genes // 5)

    sub_anc = anchors[anchors["chr_a"].astype(str) == str(ref_chrom)].copy()
    if len(sub_anc) == 0:
        raise ValueError(f"No syntenic anchors found on reference chromosome '{ref_chrom}'.")

    # Rank chromosomes descriptively; overlapping windows are not independent.
    sg_counts = sub_anc.groupby("chr_b")["gene_a"].nunique().sort_values(ascending=False)
    top_sgs = [str(c) for c in sg_counts.index[:max_subgenomes].tolist()]

    # Precompute binary retention vectors per chromosome
    gene_to_pos = dict(zip(ref_genes["gene_id"].astype(str).values, range(n_ref)))
    ret_vecs: Dict[str, np.ndarray] = {}
    for sg in top_sgs:
        vec = np.zeros(n_ref, dtype=np.float64)
        for ga in sub_anc.loc[sub_anc["chr_b"].astype(str) == sg, "gene_a"].astype(str).values:
            pos = gene_to_pos.get(ga)
            if pos is not None:
                vec[pos] = 1.0
        ret_vecs[sg] = vec

    win_rows: List[dict] = []
    for start_i in range(0, max(1, n_ref - window_genes + 1), step_genes):
        end_i = min(n_ref, start_i + window_genes)
        mid_idx = 0.5 * (start_i + end_i - 1)
        row: Dict[str, object] = {
            "ref_chrom": ref_chrom,
            "win_start_idx": start_i,
            "win_end_idx": end_i - 1,
            "win_mid_idx": mid_idx,
        }
        for sg in top_sgs:
            row[f"ret_{sg}"] = round(100.0 * float(np.mean(ret_vecs[sg][start_i:end_i])), 3)
        win_rows.append(row)

    win_df = pd.DataFrame(win_rows)


    summary: Dict[str, object] = {
        "ref_chrom": ref_chrom,
        "n_ref_genes": n_ref,
        "window_genes": window_genes,
        "step_genes": step_genes,
        "target_chromosomes": top_sgs,
        "mean_retention_pct": {sg: round(100.0 * float(np.mean(ret_vecs[sg])), 2) for sg in top_sgs},
        "highest_retention_chromosome": top_sgs[0],
    }

    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        win_df.to_csv(out / "fractionation_bias.tsv", sep="\t", index=False)
        with open(out / "fractionation_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, ensure_ascii=False)

    return FractionationResult(windows=win_df, summary=summary)


def plot_fractionation_bias(
    frac_res: FractionationResult,
    out_prefix: str | Path,
    figsize: tuple[float, float] = (9.5, 4.0),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> List[Path]:
    """Plot descriptive chromosome retention curves."""
    apply_publication_style()
    df = frac_res.windows
    sgs: List[str] = list(frac_res.summary["target_chromosomes"])  # type: ignore[arg-type]
    ref_chr = str(frac_res.summary["ref_chrom"])
    means = frac_res.summary["mean_retention_pct"]  # type: ignore[index]

    fig, ax = plt.subplots(figsize=figsize)
    x = df["win_mid_idx"].to_numpy(dtype=float)
    for i, sg in enumerate(sgs):
        y = df[f"ret_{sg}"].to_numpy(dtype=float)
        col = CHROM_COLORS[i % len(CHROM_COLORS)]
        ax.plot(x, y, color=col, linewidth=1.8, linestyle=("-", "--", ":", "-.")[i % 4], marker="o" if len(x)==1 else None, label=f"{sg} (overall {means[sg]:.1f}%)")



    ax.set_xlabel(f"Window midpoint on {ref_chr} (gene index; width {frac_res.summary['window_genes']}, step {frac_res.summary['step_genes']})")
    ax.set_ylabel("Anchored reference genes (%)")
    ax.grid(axis="y")
    ax.set_ylim(0.0, min(105.0, float(max(df[[f"ret_{s}" for s in sgs]].max().max(), 20.0)) * 1.2))
    ax.set_title(title or f"Reference genes with anchors by target chromosome", loc="left", pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5,-0.2), ncol=min(3,len(sgs)), fontsize=8.5)
    fig.tight_layout()
    return save_figure(fig, out_prefix, formats=formats)
