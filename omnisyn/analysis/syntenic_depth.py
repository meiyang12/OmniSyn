"""Syntenic depth calculation (1:1 / 1:2 / 2:4 ploidy diagnostics) and quota block screening."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


@dataclass
class SyntenicDepthResult:
    """Per-gene syntenic coverage depth and histogram summaries for Species A and Species B."""

    gene_depth_a: pd.DataFrame
    gene_depth_b: pd.DataFrame
    hist_a: pd.DataFrame
    hist_b: pd.DataFrame
    summary: Dict[str, object]


def _gene_index_bounds_for_blocks(
    bed: pd.DataFrame,
    blocks: pd.DataFrame,
    chr_col: str,
    start_col: str,
    end_col: str,
) -> Dict[str, Tuple[int, int, str]]:
    """Map each block_id to (min_gene_idx, max_gene_idx, chrom) on the given genome."""
    # Pre-group sorted start/end arrays per chromosome for fast binary search
    chr_data: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for chrom, grp in bed.groupby("chr", sort=False):
        g = grp.sort_values("gene_idx_on_chr")
        chr_data[str(chrom)] = (
            g["start"].to_numpy(dtype=np.int64),
            g["end"].to_numpy(dtype=np.int64),
            g["gene_idx_on_chr"].to_numpy(dtype=np.int32),
        )

    bounds: Dict[str, Tuple[int, int, str]] = {}
    for r in blocks.itertuples(index=False):
        bid = str(r.block_id)
        ch = str(getattr(r, chr_col))
        if ch not in chr_data:
            continue
        starts, ends, idxs = chr_data[ch]
        bs = int(getattr(r, start_col))
        be = int(getattr(r, end_col))
        # Genes overlapping [bs, be]
        mask = (ends >= bs) & (starts <= be)
        if np.any(mask):
            hit_idxs = idxs[mask]
            bounds[bid] = (int(hit_idxs.min()), int(hit_idxs.max()), ch)
    return bounds


def _compute_single_genome_depth(
    bed: pd.DataFrame,
    blocks: pd.DataFrame,
    chr_col: str,
    start_col: str,
    end_col: str,
    max_bin: int = 5,
) -> Tuple[pd.DataFrame, pd.DataFrame, int]:
    """Compute per-gene syntenic block coverage depth and histogram up to >=max_bin."""
    df = bed[["gene_id", "chr", "start", "end", "gene_idx_on_chr"]].copy().reset_index(drop=True)
    chr_to_max: Dict[str, int] = df.groupby("chr")["gene_idx_on_chr"].max().to_dict()
    cov_arrays: Dict[str, np.ndarray] = {
        str(c): np.zeros(int(mx) + 2, dtype=np.int32) for c, mx in chr_to_max.items()
    }

    if len(blocks) > 0:
        bounds = _gene_index_bounds_for_blocks(df, blocks, chr_col, start_col, end_col)
        for lo, hi, ch in bounds.values():
            arr = cov_arrays.get(ch)
            if arr is not None:
                arr[lo] += 1
                arr[hi + 1] -= 1
        for ch, arr in cov_arrays.items():
            np.cumsum(arr, out=arr)

    depths = np.array(
        [cov_arrays[str(c)][int(idx)] for c, idx in zip(df["chr"].values, df["gene_idx_on_chr"].values)],
        dtype=np.int32,
    )
    df["syntenic_depth"] = depths

    total = max(1, len(df))
    hist_rows: List[dict] = []
    for d in range(max_bin):
        cnt = int(np.sum(depths == d))
        hist_rows.append(
            {"depth_label": str(d), "depth_val": d, "n_genes": cnt, "percentage": round(100.0 * cnt / total, 3)}
        )
    cnt_ge = int(np.sum(depths >= max_bin))
    hist_rows.append(
        {
            "depth_label": f"{max_bin}+",
            "depth_val": max_bin,
            "n_genes": cnt_ge,
            "percentage": round(100.0 * cnt_ge / total, 3),
        }
    )

    hist_df = pd.DataFrame(hist_rows)
    nonzero = depths[depths > 0]
    if len(nonzero) > 0:
        vals, counts = np.unique(nonzero, return_counts=True)
        modal_depth = int(vals[int(np.argmax(counts))])
    else:
        modal_depth = 0
    return df, hist_df, modal_depth


def compute_syntenic_depth(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    blocks: pd.DataFrame,
    max_bin: int = 5,
    outdir: Optional[str | Path] = None,
) -> SyntenicDepthResult:
    """Compute per-gene syntenic coverage depth histograms for Species A and Species B."""
    ga, ha, mode_a = _compute_single_genome_depth(bed_a, blocks, "chr_a", "start_a", "end_a", max_bin=max_bin)
    gb, hb, mode_b = _compute_single_genome_depth(bed_b, blocks, "chr_b", "start_b", "end_b", max_bin=max_bin)

    summary: Dict[str, object] = {
        "n_blocks": len(blocks),
        "n_genes_a": len(ga),
        "n_genes_b": len(gb),
        "covered_pct_a": round(100.0 * float(np.mean(ga["syntenic_depth"] > 0)), 2) if len(ga) > 0 else 0.0,
        "covered_pct_b": round(100.0 * float(np.mean(gb["syntenic_depth"] > 0)), 2) if len(gb) > 0 else 0.0,
        "modal_nonzero_depth_a": mode_a,
        "modal_nonzero_depth_b": mode_b,
        "inferred_ratio_a_to_b": f"{mode_b}:{mode_a}",
    }

    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        ha.to_csv(out / "syntenic_depth_a.tsv", sep="\t", index=False)
        hb.to_csv(out / "syntenic_depth_b.tsv", sep="\t", index=False)
        with open(out / "syntenic_depth_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, ensure_ascii=False)

    return SyntenicDepthResult(gene_depth_a=ga, gene_depth_b=gb, hist_a=ha, hist_b=hb, summary=summary)


def parse_quota(quota_str: str) -> Tuple[int, int]:
    """Parse quota string like '1:1', '1:2', or '2:4' into (quota_a, quota_b)."""
    parts = str(quota_str).strip().split(":")
    if len(parts) != 2:
        raise ValueError(f"Invalid --quota '{quota_str}'; expected format like '1:1' or '1:2'.")
    qa, qb = int(parts[0]), int(parts[1])
    if qa < 1 or qb < 1:
        raise ValueError("--quota values must be >= 1.")
    return qa, qb


def filter_blocks_by_quota(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    blocks: pd.DataFrame,
    quota_a: int = 1,
    quota_b: int = 1,
    overlap_tolerance: float = 0.5,
    prefer_low_ks: bool = False,
    ks_col: str = "median_ks",
) -> pd.DataFrame:
    """Screen synteny blocks to enforce at most (quota_a, quota_b) syntenic depth per locus.

    Parameters
    ----------
    quota_a : max covering blocks allowed on Species A loci (number of Species B regions per A locus).
    quota_b : max covering blocks allowed on Species B loci (number of Species A regions per B locus).
    overlap_tolerance : reject a candidate block if >= this fraction of its genes on A or B
                        have already reached their quota limit.
    prefer_low_ks : if True and `ks_col` exists, prioritize youngest (lowest Ks) blocks first,
                    then break ties by descending score (ideal for isolating 1:1 orthologs from ancient WGD!).
    """
    if len(blocks) == 0:
        return blocks.copy()

    bounds_a = _gene_index_bounds_for_blocks(bed_a, blocks, "chr_a", "start_a", "end_a")
    bounds_b = _gene_index_bounds_for_blocks(bed_b, blocks, "chr_b", "start_b", "end_b")

    cov_a = {
        str(c): np.zeros(int(mx) + 1, dtype=np.int32)
        for c, mx in bed_a.groupby("chr")["gene_idx_on_chr"].max().items()
    }
    cov_b = {
        str(c): np.zeros(int(mx) + 1, dtype=np.int32)
        for c, mx in bed_b.groupby("chr")["gene_idx_on_chr"].max().items()
    }

    work = blocks.copy()
    if prefer_low_ks and ks_col in work.columns:
        work["_sort_ks"] = work[ks_col].fillna(999.0)
        work = work.sort_values(["_sort_ks", "score", "n_anchors"], ascending=[True, False, False])
    else:
        work = work.sort_values(["score", "n_anchors"], ascending=[False, False])

    kept_indices: List[int] = []
    for idx, r in work.iterrows():
        bid = str(r["block_id"])
        ba = bounds_a.get(bid)
        bb = bounds_b.get(bid)
        if ba is None or bb is None:
            continue
        la, ha, ca = ba
        lb, hb, cb = bb
        slice_a = cov_a[ca][la : ha + 1]
        slice_b = cov_b[cb][lb : hb + 1]

        frac_full_a = float(np.mean(slice_a >= quota_a)) if len(slice_a) > 0 else 1.0
        frac_full_b = float(np.mean(slice_b >= quota_b)) if len(slice_b) > 0 else 1.0
        if frac_full_a >= overlap_tolerance or frac_full_b >= overlap_tolerance:
            continue

        slice_a += 1
        slice_b += 1
        kept_indices.append(idx)

    out = blocks.loc[kept_indices].copy().reset_index(drop=True)
    return out
