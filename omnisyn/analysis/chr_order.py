"""Automatic chromosome ordering and orientation flipping to minimize macro-synteny ribbon crossings."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


_NAT_RE = re.compile(r"(\d+)")


def natural_chrom_key(name: str) -> Tuple[object, ...]:
    """Natural sort key so chr1, chr2, ..., chr10 sort intuitively."""
    parts = _NAT_RE.split(str(name))
    return tuple(int(p) if p.isdigit() else p.lower() for p in parts)


@dataclass
class TrackLayout:
    """Ordered chromosome layout and global coordinate offsets for one genome track."""

    chrom_order: List[str]
    chrom_lengths: Dict[str, int]
    chrom_offsets: Dict[str, float]
    chrom_flipped: Dict[str, bool]
    total_span: float
    gap_size: float


@dataclass
class PairLayout:
    """Joint optimized chromosome layout for Species A and Species B."""

    track_a: TrackLayout
    track_b: TrackLayout
    crossings_before: int
    crossings_after: int
    flipped_chroms_b: List[str]


def _chrom_lengths_from_bed(bed: pd.DataFrame) -> Dict[str, int]:
    grp = bed.groupby("chr", sort=False)["end"].max()
    return {str(c): int(v) for c, v in grp.items()}


def _select_chroms(
    bed: pd.DataFrame,
    blocks: pd.DataFrame,
    chr_col: str,
    min_genes: int = 5,
    max_chroms: int = 30,
) -> List[str]:
    counts = bed.groupby("chr", sort=False)["gene_id"].count().to_dict()
    lengths = _chrom_lengths_from_bed(bed)
    active = set(blocks[chr_col].astype(str).tolist()) if len(blocks) > 0 else set()

    # Keep chromosomes that either participate in synteny blocks or meet min_genes
    candidates = [str(c) for c, cnt in counts.items() if (str(c) in active) or (int(cnt) >= min_genes)]
    if not candidates:
        candidates = [str(c) for c in lengths.keys()]

    # If too many scaffolds, keep top `max_chroms` prioritizing active synteny anchor weight then length
    if len(candidates) > max_chroms:
        if len(blocks) > 0:
            w_map = blocks.groupby(chr_col)["n_anchors"].sum().to_dict()
        else:
            w_map = {}
        candidates.sort(key=lambda c: (-float(w_map.get(c, 0.0)), -lengths.get(c, 0), natural_chrom_key(c)))
        candidates = candidates[:max_chroms]

    candidates.sort(key=natural_chrom_key)
    return candidates


def _build_track_layout(
    order: List[str],
    lengths: Dict[str, int],
    flipped: Dict[str, bool],
    gap_fraction: float = 0.015,
) -> TrackLayout:
    total_bp = float(sum(lengths.get(c, 1) for c in order))
    # Keep the sum of gaps bounded on assemblies with hundreds of scaffolds.
    gap = total_bp * min(gap_fraction, .24/(len(order)-1)) if len(order)>1 else 0.0
    offsets: Dict[str, float] = {}
    cur = 0.0
    for c in order:
        offsets[c] = cur
        cur += float(lengths.get(c, 1)) + gap
    total_span = max(1.0, cur - gap)
    return TrackLayout(
        chrom_order=list(order),
        chrom_lengths={c: int(lengths.get(c, 1)) for c in order},
        chrom_offsets=offsets,
        chrom_flipped={c: bool(flipped.get(c, False)) for c in order},
        total_span=total_span,
        gap_size=gap,
    )


def map_interval_to_track(
    layout: TrackLayout,
    chrom: str,
    start: float,
    end: float,
) -> Tuple[float, float]:
    """Map genomic interval [start, end] onto normalized [0, 1] global track coordinates."""
    off = layout.chrom_offsets[chrom]
    clen = float(layout.chrom_lengths[chrom])
    if layout.chrom_flipped.get(chrom, False):
        x0 = off + (clen - float(end))
        x1 = off + (clen - float(start))
    else:
        x0 = off + float(start)
        x1 = off + float(end)
    if x0 > x1:
        x0, x1 = x1, x0
    return x0 / layout.total_span, x1 / layout.total_span


def _count_ribbon_crossings(
    blocks: pd.DataFrame,
    order_a: List[str],
    order_b: List[str],
    len_a: Dict[str, int],
    len_b: Dict[str, int],
) -> int:
    """Count anchor-weighted pairwise ribbon crossings between ordered track A and track B."""
    if len(blocks) <= 1:
        return 0
    la = _build_track_layout(order_a, len_a, {})
    lb = _build_track_layout(order_b, len_b, {})
    set_a = set(order_a)
    set_b = set(order_b)

    mids_a: List[float] = []
    mids_b: List[float] = []
    for r in blocks.itertuples(index=False):
        ca = str(r.chr_a)
        cb = str(r.chr_b)
        if ca not in set_a or cb not in set_b:
            continue
        xa0, xa1 = map_interval_to_track(la, ca, float(r.start_a), float(r.end_a))
        xb0, xb1 = map_interval_to_track(lb, cb, float(r.start_b), float(r.end_b))
        mids_a.append(0.5 * (xa0 + xa1))
        mids_b.append(0.5 * (xb0 + xb1))

    n = len(mids_a)
    crossings = 0
    for i in range(n):
        ai, bi = mids_a[i], mids_b[i]
        for j in range(i + 1, n):
            if (ai - mids_a[j]) * (bi - mids_b[j]) < 0.0:
                crossings += 1
    return crossings


def optimize_chromosome_order(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    blocks: pd.DataFrame,
    min_genes: int = 5,
    max_chroms: int = 30,
    auto_order: bool = True,
    auto_flip: bool = True,
    gap_fraction: float = 0.015,
) -> PairLayout:
    """Automatically order and flip chromosomes on Track B to minimize crossings with Track A.

    Uses Sugiyama anchor-weighted barycenter ordering followed by greedy adjacent-swap
    crossing minimization, and flips any Track B chromosome whose anchor-weighted synteny
    orientation is predominantly inverted ('-').
    """
    len_a = _chrom_lengths_from_bed(bed_a)
    len_b = _chrom_lengths_from_bed(bed_b)

    order_a = _select_chroms(bed_a, blocks, "chr_a", min_genes=min_genes, max_chroms=max_chroms)
    init_order_b = _select_chroms(bed_b, blocks, "chr_b", min_genes=min_genes, max_chroms=max_chroms)

    crossings_before = _count_ribbon_crossings(blocks, order_a, init_order_b, len_a, len_b)
    order_b = list(init_order_b)

    layout_a = _build_track_layout(order_a, len_a, {}, gap_fraction=gap_fraction)
    set_a = set(order_a)
    set_b = set(order_b)

    # 1. Barycenter ordering of Track B relative to Track A global midpoints
    if auto_order and len(blocks) > 0 and len(order_b) > 1:
        bary_num: Dict[str, float] = {c: 0.0 for c in order_b}
        bary_den: Dict[str, float] = {c: 0.0 for c in order_b}
        for r in blocks.itertuples(index=False):
            ca = str(r.chr_a)
            cb = str(r.chr_b)
            if ca not in set_a or cb not in set_b:
                continue
            xa0, xa1 = map_interval_to_track(layout_a, ca, float(r.start_a), float(r.end_a))
            w = float(getattr(r, "n_anchors", 1))
            bary_num[cb] += w * 0.5 * (xa0 + xa1)
            bary_den[cb] += w

        order_b.sort(
            key=lambda c: (
                0 if bary_den[c] > 0 else 1,
                (bary_num[c] / bary_den[c]) if bary_den[c] > 0 else 2.0,
                natural_chrom_key(c),
            )
        )

        # Swapping adjacent B tracks only changes crossings between those
        # two tracks. Compare their A midpoints, keeping strict ties unchanged.
        midpoints = {c: [] for c in order_b}
        for r in blocks.itertuples(index=False):
            ca, cb = str(r.chr_a), str(r.chr_b)
            if ca in set_a and cb in set_b:
                start, end = map_interval_to_track(layout_a, ca, float(r.start_a), float(r.end_a))
                midpoints[cb].append((start+end)/2)
        import bisect
        for values in midpoints.values():
            values.sort()
        for _ in range(10):
            improved = False
            for i in range(len(order_b)-1):
                left, right = order_b[i:i+2]
                other = midpoints[right]
                delta = sum(bisect.bisect_left(other,x) - (len(other)-bisect.bisect_right(other,x))
                            for x in midpoints[left])
                if delta>0:
                    order_b[i], order_b[i+1] = right, left
                    improved = True
            if not improved:
                break

    # 2. Automatic orientation flipping for Track B chromosomes dominated by '-' blocks
    flipped_b: Dict[str, bool] = {c: False for c in order_b}
    if auto_flip and len(blocks) > 0:
        plus_w: Dict[str, float] = {c: 0.0 for c in order_b}
        minus_w: Dict[str, float] = {c: 0.0 for c in order_b}
        for r in blocks.itertuples(index=False):
            ca = str(r.chr_a)
            cb = str(r.chr_b)
            if ca not in set_a or cb not in set_b:
                continue
            w = float(getattr(r, "n_anchors", 1))
            if str(getattr(r, "orientation", "+")) == "-":
                minus_w[cb] += w
            else:
                plus_w[cb] += w
        for c in order_b:
            if minus_w[c] > plus_w[c]:
                flipped_b[c] = True

    layout_b = _build_track_layout(order_b, len_b, flipped_b, gap_fraction=gap_fraction)
    crossings_after = _count_ribbon_crossings(blocks, order_a, order_b, len_a, len_b)

    return PairLayout(
        track_a=layout_a,
        track_b=layout_b,
        crossings_before=crossings_before,
        crossings_after=crossings_after,
        flipped_chroms_b=[c for c in order_b if flipped_b[c]],
    )
