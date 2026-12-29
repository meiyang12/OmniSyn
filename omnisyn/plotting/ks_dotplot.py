"""Publication-grade Ks-colored whole-genome synteny dotplot (SVG/PDF)."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Sequence

import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.analysis.chr_order import PairLayout, map_interval_to_track, optimize_chromosome_order
from omnisyn.plotting.sequence_view import compact_ticks
from omnisyn.plotting.style import PALETTE, apply_publication_style, get_ks_cmap, save_figure, style_colorbar


def plot_ks_dotplot(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    blocks: pd.DataFrame,
    anchors: pd.DataFrame,
    out_prefix: str | Path,
    species_a: str = "Species A",
    species_b: str = "Species B",
    ks_col: str = "ks_yn00",
    ks_vmax: float = 2.0,
    max_chroms: Optional[int] = None,
    auto_order: bool = True,
    auto_flip: bool = False,
    dot_size: float = 6.0,
    figsize: tuple[float, float] = (7.2, 6.6),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
    total_anchors: Optional[int] = None,
    chroms_a: Optional[Sequence[str]] = None,
    chroms_b: Optional[Sequence[str]] = None,
) -> tuple[List[Path], PairLayout]:
    """Render a whole-genome synteny dotplot colored by Ks (or anchor source/orientation fallback)."""
    apply_publication_style()

    if chroms_a:
        bed_a=bed_a[bed_a.chr.astype(str).isin(chroms_a)]
    if chroms_b:
        bed_b=bed_b[bed_b.chr.astype(str).isin(chroms_b)]
    if len(blocks):
        blocks=blocks[blocks.chr_a.astype(str).isin(bed_a.chr.astype(str))
                      & blocks.chr_b.astype(str).isin(bed_b.chr.astype(str))]
    if max_chroms is None:
        if len(blocks):
            bed_a=bed_a[bed_a.chr.astype(str).isin(blocks.chr_a.astype(str))]
            bed_b=bed_b[bed_b.chr.astype(str).isin(blocks.chr_b.astype(str))]
        max_chroms=max(bed_a.chr.nunique(),bed_b.chr.nunique(),1)
    layout = optimize_chromosome_order(
        bed_a,
        bed_b,
        blocks,
        max_chroms=max_chroms,
        auto_order=auto_order,
        auto_flip=auto_flip,
        gap_fraction=0.0,
    )

    fig, ax = plt.subplots(figsize=figsize)

    set_a = set(layout.track_a.chrom_order)
    set_b = set(layout.track_b.chrom_order)

    # Merge block median_ks onto anchors if per-anchor ks_col is missing
    anc_df = anchors.copy()
    has_ks = False
    use_ks_col = ks_col
    if len(anc_df) > 0:
        if ks_col in anc_df.columns and np.any(np.isfinite(anc_df[ks_col]) & (anc_df[ks_col]>=0)):
            has_ks = True
        elif "median_ks" in blocks.columns and "block_id" in anc_df.columns:
            anc_df["median_ks"] = anc_df.block_id.map(blocks.set_index("block_id").median_ks)
            if np.any(np.isfinite(anc_df["median_ks"]) & (anc_df["median_ks"]>=0)):
                has_ks = True
                use_ks_col = "median_ks"

    xs: List[float] = []
    ys: List[float] = []
    vals: List[float] = []
    srcs: List[str] = []

    for r in anc_df.itertuples(index=False):
        ca = str(r.chr_a)
        cb = str(r.chr_b)
        if ca not in set_a or cb not in set_b:
            continue
        xa0, xa1 = map_interval_to_track(layout.track_a, ca, float(r.start_a), float(r.end_a))
        xb0, xb1 = map_interval_to_track(layout.track_b, cb, float(r.start_b), float(r.end_b))
        xs.append(0.5 * (xa0 + xa1))
        ys.append(0.5 * (xb0 + xb1))
        vals.append(float(getattr(r, use_ks_col, np.nan)) if has_ks else np.nan)
        srcs.append(str(getattr(r, "source", "seq")))

    x_arr = np.array(xs, dtype=np.float64)
    y_arr = np.array(ys, dtype=np.float64)

    if len(x_arr) > 0:
        if len(x_arr)>3000:
            dot_size *= .58
        if has_ks:
            v_arr = np.array(vals, dtype=np.float64)
            valid = np.isfinite(v_arr) & (v_arr >= 0)
            if np.any(~valid):
                ax.scatter(
                    x_arr[~valid], y_arr[~valid],
                    s=dot_size * 0.65, c="#94A3B8", alpha=0.65, linewidths=0, zorder=2,
                )
            sc = ax.scatter(
                x_arr[valid],
                y_arr[valid],
                c=v_arr[valid],
                cmap=get_ks_cmap(),
                vmin=0.0,
                vmax=ks_vmax,
                s=dot_size,
                alpha=0.85,
                linewidths=0,
                zorder=3,
            )
            cbar = fig.colorbar(sc, ax=ax, extend="max" if (v_arr[valid]>ks_vmax).any() else "neither", fraction=0.036, pad=0.03, shrink=0.82)
            kind = {"median_ks":"Block median", "ks_yn00":"Approx. YN00", "ks_ng86":"NG86"}.get(use_ks_col, use_ks_col)
            style_colorbar(cbar, f"{kind} $K_s$")
            ax.text(0, 1.012, f"{valid.sum():,} valid   ·   {(~valid).sum():,} unavailable (grey)   ·   {(v_arr[valid]>ks_vmax).sum():,} above {ks_vmax:g}",
                    transform=ax.transAxes, ha="left", fontsize=8.5)
        else:
            src_arr = np.array(srcs)
            is_3di = src_arr == "3di"
            if np.any(~is_3di):
                ax.scatter(
                    x_arr[~is_3di], y_arr[~is_3di],
                    s=dot_size, c=PALETTE["seq"], alpha=0.8, linewidths=0, label="Sequence anchors", zorder=3,
                )
            if np.any(is_3di):
                ax.scatter(
                    x_arr[is_3di], y_arr[is_3di],
                    s=dot_size * 1.25, c=PALETTE["3di_accent"], alpha=0.9, linewidths=0, label="3Di structural anchors", zorder=4,
                )
            if np.any(is_3di):
                ax.legend(loc="upper left", markerscale=1.6)

    # Dense assemblies: avoid the Cartesian checkerboard and nearly solid grid.
    dense=max(len(set_a),len(set_b))>30
    def axis_marks(track, vertical):
        order=track.chrom_order
        n=len(order)
        marks=compact_ticks(track,.065 if vertical else .05) if n>30 else [
            ((track.chrom_offsets[c]+track.chrom_lengths[c]/2)/track.total_span,i+1)
            for i,c in enumerate(order)]
        ticks,names=[],[]
        for x,k in marks:
            c=order[k-1]
            start=track.chrom_offsets[c]/track.total_span
            if not dense or n<=30:
                draw=ax.axvline if vertical else ax.axhline
                draw(start,color="#CBD5E1",linewidth=.55,linestyle="--",zorder=1)
                if k%2==0:
                    span=ax.axvspan if vertical else ax.axhspan
                    span(start,start+float(track.chrom_lengths[c])/track.total_span,
                         color="#F1F5F9",alpha=.5,zorder=0,lw=0)
            ticks.append(x)
            names.append(str(k) if n>30 else (c+" (-)" if track.chrom_flipped.get(c) else c))
        return ticks,names
    x_ticks,x_labels=axis_marks(layout.track_a,True)
    y_ticks,y_labels=axis_marks(layout.track_b,False)

    # Cluster only tick labels, never point coordinates or chromosome boundaries.
    def compact(ticks, labels, gap):
        centers, names = [], []
        start = 0
        for end in range(1, len(ticks)+1):
            if end < len(ticks) and ticks[end]-ticks[end-1] < gap and ticks[end]-ticks[start] < gap:
                continue
            centers.append((ticks[start]+ticks[end-1])/2)
            names.append(labels[start] if end-start==1 else f"{end-start} seq.")
            start = end
        return centers,names
    xt,xl=compact(x_ticks,x_labels,.045)
    yt,yl=compact(y_ticks,y_labels,.038)
    def single_scale(track,label,ticks,labels):
        if len(track.chrom_order)!=1:
            return label,ticks,labels
        from matplotlib.ticker import MaxNLocator
        c=track.chrom_order[0]
        length=track.chrom_lengths[c]
        divisor,unit=(1e6,"Mb") if length>=1e6 else ((1e3,"kb") if length>=1e3 else (1,"bp"))
        scale=length/divisor
        values=MaxNLocator(nbins=6,integer=unit=="bp").tick_values(0,scale)
        values=values[(values>=0)&(values<=scale)]
        ratios=values/scale
        if track.chrom_flipped[c]:
            ratios=1-ratios
        return f"{label}   /   {c} ({unit})",ratios,[f"{v:g}" for v in values]
    label_a,xt,xl=single_scale(layout.track_a,species_a,xt,xl)
    label_b,yt,yl=single_scale(layout.track_b,species_b,yt,yl)
    ax.set_xticks(xt,xl,rotation=65 if len(set_a)>1 else 0,ha="right" if len(set_a)>1 else "center",fontsize=8)
    ax.set_yticks(yt,yl,fontsize=8)
    notes = []
    total=len(anchors) if total_anchors is None else total_anchors
    notes.append(f"Showing {len(xs):,} of {total:,} anchors   ·   Sequence counts: A {len(set_a)}, B {len(set_b)}")
    ordering="ordered by links to A" if auto_order else "sorted by sequence ID"
    orient="native orientation" if not auto_flip else f"{len(layout.flipped_chroms_b)} reversed"
    notes.append(f"B: {ordering}; {orient}.")
    if dense:
        axes=" and ".join(k for k,s in [("A",set_a),("B",set_b)] if len(s)>30)
        notes.append(f"{axes}: ticks mark sequence indices in display order, not genomic distances.")
    if len(xt)<len(x_ticks) or len(yt)<len(y_ticks):
        notes.append("Crowded ticks grouped by sequence count; anchor positions unchanged.")
    if notes:
        ax.text(0, -.16 if max(map(len,xl),default=0)<7 else -.23, "\n".join(notes), va="top", transform=ax.transAxes, fontsize=7, color="#475569")
    ax.set_xlim(-.005, 1.005)
    ax.set_ylim(-.005, 1.005)
    ax.set_xlabel(label_a, fontstyle="italic", fontweight="bold")
    ax.set_ylabel(label_b, fontstyle="italic", fontweight="bold")
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    ax.set_title(title or f"Synteny dotplot: {species_a} vs {species_b}", pad=24)

    paths = save_figure(fig, out_prefix, formats=formats)
    return paths, layout
