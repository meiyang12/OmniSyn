"""Publication-grade macro-synteny ribbon plot (SVG/PDF) with automatic chromosome ordering & flipping."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Sequence

import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.path as mpath
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.analysis.chr_order import PairLayout, map_interval_to_track, optimize_chromosome_order
from omnisyn.plotting.sequence_view import compact_ticks
from omnisyn.plotting.style import CHROM_COLORS, PALETTE, apply_publication_style, get_ks_cmap, save_figure, style_colorbar


def _bezier_ribbon(
    x_top_0: float,
    x_top_1: float,
    y_top: float,
    x_bot_0: float,
    x_bot_1: float,
    y_bot: float,
    invert_twist: bool = False,
) -> mpath.Path:
    """Create a smooth cubic Bézier polygon connecting [x_top_0, x_top_1] to [x_bot_0, x_bot_1]."""
    ym = 0.5 * (y_top + y_bot)
    b0, b1 = (x_bot_1, x_bot_0) if invert_twist else (x_bot_0, x_bot_1)

    verts = [
        (x_top_0, y_top),
        (x_top_1, y_top),
        (x_top_1, ym),
        (b1, ym),
        (b1, y_bot),
        (b0, y_bot),
        (b0, ym),
        (x_top_0, ym),
        (x_top_0, y_top),
    ]
    codes = [
        mpath.Path.MOVETO,
        mpath.Path.LINETO,
        mpath.Path.CURVE4,
        mpath.Path.CURVE4,
        mpath.Path.CURVE4,
        mpath.Path.LINETO,
        mpath.Path.CURVE4,
        mpath.Path.CURVE4,
        mpath.Path.CURVE4,
    ]
    return mpath.Path(verts, codes)


def plot_macro_ribbon(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    blocks: pd.DataFrame,
    out_prefix: str | Path,
    species_a: str = "Species A",
    species_b: str = "Species B",
    color_by: str = "auto",
    ks_col: str = "median_ks",
    ks_vmax: float = 2.0,
    min_anchors_plot: int = 5,
    max_chroms: Optional[int] = None,
    chroms_a: Optional[Sequence[str]] = None,
    chroms_b: Optional[Sequence[str]] = None,
    auto_order: bool = True,
    auto_flip: bool = True,
    flip_b: Optional[Sequence[str]] = None,
    figsize: tuple[float, float] = (12.0, 4.4),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
    total_blocks: Optional[int] = None,
) -> tuple[List[Path], PairLayout]:
    """Render a publication-grade macro-synteny ribbon plot.

    Parameters
    ----------
    color_by : 'auto' (uses Ks if `ks_col` present with finite values, else 'orientation'),
               'orientation', 'ks', or 'chrom'.
    """
    apply_publication_style()
    work_a = bed_a[bed_a["chr"].astype(str).isin(set(chroms_a))].copy() if chroms_a else bed_a
    work_b = bed_b[bed_b["chr"].astype(str).isin(set(chroms_b))].copy() if chroms_b else bed_b
    blk_df = blocks.copy()
    if len(blk_df) > 0 and "n_anchors" in blk_df.columns:
        blk_df = blk_df[blk_df["n_anchors"] >= min_anchors_plot].reset_index(drop=True)

    if len(blk_df):
        blk_df = blk_df[blk_df.chr_a.astype(str).isin(work_a.chr.astype(str))
                        & blk_df.chr_b.astype(str).isin(work_b.chr.astype(str))]
    if max_chroms is None:
        if len(blk_df):
            work_a=work_a[work_a.chr.astype(str).isin(blk_df.chr_a.astype(str))]
            work_b=work_b[work_b.chr.astype(str).isin(blk_df.chr_b.astype(str))]
        max_chroms=max(work_a.chr.nunique(),work_b.chr.nunique(),1)

    layout = optimize_chromosome_order(
        work_a,
        work_b,
        blk_df,
        max_chroms=max_chroms,
        auto_order=auto_order,
        auto_flip=auto_flip,
    )
    if flip_b:
        for cf in flip_b:
            if cf in layout.track_b.chrom_flipped:
                layout.track_b.chrom_flipped[cf] = not layout.track_b.chrom_flipped[cf]

    use_color_mode = color_by.lower()
    if use_color_mode == "auto":
        if len(blk_df) > 0 and ks_col in blk_df.columns and np.any(np.isfinite(blk_df[ks_col]) & (blk_df[ks_col]>=0)):
            use_color_mode = "ks"
        else:
            use_color_mode = "orientation"

    fig, ax = plt.subplots(figsize=figsize)

    y_top = 0.80
    y_bot = 0.22
    bar_h = 0.048

    # Color mapping setup
    cmap = plt.get_cmap(get_ks_cmap())
    norm = mcolors.Normalize(vmin=0.0, vmax=ks_vmax)
    chrom_cmap = plt.get_cmap("tab20")
    chr_a_color = {
        c: (CHROM_COLORS[i] if i < len(CHROM_COLORS) else chrom_cmap(i % 20))
        for i, c in enumerate(layout.track_a.chrom_order)
    }

    set_a = set(layout.track_a.chrom_order)
    set_b = set(layout.track_b.chrom_order)

    if len(blk_df):
        blk_df = blk_df[blk_df.chr_a.astype(str).isin(set_a) & blk_df.chr_b.astype(str).isin(set_b)]
    # Sort blocks by n_anchors ascending so largest blocks render crisply on top
    if len(blk_df) > 0:
        draw_df = blk_df.sort_values("n_anchors", ascending=True)
        for r in draw_df.itertuples(index=False):
            ca = str(r.chr_a)
            cb = str(r.chr_b)
            if ca not in set_a or cb not in set_b:
                continue
            xa0, xa1 = map_interval_to_track(layout.track_a, ca, float(r.start_a), float(r.end_a))
            xb0, xb1 = map_interval_to_track(layout.track_b, cb, float(r.start_b), float(r.end_b))

            is_inv = str(getattr(r, "orientation", "+")) == "-"
            b_is_flipped = layout.track_b.chrom_flipped.get(cb, False)
            # Flipping chrom B untwists '-' blocks and twists '+' blocks
            effective_twist = is_inv ^ b_is_flipped

            if use_color_mode == "ks":
                kval = float(getattr(r, ks_col, np.nan))
                fc = cmap(norm(min(ks_vmax, max(0.0, kval)))) if np.isfinite(kval) and kval>=0 else "#ADB5BD"
                alpha = 0.52
            elif use_color_mode == "chrom":
                fc = chr_a_color[ca]
                alpha = 0.42
            else:
                fc = PALETTE["inverted"] if is_inv else PALETTE["collinear"]
                alpha = 0.46 if is_inv else 0.40

            path = _bezier_ribbon(
                xa0, xa1, y_top - bar_h * 0.5, xb0, xb1, y_bot + bar_h * 0.5, invert_twist=effective_twist
            )
            patch = mpatches.PathPatch(
                path,
                facecolor=fc,
                edgecolor=fc,
                linewidth=0.45,
                alpha=alpha,
                zorder=2,
            )
            ax.add_patch(patch)

    # Draw polished capsule chromosome ideograms with subtle top sheen
    legend_lines = []
    for track, y_pos, base_color, alt_color, label_y_offset, va, sp_name in (
        (layout.track_a, y_top, PALETTE["chr_a"], "#64748B", 0.048, "bottom", species_a),
        (layout.track_b, y_bot, PALETTE["chr_b"], "#7B8C84", -0.048, "top", species_b),
    ):
        # Sequence accessions can be much wider than the corresponding bars.
        n=len(track.chrom_order)
        dense=n>30
        numbered = n>6 and any(len(c)>8 for c in track.chrom_order)
        if dense:
            legend_lines.append(f"{sp_name}   /   {n} sequences in display order; tick labels are sequence indices.")
            for x,k in compact_ticks(track):
                ax.text(x,y_pos+label_y_offset,str(k),fontsize=8,ha="center",va=va,color="#1E293B")
                ax.plot([x,x],[y_pos+label_y_offset*.55,y_pos+label_y_offset*.88],lw=.65,color="#475569")
        elif numbered:
            legend_lines.append(f"{sp_name}    /    sequence order from left to right")
            labels = [f"{i:02}  {c}" + (" (-)" if track.chrom_flipped.get(c) else "")
                      for i, c in enumerate(track.chrom_order, 1)]
            width = max(map(len, labels))
            columns = max(1, int(figsize[0]*10/(width+3)))
            for j in range(0, len(labels), columns):
                legend_lines.append("   ".join(s.ljust(width) for s in labels[j:j+columns]).rstrip())
        for idx, c in enumerate(track.chrom_order):
            x0 = track.chrom_offsets[c] / track.total_span
            w = float(track.chrom_lengths[c]) / track.total_span
            rect = mpatches.FancyBboxPatch(
                (x0, y_pos - bar_h * 0.5),
                w if dense else max(w, 0.002),
                bar_h,
                boxstyle=f"round,pad=0.0,rounding_size={min(.010,w*.32)}",
                facecolor=base_color if idx % 2 == 0 else alt_color,
                edgecolor="#1E293B",
                linewidth=0 if dense else 0.7,
                zorder=4,
            )
            ax.add_patch(rect)
            if dense:
                continue
            # Subtle glossy highlight strip
            ax.add_patch(
                mpatches.Rectangle(
                    (x0 + 0.003, y_pos + bar_h * 0.12),
                    max(w - 0.006, 0.001),
                    bar_h * 0.24,
                    facecolor="#FFFFFF",
                    edgecolor="none",
                    alpha=0.22,
                    zorder=5,
                )
            )
            if numbered:
                ax.text(x0+w/2, y_pos+label_y_offset, f"{idx+1:02}", ha="center", va=va,
                        fontsize=7.5, color="#1E293B", fontweight="bold")
            elif w >= 0.018 or n<=6:
                lbl = f"{c} (-)" if track.chrom_flipped.get(c, False) else c
                ax.text(
                    x0 + 0.5 * w,
                    y_pos + label_y_offset,
                    lbl,
                    ha="center",
                    va=va,
                    fontsize=7.6 if len(track.chrom_order) > 14 else 8.6,
                    fontweight="bold",
                    color="#1E293B",
                    rotation=30 if len(track.chrom_order) > 12 else 0,
                )

        ax.text(
            -0.016,
            y_pos,
            sp_name,
            ha="right",
            va="center",
            fontsize=10.5,
            fontweight="bold",
            fontstyle="italic",
            color="#0F172A",
        )

    if legend_lines:
        ax.text(.02, -.045, "\n".join(legend_lines), transform=ax.transAxes, va="top",
                family="DejaVu Sans Mono", linespacing=1.45, fontsize=7.5, color="#334155")

    # Clean Mb scale bar in bottom-right corner
    ref_total_mb = layout.track_a.total_span / 1e6
    scale_mb = 1.0
    for cand in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        if cand <= ref_total_mb * 0.14:
            scale_mb = cand
    scale_w = (scale_mb * 1e6) / max(1.0, layout.track_a.total_span)
    if scale_w >= 0.025:
        sx1 = 1.0
        sx0 = sx1 - scale_w
        sy = 0.055
        ax.plot([sx0, sx1], [sy, sy], color="#334155", linewidth=1.6, zorder=6)
        ax.plot([sx0, sx0], [sy - 0.012, sy + 0.012], color="#334155", linewidth=1.1, zorder=6)
        ax.plot([sx1, sx1], [sy - 0.012, sy + 0.012], color="#334155", linewidth=1.1, zorder=6)
        ax.text(0.5 * (sx0 + sx1), sy + 0.018, f"{scale_mb:g} Mb (top only)", ha="center", va="bottom", fontsize=7.8, color="#475569")

    # Legend or colorbar
    if use_color_mode == "ks":
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = fig.colorbar(sm, ax=ax, fraction=0.022, pad=0.02, shrink=0.68)
        style_colorbar(cbar, f"Block median $K_s$  (≥{ks_vmax:g} capped; grey: missing)")
    elif use_color_mode == "orientation":
        handles = [
            mpatches.Patch(facecolor=PALETTE["collinear"], alpha=0.6, label="Collinear (+)"),
            mpatches.Patch(facecolor=PALETTE["inverted"], alpha=0.6, label="Inverted (-)"),
        ]
        ax.legend(handles=handles, loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.01))

    total = len(blocks) if total_blocks is None else total_blocks
    plot_title = title or f"Macro-synteny: {species_a} vs {species_b}"
    ordering="link order" if auto_order else "ID order"
    flipped=sum(layout.track_b.chrom_flipped.values())
    ax.text(0, .99, f"{len(blk_df):,} / {total:,} blocks   ·   Independent scales   ·   B: {ordering}, {flipped} reversed for display",
            transform=ax.transAxes,fontsize=8.6,va="top",color="#475569")
    ax.set_title(plot_title, loc="left", pad=16)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(0.02, 0.98)
    ax.axis("off")

    paths = save_figure(fig, out_prefix, formats=formats)
    return paths, layout
