"""Publication-grade multi-species (N >= 2) stacked macro-synteny ribbon plot (SVG/PDF)."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.path as mpath
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.analysis.chr_order import (
    TrackLayout,
    _build_track_layout,
    _chrom_lengths_from_bed,
    _select_chroms,
    map_interval_to_track,
    natural_chrom_key,
)
from omnisyn.plotting.macro_ribbon import _bezier_ribbon
from omnisyn.plotting.style import CHROM_COLORS, PALETTE, apply_publication_style, get_ks_cmap, save_figure, style_colorbar


_SPECIES_TRACK_COLORS = [
    ("#2B4C7E", "#567EBB"),  # Track 0: Deep navy / steel
    ("#3D6B59", "#6B9986"),  # Track 1: Forest sage
    ("#6B4C7A", "#9B7BA8"),  # Track 2: Muted plum
    ("#8C5A3C", "#B88463"),  # Track 3: Warm bronze
    ("#3B6978", "#6B99A8"),  # Track 4: Slate teal
    ("#6C757D", "#9AA3AB"),  # Track 5+: Neutral charcoal
]


def _count_crossings_between_tracks(
    blocks: pd.DataFrame,
    layout_top: TrackLayout,
    layout_bot: TrackLayout,
) -> int:
    if len(blocks) <= 1:
        return 0
    set_t = set(layout_top.chrom_order)
    set_b = set(layout_bot.chrom_order)
    mids_t: List[float] = []
    mids_b: List[float] = []
    for r in blocks.itertuples(index=False):
        ct, cb = str(r.chr_a), str(r.chr_b)
        if ct not in set_t or cb not in set_b:
            continue
        xt0, xt1 = map_interval_to_track(layout_top, ct, float(r.start_a), float(r.end_a))
        xb0, xb1 = map_interval_to_track(layout_bot, cb, float(r.start_b), float(r.end_b))
        mids_t.append(0.5 * (xt0 + xt1))
        mids_b.append(0.5 * (xb0 + xb1))

    n = len(mids_t)
    cross = 0
    for i in range(n):
        ti, bi = mids_t[i], mids_b[i]
        for j in range(i + 1, n):
            if (ti - mids_t[j]) * (bi - mids_b[j]) < 0.0:
                cross += 1
    return cross


def optimize_multi_species_layouts(
    beds: Sequence[pd.DataFrame],
    blocks_list: Sequence[pd.DataFrame],
    chroms_per_species: Optional[Sequence[Optional[Sequence[str]]]] = None,
    min_genes: int = 5,
    max_chroms: int = 30,
    auto_order: bool = True,
    auto_flip: bool = True,
    gap_fraction: float = 0.015,
) -> List[TrackLayout]:
    """Sequentially order and flip chromosomes across N >= 2 species to minimize all-layer crossings."""
    n_sp = len(beds)
    if n_sp < 2:
        raise ValueError("Multi-species layout requires at least 2 species.")
    if len(blocks_list) != n_sp - 1:
        raise ValueError(f"Expected {n_sp - 1} pairwise block tables for {n_sp} species, got {len(blocks_list)}.")

    layouts: List[TrackLayout] = []

    # Track 0 (top reference species)
    len0 = _chrom_lengths_from_bed(beds[0])
    if chroms_per_species and chroms_per_species[0]:
        order0 = [c for c in chroms_per_species[0] if c in len0]
    else:
        order0 = _select_chroms(beds[0], blocks_list[0], "chr_a", min_genes=min_genes, max_chroms=max_chroms)
    layouts.append(_build_track_layout(order0, len0, {}, gap_fraction=gap_fraction))

    # Propagate ordering and orientation flipping down Tracks 1 .. N-1
    for t in range(1, n_sp):
        prev_layout = layouts[t - 1]
        blk = blocks_list[t - 1]
        len_t = _chrom_lengths_from_bed(beds[t])

        if chroms_per_species and chroms_per_species[t]:
            order_t = [c for c in chroms_per_species[t] if c in len_t]
        else:
            order_t = _select_chroms(beds[t], blk, "chr_b", min_genes=min_genes, max_chroms=max_chroms)

        set_prev = set(prev_layout.chrom_order)
        set_curr = set(order_t)

        if auto_order and len(blk) > 0 and len(order_t) > 1:
            bary_num: Dict[str, float] = {c: 0.0 for c in order_t}
            bary_den: Dict[str, float] = {c: 0.0 for c in order_t}
            for r in blk.itertuples(index=False):
                ca, cb = str(r.chr_a), str(r.chr_b)
                if ca not in set_prev or cb not in set_curr:
                    continue
                xa0, xa1 = map_interval_to_track(prev_layout, ca, float(r.start_a), float(r.end_a))
                w = float(getattr(r, "n_anchors", 1))
                bary_num[cb] += w * 0.5 * (xa0 + xa1)
                bary_den[cb] += w

            order_t.sort(
                key=lambda c: (
                    0 if bary_den[c] > 0 else 1,
                    (bary_num[c] / bary_den[c]) if bary_den[c] > 0 else 2.0,
                    natural_chrom_key(c),
                )
            )

            # Adjacent swap crossing refinement
            cur_layout = _build_track_layout(order_t, len_t, {}, gap_fraction=gap_fraction)
            cur_cross = _count_crossings_between_tracks(blk, prev_layout, cur_layout)
            improved = True
            passes = 0
            while improved and passes < 10:
                improved = False
                passes += 1
                for i in range(len(order_t) - 1):
                    order_t[i], order_t[i + 1] = order_t[i + 1], order_t[i]
                    cand_layout = _build_track_layout(order_t, len_t, {}, gap_fraction=gap_fraction)
                    cand_cross = _count_crossings_between_tracks(blk, prev_layout, cand_layout)
                    if cand_cross < cur_cross:
                        cur_cross = cand_cross
                        improved = True
                    else:
                        order_t[i], order_t[i + 1] = order_t[i + 1], order_t[i]

        # Propagate orientation flipping relative to parent track's flipped state
        flipped_t: Dict[str, bool] = {c: False for c in order_t}
        if auto_flip and len(blk) > 0:
            same_w: Dict[str, float] = {c: 0.0 for c in order_t}
            opp_w: Dict[str, float] = {c: 0.0 for c in order_t}
            for r in blk.itertuples(index=False):
                ca, cb = str(r.chr_a), str(r.chr_b)
                if ca not in set_prev or cb not in set_curr:
                    continue
                w = float(getattr(r, "n_anchors", 1))
                is_inv = str(getattr(r, "orientation", "+")) == "-"
                parent_flipped = prev_layout.chrom_flipped.get(ca, False)
                # Effective twist if Track t is NOT flipped is (is_inv ^ parent_flipped)
                if is_inv ^ parent_flipped:
                    opp_w[cb] += w
                else:
                    same_w[cb] += w
            for c in order_t:
                if opp_w[c] > same_w[c]:
                    flipped_t[c] = True

        layouts.append(_build_track_layout(order_t, len_t, flipped_t, gap_fraction=gap_fraction))

    return layouts


def plot_multi_macro_ribbon(
    beds: Sequence[pd.DataFrame],
    blocks_list: Sequence[pd.DataFrame],
    species_names: Sequence[str],
    out_prefix: str | Path,
    color_by: str = "chrom",
    highlight_chrom: Optional[str] = None,
    ks_col: str = "median_ks",
    ks_vmax: float = 2.0,
    min_anchors_plot: int = 5,
    max_chroms: int = 30,
    chroms_per_species: Optional[Sequence[Optional[Sequence[str]]]] = None,
    auto_order: bool = True,
    auto_flip: bool = True,
    figsize: Optional[Tuple[float, float]] = None,
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> Tuple[List[Path], List[TrackLayout]]:
    """Render a publication-grade multi-species (N >= 2) stacked macro-synteny karyotype plot.

    Parameters
    ----------
    color_by :
      - 'chrom' (default): assigns each top-track reference chromosome a distinct color and
        propagates dominant ancestral chromosome colors through all lower tracks (highlights
        chromosomal fusions, fissions, and ancestral linkage groups!).
      - 'orientation': teal for collinear (+), coral for inverted (-).
      - 'ks': continuous block median Ks colormap across all adjacent species layers.
    highlight_chrom : optional chromosome name on Track 0 to spotlight across all species
      while dimming non-focal ribbons to soft gray.
    """
    apply_publication_style()
    n_sp = len(beds)
    if len(species_names) != n_sp:
        raise ValueError("species_names length must match beds length.")

    filtered_blocks: List[pd.DataFrame] = []
    for blk in blocks_list:
        df = blk.copy()
        if len(df) > 0 and "n_anchors" in df.columns:
            df = df[df["n_anchors"] >= min_anchors_plot].reset_index(drop=True)
        filtered_blocks.append(df)

    if chroms_per_species is None and all(len(df) for df in filtered_blocks):
        chroms_per_species = []
        for i, bed in enumerate(beds):
            linked = set(filtered_blocks[i-1].chr_b.astype(str)) if i else set()
            if i < n_sp - 1:
                linked.update(filtered_blocks[i].chr_a.astype(str))
            names = bed["chr"].astype(str).value_counts()
            chroms_per_species.append([c for c in names.index if c in linked][:max_chroms])
    layouts = optimize_multi_species_layouts(
        beds=beds,
        blocks_list=filtered_blocks,
        chroms_per_species=chroms_per_species,
        max_chroms=max_chroms,
        auto_order=auto_order,
        auto_flip=auto_flip,
    )

    if figsize is None:
        figsize = (13.0, max(4.2, 2.05 * n_sp))

    fig, ax = plt.subplots(figsize=figsize)

    # Vertical positions evenly spaced from top (0.90) to bottom (0.10)
    y_positions = np.linspace(0.90, 0.10, n_sp)
    bar_h = min(0.042, 0.22 / n_sp)

    # Build ancestral chromosome color propagation from Track 0 downward
    # Map (track_idx, chrom_name) -> root Track-0 chromosome name
    ancestral_map: Dict[Tuple[int, str], str] = {}
    for c0 in layouts[0].chrom_order:
        ancestral_map[(0, c0)] = c0

    for t in range(1, n_sp):
        blk = filtered_blocks[t - 1]
        # For each chrom on Track t, inherit the root Track-0 chrom contributing the most anchors
        votes: Dict[str, Dict[str, float]] = {}
        for r in blk.itertuples(index=False):
            ca, cb = str(r.chr_a), str(r.chr_b)
            root_c = ancestral_map.get((t - 1, ca))
            if root_c is None:
                continue
            w = float(getattr(r, "n_anchors", 1))
            votes.setdefault(cb, {})[root_c] = votes.get(cb, {}).get(root_c, 0.0) + w
        for ct in layouts[t].chrom_order:
            if ct in votes and votes[ct]:
                ancestral_map[(t, ct)] = max(votes[ct].items(), key=lambda kv: kv[1])[0]
            else:
                ancestral_map[(t, ct)] = ct

    # Use active theme's chromosome color palette (fallback to tab20 beyond length)
    tab20 = plt.get_cmap("tab20")
    root_colors: Dict[str, object] = {}
    for i, c0 in enumerate(layouts[0].chrom_order):
        root_colors[c0] = CHROM_COLORS[i] if i < len(CHROM_COLORS) else tab20(i % 20)

    ks_cmap = plt.get_cmap(get_ks_cmap())
    ks_norm = mcolors.Normalize(vmin=0.0, vmax=ks_vmax)
    use_mode = color_by.lower()

    # Draw ribbons layer by layer between Track t and Track t+1
    for t in range(n_sp - 1):
        lt = layouts[t]
        lb = layouts[t + 1]
        y_top = float(y_positions[t]) - bar_h * 0.5
        y_bot = float(y_positions[t + 1]) + bar_h * 0.5
        set_t = set(lt.chrom_order)
        set_b = set(lb.chrom_order)
        blk = filtered_blocks[t]

        if len(blk) == 0:
            continue

        draw_df = blk.sort_values("n_anchors", ascending=True)
        for r in draw_df.itertuples(index=False):
            ca, cb = str(r.chr_a), str(r.chr_b)
            if ca not in set_t or cb not in set_b:
                continue
            xa0, xa1 = map_interval_to_track(lt, ca, float(r.start_a), float(r.end_a))
            xb0, xb1 = map_interval_to_track(lb, cb, float(r.start_b), float(r.end_b))

            is_inv = str(getattr(r, "orientation", "+")) == "-"
            effective_twist = is_inv ^ lt.chrom_flipped.get(ca, False) ^ lb.chrom_flipped.get(cb, False)

            root_c = ancestral_map.get((t, ca), ca)
            is_spotlight = (highlight_chrom is None) or (root_c == highlight_chrom)

            if not is_spotlight:
                fc = "#CBD5E1"
                alpha = 0.20
                zord = 1
            elif use_mode == "ks":
                kval = float(getattr(r, ks_col, np.nan))
                fc = ks_cmap(ks_norm(min(ks_vmax, max(0.0, kval)))) if np.isfinite(kval) else "#94A3B8"
                alpha = 0.55
                zord = 2
            elif use_mode == "orientation":
                fc = PALETTE["inverted"] if is_inv else PALETTE["collinear"]
                alpha = 0.48 if is_inv else 0.42
                zord = 2
            else:
                fc = root_colors.get(root_c, "#94A3B8")
                alpha = 0.56 if highlight_chrom else 0.44
                zord = 3 if highlight_chrom else 2

            path = _bezier_ribbon(xa0, xa1, y_top, xb0, xb1, y_bot, invert_twist=effective_twist)
            ax.add_patch(
                mpatches.PathPatch(path, facecolor=fc, edgecolor=fc, linewidth=0.3, alpha=alpha, zorder=zord)
            )

    sequence_key=[]
    # Draw chromosome ideograms on every track
    for t in range(n_sp):
        lt = layouts[t]
        y_pos = float(y_positions[t])
        c_even, c_odd = _SPECIES_TRACK_COLORS[t % len(_SPECIES_TRACK_COLORS)]

        dense=len(lt.chrom_order)>12 and max(map(len,lt.chrom_order))>5
        if dense:
            sequence_key.append(species_names[t]+"  ·  "+str(len(lt.chrom_order))+"/"+str(beds[t]["chr"].nunique())+" sequences shown (left to right)")
            entries=[f"{j+1}: {chrom}"+(" (−)" if lt.chrom_flipped.get(chrom,False) else "") for j,chrom in enumerate(lt.chrom_order)]
            sequence_key.extend("     ".join(entries[j:j+5]) for j in range(0,len(entries),5))
        for idx, c in enumerate(lt.chrom_order):
            x0 = lt.chrom_offsets[c] / lt.total_span
            w = float(lt.chrom_lengths[c]) / lt.total_span

            if use_mode == "chrom" and t == 0:
                bar_col = root_colors.get(c, c_even)
                if highlight_chrom and c != highlight_chrom:
                    bar_col = "#CBD5E1"
            else:
                bar_col = c_even if idx % 2 == 0 else c_odd

            rect = mpatches.FancyBboxPatch(
                (x0, y_pos - bar_h * 0.5),
                max(w, 0.002),
                bar_h,
                boxstyle=f"round,pad=0.0,rounding_size={min(.008,w*.32)}",
                facecolor=bar_col,
                edgecolor="#1E293B",
                linewidth=0.68,
                zorder=5,
            )
            ax.add_patch(rect)
            ax.add_patch(
                mpatches.Rectangle(
                    (x0 + 0.0025, y_pos + bar_h * 0.14),
                    max(w - 0.005, 0.001),
                    bar_h * 0.22,
                    facecolor="#FFFFFF",
                    edgecolor="none",
                    alpha=0.20,
                    zorder=5,
                )
            )

            if dense:
                ax.text(x0+w/2,y_pos,str(idx+1),ha="center",va="center",fontsize=6.2,color="white",zorder=7)
            elif w >= 0.022:
                lbl = f"{c} (-)" if lt.chrom_flipped.get(c, False) else c
                # Top track labels above bar; bottom track below; middle tracks neatly centered inside/above
                if t == 0:
                    ly, va, col_txt = y_pos + bar_h * 0.72, "bottom", "#111827"
                elif t == n_sp - 1:
                    ly, va, col_txt = y_pos - bar_h * 0.72, "top", "#111827"
                else:
                    ly, va, col_txt = y_pos, "center", "#FFFFFF"
                ax.text(
                    x0 + 0.5 * w,
                    ly,
                    lbl,
                    ha="center",
                    va=va,
                    fontsize=7.2 if len(lt.chrom_order) > 12 else 8.0,
                    fontweight="bold" if (0 < t < n_sp - 1) else "normal",
                    color=col_txt,
                    zorder=6,
                )

        ax.text(
            -0.015,
            y_pos,
            species_names[t],
            ha="right",
            va="center",
            fontsize=10.0,
            fontweight="bold",
            fontstyle="italic",
            color="#111827",
        )

    # Clean Mb scale bar in bottom-right corner
    ref_total_mb = layouts[0].total_span / 1e6
    scale_mb = 1.0
    for cand in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        if cand <= ref_total_mb * 0.12:
            scale_mb = cand
    scale_w = (scale_mb * 1e6) / max(1.0, layouts[0].total_span)
    if scale_w >= 0.025:
        sx1 = 1.0
        sx0 = sx1 - scale_w
        sy = 0.022
        ax.plot([sx0, sx1], [sy, sy], color="#334155", linewidth=1.5, zorder=6)
        ax.plot([sx0, sx0], [sy - 0.009, sy + 0.009], color="#334155", linewidth=1.0, zorder=6)
        ax.plot([sx1, sx1], [sy - 0.009, sy + 0.009], color="#334155", linewidth=1.0, zorder=6)
        ax.text(0.5 * (sx0 + sx1), sy + 0.014, f"{scale_mb:g} Mb (top only)", ha="center", va="bottom", fontsize=7.6, color="#475569")

    # Legend / colorbar
    if use_mode == "ks":
        sm = plt.cm.ScalarMappable(cmap=ks_cmap, norm=ks_norm)
        sm.set_array([])
        cbar = fig.colorbar(sm, ax=ax, fraction=0.022, pad=0.02, shrink=0.68)
        style_colorbar(cbar, f"Block median $K_s$  (≥{ks_vmax:g} capped; grey: missing)")
    elif use_mode == "orientation":
        handles = [
            mpatches.Patch(facecolor=PALETTE["collinear"], alpha=0.6, label="Collinear (+)"),
            mpatches.Patch(facecolor=PALETTE["inverted"], alpha=0.6, label="Inverted (-)"),
        ]
        ax.legend(handles=handles, loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.04))

    visible = sum(int((df.chr_a.astype(str).isin(layouts[i].chrom_order) &
                       df.chr_b.astype(str).isin(layouts[i+1].chrom_order)).sum())
                  for i,df in enumerate(filtered_blocks) if len(df))
    default_title = f"Linked sequences  |  {visible}/{sum(map(len,blocks_list))} blocks  ·  Independent scales  ·  (−) reversed"
    ax.set_title(title or default_title, loc="left", pad=16)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(0.01, 0.99)
    ax.axis("off")

    if sequence_key:
        ax.text(0,-.025,"\n".join(sequence_key),transform=ax.transAxes,va="top",fontsize=7.5,
                linespacing=1.45,color="#475569")
    paths = save_figure(fig, out_prefix, formats=formats)
    return paths, layouts
