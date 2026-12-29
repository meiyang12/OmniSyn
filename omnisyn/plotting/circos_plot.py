"""Nature/Cell-grade circular genome (Circos) plot using radial-tangent cubic Bézier chords & smooth polar tracks."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.path as mpath
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from omnisyn.analysis.chr_order import _chrom_lengths_from_bed, _select_chroms
from omnisyn.io.fasta import read_fasta
from omnisyn.plotting.style import (
    PALETTE,
    apply_publication_style,
    save_figure,
    style_colorbar, get_ks_cmap,
)

# Harmonious, low-saturation editorial ideogram palette (Nature / Molecular Plant inspired)
_EDITORIAL_CHR_COLORS = [
    "#4E79A7",  # Dusty steel blue
    "#6B9AC4",  # Soft cerulean
    "#59A14F",  # Muted botanical green
    "#76B7B2",  # Seafoam teal
    "#E19D5B",  # Warm sand ochre
    "#D3725B",  # Soft terracotta
    "#9C759F",  # Dusty lavender-plum
    "#8D99AE",  # Cool slate gray
    "#B07AA1",  # Muted mauve
    "#7A9A7E",  # Sage olive
    "#C88A78",  # Clay rose
    "#6D7F97",  # Slate denim
]


def _arc_points(theta0: float, theta1: float, radius: float, n_pts: int = 48) -> np.ndarray:
    thetas = np.linspace(theta0, theta1, max(4, n_pts))
    return np.column_stack([radius * np.cos(thetas), radius * np.sin(thetas)])


def _annular_sector_polygon(theta0: float, theta1: float, r_in: float, r_out: float, n_pts: int = 48) -> np.ndarray:
    outer = _arc_points(theta0, theta1, r_out, n_pts=n_pts)
    inner = _arc_points(theta1, theta0, r_in, n_pts=n_pts)
    return np.vstack([outer, inner])


def _radial_cubic_chord_path(
    a0: float,
    a1: float,
    b0: float,
    b1: float,
    r_chord: float,
) -> mpath.Path:
    """Create a circlize-grade filled ribbon using radial-tangent cubic Bézier curves (CURVE4).

    Every edge leaves its anchor strictly perpendicular to the circle rim toward the center,
    eliminating kinks, pinches, and self-intersections for both adjacent and opposite chromosomes.
    """
    # Compute shortest angular separation between midpoints to scale radial control depth smoothly
    mid_a = 0.5 * (a0 + a1)
    mid_b = 0.5 * (b0 + b1)
    ang_sep = abs(((mid_a - mid_b + math.pi) % (2.0 * math.pi)) - math.pi)
    # Nearby arcs use shallower control radius (~0.52*r), opposite arcs pull gracefully near center (~0.18*r)
    ctrl_scale = 0.56 - 0.40 * (ang_sep / math.pi)
    r_ctrl = r_chord * max(0.14, min(0.60, ctrl_scale))

    def _pt(th: float, rad: float) -> Tuple[float, float]:
        return (rad * math.cos(th), rad * math.sin(th))

    arc_a = _arc_points(a0, a1, r_chord, n_pts=max(8, int(abs(a1 - a0) * 60)))
    arc_b = _arc_points(b0, b1, r_chord, n_pts=max(8, int(abs(b1 - b0) * 60)))

    verts: List[Tuple[float, float]] = [(float(arc_a[0, 0]), float(arc_a[0, 1]))]
    codes: List[int] = [mpath.Path.MOVETO]

    # Rim arc along interval A (a0 -> a1)
    for pt in arc_a[1:]:
        verts.append((float(pt[0]), float(pt[1])))
        codes.append(mpath.Path.LINETO)

    # Cubic Bézier curve from a1 -> b0 with strict radial tangents
    verts.append(_pt(a1, r_ctrl))
    codes.append(mpath.Path.CURVE4)
    verts.append(_pt(b0, r_ctrl))
    codes.append(mpath.Path.CURVE4)
    verts.append((float(arc_b[0, 0]), float(arc_b[0, 1])))
    codes.append(mpath.Path.CURVE4)

    # Rim arc along interval B (b0 -> b1)
    for pt in arc_b[1:]:
        verts.append((float(pt[0]), float(pt[1])))
        codes.append(mpath.Path.LINETO)

    # Cubic Bézier curve from b1 -> a0 with strict radial tangents
    verts.append(_pt(b1, r_ctrl))
    codes.append(mpath.Path.CURVE4)
    verts.append(_pt(a0, r_ctrl))
    codes.append(mpath.Path.CURVE4)
    verts.append((float(arc_a[0, 0]), float(arc_a[0, 1])))
    codes.append(mpath.Path.CURVE4)

    verts.append((float(arc_a[0, 0]), float(arc_a[0, 1])))
    codes.append(mpath.Path.CLOSEPOLY)
    return mpath.Path(verts, codes)


def _nice_tick_step_mb(total_bp: float, n_chr: int) -> float:
    avg_mb = (total_bp / max(1, n_chr)) / 1e6
    for step in (0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        if avg_mb / step <= 3.8:
            return step
    return 100.0


def _draw_polar_smooth_area(
    ax: plt.Axes,
    thetas: np.ndarray,
    values_norm: np.ndarray,
    r_in: float,
    r_out: float,
    line_color: str,
    fill_color: str,
    fill_alpha: float = 0.32,
    linewidth: float = 0.95,
    zorder: int = 3,
) -> None:
    """Draw a crisp smooth polar area/spline curve inside an annular track [r_in, r_out]."""
    radii = r_in + np.clip(values_norm, 0.0, 1.0) * (r_out - r_in)
    xs_top = radii * np.cos(thetas)
    ys_top = radii * np.sin(thetas)
    xs_bot = r_in * np.cos(thetas[::-1])
    ys_bot = r_in * np.sin(thetas[::-1])

    poly_xy = np.column_stack([np.concatenate([xs_top, xs_bot]), np.concatenate([ys_top, ys_bot])])
    ax.add_patch(
        mpatches.Polygon(poly_xy, closed=True, facecolor=fill_color, edgecolor="none", alpha=fill_alpha, zorder=zorder)
    )
    ax.plot(xs_top, ys_top, color=line_color, linewidth=linewidth, solid_capstyle="round", zorder=zorder + 0.5)


def _load_repeat_intervals(repeat_path: str | Path) -> Dict[str, np.ndarray]:
    """Load repeat/TE feature midpoints per chromosome from BED, GFF3, or RepeatMasker .out."""
    p = Path(repeat_path)
    if not p.exists():
        raise FileNotFoundError(f"Repeat/TE track file not found: {p}")
    mids_by_chr: Dict[str, List[float]] = {}
    with open(p, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("SW") or s.startswith("score"):
                continue
            parts = s.split("\t")
            if len(parts) >= 9 and parts[3].isdigit() and parts[4].isdigit():
                # GFF / GFF3 format
                chrom, st, en = parts[0], int(parts[3]), int(parts[4])
            elif len(parts) >= 3 and parts[1].isdigit() and parts[2].isdigit():
                # BED format
                chrom, st, en = parts[0], int(parts[1]), int(parts[2])
            else:
                # RepeatMasker .out whitespace format: col 4=chrom, col 5=start, col 6=end
                wparts = s.split()
                if len(wparts) >= 7 and wparts[5].isdigit() and wparts[6].isdigit():
                    chrom, st, en = wparts[4], int(wparts[5]), int(wparts[6])
                else:
                    continue
            mids_by_chr.setdefault(chrom, []).append(0.5 * (st + en))
    return {c: np.array(v, dtype=np.float64) for c, v in mids_by_chr.items()}


def plot_circos_wgd(
    bed: pd.DataFrame,
    blocks: pd.DataFrame,
    out_prefix: str | Path,
    species_name: str = "Focal Genome",
    genome_fa: Optional[str | Path] = None,
    repeat_track: Optional[str | Path] = None,
    color_by: str = "auto",
    ks_col: str = "median_ks",
    ks_vmax: float = 2.0,
    ks_cmap_override: Optional[str] = None,
    min_anchors_plot: int = 5,
    max_chroms: int = 24,
    chroms: Optional[Sequence[str]] = None,
    density_bins: int = 420,
    show_gene_density: bool = True,
    show_secondary_track: bool = True,
    figsize: tuple[float, float] = (10.4, 8.6),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> List[Path]:
    """Render a Nature/Molecular Plant-grade circular genome (Circos) plot.

    Concentric tracks (outer -> inner):
      a) Editorial muted chromosome ideograms with fine major/minor Mb ticks
      b) High-resolution smooth polar gene density area curve (with concentric gridlines)
      c) Smooth GC% content curve (if `genome_fa` provided) OR fine-grained gene density heatmap strip
      d) Radial-tangent cubic Bézier (CURVE4) synteny ribbons colored by Ks / orientation / chrom
    """
    apply_publication_style()

    work_bed = bed[bed["chr"].astype(str).isin(set(chroms))].copy() if chroms else bed
    blk_df = blocks.copy()
    if len(blk_df) > 0 and "n_anchors" in blk_df.columns:
        blk_df = blk_df[blk_df["n_anchors"] >= min_anchors_plot].reset_index(drop=True)

    lengths = _chrom_lengths_from_bed(work_bed)
    genome_seqs = read_fasta(genome_fa) if genome_fa is not None else {}
    for c, seq in genome_seqs.items():
        if c in lengths:
            lengths[c] = max(lengths[c], len(seq))

    if chroms:
        chr_order = [c for c in chroms if c in lengths]
    else:
        chr_order = _select_chroms(work_bed, blk_df, "chr_a", min_genes=5, max_chroms=max_chroms)

    if len(blk_df):
        blk_df = blk_df[blk_df.chr_a.astype(str).isin(chr_order) & blk_df.chr_b.astype(str).isin(chr_order)]
    n_chr = len(chr_order)
    if n_chr == 0:
        raise ValueError("No chromosomes available to render Circos plot.")

    # Clean angular spacing with slightly wider 12-o'clock channel for crisp track badges (a, b, c)
    gap_rad = min(0.036, 0.24 / max(n_chr, 1))
    top_gap_extra = 0.068
    usable_rad = 2.0 * math.pi - n_chr * gap_rad - top_gap_extra
    total_bp = float(sum(lengths[c] for c in chr_order))

    chr_angles: Dict[str, Tuple[float, float]] = {}
    cur_theta = 0.5 * math.pi - 0.5 * (gap_rad + top_gap_extra)
    for c in chr_order:
        span_rad = usable_rad * (float(lengths[c]) / max(1.0, total_bp))
        t0 = cur_theta
        t1 = cur_theta - span_rad
        chr_angles[c] = (t0, t1)
        cur_theta = t1 - gap_rad

    def pos_to_theta(chrom: str, bp: float) -> float:
        t0, t1 = chr_angles[chrom]
        frac = min(1.0, max(0.0, bp / max(1.0, float(lengths[chrom]))))
        return t0 + frac * (t1 - t0)

    use_mode = color_by.lower()
    if use_mode == "auto":
        if len(blk_df) > 0 and ks_col in blk_df.columns and np.any(np.isfinite(blk_df[ks_col].to_numpy(dtype=float))):
            use_mode = "ks"
        else:
            use_mode = "chrom"

    fig = plt.figure(figsize=figsize, facecolor="#FFFFFF")
    # Reserve crisp right sidebar for editorial legend + slim colorbar
    ax = fig.add_axes([0.03, 0.04, 0.74, 0.88])
    ax.set_aspect("equal")

    # Precisely proportioned concentric ring geometry
    r_ideo_out = 0.960
    r_ideo_in = 0.916
    r_tick_maj = 0.982
    r_tick_min = 0.972
    r_tick_lbl = 1.022
    r_chr_lbl = 1.105

    r_b_out = 0.892
    r_b_in = 0.805

    r_c_out = 0.785
    r_c_in = 0.735

    if show_gene_density and show_secondary_track:
        r_chord = 0.715
    elif show_gene_density:
        r_chord = 0.785
    else:
        r_chord = 0.895

    chr_colors = {c: _EDITORIAL_CHR_COLORS[i % len(_EDITORIAL_CHR_COLORS)] for i, c in enumerate(chr_order)}

    # Ultra-clean subtle white/ivory center disc with delicate inner rim
    ax.add_patch(
        mpatches.Circle((0.0, 0.0), r_chord, facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=0.6, zorder=1)
    )

    step_mb = _nice_tick_step_mb(total_bp, n_chr)
    minor_mb = step_mb * 0.5

    tiny = [c for c,(a,b) in chr_angles.items() if abs(a-b)<.10]
    if tiny:
        import textwrap
        label = "Short arcs (clockwise from top gap): " + ", ".join(map(str,tiny))
        fig.text(.04,.015,textwrap.fill(label,width=95),ha="left",va="top",fontsize=7.5,color="#475569")
    # Track A: Sleek muted editorial chromosome ideograms + fine outward Mb ruler
    for c in chr_order:
        t0, t1 = chr_angles[c]
        poly_pts = _annular_sector_polygon(t0, t1, r_ideo_in, r_ideo_out, n_pts=64)
        ax.add_patch(
            mpatches.Polygon(
                poly_pts,
                closed=True,
                facecolor=chr_colors[c],
                edgecolor="#334155",
                linewidth=0.6,
                zorder=5,
            )
        )
        # Subtle inner white edge sheen
        sheen = _annular_sector_polygon(t0, t1, r_ideo_out - 0.011, r_ideo_out - 0.002, n_pts=48)
        ax.add_patch(
            mpatches.Polygon(sheen, closed=True, facecolor="#FFFFFF", edgecolor="none", alpha=0.26, zorder=6)
        )

        # Fine major & minor Mb ruler ticks
        clen_mb = lengths[c] / 1e6
        if clen_mb >= minor_mb and n_chr <= 18:
            ticks = np.arange(0.0, clen_mb + 1e-6, minor_mb)
            for ti, tv in enumerate(ticks):
                th = pos_to_theta(c, tv * 1e6)
                is_maj = (ti % 2 == 0)
                r_end = r_tick_maj if is_maj else r_tick_min
                ax.plot(
                    [r_ideo_out * math.cos(th), r_end * math.cos(th)],
                    [r_ideo_out * math.sin(th), r_end * math.sin(th)],
                    color="#475569" if is_maj else "#94A3B8",
                    linewidth=0.6 if is_maj else 0.4,
                    zorder=6,
                )
                if is_maj and (len(ticks) <= 10 or (ti // 2) % 2 == 0):
                    deg = math.degrees(th)
                    rot = deg - 90.0 if math.sin(th) >= 0 else deg + 90.0
                    lbl_t = f"{tv:.0f}" if step_mb >= 1.0 else f"{tv:.1f}"
                    ax.text(
                        r_tick_lbl * math.cos(th),
                        r_tick_lbl * math.sin(th),
                        lbl_t,
                        ha="center",
                        va="center",
                        rotation=rot,
                        rotation_mode="anchor",
                        fontsize=6.2,
                        color="#64748B",
                        zorder=6,
                    )

        # Upright chromosome label
        t_mid = 0.5 * (t0 + t1)
        if c in tiny:
            continue
        if abs(t1-t0) < .22:
            sign = 1 if math.cos(t_mid) >= 0 else -1
            ax.annotate(c, xy=(math.cos(t_mid), math.sin(t_mid)),
                        xytext=(1.16*math.cos(t_mid)+sign*.10, 1.13*math.sin(t_mid)),
                        ha="left" if sign>0 else "right", va="center", fontsize=8,
                        arrowprops=dict(arrowstyle="-",lw=.6,color="#475569"))
            continue
        deg = math.degrees(t_mid)
        rot = deg - 90.0 if math.sin(t_mid) >= 0 else deg + 90.0
        ax.text(
            r_chr_lbl * math.cos(t_mid),
            r_chr_lbl * math.sin(t_mid),
            c,
            ha="center",
            va="center",
            rotation=rot,
            rotation_mode="anchor",
            fontsize=9.2 if n_chr <= 14 else 7.4,
            fontweight="bold",
            color="#0F172A",
            zorder=7,
        )

    # Precompute high-resolution per-chromosome binned gene density (smoothed)
    bin_bp = max(1.0, total_bp / max(120, density_bins))
    chr_gene_curves: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    global_max_dens = 1e-6

    for c in chr_order:
        clen = float(lengths[c])
        n_b = max(16, int(round(clen / bin_bp)))
        edges = np.linspace(0.0, clen, n_b + 1)
        mids = 0.5 * (edges[:-1] + edges[1:])
        sub_starts = work_bed.loc[work_bed["chr"].astype(str) == c, "start"].to_numpy(dtype=float)
        hist, _ = np.histogram(sub_starts, bins=edges)
        smooth = gaussian_filter1d(hist.astype(np.float64) * (1e6*n_b/clen), sigma=1.3, mode="nearest")
        if len(smooth) > 0:
            global_max_dens = max(global_max_dens, float(np.max(smooth)))
        thetas = np.array([pos_to_theta(c, float(m)) for m in mids], dtype=np.float64)
        chr_gene_curves[c] = (thetas, smooth)

    # Track B: High-resolution smooth polar gene density area curve + concentric track gridlines
    if show_gene_density:
        for c in chr_order:
            t0, t1 = chr_angles[c]
            # Crisp faint annular backdrop + 2 concentric dashed grid rings inside track
            bg = _annular_sector_polygon(t0, t1, r_b_in, r_b_out, n_pts=56)
            ax.add_patch(
                mpatches.Polygon(bg, closed=True, facecolor="#F8FAFC", edgecolor="#E2E8F0", linewidth=0.45, zorder=2)
            )
            for frac_g in (0.33, 0.67):
                rg = r_b_in + frac_g * (r_b_out - r_b_in)
                gp = _arc_points(t0, t1, rg, n_pts=40)
                ax.plot(gp[:, 0], gp[:, 1], color="#E2E8F0", linewidth=0.45, linestyle=":", zorder=2.5)

            thetas, smooth = chr_gene_curves[c]
            _draw_polar_smooth_area(
                ax,
                thetas,
                smooth / global_max_dens,
                r_in=r_b_in,
                r_out=r_b_out - 0.006,
                line_color="#0F766E",
                fill_color="#14B8A6",
                fill_alpha=0.28,
                linewidth=1.05,
                zorder=3,
            )

    # Track C: TE/Repeat density (if repeat_track supplied) OR GC% (if genome_fa) OR fine gene density heatmap strip
    rep_mids = _load_repeat_intervals(repeat_track) if repeat_track is not None else {}
    has_rep = bool(rep_mids)
    has_gc = bool(genome_seqs) and not has_rep
    if show_secondary_track:
        if has_rep:
            rep_curves: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
            max_rep = 1e-6
            for c in chr_order:
                clen = float(lengths[c])
                n_b = max(16, int(round(clen / bin_bp)))
                edges = np.linspace(0.0, clen, n_b + 1)
                mids = 0.5 * (edges[:-1] + edges[1:])
                arr = rep_mids.get(c, np.empty(0, dtype=np.float64))
                hist, _ = np.histogram(arr, bins=edges)
                sm = gaussian_filter1d(hist.astype(np.float64), sigma=1.3, mode="nearest")
                if len(sm) > 0:
                    max_rep = max(max_rep, float(np.max(sm)))
                thetas = np.array([pos_to_theta(c, float(m)) for m in mids], dtype=np.float64)
                rep_curves[c] = (thetas, sm)

            for c in chr_order:
                t0, t1 = chr_angles[c]
                bg = _annular_sector_polygon(t0, t1, r_c_in, r_c_out, n_pts=56)
                ax.add_patch(
                    mpatches.Polygon(bg, closed=True, facecolor="#FFFBEB", edgecolor="#E2E8F0", linewidth=0.45, zorder=2)
                )
                thetas, sm = rep_curves[c]
                _draw_polar_smooth_area(
                    ax, thetas, sm / max_rep, r_c_in, r_c_out - 0.004,
                    line_color="#B45309", fill_color="#F59E0B", fill_alpha=0.30, linewidth=0.95, zorder=3,
                )
        elif has_gc:
            for c in chr_order:
                t0, t1 = chr_angles[c]
                bg = _annular_sector_polygon(t0, t1, r_c_in, r_c_out, n_pts=56)
                ax.add_patch(
                    mpatches.Polygon(bg, closed=True, facecolor="#F8FAFC", edgecolor="#E2E8F0", linewidth=0.45, zorder=2)
                )
                seq = genome_seqs.get(c, "")
                if not seq:
                    continue
                clen = len(seq)
                n_b = max(16, int(round(clen / bin_bp)))
                edges = np.linspace(0, clen, n_b + 1).astype(int)
                gcs = []
                mids = []
                for bi in range(n_b):
                    sub = seq[edges[bi] : edges[bi + 1]]
                    if not sub:
                        continue
                    gc = (sub.count("G") + sub.count("C")) / max(1, len(sub) - sub.count("N"))
                    gcs.append(gc)
                    mids.append(0.5 * (edges[bi] + edges[bi + 1]))
                if gcs:
                    gc_arr = gaussian_filter1d(np.array(gcs, dtype=np.float64), sigma=1.2, mode="nearest")
                    # Normalize GC roughly across [0.25, 0.65] for clear visual relief
                    gc_norm = np.clip((gc_arr - 0.25) / 0.40, 0.0, 1.0)
                    thetas = np.array([pos_to_theta(c, float(m)) for m in mids], dtype=np.float64)
                    _draw_polar_smooth_area(
                        ax, thetas, gc_norm, r_c_in, r_c_out - 0.004,
                        line_color="#4338CA", fill_color="#6366F1", fill_alpha=0.24, linewidth=0.9, zorder=3,
                    )
        else:
            # Ultra-fine continuous density heatmap strip (sleek, smooth, zero chunky Lego bricks!)
            hm_cmap = plt.get_cmap("PuBu")
            for c in chr_order:
                t0, t1 = chr_angles[c]
                thetas, smooth = chr_gene_curves[c]
                n_b = len(thetas)
                if n_b < 2:
                    continue
                dt = (t1 - t0) / n_b
                for bi in range(n_b):
                    th_a = t0 + bi * dt
                    th_b = th_a + dt
                    val = float(smooth[bi]) / global_max_dens
                    tile = _annular_sector_polygon(th_a, th_b, r_c_in, r_c_out, n_pts=3)
                    ax.add_patch(
                        mpatches.Polygon(tile, closed=True, facecolor=hm_cmap(0.06 + 0.86 * val), edgecolor="none", zorder=3)
                    )
                fr = _annular_sector_polygon(t0, t1, r_c_in, r_c_out, n_pts=56)
                ax.add_patch(
                    mpatches.Polygon(fr, closed=True, facecolor="none", edgecolor="#94A3B8", linewidth=0.45, zorder=4)
                )

    # Crisp track index letters (a, b, c) cleanly aligned in the 12-o'clock gap
    ax.text(0.0, 0.5 * (r_ideo_in + r_ideo_out), "a", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#0F172A", zorder=8)
    if show_gene_density:
        ax.text(0.0, 0.5 * (r_b_in + r_b_out), "b", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#0F766E", zorder=8)
    if show_secondary_track:
        ax.text(0.0, 0.5 * (r_c_in + r_c_out), "c", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#334155", zorder=8)

    # Track D: Radial-tangent CUBIC Bézier (CURVE4) synteny chords
    cmap_name = ks_cmap_override or get_ks_cmap()
    ks_cmap = plt.get_cmap(cmap_name)
    ks_norm = mcolors.Normalize(vmin=0.0, vmax=ks_vmax)
    valid_set = set(chr_order)

    if len(blk_df) > 0:
        # Draw oldest/smaller blocks underneath and youngest/largest blocks crisply on top
        if use_mode == "ks" and ks_col in blk_df.columns:
            draw_df = blk_df.sort_values(ks_col, ascending=False, na_position="first")
        else:
            draw_df = blk_df.sort_values("n_anchors", ascending=True)

        for r in draw_df.itertuples(index=False):
            ca, cb = str(r.chr_a), str(r.chr_b)
            if ca not in valid_set or cb not in valid_set:
                continue
            a0 = pos_to_theta(ca, float(r.start_a))
            a1 = pos_to_theta(ca, float(r.end_a))
            b0 = pos_to_theta(cb, float(r.start_b))
            b1 = pos_to_theta(cb, float(r.end_b))

            if abs(a1 - a0) < 0.007:
                mid = 0.5 * (a0 + a1)
                a0, a1 = mid + 0.0035, mid - 0.0035
            if abs(b1 - b0) < 0.007:
                mid = 0.5 * (b0 + b1)
                b0, b1 = mid + 0.0035, mid - 0.0035

            is_inv = str(getattr(r, "orientation", "+")) == "-"
            if use_mode == "ks":
                kval = float(getattr(r, ks_col, np.nan))
                fc = ks_cmap(ks_norm(min(ks_vmax, max(0.0, kval)))) if np.isfinite(kval) else "#94A3B8"
                alpha = 0.44
            elif use_mode == "orientation":
                fc = PALETTE["inverted"] if is_inv else PALETTE["collinear"]
                alpha = 0.42
            else:
                fc = chr_colors[ca]
                alpha = 0.36

            path = _radial_cubic_chord_path(a0, a1, b0, b1, r_chord=r_chord)
            ax.add_patch(
                mpatches.PathPatch(
                    path,
                    facecolor=fc,
                    edgecolor=fc,
                    linewidth=0.55,
                    alpha=alpha,
                    zorder=4,
                )
            )

    ax.set_xlim(-1.22, 1.22)
    ax.set_ylim(-1.22, 1.22)
    ax.axis("off")

    # Clean editorial title & italic subtitle at top-left
    main_title = title or f"Within-genome synteny"
    fig.text(0.04, 0.955, main_title, fontsize=12.6, fontweight="bold", color="#0F172A", ha="left", va="top")
    fig.text(
        0.04,
        0.922,
        f"{species_name}  ·  {n_chr} sequences ({total_bp / 1e6:.1f} Mb displayed)  ·  {len(blk_df)}/{len(blocks)} blocks",
        fontsize=9.2,
        fontstyle="italic",
        color="#64748B",
        ha="left",
        va="top",
    )

    # Crisp right-hand editorial sidebar: Track Key + Colorbar
    ax_leg = fig.add_axes([0.78, 0.14, 0.20, 0.70])
    ax_leg.axis("off")
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)

    y_cur = 0.95
    ax_leg.text(0.0, y_cur, "TRACKS", fontsize=8.5, fontweight="bold", color="#475569")
    y_cur -= 0.055

    track_items = [
        ("a", "#4E79A7", f"Chromosomes\n(ticks: {step_mb:g} Mb)"),
    ]
    if show_gene_density:
        track_items.append(("b", "#0F766E", f"Genes/Mb (smoothed)\n0–{global_max_dens:.0f}"))
    if show_secondary_track:
        if has_rep:
            c_col, c_desc = "#B45309", "TE / Repeat density\n(smoothed curve)"
        elif has_gc:
            c_col, c_desc = "#4338CA", "GC content (%)\n(smoothed)"
        else:
            c_col, c_desc = "#2B6CB0", "Gene density\n(heatmap strip)"
        track_items.append(("c", c_col, c_desc))
    track_items.append(("d", "#D3725B" if use_mode == "ks" else "#4E79A7", f"Synteny chords\n(n = {len(blk_df)} blocks)"))

    for letter, badge_col, desc in track_items:
        ax_leg.add_patch(
            mpatches.FancyBboxPatch(
                (0.0, y_cur - 0.030),
                0.13,
                0.048,
                boxstyle="round,pad=0.0,rounding_size=0.012",
                facecolor=badge_col,
                edgecolor="none",
                alpha=0.90,
            )
        )
        ax_leg.text(0.065, y_cur - 0.006, letter, ha="center", va="center", fontsize=8.2, fontweight="bold", color="#FFFFFF")
        ax_leg.text(0.18, y_cur - 0.006, desc, ha="left", va="center", fontsize=8.0, color="#1E293B", linespacing=1.25)
        y_cur -= 0.105

    if use_mode == "ks":
        cax = fig.add_axes([0.79, 0.18, 0.022, 0.28])
        sm = plt.cm.ScalarMappable(cmap=ks_cmap, norm=ks_norm)
        sm.set_array([])
        cbar = fig.colorbar(sm, cax=cax)
        style_colorbar(cbar, f"Block median $K_s$  (≥{ks_vmax:g} capped; grey: missing)")
    elif use_mode == "orientation":
        y_cur -= 0.04
        ax_leg.text(0.0, y_cur, "ORIENTATION", fontsize=8.5, fontweight="bold", color="#475569")
        y_cur -= 0.055
        for col, lbl in ((PALETTE["collinear"], "Collinear (+)"), (PALETTE["inverted"], "Inverted (-)")):
            ax_leg.add_patch(mpatches.Rectangle((0.0, y_cur - 0.015), 0.13, 0.028, facecolor=col, alpha=0.65))
            ax_leg.text(0.18, y_cur, lbl, ha="left", va="center", fontsize=8.2, color="#1E293B")
            y_cur -= 0.06

    return save_figure(fig, out_prefix, formats=formats)
