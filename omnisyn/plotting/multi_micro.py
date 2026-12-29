"""Publication-grade multi-species (N >= 2) micro-synteny gene-cluster arrow plot (SVG/PDF)."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.plotting.micro_locus import _GROUP_PALETTE, _gene_arrow_polygon, _ribbon_connector
from omnisyn.plotting.style import PALETTE, apply_publication_style, save_figure


_REGION_RE = re.compile(r"^\s*([^:\s]+)\s*:\s*([0-9.]+)\s*(bp|kb|mb|gb)?\s*-\s*([0-9.]+)\s*(bp|kb|mb|gb)?\s*$", re.IGNORECASE)
_UNIT_MULT = {"": 1, "bp": 1, "kb": 1_000, "mb": 1_000_000, "gb": 1_000_000_000}


def parse_genomic_region(region_str: str) -> Tuple[str, int, int]:
    """Parse human-readable genomic intervals like 'Chr1:100kb-220kb' or 'Chr1:1.2Mb-1.5Mb'."""
    m = _REGION_RE.match(region_str)
    if not m:
        raise ValueError(
            f"Invalid genomic region '{region_str}'. Expected format like 'Chr1:100kb-250kb' or 'Chr1:1.2Mb-1.5Mb'."
        )
    chrom = m.group(1)
    v1 = float(m.group(2))
    u1 = (m.group(3) or "").lower()
    v2 = float(m.group(4))
    u2 = (m.group(5) or "").lower()
    # If only end has unit (e.g. 'Chr1:1.2-1.5Mb'), inherit end unit for start
    if not u1 and u2:
        u1 = u2
    s = int(round(v1 * _UNIT_MULT[u1]))
    e = int(round(v2 * _UNIT_MULT[u2]))
    if s > e:
        s, e = e, s
    return chrom, s, e


def select_window_around_genes(
    bed: pd.DataFrame,
    focal_genes: Sequence[str],
    flank_genes: int = 8,
    pad_bp: int = 2000,
) -> Tuple[str, int, int]:
    """Locate focal gene(s) in genes.bed and return (chrom, start_bp, end_bp) spanning +/- flank_genes."""
    sub = bed[bed["gene_id"].astype(str).isin(set(str(g) for g in focal_genes))]
    if len(sub) == 0:
        raise ValueError(f"None of focal gene(s) {list(focal_genes)[:5]} found in genes.bed.")
    chrom = str(sub["chr"].mode().iloc[0])
    on_chr = sub[sub["chr"].astype(str) == chrom]
    min_idx = int(on_chr["gene_idx_on_chr"].min())
    max_idx = int(on_chr["gene_idx_on_chr"].max())

    chr_df = bed[bed["chr"].astype(str) == chrom]
    win = chr_df[
        (chr_df["gene_idx_on_chr"] >= max(0, min_idx - flank_genes))
        & (chr_df["gene_idx_on_chr"] <= max_idx + flank_genes)
    ]
    sa = max(0, int(win["start"].min()) - pad_bp)
    ea = int(win["end"].max()) + pad_bp
    return chrom, sa, ea


def plot_multi_micro_locus(
    beds: Sequence[pd.DataFrame],
    anchors_list: Sequence[pd.DataFrame],
    species_names: Sequence[str],
    out_prefix: str | Path,
    around_gene: Optional[str] = None,
    region_0: Optional[Tuple[str, int, int]] = None,
    block_id_0: Optional[str] = None,
    flank_genes: int = 7,
    highlight_genes: Optional[Iterable[str]] = None,
    highlight_groups: Optional[Dict[str, Sequence[str]]] = None,
    auto_flip_tracks: bool = True,
    pad_bp: int = 3000,
    figsize: Optional[Tuple[float, float]] = None,
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> List[Path]:
    """Trace and render a conserved local gene cluster across N >= 2 species from a single focal locus.

    Automatically propagates syntenic windows downward across all species and flips inverted
    tracks so homologous genes read left-to-right consistently.
    """
    apply_publication_style()
    n_sp = len(beds)
    if n_sp < 2:
        raise ValueError("Multi-species micro-synteny requires at least 2 species.")
    if len(anchors_list) != n_sp - 1:
        raise ValueError(f"Expected {n_sp - 1} anchor tables for {n_sp} species, got {len(anchors_list)}.")

    hl_set: Set[str] = set(str(g) for g in (highlight_genes or []))
    gene_to_group_color: Dict[str, str] = {}
    group_legend_colors: List[Tuple[str, str]] = []
    if highlight_groups:
        for gi, (gname, glist) in enumerate(highlight_groups.items()):
            col = _GROUP_PALETTE[gi % len(_GROUP_PALETTE)]
            group_legend_colors.append((gname, col))
            for g in glist:
                gs = str(g)
                gene_to_group_color[gs] = col
                hl_set.add(gs)

    # 1. Resolve focal genomic window on Track 0
    if around_gene is not None:
        chr0, s0, e0 = select_window_around_genes(beds[0], [around_gene], flank_genes=flank_genes, pad_bp=pad_bp)
        hl_set.add(str(around_gene))
    elif region_0 is not None:
        chr0, s0, e0 = region_0
    elif block_id_0 is not None:
        a0 = anchors_list[0]
        sub0 = a0[a0["block_id"].astype(str) == str(block_id_0)]
        if len(sub0) == 0:
            raise ValueError(f"block_id '{block_id_0}' not found in first anchor table.")
        chr0 = str(sub0["chr_a"].iloc[0])
        s0 = max(0, int(sub0["start_a"].min()) - pad_bp)
        e0 = int(sub0["end_a"].max()) + pad_bp
    elif hl_set:
        chr0, s0, e0 = select_window_around_genes(beds[0], list(hl_set), flank_genes=flank_genes, pad_bp=pad_bp)
    else:
        raise ValueError("Specify around_gene, region_0, block_id_0, or highlight_genes for Track 0.")

    # 2. Propagate windows & orientation across tracks 0 .. N-1
    track_windows: List[Tuple[str, int, int]] = [(chr0, s0, e0)]
    track_genes: List[pd.DataFrame] = []
    track_flipped: List[bool] = [False]
    layer_anchors: List[pd.DataFrame] = []

    g0 = beds[0][(beds[0]["chr"].astype(str) == chr0) & (beds[0]["end"] >= s0) & (beds[0]["start"] <= e0)].sort_values("start")
    if len(g0) > 0:
        s0 = min(s0, int(g0["start"].min()))
        e0 = max(e0, int(g0["end"].max()))
        track_windows[0] = (chr0, s0, e0)
    track_genes.append(g0)

    from omnisyn.plotting.micro_locus import _label_genes
    excluded = 0
    focal = {str(around_gene)} if around_gene is not None else set()
    for t in range(1, n_sp):
        prev_genes = set(track_genes[t - 1]["gene_id"].astype(str))
        anc_df = anchors_list[t - 1]
        sub_anc = anc_df[anc_df["gene_a"].astype(str).isin(prev_genes)].copy()

        if len(sub_anc) == 0:
            raise ValueError(
                f"No syntenic anchors link Track {t - 1} ({species_names[t - 1]}) to Track {t} ({species_names[t]}) in this locus."
            )

        # A distant paralog on the same chromosome must not expand the locus.
        # Prioritize the focal anchor when available, then local support.
        keys = ["chr_b"] + (["block_id"] if "block_id" in sub_anc else [])
        def rank(group):
            ids = set(group["gene_a"].astype(str))
            return (len(ids & focal), len(ids), -(group.end_b.max()-group.start_b.min()))
        chosen = max((group for _, group in sub_anc.groupby(keys, sort=True)), key=rank)
        excluded += len(sub_anc) - len(chosen)
        sub_anc = chosen.copy()
        focal = set(sub_anc.loc[sub_anc.gene_a.astype(str).isin(focal), "gene_b"].astype(str))
        chr_t = str(sub_anc["chr_b"].iloc[0])
        st = max(0, int(sub_anc["start_b"].min()) - pad_bp)
        et = int(sub_anc["end_b"].max()) + pad_bp

        gt = beds[t][(beds[t]["chr"].astype(str) == chr_t) & (beds[t]["end"] >= st) & (beds[t]["start"] <= et)].sort_values("start")
        if len(gt) > 0:
            st = min(st, int(gt["start"].min()))
            et = max(et, int(gt["end"].max()))

        # Detect whether Track t is inverted relative to Track t-1 (respecting Track t-1's flip!)
        flip_t = False
        if auto_flip_tracks and len(sub_anc) >= 2:
            # Compute correlation between mapped x on Track t-1 and raw start_b on Track t
            prev_win = track_windows[t - 1]
            span_prev = max(1.0, float(prev_win[2] - prev_win[1]))
            xs_prev = []
            xs_curr = []
            for r in sub_anc.itertuples(index=False):
                mid_p = 0.5 * (float(r.start_a) + float(r.end_a))
                xp = (prev_win[2] - mid_p) / span_prev if track_flipped[t - 1] else (mid_p - prev_win[1]) / span_prev
                xs_prev.append(xp)
                xs_curr.append(0.5 * (float(r.start_b) + float(r.end_b)))
            if np.std(xs_prev) > 0 and np.std(xs_curr) > 0:
                corr = float(np.corrcoef(xs_prev, xs_curr)[0, 1])
                if corr < -0.15:
                    flip_t = True

        # Propagate highlight tags & multi-family group colors to homologous partners on Track t
        for r in sub_anc.itertuples(index=False):
            ga, gb = str(r.gene_a), str(r.gene_b)
            if ga in hl_set:
                hl_set.add(gb)
            if ga in gene_to_group_color and gb not in gene_to_group_color:
                gene_to_group_color[gb] = gene_to_group_color[ga]

        track_windows.append((chr_t, st, et))
        track_genes.append(gt)
        track_flipped.append(flip_t)
        layer_anchors.append(sub_anc)

    # 3. Render multi-track micro-synteny figure
    if figsize is None:
        figsize = (12.0, max(4.0, 1.55 * n_sp + 0.8))

    fig, ax = plt.subplots(figsize=figsize)
    y_positions = np.linspace(0.84, 0.20, n_sp)
    gene_h = min(0.068, 0.24 / n_sp)

    # Precompute normalized [x0, x1] per gene on each track
    pos_maps: List[Dict[str, Tuple[float, float]]] = []
    for t in range(n_sp):
        _, st, et = track_windows[t]
        span = max(1.0, float(et - st))
        pm: Dict[str, Tuple[float, float]] = {}
        for r in track_genes[t].itertuples(index=False):
            if track_flipped[t]:
                x0 = (et - float(r.end)) / span
                x1 = (et - float(r.start)) / span
            else:
                x0 = (float(r.start) - st) / span
                x1 = (float(r.end) - st) / span
            pm[str(r.gene_id)] = (x0, x1)
        pos_maps.append(pm)

    # Draw backbone lines
    for t in range(n_sp):
        ax.plot([0.0, 1.0], [y_positions[t], y_positions[t]], color="#94A3B8", linewidth=1.3, zorder=1)

    # Draw shaded anchor ribbons between adjacent tracks
    has_3di = False
    anchored_per_track: List[Set[str]] = [set() for _ in range(n_sp)]
    for t in range(n_sp - 1):
        sub_anc = layer_anchors[t]
        y_top = float(y_positions[t]) - 0.5 * gene_h
        y_bot = float(y_positions[t + 1]) + 0.5 * gene_h
        pm_a = pos_maps[t]
        pm_b = pos_maps[t + 1]

        for r in sub_anc.itertuples(index=False):
            ga, gb = str(r.gene_a), str(r.gene_b)
            if ga not in pm_a or gb not in pm_b:
                continue
            anchored_per_track[t].add(ga)
            anchored_per_track[t + 1].add(gb)
            xa0, xa1 = pm_a[ga]
            xb0, xb1 = pm_b[gb]
            is_3di = str(getattr(r, "source", "seq")) == "3di"
            is_hl = (ga in hl_set) or (gb in hl_set)
            if is_3di:
                has_3di = True
                fc, alpha = PALETTE["3di_accent"], 0.56
            elif ga in gene_to_group_color or gb in gene_to_group_color:
                fc = gene_to_group_color.get(ga, gene_to_group_color.get(gb, PALETTE["highlight"]))
                alpha = 0.42
            elif is_hl:
                fc, alpha = PALETTE["highlight"], 0.44
            else:
                fc, alpha = PALETTE["collinear"], 0.30
            path = _ribbon_connector(xa0, xa1, y_top, xb0, xb1, y_bot)
            ax.add_patch(mpatches.PathPatch(path, facecolor=fc, edgecolor=fc, linewidth=0.4, alpha=alpha, zorder=2))

    # Draw directional gene arrows on every track
    for t in range(n_sp):
        y_pos = float(y_positions[t])
        pm = pos_maps[t]
        anc_set = anchored_per_track[t]
        is_fl = track_flipped[t]

        labels = []
        for r in track_genes[t].itertuples(index=False):
            gid = str(r.gene_id)
            x0, x1 = pm[gid]
            raw_strand = str(r.strand)
            eff_strand = ("-" if raw_strand == "+" else "+") if is_fl else raw_strand
            poly = _gene_arrow_polygon(x0, x1, y_pos, gene_h, eff_strand)
            shadow = _gene_arrow_polygon(x0 + 0.0022, x1 + 0.0022, y_pos - 0.0045, gene_h, eff_strand)
            shadow.set_facecolor("#0F172A")
            shadow.set_edgecolor("none")
            shadow.set_alpha(0.11)
            shadow.set_zorder(3)
            ax.add_patch(shadow)
            if gid in gene_to_group_color:
                fc, ec, lw = gene_to_group_color[gid], "#111827", 0.9
            elif gid in hl_set:
                fc, ec, lw = PALETTE["highlight"], "#780000", 0.9
            elif gid in anc_set:
                fc = PALETTE["gene_plus"] if eff_strand == "+" else PALETTE["gene_minus"]
                ec, lw = "#1E293B", 0.6
            else:
                fc, ec, lw = "#E2E8F0", "#94A3B8", 0.45
            poly.set_facecolor(fc)
            poly.set_edgecolor(ec)
            poly.set_linewidth(lw)
            poly.set_zorder(4)
            ax.add_patch(poly)

            # Label highlighted genes on Track 0 neatly above arrows
            if t == 0 and gid in hl_set:
                labels.append(((x0+x1)/2, gid, gene_to_group_color.get(gid, PALETTE["highlight"])))
        _label_genes(ax, labels, y_pos + gene_h * 0.72, 1)

        chr_t, st, et = track_windows[t]
        flip_tag = " (-)" if is_fl else ""
        ax.text(
            -0.025,
            y_pos + gene_h * 0.16,
            species_names[t],
            ha="right",
            va="bottom",
            fontsize=8.8,
            fontweight="bold",
            fontstyle="italic",
            color="#0F172A",
        )
        ax.text(
            -0.025,
            y_pos - gene_h * 0.08,
            f"{chr_t}{flip_tag}: {st / 1e3:.0f}–{et / 1e3:.0f} kb",
            ha="right",
            va="top",
            fontsize=7.3,
            color="#64748B",
        )

    ax.text(0.5, 0.115, f"Independent scales  ·  (−) reversed  ·  One local block per step  ·  {excluded} other links excluded",
            ha="center", fontsize=8.5, color="#334155")
    handles = [
        mpatches.Patch(facecolor=PALETTE["gene_plus"], edgecolor="#1E293B", label="Syntenic gene (+)"),
        mpatches.Patch(facecolor=PALETTE["gene_minus"], edgecolor="#1E293B", label="Syntenic gene (-)"),
        mpatches.Patch(facecolor="#E2E8F0", edgecolor="#94A3B8", label="No displayed anchor"),
        mpatches.Patch(facecolor=PALETTE["collinear"], alpha=0.5, label="Seq anchor"),
    ]
    if has_3di:
        handles.append(mpatches.Patch(facecolor=PALETTE["3di_accent"], alpha=0.68, label="3Di anchor"))
    if group_legend_colors:
        for gname, gcol in group_legend_colors:
            handles.append(mpatches.Patch(facecolor=gcol, edgecolor="#111827", label=gname))
    elif hl_set:
        handles.append(mpatches.Patch(facecolor=PALETTE["highlight"], label="Highlighted genes / partners"))
    ax.legend(handles=handles, loc="upper center", ncol=min(len(handles), 6), bbox_to_anchor=(0.5, 0.09), fontsize=8.0)

    default_title = f"Local synteny across {n_sp} genomes  |  {around_gene or chr0}"
    ax.set_title(title or default_title, loc="left", pad=12)
    ax.set_xlim(-0.04, 1.02)
    ax.set_ylim(0.02, 0.98)
    ax.axis("off")

    return save_figure(fig, out_prefix, formats=formats)
