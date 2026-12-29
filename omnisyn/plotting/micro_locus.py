"""Publication-grade local gene-cluster micro-synteny arrow plot (SVG/PDF)."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import matplotlib.patches as mpatches
import matplotlib.path as mpath
import matplotlib.pyplot as plt
import pandas as pd

from omnisyn.plotting.style import PALETTE, apply_publication_style, save_figure


def _label_genes(ax, labels, y, direction):
    """Fan out clustered labels with connectors in normalized track coordinates."""
    if not labels:
        return
    labels.sort()
    width = ax.get_window_extent().width * 72 / ax.figure.dpi
    step = (max(len(g) for _, g, _ in labels) * 4.65 + 12) / width
    cols = max(1, int(1 / step))
    for k in range(0, len(labels), cols):
        row = labels[k:k+cols]
        xs = []
        for x, _, _ in row:
            xs.append(max(x, xs[-1] + step if xs else step / 2))
        edge = 1 - step / 2
        for i in reversed(range(len(row))):
            xs[i] = min(xs[i], edge)
            edge = xs[i] - step
        for (x, gid, color), tx in zip(row, xs):
            ax.annotate(gid, (x, y), (tx, y + direction * (0.073 + 0.06*(k//cols))),
                        ha="center", va="center", fontsize=8, fontweight="bold", color=color,
                        arrowprops=dict(arrowstyle="-", lw=0.65, color=color, shrinkB=0))


def _gene_arrow_polygon(
    x0: float,
    x1: float,
    y_center: float,
    height: float,
    strand: str,
) -> mpatches.Polygon:
    """Create a crisp directional gene arrow polygon on [x0, x1]."""
    w = max(x1 - x0, 1e-4)
    head = min(w * 0.35, 0.014)
    half_h = 0.5 * height
    if strand == "-":
        pts = [
            (x1, y_center - half_h),
            (x0 + head, y_center - half_h),
            (x0, y_center),
            (x0 + head, y_center + half_h),
            (x1, y_center + half_h),
        ]
    else:
        pts = [
            (x0, y_center - half_h),
            (x1 - head, y_center - half_h),
            (x1, y_center),
            (x1 - head, y_center + half_h),
            (x0, y_center + half_h),
        ]
    return mpatches.Polygon(pts, closed=True)


def _ribbon_connector(x_top_0: float, x_top_1: float, y_top: float, x_bot_0: float, x_bot_1: float, y_bot: float) -> mpath.Path:
    ym = 0.5 * (y_top + y_bot)
    verts = [
        (x_top_0, y_top),
        (x_top_1, y_top),
        (x_top_1, ym),
        (x_bot_1, ym),
        (x_bot_1, y_bot),
        (x_bot_0, y_bot),
        (x_bot_0, ym),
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


_GROUP_PALETTE = [
    "#C1121F",  # Crimson (e.g. P450)
    "#2563EB",  # Royal blue (e.g. UGT)
    "#15803D",  # Forest green (e.g. GST)
    "#9333EA",  # Violet (e.g. ABC)
    "#D97706",  # Amber (e.g. CCE)
    "#0891B2",  # Cyan
]


def parse_highlight_groups(spec: Optional[str]) -> Dict[str, List[str]]:
    """Parse 'P450:g1,g2;UGT:g3,g4' into {'P450': ['g1', 'g2'], 'UGT': ['g3', 'g4']}."""
    if not spec:
        return {}
    groups: Dict[str, List[str]] = {}
    for chunk in spec.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        if ":" not in chunk:
            raise ValueError(
                f"Invalid --highlight-groups entry '{chunk}'; expected 'GroupName:gene1,gene2;Group2:gene3'."
            )
        gname, genes_s = chunk.split(":", 1)
        glist = [g.strip() for g in genes_s.split(",") if g.strip()]
        if glist:
            groups[gname.strip()] = glist
    return groups


def plot_micro_locus(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    anchors: pd.DataFrame,
    out_prefix: str | Path,
    block_id: Optional[str] = None,
    around_gene: Optional[str] = None,
    flank_genes: int = 8,
    region_a: Optional[Tuple[str, int, int]] = None,
    region_b: Optional[Tuple[str, int, int]] = None,
    species_a: str = "Species A",
    species_b: str = "Species B",
    highlight_genes: Optional[Iterable[str]] = None,
    highlight_groups: Optional[Dict[str, Sequence[str]]] = None,
    pad_bp: int = 5000,
    figsize: tuple[float, float] = (11.5, 3.8),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> List[Path]:
    """Render a publication-grade local micro-synteny arrow plot for a block, focal gene, or genomic locus."""
    apply_publication_style()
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

    if around_gene is not None and region_a is None:
        from omnisyn.plotting.multi_micro import select_window_around_genes

        region_a = select_window_around_genes(bed_a, [around_gene], flank_genes=flank_genes, pad_bp=pad_bp)
        hl_set.add(str(around_gene))

    sub_anc = anchors.copy()
    if block_id is not None and "block_id" in sub_anc.columns:
        sub_anc = sub_anc[sub_anc["block_id"] == block_id].copy()
        if len(sub_anc) == 0:
            raise ValueError(f"block_id '{block_id}' not found in anchors DataFrame.")
        chr_a = str(sub_anc["chr_a"].iloc[0])
        chr_b = str(sub_anc["chr_b"].iloc[0])
        sa = max(0, int(sub_anc["start_a"].min()) - pad_bp)
        ea = int(sub_anc["end_a"].max()) + pad_bp
        sb = max(0, int(sub_anc["start_b"].min()) - pad_bp)
        eb = int(sub_anc["end_b"].max()) + pad_bp
    elif region_a is not None:
        chr_a, sa, ea = region_a
        sub_anc = sub_anc[
            (sub_anc["chr_a"].astype(str) == str(chr_a))
            & (sub_anc["end_a"] >= sa)
            & (sub_anc["start_a"] <= ea)
        ].copy()
        if region_b is not None:
            chr_b, sb, eb = region_b
            sub_anc = sub_anc[
                (sub_anc["chr_b"].astype(str) == str(chr_b))
                & (sub_anc["end_b"] >= sb)
                & (sub_anc["start_b"] <= eb)
            ].copy()
        elif len(sub_anc) > 0:
            # A nearby scaffold with more flanking links must not displace
            # the scaffold carrying the actual focal gene's anchor.
            focal = sub_anc[sub_anc.gene_a.astype(str)==str(around_gene)] if around_gene else sub_anc
            matches = focal if not focal.empty else sub_anc
            chr_b = str(matches["chr_b"].mode().iloc[0])
            sub_anc = sub_anc[sub_anc["chr_b"].astype(str) == chr_b].copy()
            sb = max(0, int(sub_anc["start_b"].min()) - pad_bp)
            eb = int(sub_anc["end_b"].max()) + pad_bp
        else:
            raise ValueError(f"No syntenic anchors found in region {chr_a}:{sa}-{ea} and region_b not specified.")
    else:
        if len(sub_anc) == 0:
            raise ValueError("Cannot plot micro-synteny: anchors DataFrame is empty.")
        # Default to the first block in anchors
        first_bid = str(sub_anc["block_id"].iloc[0])
        return plot_micro_locus(
            bed_a, bed_b, anchors, out_prefix, block_id=first_bid,
            species_a=species_a, species_b=species_b, highlight_genes=highlight_genes,
            pad_bp=pad_bp, figsize=figsize, formats=formats, title=title,
        )

    genes_a = bed_a[
        (bed_a["chr"].astype(str) == str(chr_a)) & (bed_a["end"] >= sa) & (bed_a["start"] <= ea)
    ].sort_values("start")
    genes_b = bed_b[
        (bed_b["chr"].astype(str) == str(chr_b)) & (bed_b["end"] >= sb) & (bed_b["start"] <= eb)
    ].sort_values("start")

    if len(genes_a) > 0:
        sa = min(sa, int(genes_a["start"].min()))
        ea = max(ea, int(genes_a["end"].max()))
    if len(genes_b) > 0:
        sb = min(sb, int(genes_b["start"].min()))
        eb = max(eb, int(genes_b["end"].max()))

    span_a = max(1.0, float(ea - sa))
    span_b = max(1.0, float(eb - sb))

    fig, ax = plt.subplots(figsize=figsize)
    y_top = 0.68
    y_bot = 0.28
    gene_h = 0.088

    # Draw backbone lines
    ax.plot([0.0, 1.0], [y_top, y_top], color="#94A3B8", linewidth=1.4, zorder=1)
    ax.plot([0.0, 1.0], [y_bot, y_bot], color="#94A3B8", linewidth=1.4, zorder=1)

    # Map gene_id -> normalized interval [x0, x1]
    pos_a = {
        str(r.gene_id): ((float(r.start) - sa) / span_a, (float(r.end) - sa) / span_a)
        for r in genes_a.itertuples(index=False)
    }
    pos_b = {
        str(r.gene_id): ((float(r.start) - sb) / span_b, (float(r.end) - sb) / span_b)
        for r in genes_b.itertuples(index=False)
    }

    # Draw shaded anchor connectors first
    has_3di = False
    for r in sub_anc.itertuples(index=False):
        ga = str(r.gene_a)
        gb = str(r.gene_b)
        if ga not in pos_a or gb not in pos_b:
            continue
        xa0, xa1 = pos_a[ga]
        xb0, xb1 = pos_b[gb]
        is_hl = (ga in hl_set) or (gb in hl_set)
        is_3di = str(getattr(r, "source", "seq")) == "3di"
        if is_3di:
            has_3di = True
        if is_3di:
            fc = PALETTE["3di_accent"]
            alpha = 0.56
        elif ga in gene_to_group_color or gb in gene_to_group_color:
            fc = gene_to_group_color.get(ga, gene_to_group_color.get(gb, PALETTE["highlight"]))
            alpha = 0.44
        elif is_hl:
            fc = PALETTE["highlight"]
            alpha = 0.48
        else:
            fc = PALETTE["collinear"]
            alpha = 0.34
        path = _ribbon_connector(xa0, xa1, y_top - 0.5 * gene_h, xb0, xb1, y_bot + 0.5 * gene_h)
        ax.add_patch(mpatches.PathPatch(path, facecolor=fc, edgecolor=fc, linewidth=0.5, alpha=alpha, zorder=2))

    # Draw directional gene arrows on both tracks
    anchored_a = set(sub_anc["gene_a"].astype(str))
    anchored_b = set(sub_anc["gene_b"].astype(str))

    for g_df, y_pos, pos_map, anc_set, lbl_off, va in (
        (genes_a, y_top, pos_a, anchored_a, 0.068, "bottom"),
        (genes_b, y_bot, pos_b, anchored_b, -0.068, "top"),
    ):
        labels = []
        for r in g_df.itertuples(index=False):
            gid = str(r.gene_id)
            x0, x1 = pos_map[gid]
            strand = str(r.strand)
            poly = _gene_arrow_polygon(x0, x1, y_pos, gene_h, strand)
            if gid in gene_to_group_color:
                fc = gene_to_group_color[gid]
                ec = "#111827"
                lw = 0.95
            elif gid in hl_set:
                fc = PALETTE["highlight"]
                ec = "#780000"
                lw = 1.0
            elif gid in anc_set:
                fc = PALETTE["gene_plus"] if strand == "+" else PALETTE["gene_minus"]
                ec = "#1E293B"
                lw = 0.65
            else:
                fc = "#E2E8F0"
                ec = "#94A3B8"
                lw = 0.5
            poly.set_facecolor(fc)
            poly.set_edgecolor(ec)
            poly.set_linewidth(lw)
            poly.set_zorder(4)
            ax.add_patch(poly)
            if gid in hl_set:
                labels.append(((x0+x1)/2, gid, gene_to_group_color.get(gid, PALETTE["highlight"])))
        _label_genes(ax, labels, y_pos + lbl_off, 1 if va == "bottom" else -1)

    # Track titles with genomic coordinates (clear left gutter so arrows never touch labels)
    ax.text(
        -0.025, y_top,
        f"{species_a}\n{chr_a}:{sa / 1e3:.1f}-{ea / 1e3:.1f} kb",
        ha="right", va="center", fontsize=8.5, fontweight="bold", color="#111827",
    )
    ax.text(
        -0.025, y_bot,
        f"{species_b}\n{chr_b}:{sb / 1e3:.1f}-{eb / 1e3:.1f} kb",
        ha="right", va="center", fontsize=8.5, fontweight="bold", color="#111827",
    )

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
        handles.append(mpatches.Patch(facecolor=PALETTE["highlight"], label="Highlighted gene"))
    ax.legend(handles=handles, loc="upper center", ncol=min(len(handles), 6), bbox_to_anchor=(0.5, 0.08), fontsize=8.0)

    default_title = f"Micro-synteny ({block_id})" if block_id else f"Local synteny: {species_a} vs {species_b}"
    count = int((sub_anc.gene_a.astype(str).isin(pos_a) & sub_anc.gene_b.astype(str).isin(pos_b)).sum())
    ax.text(.0,.982,f"{count:,} local anchors   ·   Independently scaled intervals",
            fontsize=8.6,transform=ax.transAxes,va="top",color="#475569")
    ax.set_title(title or default_title, loc="left", pad=16)
    ax.set_xlim(-0.04, 1.02)
    ax.set_ylim(0.02, 0.96)
    ax.axis("off")

    return save_figure(fig, out_prefix, formats=formats)
