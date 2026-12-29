"""Publication-grade WGD Ks peak fitting + 6-class gene duplication mode panel (SVG/PDF)."""

from __future__ import annotations

import math
from pathlib import Path
from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.core.dup_classify import DUP_CLASSES
from omnisyn.plotting.style import DUP_COLOR_MAP, PALETTE, apply_publication_style, save_figure


def _norm_pdf(x: np.ndarray, mu: float, sd: float) -> np.ndarray:
    s = max(sd, 1e-4)
    return np.exp(-0.5 * ((x - mu) / s) ** 2) / (s * math.sqrt(2.0 * math.pi))


def plot_dup_ks_panel(
    out_prefix: str | Path,
    blocks_ks: Optional[pd.DataFrame] = None,
    wgd_peaks: Optional[pd.DataFrame] = None,
    dup_genes: Optional[pd.DataFrame] = None,
    ks_col: str = "median_ks",
    ks_max: float = 3.0,
    species_name: str = "Focal Species",
    figsize: Optional[tuple[float, float]] = None,
    formats: Sequence[str] = ("svg", "pdf"),
) -> List[Path]:
    """Render a 1- or 2-panel figure showing Block-median Ks GMM WGD peaks and/or 6-class duplication modes."""
    apply_publication_style()

    has_ks = blocks_ks is not None and ks_col in blocks_ks.columns and len(blocks_ks) > 0
    has_dup = dup_genes is not None and "dup_class" in dup_genes.columns and len(dup_genes) > 0
    if not has_ks and not has_dup:
        raise ValueError("Provide at least one of blocks_ks (with median_ks) or dup_genes (with dup_class).")

    n_panels = int(has_ks) + int(has_dup)
    if figsize is None:
        figsize = (11.2, 4.3) if n_panels == 2 else (6.0, 4.3)

    fig, axes = plt.subplots(1, n_panels, figsize=figsize)
    if n_panels == 1:
        axes = [axes]
    ax_idx = 0

    # Panel A: Block-median Ks distribution + GMM Gaussian components
    if has_ks:
        ax = axes[ax_idx]
        ax_idx += 1
        vals = blocks_ks[ks_col].to_numpy(dtype=np.float64)
        if wgd_peaks is not None and len(wgd_peaks) and "wgd_component" in blocks_ks:
            # Match the empirical sample to the supplied mixture assignments.
            vals = vals[blocks_ks.wgd_component.fillna(-1).to_numpy() >= 0]
        vals = vals[np.isfinite(vals) & (vals >= 0.0) & (vals <= ks_max)]

        if len(vals) > 0:
            bins = min(40, max(10, int(math.sqrt(len(vals)) * 2.2)))
            ax.hist(
                vals,
                bins=bins,
                range=(0.0, ks_max),
                density=True,
                color="#94A3B8",
                alpha=0.45,
                edgecolor="#475569",
                linewidth=0.6,
                label="Block median $K_s$",
            )

            if wgd_peaks is not None and len(wgd_peaks) > 0:
                x_grid = np.linspace(0.0, ks_max, 500)
                total_density = np.zeros_like(x_grid)
                comp_colors = ["#1D3557", "#E76F51", "#2A9D8F", "#9B5DE5", "#F4A261"]

                for i, r in enumerate(wgd_peaks.itertuples(index=False)):
                    mu = float(r.peak_ks)
                    sd = float(r.std_ks)
                    wt = float(r.weight)
                    cid = int(r.component_id)
                    col = comp_colors[i % len(comp_colors)]
                    y_comp = wt * _norm_pdf(x_grid, mu, sd)
                    total_density += y_comp

                    lbl = f"Component {cid}: μ = {mu:.2f}"
                    ax.plot(x_grid, y_comp, color=col, linewidth=2.0, label=lbl)
                    ax.fill_between(x_grid, 0.0, y_comp, color=col, alpha=0.14)
                    ax.axvline(mu, color=col, linestyle="--", linewidth=1.1, alpha=0.85)

                ax.plot(x_grid, total_density, color="#111827", linewidth=1.6, linestyle="-", label="Mixture density")

        ax.set_xlim(0.0, ks_max)
        ax.grid(axis="y")
        ax.set_xlabel(f"Block median $K_s$  ({len(vals):,}/{len(blocks_ks):,} blocks shown)")
        ax.set_ylabel("Density")
        prefix = "A  " if n_panels == 2 else ""
        ax.set_title(f"{prefix}Exploratory $K_s$ distribution ({species_name})", loc="left", pad=8)
        handles, _labels = ax.get_legend_handles_labels()
        if handles:
            ax.legend(loc="upper center", bbox_to_anchor=(0.5,-0.18), ncol=2, fontsize=8)

    # Panel B: 6-class mutually exclusive gene duplication mode bar chart
    if has_dup:
        ax = axes[ax_idx]
        counts = dup_genes["dup_class"].value_counts().to_dict()
        if sum(counts.get(c,0) for c in DUP_CLASSES) != len(dup_genes):
            raise ValueError("Missing or unknown duplication class; cannot plot an exhaustive breakdown.")
        total = max(1, len(dup_genes))

        classes = list(DUP_CLASSES)
        vals_c = [int(counts.get(c, 0)) for c in classes]
        pcts = [100.0 * v / total for v in vals_c]
        colors = [DUP_COLOR_MAP[c] for c in classes]

        y_pos = np.arange(len(classes))
        bars = ax.barh(y_pos, vals_c, color=colors, edgecolor="#1F2933", linewidth=0.6, height=0.64)
        ax.invert_yaxis()
        ax.set_yticks(y_pos)
        ax.set_yticklabels(classes, fontweight="bold")
        ax.grid(axis="x")
        ax.set_xlabel("Number of genes")

        xmax = max(vals_c) if vals_c else 1
        ax.set_xlim(0, xmax * 1.32)
        no_support = ("is_outgroup_ancestral" in dup_genes and
                      not dup_genes["is_outgroup_ancestral"].astype(str).str.lower().isin(["true","1"]).any())
        for cls, bar, cnt, pct in zip(classes, bars, vals_c, pcts):
            ax.text(
                bar.get_width() + xmax * 0.02,
                bar.get_y() + bar.get_height() * 0.5,
                "No outgroup support" if cls == "Transposed" and no_support and not cnt else f"{cnt:,} ({pct:.1f}%)",
                va="center",
                ha="left",
                fontsize=8.5,
                color="#1F2933",
            )

        prefix = "B  " if n_panels == 2 else ""
        ax.set_title(f"{prefix}Gene Duplication Modes (n = {total:,})", loc="left", pad=8)

    fig.tight_layout(w_pad=2.4)
    return save_figure(fig, out_prefix, formats=formats)
