"""Publication-grade Syntenic Depth histogram plot (WGD ploidy ratio diagnostic, SVG/PDF)."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np

from omnisyn.analysis.syntenic_depth import SyntenicDepthResult
from omnisyn.plotting.style import PALETTE, apply_publication_style, save_figure


def plot_syntenic_depth(
    depth_res: SyntenicDepthResult,
    out_prefix: str | Path,
    species_a: str = "Species A",
    species_b: str = "Species B",
    figsize: tuple[float, float] = (10.6, 4.2),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> List[Path]:
    """Render a 2-panel syntenic depth distribution plot (matching JCVI depth histogram, upgraded styling)."""
    apply_publication_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

    panels = [
        (
            ax1,
            depth_res.hist_a,
            int(depth_res.summary["modal_nonzero_depth_a"]),
            f"A  {species_a} depth in {species_b}",
            f"Syntenic depth in {species_b}",
        ),
        (
            ax2,
            depth_res.hist_b,
            int(depth_res.summary["modal_nonzero_depth_b"]),
            f"B  {species_b} depth in {species_a}",
            f"Syntenic depth in {species_a}",
        ),
    ]

    ymax = max(10., *(float(p[1]["percentage"].max()) for p in panels))
    for ax, hdf, modal_d, panel_title, xlabel in panels:
        labels = hdf["depth_label"].astype(str).tolist()
        pcts = hdf["percentage"].to_numpy(dtype=float)
        cnts = hdf["n_genes"].to_numpy(dtype=int)
        dvals = hdf["depth_val"].to_numpy(dtype=int)

        colors = []
        for dv in dvals:
            if dv == 0:
                colors.append("#CBD5E1")
            elif dv == modal_d and modal_d > 0:
                colors.append(PALETTE["inverted"])
            else:
                colors.append(PALETTE["seq"])

        x = np.arange(len(labels))
        bars = ax.bar(x, pcts, color=colors, edgecolor="#1F2933", linewidth=0.65, width=0.62)

        ax.set_ylim(0.0, ymax * 1.24)
        for bar, pct, cnt, dv in zip(bars, pcts, cnts, dvals):
            is_modal = (dv == modal_d and modal_d > 0)
            ax.text(
                bar.get_x() + bar.get_width() * 0.5,
                bar.get_height() + ymax * 0.025,
                ("<0.1%" if 0 < pct < 0.1 else f"{pct:.1f}%") + f"\n({cnt:,})",
                ha="center",
                va="bottom",
                fontsize=7.8,
                fontweight="bold" if is_modal else "normal",
                color=PALETTE["inverted"] if is_modal else "#1F2933",
            )

        ax.set_xticks(x)
        ax.set_xticklabels([f"≥{l[:-1]}" if l.endswith("+") else l for l in labels], fontweight="bold")
        ax.grid(axis="y")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Percentage of genes (%)")
        ax.set_title(panel_title, loc="left", pad=8)

    fig.suptitle(
        title or f"Syntenic depth  |  Highlight: most frequent nonzero depth",
        fontsize=11.5,
        fontweight="bold",
        y=1.03,
    )
    fig.tight_layout(w_pad=2.2)
    return save_figure(fig, out_prefix, formats=formats)
