"""Publication-grade Sequence vs 3Di/Hybrid distant synteny gain comparison figure (SVG/PDF)."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omnisyn.plotting.style import PALETTE, apply_publication_style, save_figure


def plot_dual_mode_gain(
    seq_blocks: pd.DataFrame,
    hybrid_blocks: pd.DataFrame,
    out_prefix: str | Path,
    seq_anchors: Optional[pd.DataFrame] = None,
    hybrid_anchors: Optional[pd.DataFrame] = None,
    label_seq: str = "Sequence only (--mode seq)",
    label_hybrid: str = "Hybrid Seq + 3Di (--mode hybrid)",
    top_n_blocks: int = 20,
    figsize: tuple[float, float] = (11.2, 4.3),
    formats: Sequence[str] = ("svg", "pdf"),
    title: Optional[str] = None,
) -> List[Path]:
    """Compare synteny blocks & anchors recovered by Sequence-only vs Hybrid 3Di structural mode."""
    apply_publication_style()

    n_blk_seq = len(seq_blocks)
    n_blk_hyb = len(hybrid_blocks)
    n_anc_seq = int(seq_blocks["n_anchors"].sum()) if n_blk_seq > 0 else 0
    n_anc_hyb = int(hybrid_blocks["n_anchors"].sum()) if n_blk_hyb > 0 else 0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize, gridspec_kw={"width_ratios": [1.0, 1.35]})
    metrics = ["Blocks", "Anchors"]
    v_seq = [n_blk_seq, n_anc_seq]
    v_hyb = [n_blk_hyb, n_anc_hyb]
    if seq_anchors is not None and hybrid_anchors is not None:
        metrics.append("Unique genes A")
        for anc, blocks, values in ((seq_anchors,seq_blocks,v_seq),(hybrid_anchors,hybrid_blocks,v_hyb)):
            retained = anc[anc.block_id.isin(blocks.block_id)] if "block_id" in anc else anc
            values.append(retained["gene_a"].nunique())

    # Normalize each bar to its max for clean multi-scale side-by-side display, annotated with raw counts & % gain
    x = np.arange(len(metrics))
    w = 0.34
    norm_seq = [vs / max(vs, vh, 1) for vs, vh in zip(v_seq, v_hyb)]
    norm_hyb = [vh / max(vs, vh, 1) for vs, vh in zip(v_seq, v_hyb)]

    b1 = ax1.bar(x - w / 2, norm_seq, width=w, color=PALETTE["seq"], edgecolor="#111827", linewidth=0.6, label=label_seq)
    b2 = ax1.bar(x + w / 2, norm_hyb, width=w, color=PALETTE["3di_accent"], edgecolor="#111827", linewidth=0.6, label=label_hybrid)

    for rect, raw in zip(b1, v_seq):
        ax1.text(
            rect.get_x() + rect.get_width() * 0.5,
            rect.get_height() + 0.025,
            f"{raw:,}",
            ha="center", va="bottom", fontsize=8.5, color="#1F2933",
        )
    for rect, raw_h, raw_s in zip(b2, v_hyb, v_seq):
        gain_txt = f"{100 * (raw_h - raw_s) / raw_s:+.1f}%" if raw_s else "Δ n/a"
        ax1.text(
            rect.get_x() + rect.get_width() * 0.5,
            rect.get_height() + 0.025,
            f"{raw_h:,}\n({gain_txt})",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=PALETTE["3di_accent"],
        )

    ax1.set_xticks(x)
    ax1.set_xticklabels(metrics, fontweight="bold")
    ax1.grid(axis="y")
    ax1.set_ylim(0.0, 1.46)
    ax1.set_ylabel("Count / maximum within metric")
    ax1.set_title("A  Sequence and hybrid comparison", loc="left", pad=8)
    ax1.legend(loc="upper center", ncol=1, fontsize=8.2)

    # Panel B: Per-block anchor composition in Hybrid mode (Seq vs 3Di rescued anchors)
    if n_blk_hyb > 0:
        top_df = hybrid_blocks.sort_values("n_anchors", ascending=False).head(top_n_blocks).reset_index(drop=True)
        n_3di = top_df["n_3di_anchors"].to_numpy(dtype=int) if "n_3di_anchors" in top_df.columns else None
        n_tot = top_df["n_anchors"].to_numpy(dtype=int)
        if n_3di is not None and ((n_3di < 0) | (n_3di > n_tot)).any():
            raise ValueError("3Di counts outside block totals")
        n_seq_part = n_tot if n_3di is None else n_tot - n_3di
        labels = [str(b) for b in top_df["block_id"].tolist()]

        bx = np.arange(len(top_df))
        ax2.bar(bx, n_seq_part, color=PALETTE["seq"], edgecolor="#111827", linewidth=0.45, label="Total (source unavailable)" if n_3di is None else "Sequence anchors")
        if n_3di is not None:
            ax2.bar(bx, n_3di, bottom=n_seq_part, color=PALETTE["3di_accent"],
                    edgecolor="#111827", linewidth=0.45, hatch="//", label="3Di anchors")
        ax2.set_xticks(bx)
        ax2.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.5)
        ax2.grid(axis="y")
        ax2.set_ylabel("Anchors per synteny block")
        ax2.set_xlabel(f"Top {len(top_df)} hybrid blocks")
        ax2.legend(loc="upper right", fontsize=8)
    else:
        ax2.text(0.5, 0.5, "No hybrid blocks", ha="center", va="center", transform=ax2.transAxes)

    ax2.set_title("B  Anchor Composition per Hybrid Block", loc="left", pad=8)
    if title:
        fig.suptitle(title, fontsize=12, fontweight="bold", y=1.03)

    fig.tight_layout(w_pad=2.2)
    return save_figure(fig, out_prefix, formats=formats)
