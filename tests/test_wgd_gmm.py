"""Unit tests for block-median Ks aggregation and GMM/BIC WGD peak dating."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from omnisyn.analysis.wgd_gmm import fit_wgd_gmm, summarize_block_ks


def test_wgd_gmm_detects_two_wgd_peaks_and_ages(tmp_path: Path) -> None:
    rng = np.random.default_rng(42)

    # Simulate 90 synteny blocks from two distinct WGD events:
    # Young WGD (alpha): 45 blocks around Ks = 0.35 (sd = 0.06)
    # Ancient WGD (beta): 45 blocks around Ks = 1.25 (sd = 0.14)
    block_rows = []
    anchor_rows = []
    for i in range(90):
        bid = f"BLK{i + 1:05d}"
        true_mu = 0.35 if i < 45 else 1.25
        true_sd = 0.06 if i < 45 else 0.14
        blk_ks = float(np.clip(rng.normal(true_mu, true_sd), 0.05, 3.0))
        block_rows.append({"block_id": bid, "n_anchors": 15, "score": 700.0})
        # 15 anchors per block scattered around blk_ks
        for a in range(15):
            a_ks = float(np.clip(rng.normal(blk_ks, 0.03), 0.01, 4.0))
            anchor_rows.append(
                {
                    "block_id": bid,
                    "gene_a": f"gA_{i}_{a}",
                    "gene_b": f"gB_{i}_{a}",
                    "ka_yn00": a_ks * 0.18,
                    "ks_yn00": a_ks,
                    "ka_ks_yn00": 0.18,
                }
            )

    blocks_df = pd.DataFrame(block_rows)
    anchors_df = pd.DataFrame(anchor_rows)

    blocks_ks = summarize_block_ks(blocks_df, anchors_df)
    assert len(blocks_ks) == 90
    assert (blocks_ks["n_valid_ks"] == 15).all()

    # Use grass rate mu = 6.5e-9 -> Ks=0.35 => ~26.9 MYA, Ks=1.25 => ~96.2 MYA
    res = fit_wgd_gmm(
        blocks_ks,
        ks_col="median_ks",
        max_components=5,
        mu_rate=6.5e-9,
        outdir=tmp_path / "wgd",
    )

    assert res.summary["best_k"] == 2
    assert len(res.peaks) == 2
    p1 = res.peaks.iloc[0]
    p2 = res.peaks.iloc[1]
    assert abs(p1["peak_ks"] - 0.35) < 0.05
    assert abs(p2["peak_ks"] - 1.25) < 0.08
    assert 22.0 < p1["estimated_age_mya"] < 32.0
    assert 85.0 < p2["estimated_age_mya"] < 108.0
    assert (tmp_path / "wgd" / "wgd_peaks.tsv").exists()
    assert (tmp_path / "wgd" / "wgd_model.json").exists()
    assert (tmp_path / "wgd" / "synteny_blocks_ks.tsv").exists()


def test_wgd_gmm_selects_single_peak() -> None:
    rng = np.random.default_rng(11)
    blocks_ks = pd.DataFrame(
        {
            "block_id": [f"BLK{i:05d}" for i in range(60)],
            "n_valid_ks": 12,
            "median_ks": np.clip(rng.normal(0.60, 0.08, size=60), 0.1, 2.0),
        }
    )
    res = fit_wgd_gmm(blocks_ks, ks_col="median_ks", max_components=4)
    assert res.summary["best_k"] == 1
    assert abs(res.peaks.iloc[0]["peak_ks"] - 0.60) < 0.05
