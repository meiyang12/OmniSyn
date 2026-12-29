"""Block-median Ks aggregation and Gaussian Mixture Model (BIC) WGD peak dating."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture


@dataclass
class WGDModelResult:
    """Result of block-median Ks aggregation and GMM/BIC WGD peak fitting."""

    blocks_ks: pd.DataFrame
    peaks: pd.DataFrame
    summary: Dict[str, object]


def summarize_block_ks(
    blocks_df: pd.DataFrame,
    anchors_kaks_df: pd.DataFrame,
    ks_col: str = "ks_yn00",
    ka_col: str = "ka_yn00",
    omega_col: str = "ka_ks_yn00",
    ks_min: float = 0.0,
    ks_max: float = 5.0,
) -> pd.DataFrame:
    """Aggregate per-anchor Ka/Ks statistics onto synteny blocks (robust block medians)."""
    if "block_id" not in anchors_kaks_df.columns:
        raise ValueError("anchors_kaks_df must contain a 'block_id' column.")
    if ks_col not in anchors_kaks_df.columns:
        raise ValueError(f"Column '{ks_col}' not found in anchors_kaks_df.")

    df = anchors_kaks_df.copy()
    valid_mask = np.isfinite(df[ks_col].to_numpy(dtype=np.float64)) & (df[ks_col] >= ks_min) & (df[ks_col] <= ks_max)
    valid = df.loc[valid_mask]

    agg_rows: List[dict] = []
    grouped = valid.groupby("block_id", sort=False)
    for bid, sub in grouped:
        ks_vals = sub[ks_col].to_numpy(dtype=np.float64)
        q25, med, q75 = np.percentile(ks_vals, [25.0, 50.0, 75.0])
        row = {
            "block_id": str(bid),
            "n_valid_ks": int(len(ks_vals)),
            "median_ks": round(float(med), 5),
            "mean_ks": round(float(np.mean(ks_vals)), 5),
            "std_ks": round(float(np.std(ks_vals, ddof=1)) if len(ks_vals) > 1 else 0.0, 5),
            "iqr_ks": round(float(q75 - q25), 5),
        }
        if ka_col in sub.columns:
            ka_v = sub[ka_col].to_numpy(dtype=np.float64)
            ka_v = ka_v[np.isfinite(ka_v)]
            row["median_ka"] = round(float(np.median(ka_v)), 5) if len(ka_v) > 0 else float("nan")
        if omega_col in sub.columns:
            om_v = sub[omega_col].to_numpy(dtype=np.float64)
            om_v = om_v[np.isfinite(om_v)]
            row["median_ka_ks"] = round(float(np.median(om_v)), 5) if len(om_v) > 0 else float("nan")
        agg_rows.append(row)

    agg_df = pd.DataFrame(agg_rows)
    if len(agg_df) == 0:
        out = blocks_df.copy()
        for col in ("n_valid_ks", "median_ks", "mean_ks", "std_ks", "iqr_ks", "median_ka", "median_ka_ks"):
            out[col] = np.nan
        out["n_valid_ks"] = 0
        return out

    merged = blocks_df.merge(agg_df, on="block_id", how="left")
    merged["n_valid_ks"] = merged["n_valid_ks"].fillna(0).astype(int)
    return merged


def fit_wgd_gmm(
    blocks_ks_df: pd.DataFrame,
    ks_col: str = "median_ks",
    ks_min: float = 0.02,
    ks_max: float = 5.0,
    max_components: int = 5,
    min_blocks_per_component: int = 3,
    min_weight: float = 0.05,
    min_std: float = 0.01,
    weight_by_anchors: bool = False,
    mu_rate: Optional[float] = None,
    random_state: int = 42,
    outdir: Optional[str | Path] = None,
) -> WGDModelResult:
    """Fit 1D Gaussian Mixture Models with BIC model selection to infer WGD / speciation Ks peaks.

    Parameters
    ----------
    blocks_ks_df : DataFrame produced by `summarize_block_ks` (must have `ks_col`).
    ks_col : column containing block-level Ks values (default `median_ks`).
    ks_min, ks_max : range of Ks values included in GMM fitting (filters recent/saturated blocks).
    max_components : maximum number of Gaussian components evaluated via BIC.
    min_blocks_per_component : minimum blocks needed per component to avoid overfitting.
    min_weight : reject multi-component models with any component weight below this floor.
    min_std : reject multi-component models with degenerate collapsed variance below this floor.
    weight_by_anchors : if True, replicate each block's Ks proportional to `n_valid_ks` (capped at 50).
    mu_rate : optional synonymous substitution rate (substitutions/site/year) to estimate MYA = Ks / (2 * mu) / 1e6.
    """
    df = blocks_ks_df.copy()
    vals = df[ks_col].to_numpy(dtype=np.float64)
    mask = np.isfinite(vals) & (vals >= ks_min) & (vals <= ks_max)
    valid_idx = np.where(mask)[0]
    n_valid_blocks = int(len(valid_idx))

    df["wgd_component"] = -1
    df["wgd_posterior"] = np.nan

    peak_cols = [
        "component_id",
        "peak_ks",
        "std_ks",
        "weight",
        "n_blocks_assigned",
        "estimated_age_mya",
    ]

    if n_valid_blocks < max(3, min_blocks_per_component):
        peaks_df = pd.DataFrame(columns=peak_cols)
        summary: Dict[str, object] = {
            "n_total_blocks": len(df),
            "n_blocks_fitted": n_valid_blocks,
            "best_k": 0,
            "bic_by_k": {},
            "ks_range": [ks_min, ks_max],
            "mu_rate": mu_rate,
            "note": "Too few valid blocks for GMM WGD peak fitting.",
        }
        if outdir is not None:
            _save_wgd_outputs(outdir, df, peaks_df, summary)
        return WGDModelResult(blocks_ks=df, peaks=peaks_df, summary=summary)

    # Construct fitting vector
    if weight_by_anchors and "n_valid_ks" in df.columns:
        reps = np.clip(df.iloc[valid_idx]["n_valid_ks"].to_numpy(dtype=int), 1, 50)
        X_fit = np.repeat(vals[valid_idx], reps).reshape(-1, 1)
    else:
        X_fit = vals[valid_idx].reshape(-1, 1)

    X_blocks = vals[valid_idx].reshape(-1, 1)

    max_k = min(max_components, max(1, n_valid_blocks // min_blocks_per_component))
    bic_by_k: Dict[int, float] = {}
    best_model: Optional[GaussianMixture] = None
    best_bic = float("inf")
    best_k = 1

    for k in range(1, max_k + 1):
        gm = GaussianMixture(
            n_components=k,
            covariance_type="full",
            n_init=10,
            max_iter=500,
            reg_covar=1e-4,
            random_state=random_state,
        )
        gm.fit(X_fit)
        bic = float(gm.bic(X_fit))
        bic_by_k[k] = round(bic, 4)

        stds = np.sqrt(gm.covariances_.reshape(-1))
        weights = gm.weights_.reshape(-1)
        if k > 1:
            if np.any(weights < min_weight) or np.any(stds < min_std):
                continue

        if bic < best_bic:
            best_bic = bic
            best_model = gm
            best_k = k

    assert best_model is not None
    means = best_model.means_.reshape(-1)
    stds = np.sqrt(best_model.covariances_.reshape(-1))
    weights = best_model.weights_.reshape(-1)

    # Order components from youngest (lowest Ks) to oldest (highest Ks)
    order = np.argsort(means)
    inv_map = {int(old_c): new_c + 1 for new_c, old_c in enumerate(order)}

    probs = best_model.predict_proba(X_blocks)
    raw_assign = np.argmax(probs, axis=1)
    max_prob = probs[np.arange(len(valid_idx)), raw_assign]
    mapped_assign = np.array([inv_map[int(c)] for c in raw_assign], dtype=int)

    df.iloc[valid_idx, df.columns.get_loc("wgd_component")] = mapped_assign
    df.iloc[valid_idx, df.columns.get_loc("wgd_posterior")] = np.round(max_prob, 5)

    peak_rows: List[dict] = []
    for new_id, old_c in enumerate(order, start=1):
        pk_ks = float(means[old_c])
        age_mya = (
            round(pk_ks / (2.0 * mu_rate) / 1e6, 3)
            if (mu_rate is not None and mu_rate > 0.0)
            else float("nan")
        )
        n_assigned = int(np.sum(mapped_assign == new_id))
        peak_rows.append(
            {
                "component_id": new_id,
                "peak_ks": round(pk_ks, 5),
                "std_ks": round(float(stds[old_c]), 5),
                "weight": round(float(weights[old_c]), 5),
                "n_blocks_assigned": n_assigned,
                "estimated_age_mya": age_mya,
            }
        )

    peaks_df = pd.DataFrame(peak_rows, columns=peak_cols)
    summary = {
        "n_total_blocks": len(df),
        "n_blocks_fitted": n_valid_blocks,
        "best_k": best_k,
        "best_bic": round(best_bic, 4),
        "bic_by_k": {str(k): v for k, v in bic_by_k.items()},
        "ks_range": [ks_min, ks_max],
        "mu_rate": mu_rate,
        "peaks": peak_rows,
    }

    if outdir is not None:
        _save_wgd_outputs(outdir, df, peaks_df, summary)

    return WGDModelResult(blocks_ks=df, peaks=peaks_df, summary=summary)


def _save_wgd_outputs(
    outdir: str | Path,
    blocks_ks: pd.DataFrame,
    peaks: pd.DataFrame,
    summary: Dict[str, object],
) -> None:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    blocks_ks.to_csv(out / "synteny_blocks_ks.tsv", sep="\t", index=False)
    peaks.to_csv(out / "wgd_peaks.tsv", sep="\t", index=False)
    with open(out / "wgd_model.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)
