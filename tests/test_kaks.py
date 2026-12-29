"""Unit tests for Numba codon alignment and NG86 / YN00 Ka/Ks accuracy."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from omnisyn.core.kaks import (
    _CODON_AA,
    _CODON_B,
    _INT_TO_BASE,
    _IS_TS,
    compute_kaks_from_aligned_cds,
    compute_kaks_pairs,
)


def _codon_int_to_str(c: int) -> str:
    return (
        _INT_TO_BASE[int(_CODON_B[c, 0])]
        + _INT_TO_BASE[int(_CODON_B[c, 1])]
        + _INT_TO_BASE[int(_CODON_B[c, 2])]
    )


def _simulate_codon_pair(
    n_codons: int,
    true_ds: float,
    omega: float,
    kappa: float,
    rng: np.random.Generator,
) -> tuple[str, str]:
    """Simulate continuous-time Markov codon evolution (GY94/HKY85) with exact target dS, omega, kappa."""
    sense = [c for c in range(64) if _CODON_AA[c] >= 0]
    pi_b = np.array([0.25, 0.25, 0.25, 0.25], dtype=np.float64)

    # Build 61x61 instantaneous rate matrix Q
    idx_map = {c: i for i, c in enumerate(sense)}
    Q = np.zeros((61, 61), dtype=np.float64)
    syn_rate_total = 0.0
    for i, c1 in enumerate(sense):
        for p in range(3):
            b_orig = int(_CODON_B[c1, p])
            for b_new in range(4):
                if b_new == b_orig:
                    continue
                b0 = b_new if p == 0 else int(_CODON_B[c1, 0])
                b1 = b_new if p == 1 else int(_CODON_B[c1, 1])
                b2 = b_new if p == 2 else int(_CODON_B[c1, 2])
                c2 = b0 * 16 + b1 * 4 + b2
                if _CODON_AA[c2] < 0:
                    continue
                j = idx_map[c2]
                rate = pi_b[b_new] * (kappa if _IS_TS[b_orig, b_new] == 1 else 1.0)
                if _CODON_AA[c1] == _CODON_AA[c2]:
                    Q[i, j] = rate
                    syn_rate_total += rate / 61.0
                else:
                    Q[i, j] = rate * omega

    # Normalize Q so that expected synonymous substitutions per synonymous site per unit time = 1
    # Expected fraction of synonymous sites per codon under uniform pi_b & kappa
    s_frac = syn_rate_total / (
        syn_rate_total
        + sum(
            pi_b[b_new] * (kappa if _IS_TS[int(_CODON_B[c1, p]), b_new] == 1 else 1.0)
            for c1 in sense
            for p in range(3)
            for b_new in range(4)
            if b_new != int(_CODON_B[c1, p])
            and _CODON_AA[
                (b_new if p == 0 else int(_CODON_B[c1, 0])) * 16
                + (b_new if p == 1 else int(_CODON_B[c1, 1])) * 4
                + (b_new if p == 2 else int(_CODON_B[c1, 2]))
            ]
            >= 0
            and _CODON_AA[
                (b_new if p == 0 else int(_CODON_B[c1, 0])) * 16
                + (b_new if p == 1 else int(_CODON_B[c1, 1])) * 4
                + (b_new if p == 2 else int(_CODON_B[c1, 2]))
            ]
            != _CODON_AA[c1]
        )
        / 61.0
    )
    # Time scaling: expected syn subs per codon = t * syn_rate_total; syn sites per codon = 3 * s_frac
    # => dS = t * syn_rate_total / (3 * s_frac)  => scale Q by 3 * s_frac / syn_rate_total
    scale = (3.0 * s_frac) / syn_rate_total
    Q *= scale
    for i in range(61):
        Q[i, i] = -np.sum(Q[i])

    # Matrix exponential P(t) = expm(Q * true_ds)
    from scipy.linalg import expm

    P = expm(Q * true_ds)
    P = np.clip(P, 0.0, 1.0)
    P /= P.sum(axis=1, keepdims=True)

    start_idx = rng.integers(0, 61, size=n_codons)
    end_idx = np.array([rng.choice(61, p=P[i]) for i in start_idx])

    cds_a = "".join(_codon_int_to_str(sense[i]) for i in start_idx)
    cds_b = "".join(_codon_int_to_str(sense[i]) for i in end_idx)
    return cds_a, cds_b


def test_exact_boundary_cases_ng86_and_yn00() -> None:
    # 1. Identical sequence -> Ka == 0, Ks == 0
    cds1 = "ATG" + "GCT" * 50 + "TTT" * 50 + "TAA"
    res0 = compute_kaks_from_aligned_cds(cds1, cds1)
    assert res0["n_codons"] == 101
    assert res0["ka_ng86"] == 0.0
    assert res0["ks_ng86"] == 0.0
    assert res0["ka_yn00"] == 0.0
    assert res0["ks_yn00"] == 0.0

    # 2. Pure synonymous mutations across balanced 4-fold codons (Ala/Val/Pro/Thr/Gly): Ka == 0, Ks > 0.25
    cds_a = "ATG" + "GCT" * 25 + "GTC" * 25 + "CCA" * 25 + "ACG" * 25
    cds_b = (
        "ATG"
        + "GCC" * 8 + "GCT" * 17
        + "GTT" * 8 + "GTC" * 17
        + "CCG" * 8 + "CCA" * 17
        + "ACT" * 6 + "ACG" * 19
    )
    res_syn = compute_kaks_from_aligned_cds(cds_a, cds_b)
    assert res_syn["ka_ng86"] == 0.0
    assert res_syn["ka_yn00"] == 0.0
    assert res_syn["ks_ng86"] > 0.25
    assert res_syn["ks_yn00"] > 0.25

    # 3. Pure nonsynonymous mutations (GCT [Ala] -> GAT [Asp]): Ks == 0, Ka > 0
    cds_ns_a = "ATG" + "GCT" * 100
    cds_ns_b = "ATG" + "GAT" * 20 + "GCT" * 80
    res_ns = compute_kaks_from_aligned_cds(cds_ns_a, cds_ns_b)
    assert res_ns["ks_ng86"] == 0.0
    assert res_ns["ks_yn00"] == 0.0
    assert res_ns["ka_ng86"] > 0.08
    # PAML 4.10.10, weighting=0; see benchmarks/ks_boundary_check.py.
    assert abs(res_ns["ka_yn00"] - 0.0730) <= 0.00005
    assert abs(res_ns["s_sites_yn00"] - 10.1) <= 0.05


def test_yn00_censoring_and_fallback():
    from omnisyn.core.kaks import _distance
    pi = np.full(4, .25)
    for p,q,flag in [(.5,.25,4),(.7,.4,5)]:
        d,_,s = _distance(p,q,pi)
        assert math.isnan(d) and s == flag
    d,_,s = _distance(.4,.25,pi)
    assert s == 3 and abs(d + .75*math.log(1-4*.65/3)) < 1e-10
    assert compute_kaks_from_aligned_cds("---","NNN")["ks_yn00_status"] == "unavailable"


def test_markov_simulated_yn00_calibration() -> None:
    rng = np.random.default_rng(2026)
    true_ds_grid = [0.1, 0.25, 0.5, 0.8, 1.2]
    est_yn = []
    est_ng = []
    est_omega = []
    for ds in true_ds_grid:
        ca, cb = _simulate_codon_pair(n_codons=1200, true_ds=ds, omega=0.2, kappa=3.5, rng=rng)
        res = compute_kaks_from_aligned_cds(ca, cb)
        est_yn.append(res["ks_yn00"])
        est_ng.append(res["ks_ng86"])
        est_omega.append(res["omega_yn00"])

    # Strong linear calibration against true simulated dS (r > 0.99)
    r_yn = float(np.corrcoef(true_ds_grid, est_yn)[0, 1])
    assert r_yn > 0.99
    # Under kappa=3.5, YN00 should stay closer to true dS at high divergence (dS=1.2) than NG86
    assert abs(est_yn[-1] - 1.2) < 0.25
    assert all(0.12 < om < 0.30 for om in est_omega)


def test_parallel_batch_with_indels_and_output_files(tmp_path: Path) -> None:
    rng = np.random.default_rng(77)
    ca1, cb1 = _simulate_codon_pair(n_codons=300, true_ds=0.4, omega=0.15, kappa=2.5, rng=rng)
    # Introduce a 3-codon insertion (indel) into cb1 to verify NW protein alignment + back-translation
    cb1_indel = cb1[:300] + "ATG" + "GCT" + "TTT" + cb1[300:]

    ca2, cb2 = _simulate_codon_pair(n_codons=300, true_ds=0.8, omega=0.25, kappa=2.0, rng=rng)

    cds_a = {"A1": ca1 + "TAA", "A2": ca2 + "TGA"}
    cds_b = {"B1": cb1_indel + "TAA", "B2": cb2 + "TAG"}

    pairs = pd.DataFrame(
        [
            {"block_id": "BLK00001", "gene_a": "A1", "gene_b": "B1"},
            {"block_id": "BLK00001", "gene_a": "A2", "gene_b": "B2"},
        ]
    )
    res = compute_kaks_pairs(pairs, cds_a=cds_a, cds_b=cds_b, outdir=tmp_path / "ks")

    assert len(res.table) == 2
    assert res.table.loc[0, "n_codons"] >= 295
    assert 0.25 < res.table.loc[0, "ks_yn00"] < 0.60
    assert 0.55 < res.table.loc[1, "ks_yn00"] < 1.15
    assert math.isfinite(res.table.loc[0, "ka_ks_yn00"])
    assert (tmp_path / "ks" / "kaks_pairs.tsv").exists()
    assert (tmp_path / "ks" / "kaks_summary.json").exists()
