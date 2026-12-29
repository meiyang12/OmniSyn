"""Numba-accelerated protein alignment, codon back-translation, and NG86 / YN00 Ka/Ks calculator."""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numba as nb
import numpy as np
import pandas as pd

from omnisyn.io.fasta import read_fasta, translate_cds

# ---------------------------------------------------------------------------
# Standard genetic code & BLOSUM62 static tables (compiled into Numba constants)
# ---------------------------------------------------------------------------

# Base encoding: T=0, C=1, A=2, G=3 (matches PAML yn00 convention: T,C,A,G)
_BASE_TO_INT = {"T": 0, "U": 0, "C": 1, "A": 2, "G": 3}
_INT_TO_BASE = ("T", "C", "A", "G")

# Standard 20 amino acids + X (index 20)
_AA_ORDER = "ARNDCQEGHILKMFPSTWYVX"
_AA_TO_INT = {aa: idx for idx, aa in enumerate(_AA_ORDER)}

# BLOSUM62 21x21 matrix (last row/col = X)
_BLOSUM62_RAW = np.array(
    [
        # A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  X
        [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0, 0],  # A
        [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1],  # R
        [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-1],  # N
        [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-1],  # D
        [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-2],  # C
        [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-1],  # Q
        [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-1],  # E
        [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1],  # G
        [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-1],  # H
        [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-1],  # I
        [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-1],  # L
        [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-1],  # K
        [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-1],  # M
        [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-1],  # F
        [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2],  # P
        [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0],  # S
        [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0, 0],  # T
        [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-2],  # W
        [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-1],  # Y
        [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-1],  # V
        [ 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-1],  # X
    ],
    dtype=np.int16,
)

# Build 64-codon tables (index = b0*16 + b1*4 + b2 with T=0, C=1, A=2, G=3)
def _build_genetic_code_tables() -> Tuple[
    np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray
]:
    codon_aa = np.full(64, -1, dtype=np.int8)  # -1 = stop codon
    codon_b = np.zeros((64, 3), dtype=np.int8)
    for b0 in range(4):
        for b1 in range(4):
            for b2 in range(4):
                c = b0 * 16 + b1 * 4 + b2
                codon_b[c, 0] = b0
                codon_b[c, 1] = b1
                codon_b[c, 2] = b2
                tri = _INT_TO_BASE[b0] + _INT_TO_BASE[b1] + _INT_TO_BASE[b2]
                aa = translate_cds(tri, strip_terminal_stop=False)
                codon_aa[c] = -1 if aa == "*" else _AA_TO_INT.get(aa, 20)

    # NG86 synonymous and nonsynonymous sites per sense codon (PAML NG86 convention: S+N=3)
    ng_s_site = np.zeros(64, dtype=np.float64)
    ng_n_site = np.zeros(64, dtype=np.float64)
    # 4-fold and 0-fold site flags per (codon, pos) for YN00 kappa estimation
    degen_class = np.zeros((64, 3), dtype=np.int8)  # 4 = 4-fold, 0 = 0-fold, 2 = 2-fold/other

    for c in range(64):
        if codon_aa[c] < 0:
            continue
        s_sum = 0.0
        n_sum = 0.0
        for pos in range(3):
            b_orig = codon_b[c, pos]
            n_syn = 0
            n_nonstop = 0
            for b_new in range(4):
                if b_new == b_orig:
                    continue
                nb_arr = codon_b[c].copy()
                nb_arr[pos] = b_new
                c_new = int(nb_arr[0]) * 16 + int(nb_arr[1]) * 4 + int(nb_arr[2])
                if codon_aa[c_new] >= 0:
                    n_nonstop += 1
                    if codon_aa[c_new] == codon_aa[c]:
                        n_syn += 1
            s_sum += n_syn / 3.0
            n_sum += (n_nonstop - n_syn) / 3.0
            if n_syn == 3:
                degen_class[c, pos] = 4
            elif n_syn == 0:
                degen_class[c, pos] = 0
            else:
                degen_class[c, pos] = 2
        ng_s_site[c] = s_sum
        ng_n_site[c] = n_sum

    # NG86 pairwise synonymous (sd) and nonsynonymous (nd) differences for all 64x64 sense codon pairs
    ng_sd = np.zeros((64, 64), dtype=np.float64)
    ng_nd = np.zeros((64, 64), dtype=np.float64)

    for c1 in range(64):
        if codon_aa[c1] < 0:
            continue
        for c2 in range(64):
            if codon_aa[c2] < 0 or c1 == c2:
                continue
            diffs = [p for p in range(3) if codon_b[c1, p] != codon_b[c2, p]]
            ndiff = len(diffs)
            if ndiff == 1:
                if codon_aa[c1] == codon_aa[c2]:
                    ng_sd[c1, c2] = 1.0
                else:
                    ng_nd[c1, c2] = 1.0
            elif ndiff == 2:
                p0, p1 = diffs
                # Two pathways: flip p0 then p1, or flip p1 then p0
                valid_s = 0.0
                valid_n = 0.0
                n_valid = 0
                for first_p in (p0, p1):
                    mid = codon_b[c1].copy()
                    mid[first_p] = codon_b[c2, first_p]
                    cm = int(mid[0]) * 16 + int(mid[1]) * 4 + int(mid[2])
                    if codon_aa[cm] < 0:
                        continue
                    s_path = (1.0 if codon_aa[c1] == codon_aa[cm] else 0.0) + (
                        1.0 if codon_aa[cm] == codon_aa[c2] else 0.0
                    )
                    valid_s += s_path
                    valid_n += 2.0 - s_path
                    n_valid += 1
                if n_valid > 0:
                    ng_sd[c1, c2] = valid_s / n_valid
                    ng_nd[c1, c2] = valid_n / n_valid
                else:
                    ng_nd[c1, c2] = 2.0
            else:
                # 3 differences: 6 shortest pathways (permutations of (0,1,2))
                perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
                valid_s = 0.0
                valid_n = 0.0
                n_valid = 0
                for p0, p1, _p2 in perms:
                    m1 = codon_b[c1].copy()
                    m1[p0] = codon_b[c2, p0]
                    cm1 = int(m1[0]) * 16 + int(m1[1]) * 4 + int(m1[2])
                    m2 = m1.copy()
                    m2[p1] = codon_b[c2, p1]
                    cm2 = int(m2[0]) * 16 + int(m2[1]) * 4 + int(m2[2])
                    if codon_aa[cm1] < 0 or codon_aa[cm2] < 0:
                        continue
                    s_path = (
                        (1.0 if codon_aa[c1] == codon_aa[cm1] else 0.0)
                        + (1.0 if codon_aa[cm1] == codon_aa[cm2] else 0.0)
                        + (1.0 if codon_aa[cm2] == codon_aa[c2] else 0.0)
                    )
                    valid_s += s_path
                    valid_n += 3.0 - s_path
                    n_valid += 1
                if n_valid > 0:
                    ng_sd[c1, c2] = valid_s / n_valid
                    ng_nd[c1, c2] = valid_n / n_valid
                else:
                    ng_nd[c1, c2] = 3.0

    # Pairwise base transition flag (T<->C: 0<->1; A<->G: 2<->3)
    is_ts = np.zeros((4, 4), dtype=np.int8)
    is_ts[0, 1] = is_ts[1, 0] = 1
    is_ts[2, 3] = is_ts[3, 2] = 1

    return codon_aa, codon_b, ng_s_site, ng_n_site, ng_sd, ng_nd, degen_class


(
    _CODON_AA,
    _CODON_B,
    _NG_S_SITE,
    _NG_N_SITE,
    _NG_SD,
    _NG_ND,
    _DEGEN_CLASS,
) = _build_genetic_code_tables()

_IS_TS = np.array(
    [
        [0, 1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0],
    ],
    dtype=np.int8,
)


# ---------------------------------------------------------------------------
# Numba LLVM kernels: Needleman-Wunsch protein aligner + NG86 + YN00
# ---------------------------------------------------------------------------


@nb.njit(cache=True)
def _nw_align_proteins(
    seq_a: np.ndarray,
    seq_b: np.ndarray,
    blosum: np.ndarray,
    gap_open: int = -11,
    gap_extend: int = -1,
) -> Tuple[np.ndarray, np.ndarray]:
    """Affine-gap Needleman-Wunsch global alignment returning matched codon index pairs (idx_a, idx_b)."""
    n = seq_a.shape[0]
    m = seq_b.shape[0]
    if n == 0 or m == 0:
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32)

    neg_inf = np.int32(-1_000_000_000)

    # Use rolling rows for M, Ix, Iy and a compact 1-byte traceback state matrix:
    # bits 0-1: state entering M (0=M, 1=Ix, 2=Iy)
    # bit 2: Ix came from M (0) or Ix (1)
    # bit 3: Iy came from M (0) or Iy (1)
    tb = np.zeros((n + 1, m + 1), dtype=np.uint8)

    M_prev = np.full(m + 1, neg_inf, dtype=np.int32)
    Ix_prev = np.full(m + 1, neg_inf, dtype=np.int32)
    Iy_prev = np.full(m + 1, neg_inf, dtype=np.int32)

    M_curr = np.empty(m + 1, dtype=np.int32)
    Ix_curr = np.empty(m + 1, dtype=np.int32)
    Iy_curr = np.empty(m + 1, dtype=np.int32)

    M_prev[0] = 0
    for j in range(1, m + 1):
        Iy_prev[j] = gap_open + (j - 1) * gap_extend
        tb[0, j] = np.uint8(8 if j > 1 else 0)

    for i in range(1, n + 1):
        aa_i = seq_a[i - 1]
        M_curr[0] = neg_inf
        Ix_curr[0] = gap_open + (i - 1) * gap_extend
        Iy_curr[0] = neg_inf
        tb[i, 0] = np.uint8(4 if i > 1 else 0)

        for j in range(1, m + 1):
            # Ix[i, j]: gap in seq_b (move from i-1, j)
            from_m = M_prev[j] + gap_open
            from_ix = Ix_prev[j] + gap_extend
            if from_m >= from_ix:
                Ix_curr[j] = from_m
                b_ix = np.uint8(0)
            else:
                Ix_curr[j] = from_ix
                b_ix = np.uint8(4)

            # Iy[i, j]: gap in seq_a (move from i, j-1)
            from_m2 = M_curr[j - 1] + gap_open
            from_iy = Iy_curr[j - 1] + gap_extend
            if from_m2 >= from_iy:
                Iy_curr[j] = from_m2
                b_iy = np.uint8(0)
            else:
                Iy_curr[j] = from_iy
                b_iy = np.uint8(8)

            # M[i, j]: align seq_a[i-1] with seq_b[j-1]
            sub = np.int32(blosum[aa_i, seq_b[j - 1]])
            best_m = M_prev[j - 1]
            b_m = np.uint8(0)
            if Ix_prev[j - 1] > best_m:
                best_m = Ix_prev[j - 1]
                b_m = np.uint8(1)
            if Iy_prev[j - 1] > best_m:
                best_m = Iy_prev[j - 1]
                b_m = np.uint8(2)
            M_curr[j] = best_m + sub
            tb[i, j] = np.uint8(b_m | b_ix | b_iy)

        # Swap rows
        M_prev, M_curr = M_curr, M_prev
        Ix_prev, Ix_curr = Ix_curr, Ix_prev
        Iy_prev, Iy_curr = Iy_curr, Iy_prev

    # Pick optimal terminal state at (n, m)
    state = 0
    best_end = M_prev[m]
    if Ix_prev[m] > best_end:
        best_end = Ix_prev[m]
        state = 1
    if Iy_prev[m] > best_end:
        state = 2

    max_len = n if n < m else m
    out_a = np.empty(max_len, dtype=np.int32)
    out_b = np.empty(max_len, dtype=np.int32)
    k = 0
    i = n
    j = m
    while i > 0 or j > 0:
        code = tb[i, j]
        if state == 0:
            if i == 0 or j == 0:
                break
            out_a[k] = i - 1
            out_b[k] = j - 1
            k += 1
            state = int(code & np.uint8(3))
            i -= 1
            j -= 1
        elif state == 1:
            if i == 0:
                break
            state = 1 if (code & np.uint8(4)) else 0
            i -= 1
        else:
            if j == 0:
                break
            state = 2 if (code & np.uint8(8)) else 0
            j -= 1

    # Reverse matched indices into 5'->3' order
    res_a = np.empty(k, dtype=np.int32)
    res_b = np.empty(k, dtype=np.int32)
    for idx in range(k):
        res_a[idx] = out_a[k - 1 - idx]
        res_b[idx] = out_b[k - 1 - idx]
    return res_a, res_b


@nb.njit(cache=True)
def _ng86_kernel(
    codons_a: np.ndarray,
    codons_b: np.ndarray,
    ng_s_site: np.ndarray,
    ng_n_site: np.ndarray,
    ng_sd: np.ndarray,
    ng_nd: np.ndarray,
) -> Tuple[float, float, float, float, int]:
    """Exact Nei & Gojobori (1986) Ka, Ks, S, N, n_codons on pre-aligned sense codon arrays (PAML-exact)."""
    L = codons_a.shape[0]
    S_raw = 0.0
    N_raw = 0.0
    Sd = 0.0
    Nd = 0.0
    n_valid = 0

    for i in range(L):
        c1 = codons_a[i]
        c2 = codons_b[i]
        if c1 < 0 or c2 < 0:
            continue
        n_valid += 1
        S_raw += 0.5 * (ng_s_site[c1] + ng_s_site[c2])
        N_raw += 0.5 * (ng_n_site[c1] + ng_n_site[c2])
        if c1 != c2:
            Sd += ng_sd[c1, c2]
            Nd += ng_nd[c1, c2]

    tot_raw = S_raw + N_raw
    if n_valid == 0 or tot_raw <= 0.0:
        return np.nan, np.nan, 0.0, 0.0, n_valid

    # PAML NG86 whole-sequence normalization (excludes stop mutations and scales S + N = 3 * n_valid)
    S = 3.0 * n_valid * (S_raw / tot_raw)
    N = 3.0 * n_valid - S
    if S <= 0.0 or N <= 0.0:
        return np.nan, np.nan, S, N, n_valid

    ps = Sd / S
    pn = Nd / N

    if ps <= 0.0:
        ks = 0.0
    elif ps < 0.75:
        ks = -0.75 * math.log(1.0 - (4.0 / 3.0) * ps)
    else:
        ks = np.nan

    if pn <= 0.0:
        ka = 0.0
    elif pn < 0.75:
        ka = -0.75 * math.log(1.0 - (4.0 / 3.0) * pn)
    else:
        ka = np.nan

    return ka, ks, S, N, n_valid


@nb.njit(cache=True)
def _distance(P, Q, pi):
    """Return distance, HKY kappa (negative if unidentified), and method code.

    Unweighted YN00 conventions. Never feed numerical saturation caps into
    downstream medians, ratios or mixture fits.
    """
    if P + Q > 1.0:
        return np.nan, 1.0, 5
    if Q >= 1e-10:
        y, r = pi[0]+pi[1], pi[2]+pi[3]
        tc, ag = pi[0]*pi[1], pi[2]*pi[3]
        if y > 0 and r > 0 and tc + ag > 0:
            a = tc/y + ag/r
            b = tc + ag
            c = y*r
            v = 1 - Q/(2*c)
            u = 1 - (P + (a-b)*Q/c)/(2*a)
            if min(u,v) > 1e-12:
                x, z = -math.log(u), -math.log(v)
                d = 2 * (a*(x-z) + (b+c)*z)
                return d, min(999., 1 + (x/z-1)*a/b), 1
        u, v = 1-2*P-Q, 1-2*Q
        if min(u,v) > 1e-12:
            x, z = -math.log(u), -math.log(v)
            return .5*x + .25*z, min(999., 2*x/z-1), 2
    if P + Q < .75 - 1e-12:
        return -.75*math.log1p(-4*(P+Q)/3), -1., 3
    return np.nan, -1., 4


_YN_STATUS = ("unavailable", "F84", "K80", "JC69", "saturated", "out_of_domain")


@nb.njit(cache=True)
def _yn00_kernel(
    codons_a: np.ndarray,
    codons_b: np.ndarray,
    codon_aa: np.ndarray,
    codon_b: np.ndarray,
    degen_class: np.ndarray,
    is_ts: np.ndarray,
) -> Tuple[float, float, float, float, float, int, int]:
    """Yang & Nielsen (2000) Ka, Ks, kappa, S, N, n_codons on aligned sense codon arrays."""
    L = codons_a.shape[0]
    if L == 0:
        return np.nan, np.nan, np.nan, 0.0, 0.0, 0, 0

    # 1. Empirical nucleotide frequencies per codon position (3 x 4) and overall (4)
    pos_counts = np.zeros((3, 4), dtype=np.float64)
    codon_counts = np.zeros((2,64), dtype=np.float64)
    n_valid = 0

    # Counters for 4-fold and 0-fold sites to estimate kappa (F84)
    n4 = 0.0
    ts4 = 0.0
    tv4 = 0.0
    pi4 = np.zeros(4, dtype=np.float64)

    n0 = 0.0
    ts0 = 0.0
    tv0 = 0.0
    pi0 = np.zeros(4, dtype=np.float64)

    for i in range(L):
        c1 = codons_a[i]
        c2 = codons_b[i]
        if c1 < 0 or c2 < 0:
            continue
        n_valid += 1
        codon_counts[0,c1] += 1.0
        codon_counts[1,c2] += 1.0
        for p in range(3):
            b1 = codon_b[c1, p]
            b2 = codon_b[c2, p]
            pos_counts[p, b1] += 1.0
            pos_counts[p, b2] += 1.0

            d1 = degen_class[c1, p]
            d2 = degen_class[c2, p]
            if p == 2 and d1 == 4 and d2 == 4 and codon_aa[c1] == codon_aa[c2]:
                n4 += 1.0
                pi4[b1] += 1.0
                pi4[b2] += 1.0
                if b1 != b2:
                    if is_ts[b1, b2] == 1:
                        ts4 += 1.0
                    else:
                        tv4 += 1.0
            elif d1 == 0 and d2 == 0:
                n0 += 1.0
                pi0[b1] += 1.0
                pi0[b2] += 1.0
                if b1 != b2:
                    if is_ts[b1, b2] == 1:
                        ts0 += 1.0
                    else:
                        tv0 += 1.0

    if n_valid == 0:
        return np.nan, np.nan, np.nan, 0.0, 0.0, 0, 0

    # Estimate transition bias from eligible site counts, not difference counts.
    weight = 0.
    total = 0.
    for n, ts, tv, bases in ((n0,ts0,tv0,pi0), (n4,ts4,tv4,pi4)):
        if n > 0:
            _, bias, _ = _distance(ts/n, tv/n, bases/(2*n))
            if bias > 0:
                weight += n
                total += n*bias
    kappa = total/weight if weight else 4.6
    pi_eff = pos_counts / (2*n_valid)
    # Degenerate synthetic or very short sequences may have no possible
    # substitutions at all; regularize only those, not all low frequencies.
    sparse = False
    for p in range(3):
        if np.count_nonzero(pi_eff[p]) < 2:
            sparse = True
    if sparse:
        # Retain the conservative pooled prior for monomorphic positions.
        pooled = pos_counts.sum(axis=0)/(6*n_valid)
        for p in range(3):
            pi_eff[p] = .5*pooled + .125
    pi_codon = np.zeros(64)
    for c in range(64):
        if codon_aa[c] >= 0:
            pi_codon[c] = pi_eff[0,codon_b[c,0]] * pi_eff[1,codon_b[c,1]] * pi_eff[2,codon_b[c,2]]

    # Normalize each sequence separately before averaging. destination
    # frequencies need no global normalizer since it cancels in each ratio.
    sites = np.zeros(2)
    freqs = np.zeros((2,4))
    for side in range(2):
        mass = np.zeros((2,4))
        for c in range(64):
            count = codon_counts[side,c]
            if not count:
                continue
            for p in range(3):
                orig = int(codon_b[c,p])
                for base in range(4):
                    if orig == base:
                        continue
                    target = c + (base-orig)*(16 if p==0 else 4 if p==1 else 1)
                    if codon_aa[target] < 0:
                        continue
                    kind = 0 if codon_aa[target] == codon_aa[c] else 1
                    mass[kind,orig] += count*pi_codon[target]*(kappa if is_ts[orig,base] else 1.)
        den = mass.sum()
        if den <= 0:
            return np.nan, np.nan, kappa, 0., 0., n_valid, 0
        for kind in range(2):
            amount = mass[kind].sum()
            sites[kind] += 1.5*n_valid*amount/den
            if amount > 0:
                freqs[kind] += mass[kind]*(.5/amount)
    S, N = sites[0], sites[1]
    sdi = 0.0
    sdv = 0.0
    ndi = 0.0
    ndv = 0.0

    for i in range(L):
        c1 = codons_a[i]
        c2 = codons_b[i]
        if c1 < 0 or c2 < 0 or c1 == c2:
            continue

        # Identify differing codon positions
        dpos0 = -1
        dpos1 = -1
        dpos2 = -1
        ndiff = 0
        for p in range(3):
            if codon_b[c1, p] != codon_b[c2, p]:
                if ndiff == 0:
                    dpos0 = p
                elif ndiff == 1:
                    dpos1 = p
                else:
                    dpos2 = p
                ndiff += 1

        if ndiff == 1:
            b1 = codon_b[c1, dpos0]
            b2 = codon_b[c2, dpos0]
            ts = is_ts[b1, b2] == 1
            if codon_aa[c1] == codon_aa[c2]:
                if ts:
                    sdi += 1.0
                else:
                    sdv += 1.0
            else:
                if ts:
                    ndi += 1.0
                else:
                    ndv += 1.0

        elif ndiff == 2:
            # Equal weights among sense-only paths (yn00 weighting=0).
            w_tot = 0.0
            p_sdi = 0.0
            p_sdv = 0.0
            p_ndi = 0.0
            p_ndv = 0.0
            for path_idx in range(2):
                fp = dpos0 if path_idx == 0 else dpos1
                sp = dpos1 if path_idx == 0 else dpos0
                b1_f = codon_b[c1, fp]
                b2_f = codon_b[c2, fp]
                b1_s = codon_b[c1, sp]
                b2_s = codon_b[c2, sp]

                mb0 = b2_f if fp == 0 else codon_b[c1, 0]
                mb1 = b2_f if fp == 1 else codon_b[c1, 1]
                mb2 = b2_f if fp == 2 else codon_b[c1, 2]
                cm = mb0 * 16 + mb1 * 4 + mb2
                if codon_aa[cm] < 0:
                    continue

                ts1 = is_ts[b1_f, b2_f] == 1
                ts2 = is_ts[b1_s, b2_s] == 1
                # Equal pathway weighting (matches PAML yn00 default weighting=0)
                w = 1.0
                w_tot += w

                if codon_aa[c1] == codon_aa[cm]:
                    if ts1:
                        p_sdi += w
                    else:
                        p_sdv += w
                else:
                    if ts1:
                        p_ndi += w
                    else:
                        p_ndv += w

                if codon_aa[cm] == codon_aa[c2]:
                    if ts2:
                        p_sdi += w
                    else:
                        p_sdv += w
                else:
                    if ts2:
                        p_ndi += w
                    else:
                        p_ndv += w

            if w_tot > 0.0:
                sdi += p_sdi / w_tot
                sdv += p_sdv / w_tot
                ndi += p_ndi / w_tot
                ndv += p_ndv / w_tot
            else:
                ndi += 0.5
                ndv += 1.5

        else:
            # Three differences: up to six equally weighted sense-only paths.
            orders = np.array(
                [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]],
                dtype=np.int8,
            )
            w_tot = 0.0
            p_sdi = 0.0
            p_sdv = 0.0
            p_ndi = 0.0
            p_ndv = 0.0
            for oi in range(6):
                p0 = orders[oi, 0]
                p1 = orders[oi, 1]
                p2 = orders[oi, 2]

                # Step 1: c1 -> cm1
                m1_0 = codon_b[c2, 0] if p0 == 0 else codon_b[c1, 0]
                m1_1 = codon_b[c2, 1] if p0 == 1 else codon_b[c1, 1]
                m1_2 = codon_b[c2, 2] if p0 == 2 else codon_b[c1, 2]
                cm1 = m1_0 * 16 + m1_1 * 4 + m1_2
                if codon_aa[cm1] < 0:
                    continue

                # Step 2: cm1 -> cm2
                m2_0 = codon_b[c2, 0] if (p0 == 0 or p1 == 0) else codon_b[c1, 0]
                m2_1 = codon_b[c2, 1] if (p0 == 1 or p1 == 1) else codon_b[c1, 1]
                m2_2 = codon_b[c2, 2] if (p0 == 2 or p1 == 2) else codon_b[c1, 2]
                cm2 = m2_0 * 16 + m2_1 * 4 + m2_2
                if codon_aa[cm2] < 0:
                    continue

                ts1 = is_ts[codon_b[c1, p0], codon_b[c2, p0]] == 1
                ts2 = is_ts[codon_b[c1, p1], codon_b[c2, p1]] == 1
                ts3 = is_ts[codon_b[c1, p2], codon_b[c2, p2]] == 1

                # Equal pathway weighting (matches PAML yn00 default weighting=0)
                w = 1.0
                w_tot += w

                if codon_aa[c1] == codon_aa[cm1]:
                    if ts1:
                        p_sdi += w
                    else:
                        p_sdv += w
                else:
                    if ts1:
                        p_ndi += w
                    else:
                        p_ndv += w

                if codon_aa[cm1] == codon_aa[cm2]:
                    if ts2:
                        p_sdi += w
                    else:
                        p_sdv += w
                else:
                    if ts2:
                        p_ndi += w
                    else:
                        p_ndv += w

                if codon_aa[cm2] == codon_aa[c2]:
                    if ts3:
                        p_sdi += w
                    else:
                        p_sdv += w
                else:
                    if ts3:
                        p_ndi += w
                    else:
                        p_ndv += w

            if w_tot > 0.0:
                sdi += p_sdi / w_tot
                sdv += p_sdv / w_tot
                ndi += p_ndi / w_tot
                ndv += p_ndv / w_tot
            else:
                ndi += 0.5
                ndv += 2.5

    ks, status = np.nan, 0
    ka = np.nan
    if S > 0:
        ks, _, status = _distance(sdi/S, sdv/S, freqs[0])
    if N > 0:
        ka, _, _ = _distance(ndi/N, ndv/N, freqs[1])
    # Keep method in low bits; report potential log-domain boundary separately.
    if n4 > 0 and (2*ts4+tv4 == n4 or 2*tv4 == n4):
        status |= 8
    if sparse:
        status |= 16
    return ka, ks, kappa, S, N, n_valid, status


@nb.njit(parallel=True, nogil=True, cache=True)
def _batch_align_and_kaks_parallel(
    pair_a_idx: np.ndarray,
    pair_b_idx: np.ndarray,
    codons_a_flat: np.ndarray,
    aa_a_flat: np.ndarray,
    offsets_a: np.ndarray,
    codons_b_flat: np.ndarray,
    aa_b_flat: np.ndarray,
    offsets_b: np.ndarray,
    blosum: np.ndarray,
    codon_aa: np.ndarray,
    codon_b: np.ndarray,
    ng_s_site: np.ndarray,
    ng_n_site: np.ndarray,
    ng_sd: np.ndarray,
    ng_nd: np.ndarray,
    degen_class: np.ndarray,
    is_ts: np.ndarray,
    max_align_len: int,
) -> Tuple[
    np.ndarray, np.ndarray, np.ndarray, np.ndarray,
    np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray
]:
    """Align protein pairs, back-translate codons, and compute NG86 + YN00 in parallel."""
    n_pairs = pair_a_idx.shape[0]
    ka_ng = np.full(n_pairs, np.nan, dtype=np.float64)
    ks_ng = np.full(n_pairs, np.nan, dtype=np.float64)
    ka_yn = np.full(n_pairs, np.nan, dtype=np.float64)
    ks_yn = np.full(n_pairs, np.nan, dtype=np.float64)
    kappas = np.full(n_pairs, np.nan, dtype=np.float64)
    s_sites = np.full(n_pairs, np.nan, dtype=np.float64)
    n_sites = np.full(n_pairs, np.nan, dtype=np.float64)
    n_codons = np.zeros(n_pairs, dtype=np.int32)

    statuses = np.zeros(n_pairs, dtype=np.int8)
    for idx in nb.prange(n_pairs):
        ia = pair_a_idx[idx]
        ib = pair_b_idx[idx]
        if ia < 0 or ib < 0:
            continue

        sa0 = offsets_a[ia]
        sa1 = offsets_a[ia + 1]
        sb0 = offsets_b[ib]
        sb1 = offsets_b[ib + 1]

        la = sa1 - sa0
        lb = sb1 - sb0
        if la < 3 or lb < 3:
            continue

        # Truncate ultra-long proteins safely only if above max_align_len to guard RAM
        if la > max_align_len:
            la = max_align_len
        if lb > max_align_len:
            lb = max_align_len

        aa_a = aa_a_flat[sa0 : sa0 + la]
        aa_b = aa_b_flat[sb0 : sb0 + lb]
        cod_a = codons_a_flat[sa0 : sa0 + la]
        cod_b = codons_b_flat[sb0 : sb0 + lb]

        ma, mb = _nw_align_proteins(aa_a, aa_b, blosum, -11, -1)
        k = ma.shape[0]
        if k < 3:
            continue

        al_a = np.empty(k, dtype=np.int8)
        al_b = np.empty(k, dtype=np.int8)
        for t in range(k):
            al_a[t] = cod_a[ma[t]]
            al_b[t] = cod_b[mb[t]]

        ka1, ks1, _s1, _n1, nv1 = _ng86_kernel(
            al_a, al_b, ng_s_site, ng_n_site, ng_sd, ng_nd
        )
        ka2, ks2, kap, s2, n2, nv2, status = _yn00_kernel(
            al_a, al_b, codon_aa, codon_b, degen_class, is_ts
        )

        statuses[idx] = status
        ka_ng[idx] = ka1
        ks_ng[idx] = ks1
        ka_yn[idx] = ka2
        ks_yn[idx] = ks2
        kappas[idx] = kap
        s_sites[idx] = s2
        n_sites[idx] = n2
        n_codons[idx] = nv2 if nv2 > 0 else nv1

    return ka_ng, ks_ng, ka_yn, ks_yn, kappas, s_sites, n_sites, n_codons, statuses


# ---------------------------------------------------------------------------
# Public Python API
# ---------------------------------------------------------------------------


def encode_cds_to_codons_and_aa(cds: str) -> Tuple[np.ndarray, np.ndarray]:
    """Encode a DNA CDS string into (codon_int8_array, aa_int8_array), stripping terminal stop."""
    s = cds.strip().upper().replace("U", "T")
    n_cod = len(s) // 3
    if n_cod == 0:
        return np.empty(0, dtype=np.int8), np.empty(0, dtype=np.int8)

    codons = np.full(n_cod, -1, dtype=np.int8)
    aas = np.full(n_cod, 20, dtype=np.int8)

    for i in range(n_cod):
        b0 = _BASE_TO_INT.get(s[i * 3], -1)
        b1 = _BASE_TO_INT.get(s[i * 3 + 1], -1)
        b2 = _BASE_TO_INT.get(s[i * 3 + 2], -1)
        if b0 >= 0 and b1 >= 0 and b2 >= 0:
            c = b0 * 16 + b1 * 4 + b2
            aa_code = int(_CODON_AA[c])
            if aa_code >= 0:
                codons[i] = c
                aas[i] = aa_code
            else:
                codons[i] = -1
                aas[i] = -1

    # Trim trailing stop codon(s)
    end = n_cod
    while end > 0 and aas[end - 1] < 0:
        end -= 1
    codons = codons[:end]
    aas = np.where(aas[:end] < 0, 20, aas[:end]).astype(np.int8)
    return codons, aas


def compute_kaks_from_aligned_cds(cds_a: str, cds_b: str) -> Dict[str, float | str]:
    """Compute NG86 and YN00 Ka/Ks directly on two pre-aligned gapped/ungapped CDS strings."""
    sa = cds_a.strip().upper().replace("U", "T")
    sb = cds_b.strip().upper().replace("U", "T")
    n_cod = min(len(sa), len(sb)) // 3
    ca = np.full(n_cod, -1, dtype=np.int8)
    cb = np.full(n_cod, -1, dtype=np.int8)

    for i in range(n_cod):
        t1 = sa[i * 3 : i * 3 + 3]
        t2 = sb[i * 3 : i * 3 + 3]
        if "-" in t1 or "-" in t2:
            continue
        b10 = _BASE_TO_INT.get(t1[0], -1)
        b11 = _BASE_TO_INT.get(t1[1], -1)
        b12 = _BASE_TO_INT.get(t1[2], -1)
        b20 = _BASE_TO_INT.get(t2[0], -1)
        b21 = _BASE_TO_INT.get(t2[1], -1)
        b22 = _BASE_TO_INT.get(t2[2], -1)
        if b10 < 0 or b11 < 0 or b12 < 0 or b20 < 0 or b21 < 0 or b22 < 0:
            continue
        c1 = b10 * 16 + b11 * 4 + b12
        c2 = b20 * 16 + b21 * 4 + b22
        if _CODON_AA[c1] < 0 or _CODON_AA[c2] < 0:
            continue
        ca[i] = c1
        cb[i] = c2

    ka_ng, ks_ng, s_ng, n_ng, nv_ng = _ng86_kernel(
        ca, cb, _NG_S_SITE, _NG_N_SITE, _NG_SD, _NG_ND
    )
    ka_yn, ks_yn, kappa, s_yn, n_yn, nv_yn, status = _yn00_kernel(
        ca, cb, _CODON_AA, _CODON_B, _DEGEN_CLASS, _IS_TS
    )
    omega_ng = (ka_ng / ks_ng) if (math.isfinite(ka_ng) and math.isfinite(ks_ng) and ks_ng > 1e-12) else float("nan")
    omega_yn = (ka_yn / ks_yn) if (math.isfinite(ka_yn) and math.isfinite(ks_yn) and ks_yn > 1e-12) else float("nan")

    return {
        "ks_yn00_status": _YN_STATUS[status & 7],
        "kappa_boundary_4fold": bool(status & 8),
        "regularized_f3x4": bool(status & 16),
        "ka_ng86": float(ka_ng),
        "ks_ng86": float(ks_ng),
        "omega_ng86": float(omega_ng),
        "ka_yn00": float(ka_yn),
        "ks_yn00": float(ks_yn),
        "omega_yn00": float(omega_yn),
        "kappa": float(kappa),
        "s_sites_ng86": float(s_ng),
        "n_sites_ng86": float(n_ng),
        "s_sites_yn00": float(s_yn),
        "n_sites_yn00": float(n_yn),
        "n_codons": int(nv_yn if nv_yn > 0 else nv_ng),
    }


def _pack_cds_dict(
    cds_map: Dict[str, str],
    needed_ids: List[str],
) -> Tuple[Dict[str, int], np.ndarray, np.ndarray, np.ndarray]:
    """Pack needed CDS sequences into flat contiguous NumPy arrays for zero-overhead Numba parallel execution."""
    id_to_idx: Dict[str, int] = {}
    codon_chunks: List[np.ndarray] = []
    aa_chunks: List[np.ndarray] = []
    offsets: List[int] = [0]

    for gid in needed_ids:
        if gid in id_to_idx:
            continue
        seq = cds_map.get(gid)
        if seq is None:
            continue
        c_arr, a_arr = encode_cds_to_codons_and_aa(seq)
        id_to_idx[gid] = len(codon_chunks)
        codon_chunks.append(c_arr)
        aa_chunks.append(a_arr)
        offsets.append(offsets[-1] + len(c_arr))

    if codon_chunks:
        codons_flat = np.concatenate(codon_chunks)
        aa_flat = np.concatenate(aa_chunks)
    else:
        codons_flat = np.empty(0, dtype=np.int8)
        aa_flat = np.empty(0, dtype=np.int8)

    return id_to_idx, codons_flat, aa_flat, np.array(offsets, dtype=np.int64)


@dataclass
class KaKsResult:
    """Structured output of batch Ka/Ks calculation."""

    table: pd.DataFrame
    summary: Dict[str, object]


def compute_kaks_pairs(
    pairs_df: pd.DataFrame,
    cds_a: Dict[str, str] | str | Path,
    cds_b: Optional[Dict[str, str] | str | Path] = None,
    col_a: str = "gene_a",
    col_b: str = "gene_b",
    max_align_len: int = 2500,
    threads: int = 0,
    outdir: Optional[str | Path] = None,
) -> KaKsResult:
    """Compute NG86 & YN00 Ka/Ks in parallel for all gene pairs in `pairs_df`.

    Parameters
    ----------
    pairs_df : DataFrame containing at least `col_a` and `col_b` (e.g. `synteny_anchors.tsv` or `dup_pairs.tsv`).
    cds_a : dict mapping gene_id -> CDS string, or path to CDS FASTA for species A.
    cds_b : dict or path to CDS FASTA for species B (defaults to `cds_a` for intra-species pairs).
    col_a, col_b : column names of gene IDs in `pairs_df`.
    max_align_len : maximum protein length per sequence for NW DP alignment (RAM guard).
    threads : Numba thread count (0 = default all cores).
    outdir : optional output directory to save `kaks_pairs.tsv` and `kaks_summary.json`.
    """
    t0 = time.perf_counter()
    if threads > 0:
        nb.set_num_threads(min(threads, nb.config.NUMBA_NUM_THREADS))

    map_a = read_fasta(cds_a) if isinstance(cds_a, (str, Path)) else cds_a
    if cds_b is None:
        map_b = map_a
    else:
        map_b = read_fasta(cds_b) if isinstance(cds_b, (str, Path)) else cds_b

    ga_list = pairs_df[col_a].astype(str).tolist()
    gb_list = pairs_df[col_b].astype(str).tolist()

    id_to_a, cod_a_flat, aa_a_flat, off_a = _pack_cds_dict(map_a, ga_list)
    if map_b is map_a:
        # Pack union of both columns once for intra-species efficiency
        id_to_a, cod_a_flat, aa_a_flat, off_a = _pack_cds_dict(map_a, ga_list + gb_list)
        id_to_b, cod_b_flat, aa_b_flat, off_b = id_to_a, cod_a_flat, aa_a_flat, off_a
    else:
        id_to_b, cod_b_flat, aa_b_flat, off_b = _pack_cds_dict(map_b, gb_list)

    pair_a_idx = np.array([id_to_a.get(g, -1) for g in ga_list], dtype=np.int32)
    pair_b_idx = np.array([id_to_b.get(g, -1) for g in gb_list], dtype=np.int32)

    ka_ng, ks_ng, ka_yn, ks_yn, kappas, s_sites, n_sites, n_codons, statuses = _batch_align_and_kaks_parallel(
        pair_a_idx,
        pair_b_idx,
        cod_a_flat,
        aa_a_flat,
        off_a,
        cod_b_flat,
        aa_b_flat,
        off_b,
        _BLOSUM62_RAW,
        _CODON_AA,
        _CODON_B,
        _NG_S_SITE,
        _NG_N_SITE,
        _NG_SD,
        _NG_ND,
        _DEGEN_CLASS,
        _IS_TS,
        max_align_len,
    )

    out_df = pairs_df.copy().reset_index(drop=True)
    out_df["ks_yn00_status"] = np.asarray(_YN_STATUS)[statuses & 7]
    out_df["kappa_boundary_4fold"] = (statuses & 8) != 0
    out_df["regularized_f3x4"] = (statuses & 16) != 0
    out_df["alignment_truncated"] = [
        (i >= 0 and off_a[i+1]-off_a[i] > max_align_len) or
        (j >= 0 and off_b[j+1]-off_b[j] > max_align_len)
        for i,j in zip(pair_a_idx,pair_b_idx)
    ]
    out_df["n_codons"] = n_codons
    out_df["s_sites"] = np.round(s_sites, 3)
    out_df["n_sites"] = np.round(n_sites, 3)
    out_df["kappa"] = np.round(kappas, 4)
    out_df["ka_ng86"] = np.round(ka_ng, 6)
    out_df["ks_ng86"] = np.round(ks_ng, 6)
    out_df["ka_yn00"] = np.round(ka_yn, 6)
    out_df["ks_yn00"] = np.round(ks_yn, 6)
    with np.errstate(divide="ignore", invalid="ignore"):
        raw_ratio = np.where(
            np.isfinite(ka_yn) & np.isfinite(ks_yn) & (ks_yn > 1e-12),
            ka_yn / np.where(ks_yn > 1e-12, ks_yn, 1.0),
            np.nan,
        )
    out_df["ka_ks_yn00"] = np.round(raw_ratio, 6)

    elapsed = time.perf_counter() - t0
    valid_yn = np.isfinite(ks_yn) & (ks_yn >= 0.0) & (ks_yn <= 5.0)
    valid_omega = out_df.loc[valid_yn, "ka_ks_yn00"].to_numpy(dtype=np.float64)
    valid_omega = valid_omega[np.isfinite(valid_omega)]
    summary: Dict[str, object] = {
        "total_pairs": len(out_df),
        "pairs_with_cds": int(np.sum((pair_a_idx >= 0) & (pair_b_idx >= 0))),
        "yn00_ks_status": out_df["ks_yn00_status"].value_counts().to_dict(),
        "valid_yn00_ks": int(np.sum(valid_yn)),
        "median_ks_yn00": round(float(np.nanmedian(ks_yn[valid_yn])), 4) if np.any(valid_yn) else None,
        "median_ka_ks_yn00": round(float(np.median(valid_omega)), 4) if len(valid_omega) > 0 else None,
        "elapsed_seconds": round(elapsed, 4),
    }

    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        out_df.to_csv(out / "kaks_pairs.tsv", sep="\t", index=False)
        with open(out / "kaks_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, ensure_ascii=False)

    return KaKsResult(table=out_df, summary=summary)
