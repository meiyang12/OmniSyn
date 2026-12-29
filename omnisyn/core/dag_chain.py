"""Numba-accelerated direction-aware DAG collinearity chaining and permutation null FDR."""

from __future__ import annotations

import json
import math
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numba as nb
import numpy as np
import pandas as pd

from omnisyn.core.tandem import collapse_tandem_arrays


@dataclass
class ChainConfig:
    """Configuration for OmniSyn DAG collinearity chaining and permutation FDR."""

    match_score: float = 50.0
    gap_penalty: float = -1.0
    max_gap: int = 25
    min_anchors: int = 5
    min_score: float = 200.0
    tandem_max_gap: int = 2
    collapse_tandem: bool = True
    is_self: bool = False
    self_diag_gap: int = 5
    n_permutations: int = 200
    fdr_threshold: float = 0.01
    seed: int = 42
    threads: int = 0  # 0 = use Numba default thread count
    adaptive_tandem: bool = False
    auto_permutations: bool = False
    tandem_competition: bool = False
    tandem_overlap: float = 2/3
    tandem_peak: float = 1.1
    competition_ratio: float = 1.1


@dataclass
class ChainResult:
    """Structured result of pairwise collinearity chaining."""

    blocks: pd.DataFrame
    anchors: pd.DataFrame
    summary: Dict[str, object]


# ---------------------------------------------------------------------------
# Numba LLVM-compiled kernels
# ---------------------------------------------------------------------------


@nb.njit(cache=True)
def _splitmix64(state: np.uint64) -> Tuple[np.uint64, np.uint64]:
    """Deterministic 64-bit SplitMix64 PRNG step."""
    state = np.uint64(state + np.uint64(0x9E3779B97F4A7C15))
    z = state
    z = np.uint64((z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9))
    z = np.uint64((z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB))
    z = np.uint64(z ^ (z >> np.uint64(31)))
    return state, z


@nb.njit(cache=True)
def _best_chain_one_dir(
    xs: np.ndarray,
    ys: np.ndarray,
    ws: np.ndarray,
    used: np.ndarray,
    max_gap: int,
    gap_penalty: float,
    dp: np.ndarray,
    prev: np.ndarray,
    chain_len: np.ndarray,
) -> Tuple[float, int, int]:
    """Find the single highest-scoring strictly increasing chain in (x, y).

    Precondition: anchors are sorted ascending by (xs, ys).
    Returns (best_score, best_end_idx, best_anchor_count).
    """
    n = xs.shape[0]
    best_score = -1.0
    best_idx = -1
    best_len = 0

    for i in range(n):
        if used[i]:
            dp[i] = -1.0
            prev[i] = -1
            chain_len[i] = 0
            continue

        xi = xs[i]
        yi = ys[i]
        wi = ws[i]
        sc = wi
        pr = -1
        cl = 1

        j = i - 1
        while j >= 0:
            dx_raw = xi - xs[j]
            if dx_raw > max_gap:
                break
            if dx_raw > 0 and not used[j]:
                dy_raw = yi - ys[j]
                if 0 < dy_raw <= max_gap:
                    # Number of skipped genes on each axis (adjacent genes => gap = 0)
                    gap = (dx_raw - 1) + (dy_raw - 1)
                    cand = dp[j] + wi + gap_penalty * gap
                    if cand > sc:
                        sc = cand
                        pr = j
                        cl = chain_len[j] + 1
            j -= 1

        dp[i] = sc
        prev[i] = pr
        chain_len[i] = cl
        if sc > best_score:
            best_score = sc
            best_idx = i
            best_len = cl

    return best_score, best_idx, best_len


@nb.njit(cache=True)
def _extract_pair_blocks_kernel(
    xs: np.ndarray,
    ys: np.ndarray,
    ws: np.ndarray,
    max_y: int,
    max_gap: int,
    gap_penalty: float,
    min_anchors: int,
    min_score: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract all non-overlapping collinear (+1) and inverted (-1) blocks for one chr pair.

    Returns
    -------
    block_scores : float64[B]
    block_orients : int8[B] (+1 collinear, -1 inverted)
    block_counts : int32[B]
    anchor_block_ids : int32[M] (-1 if not in any block, else 0..B-1)
    anchor_pos_in_block : int32[M] (0..count-1 ordered along chrA)
    """
    m = xs.shape[0]
    if m < min_anchors:
        return (
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.int8),
            np.empty(0, dtype=np.int32),
            np.full(m, -1, dtype=np.int32),
            np.full(m, -1, dtype=np.int32),
        )

    # Pre-sort indices for collinear (+1) order: ascending (x, y)
    # and inverted (-1) order: ascending (x, max_y - y)
    key_fwd = xs.astype(np.int64) * np.int64(max_y + 2) + ys.astype(np.int64)
    ord_fwd = np.argsort(key_fwd)

    ys_inv_orig = max_y - ys
    key_rev = xs.astype(np.int64) * np.int64(max_y + 2) + ys_inv_orig.astype(np.int64)
    ord_rev = np.argsort(key_rev)

    xs_f = xs[ord_fwd]
    ys_f = ys[ord_fwd]
    ws_f = ws[ord_fwd]

    xs_r = xs[ord_rev]
    ys_r = ys_inv_orig[ord_rev]
    ws_r = ws[ord_rev]

    used_orig = np.zeros(m, dtype=np.uint8)
    used_f = np.zeros(m, dtype=np.uint8)
    used_r = np.zeros(m, dtype=np.uint8)

    dp_f = np.empty(m, dtype=np.float64)
    prev_f = np.empty(m, dtype=np.int32)
    len_f = np.empty(m, dtype=np.int32)

    dp_r = np.empty(m, dtype=np.float64)
    prev_r = np.empty(m, dtype=np.int32)
    len_r = np.empty(m, dtype=np.int32)

    max_blocks = m // min_anchors + 1
    b_scores = np.empty(max_blocks, dtype=np.float64)
    b_orients = np.empty(max_blocks, dtype=np.int8)
    b_counts = np.empty(max_blocks, dtype=np.int32)
    anchor_bid = np.full(m, -1, dtype=np.int32)
    anchor_pos = np.full(m, -1, dtype=np.int32)

    # Inverse lookup tables from original index to sorted positions
    inv_fwd = np.empty(m, dtype=np.int32)
    inv_rev = np.empty(m, dtype=np.int32)
    for idx in range(m):
        inv_fwd[ord_fwd[idx]] = idx
        inv_rev[ord_rev[idx]] = idx

    n_blocks = 0
    trace_buf = np.empty(m, dtype=np.int32)

    while True:
        sc_f, end_f, cl_f = _best_chain_one_dir(
            xs_f, ys_f, ws_f, used_f, max_gap, gap_penalty, dp_f, prev_f, len_f
        )
        sc_r, end_r, cl_r = _best_chain_one_dir(
            xs_r, ys_r, ws_r, used_r, max_gap, gap_penalty, dp_r, prev_r, len_r
        )

        valid_f = (end_f >= 0) and (cl_f >= min_anchors) and (sc_f >= min_score)
        valid_r = (end_r >= 0) and (cl_r >= min_anchors) and (sc_r >= min_score)

        if not valid_f and not valid_r:
            break

        choose_fwd = valid_f and ((not valid_r) or (sc_f >= sc_r))
        t_len = 0
        if choose_fwd:
            cur = end_f
            while cur >= 0:
                trace_buf[t_len] = ord_fwd[cur]
                t_len += 1
                cur = prev_f[cur]
            b_scores[n_blocks] = sc_f
            b_orients[n_blocks] = 1
        else:
            cur = end_r
            while cur >= 0:
                trace_buf[t_len] = ord_rev[cur]
                t_len += 1
                cur = prev_r[cur]
            b_scores[n_blocks] = sc_r
            b_orients[n_blocks] = -1

        b_counts[n_blocks] = t_len
        # trace_buf is reversed (end -> start); write in forward x order
        for k in range(t_len):
            orig_i = trace_buf[t_len - 1 - k]
            used_orig[orig_i] = 1
            used_f[inv_fwd[orig_i]] = 1
            used_r[inv_rev[orig_i]] = 1
            anchor_bid[orig_i] = n_blocks
            anchor_pos[orig_i] = k

        n_blocks += 1
        if n_blocks >= max_blocks:
            break

    return (
        b_scores[:n_blocks],
        b_orients[:n_blocks],
        b_counts[:n_blocks],
        anchor_bid,
        anchor_pos,
    )


@nb.njit(cache=True)
def _count_null_exceedances_one_perm(
    xs: np.ndarray,
    ys: np.ndarray,
    ws: np.ndarray,
    n_genes_b: int,
    max_gap: int,
    gap_penalty: float,
    min_anchors: int,
    min_score: float,
    is_same_chr_self: bool,
    self_diag_gap: int,
    obs_scores_sorted: np.ndarray,
    seed: np.uint64,
) -> Tuple[float, np.ndarray]:
    """Run one Fisher-Yates gene-order permutation on chrB and count null blocks >= each threshold."""
    m = xs.shape[0]
    n_obs = obs_scores_sorted.shape[0]
    exceed = np.zeros(n_obs, dtype=np.int32)

    # Permute gene positions 0..n_genes_b-1 on chrB preserving exact degree distribution
    perm = np.arange(n_genes_b, dtype=np.int32)
    state = seed
    for i in range(n_genes_b - 1, 0, -1):
        state, rnd = _splitmix64(state)
        j = int(rnd % np.uint64(i + 1))
        tmp = perm[i]
        perm[i] = perm[j]
        perm[j] = tmp

    # Remap anchors through perm
    if is_same_chr_self:
        # Filter diagonal self-hits after permuting ranks on the same chromosome
        px = np.empty(m, dtype=np.int32)
        py = np.empty(m, dtype=np.int32)
        pw = np.empty(m, dtype=np.float64)
        k = 0
        for i in range(m):
            nx = perm[xs[i]]
            ny = perm[ys[i]]
            if nx > ny:
                nx, ny = ny, nx
            if ny - nx > self_diag_gap:
                px[k] = nx
                py[k] = ny
                pw[k] = ws[i]
                k += 1
        if k < min_anchors:
            return 0.0, exceed
        px = px[:k]
        py = py[:k]
        pw = pw[:k]
    else:
        px = xs
        py = np.empty(m, dtype=np.int32)
        for i in range(m):
            py[i] = perm[ys[i]]
        pw = ws

    b_scores, _, _, _, _ = _extract_pair_blocks_kernel(
        px,
        py,
        pw,
        n_genes_b - 1,
        max_gap,
        gap_penalty,
        min_anchors,
        min_score,
    )

    max_null = 0.0
    for bi in range(b_scores.shape[0]):
        sc = b_scores[bi]
        if sc > max_null:
            max_null = sc
        # obs_scores_sorted is ascending; all obs_scores <= sc are beaten by this null block
        # Binary search for rightmost index where obs_scores_sorted[idx] <= sc
        lo = 0
        hi = n_obs
        while lo < hi:
            mid = (lo + hi) >> 1
            if obs_scores_sorted[mid] <= sc:
                lo = mid + 1
            else:
                hi = mid
        # lo is count of observed scores <= sc; increment prefix via difference or loop
        for oi in range(lo):
            exceed[oi] += 1

    return max_null, exceed


@nb.njit(parallel=True, nogil=True, cache=True)
def _permutation_null_parallel(
    xs: np.ndarray,
    ys: np.ndarray,
    ws: np.ndarray,
    n_genes_b: int,
    max_gap: int,
    gap_penalty: float,
    min_anchors: int,
    min_score: float,
    is_same_chr_self: bool,
    self_diag_gap: int,
    obs_scores_sorted: np.ndarray,
    n_permutations: int,
    base_seed: np.uint64,
) -> Tuple[np.ndarray, np.ndarray]:
    """Run n_permutations in parallel across CPU cores via Numba prange."""
    n_obs = obs_scores_sorted.shape[0]
    max_nulls = np.zeros(n_permutations, dtype=np.float64)
    exceed_mat = np.zeros((n_permutations, n_obs), dtype=np.int32)

    for p in nb.prange(n_permutations):
        p_seed = np.uint64(base_seed + np.uint64(p + 1) * np.uint64(0xD1B54A32D192ED03))
        mx, exc = _count_null_exceedances_one_perm(
            xs,
            ys,
            ws,
            n_genes_b,
            max_gap,
            gap_penalty,
            min_anchors,
            min_score,
            is_same_chr_self,
            self_diag_gap,
            obs_scores_sorted,
            p_seed,
        )
        max_nulls[p] = mx
        for oi in range(n_obs):
            exceed_mat[p, oi] = exc[oi]

    return max_nulls, exceed_mat


# ---------------------------------------------------------------------------
# Public Python orchestration
# ---------------------------------------------------------------------------


def _compute_anchor_weight(evalue: float, bitscore: float, match_score: float) -> float:
    """Compute anchor match score with small deterministic bitscore/evalue tie-breaker."""
    if not math.isfinite(evalue) or evalue <= 0.0:
        neg_log_e = 50.0
    else:
        neg_log_e = min(50.0, max(0.0, -math.log10(evalue)))
    # Keep tie-break tiny (< 1% of match_score) so DP gap penalties stay strictly calibrated
    return float(match_score + 0.01 * neg_log_e + 1e-6 * min(bitscore, 1000.0))


def run_dag_chaining(
    bed_a: pd.DataFrame,
    bed_b: pd.DataFrame,
    hits: pd.DataFrame,
    config: Optional[ChainConfig] = None,
    outdir: Optional[str | Path] = None,
) -> ChainResult:
    """Run tandem-collapsed, direction-aware DAG collinearity chaining with permutation FDR.

    Parameters
    ----------
    bed_a, bed_b : standardized genes.bed DataFrames (columns: chr, start, end, gene_id,
                   gene_idx_on_chr, strand). For self-synteny, pass the same DataFrame and
                   set `config.is_self = True`.
    hits : homology DataFrame with columns `qseqid`, `sseqid`, `evalue`, `bitscore`
           (optional `pident`, `source` e.g. 'seq'/'3di').
    config : ChainConfig instance.
    outdir : optional directory to write `synteny_blocks.tsv`, `synteny_anchors.tsv`,
             and `chain_summary.json`.
    """
    t0 = time.perf_counter()
    cfg = config or ChainConfig()
    if cfg.n_permutations < 0 or not 0 <= cfg.fdr_threshold <= 1:
        raise ValueError("Require nonnegative permutations and FDR threshold in [0, 1]")

    if cfg.threads > 0:
        max_threads = nb.config.NUMBA_NUM_THREADS
        nb.set_num_threads(min(cfg.threads, max_threads))

    required_hit_cols = {"qseqid", "sseqid"}
    if not required_hit_cols.issubset(hits.columns):
        raise ValueError(f"hits DataFrame must contain columns {required_hit_cols}")

    work_hits = hits.copy()
    if "evalue" not in work_hits.columns:
        work_hits["evalue"] = 1e-10
    if "bitscore" not in work_hits.columns:
        work_hits["bitscore"] = 100.0
    if "source" not in work_hits.columns:
        work_hits["source"] = "seq"

    if not (0 < cfg.tandem_overlap <= 1 and 1 <= cfg.tandem_peak <= 10 and 1 <= cfg.competition_ratio <= 10):
        raise ValueError("Invalid tandem thresholds")
    audit = []
    if cfg.tandem_competition and not cfg.adaptive_tandem:
        raise ValueError("Local competition requires --adaptive-tandem")
    if cfg.adaptive_tandem and (not cfg.collapse_tandem or cfg.tandem_max_gap<=0 or cfg.is_self):
        raise ValueError("Adaptive tandem requires cross-species collapse and a positive rank gap")
    if cfg.auto_permutations and cfg.n_permutations < 2:
        raise ValueError("Automatic calibration requires at least two permutations")
    # Step 1: Optional tandem array collapse
    if cfg.collapse_tandem and cfg.tandem_max_gap > 0:
        if cfg.is_self:
            col_a = collapse_tandem_arrays(
                bed_a, work_hits, max_gap=cfg.tandem_max_gap, is_self=True
            )
            col_b = col_a
        else:
            col_a = collapse_tandem_arrays(
                bed_a,
                work_hits,
                max_gap=cfg.tandem_max_gap, adaptive=cfg.adaptive_tandem, audit=audit,
                overlap_min=cfg.tandem_overlap, peak_ratio=cfg.tandem_peak,
                is_self=False,
                gene_col="qseqid",
                partner_col="sseqid",
            )
            col_b = collapse_tandem_arrays(
                bed_b,
                work_hits,
                max_gap=cfg.tandem_max_gap, adaptive=cfg.adaptive_tandem, audit=audit,
                overlap_min=cfg.tandem_overlap, peak_ratio=cfg.tandem_peak,
                is_self=False,
                gene_col="sseqid",
                partner_col="qseqid",
            )
    else:
        col_a = collapse_tandem_arrays(bed_a, work_hits.iloc[0:0], max_gap=0)
        col_b = col_a if cfg.is_self else collapse_tandem_arrays(bed_b, work_hits.iloc[0:0], max_gap=0)

    cbed_a = col_a.collapsed_bed
    cbed_b = col_b.collapsed_bed

    # Map representative gene IDs to (chrom, collapsed_idx)
    rep_a_info: Dict[str, Tuple[str, int]] = dict(
        zip(cbed_a["gene_id"].values, zip(cbed_a["chr"].values, cbed_a["gene_idx_on_chr"].values))
    )
    rep_b_info: Dict[str, Tuple[str, int]] = dict(
        zip(cbed_b["gene_id"].values, zip(cbed_b["chr"].values, cbed_b["gene_idx_on_chr"].values))
    )

    # Original gene metadata lookup for final output
    orig_a_meta: Dict[str, Tuple[str, int, int, int, str]] = {
        str(r.gene_id): (str(r.chr), int(r.start), int(r.end), int(r.gene_idx_on_chr), str(r.strand))
        for r in bed_a.itertuples(index=False)
    }
    orig_b_meta: Dict[str, Tuple[str, int, int, int, str]] = {
        str(r.gene_id): (str(r.chr), int(r.start), int(r.end), int(r.gene_idx_on_chr), str(r.strand))
        for r in bed_b.itertuples(index=False)
    }

    chr_len_b: Dict[str, int] = cbed_b.groupby("chr")["gene_idx_on_chr"].max().add(1).to_dict()

    # Step 2: Map hits onto collapsed anchor space and deduplicate per (rep_a, rep_b) keeping best bitscore
    map_a = col_a.gene_to_rep
    map_b = col_b.gene_to_rep

    best_pair_hit: Dict[
        Tuple[str, str], Tuple[str, str, int, int, str, str, float, float, str]
    ] = {}
    # key: (rep_a, rep_b) -> (chr_a, chr_b, idx_a, idx_b, orig_q, orig_s, evalue, bitscore, source)

    for q, s, ev, bs, src in zip(
        work_hits["qseqid"].values,
        work_hits["sseqid"].values,
        work_hits["evalue"].values,
        work_hits["bitscore"].values,
        work_hits["source"].values,
    ):
        q_s = str(q)
        s_s = str(s)
        ra = map_a.get(q_s)
        rb = map_b.get(s_s)
        if ra is None or rb is None:
            continue
        info_a = rep_a_info.get(ra)
        info_b = rep_b_info.get(rb)
        if info_a is None or info_b is None:
            continue

        ca, ia = info_a
        cb, ib = info_b

        if cfg.is_self:
            if ra == rb:
                continue
            # Canonicalize upper triangle so each intra-genomic block is found once
            if (ca > cb) or (ca == cb and ia > ib):
                ca, cb = cb, ca
                ia, ib = ib, ia
                ra, rb = rb, ra
                q_s, s_s = s_s, q_s
            if ca == cb and (ib - ia) <= cfg.self_diag_gap:
                continue

        key = (ra, rb)
        bs_f = float(bs)
        ev_f = float(ev)
        prev = best_pair_hit.get(key)
        if prev is None or bs_f > prev[7]:
            best_pair_hit[key] = (ca, cb, int(ia), int(ib), q_s, s_s, ev_f, bs_f, str(src))

    # Simultaneous veto only when BOTH endpoints have a stronger nearby
    # alternative within the same score channel. Never use chain membership.
    dominated = []
    if cfg.tandem_competition:
        by_a,by_b = {},{}
        for (a,b),(ca,cb,i,j,q,s,ev,score,channel) in best_pair_hit.items():
            by_a.setdefault((a,cb,channel),{})[j]=score
            by_b.setdefault((b,ca,channel),{})[i]=score
        def local_peak(table,pos):
            gap=cfg.tandem_max_gap
            if len(table)<=2*gap:
                return max(v for k,v in table.items() if abs(k-pos)<=gap)
            return max(table.get(k,0) for k in range(pos-gap,pos+gap+1))
        for (a,b),(ca,cb,i,j,q,s,ev,score,channel) in list(best_pair_hit.items()):
            row=local_peak(by_a[a,cb,channel],j)
            col=local_peak(by_b[b,ca,channel],i)
            if 0 < cfg.competition_ratio*score < min(row,col):
                dominated.append((q,s,channel,score,row,col))
                del best_pair_hit[a,b]

    # Group deduplicated anchors by (chr_a, chr_b)
    pair_buckets: Dict[Tuple[str, str], List[Tuple[int, int, float, str, str, float, float, str]]] = {}
    for ca, cb, ia, ib, orig_q, orig_s, ev_f, bs_f, src in best_pair_hit.values():
        w = _compute_anchor_weight(ev_f, bs_f, cfg.match_score)
        pair_buckets.setdefault((ca, cb), []).append((ia, ib, w, orig_q, orig_s, ev_f, bs_f, src))

    # Step 3: Run Numba DAG chaining per chromosome pair
    raw_blocks: List[dict] = []
    raw_anchors_by_temp_bid: Dict[int, List[dict]] = {}
    pair_arrays_for_perm: Dict[
        Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, int, bool]
    ] = {}

    temp_bid = 0
    for (ca, cb), items in sorted(pair_buckets.items()):
        if len(items) < cfg.min_anchors:
            continue
        m = len(items)
        xs = np.empty(m, dtype=np.int32)
        ys = np.empty(m, dtype=np.int32)
        ws = np.empty(m, dtype=np.float64)
        for i, rec in enumerate(items):
            xs[i] = rec[0]
            ys[i] = rec[1]
            ws[i] = rec[2]

        n_genes_b = int(chr_len_b.get(cb, int(ys.max()) + 1))
        max_y = max(n_genes_b - 1, int(ys.max()))

        b_scores, b_orients, b_counts, anchor_bid, anchor_pos = _extract_pair_blocks_kernel(
            xs,
            ys,
            ws,
            max_y,
            cfg.max_gap,
            cfg.gap_penalty,
            cfg.min_anchors,
            cfg.min_score,
        )

        # Define the search space before selecting on observed block formation.
        is_same_chr_self = bool(cfg.is_self and ca == cb)
        n_b_eff = max(n_genes_b, int(ys.max()) + 1)
        pair_arrays_for_perm[(ca, cb)] = (xs, ys, ws, n_b_eff, is_same_chr_self)
        if b_scores.shape[0] == 0:
            continue

        # Group anchors belonging to each extracted block on (ca, cb)
        local_anchors: Dict[int, List[Tuple[int, int]]] = {}
        for i in range(m):
            lb = int(anchor_bid[i])
            if lb >= 0:
                local_anchors.setdefault(lb, []).append((int(anchor_pos[i]), i))

        for lb in range(b_scores.shape[0]):
            members = sorted(local_anchors[lb], key=lambda t: t[0])
            a_records: List[dict] = []
            a_starts: List[int] = []
            a_ends: List[int] = []
            b_starts: List[int] = []
            b_ends: List[int] = []
            n_3di = 0

            for pos_idx, item_idx in members:
                _, _, w_val, orig_q, orig_s, ev_f, bs_f, src = items[item_idx]
                oa = orig_a_meta[orig_q]
                ob = orig_b_meta[orig_s]
                a_starts.append(oa[1])
                a_ends.append(oa[2])
                b_starts.append(ob[1])
                b_ends.append(ob[2])
                if src == "3di":
                    n_3di += 1
                a_records.append(
                    {
                        "temp_bid": temp_bid,
                        "pos_in_block": pos_idx,
                        "gene_a": orig_q,
                        "chr_a": oa[0],
                        "start_a": oa[1],
                        "end_a": oa[2],
                        "idx_a": oa[3],
                        "strand_a": oa[4],
                        "gene_b": orig_s,
                        "chr_b": ob[0],
                        "start_b": ob[1],
                        "end_b": ob[2],
                        "idx_b": ob[3],
                        "strand_b": ob[4],
                        "evalue": ev_f,
                        "bitscore": bs_f,
                        "weight": w_val,
                        "source": src,
                    }
                )

            raw_blocks.append(
                {
                    "temp_bid": temp_bid,
                    "chr_a": ca,
                    "start_a": min(a_starts),
                    "end_a": max(a_ends),
                    "chr_b": cb,
                    "start_b": min(b_starts),
                    "end_b": max(b_ends),
                    "orientation": "+" if int(b_orients[lb]) == 1 else "-",
                    "n_anchors": int(b_counts[lb]),
                    "n_3di_anchors": n_3di,
                    "score": float(b_scores[lb]),
                }
            )
            raw_anchors_by_temp_bid[temp_bid] = a_records
            temp_bid += 1

    # Step 4: Parallel empirical gene-order permutation null model
    # Single discovery family per run. Condition on the collapsed hit graph;
    # never replace estimates for a post-selected subset using another null.
    history = []
    def _calibrate_stratum(
        indices: List[int],
        perm_arrays: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, int, bool]],
    ) -> None:
        if not indices or not perm_arrays:
            return
        obs_scores = np.array([raw_blocks[i]["score"] for i in indices], dtype=np.float64)
        order_idx = np.argsort(obs_scores)
        obs_scores_sorted = obs_scores[order_idx]
        n_obs = obs_scores_sorted.shape[0]

        counts = np.zeros(n_obs, dtype=np.int64)
        squares = np.zeros(n_obs)
        max_counts = np.zeros(n_obs, dtype=np.int64)
        observed = n_obs - np.searchsorted(obs_scores_sorted,obs_scores_sorted)
        score_pairs = [(raw_blocks[i]["chr_a"],raw_blocks[i]["chr_b"]) for i in indices]
        positions = {}
        for pos,i in enumerate(order_idx):
            positions.setdefault(score_pairs[i],[]).append(pos)
        budget = 0
        previous = None
        cap = cfg.n_permutations
        checkpoint = min(500,cap) if cfg.auto_permutations else cap
        while budget < cap:
            size = min(checkpoint-budget, max(1,min(1024,4000000//n_obs)))
            pooled = np.zeros((size,n_obs),dtype=np.int64)
            for number,(key,(xs,ys,ws,n_genes_b,same)) in enumerate(perm_arrays.items(),1):
                # Offset the RNG to continue the exact fixed-run stream across batches.
                seed = (int(cfg.seed)+number*1000003+budget*0xD1B54A32D192ED03) % (1<<64)
                maxima,exc = _permutation_null_parallel(
                    xs,ys,ws,n_genes_b,cfg.max_gap,cfg.gap_penalty,cfg.min_anchors,
                    cfg.min_score,same,cfg.self_diag_gap,obs_scores_sorted,size,np.uint64(seed))
                pooled += exc
                for pos in positions.get(key,()):
                    max_counts[pos] += np.count_nonzero(maxima >= obs_scores_sorted[pos])
            counts += pooled.sum(axis=0)
            squares += np.einsum('ij,ij->j',pooled,pooled,dtype=np.float64)
            budget += size
            if budget != checkpoint:
                continue
            evalue_sorted = counts / budget
            raw = (counts+0.5)/(budget*observed)
            mono_fdr_sorted = np.minimum.accumulate(np.minimum(1.,raw))
            passes = mono_fdr_sorted <= cfg.fdr_threshold
            # Diagnostic Monte Carlo band, not a confidence sequence.
            var = np.maximum(0.,squares-counts.astype(float)**2/budget)/max(1,budget-1)
            width = (3.29*np.sqrt(var/budget)+4/budget)/observed
            low = np.minimum.accumulate(np.maximum(0.,raw-width))
            high = np.minimum.accumulate(np.minimum(1.,raw+width))
            uncertain = (low<=cfg.fdr_threshold)&(high>cfg.fdr_threshold)
            stable = bool(previous is not None and np.array_equal(previous,passes) and not uncertain.any())
            history.append(dict(used=budget,passing=int(passes.sum()),borderline=int(uncertain.sum()),
                                stable=stable))
            if cfg.auto_permutations and stable:
                break
            previous = passes
            checkpoint = min(cap,checkpoint*2)

        inv_order = np.empty(n_obs, dtype=np.int64)
        inv_order[order_idx] = np.arange(n_obs, dtype=np.int64)

        for local_i, blk_idx in enumerate(indices):
            blk = raw_blocks[blk_idx]
            s_pos = int(inv_order[local_i])
            blk["p_value"] = float(1+max_counts[s_pos])/(budget+1)
            blk["e_value"] = float(evalue_sorted[s_pos])
            blk["fdr"] = float(mono_fdr_sorted[s_pos])
            blk["pass_fdr"] = bool(blk["fdr"] <= cfg.fdr_threshold)

    t_perm_start = time.perf_counter()
    if raw_blocks and cfg.n_permutations > 0:
        all_indices = list(range(len(raw_blocks)))
        _calibrate_stratum(all_indices, pair_arrays_for_perm)
    else:
        for blk in raw_blocks:
            blk["p_value"] = np.nan
            blk["e_value"] = np.nan
            blk["fdr"] = np.nan
            blk["pass_fdr"] = True

    t_perm_elapsed = time.perf_counter() - t_perm_start

    # Step 5: Filter passing blocks, sort deterministically by score desc, assign clean block_id
    passing_blocks = [b for b in raw_blocks if b["pass_fdr"]]
    passing_blocks.sort(key=lambda b: (-b["score"], -b["n_anchors"], b["chr_a"], b["start_a"], b["chr_b"]))

    final_block_rows: List[dict] = []
    final_anchor_rows: List[dict] = []

    for rank_i, blk in enumerate(passing_blocks, start=1):
        bid = f"BLK{rank_i:05d}"
        t_bid = blk["temp_bid"]
        final_block_rows.append(
            {
                "block_id": bid,
                "chr_a": blk["chr_a"],
                "start_a": blk["start_a"],
                "end_a": blk["end_a"],
                "chr_b": blk["chr_b"],
                "start_b": blk["start_b"],
                "end_b": blk["end_b"],
                "orientation": blk["orientation"],
                "n_anchors": blk["n_anchors"],
                "n_3di_anchors": blk["n_3di_anchors"],
                "score": round(blk["score"], 3),
                "p_value": blk["p_value"],
                "e_value": blk["e_value"],
                "fdr": blk["fdr"],
            }
        )
        for a_rec in raw_anchors_by_temp_bid[t_bid]:
            row = dict(a_rec)
            row.pop("temp_bid", None)
            row["block_id"] = bid
            final_anchor_rows.append(row)

    block_cols = [
        "block_id", "chr_a", "start_a", "end_a", "chr_b", "start_b", "end_b",
        "orientation", "n_anchors", "n_3di_anchors", "score", "p_value", "e_value", "fdr",
    ]
    anchor_cols = [
        "block_id", "pos_in_block", "gene_a", "chr_a", "start_a", "end_a", "idx_a", "strand_a",
        "gene_b", "chr_b", "start_b", "end_b", "idx_b", "strand_b",
        "evalue", "bitscore", "weight", "source",
    ]

    blocks_df = pd.DataFrame(final_block_rows, columns=block_cols)
    anchors_df = pd.DataFrame(final_anchor_rows, columns=anchor_cols)

    total_elapsed = time.perf_counter() - t0
    summary: Dict[str, object] = {
        "config": asdict(cfg),
        "permutation_history": history,
        "permutations_used": history[-1]['used'] if history else 0,
        "locally_dominated": len(dominated),
        "tandem_decisions": len(audit),
        "tandem_vetoes": sum(row[-1]!='merge' for row in audit),
        "n_genes_a": len(bed_a),
        "n_genes_b": len(bed_b),
        "n_collapsed_genes_a": col_a.n_collapsed_genes,
        "n_collapsed_genes_b": col_b.n_collapsed_genes,
        "n_tandem_arrays_a": col_a.n_tandem_arrays,
        "n_tandem_arrays_b": col_b.n_tandem_arrays,
        "n_input_hits": len(work_hits),
        "n_dedup_collapsed_hits": len(best_pair_hit),
        "n_candidate_blocks": len(raw_blocks),
        "calibration": "joint_conditional_v2" if cfg.n_permutations else "disabled",
        "n_eligible_pairs": len(pair_arrays_for_perm),
        "n_retained_blocks": len(blocks_df),
        "n_retained_anchors": len(anchors_df),
        "n_significant_blocks": len(blocks_df) if cfg.n_permutations else None,
        "n_significant_anchors": len(anchors_df) if cfg.n_permutations else None,
        "elapsed_seconds": round(total_elapsed, 4),
        "permutation_seconds": round(t_perm_elapsed, 4),
    }

    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        blocks_df.to_csv(out / "synteny_blocks.tsv", sep="\t", index=False)
        anchors_df.to_csv(out / "synteny_anchors.tsv", sep="\t", index=False)
        if cfg.tandem_competition:
            pd.DataFrame(dominated,columns=['gene_a','gene_b','channel','score','row_max','col_max']).to_csv(
                out/'tandem_competition.tsv',sep='\t',index=False)
        if cfg.adaptive_tandem:
            pd.DataFrame(audit,columns=['side','left','right','jaccard','decision']).to_csv(
                out/'tandem_decisions.tsv',sep='\t',index=False)
        with open(out / "chain_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, ensure_ascii=False)

    return ChainResult(blocks=blocks_df, anchors=anchors_df, summary=summary)
