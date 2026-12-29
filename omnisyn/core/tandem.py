"""Union-Find tandem array detection and temporary collapse for collinearity chaining."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple

import pandas as pd


class _UnionFind:
    __slots__ = ("parent",)

    def __init__(self, n: int) -> None:
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        parent = self.parent
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        # Always attach larger index under smaller index so root is earliest gene on chromosome
        if ra < rb:
            self.parent[rb] = ra
        else:
            self.parent[ra] = rb


@dataclass
class TandemCollapseResult:
    """Mapping from original genes to collapsed logical tandem nodes and compact coordinates."""

    gene_to_rep: Dict[str, str]
    rep_to_members: Dict[str, List[str]]
    collapsed_bed: pd.DataFrame
    n_original_genes: int
    n_collapsed_genes: int
    n_tandem_arrays: int
    n_genes_in_tandem_arrays: int


def _detect_tandem_pairs_self(
    bed: pd.DataFrame,
    hits: pd.DataFrame,
    max_gap: int,
) -> List[Tuple[int, int]]:
    """Detect same-chromosome homologous pairs within rank distance <= max_gap."""
    gene_to_row = dict(zip(bed["gene_id"].values, range(len(bed))))
    chroms = bed["chr"].values
    ranks = bed["gene_idx_on_chr"].values

    pairs: List[Tuple[int, int]] = []
    q_col = hits["qseqid"].values
    s_col = hits["sseqid"].values
    for q, s in zip(q_col, s_col):
        if q == s:
            continue
        iq = gene_to_row.get(q)
        is_ = gene_to_row.get(s)
        if iq is None or is_ is None:
            continue
        if chroms[iq] == chroms[is_]:
            diff = abs(int(ranks[iq]) - int(ranks[is_]))
            if 1 <= diff <= max_gap:
                pairs.append((iq, is_))
    return pairs


def _detect_tandem_pairs_induced(
    bed: pd.DataFrame,
    hits: pd.DataFrame,
    gene_col: str,
    partner_col: str,
    max_gap: int,
) -> List[Tuple[int, int]]:
    """Detect tandem arrays induced by co-hitting the same homolog in the partner genome."""
    gene_to_row = dict(zip(bed["gene_id"].values, range(len(bed))))
    chroms = bed["chr"].values
    ranks = bed["gene_idx_on_chr"].values

    partner_to_rows: Dict[str, List[int]] = {}
    for g, p in zip(hits[gene_col].values, hits[partner_col].values):
        row = gene_to_row.get(g)
        if row is not None:
            partner_to_rows.setdefault(p, []).append(row)

    pairs: List[Tuple[int, int]] = []
    for rows in partner_to_rows.values():
        if len(rows) < 2:
            continue
        # Deduplicate and sort by (chrom, rank)
        uniq = sorted(set(rows), key=lambda r: (chroms[r], int(ranks[r])))
        for i in range(len(uniq) - 1):
            r1 = uniq[i]
            r2 = uniq[i + 1]
            if chroms[r1] == chroms[r2]:
                diff = int(ranks[r2]) - int(ranks[r1])
                if 1 <= diff <= max_gap:
                    pairs.append((r1, r2))
    return pairs


def _adaptive_merge(uf, bed, hits, gene, partner, pairs, audit, overlap_min, peak_ratio):
    """Complete-link partner compatibility. Scores compared only within a channel."""
    ids = bed.gene_id.tolist()
    profiles = {}
    channels = {}
    for g,p in zip(hits[gene], hits[partner]):
        profiles.setdefault(g,set()).add(p)
    if 'bitscore' in hits:
        sources = hits['source'] if 'source' in hits else ['seq'] * len(hits)
        for g,p,s,c in zip(hits[gene],hits[partner],hits.bitscore,sources):
            if pd.notna(s) and float(s)>0:
                d=channels.setdefault(g,{}).setdefault(c,{})
                d[p]=max(d.get(p,0),float(s))
    def signature(i):
        g=ids[i]
        peaks=set()
        for c,d in channels.get(g,{}).items():
            top=sorted(d.items(),key=lambda x:-x[1])
            if len(top)==1 or top[0][1] > peak_ratio*top[1][1]:
                peaks.add((c,top[0][0]))
        return frozenset(profiles[g]),frozenset(peaks)
    def conflict(x,y):
        a,u=x
        b,v=y
        if len(a&b)/len(a|b)<overlap_min:
            return 'profile_split'
        if any(c==d and i!=j for c,i in u for d,j in v):
            return 'distinct_peaks'
        return ''
    def overlap(pair):
        a,b=(profiles[ids[i]] for i in pair)
        return len(a&b)/len(a|b)
    groups={}
    for a,b in sorted(set(pairs),key=lambda t:(-overlap(t),t)):
        x,y=uf.find(a),uf.find(b)
        if x==y:
            continue
        left=groups.setdefault(x,{signature(a)})
        right=groups.setdefault(y,{signature(b)})
        reason=conflict(signature(a),signature(b))
        if not reason and any(conflict(u,v) for u in left for v in right):
            reason='bridge_veto'
        if not reason:
            uf.union(x,y)
            groups[min(x,y)]=left|right
            del groups[max(x,y)]
        if audit is not None:
            audit.append((gene,ids[a],ids[b],overlap((a,b)),reason or 'merge'))


def collapse_tandem_arrays(
    bed: pd.DataFrame,
    hits: pd.DataFrame,
    max_gap: int = 2,
    is_self: bool = False,
    gene_col: str = "qseqid",
    partner_col: str = "sseqid",
    adaptive: bool = False,
    audit=None,
    overlap_min: float = 2/3,
    peak_ratio: float = 1.1,
) -> TandemCollapseResult:
    """Temporarily collapse tandem arrays into single logical anchor loci per chromosome.

    Parameters
    ----------
    bed : standardized genes.bed DataFrame for the genome being collapsed.
    hits : homology DataFrame with columns `qseqid`, `sseqid` (at minimum).
    max_gap : maximum gene-index difference (`|rank_a - rank_b| <= max_gap`) to merge into
              a tandem array (default 2, i.e. adjacent or separated by at most 1 intervening gene).
    is_self : if True, `hits` are intra-species self-hits; otherwise `hits` are cross-species
              and tandem arrays are inferred from neighboring genes sharing a partner homolog.
    gene_col, partner_col : column names in `hits` when `is_self=False`.
    """
    bed_sorted = bed.sort_values(["chr", "gene_idx_on_chr", "gene_id"]).reset_index(drop=True)
    n = len(bed_sorted)
    if n == 0 or max_gap <= 0 or len(hits) == 0:
        gene_ids = bed_sorted["gene_id"].tolist()
        return TandemCollapseResult(
            gene_to_rep={g: g for g in gene_ids},
            rep_to_members={g: [g] for g in gene_ids},
            collapsed_bed=bed_sorted.copy(),
            n_original_genes=n,
            n_collapsed_genes=n,
            n_tandem_arrays=0,
            n_genes_in_tandem_arrays=0,
        )

    uf = _UnionFind(n)
    if is_self:
        pairs = _detect_tandem_pairs_self(bed_sorted, hits, max_gap=max_gap)
    else:
        pairs = _detect_tandem_pairs_induced(
            bed_sorted, hits, gene_col=gene_col, partner_col=partner_col, max_gap=max_gap
        )

    if adaptive and not is_self:
        _adaptive_merge(uf,bed_sorted,hits,gene_col,partner_col,pairs,audit,overlap_min,peak_ratio)
    else:
        for a, b in pairs:
            uf.union(a, b)

    gene_ids = bed_sorted["gene_id"].values
    groups: Dict[int, List[int]] = {}
    for i in range(n):
        root = uf.find(i)
        groups.setdefault(root, []).append(i)

    gene_to_rep: Dict[str, str] = {}
    rep_to_members: Dict[str, List[str]] = {}
    rep_rows: List[int] = []
    n_arrays = 0
    n_genes_in_arrays = 0

    for root, members in sorted(groups.items()):
        rep_gid = str(gene_ids[root])
        member_gids = [str(gene_ids[m]) for m in members]
        rep_to_members[rep_gid] = member_gids
        for g in member_gids:
            gene_to_rep[g] = rep_gid
        rep_rows.append(root)
        if len(members) >= 2:
            n_arrays += 1
            n_genes_in_arrays += len(members)

    collapsed = bed_sorted.iloc[rep_rows].copy().reset_index(drop=True)
    # Re-index compact logical positions 0, 1, 2, ... along each chromosome
    collapsed["orig_gene_idx_on_chr"] = collapsed["gene_idx_on_chr"]
    collapsed["gene_idx_on_chr"] = collapsed.groupby("chr", sort=False).cumcount().astype(int)

    return TandemCollapseResult(
        gene_to_rep=gene_to_rep,
        rep_to_members=rep_to_members,
        collapsed_bed=collapsed,
        n_original_genes=n,
        n_collapsed_genes=len(collapsed),
        n_tandem_arrays=n_arrays,
        n_genes_in_tandem_arrays=n_genes_in_arrays,
    )
