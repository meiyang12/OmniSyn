"""Unit tests for tandem collapse, Numba DAG collinearity chaining, and permutation FDR."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from omnisyn.core.dag_chain import ChainConfig, run_dag_chaining


def _make_bed(prefix: str, n_chroms: int, genes_per_chr: int) -> pd.DataFrame:
    rows = []
    for c in range(1, n_chroms + 1):
        chrom = f"{prefix}_chr{c}"
        for idx in range(genes_per_chr):
            start = idx * 1000 + 1
            rows.append(
                {
                    "chr": chrom,
                    "start": start,
                    "end": start + 800,
                    "gene_id": f"{prefix}_c{c}_g{idx:04d}",
                    "gene_idx_on_chr": idx,
                    "strand": "+",
                }
            )
    return pd.DataFrame(rows)


def test_collinear_and_inverted_blocks_with_tandem_collapse(tmp_path: Path) -> None:
    bed_a = _make_bed("A", n_chroms=2, genes_per_chr=200)
    bed_b = _make_bed("B", n_chroms=2, genes_per_chr=200)

    hits = []
    # 1) Collinear (+1) block of 20 anchors on chr1 -> chr1 (with a 12-gene tandem array inserted at pos 30..41 in A)
    for k in range(10):
        hits.append((f"A_c1_g{10 + k:04d}", f"B_c1_g{20 + k:04d}", 1e-50, 300.0))
    # Insert 12 tandem copies in A (indices 30..41) all hitting B_c1_g0030
    for t in range(12):
        hits.append((f"A_c1_g{30 + t:04d}", "B_c1_g0030", 1e-45, 280.0 - t))
    # Continuing collinear block right after tandem array (indices 42..51 -> B 31..40)
    for k in range(10):
        hits.append((f"A_c1_g{42 + k:04d}", f"B_c1_g{31 + k:04d}", 1e-50, 300.0))

    # 2) Inverted (-1) block of 15 anchors on chr2 -> chr2 (A 50..64 -> B 140..126)
    for k in range(15):
        hits.append((f"A_c2_g{50 + k:04d}", f"B_c2_g{140 - k:04d}", 1e-40, 250.0))

    # 3) Add a standalone 10x10 tandem cluster on chr1->chr2 (A 150..159 x B 150..159)
    # Without tandem collapse this would create a fake 10-anchor collinear block!
    for i in range(10):
        for j in range(10):
            hits.append((f"A_c1_g{150 + i:04d}", f"B_c2_g{150 + j:04d}", 1e-30, 200.0))

    hits_df = pd.DataFrame(hits, columns=["qseqid", "sseqid", "evalue", "bitscore"])

    cfg = ChainConfig(
        max_gap=20,
        min_anchors=5,
        min_score=200.0,
        collapse_tandem=True,
        tandem_max_gap=2,
        n_permutations=200,
        fdr_threshold=0.01,
        seed=123,
    )
    res = run_dag_chaining(bed_a, bed_b, hits_df, config=cfg, outdir=tmp_path / "chain")

    # Exactly 2 real blocks should survive: the collapsed 21-anchor '+' block and the 15-anchor '-' block.
    # The 10x10 tandem array must collapse to 1x1 and produce ZERO fake blocks!
    assert len(res.blocks) == 2
    orients = set(res.blocks["orientation"].tolist())
    assert orients == {"+", "-"}

    plus_blk = res.blocks[res.blocks["orientation"] == "+"].iloc[0]
    minus_blk = res.blocks[res.blocks["orientation"] == "-"].iloc[0]
    assert plus_blk["n_anchors"] == 21
    assert plus_blk["fdr"] < 0.01
    assert minus_blk["n_anchors"] == 15
    assert minus_blk["fdr"] < 0.01
    assert (tmp_path / "chain" / "synteny_blocks.tsv").exists()
    assert (tmp_path / "chain" / "synteny_anchors.tsv").exists()

    # Verify determinism: second run with identical seed produces exact same DataFrame
    res2 = run_dag_chaining(bed_a, bed_b, hits_df, config=cfg)
    pd.testing.assert_frame_equal(res.blocks, res2.blocks)


def test_permutation_null_rejects_random_hits() -> None:
    rng = np.random.default_rng(7)
    bed_a = _make_bed("A", n_chroms=3, genes_per_chr=300)
    bed_b = _make_bed("B", n_chroms=3, genes_per_chr=300)

    # Pure random homology pairs (moderate density so random short chains can appear as candidates,
    # then empirical permutation FDR must reject them!)
    n_hits = 4000
    qs = rng.choice(bed_a["gene_id"].values, size=n_hits)
    ss = rng.choice(bed_b["gene_id"].values, size=n_hits)
    hits_df = pd.DataFrame(
        {
            "qseqid": qs,
            "sseqid": ss,
            "evalue": np.full(n_hits, 1e-12),
            "bitscore": rng.uniform(80.0, 200.0, size=n_hits),
        }
    )

    cfg = ChainConfig(
        max_gap=20,
        min_anchors=5,
        min_score=200.0,
        collapse_tandem=False,
        n_permutations=200,
        fdr_threshold=0.01,
        seed=99,
    )
    res = run_dag_chaining(bed_a, bed_b, hits_df, config=cfg)
    assert len(res.blocks) == 0


def test_self_synteny_deduplicates_upper_triangle() -> None:
    bed = _make_bed("S", n_chroms=2, genes_per_chr=150)
    hits = []
    # Exact self-hits for all genes (must be ignored)
    for g in bed["gene_id"].values:
        hits.append((g, g, 0.0, 1000.0))
    # One WGD duplicated block between chr1 (10..29) and chr2 (40..59), reported symmetrically in BLAST
    for k in range(20):
        g1 = f"S_c1_g{10 + k:04d}"
        g2 = f"S_c2_g{40 + k:04d}"
        hits.append((g1, g2, 1e-40, 250.0))
        hits.append((g2, g1, 1e-40, 250.0))

    hits_df = pd.DataFrame(hits, columns=["qseqid", "sseqid", "evalue", "bitscore"])
    cfg = ChainConfig(
        is_self=True,
        min_anchors=5,
        min_score=200.0,
        n_permutations=200,
        fdr_threshold=0.01,
        seed=42,
    )
    res = run_dag_chaining(bed, bed, hits_df, config=cfg)
    assert len(res.blocks) == 1
    assert res.blocks.iloc[0]["n_anchors"] == 20
    assert res.blocks.iloc[0]["chr_a"] == "S_chr1"
    assert res.blocks.iloc[0]["chr_b"] == "S_chr2"
