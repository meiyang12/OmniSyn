"""Unit tests for syntenic depth, quota screening, pan-synteny matrix, fractionation bias, Circos, and highlight groups."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from omnisyn.analysis.pan_synteny import (
    build_pan_synteny_matrix,
    compute_fractionation_bias,
    plot_fractionation_bias,
)
from omnisyn.analysis.syntenic_depth import compute_syntenic_depth, filter_blocks_by_quota, parse_quota
from omnisyn.plotting import parse_highlight_groups, plot_circos_wgd, plot_micro_locus, plot_syntenic_depth


def _make_polyploid_fixture() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    # Reference diploid A (2 chroms x 120 genes) vs tetraploid B (4 chroms x 120 genes, 1:2 synteny!)
    rows_a = [
        {"chr": f"A_chr{c}", "start": i * 2000 + 1, "end": i * 2000 + 1200, "gene_id": f"A{c}_g{i:03d}", "gene_idx_on_chr": i, "strand": "+"}
        for c in (1, 2)
        for i in range(120)
    ]
    rows_b = [
        {"chr": f"B_chr{c}", "start": i * 2000 + 1, "end": i * 2000 + 1200, "gene_id": f"B{c}_g{i:03d}", "gene_idx_on_chr": i, "strand": "+"}
        for c in (1, 2, 3, 4)
        for i in range(120)
    ]
    bed_a = pd.DataFrame(rows_a)
    bed_b = pd.DataFrame(rows_b)

    # A_chr1 maps to BOTH B_chr1 (dominant subgenome LF: 80% retention, Ks=0.32)
    # and B_chr2 (fractionated subgenome MF: 45% retention, Ks=0.35)
    # A_chr2 maps to BOTH B_chr3 (Ks=0.33) and B_chr4 (Ks=1.20 ancient!)
    blocks = pd.DataFrame(
        [
            {"block_id": "BLK1", "chr_a": "A_chr1", "start_a": 1, "end_a": 239200, "chr_b": "B_chr1", "start_b": 1, "end_b": 239200, "orientation": "+", "n_anchors": 96, "score": 4500.0, "median_ks": 0.32},
            {"block_id": "BLK2", "chr_a": "A_chr1", "start_a": 1, "end_a": 239200, "chr_b": "B_chr2", "start_b": 1, "end_b": 239200, "orientation": "+", "n_anchors": 54, "score": 2500.0, "median_ks": 0.35},
            {"block_id": "BLK3", "chr_a": "A_chr2", "start_a": 1, "end_a": 239200, "chr_b": "B_chr3", "start_b": 1, "end_b": 239200, "orientation": "+", "n_anchors": 90, "score": 4200.0, "median_ks": 0.33},
            {"block_id": "BLK4", "chr_a": "A_chr2", "start_a": 1, "end_a": 239200, "chr_b": "B_chr4", "start_b": 1, "end_b": 239200, "orientation": "-", "n_anchors": 60, "score": 2700.0, "median_ks": 1.20},
        ]
    )

    anc_rows = []
    for i in range(120):
        # LF B_chr1 retains 4 of every 5 genes (80%)
        if i % 5 != 0:
            anc_rows.append({"block_id": "BLK1", "gene_a": f"A1_g{i:03d}", "chr_a": "A_chr1", "start_a": i * 2000 + 1, "end_a": i * 2000 + 1200, "gene_b": f"B1_g{i:03d}", "chr_b": "B_chr1", "start_b": i * 2000 + 1, "end_b": i * 2000 + 1200})
        # MF B_chr2 retains 2 of every 5 genes (40%)
        if i % 5 in (0, 2):
            anc_rows.append({"block_id": "BLK2", "gene_a": f"A1_g{i:03d}", "chr_a": "A_chr1", "start_a": i * 2000 + 1, "end_a": i * 2000 + 1200, "gene_b": f"B2_g{i:03d}", "chr_b": "B_chr2", "start_b": i * 2000 + 1, "end_b": i * 2000 + 1200})
        if i % 4 != 0:
            anc_rows.append({"block_id": "BLK3", "gene_a": f"A2_g{i:03d}", "chr_a": "A_chr2", "start_a": i * 2000 + 1, "end_a": i * 2000 + 1200, "gene_b": f"B3_g{i:03d}", "chr_b": "B_chr3", "start_b": i * 2000 + 1, "end_b": i * 2000 + 1200})
        if i % 2 == 0:
            anc_rows.append({"block_id": "BLK4", "gene_a": f"A2_g{i:03d}", "chr_a": "A_chr2", "start_a": i * 2000 + 1, "end_a": i * 2000 + 1200, "gene_b": f"B4_g{i:03d}", "chr_b": "B_chr4", "start_b": i * 2000 + 1, "end_b": i * 2000 + 1200})

    return bed_a, bed_b, blocks, pd.DataFrame(anc_rows)


def test_syntenic_depth_and_quota_screening(tmp_path: Path) -> None:
    bed_a, bed_b, blocks, _ = _make_polyploid_fixture()
    assert parse_quota("1:2") == (1, 2)

    dres = compute_syntenic_depth(bed_a, bed_b, blocks, outdir=tmp_path / "depth")
    # Species A genes are covered by 2 blocks each (depth=2), Species B genes by 1 block each (depth=1) => 1:2 ratio!
    assert dres.summary["modal_nonzero_depth_a"] == 2
    assert dres.summary["modal_nonzero_depth_b"] == 1
    assert dres.summary["inferred_ratio_a_to_b"] == "1:2"

    # Plot depth histogram
    paths = plot_syntenic_depth(dres, tmp_path / "depth_hist", species_a="Diploid A", species_b="Tetraploid B")
    assert all(p.exists() and p.stat().st_size > 500 for p in paths)

    # Quota 1:1 screening must keep only the 2 best/youngest blocks (BLK1 and BLK3)
    screened = filter_blocks_by_quota(bed_a, bed_b, blocks, quota_a=1, quota_b=1, prefer_low_ks=True)
    assert set(screened["block_id"].tolist()) == {"BLK1", "BLK3"}


def test_pan_synteny_matrix_and_fractionation_bias(tmp_path: Path) -> None:
    bed_a, bed_b, blocks, anchors_ab = _make_polyploid_fixture()
    # Add 3rd species C matching B_chr1 1:1
    bed_c = bed_b[bed_b["chr"] == "B_chr1"].copy()
    bed_c["chr"] = "C_chr1"
    bed_c["gene_id"] = bed_c["gene_id"].str.replace("B1_", "C1_", regex=False)
    anchors_bc = pd.DataFrame(
        [
            {"block_id": "BC1", "gene_a": f"B1_g{i:03d}", "chr_a": "B_chr1", "start_a": i * 2000 + 1, "end_a": i * 2000 + 1200, "gene_b": f"C1_g{i:03d}", "chr_b": "C_chr1", "start_b": i * 2000 + 1, "end_b": i * 2000 + 1200}
            for i in range(120)
            if i % 5 != 0
        ]
    )

    pan = build_pan_synteny_matrix([bed_a, bed_b, bed_c], [anchors_ab, anchors_bc], ["SpA", "SpB", "SpC"], outdir=tmp_path / "pan")
    assert len(pan.matrix) == len(bed_a)
    assert pan.summary["n_core"] == 96
    assert (tmp_path / "pan" / "pan_synteny_matrix.tsv").exists()
    # Check multi-copy WGD locus on A1_g002 (present in both B1 and B2 -> comma-separated!)
    row2 = pan.matrix[pan.matrix["SpA"] == "A1_g002"].iloc[0]
    assert "B1_g002" in row2["SpB"] and "B2_g002" in row2["SpB"]

    # Subgenome fractionation bias on A_chr1: B_chr1 (80%) must significantly dominate B_chr2 (40%)
    fres = compute_fractionation_bias(bed_a, blocks, anchors_ab, ref_chrom="A_chr1", window_genes=30, step_genes=10, outdir=tmp_path / "frac")
    assert fres.summary["highest_retention_chromosome"] == "B_chr1"
    assert fres.summary["mean_retention_pct"]["B_chr1"] > 75.0
    assert fres.summary["mean_retention_pct"]["B_chr2"] < 45.0
    assert "wilcoxon_p_top2" not in fres.summary and "dominant_subgenome" not in fres.summary
    fpaths = plot_fractionation_bias(fres, tmp_path / "frac_curve")
    assert all(p.exists() and p.stat().st_size > 500 for p in fpaths)


def test_circos_wgd_and_multigroup_highlight(tmp_path: Path) -> None:
    bed_a, bed_b, blocks, anchors = _make_polyploid_fixture()
    # Intra-genomic Circos on 4 chromosomes of bed_b with 2 WGD blocks
    self_blocks = pd.DataFrame(
        [
            {"block_id": "W1", "chr_a": "B_chr1", "start_a": 10000, "end_a": 180000, "chr_b": "B_chr2", "start_b": 15000, "end_b": 185000, "orientation": "+", "n_anchors": 60, "median_ks": 0.35},
            {"block_id": "W2", "chr_a": "B_chr3", "start_a": 20000, "end_a": 200000, "chr_b": "B_chr4", "start_b": 10000, "end_b": 190000, "orientation": "-", "n_anchors": 55, "median_ks": 1.18},
            {"block_id": "W3", "chr_a": "B_chr1", "start_a": 120000, "end_a": 220000, "chr_b": "B_chr3", "start_b": 30000, "end_b": 130000, "orientation": "+", "n_anchors": 40, "median_ks": 1.25},
        ]
    )
    cpaths = plot_circos_wgd(bed_b, self_blocks, tmp_path / "circos", species_name="Test Polyploid")
    assert all(p.exists() and p.stat().st_size > 1000 for p in cpaths)

    groups = parse_highlight_groups("P450:A1_g006,A1_g007;UGT:A1_g009,A1_g010;ABC:A1_g012")
    assert set(groups.keys()) == {"P450", "UGT", "ABC"}
    mpaths = plot_micro_locus(
        bed_a, bed_b, anchors, tmp_path / "micro_groups",
        around_gene="A1_g008", flank_genes=6, highlight_groups=groups,
    )
    assert all(p.exists() and p.stat().st_size > 1000 for p in mpaths)


def test_fasta_alphabet_detection_and_circos_repeat_track(tmp_path: Path) -> None:
    from omnisyn.io.fasta import detect_fasta_alphabet

    dna_fa = tmp_path / "g.fa"
    pep_fa = tmp_path / "p.fa"
    dna_fa.write_text(">chr1\nATGCTAGCTAGCTAGCTAGCTAGCATGCATGCNNN\n", encoding="utf-8")
    pep_fa.write_text(">g1\nMKVLWAALLVTFLAGCQAKVEQAVETEPEPELRQQTEWQ\n", encoding="utf-8")
    assert detect_fasta_alphabet(dna_fa) == "dna"
    assert detect_fasta_alphabet(pep_fa) == "protein"

    # Test Circos with RepeatMasker/TE BED track
    bed_a, bed_b, _, _ = _make_polyploid_fixture()
    te_bed = tmp_path / "repeats.bed"
    te_bed.write_text(
        "\n".join(f"B_chr{c}\t{i * 4000}\t{i * 4000 + 1500}" for c in (1, 2, 3, 4) for i in range(40)) + "\n",
        encoding="utf-8",
    )
    self_blocks = pd.DataFrame(
        [
            {"block_id": "W1", "chr_a": "B_chr1", "start_a": 10000, "end_a": 180000, "chr_b": "B_chr2", "start_b": 15000, "end_b": 185000, "orientation": "+", "n_anchors": 60, "median_ks": 0.35},
            {"block_id": "W2", "chr_a": "B_chr3", "start_a": 20000, "end_a": 200000, "chr_b": "B_chr4", "start_b": 10000, "end_b": 190000, "orientation": "-", "n_anchors": 55, "median_ks": 1.18},
        ]
    )
    paths = plot_circos_wgd(bed_b, self_blocks, tmp_path / "circos_te", repeat_track=te_bed)
    assert all(p.exists() and p.stat().st_size > 1000 for p in paths)
