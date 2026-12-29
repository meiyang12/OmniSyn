"""Unit tests for the 6-class mutually exclusive gene duplication classifier."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from omnisyn.core.dup_classify import DUP_CLASSES, classify_duplications


def test_six_duplication_classes_and_strict_priority(tmp_path: Path) -> None:
    # 12 genes across 2 chromosomes:
    # chr1: g0..g7 (indices 0..7)
    # chr2: g8..g11 (indices 0..3)
    bed = pd.DataFrame(
        [
            {"chr": "chr1", "start": i * 1000, "end": i * 1000 + 500, "gene_id": f"g{i}", "gene_idx_on_chr": i, "strand": "+"}
            for i in range(8)
        ]
        + [
            {"chr": "chr2", "start": i * 1000, "end": i * 1000 + 500, "gene_id": f"g{8 + i}", "gene_idx_on_chr": i, "strand": "+"}
            for i in range(4)
        ]
    )

    # Self synteny anchor: (g0, g8) -> both WGD
    self_anchors = pd.DataFrame([{"block_id": "BLK00001", "gene_a": "g0", "gene_b": "g8"}])

    # Outgroup synteny anchors: g5 is conserved at its ancestral locus in the outgroup
    outgroup_anchors = pd.DataFrame([{"block_id": "OG00001", "gene_a": "g5", "gene_b": "OUT_5"}])

    # Self-hits:
    # - (g0, g1): adjacent on chr1, g0 is WGD -> g0 stays WGD (higher priority!), g1 becomes Tandem
    # - (g2, g4): rank diff = 2 on chr1 -> both Proximal
    # - (g5, g9): cross-chr homolog, g5 is in outgroup synteny, g9 is NOT -> g9 is Transposed, g5 is Dispersed
    # - (g6, g10): cross-chr homolog, neither in outgroup synteny -> both Dispersed
    # - g3, g7, g11: no hits -> Singleton
    self_hits = pd.DataFrame(
        [
            ("g0", "g8", 1e-40, 300.0),
            ("g0", "g1", 1e-35, 250.0),
            ("g2", "g4", 1e-30, 220.0),
            ("g5", "g9", 1e-25, 200.0),
            ("g6", "g10", 1e-20, 180.0),
            ("g3", "g7", 1e-2, 30.0),  # Above evalue_cutoff=1e-5 -> ignored (both stay Singleton)
        ],
        columns=["qseqid", "sseqid", "evalue", "bitscore"],
    )

    res = classify_duplications(
        bed=bed,
        self_hits=self_hits,
        self_anchors=self_anchors,
        outgroup_anchors=[outgroup_anchors],
        max_proximal_gap=10,
        evalue_cutoff=1e-5,
        outdir=tmp_path / "dup",
    )

    cls_map = dict(zip(res.genes["gene_id"], res.genes["dup_class"]))
    assert cls_map["g0"] == "WGD"
    assert cls_map["g8"] == "WGD"
    assert cls_map["g1"] == "Tandem"
    assert cls_map["g2"] == "Proximal"
    assert cls_map["g4"] == "Proximal"
    assert cls_map["g9"] == "Transposed"
    assert cls_map["g5"] == "Dispersed"
    assert cls_map["g6"] == "Dispersed"
    assert cls_map["g10"] == "Dispersed"
    assert cls_map["g3"] == "Singleton"
    assert cls_map["g7"] == "Singleton"
    assert cls_map["g11"] == "Singleton"

    # Mutually exclusive sum must equal total genes
    counts = res.summary["counts"]
    assert sum(counts[c] for c in DUP_CLASSES) == len(bed)
    assert (tmp_path / "dup" / "dup_genes.tsv").exists()
    assert (tmp_path / "dup" / "dup_pairs.tsv").exists()
    assert (tmp_path / "dup" / "dup_summary.json").exists()

    # Check ancestral_gene provenance for transposed pair
    tp_row = res.pairs[res.pairs["pair_class"] == "Transposed"].iloc[0]
    assert tp_row["ancestral_gene"] == "g5"
