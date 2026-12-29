"""Tests for dual-mode Sequence + 3Di structural hit fusion and hybrid synteny rescue."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from omnisyn.backends.struct_3di import merge_seq_and_3di_hits, translate_pep_to_3di_offline
from omnisyn.cli import main
from omnisyn.core.dag_chain import ChainConfig, run_dag_chaining


def test_hybrid_3di_rescues_diverged_ancient_synteny_block(tmp_path: Path) -> None:
    # Build two distant species with 120 genes each on chr1.
    # True ancient collinear block spans indices 20..59 (40 genes).
    # In --mode seq, sequence divergence eroded 85% of anchors (only 6 sparse anchors remain,
    # separated by gaps > max_gap=8 so seq-only fails to chain a significant block!).
    # In --mode hybrid, 3Di structural anchors recover the missing orthologous bridges,
    # allowing OmniSyn to rescue the full synteny block at FDR < 0.01!
    bed_a = pd.DataFrame(
        [
            {"chr": "A_chr1", "start": i * 1000 + 1, "end": i * 1000 + 600, "gene_id": f"A_g{i:03d}", "gene_idx_on_chr": i, "strand": "+"}
            for i in range(120)
        ]
    )
    bed_b = pd.DataFrame(
        [
            {"chr": "B_chr1", "start": i * 1000 + 1, "end": i * 1000 + 600, "gene_id": f"B_g{i:03d}", "gene_idx_on_chr": i, "strand": "+"}
            for i in range(120)
        ]
    )

    # Only 4 very sparse seq anchors (every 11 genes: 20, 31, 42, 53) -> too sparse for max_gap=8 & min_anchors=5
    seq_hits = pd.DataFrame(
        [
            (f"A_g{idx:03d}", f"B_g{idx + 10:03d}", 1e-20, 150.0)
            for idx in (20, 31, 42, 53)
        ],
        columns=["qseqid", "sseqid", "evalue", "bitscore"],
    )

    # 3Di structural search recovers 22 additional diverged anchors across 20..59 plus 40 random 3Di noise hits
    rng = np.random.default_rng(5)
    s3_rows = []
    for idx in range(20, 60, 2):
        s3_rows.append((f"A_g{idx:03d}", f"B_g{idx + 10:03d}", 1e-6, 95.0))
    for _ in range(40):
        ra = int(rng.integers(0, 120))
        rb = int(rng.integers(0, 120))
        s3_rows.append((f"A_g{ra:03d}", f"B_g{rb:03d}", 5e-4, 65.0))
    s3_hits = pd.DataFrame(s3_rows, columns=["qseqid", "sseqid", "evalue", "bitscore"])

    cfg = ChainConfig(max_gap=8, min_anchors=5, min_score=200.0, n_permutations=200, fdr_threshold=0.01, seed=42)

    # 1) Seq-only finds 0 blocks
    res_seq = run_dag_chaining(bed_a, bed_b, seq_hits, config=cfg)
    assert len(res_seq.blocks) == 0

    # 2) Hybrid fusion (complement policy) rescues the ancient block cleanly
    merged, stats = merge_seq_and_3di_hits(seq_hits, s3_hits, policy="complement")
    assert stats["n_seq_filtered_hits"] == 4
    assert stats["n_3di_added_hits"] > 15
    assert stats["n_rescued_queries"] > 15

    res_hyb = run_dag_chaining(bed_a, bed_b, merged, config=cfg)
    assert len(res_hyb.blocks) == 1
    blk = res_hyb.blocks.iloc[0]
    assert blk["n_anchors"] >= 20
    assert blk["n_3di_anchors"] >= 16
    assert blk["fdr"] < 0.01


def test_offline_prostt5_enforces_local_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("OMNISYN_PROSTT5_DIR", raising=False)
    pep = tmp_path / "p.fa"
    pep.write_text(">g1\nMAAAAAAAAAAAAAAAAAAAA\n", encoding="utf-8")
    with pytest.raises(FileNotFoundError, match="Offline ProstT5 model path"):
        translate_pep_to_3di_offline(pep, tmp_path / "out.3di.fa", prostt5_dir=None)


def test_cli_run_hybrid_and_automatic_ks(tmp_path: Path) -> None:
    # End-to-end `omnisyn run --mode hybrid` with CDS FASTAs -> automatically runs prep, chain, and Ka/Ks!
    def write_sp(prefix: str, mutate: bool) -> tuple[Path, Path, Path]:
        gff = tmp_path / f"{prefix}.gff3"
        pep = tmp_path / f"{prefix}.pep.fa"
        cds = tmp_path / f"{prefix}.cds.fa"
        g_lines = ["##gff-version 3"]
        p_lines = []
        c_lines = []
        for i in range(30):
            s = i * 1000 + 1
            e = s + 600
            gid = f"{prefix}_g{i:03d}"
            g_lines.append(f"{prefix}_chr1\tsim\tgene\t{s}\t{e}\t.\t+\t.\tID={gid}")
            g_lines.append(f"{prefix}_chr1\tsim\tmRNA\t{s}\t{e}\t.\t+\t.\tID={gid}_t;Parent={gid}")
            c_seq = "ATG" + ("GCC" * 10 + "GCT" * 30 if mutate else "GCT" * 40) + "TAA"
            p_seq = "M" + "A" * 40
            p_lines.append(f">{gid}_t\n{p_seq}")
            c_lines.append(f">{gid}_t\n{c_seq}")
        gff.write_text("\n".join(g_lines) + "\n", encoding="utf-8")
        pep.write_text("\n".join(p_lines) + "\n", encoding="utf-8")
        cds.write_text("\n".join(c_lines) + "\n", encoding="utf-8")
        return gff, pep, cds

    gff_a, pep_a, cds_a = write_sp("spA", mutate=False)
    gff_b, pep_b, cds_b = write_sp("spB", mutate=True)

    # Half anchors from seq, half anchors from 3di
    m8_seq = tmp_path / "seq.m8"
    m8_3di = tmp_path / "3di.m8"
    m8_seq.write_text(
        "\n".join(
            f"spA_g{i:03d}\tspB_g{i:03d}\t90\t41\t1\t0\t1\t41\t1\t41\t1e-30\t200.0"
            for i in range(0, 20, 2)
        )
        + "\n",
        encoding="utf-8",
    )
    m8_3di.write_text(
        "\n".join(
            f"spA_g{i:03d}\tspB_g{i:03d}\t40\t41\t10\t0\t1\t41\t1\t41\t1e-6\t90.0"
            for i in range(1, 20, 2)
        )
        + "\n",
        encoding="utf-8",
    )

    outdir = tmp_path / "run_hybrid"
    rc = main(
        [
            "run",
            "--mode", "hybrid",
            "--gff-a", str(gff_a),
            "--pep-a", str(pep_a),
            "--cds-a", str(cds_a),
            "--gff-b", str(gff_b),
            "--pep-b", str(pep_b),
            "--cds-b", str(cds_b),
            "--hits", str(m8_seq),
            "--hits-3di", str(m8_3di),
            "--outdir", str(outdir),
            "--permutations", "200",
        ]
    )
    assert rc == 0
    blocks_ks = pd.read_csv(outdir / "05_ks" / "synteny_blocks_ks.tsv", sep="\t")
    assert len(blocks_ks) == 1
    assert blocks_ks.iloc[0]["n_anchors"] == 20
    assert blocks_ks.iloc[0]["n_3di_anchors"] == 10
    # PAML 4.10.10 weighting=0 for this compositionally extreme fixture:
    # NG86 0.3041, YN00 0.1056. The default block summary uses YN00.
    assert blocks_ks.iloc[0]["median_ks"] == pytest.approx(0.1056, abs=0.00005)
    pairs = pd.read_table(outdir / "05_ks" / "kaks_pairs.tsv")
    assert len(pairs) == 20
    assert (pairs.ks_ng86 - .3041).abs().max() < .00006
    assert pairs.ks_yn00_status.eq("JC69").all()
    assert (outdir / "03_chain" / "hybrid_fusion_stats.json").exists()


def test_selective_3di_skips_seq_matched_proteins(tmp_path: Path) -> None:
    from omnisyn.backends.struct_3di import extract_unmatched_proteins_for_selective_3di
    from omnisyn.io.fasta import read_fasta

    pep_a = tmp_path / "a.pep.fa"
    pep_b = tmp_path / "b.pep.fa"
    pep_a.write_text("\n".join(f">A{i}\nMAAAAAAAAAAAAAAAAAAAA" for i in range(10)) + "\n", encoding="utf-8")
    pep_b.write_text("\n".join(f">B{i}\nMAAAAAAAAAAAAAAAAAAAA" for i in range(10)) + "\n", encoding="utf-8")

    # 7 of 10 proteins already matched by 1D sequence -> selective 3Di must translate only the 3 unmatched proteins!
    seq_hits = pd.DataFrame(
        [(f"A{i}", f"B{i}", 1e-30, 200.0) for i in range(7)],
        columns=["qseqid", "sseqid", "evalue", "bitscore"],
    )

    sub_a, sub_b, stats = extract_unmatched_proteins_for_selective_3di(
        pep_a, pep_b, seq_hits, outdir=tmp_path / "sel_both", selective_mode="both"
    )
    assert stats["n_selected_a"] == 3
    assert stats["n_selected_b"] == 3
    assert stats["reduction_pct_a"] == 70.0
    assert set(read_fasta(sub_a).keys()) == {"A7", "A8", "A9"}
    assert set(read_fasta(sub_b).keys()) == {"B7", "B8", "B9"}
    assert (tmp_path / "sel_both" / "selective_3di_stats.json").exists()

    # In 'query' mode, target stays full pep_b while query is reduced 70%
    sub_a2, sub_b2, stats2 = extract_unmatched_proteins_for_selective_3di(
        pep_a, pep_b, seq_hits, outdir=tmp_path / "sel_query", selective_mode="query"
    )
    assert stats2["n_selected_a"] == 3
    assert stats2["n_selected_b"] == 10
    assert sub_b2 == pep_b
