"""Unit and smoke tests for chromosome ordering, 5 SVG/PDF plotting modules, and HTML report."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from omnisyn.analysis.chr_order import optimize_chromosome_order
from omnisyn.cli import main
from omnisyn.plotting import (
    build_html_report,
    parse_genomic_region,
    plot_dual_mode_gain,
    plot_dup_ks_panel,
    plot_ks_dotplot,
    plot_macro_ribbon,
    plot_micro_locus,
    plot_multi_macro_ribbon,
    plot_multi_micro_locus,
)


def _assert_valid_svg_and_pdf(prefix: Path) -> None:
    svg = prefix.with_suffix(".svg")
    pdf = prefix.with_suffix(".pdf")
    assert svg.exists() and svg.stat().st_size > 500
    assert pdf.exists() and pdf.stat().st_size > 500
    svg_txt = svg.read_text(encoding="utf-8")
    assert "<svg" in svg_txt and "</svg>" in svg_txt
    pdf_head = pdf.read_bytes()[:5]
    assert pdf_head == b"%PDF-"


def _make_sample_beds_and_blocks() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    # 3 chromosomes in A (A_chr1, A_chr2, A_chr3) mapped to scrambled B (B_chr3, B_chr1, B_chr2)
    # with B_chr2 inverted ('-') so auto-ordering & auto-flipping must fix both!
    rows_a, rows_b = [], []
    for c in range(1, 4):
        for i in range(40):
            s = i * 2000 + 1
            rows_a.append(
                {"chr": f"A_chr{c}", "start": s, "end": s + 1200, "gene_id": f"A{c}_g{i:02d}", "gene_idx_on_chr": i, "strand": "+" if i % 2 == 0 else "-"}
            )
            rows_b.append(
                {"chr": f"B_chr{c}", "start": s, "end": s + 1200, "gene_id": f"B{c}_g{i:02d}", "gene_idx_on_chr": i, "strand": "+" if i % 2 == 0 else "-"}
            )
    bed_a = pd.DataFrame(rows_a)
    bed_b = pd.DataFrame(rows_b)

    # A_chr1 -> B_chr3 (+), A_chr2 -> B_chr1 (+), A_chr3 -> B_chr2 (-)
    mapping = [("A_chr1", "B_chr3", "+", 0.35), ("A_chr2", "B_chr1", "+", 0.42), ("A_chr3", "B_chr2", "-", 1.15)]
    blocks = []
    anchors = []
    for bi, (ca, cb, ori, mks) in enumerate(mapping, start=1):
        bid = f"BLK{bi:05d}"
        blocks.append(
            {
                "block_id": bid,
                "chr_a": ca, "start_a": 10001, "end_a": 61200,
                "chr_b": cb, "start_b": 10001, "end_b": 61200,
                "orientation": ori, "n_anchors": 25, "n_3di_anchors": 5 if bi == 3 else 0,
                "score": 1200.0, "p_value": 0.005, "e_value": 0.0, "fdr": 0.002,
                "median_ks": mks, "n_valid_ks": 25,
            }
        )
        c_num_a = ca[-1]
        c_num_b = cb[-1]
        for k in range(25):
            ia = 5 + k
            ib = (29 - k) if ori == "-" else (5 + k)
            anchors.append(
                {
                    "block_id": bid, "pos_in_block": k,
                    "gene_a": f"A{c_num_a}_g{ia:02d}", "chr_a": ca,
                    "start_a": ia * 2000 + 1, "end_a": ia * 2000 + 1200, "idx_a": ia, "strand_a": "+",
                    "gene_b": f"B{c_num_b}_g{ib:02d}", "chr_b": cb,
                    "start_b": ib * 2000 + 1, "end_b": ib * 2000 + 1200, "idx_b": ib, "strand_b": "+",
                    "evalue": 1e-30, "bitscore": 200.0, "weight": 50.0,
                    "source": "3di" if (bi == 3 and k % 5 == 0) else "seq",
                    "ks_yn00": mks + 0.01 * ((k % 5) - 2),
                }
            )
    return bed_a, bed_b, pd.DataFrame(blocks), pd.DataFrame(anchors)


def test_auto_chromosome_ordering_and_flipping() -> None:
    bed_a, bed_b, blocks, _ = _make_sample_beds_and_blocks()
    layout = optimize_chromosome_order(bed_a, bed_b, blocks, auto_order=True, auto_flip=True)

    # Initial natural order B_chr1, B_chr2, B_chr3 has crossings against A_chr1->B_chr3, A_chr2->B_chr1, A_chr3->B_chr2
    assert layout.crossings_before > 0
    assert layout.crossings_after == 0
    assert layout.track_b.chrom_order == ["B_chr3", "B_chr1", "B_chr2"]
    assert layout.flipped_chroms_b == ["B_chr2"]


def test_all_five_vector_plots_and_html_report(tmp_path: Path) -> None:
    bed_a, bed_b, blocks, anchors = _make_sample_beds_and_blocks()

    # 1. Macro-synteny ribbon plot
    p_macro = tmp_path / "macro"
    _, layout = plot_macro_ribbon(bed_a, bed_b, blocks, p_macro, species_a="R. padi", species_b="D. melanogaster")
    _assert_valid_svg_and_pdf(p_macro)
    assert layout.crossings_after == 0

    # 2. Whole-genome Ks dotplot
    p_dot = tmp_path / "dotplot"
    plot_ks_dotplot(bed_a, bed_b, blocks, anchors, p_dot, species_a="R. padi", species_b="D. melanogaster")
    _assert_valid_svg_and_pdf(p_dot)

    # 3. Micro-synteny locus arrow plot (with highlighted genes & 3Di anchors)
    p_micro = tmp_path / "micro"
    plot_micro_locus(
        bed_a, bed_b, anchors, p_micro,
        block_id="BLK00003",
        highlight_genes=["A3_g10", "A3_g15"],
        species_a="R. padi",
        species_b="D. melanogaster",
    )
    _assert_valid_svg_and_pdf(p_micro)

    # 4. WGD Ks peak + 6-class gene duplication panel
    wgd_peaks = pd.DataFrame(
        [
            {"component_id": 1, "peak_ks": 0.38, "std_ks": 0.08, "weight": 0.65, "n_blocks_assigned": 2, "estimated_age_mya": 29.2},
            {"component_id": 2, "peak_ks": 1.15, "std_ks": 0.14, "weight": 0.35, "n_blocks_assigned": 1, "estimated_age_mya": 88.5},
        ]
    )
    rng = np.random.default_rng(1)
    dup_genes = pd.DataFrame(
        {
            "gene_id": [f"g{i}" for i in range(100)],
            "dup_class": rng.choice(["WGD", "Tandem", "Proximal", "Transposed", "Dispersed", "Singleton"], size=100),
        }
    )
    p_dupk = tmp_path / "dup_ks"
    plot_dup_ks_panel(p_dupk, blocks_ks=blocks, wgd_peaks=wgd_peaks, dup_genes=dup_genes, species_name="R. padi")
    _assert_valid_svg_and_pdf(p_dupk)

    # 5. Sequence vs 3Di/Hybrid gain comparison plot
    seq_blocks = blocks.iloc[:2].copy()
    p_gain = tmp_path / "gain"
    plot_dual_mode_gain(seq_blocks, blocks, p_gain)
    _assert_valid_svg_and_pdf(p_gain)

    # 6. Offline standalone HTML report embedding all SVGs
    html_path = build_html_report(
        tmp_path / "report.html",
        title="OmniSyn Test Report",
        kpis=[("Significant Blocks", "3"), ("Syntenic Anchors", "75")],
        figures=[
            ("Macro-synteny", p_macro.with_suffix(".svg")),
            ("Dotplot", p_dot.with_suffix(".svg")),
            ("Micro-synteny", p_micro.with_suffix(".svg")),
        ],
    )
    assert html_path.exists()
    html_txt = html_path.read_text(encoding="utf-8")
    assert "<svg" in html_txt and "OmniSyn Test Report" in html_txt


def test_cli_plot_subcommand_from_run_dir(tmp_path: Path) -> None:
    bed_a, bed_b, blocks, anchors = _make_sample_beds_and_blocks()
    run_dir = tmp_path / "mock_run"
    (run_dir / "01_prep_a").mkdir(parents=True)
    (run_dir / "01_prep_b").mkdir(parents=True)
    (run_dir / "05_ks").mkdir(parents=True)
    bed_a.to_csv(run_dir / "01_prep_a" / "genes.bed", sep="\t", index=False)
    bed_b.to_csv(run_dir / "01_prep_b" / "genes.bed", sep="\t", index=False)
    blocks.to_csv(run_dir / "05_ks" / "synteny_blocks_ks.tsv", sep="\t", index=False)
    anchors.to_csv(run_dir / "05_ks" / "kaks_pairs.tsv", sep="\t", index=False)

    rc = main(["plot", "--type", "all", "--run-dir", str(run_dir), "--species-a", "spA", "--species-b", "spB"])
    assert rc == 0
    plots_dir = run_dir / "06_plots"
    assert (plots_dir / "macro_synteny_ribbon.svg").exists()
    assert (plots_dir / "macro_synteny_ribbon.pdf").exists()
    assert (plots_dir / "ks_synteny_dotplot.svg").exists()
    assert (plots_dir / "micro_synteny_locus.svg").exists()
    assert (plots_dir / "wgd_duplication_panel.svg").exists()
    assert (plots_dir / "omnisyn_report.html").exists()


def test_parse_genomic_region_and_multi_species_plots(tmp_path: Path) -> None:
    assert parse_genomic_region("Chr1:100kb-250kb") == ("Chr1", 100_000, 250_000)
    assert parse_genomic_region("Chr2:1.2-1.5Mb") == ("Chr2", 1_200_000, 1_500_000)

    bed_a, bed_b, blocks_ab, anchors_ab = _make_sample_beds_and_blocks()
    # Create a 3rd species C with Chr1..Chr3 and inverted Chr1 relative to B
    bed_c = bed_a.copy()
    bed_c["chr"] = bed_c["chr"].str.replace("A_", "C_", regex=False)
    bed_c["gene_id"] = bed_c["gene_id"].str.replace("A", "C", regex=False)

    blocks_bc = blocks_ab.copy()
    blocks_bc["chr_a"] = blocks_ab["chr_b"]
    blocks_bc["chr_b"] = ["C_chr2", "C_chr3", "C_chr1"]
    blocks_bc["orientation"] = ["+", "-", "+"]

    anchors_bc = anchors_ab.copy()
    anchors_bc["gene_a"] = anchors_ab["gene_b"]
    anchors_bc["chr_a"] = anchors_ab["chr_b"]
    anchors_bc["start_a"] = anchors_ab["start_b"]
    anchors_bc["end_a"] = anchors_ab["end_b"]
    anchors_bc["gene_b"] = anchors_ab["gene_a"].str.replace("A", "C", regex=False)
    anchors_bc["chr_b"] = anchors_ab["chr_a"].str.replace("A_", "C_", regex=False)

    # 1. Multi-species stacked macro-synteny (3 species)
    p_mm = tmp_path / "multi_macro"
    _, layouts = plot_multi_macro_ribbon(
        [bed_a, bed_b, bed_c],
        [blocks_ab, blocks_bc],
        ["SpA", "SpB", "SpC"],
        p_mm,
        color_by="chrom",
    )
    _assert_valid_svg_and_pdf(p_mm)
    assert len(layouts) == 3

    # 2. Multi-species micro-synteny traced from a single --around-gene across 3 species
    p_mmi = tmp_path / "multi_micro"
    plot_multi_micro_locus(
        [bed_a, bed_b, bed_c],
        [anchors_ab, anchors_bc],
        ["SpA", "SpB", "SpC"],
        p_mmi,
        around_gene="A3_g15",
        flank_genes=6,
    )
    _assert_valid_svg_and_pdf(p_mmi)

    # 3. CLI `omnisyn blocks` + `omnisyn plot --type micro --around-gene`
    run_dir = tmp_path / "r"
    (run_dir / "01_prep_a").mkdir(parents=True)
    (run_dir / "01_prep_b").mkdir(parents=True)
    (run_dir / "03_chain").mkdir(parents=True)
    bed_a.to_csv(run_dir / "01_prep_a" / "genes.bed", sep="\t", index=False)
    bed_b.to_csv(run_dir / "01_prep_b" / "genes.bed", sep="\t", index=False)
    blocks_ab.to_csv(run_dir / "03_chain" / "synteny_blocks.tsv", sep="\t", index=False)
    anchors_ab.to_csv(run_dir / "03_chain" / "synteny_anchors.tsv", sep="\t", index=False)

    assert main(["blocks", "--run-dir", str(run_dir), "--top", "5"]) == 0
    assert main(["plot", "--type", "micro", "--run-dir", str(run_dir), "--around-gene", "A1_g15", "--flank-genes", "5"]) == 0
    assert (run_dir / "06_plots" / "micro_synteny_locus.svg").exists()


def test_theme_and_custom_color_overrides(tmp_path: Path) -> None:
    from omnisyn.plotting.style import CHROM_COLORS, PALETTE, get_ks_cmap, parse_color_overrides, set_active_theme

    # Test Nature theme + custom color override + custom chrom colors + YAML palette
    set_active_theme(
        theme="nature",
        color_overrides=parse_color_overrides("collinear=#123456,highlight=#ABCDEF"),
        chrom_colors=["#111111", "#222222"],
        ks_cmap="coolwarm",
    )
    assert PALETTE["collinear"] == "#123456"
    assert PALETTE["highlight"] == "#ABCDEF"
    assert CHROM_COLORS == ["#111111", "#222222"]
    assert get_ks_cmap() == "coolwarm"

    yml = tmp_path / "pal.yaml"
    yml.write_text(
        "palette:\n  wgd: '#0055AA'\nchrom_colors:\n  - '#AA0000'\n  - '#00AA00'\nks_cmap: plasma_r\n",
        encoding="utf-8",
    )
    set_active_theme(theme="default", palette_yaml=yml)
    assert PALETTE["wgd"] == "#0055AA"
    assert CHROM_COLORS == ["#AA0000", "#00AA00"]
    assert get_ks_cmap() == "plasma_r"

    # Reset back to default theme
    set_active_theme(theme="default")
