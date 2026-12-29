"""Rich built-in demo datasets so OmniSyn Studio opens ready to explore all 9 chart types."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List

import numpy as np
import pandas as pd

from omnisyn.analysis.wgd_gmm import fit_wgd_gmm


@dataclass
class StudioDataset:
    """Container holding loaded comparative genomics tables for OmniSyn Studio."""

    species_a: str = "R. padi"
    species_b: str = "A. pisum"
    bed_a: pd.DataFrame | None = None
    bed_b: pd.DataFrame | None = None
    blocks: pd.DataFrame | None = None
    anchors: pd.DataFrame | None = None
    dup_genes: pd.DataFrame | None = None
    wgd_blocks: pd.DataFrame | None = None
    wgd_peaks: pd.DataFrame | None = None
    circos_bed: pd.DataFrame | None = None
    circos_blocks: pd.DataFrame | None = None
    multi_species: List[str] = field(default_factory=list)
    multi_beds: List[pd.DataFrame] = field(default_factory=list)
    multi_blocks: List[pd.DataFrame] = field(default_factory=list)
    multi_micro_beds: List[pd.DataFrame] = field(default_factory=list)
    multi_micro_anchors: List[pd.DataFrame] = field(default_factory=list)
    multi_micro_species: List[str] = field(default_factory=list)
    seq_blocks: pd.DataFrame | None = None
    hybrid_blocks: pd.DataFrame | None = None
    genome_fa_path: str | None = None
    source_label: str = "Built-in Demo Dataset"
    adjacent_index: int | None = None
    pair_indices: list[tuple[int,int]] = field(default_factory=list)
    pair_origins: list[str] = field(default_factory=list)
    evidence: List[pd.DataFrame | None] = field(default_factory=list)

    def pair_order(self):
        return self.pair_indices or [(i,i+1) for i in range(len(self.multi_blocks))]

    def pair_labels(self, index):
        i,j=self.pair_order()[index]
        return self.multi_species[i],self.multi_species[j]


def build_demo_dataset() -> StudioDataset:
    """Create a fast (<0.3s), biologically authentic in-memory demo dataset covering all chart types."""
    rng = np.random.default_rng(2026)

    # 1. Pairwise 6-chromosome genomes (Macro, Dotplot, Depth, Fractionation)
    chr_sizes_a = [420, 380, 360, 320, 300, 280]
    chr_sizes_b = [350, 390, 330, 430, 290, 310]
    bed_a = pd.DataFrame(
        [
            {"chr": f"Chr{c}", "start": i * 50_000 + 10_000, "end": i * 50_000 + 18_000, "gene_id": f"Rp_C{c}_{i:04d}", "gene_idx_on_chr": i, "strand": "+" if i % 2 == 0 else "-"}
            for c, n in enumerate(chr_sizes_a, start=1)
            for i in range(n)
        ]
    )
    bed_b = pd.DataFrame(
        [
            {"chr": f"Chr{c}", "start": i * 50_000 + 10_000, "end": i * 50_000 + 18_000, "gene_id": f"Ap_C{c}_{i:04d}", "gene_idx_on_chr": i, "strand": "+" if i % 2 == 0 else "-"}
            for c, n in enumerate(chr_sizes_b, start=1)
            for i in range(n)
        ]
    )

    spec = [
        (1, 15, 4, 20, 300, False, 0.35, 0.72),
        (1, 325, 1, 250, 75, False, 0.39, 0.68),
        (2, 20, 2, 25, 310, True, 0.37, 0.70),
        (3, 15, 1, 15, 240, False, 0.34, 0.72),
        (3, 40, 6, 30, 180, False, 1.22, 0.48),
        (4, 15, 3, 15, 180, False, 0.40, 0.70),
        (4, 205, 3, 205, 100, True, 0.38, 0.68),
        (5, 20, 6, 25, 230, False, 0.35, 0.71),
        (5, 50, 4, 120, 160, True, 1.18, 0.45),
        (6, 15, 5, 15, 230, True, 0.37, 0.72),
    ]
    blk_rows = []
    anc_rows = []
    for bi, (ca, sa, cb, sb, length, inv, t_ks, keep) in enumerate(spec, start=1):
        bid = f"BLK{bi:05d}"
        ks_list = []
        n_a = 0
        for k in range(length):
            if rng.random() > keep:
                continue
            ia = sa + k
            ib = (sb + length - 1 - k) if inv else (sb + k)
            kval = float(np.clip(rng.normal(t_ks, 0.08 if t_ks < 0.8 else 0.15), 0.05, 2.2))
            ks_list.append(kval)
            n_a += 1
            anc_rows.append(
                {
                    "block_id": bid,
                    "gene_a": f"Rp_C{ca}_{ia:04d}", "chr_a": f"Chr{ca}",
                    "start_a": ia * 50_000 + 10_000, "end_a": ia * 50_000 + 18_000, "idx_a": ia, "strand_a": "+",
                    "gene_b": f"Ap_C{cb}_{ib:04d}", "chr_b": f"Chr{cb}",
                    "start_b": ib * 50_000 + 10_000, "end_b": ib * 50_000 + 18_000, "idx_b": ib, "strand_b": "+",
                    "ks_yn00": kval, "source": "3di" if (t_ks > 1.0 and k % 2 == 0) else "seq",
                }
            )
        blk_rows.append(
            {
                "block_id": bid,
                "chr_a": f"Chr{ca}", "start_a": sa * 50_000 + 10_000, "end_a": (sa + length) * 50_000 + 18_000,
                "chr_b": f"Chr{cb}", "start_b": sb * 50_000 + 10_000, "end_b": (sb + length) * 50_000 + 18_000,
                "orientation": "-" if inv else "+",
                "n_anchors": n_a,
                "n_3di_anchors": sum(1 for a in anc_rows[-n_a:] if a["source"] == "3di"),
                "score": float(n_a * 50.0),
                "fdr": 0.001,
                "median_ks": round(float(np.median(ks_list)), 4),
                "n_valid_ks": n_a,
            }
        )
    blocks_df = pd.DataFrame(blk_rows)
    anchors_df = pd.DataFrame(anc_rows)

    # 2. WGD GMM + 6-class duplication demo
    wgd_sim = pd.DataFrame(
        {
            "block_id": [f"WBLK{i:04d}" for i in range(100)],
            "n_valid_ks": rng.integers(12, 45, size=100),
            "median_ks": np.concatenate(
                [
                    np.clip(rng.normal(0.35, 0.07, size=56), 0.08, 0.8),
                    np.clip(rng.normal(1.22, 0.15, size=44), 0.75, 2.2),
                ]
            ),
        }
    )
    wgd_res = fit_wgd_gmm(wgd_sim, ks_col="median_ks", max_components=5, mu_rate=6.5e-9)
    dup_genes = pd.DataFrame(
        {
            "gene_id": [f"G{i:05d}" for i in range(16_000)],
            "dup_class": rng.choice(
                ["WGD", "Tandem", "Proximal", "Transposed", "Dispersed", "Singleton"],
                size=16_000,
                p=[0.25, 0.13, 0.07, 0.09, 0.24, 0.22],
            ),
        }
    )

    # 3. 8-chromosome Circos WGD demo (gene-rich arms, gene-poor centromeres + 20 chords)
    chr_lens = [34_000_000, 31_000_000, 29_000_000, 27_000_000, 25_000_000, 23_000_000, 21_000_000, 19_000_000]
    c_rows = []
    for ci, clen in enumerate(chr_lens, start=1):
        n_g = int(clen / 22_000)
        arm1 = rng.beta(1.5, 4.2, size=n_g // 2) * clen
        arm2 = (1.0 - rng.beta(1.5, 4.2, size=n_g - n_g // 2)) * clen
        starts = np.sort(np.concatenate([arm1, arm2])).astype(int)
        for idx, st in enumerate(starts):
            c_rows.append(
                {"chr": f"Chr{ci}", "start": int(st), "end": int(min(clen, st + 3500)), "gene_id": f"C{ci}_{idx:04d}", "gene_idx_on_chr": idx, "strand": "+"}
            )
    circos_bed = pd.DataFrame(c_rows)
    circos_blocks = pd.DataFrame(
        [
            {"block_id": "W01", "chr_a": "Chr1", "start_a": 1_200_000, "end_a": 7_800_000, "chr_b": "Chr5", "start_b": 1_000_000, "end_b": 7_200_000, "orientation": "+", "n_anchors": 195, "median_ks": 0.31},
            {"block_id": "W02", "chr_a": "Chr1", "start_a": 9_000_000, "end_a": 14_500_000, "chr_b": "Chr5", "start_b": 8_200_000, "end_b": 13_400_000, "orientation": "+", "n_anchors": 160, "median_ks": 0.34},
            {"block_id": "W03", "chr_a": "Chr1", "start_a": 19_500_000, "end_a": 26_000_000, "chr_b": "Chr6", "start_b": 9_000_000, "end_b": 15_200_000, "orientation": "-", "n_anchors": 180, "median_ks": 0.36},
            {"block_id": "W04", "chr_a": "Chr1", "start_a": 27_000_000, "end_a": 32_800_000, "chr_b": "Chr6", "start_b": 16_000_000, "end_b": 21_800_000, "orientation": "-", "n_anchors": 155, "median_ks": 0.33},
            {"block_id": "W05", "chr_a": "Chr2", "start_a": 1_200_000, "end_a": 8_200_000, "chr_b": "Chr7", "start_b": 1_000_000, "end_b": 7_400_000, "orientation": "+", "n_anchors": 190, "median_ks": 0.32},
            {"block_id": "W06", "chr_a": "Chr2", "start_a": 9_200_000, "end_a": 15_500_000, "chr_b": "Chr7", "start_b": 8_500_000, "end_b": 14_200_000, "orientation": "+", "n_anchors": 165, "median_ks": 0.35},
            {"block_id": "W07", "chr_a": "Chr2", "start_a": 19_000_000, "end_a": 25_200_000, "chr_b": "Chr4", "start_b": 15_500_000, "end_b": 21_200_000, "orientation": "+", "n_anchors": 170, "median_ks": 0.38},
            {"block_id": "W08", "chr_a": "Chr2", "start_a": 26_000_000, "end_a": 30_200_000, "chr_b": "Chr4", "start_b": 22_000_000, "end_b": 26_000_000, "orientation": "+", "n_anchors": 130, "median_ks": 0.37},
            {"block_id": "W09", "chr_a": "Chr3", "start_a": 1_500_000, "end_a": 8_000_000, "chr_b": "Chr8", "start_b": 1_500_000, "end_b": 7_800_000, "orientation": "-", "n_anchors": 175, "median_ks": 0.34},
            {"block_id": "W10", "chr_a": "Chr3", "start_a": 9_000_000, "end_a": 14_500_000, "chr_b": "Chr8", "start_b": 9_200_000, "end_b": 14_800_000, "orientation": "-", "n_anchors": 150, "median_ks": 0.36},
            {"block_id": "W11", "chr_a": "Chr3", "start_a": 17_500_000, "end_a": 23_200_000, "chr_b": "Chr4", "start_b": 1_500_000, "end_b": 7_000_000, "orientation": "+", "n_anchors": 165, "median_ks": 0.39},
            {"block_id": "W12", "chr_a": "Chr3", "start_a": 24_000_000, "end_a": 28_200_000, "chr_b": "Chr4", "start_b": 8_000_000, "end_b": 12_200_000, "orientation": "+", "n_anchors": 135, "median_ks": 0.35},
            {"block_id": "W13", "chr_a": "Chr1", "start_a": 3_500_000, "end_a": 7_500_000, "chr_b": "Chr3", "start_b": 4_500_000, "end_b": 8_200_000, "orientation": "+", "n_anchors": 78, "median_ks": 1.24},
            {"block_id": "W14", "chr_a": "Chr2", "start_a": 2_500_000, "end_a": 6_800_000, "chr_b": "Chr6", "start_b": 1_800_000, "end_b": 6_000_000, "orientation": "-", "n_anchors": 72, "median_ks": 1.32},
            {"block_id": "W15", "chr_a": "Chr4", "start_a": 6_000_000, "end_a": 10_500_000, "chr_b": "Chr7", "start_b": 13_500_000, "end_b": 18_200_000, "orientation": "+", "n_anchors": 68, "median_ks": 1.19},
            {"block_id": "W16", "chr_a": "Chr5", "start_a": 15_500_000, "end_a": 20_500_000, "chr_b": "Chr8", "start_b": 12_000_000, "end_b": 17_200_000, "orientation": "+", "n_anchors": 74, "median_ks": 1.28},
            {"block_id": "W17", "chr_a": "Chr1", "start_a": 22_000_000, "end_a": 26_200_000, "chr_b": "Chr7", "start_b": 15_000_000, "end_b": 19_200_000, "orientation": "+", "n_anchors": 64, "median_ks": 1.38},
            {"block_id": "W18", "chr_a": "Chr2", "start_a": 21_000_000, "end_a": 25_000_000, "chr_b": "Chr8", "start_b": 3_000_000, "end_b": 6_800_000, "orientation": "-", "n_anchors": 62, "median_ks": 1.22},
        ]
    )

    # 4. 4-Species Macro-Synteny demo
    def _mk_g(pref: str, cnts: list[int]) -> pd.DataFrame:
        return pd.DataFrame(
            [
                {"chr": f"Chr{ci}", "start": i * 45_000 + 10_000, "end": i * 45_000 + 18_000, "gene_id": f"{pref}_C{ci}_{i:04d}", "gene_idx_on_chr": i, "strand": "+"}
                for ci, ng in enumerate(cnts, start=1)
                for i in range(ng)
            ]
        )

    def _mk_b(specs: list[tuple[str, int, int, str, int, int, str, int]]) -> pd.DataFrame:
        return pd.DataFrame(
            [
                {"block_id": f"M{i:03d}", "chr_a": ca, "start_a": sa * 45_000 + 10_000, "end_a": ea * 45_000 + 18_000, "chr_b": cb, "start_b": sb * 45_000 + 10_000, "end_b": eb * 45_000 + 18_000, "orientation": ori, "n_anchors": na, "score": float(na * 50), "median_ks": 0.42}
                for i, (ca, sa, ea, cb, sb, eb, ori, na) in enumerate(specs, start=1)
            ]
        )

    mb0 = _mk_g("Rp", [580, 520, 490, 440, 390])
    mb1 = _mk_g("Ap", [500, 530, 450, 570, 400])
    mb2 = _mk_g("Mp", [560, 510, 440, 260, 390, 240])
    mb3 = _mk_g("Dm", [920, 520, 480, 450])
    mblk01 = _mk_b([("Chr1", 15, 550, "Chr4", 15, 545, "+", 380), ("Chr2", 20, 495, "Chr2", 25, 505, "-", 340), ("Chr3", 15, 465, "Chr1", 15, 475, "+", 310), ("Chr4", 15, 420, "Chr3", 15, 425, "+", 280), ("Chr5", 15, 370, "Chr5", 15, 375, "-", 250)])
    mblk12 = _mk_b([("Chr4", 15, 540, "Chr1", 15, 535, "+", 370), ("Chr2", 20, 505, "Chr2", 20, 490, "+", 335), ("Chr1", 15, 240, "Chr4", 15, 240, "+", 165), ("Chr1", 255, 470, "Chr6", 15, 225, "-", 150), ("Chr3", 15, 425, "Chr3", 15, 420, "+", 275), ("Chr5", 15, 375, "Chr5", 15, 370, "+", 245)])
    mblk23 = _mk_b([("Chr1", 15, 530, "Chr1", 15, 520, "+", 320), ("Chr5", 15, 365, "Chr1", 545, 895, "-", 210), ("Chr2", 20, 485, "Chr2", 20, 495, "+", 295), ("Chr4", 15, 235, "Chr3", 15, 235, "+", 140), ("Chr6", 15, 220, "Chr3", 250, 460, "-", 135), ("Chr3", 15, 415, "Chr4", 15, 425, "+", 250)])

    # 5. Multi-family 3-species Micro-Synteny demo (P450 + UGT + ABC)
    def _mk_loc(pref: str, names: Dict[int, str], n: int = 16) -> pd.DataFrame:
        st = ["+", "+", "-", "+", "+", "+", "+", "-", "+", "+", "+", "+", "-", "+", "-", "+"]
        return pd.DataFrame(
            [{"chr": "Chr1", "start": 100_000 + i * 6_200, "end": 100_000 + i * 6_200 + 3_900, "gene_id": names.get(i, f"{pref}_g{i:02d}"), "gene_idx_on_chr": i, "strand": st[i % len(st)]} for i in range(n)]
        )

    l0 = _mk_loc("Rp", {3: "UGT344A1", 4: "UGT344A2", 7: "CYP6CY1", 8: "CYP6CY2", 9: "CYP6CY3", 12: "ABCG1", 13: "ABCG2"})
    l1 = _mk_loc("Ap", {3: "ApUGT1", 4: "ApUGT2", 7: "ApCYP1", 8: "ApCYP2", 9: "ApCYP3", 12: "ApABC1", 13: "ApABC2"})
    l2 = _mk_loc("Dm", {3: "DmUgt1", 7: "DmCyp6a1", 9: "DmCyp6a2", 12: "DmAbcg1"})

    def _lnk(da: pd.DataFrame, db: pd.DataFrame, pairs: list[tuple[str, str, str]]) -> pd.DataFrame:
        ia, ib = da.set_index("gene_id"), db.set_index("gene_id")
        return pd.DataFrame(
            [{"block_id": "DETOX", "gene_a": ga, "chr_a": "Chr1", "start_a": int(ia.loc[ga, "start"]), "end_a": int(ia.loc[ga, "end"]), "gene_b": gb, "chr_b": "Chr1", "start_b": int(ib.loc[gb, "start"]), "end_b": int(ib.loc[gb, "end"]), "source": src} for ga, gb, src in pairs]
        )

    la01 = _lnk(l0, l1, [("Rp_g01", "Ap_g01", "seq"), ("UGT344A1", "ApUGT1", "seq"), ("UGT344A2", "ApUGT2", "seq"), ("Rp_g06", "Ap_g06", "seq"), ("CYP6CY1", "ApCYP1", "seq"), ("CYP6CY2", "ApCYP2", "3di"), ("CYP6CY3", "ApCYP3", "seq"), ("Rp_g11", "Ap_g11", "seq"), ("ABCG1", "ApABC1", "seq"), ("ABCG2", "ApABC2", "seq"), ("Rp_g15", "Ap_g15", "seq")])
    la12 = _lnk(l1, l2, [("Ap_g01", "Dm_g01", "seq"), ("ApUGT1", "DmUgt1", "seq"), ("Ap_g06", "Dm_g06", "seq"), ("ApCYP1", "DmCyp6a1", "3di"), ("ApCYP3", "DmCyp6a2", "3di"), ("Ap_g11", "Dm_g11", "seq"), ("ApABC1", "DmAbcg1", "seq"), ("Ap_g15", "Dm_g15", "seq")])

    # 6. Dual-mode Seq vs 3Di gain demo
    seq_b = blocks_df.iloc[:6].copy()
    hyb_b = blocks_df.copy()
    hyb_b["n_3di_anchors"] = [12, 8, 35, 18, 82, 22, 16, 28, 70, 30]

    return StudioDataset(
        species_a="R. padi",
        species_b="A. pisum",
        bed_a=bed_a,
        bed_b=bed_b,
        blocks=blocks_df,
        anchors=anchors_df,
        dup_genes=dup_genes,
        wgd_blocks=wgd_res.blocks_ks,
        wgd_peaks=wgd_res.peaks,
        circos_bed=circos_bed,
        circos_blocks=circos_blocks,
        multi_species=["R. padi", "A. pisum", "M. persicae", "D. melanogaster"],
        multi_beds=[mb0, mb1, mb2, mb3],
        multi_blocks=[mblk01, mblk12, mblk23],
        multi_micro_species=["R. padi", "A. pisum", "D. melanogaster"],
        multi_micro_beds=[l0, l1, l2],
        multi_micro_anchors=[la01, la12],
        seq_blocks=seq_b,
        hybrid_blocks=hyb_b,
    )
