"""Command-line interface for OmniSyn."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import List, Optional, Tuple

import pandas as pd

from omnisyn import __version__
from omnisyn.analysis.pan_synteny import (
    build_pan_synteny_matrix,
    compute_fractionation_bias,
    plot_fractionation_bias,
)
from omnisyn.analysis.syntenic_depth import compute_syntenic_depth, filter_blocks_by_quota, parse_quota
from omnisyn.analysis.wgd_gmm import fit_wgd_gmm, summarize_block_ks
from omnisyn.backends.seq_align import filter_hits_cscore_topk, load_m8_hits, run_sequence_search
from omnisyn.backends.struct_3di import (
    extract_unmatched_proteins_for_selective_3di,
    merge_seq_and_3di_hits,
    run_foldseek_3di_search,
    translate_pep_to_3di_offline,
)
from omnisyn.core.dag_chain import ChainConfig, run_dag_chaining
from omnisyn.core.dup_classify import classify_duplications
from omnisyn.core.kaks import compute_kaks_pairs
from omnisyn.io.gff_prep import load_bed, prep_genome
from omnisyn.plotting.style import THEMES, parse_color_overrides, set_active_theme
from omnisyn.plotting import (
    build_html_report,
    parse_genomic_region,
    parse_highlight_groups,
    plot_circos_wgd,
    plot_dual_mode_gain,
    plot_dup_ks_panel,
    plot_ks_dotplot,
    plot_macro_ribbon,
    plot_micro_locus,
    plot_multi_macro_ribbon,
    plot_multi_micro_locus,
    plot_syntenic_depth,
)


def _cmd_prep(args: argparse.Namespace) -> int:
    summary = prep_genome(
        gff_path=args.gff,
        outdir=args.outdir,
        species=args.species,
        pep_path=args.pep,
        cds_path=args.cds,
        genome_path=args.genome,
        min_pep_len=args.min_pep_len,
        prefix_species=args.prefix_species,
    )
    print(
        f"[omnisyn prep] {summary.species}: retained {summary.retained_genes}/"
        f"{summary.total_genes_in_gff} genes across {summary.chromosomes} chromosomes -> {args.outdir}"
    )
    return 0


from omnisyn.analysis.evidence import report as evidence_report


def _cmd_chain(args: argparse.Namespace) -> int:
    bed_a = load_bed(args.bed_a)
    is_self = bool(
        args.is_self
        or (args.bed_b is None)
        or (Path(args.bed_a).resolve() == Path(args.bed_b).resolve())
    )
    bed_b = bed_a if is_self else load_bed(args.bed_b)

    seq_raw=s3_raw=None
    if args.hits_3di and args.hits:
        seq_raw = load_m8_hits(args.hits, source="seq")
        s3_raw = load_m8_hits(args.hits_3di, source="3di")
        filtered_hits, _ = merge_seq_and_3di_hits(
            seq_raw,
            s3_raw,
            policy=args.hybrid_policy,
            seq_evalue=args.evalue,
            seq_cscore=args.cscore,
            seq_top_k=args.top_k,
            struct_evalue=args.evalue_3di,
            struct_cscore=args.cscore_3di,
            struct_top_k=args.top_k,
            is_self=is_self,
        )
    elif args.hits_3di:
        s3_raw = raw_hits = load_m8_hits(args.hits_3di, source="3di")
        filtered_hits = filter_hits_cscore_topk(
            raw_hits,
            evalue_cutoff=args.evalue_3di,
            cscore_cutoff=args.cscore_3di,
            top_k=args.top_k,
            is_self=is_self,
        )
    else:
        seq_raw = raw_hits = load_m8_hits(args.hits, source="seq")
        filtered_hits = filter_hits_cscore_topk(
            raw_hits,
            evalue_cutoff=args.evalue,
            cscore_cutoff=args.cscore,
            top_k=args.top_k,
            is_self=is_self,
        )

    cfg = ChainConfig(
        match_score=args.match_score,
        gap_penalty=args.gap_penalty,
        max_gap=args.max_gap,
        min_anchors=args.min_anchors,
        min_score=args.min_score,
        tandem_max_gap=args.tandem_max_gap,
        collapse_tandem=not args.no_collapse_tandem,
        is_self=is_self,
        self_diag_gap=args.self_diag_gap,
        n_permutations=args.permutations,
        adaptive_tandem=args.adaptive_tandem, auto_permutations=args.auto_permutations, tandem_competition=args.tandem_competition,
        tandem_overlap=args.tandem_overlap, tandem_peak=args.tandem_peak, competition_ratio=args.competition_ratio,
        fdr_threshold=args.fdr,
        seed=args.seed,
        threads=args.threads,
    )
    from omnisyn.project import audit_hits
    audit_hits(bed_a,bed_b,seq_raw,s3_raw)
    res = run_dag_chaining(bed_a, bed_b, filtered_hits, config=cfg, outdir=args.outdir)
    evidence_report(args.outdir,res.anchors,seq_raw,s3_raw,args,is_self)
    print(
        f"[omnisyn chain] {res.summary['n_retained_blocks']} retained blocks "
        f"({res.summary['n_retained_anchors']} anchors, {res.summary['calibration']}) "
        f"in {res.summary['elapsed_seconds']:.2f}s -> {args.outdir}"
    )
    return 0


def _cmd_dup(args: argparse.Namespace) -> int:
    bed = load_bed(args.bed)
    raw_hits = load_m8_hits(args.hits)
    self_anchors = pd.read_csv(args.anchors, sep="\t") if args.anchors else None
    outgroup_dfs: List[pd.DataFrame] = []
    if args.outgroup_anchors:
        for og_path in args.outgroup_anchors:
            outgroup_dfs.append(pd.read_csv(og_path, sep="\t"))

    res = classify_duplications(
        bed=bed,
        self_hits=raw_hits,
        self_anchors=self_anchors,
        outgroup_anchors=outgroup_dfs if outgroup_dfs else None,
        max_proximal_gap=args.max_proximal_gap,
        evalue_cutoff=args.evalue,
        outdir=args.outdir,
    )
    counts = res.summary["counts"]
    print(
        f"[omnisyn dup] Classified {res.summary['total_genes']} genes: "
        f"{json.dumps(counts, ensure_ascii=False)} -> {args.outdir}"
    )
    return 0


def _cmd_ks(args: argparse.Namespace) -> int:
    pairs_df = pd.read_csv(args.anchors, sep="\t")
    col_a = args.col_a
    col_b = args.col_b
    if col_a not in pairs_df.columns and "gene_1" in pairs_df.columns:
        col_a, col_b = "gene_1", "gene_2"

    kaks_res = compute_kaks_pairs(
        pairs_df=pairs_df,
        cds_a=args.cds_a,
        cds_b=args.cds_b,
        col_a=col_a,
        col_b=col_b,
        max_align_len=args.max_align_len,
        threads=args.threads,
        outdir=args.outdir,
    )
    print(
        f"[omnisyn ks] Computed Ka/Ks for {kaks_res.summary['valid_yn00_ks']}/"
        f"{kaks_res.summary['total_pairs']} pairs in {kaks_res.summary['elapsed_seconds']:.2f}s "
        f"(median Ks={kaks_res.summary['median_ks_yn00']})"
    )

    if args.blocks:
        blocks_df = pd.read_csv(args.blocks, sep="\t")
        blocks_ks = summarize_block_ks(
            blocks_df=blocks_df,
            anchors_kaks_df=kaks_res.table,
            ks_col=args.ks_col,
            ks_min=0.0,
            ks_max=args.ks_max,
        )
        wgd_res = fit_wgd_gmm(
            blocks_ks_df=blocks_ks,
            ks_col="median_ks",
            ks_min=args.ks_min,
            ks_max=args.ks_max,
            max_components=args.max_k,
            weight_by_anchors=args.weight_by_anchors,
            mu_rate=args.mu,
            outdir=args.outdir,
        )
        peaks_str = ", ".join(
            f"K{int(r.component_id)}={r.peak_ks:.3f}" for r in wgd_res.peaks.itertuples(index=False)
        )
        print(
            f"[omnisyn ks] WGD GMM (BIC best K={wgd_res.summary['best_k']}): "
            f"{peaks_str or 'no peaks'} -> {args.outdir}"
        )

    return 0


def _cmd_3di(args: argparse.Namespace) -> int:
    if args.translate_only:
        out_fa = translate_pep_to_3di_offline(
            pep_fa=args.pep_a,
            out_3di_fa=args.out,
            prostt5_dir=args.prostt5_dir,
            device=args.device,
            max_tokens_per_batch=args.max_tokens,
            max_seq_len=args.max_seq_len,
            precision=args.precision,
            overwrite=args.overwrite,
        )
        print(f"[omnisyn 3di] Translated protein FASTA to 3Di offline -> {out_fa}")
        return 0

    target = args.pep_b if args.pep_b else args.pep_a
    out_m8 = run_foldseek_3di_search(
        query_pep=args.pep_a,
        target_pep=target,
        out_m8=args.out,
        prostt5_model=args.prostt5_dir,
        query_struct=args.struct_a,
        target_struct=args.struct_b,
        evalue=args.evalue,
        max_seqs=args.max_seqs,
        threads=args.threads if args.threads > 0 else 8,
        sensitivity=args.sensitivity,
        alignment_type=args.alignment_type,
        use_gpu=not args.cpu,
        workdir=args.workdir,
    )
    print(f"[omnisyn 3di] Foldseek 3Di+AA search complete -> {out_m8}")
    return 0


def _cmd_blocks(args: argparse.Namespace) -> int:
    """Print a clean summary table of top synteny blocks so users can pick block_ids effortlessly."""
    blocks_p = Path(args.blocks) if args.blocks else None
    if blocks_p is None and args.run_dir:
        rd = Path(args.run_dir)
        for rel in ("05_ks/synteny_blocks_ks.tsv", "03_chain/synteny_blocks.tsv"):
            cand = rd / rel
            if cand.exists():
                blocks_p = cand
                break
    if blocks_p is None or not blocks_p.exists():
        raise FileNotFoundError("Provide --blocks or --run-dir containing synteny_blocks.tsv.")

    df = pd.read_csv(blocks_p, sep="\t")
    if args.min_anchors > 0 and "n_anchors" in df.columns:
        df = df[df["n_anchors"] >= args.min_anchors]
    if args.chr_a:
        df = df[df["chr_a"].astype(str) == str(args.chr_a)]
    df = df.sort_values(["n_anchors", "score"], ascending=[False, False]).head(args.top)

    header = f"{'block_id':<10} {'chr_a (Mb)':<22} {'chr_b (Mb)':<22} {'ori':>3} {'anc':>5} {'3di':>4} {'med_Ks':>7} {'FDR':>8}"
    print(header)
    print("-" * len(header))
    for r in df.itertuples(index=False):
        ra = f"{r.chr_a}:{r.start_a / 1e6:.2f}-{r.end_a / 1e6:.2f}"
        rb = f"{r.chr_b}:{r.start_b / 1e6:.2f}-{r.end_b / 1e6:.2f}"
        mks = getattr(r, "median_ks", float("nan"))
        mks_s = f"{mks:.3f}" if pd.notna(mks) else "NA"
        n3 = int(getattr(r, "n_3di_anchors", 0))
        fdr_s = f"{float(getattr(r, 'fdr', 0.0)):.2e}"
        print(f"{str(r.block_id):<10} {ra:<22} {rb:<22} {str(r.orientation):>3} {int(r.n_anchors):>5} {n3:>4} {mks_s:>7} {fdr_s:>8}")
    return 0


def _generate_plots_bundle(
    outdir: Path,
    bed_a: Optional[pd.DataFrame],
    bed_b: Optional[pd.DataFrame],
    blocks: Optional[pd.DataFrame],
    anchors: Optional[pd.DataFrame],
    dup_genes: Optional[pd.DataFrame],
    wgd_peaks: Optional[pd.DataFrame],
    seq_blocks: Optional[pd.DataFrame],
    hybrid_blocks: Optional[pd.DataFrame],
    species_a: str,
    species_b: str,
    plot_type: str,
    formats: List[str],
    block_id: Optional[str] = None,
    around_gene: Optional[str] = None,
    flank_genes: int = 8,
    region_a: Optional[Tuple[str, int, int]] = None,
    region_b: Optional[Tuple[str, int, int]] = None,
    chroms_a: Optional[List[str]] = None,
    chroms_b: Optional[List[str]] = None,
    color_by: str = "auto",
    min_anchors: int = 5,
    auto_order: bool = True,
    auto_flip: bool = True,
    flip_b: Optional[List[str]] = None,
    highlight_genes: Optional[List[str]] = None,
    highlight_groups: Optional[dict] = None,
    quota: Optional[str] = None,
    prefer_low_ks: bool = False,
    ref_chrom: Optional[str] = None,
    window_genes: int = 100,
    genome_fa: Optional[str] = None,
    repeat_track: Optional[str] = None,
    ks_vmax: float = 2.0,
    title: Optional[str] = None,
) -> List[Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    generated: List[Path] = []
    report_figs: List[Tuple[str, Path]] = []

    want = {plot_type} if plot_type != "all" else {"macro", "dotplot", "depth", "micro", "dup-ks", "gain", "report"}
    if "report" in want and "svg" not in formats:
        formats = list(formats) + ["svg"]

    # Optional --quota A:B block screening before rendering macro/dotplot/circos
    work_blocks = blocks
    if quota and bed_a is not None and bed_b is not None and blocks is not None and len(blocks) > 0:
        qa, qb = parse_quota(quota)
        work_blocks = filter_blocks_by_quota(
            bed_a, bed_b, blocks, quota_a=qa, quota_b=qb, prefer_low_ks=prefer_low_ks
        )

    if "macro" in want and bed_a is not None and bed_b is not None and work_blocks is not None and len(work_blocks) > 0:
        paths, _ = plot_macro_ribbon(
            bed_a, bed_b, work_blocks, outdir / "macro_synteny_ribbon",
            species_a=species_a, species_b=species_b, color_by=color_by,
            ks_vmax=ks_vmax, min_anchors_plot=min_anchors,
            chroms_a=chroms_a, chroms_b=chroms_b,
            auto_order=auto_order, auto_flip=auto_flip, flip_b=flip_b,
            formats=formats, title=title,
        )
        generated.extend(paths)
        report_figs.append(("Macro-synteny Ribbon", outdir / "macro_synteny_ribbon.svg"))

    if "dotplot" in want and bed_a is not None and bed_b is not None and work_blocks is not None and anchors is not None and len(anchors) > 0:
        sub_anc = anchors[anchors["block_id"].isin(set(work_blocks["block_id"]))] if quota else anchors
        paths, _ = plot_ks_dotplot(
            bed_a, bed_b, work_blocks, sub_anc, outdir / "ks_synteny_dotplot",
            species_a=species_a, species_b=species_b, ks_vmax=ks_vmax,
            auto_order=auto_order, formats=formats, title=title, chroms_a=chroms_a, chroms_b=chroms_b,
        )
        generated.extend(paths)
        report_figs.append(("Whole-Genome Synteny Dotplot", outdir / "ks_synteny_dotplot.svg"))

    if "depth" in want and bed_a is not None and bed_b is not None and work_blocks is not None and len(work_blocks) > 0:
        dres = compute_syntenic_depth(bed_a, bed_b, work_blocks, outdir=outdir)
        paths = plot_syntenic_depth(
            dres, outdir / "syntenic_depth_histogram",
            species_a=species_a, species_b=species_b, formats=formats, title=title,
        )
        generated.extend(paths)
        report_figs.append(("Syntenic Depth Distribution", outdir / "syntenic_depth_histogram.svg"))

    if "circos" in want and bed_a is not None and work_blocks is not None and len(work_blocks) > 0:
        paths = plot_circos_wgd(
            bed_a, work_blocks, outdir / "circos_wgd_synteny",
            species_name=species_a, genome_fa=genome_fa, repeat_track=repeat_track,
            color_by=color_by, ks_vmax=ks_vmax,
            min_anchors_plot=min_anchors, chroms=chroms_a, formats=formats, title=title,
        )
        generated.extend(paths)
        report_figs.append(("Circular Synteny & Gene Density", outdir / "circos_wgd_synteny.svg"))

    if "fractionation" in want and bed_a is not None and work_blocks is not None and anchors is not None and len(anchors) > 0:
        fres = compute_fractionation_bias(
            bed_a, work_blocks, anchors, ref_chrom=ref_chrom, window_genes=window_genes, outdir=outdir
        )
        paths = plot_fractionation_bias(
            fres, outdir / "subgenome_fractionation_bias", formats=formats, title=title,
        )
        generated.extend(paths)
        report_figs.append(("Chromosome retention", outdir / "subgenome_fractionation_bias.svg"))

    if "micro" in want and bed_a is not None and bed_b is not None and anchors is not None and len(anchors) > 0:
        paths = plot_micro_locus(
            bed_a, bed_b, anchors, outdir / "micro_synteny_locus",
            block_id=block_id, around_gene=around_gene, flank_genes=flank_genes,
            region_a=region_a, region_b=region_b,
            species_a=species_a, species_b=species_b,
            highlight_genes=highlight_genes, highlight_groups=highlight_groups,
            formats=formats, title=title,
        )
        generated.extend(paths)
        report_figs.append(("Local Micro-synteny Locus", outdir / "micro_synteny_locus.svg"))

    has_blk_ks = blocks is not None and "median_ks" in blocks.columns and len(blocks) > 0
    if "dup-ks" in want and (has_blk_ks or (dup_genes is not None and len(dup_genes) > 0)):
        paths = plot_dup_ks_panel(
            outdir / "wgd_duplication_panel",
            blocks_ks=blocks if has_blk_ks else None,
            wgd_peaks=wgd_peaks,
            dup_genes=dup_genes,
            species_name=species_a,
            formats=formats,
        )
        generated.extend(paths)
        report_figs.append(("Exploratory Ks Distribution & Gene Duplication Modes", outdir / "wgd_duplication_panel.svg"))

    if "gain" in want and seq_blocks is not None and hybrid_blocks is not None:
        paths = plot_dual_mode_gain(
            seq_blocks, hybrid_blocks, outdir / "dual_mode_3di_gain", formats=formats,
        )
        generated.extend(paths)
        report_figs.append(("Sequence vs 3Di/Hybrid Synteny Gain", outdir / "dual_mode_3di_gain.svg"))

    if "report" in want:
        kpis: List[Tuple[str, str]] = []
        if bed_a is not None:
            kpis.append((f"{species_a} Genes", f"{len(bed_a):,}"))
        if bed_b is not None and species_b != species_a:
            kpis.append((f"{species_b} Genes", f"{len(bed_b):,}"))
        if blocks is not None:
            kpis.append(("Synteny Blocks", f"{len(blocks):,}"))
        if anchors is not None:
            kpis.append(("Syntenic Anchors", f"{len(anchors):,}"))
        if wgd_peaks is not None and len(wgd_peaks) > 0:
            pk_txt = ", ".join(f"{r.peak_ks:.2f}" for r in wgd_peaks.itertuples(index=False))
            kpis.append(("Ks mixture means", pk_txt))

        tables = []
        if wgd_peaks is not None and len(wgd_peaks) > 0:
            headers = [c for c in wgd_peaks.columns if c != "estimated_age_mya"]
            rows = [[str(v) for v in row] for row in wgd_peaks[headers].values.tolist()]
            tables.append(("Exploratory Ks mixture (GMM-BIC)", headers, rows))

        html_path = build_html_report(
            outdir / "omnisyn_report.html",
            title=f"OmniSyn Report: {species_a} vs {species_b}",
            kpis=kpis,
            figures=report_figs,
            tables=tables,
        )
        generated.append(html_path)

    return generated


def _cmd_multi(args: argparse.Namespace) -> int:
    """One-command multi-species pipeline from ONLY (species, gff, genome/pep/cds) manifest."""
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    manifest_path = Path(args.manifest)
    if manifest_path.suffix.lower() in (".yml", ".yaml"):
        import yaml

        raw_cfg = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
        entries = raw_cfg["species"] if isinstance(raw_cfg, dict) and "species" in raw_cfg else raw_cfg
        mdf = pd.DataFrame(entries)
    else:
        mdf = pd.read_csv(manifest_path, sep="\t")

    if len(mdf) < 2:
        raise ValueError("Multi-species manifest must list at least 2 species.")
    if "species" not in mdf.columns or "gff" not in mdf.columns:
        raise ValueError("Manifest must contain at least 'species' and 'gff' columns (plus 'genome' or 'pep').")

    if mdf.species.isna().any() or mdf.species.astype(str).str.strip().duplicated().any() or (mdf.species.astype(str).str.strip()=='').any():
        raise ValueError("Missing or duplicate species / 物种名缺失或重复")
    from omnisyn.comparisons import plan, backend, prepared_hashes, reuse_plan, copy_pair
    schedule = plan(len(mdf), args.comparison)
    for files in (args.hits_list,args.hits_3di_list):
        if files and len(files)!=len(schedule):
            raise ValueError(f"Expected {len(schedule)} hit files / 请按比较顺序提供 {len(schedule)} 个比对表")
    base_dir = manifest_path.parent
    def _res_opt(val: object) -> Optional[Path]:
        if val is None or (isinstance(val, float) and pd.isna(val)) or str(val).strip() == "":
            return None
        p = Path(str(val).strip())
        return p if p.is_absolute() else (base_dir / p)

    n_threads = args.threads if args.threads > 0 else 4
    species_names: List[str] = []
    prep_dirs: List[Path] = []
    beds_dfs: List[pd.DataFrame] = []

    # Step 1: Prep all N species directly from raw GFF3 + Genome FASTA (or pep/cds)
    for idx, row in enumerate(mdf.itertuples(index=False)):
        sp = str(row.species).strip()
        safe_sp = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in sp)
        pdir = out / f"01_prep_{idx:02d}_{safe_sp}"
        prep_genome(
            gff_path=_res_opt(row.gff),  # type: ignore[arg-type]
            outdir=pdir,
            species=sp,
            pep_path=_res_opt(getattr(row, "pep", None)),
            cds_path=_res_opt(getattr(row, "cds", None)),
            genome_path=_res_opt(getattr(row, "genome", None)),
            min_pep_len=args.min_pep_len,
        )
        species_names.append(sp)
        prep_dirs.append(pdir)
        beds_dfs.append(load_bed(pdir / "genes.bed"))

    # Step 2: never pass the extra cross-track comparisons to adjacent-only analyses.
    fingerprints=[prepared_hashes(d) for d in prep_dirs]
    tools=backend(args)
    cache=reuse_plan(args,species_names,fingerprints,tools)
    reuse_count=sum(pair in cache for pair in schedule)
    print(f"[Comparisons] {len(schedule)} total / 复用 {reuse_count} · 新算 {len(schedule)-reuse_count}",flush=True)
    blocks_dfs: List[pd.DataFrame] = []
    anchors_dfs: List[pd.DataFrame] = []
    pair_meta: List[dict] = []

    pre_hits_seq = args.hits_list or []
    pre_hits_3di = args.hits_3di_list or []

    for pos,(i,j) in enumerate(schedule):
        sp_a, sp_b = species_names[i], species_names[j]
        pair_dir = out / f"02_pair_{i:02d}_{j:02d}"
        pair_dir.mkdir(parents=True, exist_ok=True)
        pair = dict(species_a=sp_a,species_b=sp_b)
        if (i,j) in cache:
            print(f"[Reuse] {pos+1}/{len(schedule)} {sp_a} / {sp_b}",flush=True)
            pair.update(copy_pair(cache[i,j],pair_dir), origin="reused")
            pair_meta.append(pair)
            if j==i+1:
                opts=dict(sep="\t",keep_default_na=False,na_values=[""],
                          dtype={k:str for k in ("chr_a","chr_b","gene_a","gene_b","block_id")})
                blocks_dfs.append(pd.read_csv(out/pair["blocks"],**opts))
                anchors_dfs.append(pd.read_csv(out/pair["anchors"],**opts))
            continue
        print(f"[Compute] {pos+1}/{len(schedule)} {sp_a} / {sp_b}",flush=True)
        pep_a = prep_dirs[i] / "representative.pep.fa"
        pep_b = prep_dirs[j] / "representative.pep.fa"

        seq_raw = None
        s3_raw = None
        if args.mode in ("seq", "hybrid"):
            if pos < len(pre_hits_seq) and pre_hits_seq[pos]:
                seq_p = Path(pre_hits_seq[pos])
            else:
                seq_p = pair_dir / "hits_seq.m8"
                run_sequence_search(
                    query_pep=pep_a,
                    target_pep=pep_b,
                    out_m8=seq_p,
                    aligner=args.aligner,
                    evalue=args.evalue,
                    max_target_seqs=max(10, args.top_k * 2),
                    threads=n_threads,
                    workdir=pair_dir / "_align_seq",
                )
            seq_raw = load_m8_hits(seq_p, source="seq")

        if args.mode in ("3di", "hybrid"):
            if pos < len(pre_hits_3di) and pre_hits_3di[pos]:
                s3_p = Path(pre_hits_3di[pos])
            else:
                s3_p = pair_dir / "hits_3di.m8"
                run_foldseek_3di_search(
                    query_pep=pep_a,
                    target_pep=pep_b,
                    out_m8=s3_p,
                    prostt5_model=args.prostt5_dir,
                    evalue=args.evalue_3di,
                    max_seqs=max(20, args.top_k * 4),
                    threads=n_threads,
                    use_gpu=not args.cpu,
                    workdir=pair_dir / "_align_3di",
                )
            s3_raw = load_m8_hits(s3_p, source="3di")

        from omnisyn.project import audit_hits
        audit_hits(beds_dfs[i],beds_dfs[j],seq_raw,s3_raw)
        print(f"[Chain] {pos+1}/{len(schedule)} {sp_a} / {sp_b}",flush=True)
        if args.mode == "seq":
            assert seq_raw is not None
            filt = filter_hits_cscore_topk(
                seq_raw, evalue_cutoff=args.evalue, cscore_cutoff=args.cscore, top_k=args.top_k, is_self=False
            )
        elif args.mode == "3di":
            assert s3_raw is not None
            filt = filter_hits_cscore_topk(
                s3_raw, evalue_cutoff=args.evalue_3di, cscore_cutoff=args.cscore_3di, top_k=args.top_k, is_self=False
            )
        else:
            assert seq_raw is not None and s3_raw is not None
            filt, _ = merge_seq_and_3di_hits(
                seq_raw,
                s3_raw,
                policy=args.hybrid_policy,
                seq_evalue=args.evalue,
                seq_cscore=args.cscore,
                seq_top_k=args.top_k,
                struct_evalue=args.evalue_3di,
                struct_cscore=args.cscore_3di,
                struct_top_k=args.top_k,
                is_self=False,
            )

        cfg = ChainConfig(
            max_gap=args.max_gap,
            min_anchors=args.min_anchors,
            min_score=args.min_score,
            tandem_max_gap=args.tandem_max_gap,
            collapse_tandem=not args.no_collapse_tandem,
            is_self=False,
            n_permutations=args.permutations,
            adaptive_tandem=args.adaptive_tandem, auto_permutations=args.auto_permutations, tandem_competition=args.tandem_competition,
            tandem_overlap=args.tandem_overlap, tandem_peak=args.tandem_peak, competition_ratio=args.competition_ratio,
            fdr_threshold=args.fdr,
            seed=args.seed,
            threads=args.threads,
        )
        chain_res = run_dag_chaining(beds_dfs[i], beds_dfs[j], filt, config=cfg, outdir=pair_dir / "chain")
        evidence_report(pair_dir/"chain",chain_res.anchors,seq_raw,s3_raw,args)
        blk_use = chain_res.blocks
        anc_use = chain_res.anchors
        blk_rel = str((pair_dir / "chain" / "synteny_blocks.tsv").relative_to(out))
        anc_rel = str((pair_dir / "chain" / "synteny_anchors.tsv").relative_to(out))

        cds_a_rep = prep_dirs[i] / "representative.cds.fa"
        cds_b_rep = prep_dirs[j] / "representative.cds.fa"
        if not args.skip_ks and cds_a_rep.exists() and cds_b_rep.exists() and len(chain_res.anchors) > 0:
            ks_dir = pair_dir / "ks"
            kaks_res = compute_kaks_pairs(
                pairs_df=chain_res.anchors,
                cds_a=cds_a_rep,
                cds_b=cds_b_rep,
                threads=args.threads,
                outdir=ks_dir,
            )
            blk_ks = summarize_block_ks(chain_res.blocks, kaks_res.table, ks_col="ks_yn00")
            blk_ks.to_csv(ks_dir / "synteny_blocks_ks.tsv", sep="\t", index=False)
            blk_use = blk_ks
            anc_use = kaks_res.table
            blk_rel = str((ks_dir / "synteny_blocks_ks.tsv").relative_to(out))
            anc_rel = str((ks_dir / "kaks_pairs.tsv").relative_to(out))

        if j==i+1:
            blocks_dfs.append(blk_use)
            anchors_dfs.append(anc_use)
        pair.update(origin="computed", blocks=blk_rel, anchors=anc_rel,
                    evidence=str((pair_dir/"chain/anchor_evidence.tsv").relative_to(out)))
        pair_meta.append(pair)

    # Save index metadata so `omnisyn plot --multi-dir <outdir>` needs ZERO .bed/.tsv paths!
    index_meta = {
        "species": species_names,
        "beds": [str((d / "genes.bed").relative_to(out)) for d in prep_dirs],
        "pairs": pair_meta,
        "comparison": args.comparison, "prepared": fingerprints, "backends": tools,
        "overview": "adjacent", "pan_matrix": "adjacent",
    }
    with open(out / "multi_index.json", "w", encoding="utf-8") as fh:
        json.dump(index_meta, fh, indent=2, ensure_ascii=False)

    # Automatically construct reference-anchored Pan-Synteny Orthogroup Matrix
    build_pan_synteny_matrix(
        beds=beds_dfs,
        anchors_list=anchors_dfs,
        species_names=species_names,
        outdir=out / "02_pan_synteny",
    )

    if args.plot:
        plot_dir = out / "03_plots"
        set_active_theme(theme=args.theme)
        plot_multi_macro_ribbon(
            beds=beds_dfs,
            blocks_list=blocks_dfs,
            species_names=species_names,
            out_prefix=plot_dir / "multi_species_macro_synteny",
            color_by=args.color_by if args.color_by != "auto" else "chrom",
            formats=["svg", "pdf"],
        )
        if args.around_gene:
            plot_multi_micro_locus(
                beds=beds_dfs,
                anchors_list=anchors_dfs,
                species_names=species_names,
                out_prefix=plot_dir / "multi_species_micro_synteny",
                around_gene=args.around_gene,
                flank_genes=args.flank_genes,
                highlight_genes=args.highlight_genes,
                formats=["svg", "pdf"],
            )

    print(
        f"[omnisyn multi] Complete ({len(species_names)} species, {args.mode} mode): "
        f"{' -> '.join(species_names)} -> {out}"
    )
    return 0


def _cmd_plot(args: argparse.Namespace) -> int:
    # Apply theme and optional CLI / YAML color overrides before rendering
    chrom_cols = [c.strip() for c in args.chrom_colors.split(",") if c.strip()] if args.chrom_colors else None
    set_active_theme(
        theme=args.theme,
        color_overrides=parse_color_overrides(args.colors),
        chrom_colors=chrom_cols,
        ks_cmap=args.cmap,
        palette_yaml=args.palette_yaml,
    )

    if args.outdir:
        out = Path(args.outdir)
    elif args.multi_dir:
        out = Path(args.multi_dir) / "03_plots"
    elif args.run_dir:
        out = Path(args.run_dir) / "06_plots"
    else:
        out = Path("omnisyn_plots")
    out.mkdir(parents=True, exist_ok=True)

    # Multi-species stacked macro or micro synteny modes (supports zero-file --multi-dir!)
    if args.type in ("multi-macro", "multi-micro"):
        if args.multi_dir:
            md = Path(args.multi_dir)
            idx_file = md / "multi_index.json"
            if not idx_file.exists():
                raise FileNotFoundError(f"multi_index.json not found in {md}. Run `omnisyn multi` first.")
            meta = json.loads(idx_file.read_text(encoding="utf-8"))
            from omnisyn.comparisons import indexed_pairs
            indexed_pairs(meta)
            overview = meta["pairs"][:len(meta["species"])-1]
            beds_paths = [str(md / p) for p in meta["beds"]]
            sp_names = args.species or meta["species"]
            blks_paths = [str(md / pr["blocks"]) for pr in overview]
            ancs_paths = [str(md / pr["anchors"]) for pr in overview]
        else:
            beds_paths = args.beds or []
            sp_names = args.species or [f"Sp{i + 1}" for i in range(len(beds_paths))]
            blks_paths = args.blocks_list or []
            ancs_paths = args.anchors_list or []

        if len(beds_paths) < 2:
            raise ValueError(f"--type {args.type} requires --multi-dir or at least 2 files via --beds.")
        beds_dfs = [load_bed(p) for p in beds_paths]

        if args.type == "multi-macro":
            if len(blks_paths) != len(beds_dfs) - 1:
                raise ValueError("--type multi-macro requires --multi-dir or N-1 files via --blocks-list.")
            blks_dfs = [pd.read_csv(p, sep="\t") for p in blks_paths]
            color_mode = "chrom" if args.color_by == "auto" else args.color_by
            paths, _ = plot_multi_macro_ribbon(
                beds=beds_dfs,
                blocks_list=blks_dfs,
                species_names=sp_names,
                out_prefix=out / "multi_species_macro_synteny",
                color_by=color_mode,
                highlight_chrom=args.highlight_chrom,
                ks_vmax=args.ks_vmax,
                min_anchors_plot=args.min_anchors,
                auto_order=not args.no_auto_order,
                auto_flip=not args.no_auto_flip,
                formats=args.formats,
                title=args.title,
            )
            print(f"[omnisyn plot] Generated {len(paths)} multi-species macro-synteny files -> {out}")
            return 0

        if len(ancs_paths) != len(beds_dfs) - 1:
            raise ValueError("--type multi-micro requires --multi-dir or N-1 files via --anchors-list.")
        ancs_dfs = [pd.read_csv(p, sep="\t") for p in ancs_paths]
        reg0 = parse_genomic_region(args.region_a) if args.region_a else None
        hl_groups = parse_highlight_groups(args.highlight_groups)
        paths = plot_multi_micro_locus(
            beds=beds_dfs,
            anchors_list=ancs_dfs,
            species_names=sp_names,
            out_prefix=out / "multi_species_micro_synteny",
            around_gene=args.around_gene,
            region_0=reg0,
            block_id_0=args.block_id,
            flank_genes=args.flank_genes,
            highlight_genes=args.highlight_genes,
            highlight_groups=hl_groups if hl_groups else None,
            auto_flip_tracks=not args.no_auto_flip,
            formats=args.formats,
            title=args.title,
        )
        print(f"[omnisyn plot] Generated {len(paths)} multi-species micro-synteny files -> {out}")
        return 0

    run_dir = Path(args.run_dir) if args.run_dir else None

    def _pick(explicit: Optional[str], *rel_candidates: str) -> Optional[Path]:
        if explicit:
            return Path(explicit)
        if run_dir is not None:
            for rel in rel_candidates:
                p = run_dir / rel
                if p.exists():
                    return p
        return None

    bed_a_p = _pick(args.bed_a, "01_prep_a/genes.bed")
    bed_b_p = _pick(args.bed_b, "01_prep_b/genes.bed", "01_prep_a/genes.bed")
    blocks_p = _pick(args.blocks, "05_ks/synteny_blocks_ks.tsv", "03_chain/synteny_blocks.tsv")
    anchors_p = _pick(args.anchors, "05_ks/kaks_pairs.tsv", "03_chain/synteny_anchors.tsv")
    dup_p = _pick(args.dup_genes, "04_dup/dup_genes.tsv")
    peaks_p = _pick(args.wgd_peaks, "05_ks/wgd_peaks.tsv")

    bed_a = load_bed(bed_a_p) if bed_a_p else None
    bed_b = load_bed(bed_b_p) if bed_b_p else bed_a
    blocks = pd.read_csv(blocks_p, sep="\t") if blocks_p else None
    anchors = pd.read_csv(anchors_p, sep="\t") if anchors_p else None
    dup_genes = pd.read_csv(dup_p, sep="\t") if dup_p else None
    wgd_peaks = pd.read_csv(peaks_p, sep="\t") if peaks_p else None
    seq_blocks = pd.read_csv(args.seq_blocks, sep="\t") if args.seq_blocks else None
    hybrid_blocks = pd.read_csv(args.hybrid_blocks, sep="\t") if args.hybrid_blocks else None

    reg_a = parse_genomic_region(args.region_a) if args.region_a else None
    reg_b = parse_genomic_region(args.region_b) if args.region_b else None
    chr_a_list = [x.strip() for x in args.chroms_a.split(",") if x.strip()] if args.chroms_a else None
    chr_b_list = [x.strip() for x in args.chroms_b.split(",") if x.strip()] if args.chroms_b else None
    flip_b_list = [x.strip() for x in args.flip_b.split(",") if x.strip()] if args.flip_b else None

    generated = _generate_plots_bundle(
        outdir=out,
        bed_a=bed_a,
        bed_b=bed_b,
        blocks=blocks,
        anchors=anchors,
        dup_genes=dup_genes,
        wgd_peaks=wgd_peaks,
        seq_blocks=seq_blocks,
        hybrid_blocks=hybrid_blocks,
        species_a=args.species_a,
        species_b=args.species_b,
        plot_type=args.type,
        formats=args.formats,
        block_id=args.block_id,
        around_gene=args.around_gene,
        flank_genes=args.flank_genes,
        region_a=reg_a,
        region_b=reg_b,
        chroms_a=chr_a_list,
        chroms_b=chr_b_list,
        color_by=args.color_by,
        min_anchors=args.min_anchors,
        auto_order=not args.no_auto_order,
        auto_flip=not args.no_auto_flip,
        flip_b=flip_b_list,
        highlight_genes=args.highlight_genes,
        highlight_groups=parse_highlight_groups(args.highlight_groups) or None,
        quota=args.quota,
        prefer_low_ks=args.prefer_low_ks,
        ref_chrom=args.ref_chrom,
        window_genes=args.window_genes,
        genome_fa=args.genome,
        repeat_track=args.repeat_track,
        ks_vmax=args.ks_vmax,
        title=args.title,
    )
    print(f"[omnisyn plot] Generated {len(generated)} files -> {out}")
    return 0


def _cmd_run(args: argparse.Namespace) -> int:
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    is_self = bool(args.is_self or args.gff_b is None)

    prep_a_dir = out / "01_prep_a"
    prep_genome(
        gff_path=args.gff_a,
        outdir=prep_a_dir,
        species=args.species_a,
        pep_path=args.pep_a,
        cds_path=args.cds_a,
        genome_path=args.genome_a,
        min_pep_len=args.min_pep_len,
    )

    if is_self:
        prep_b_dir = prep_a_dir
    else:
        prep_b_dir = out / "01_prep_b"
        prep_genome(
            gff_path=args.gff_b,
            outdir=prep_b_dir,
            species=args.species_b,
            pep_path=args.pep_b,
            cds_path=args.cds_b,
            genome_path=args.genome_b,
            min_pep_len=args.min_pep_len,
        )

    pep_a_rep = prep_a_dir / "representative.pep.fa"
    pep_b_rep = prep_b_dir / "representative.pep.fa"
    n_threads = args.threads if args.threads > 0 else 4

    seq_raw: Optional[pd.DataFrame] = None
    s3_raw: Optional[pd.DataFrame] = None
    selected=None

    if args.mode in ("seq", "hybrid"):
        if args.hits:
            seq_hits_path = Path(args.hits)
        else:
            seq_hits_path = out / "02_align_seq" / "hits_seq.m8"
            print("[Sequence] Protein search / 蛋白比对",flush=True)
            run_sequence_search(
                query_pep=pep_a_rep,
                target_pep=pep_b_rep,
                out_m8=seq_hits_path,
                aligner=args.aligner,
                evalue=args.evalue,
                max_target_seqs=max(10, args.top_k * 2),
                threads=n_threads,
                workdir=out / "02_align_seq",
            )
        seq_raw = load_m8_hits(seq_hits_path, source="seq")

    if args.mode in ("3di", "hybrid"):
        if args.hits_3di:
            s3_hits_path = Path(args.hits_3di)
        else:
            s3_work = out / "02_align_3di"
            s3_hits_path = s3_work / "hits_3di.m8"
            q_for_3di = pep_a_rep
            t_for_3di = pep_b_rep
            # Selective 3Di Rescue: in hybrid mode, skip ProstT5 for proteins already matched by 1D sequence!
            if (
                args.mode == "hybrid"
                and seq_raw is not None
                and args.selective_3di != "off"
                and args.struct_a is None
                and args.struct_b is None
            ):
                seq_filt_pre = filter_hits_cscore_topk(
                    seq_raw,
                    evalue_cutoff=args.evalue,
                    cscore_cutoff=args.cscore,
                    top_k=args.top_k,
                    is_self=is_self,
                )
                q_for_3di, t_for_3di, sel_stats = extract_unmatched_proteins_for_selective_3di(
                    pep_a_rep,
                    pep_b_rep,
                    seq_filt_pre,
                    outdir=s3_work,
                    selective_mode=args.selective_3di,
                    is_self=is_self,
                )
                print(
                    f"[omnisyn 3di] Selective 3Di ({args.selective_3di}): translating "
                    f"{sel_stats['n_selected_a']}/{sel_stats['n_total_a']} query proteins "
                    f"({sel_stats['reduction_pct_a']:.1f}% fewer query proteins)"
                )
            if not (args.struct_a or args.struct_b):
                from omnisyn.io.fasta import iter_fasta
                selected=tuple({key for key,_ in iter_fasta(f)} for f in (q_for_3di,t_for_3di))
            run_foldseek_3di_search(
                query_pep=q_for_3di,
                target_pep=t_for_3di,
                out_m8=s3_hits_path,
                prostt5_model=args.prostt5_dir,
                query_struct=args.struct_a,
                target_struct=args.struct_b,
                evalue=args.evalue_3di,
                max_seqs=max(20, args.top_k * 4),
                threads=n_threads,
                use_gpu=not args.cpu,
                workdir=s3_work,
            )
        s3_raw = load_m8_hits(s3_hits_path, source="3di")

    bed_a = load_bed(prep_a_dir / "genes.bed")
    bed_b = bed_a if is_self else load_bed(prep_b_dir / "genes.bed")

    from omnisyn.project import audit_hits
    audit_hits(bed_a,bed_b,seq_raw,s3_raw)
    print("[Chain] Chaining / 链化与统计",flush=True)
    hybrid_stats = None
    if args.mode == "seq":
        assert seq_raw is not None
        filtered_hits = filter_hits_cscore_topk(
            seq_raw,
            evalue_cutoff=args.evalue,
            cscore_cutoff=args.cscore,
            top_k=args.top_k,
            is_self=is_self,
        )
        raw_for_dup = seq_raw
    elif args.mode == "3di":
        assert s3_raw is not None
        filtered_hits = filter_hits_cscore_topk(
            s3_raw,
            evalue_cutoff=args.evalue_3di,
            cscore_cutoff=args.cscore_3di,
            top_k=args.top_k,
            is_self=is_self,
        )
        raw_for_dup = s3_raw
    else:
        assert seq_raw is not None and s3_raw is not None
        filtered_hits, hybrid_stats = merge_seq_and_3di_hits(
            seq_raw,
            s3_raw,
            policy=args.hybrid_policy,
            seq_evalue=args.evalue,
            seq_cscore=args.cscore,
            seq_top_k=args.top_k,
            struct_evalue=args.evalue_3di,
            struct_cscore=args.cscore_3di,
            struct_top_k=args.top_k,
            is_self=is_self,
        )
        raw_for_dup = filtered_hits

    chain_dir = out / "03_chain"
    cfg = ChainConfig(
        max_gap=args.max_gap,
        min_anchors=args.min_anchors,
        min_score=args.min_score,
        tandem_max_gap=args.tandem_max_gap,
        collapse_tandem=not args.no_collapse_tandem,
        is_self=is_self,
        n_permutations=args.permutations,
        adaptive_tandem=args.adaptive_tandem, auto_permutations=args.auto_permutations, tandem_competition=args.tandem_competition,
        tandem_overlap=args.tandem_overlap, tandem_peak=args.tandem_peak, competition_ratio=args.competition_ratio,
        fdr_threshold=args.fdr,
        seed=args.seed,
        threads=args.threads,
    )
    chain_res = run_dag_chaining(bed_a, bed_b, filtered_hits, config=cfg, outdir=chain_dir)

    reverse=None
    if args.verify_reverse:
        if is_self or args.reverse_hits or args.mode=='3di':
            raise ValueError("Use --verify-reverse for paired seq/hybrid without --reverse-hits")
        print("[Reverse] Checking partners / 反向序列验证",flush=True)
        rev_path=out/"02_reverse/hits.m8"
        run_sequence_search(query_pep=pep_b_rep,target_pep=pep_a_rep,out_m8=rev_path,
                            aligner=args.aligner,evalue=args.evalue,max_target_seqs=max(10,args.top_k*2),
                            threads=n_threads,workdir=rev_path.parent)
        reverse=load_m8_hits(rev_path)
        audit_hits(bed_b,bed_a,reverse)
    evidence_report(chain_dir,chain_res.anchors,seq_raw,s3_raw,args,is_self,reverse,selected)
    if hybrid_stats is not None:
        with open(chain_dir / "hybrid_fusion_stats.json", "w", encoding="utf-8") as fh:
            json.dump(hybrid_stats, fh, indent=2, ensure_ascii=False)

    dup_df = None
    if is_self:
        dup_dir = out / "04_dup"
        dup_res = classify_duplications(
            bed=bed_a,
            self_hits=raw_for_dup,
            self_anchors=chain_res.anchors,
            max_proximal_gap=args.max_proximal_gap,
            evalue_cutoff=args.evalue,
            outdir=dup_dir,
        )
        dup_df = dup_res.genes

    blocks_for_plot = chain_res.blocks
    anchors_for_plot = chain_res.anchors
    peaks_for_plot = None

    cds_a_rep = prep_a_dir / "representative.cds.fa"
    cds_b_rep = prep_b_dir / "representative.cds.fa"
    if cds_a_rep.exists() and cds_b_rep.exists() and len(chain_res.anchors) > 0:
        print("[Ks] Codon analysis / 密码子分析",flush=True)
        ks_dir = out / "05_ks"
        kaks_res = compute_kaks_pairs(
            pairs_df=chain_res.anchors,
            cds_a=cds_a_rep,
            cds_b=None if is_self else cds_b_rep,
            threads=args.threads,
            outdir=ks_dir,
        )
        blocks_ks = summarize_block_ks(chain_res.blocks, kaks_res.table, ks_col="ks_yn00")
        wgd_res = fit_wgd_gmm(
            blocks_ks,
            ks_col="median_ks",
            max_components=args.max_k,
            mu_rate=args.mu,
            outdir=ks_dir,
        )
        blocks_for_plot = wgd_res.blocks_ks
        anchors_for_plot = kaks_res.table
        peaks_for_plot = wgd_res.peaks

    if args.plot:
        _generate_plots_bundle(
            outdir=out / "06_plots",
            bed_a=bed_a,
            bed_b=bed_b,
            blocks=blocks_for_plot,
            anchors=anchors_for_plot,
            dup_genes=dup_df,
            wgd_peaks=peaks_for_plot,
            seq_blocks=None,
            hybrid_blocks=None,
            species_a=args.species_a,
            species_b=args.species_a if is_self else args.species_b,
            plot_type="all",
            formats=["svg", "pdf"],
        )

    print(
        f"[omnisyn run] Complete ({'self' if is_self else 'pairwise'} {args.mode} mode): "
        f"{chain_res.summary['n_retained_blocks']} blocks "
        f"({chain_res.summary['n_retained_anchors']} anchors) -> {out}"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="omnisyn",
        description="OmniSyn: Ultra-fast pure-Python + Numba synteny, duplication, Ka/Ks WGD, 3Di & plotting engine.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # --- prep ---
    p_prep = sub.add_parser("prep", help="Standardize GFF3 + FASTA into genes.bed and representative FASTAs.")
    p_prep.add_argument("--gff", required=True, help="Input GFF3 (plain or .gz).")
    p_prep.add_argument("--pep", default=None, help="Input protein FASTA (optional if --cds or --genome given).")
    p_prep.add_argument("--cds", default=None, help="Input CDS FASTA for codon consistency audit.")
    p_prep.add_argument("--genome", default=None, help="Input genome FASTA to extract CDS directly from GFF3.")
    p_prep.add_argument("--species", required=True, help="Short species name.")
    p_prep.add_argument("--outdir", required=True, help="Output directory.")
    p_prep.add_argument("--min-pep-len", type=int, default=20, help="Minimum protein length (default: 20).")
    p_prep.add_argument("--prefix-species", action="store_true", help="Prefix gene IDs with '<species>|'.")
    p_prep.set_defaults(func=_cmd_prep)

    # --- chain ---
    p_chain = sub.add_parser("chain", help="Run Numba DAG collinearity chaining with permutation FDR.")
    p_chain.add_argument("--bed-a", required=True, help="Standardized genes.bed for species A.")
    p_chain.add_argument("--bed-b", default=None, help="Standardized genes.bed for species B (omit for self-synteny).")
    p_chain.add_argument("--hits", default=None, help="Sequence tabular .m8 file.")
    p_chain.add_argument("--hits-3di", default=None, help="Optional 3Di structural tabular .m8 file (for 3di/hybrid).")
    p_chain.add_argument("--hybrid-policy", choices=["complement", "union"], default="complement")
    p_chain.add_argument("--outdir", required=True, help="Output directory.")
    p_chain.add_argument("--self", dest="is_self", action="store_true", help="Enable intra-species self-synteny mode.")
    p_chain.add_argument("--evalue", type=float, default=1e-5, help="Max sequence E-value cutoff (default: 1e-5).")
    p_chain.add_argument("--cscore", type=float, default=0.7, help="Min sequence C-score cutoff (default: 0.7).")
    p_chain.add_argument("--evalue-3di", type=float, default=1e-3, help="Max 3Di E-value cutoff (default: 1e-3).")
    p_chain.add_argument("--cscore-3di", type=float, default=0.5, help="Min 3Di C-score cutoff (default: 0.5).")
    p_chain.add_argument("--top-k", type=int, default=5, help="Max top hits per query (default: 5).")
    p_chain.add_argument("--match-score", type=float, default=50.0, help="Base match score per anchor (default: 50).")
    p_chain.add_argument("--gap-penalty", type=float, default=-1.0, help="Gap penalty per skipped gene (default: -1).")
    p_chain.add_argument("--max-gap", type=int, default=25, help="Max skipped genes between anchors (default: 25).")
    p_chain.add_argument("--min-anchors", type=int, default=5, help="Min anchor pairs per block (default: 5).")
    p_chain.add_argument("--min-score", type=float, default=200.0, help="Min chain score per block (default: 200).")
    p_chain.add_argument("--tandem-max-gap", type=int, default=2, help="Max rank gap for tandem collapse (default: 2).")
    p_chain.add_argument("--no-collapse-tandem", action="store_true", help="Disable tandem array collapse.")
    p_chain.add_argument("--self-diag-gap", type=int, default=5, help="Excluded self diagonal rank band (default: 5).")
    p_chain.add_argument("--permutations", type=int, default=200, help="Gene-order permutations for FDR (default: 200).")
    p_chain.add_argument("--fdr", type=float, default=0.01, help="Empirical FDR cutoff (default: 0.01).")
    p_chain.add_argument("--seed", type=int, default=42, help="Deterministic PRNG seed (default: 42).")
    p_chain.add_argument("--threads", type=int, default=0, help="Number of CPU threads (0 = auto).")
    p_chain.set_defaults(func=_cmd_chain)

    # --- dup ---
    p_dup = sub.add_parser("dup", help="Classify 6 mutually exclusive gene duplication modes.")
    p_dup.add_argument("--bed", required=True, help="Standardized genes.bed for the focal species.")
    p_dup.add_argument("--hits", required=True, help="Intra-species homology tabular .m8 file.")
    p_dup.add_argument("--anchors", default=None, help="Intra-species synteny_anchors.tsv for WGD genes.")
    p_dup.add_argument(
        "--outgroup-anchors",
        nargs="*",
        default=None,
        help="One or more focal-vs-outgroup synteny_anchors.tsv files for Transposed detection.",
    )
    p_dup.add_argument("--outdir", required=True, help="Output directory.")
    p_dup.add_argument("--max-proximal-gap", type=int, default=10, help="Max rank distance for Proximal (default: 10).")
    p_dup.add_argument("--evalue", type=float, default=1e-5, help="Max E-value for valid homologs (default: 1e-5).")
    p_dup.set_defaults(func=_cmd_dup)

    # --- ks ---
    p_ks = sub.add_parser("ks", help="Parallel NG86 & YN00 Ka/Ks calculation and GMM/BIC WGD peak dating.")
    p_ks.add_argument("--anchors", required=True, help="Anchor or pair TSV (e.g. synteny_anchors.tsv or dup_pairs.tsv).")
    p_ks.add_argument("--cds-a", required=True, help="CDS FASTA for species A (gene IDs matching --col-a).")
    p_ks.add_argument("--cds-b", default=None, help="CDS FASTA for species B (omit for intra-species).")
    p_ks.add_argument("--blocks", default=None, help="Optional synteny_blocks.tsv to aggregate block Ks & fit WGD GMM.")
    p_ks.add_argument("--col-a", default="gene_a", help="Gene A column name (default: gene_a).")
    p_ks.add_argument("--col-b", default="gene_b", help="Gene B column name (default: gene_b).")
    p_ks.add_argument("--ks-col", choices=["ks_yn00", "ks_ng86"], default="ks_yn00")
    p_ks.add_argument("--ks-min", type=float, default=0.02, help="Min block median Ks for WGD GMM (default: 0.02).")
    p_ks.add_argument("--ks-max", type=float, default=5.0, help="Max Ks retained (default: 5.0).")
    p_ks.add_argument("--max-k", type=int, default=5, help="Max GMM components for BIC selection (default: 5).")
    p_ks.add_argument("--weight-by-anchors", action="store_true", help="Weight GMM blocks by anchor count.")
    p_ks.add_argument("--mu", type=float, default=None, help="Optional synonymous rate (subs/site/yr) for MYA dating.")
    p_ks.add_argument("--max-align-len", type=int, default=2500, help="Max AA length for pairwise NW DP (default: 2500).")
    p_ks.add_argument("--threads", type=int, default=0, help="CPU threads (0 = auto).")
    p_ks.add_argument("--outdir", required=True, help="Output directory.")
    p_ks.set_defaults(func=_cmd_ks)

    # --- 3di ---
    p_3di = sub.add_parser("3di", help="Offline ProstT5 AA->3Di translation and Foldseek 3Di+AA structural search.")
    p_3di.add_argument("--pep-a", required=True, help="Query protein FASTA.")
    p_3di.add_argument("--pep-b", default=None, help="Target protein FASTA (omit for self-search or --translate-only).")
    p_3di.add_argument("--out", required=True, help="Output .m8 path (or .3di.fa when --translate-only is set).")
    p_3di.add_argument("--prostt5-dir", default=None, help="Local offline ProstT5 model path (or OMNISYN_PROSTT5_DIR).")
    p_3di.add_argument("--struct-a", default=None, help="Optional precomputed PDB/CIF directory or Foldseek DB prefix for query.")
    p_3di.add_argument("--struct-b", default=None, help="Optional precomputed PDB/CIF directory or Foldseek DB prefix for target.")
    p_3di.add_argument("--translate-only", action="store_true", help="Translate --pep-a to 3Di FASTA offline via HuggingFace.")
    p_3di.add_argument("--device", default="auto", help="Device for HuggingFace translation (auto/cuda/cpu).")
    p_3di.add_argument("--precision", choices=["bf16", "fp16", "fp32"], default="bf16")
    p_3di.add_argument("--max-tokens", type=int, default=12000)
    p_3di.add_argument("--max-seq-len", type=int, default=2048)
    p_3di.add_argument("--overwrite", action="store_true")
    p_3di.add_argument("--evalue", type=float, default=1e-3)
    p_3di.add_argument("--max-seqs", type=int, default=20)
    p_3di.add_argument("--sensitivity", type=float, default=7.5)
    p_3di.add_argument("--alignment-type", type=int, default=2)
    p_3di.add_argument("--cpu", action="store_true", help="Disable GPU in Foldseek ProstT5 createdb.")
    p_3di.add_argument("--threads", type=int, default=8)
    p_3di.add_argument("--workdir", default=None)
    p_3di.set_defaults(func=_cmd_3di)

    # --- blocks ---
    p_blk = sub.add_parser("blocks", help="List top synteny blocks with Mb coordinates to pick regions quickly.")
    p_blk.add_argument("--run-dir", default=None, help="Output directory from `omnisyn run`.")
    p_blk.add_argument("--blocks", default=None, help="Path to synteny_blocks.tsv or synteny_blocks_ks.tsv.")
    p_blk.add_argument("--chr-a", default=None, help="Filter by chromosome on species A.")
    p_blk.add_argument("--min-anchors", type=int, default=0, help="Filter blocks with >= N anchors.")
    p_blk.add_argument("--top", type=int, default=20, help="Number of top blocks to print (default: 20).")
    p_blk.set_defaults(func=_cmd_blocks)

    # --- plot ---
    p_plot = sub.add_parser("plot", help="Render publication-grade SVG/PDF figures and offline HTML report.")
    p_plot.add_argument(
        "--type",
        choices=[
            "all", "macro", "multi-macro", "dotplot", "depth", "circos",
            "fractionation", "micro", "multi-micro", "dup-ks", "gain", "report",
        ],
        default="all",
        help="Figure type to render (default: all).",
    )
    p_plot.add_argument("--run-dir", default=None, help="Output directory from `omnisyn run` (auto-discovers inputs).")
    p_plot.add_argument("--multi-dir", default=None, help="Output directory from `omnisyn multi` (zero .bed/.tsv needed!).")
    p_plot.add_argument("--bed-a", default=None, help="genes.bed for species A.")
    p_plot.add_argument("--bed-b", default=None, help="genes.bed for species B.")
    p_plot.add_argument("--blocks", default=None, help="synteny_blocks.tsv or synteny_blocks_ks.tsv.")
    p_plot.add_argument("--anchors", default=None, help="synteny_anchors.tsv or kaks_pairs.tsv.")
    p_plot.add_argument("--beds", nargs="+", default=None, help="Ordered genes.bed list for multi-macro / multi-micro.")
    p_plot.add_argument("--blocks-list", nargs="+", default=None, help="N-1 pairwise synteny_blocks.tsv for multi-macro.")
    p_plot.add_argument("--anchors-list", nargs="+", default=None, help="N-1 pairwise synteny_anchors.tsv for multi-micro.")
    p_plot.add_argument("--species", nargs="+", default=None, help="Species names matching --beds for multi-species plots.")
    p_plot.add_argument("--dup-genes", default=None, help="dup_genes.tsv.")
    p_plot.add_argument("--wgd-peaks", default=None, help="wgd_peaks.tsv.")
    p_plot.add_argument("--seq-blocks", default=None, help="Sequence-only synteny_blocks.tsv (for --type gain).")
    p_plot.add_argument("--hybrid-blocks", default=None, help="Hybrid/3Di synteny_blocks.tsv (for --type gain).")
    p_plot.add_argument("--species-a", default="Species A")
    p_plot.add_argument("--species-b", default="Species B")
    p_plot.add_argument("--block-id", default=None, help="Specific block_id to zoom in for --type micro / multi-micro.")
    p_plot.add_argument("--around-gene", default=None, help="Focal gene ID to auto-center micro-synteny (no coordinates needed!).")
    p_plot.add_argument("--flank-genes", type=int, default=8, help="Number of flanking genes on each side of --around-gene (default: 8).")
    p_plot.add_argument("--region-a", default=None, help="Human-readable region on species A, e.g. 'Chr1:1.2Mb-1.5Mb'.")
    p_plot.add_argument("--region-b", default=None, help="Optional region on species B, e.g. 'Chr4:200kb-350kb'.")
    p_plot.add_argument("--chroms-a", default=None, help="Comma-separated chromosomes to keep on species A (e.g. 'Chr1,Chr2,Chr4').")
    p_plot.add_argument("--chroms-b", default=None, help="Comma-separated chromosomes to keep on species B.")
    p_plot.add_argument("--color-by", choices=["auto", "ks", "orientation", "chrom"], default="auto")
    p_plot.add_argument("--highlight-chrom", default=None, help="Top-track chromosome to spotlight in multi-macro.")
    p_plot.add_argument("--min-anchors", type=int, default=5, help="Minimum anchors per block to draw (default: 5).")
    p_plot.add_argument("--no-auto-order", action="store_true", help="Keep original natural chromosome order.")
    p_plot.add_argument("--no-auto-flip", action="store_true", help="Disable automatic orientation flipping.")
    p_plot.add_argument("--flip-b", default=None, help="Comma-separated Track B chromosomes to manually flip.")
    p_plot.add_argument("--highlight-genes", nargs="*", default=None, help="Gene IDs to highlight in micro / multi-micro.")
    p_plot.add_argument("--highlight-groups", default=None, help="Multi-family color groups: 'P450:g1,g2;UGT:g3,g4'.")
    p_plot.add_argument("--quota", default=None, help="Enforce syntenic depth quota screening (e.g. '1:1' or '1:2').")
    p_plot.add_argument("--prefer-low-ks", action="store_true", help="Prioritize youngest (lowest Ks) blocks during --quota screening.")
    p_plot.add_argument("--ref-chrom", default=None, help="Reference chromosome for --type fractionation.")
    p_plot.add_argument("--window-genes", type=int, default=100, help="Sliding window size (genes) for --type fractionation.")
    p_plot.add_argument("--genome", default=None, help="Optional genome FASTA for Circos GC% content track.")
    p_plot.add_argument("--repeat-track", default=None, help="Optional RepeatMasker .gff/.out or BED for Circos TE density track.")
    p_plot.add_argument("--ks-vmax", type=float, default=2.0)
    p_plot.add_argument("--theme", choices=list(THEMES.keys()), default="default", help="Built-in journal color theme (default: default).")
    p_plot.add_argument("--cmap", default=None, help="Continuous Matplotlib colormap for Ks (e.g. viridis_r, plasma_r, RdYlBu_r, coolwarm).")
    p_plot.add_argument("--colors", default=None, help="Override individual colors: 'collinear=#0077B6,inverted=#D62828,highlight=#FF6B00'.")
    p_plot.add_argument("--chrom-colors", default=None, help="Comma-separated custom hex palette for chromosomes in macro/multi-macro.")
    p_plot.add_argument("--palette-yaml", default=None, help="Optional YAML file defining palette/chrom_colors/ks_cmap for paper-wide consistency.")
    p_plot.add_argument("--title", default=None, help="Custom figure title.")
    p_plot.add_argument("--formats", nargs="+", default=["svg", "pdf"], help="Output formats (default: svg pdf).")
    p_plot.add_argument("--outdir", default=None, help="Output plot directory.")
    p_plot.set_defaults(func=_cmd_plot)

    # --- multi ---
    p_multi = sub.add_parser(
        "multi",
        help="One-command multi-species (N >= 2) pipeline starting ONLY from GFF3 + Genome FASTA manifest.",
    )
    p_multi.add_argument("--manifest", required=True, help="3-column TSV or YAML listing species, gff, genome (or pep/cds).")
    p_multi.add_argument("--mode", choices=["seq", "3di", "hybrid"], default="seq")
    p_multi.add_argument("--outdir", required=True, help="Output directory.")
    p_multi.add_argument("--comparison",choices=["adjacent","all"],default="adjacent",
                         help="Adjacent pairs first; all adds remaining i<j pairs in manifest order.")
    p_multi.add_argument("--reuse-from",help="Verified previous multi directory; write only into a fresh output.")
    p_multi.add_argument("--aligner", choices=["auto", "diamond", "mmseqs", "blastp"], default="auto")
    p_multi.add_argument("--hits-list", nargs="*", default=None, help="Optional one per scheduled pair: precomputed sequence .m8 files.")
    p_multi.add_argument("--hits-3di-list", nargs="*", default=None, help="Optional one per scheduled pair: precomputed 3Di .m8 files.")
    p_multi.add_argument("--hybrid-policy", choices=["complement", "union"], default="complement")
    p_multi.add_argument("--prostt5-dir", default=None)
    p_multi.add_argument("--cpu", action="store_true")
    p_multi.add_argument("--skip-ks", action="store_true", help="Skip automatic Ka/Ks calculation.")
    p_multi.add_argument("--plot", action="store_true", help="Render multi-species macro (& optional micro) SVG/PDF plots.")
    p_multi.add_argument("--theme", choices=list(THEMES.keys()), default="default")
    p_multi.add_argument("--color-by", choices=["auto", "chrom", "ks", "orientation"], default="auto")
    p_multi.add_argument("--around-gene", default=None, help="Optional focal gene on Species 1 to also render multi-micro plot.")
    p_multi.add_argument("--flank-genes", type=int, default=6)
    p_multi.add_argument("--highlight-genes", nargs="*", default=None)
    p_multi.add_argument("--min-pep-len", type=int, default=20)
    p_multi.add_argument("--evalue", type=float, default=1e-5)
    p_multi.add_argument("--cscore", type=float, default=0.7)
    p_multi.add_argument("--evalue-3di", type=float, default=1e-3)
    p_multi.add_argument("--cscore-3di", type=float, default=0.5)
    p_multi.add_argument("--top-k", type=int, default=5)
    p_multi.add_argument("--max-gap", type=int, default=25)
    p_multi.add_argument("--min-anchors", type=int, default=5)
    p_multi.add_argument("--min-score", type=float, default=200.0)
    p_multi.add_argument("--tandem-max-gap", type=int, default=2)
    p_multi.add_argument("--no-collapse-tandem", action="store_true")
    p_multi.add_argument("--permutations", type=int, default=200)
    p_multi.add_argument("--fdr", type=float, default=0.01)
    p_multi.add_argument("--seed", type=int, default=42)
    p_multi.add_argument("--threads", type=int, default=0)
    p_multi.set_defaults(func=_cmd_multi)

    # --- gui ---
    p_gui = sub.add_parser("gui", help="Launch OmniSyn Studio (native PySide6 Windows/Desktop GUI).")
    p_gui.set_defaults(func=lambda _args: _cmd_gui())

    # --- run ---
    p_run = sub.add_parser("run", help="One-command end-to-end OmniSyn pipeline (seq/3di/hybrid + Ka/Ks + plots).")
    p_run.add_argument("--mode", choices=["seq", "3di", "hybrid"], default="seq", help="Homology mode (default: seq).")
    p_run.add_argument("--gff-a", required=True, help="GFF3 for species A.")
    p_run.add_argument("--pep-a", default=None, help="Protein FASTA for species A.")
    p_run.add_argument("--cds-a", default=None, help="Optional CDS FASTA for species A (enables automatic Ka/Ks).")
    p_run.add_argument("--genome-a", default=None, help="Optional genome FASTA for species A.")
    p_run.add_argument("--species-a", default="spA", help="Species A label (default: spA).")
    p_run.add_argument("--gff-b", default=None, help="GFF3 for species B (omit only with --self).")
    p_run.add_argument("--pep-b", default=None, help="Protein FASTA for species B.")
    p_run.add_argument("--cds-b", default=None, help="Optional CDS FASTA for species B.")
    p_run.add_argument("--genome-b", default=None, help="Optional genome FASTA for species B.")
    p_run.add_argument("--species-b", default="spB", help="Species B label (default: spB).")
    p_run.add_argument("--self", dest="is_self", action="store_true", help="Force intra-species self-synteny mode.")
    p_run.add_argument("--hits", default=None, help="Optional precomputed sequence .m8 file.")
    p_run.add_argument("--hits-3di", default=None, help="Optional precomputed 3Di .m8 file.")
    p_run.add_argument("--hybrid-policy", choices=["complement", "union"], default="complement")
    p_run.add_argument(
        "--selective-3di",
        choices=["both", "query", "off"],
        default="both",
        help="In hybrid mode, translate only proteins lacking 1D seq hits (default: both; 2-4x faster on CPU/GPU).",
    )
    p_run.add_argument("--struct-a", default=None, help="Optional precomputed PDB/CIF directory or Foldseek DB for species A.")
    p_run.add_argument("--struct-b", default=None, help="Optional precomputed PDB/CIF directory or Foldseek DB for species B.")
    p_run.add_argument("--prostt5-dir", default=None, help="Local offline ProstT5 model path for 3di/hybrid mode.")
    p_run.add_argument("--cpu", action="store_true", help="Disable GPU for Foldseek ProstT5.")
    p_run.add_argument("--aligner", choices=["auto", "diamond", "mmseqs", "blastp"], default="auto")
    p_run.add_argument("--outdir", required=True, help="Output directory.")
    p_run.add_argument("--plot", action="store_true", help="Automatically render all SVG/PDF figures & HTML report.")
    p_run.add_argument("--min-pep-len", type=int, default=20)
    p_run.add_argument("--evalue", type=float, default=1e-5)
    p_run.add_argument("--cscore", type=float, default=0.7)
    p_run.add_argument("--evalue-3di", type=float, default=1e-3)
    p_run.add_argument("--cscore-3di", type=float, default=0.5)
    p_run.add_argument("--top-k", type=int, default=5)
    p_run.add_argument("--max-gap", type=int, default=25)
    p_run.add_argument("--min-anchors", type=int, default=5)
    p_run.add_argument("--min-score", type=float, default=200.0)
    p_run.add_argument("--tandem-max-gap", type=int, default=2)
    p_run.add_argument("--no-collapse-tandem", action="store_true")
    p_run.add_argument("--max-proximal-gap", type=int, default=10)
    p_run.add_argument("--max-k", type=int, default=5)
    p_run.add_argument("--mu", type=float, default=None)
    p_run.add_argument("--permutations", type=int, default=200)
    p_run.add_argument("--fdr", type=float, default=0.01)
    p_run.add_argument("--seed", type=int, default=42)
    p_run.add_argument("--threads", type=int, default=0)
    for cmd in (p_run,p_chain):
        cmd.add_argument('--diagnostics',help='Independent bidirectional hit/domain TSV')
        cmd.add_argument('--reverse-hits',help='B-to-A sequence matches (m8)')
    p_run.add_argument('--verify-reverse',action='store_true',help='Run B-to-A sequence check')
    for cmd in (p_run,p_chain,p_multi):
        cmd.add_argument('--tandem-overlap',type=float,default=2/3,help='Adaptive minimum Jaccard (0,1]')
        cmd.add_argument('--tandem-peak',type=float,default=1.1,help='Adaptive peak score ratio [1,10]')
        cmd.add_argument('--competition-ratio',type=float,default=1.1,help='Local veto score ratio [1,10]')
        cmd.add_argument('--tandem-competition',action='store_true',help='Veto locally dominated cross-hits (requires --adaptive-tandem)')
        cmd.add_argument('--adaptive-tandem',action='store_true',help='Cross-genome partner-profile collapse')
        cmd.add_argument('--auto-permutations',action='store_true',help='Check stability up to --permutations (suggest 10000)')
    from omnisyn.analysis.learn_tandem import train
    fitter=sub.add_parser('learn-tandem',help='Fit local merge thresholds on labelled training families')
    fitter.add_argument('--training',required=True)
    fitter.add_argument('--model',required=True)
    fitter.set_defaults(func=train)
    from omnisyn.analysis.calibrate import calibrate
    cal=sub.add_parser('calibrate',help='Audit grades against independently labelled pairs')
    for key in ('evidence','labels','outdir'):
        cal.add_argument('--'+key,required=True)
    cal.set_defaults(func=calibrate)
    p_run.set_defaults(func=_cmd_run)

    return parser


def _cmd_gui() -> int:
    from omnisyn.gui.studio import launch_studio

    return launch_studio()


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command in ('run','multi'):
        from omnisyn.project import execute
        return execute(args, sys.argv[1:] if argv is None else argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
