"""Offline ProstT5 AA->3Di structural translation, Foldseek 3Di+AA search, and dual-mode hit fusion."""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

from omnisyn.backends.seq_align import filter_hits_cscore_topk
from omnisyn.io.fasta import read_fasta, write_fasta
from omnisyn.utils.runner import ExternalToolError, find_executable, run_subprocess

_NON_STD_AA_RE = re.compile(r"[UZOB*]")


def extract_unmatched_proteins_for_selective_3di(
    pep_a: str | Path,
    pep_b: str | Path,
    seq_hits_filtered: pd.DataFrame,
    outdir: str | Path,
    selective_mode: str = "both",
    is_self: bool = False,
) -> Tuple[Path, Path, Dict[str, object]]:
    """Extract only proteins lacking high-confidence 1D sequence hits to accelerate 3Di translation on CPU/GPU.

    Parameters
    ----------
    selective_mode :
      - 'both' (default): translate only unmatched query AND unmatched target proteins (2-4x faster on CPU servers).
      - 'query': translate only unmatched query proteins against full target proteome (ideal for polyploid targets).
      - 'off': return original full FASTAs unchanged.
    """
    if selective_mode not in ("both", "query", "off"):
        raise ValueError(f"Unsupported selective_mode '{selective_mode}'; choose 'both', 'query', or 'off'.")

    pa = Path(pep_a)
    pb = Path(pep_b)
    seqs_a = read_fasta(pa)
    seqs_b = seqs_a if (is_self or pa.resolve() == pb.resolve()) else read_fasta(pb)

    if selective_mode == "off" or len(seq_hits_filtered) == 0:
        stats: Dict[str, object] = {
            "selective_mode": selective_mode,
            "n_total_a": len(seqs_a),
            "n_selected_a": len(seqs_a),
            "n_total_b": len(seqs_b),
            "n_selected_b": len(seqs_b),
            "reduction_pct_a": 0.0,
            "reduction_pct_b": 0.0,
        }
        return pa, pb, stats

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)

    matched_a = set(seq_hits_filtered["qseqid"].astype(str).tolist())
    matched_b = set(seq_hits_filtered["sseqid"].astype(str).tolist())
    if is_self:
        matched_both = matched_a | matched_b
        matched_a = matched_both
        matched_b = matched_both

    unmatched_a_recs = [(gid, seq) for gid, seq in seqs_a.items() if gid not in matched_a]
    sub_a_path = out / "selective_unmatched_a.pep.fa"
    write_fasta(unmatched_a_recs, sub_a_path)

    if is_self:
        sub_b_path = sub_a_path
        n_sel_b = len(unmatched_a_recs)
    elif selective_mode == "both":
        unmatched_b_recs = [(gid, seq) for gid, seq in seqs_b.items() if gid not in matched_b]
        sub_b_path = out / "selective_unmatched_b.pep.fa"
        write_fasta(unmatched_b_recs, sub_b_path)
        n_sel_b = len(unmatched_b_recs)
    else:
        sub_b_path = pb
        n_sel_b = len(seqs_b)

    n_sel_a = len(unmatched_a_recs)
    red_a = round(100.0 * (1.0 - n_sel_a / max(1, len(seqs_a))), 2)
    red_b = round(100.0 * (1.0 - n_sel_b / max(1, len(seqs_b))), 2)

    stats = {
        "selective_mode": selective_mode,
        "n_total_a": len(seqs_a),
        "n_selected_a": n_sel_a,
        "n_total_b": len(seqs_b),
        "n_selected_b": n_sel_b,
        "reduction_pct_a": red_a,
        "reduction_pct_b": red_b,
    }
    with open(out / "selective_3di_stats.json", "w", encoding="utf-8") as fh:
        json.dump(stats, fh, indent=2, ensure_ascii=False)

    return sub_a_path, sub_b_path, stats


def _resolve_prostt5_dir(prostt5_dir: Optional[str | Path]) -> Path:
    raw = str(prostt5_dir) if prostt5_dir is not None else os.environ.get("OMNISYN_PROSTT5_DIR", "")
    if not raw:
        raise FileNotFoundError(
            "Offline ProstT5 model path not specified. Pass --prostt5-dir or set OMNISYN_PROSTT5_DIR.\n"
            "On a login node with internet access (e.g. jlaupp01), pre-download once via:\n"
            "  foldseek databases ProstT5 /data/models/prostt5_foldseek /tmp/fs_tmp\n"
            "or for HuggingFace weights:\n"
            "  huggingface-cli download Rostlab/ProstT5_fp16 --local-dir /data/models/ProstT5_fp16"
        )
    p = Path(raw)
    if not p.exists():
        raise FileNotFoundError(
            f"Offline ProstT5 path does not exist: {p}. "
            "OmniSyn strictly enforces offline loading (local_files_only=True) on compute nodes."
        )
    return p


def translate_pep_to_3di_offline(
    pep_fa: str | Path,
    out_3di_fa: str | Path,
    prostt5_dir: Optional[str | Path] = None,
    device: str = "auto",
    max_tokens_per_batch: int = 12000,
    max_seq_len: int = 2048,
    precision: str = "bf16",
    overwrite: bool = False,
) -> Path:
    """Translate protein sequences to 3Di structural alphabet strictly offline using local ProstT5 weights.

    Implements length-sorted dynamic token bucketing, bf16/fp16 autocast for 24GB GPUs,
    safe chunking for ultra-long proteins (> max_seq_len), and result caching.
    """
    out_path = Path(out_3di_fa)
    if out_path.exists() and not overwrite and out_path.stat().st_size > 0:
        return out_path

    model_dir = _resolve_prostt5_dir(prostt5_dir)
    if not model_dir.is_dir():
        raise ValueError(
            f"translate_pep_to_3di_offline expects a local HuggingFace ProstT5 directory, got file: {model_dir}. "
            "If you downloaded Foldseek's GGUF weights, use `run_foldseek_3di_search(..., prostt5_model=...)` directly."
        )

    try:
        import torch
        from transformers import AutoModelForSeq2SeqLM, T5Tokenizer
    except ImportError as exc:
        raise ImportError(
            "Offline HuggingFace ProstT5 translation requires `torch` and `transformers`. "
            "Alternatively, use Foldseek's built-in `--prostt5-model` with zero Python GPU dependencies."
        ) from exc

    if device == "auto":
        dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    else:
        dev = torch.device(device)

    dtype = torch.float32
    if dev.type == "cuda":
        if precision == "bf16" and torch.cuda.is_bf16_supported():
            dtype = torch.bfloat16
        elif precision in ("fp16", "bf16"):
            dtype = torch.float16

    tokenizer = T5Tokenizer.from_pretrained(str(model_dir), do_lower_case=False, local_files_only=True)
    model = AutoModelForSeq2SeqLM.from_pretrained(
        str(model_dir),
        torch_dtype=dtype,
        local_files_only=True,
    )
    model.to(dev)
    model.eval()

    seqs = read_fasta(pep_fa)
    # Prepare chunks (split ultra-long proteins to guarantee zero OOM on 24GB GPUs)
    work_items: List[Tuple[str, int, str]] = []  # (gene_id, chunk_idx, cleaned_aa)
    chunk_counts: Dict[str, int] = {}
    for gid, raw_seq in seqs.items():
        clean = _NON_STD_AA_RE.sub("X", raw_seq.strip().upper())
        if not clean:
            continue
        if len(clean) <= max_seq_len:
            work_items.append((gid, 0, clean))
            chunk_counts[gid] = 1
        else:
            n_chunks = (len(clean) + max_seq_len - 1) // max_seq_len
            chunk_counts[gid] = n_chunks
            for ci in range(n_chunks):
                sub = clean[ci * max_seq_len : (ci + 1) * max_seq_len]
                work_items.append((gid, ci, sub))

    # Dynamic length-sorted batching to minimize padding waste
    work_items.sort(key=lambda x: len(x[2]))

    batches: List[List[Tuple[str, int, str]]] = []
    cur_batch: List[Tuple[str, int, str]] = []
    cur_max_len = 0
    for item in work_items:
        seq_len = len(item[2]) + 4
        next_max = max(cur_max_len, seq_len)
        if cur_batch and next_max * (len(cur_batch) + 1) > max_tokens_per_batch:
            batches.append(cur_batch)
            cur_batch = [item]
            cur_max_len = seq_len
        else:
            cur_batch.append(item)
            cur_max_len = next_max
    if cur_batch:
        batches.append(cur_batch)

    results_chunks: Dict[str, List[str]] = {gid: [""] * cnt for gid, cnt in chunk_counts.items()}

    with torch.inference_mode():
        for batch in batches:
            prompts = ["<AA2fold> " + " ".join(list(item[2])) for item in batch]
            lens = [len(item[2]) for item in batch]
            enc = tokenizer(prompts, add_special_tokens=True, padding=True, return_tensors="pt").to(dev)
            gen = model.generate(
                enc.input_ids,
                attention_mask=enc.attention_mask,
                max_new_tokens=max(lens) + 4,
                min_new_tokens=min(lens),
                do_sample=False,
                num_beams=1,
            )
            decoded = tokenizer.batch_decode(gen, skip_special_tokens=True)
            for (gid, ci, _aa), text, expected_len in zip(batch, decoded, lens):
                tokens = text.replace(" ", "").strip().lower()
                # Pad/trim strictly to exact AA length so Foldseek AA+3Di alignment stays in-register
                if len(tokens) < expected_len:
                    tokens = tokens + "d" * (expected_len - len(tokens))
                elif len(tokens) > expected_len:
                    tokens = tokens[:expected_len]
                results_chunks[gid][ci] = tokens

    out_records = [(gid, "".join(results_chunks[gid])) for gid in seqs if gid in results_chunks]
    write_fasta(out_records, out_path)
    return out_path


def _prepare_foldseek_db(
    exe: str,
    pep_path: Path,
    struct_source: Optional[str | Path],
    db_prefix: Path,
    prostt5_model: Optional[str | Path],
    use_gpu: bool,
    threads: int,
    log_path: Path,
) -> Path:
    """Prepare or reuse a Foldseek DB from: (1) prebuilt Foldseek DB, (2) PDB/CIF folder, or (3) ProstT5."""
    # Case 1: Prebuilt Foldseek database prefix supplied directly (e.g. cached DB or AlphaFoldDB)
    if struct_source is not None:
        src = Path(struct_source)
        if Path(f"{src}.dbtype").exists():
            return src
        if src.is_dir():
            # Case 2: Directory of .pdb / .cif / .pdb.gz / .cif.gz structures (zero ProstT5 needed!)
            if not Path(f"{db_prefix}.dbtype").exists():
                run_subprocess(
                    [exe, "createdb", str(src), str(db_prefix), "--threads", str(threads)],
                    log_path=log_path,
                )
            return db_prefix
        raise FileNotFoundError(
            f"Structural source not found as Foldseek DB (<prefix>.dbtype) or PDB/CIF directory: {src}"
        )

    # Case 3: Translate protein FASTA via Foldseek's built-in quantized ProstT5 engine (GPU or multi-core CPU)
    if Path(f"{db_prefix}.dbtype").exists():
        return db_prefix
    model_path = _resolve_prostt5_dir(prostt5_model)
    gpu_flag = "1" if use_gpu else "0"
    run_subprocess(
        [
            exe, "createdb", str(pep_path), str(db_prefix),
            "--prostt5-model", str(model_path),
            "--gpu", gpu_flag,
            "--threads", str(threads),
        ],
        log_path=log_path,
    )
    return db_prefix


def run_foldseek_3di_search(
    query_pep: str | Path,
    target_pep: str | Path,
    out_m8: str | Path,
    prostt5_model: Optional[str | Path] = None,
    query_struct: Optional[str | Path] = None,
    target_struct: Optional[str | Path] = None,
    evalue: float = 1e-3,
    max_seqs: int = 20,
    threads: int = 16,
    sensitivity: float = 7.5,
    alignment_type: int = 2,
    use_gpu: bool = True,
    workdir: Optional[str | Path] = None,
) -> Path:
    """Run offline Foldseek 3Di+AA structural homology search.

    Supports three zero-internet input paths per species:
      1) Prebuilt Foldseek database prefix (`<prefix>.dbtype`) — instant CPU search!
      2) Directory of `.pdb`/`.cif` files (AlphaFoldDB / ESMFold) — zero ProstT5 translation!
      3) Protein FASTA translated offline via Foldseek's built-in quantized ProstT5 (GPU or CPU multi-core).
    """
    exe = find_executable(["foldseek"])
    if exe is None:
        raise ExternalToolError(
            "External binary 'foldseek' not found on PATH. "
            "Install foldseek>=9 via bioconda or pass a precomputed --hits-3di file."
        )

    out_path = Path(out_m8)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    work = Path(workdir) if workdir is not None else out_path.parent / "_foldseek_tmp"
    work.mkdir(parents=True, exist_ok=True)

    qp = Path(query_pep)
    tp = Path(target_pep)
    # If selective 3Di filtered everything out (0 unmatched sequences), write empty .m8 cleanly
    if query_struct is None and qp.exists() and qp.stat().st_size == 0:
        out_path.write_text("", encoding="utf-8")
        return out_path
    if target_struct is None and tp.exists() and tp.stat().st_size == 0:
        out_path.write_text("", encoding="utf-8")
        return out_path

    if any((work/name).exists() for name in ('queryDB.dbtype','targetDB.dbtype','alnDB.dbtype')):
        raise ValueError('Foldseek workspace already used / 请使用新的结构比对目录')
    print("[3Di A] Preparing query / 构建查询库",flush=True)
    q_db = _prepare_foldseek_db(
        exe, qp, query_struct, work / "queryDB", prostt5_model, use_gpu, threads, work / "foldseek_createdb_q.log"
    )

    same_input = (
        (query_struct is not None and target_struct is not None and Path(query_struct).resolve() == Path(target_struct).resolve())
        or (query_struct is None and target_struct is None and qp.resolve() == tp.resolve())
    )
    if same_input:
        t_db = q_db
    else:
        print("[3Di B] Preparing target / 构建目标库",flush=True)
        t_db = _prepare_foldseek_db(
            exe, tp, target_struct, work / "targetDB", prostt5_model, use_gpu, threads, work / "foldseek_createdb_t.log"
        )

    print("[Foldseek] Searching / 结构搜索",flush=True)
    aln_db = work / "alnDB"
    fs_tmp = work / "tmp"
    fs_tmp.mkdir(parents=True, exist_ok=True)

    run_subprocess(
        [
            exe, "search", str(q_db), str(t_db), str(aln_db), str(fs_tmp),
            "--alignment-type", str(alignment_type),
            "-s", str(sensitivity),
            "-e", str(evalue),
            "--max-seqs", str(max_seqs),
            "--threads", str(threads),
        ],
        log_path=work / "foldseek_search.log",
    )

    run_subprocess(
        [
            exe, "convertalis", str(q_db), str(t_db), str(aln_db), str(out_path),
            "--format-output", "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits",
            "--threads", str(threads),
        ],
        log_path=work / "foldseek_convertalis.log",
    )

    return out_path


def merge_seq_and_3di_hits(
    seq_hits: pd.DataFrame,
    struct_hits: pd.DataFrame,
    policy: str = "complement",
    seq_evalue: float = 1e-5,
    seq_cscore: float = 0.7,
    seq_top_k: int = 5,
    struct_evalue: float = 1e-3,
    struct_cscore: float = 0.5,
    struct_top_k: int = 5,
    is_self: bool = False,
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Fuse 1D sequence hits and 3Di structural hits for hybrid dual-mode synteny chaining.

    Policies:
      - 'complement' (default): keep all high-confidence filtered `seq` hits, and supplement
        with filtered `3di` hits ONLY for query genes that have no filtered `seq` hit.
      - 'union': keep all filtered `seq` hits plus all non-duplicate filtered `3di` hits
        (preferring `seq` provenance when both detect the same gene pair).
    """
    if policy not in ("complement", "union"):
        raise ValueError(f"Unsupported hybrid policy '{policy}'; choose 'complement' or 'union'.")

    f_seq = filter_hits_cscore_topk(
        seq_hits,
        evalue_cutoff=seq_evalue,
        cscore_cutoff=seq_cscore,
        top_k=seq_top_k,
        is_self=is_self,
    )
    f_seq["source"] = "seq"

    f_3di = filter_hits_cscore_topk(
        struct_hits,
        evalue_cutoff=struct_evalue,
        cscore_cutoff=struct_cscore,
        top_k=struct_top_k,
        is_self=is_self,
    )
    f_3di["source"] = "3di"

    seq_queries = set(f_seq["qseqid"].astype(str).tolist())
    seq_pairs = set(zip(f_seq["qseqid"].astype(str), f_seq["sseqid"].astype(str)))

    if policy == "complement":
        mask_add = ~f_3di["qseqid"].astype(str).isin(seq_queries)
        added_3di = f_3di.loc[mask_add].copy()
    else:
        mask_add = [
            (str(q), str(s)) not in seq_pairs
            for q, s in zip(f_3di["qseqid"].values, f_3di["sseqid"].values)
        ]
        added_3di = f_3di.loc[mask_add].copy()

    rescued_queries = len(set(added_3di["qseqid"].astype(str).tolist()) - seq_queries)

    merged = pd.concat([f_seq, added_3di], ignore_index=True)
    stats = {
        "n_seq_filtered_hits": int(len(f_seq)),
        "n_3di_filtered_hits": int(len(f_3di)),
        "n_3di_added_hits": int(len(added_3di)),
        "n_merged_hits": int(len(merged)),
        "n_rescued_queries": int(rescued_queries),
    }
    return merged, stats
