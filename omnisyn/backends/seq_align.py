"""Sequence homology backend (DIAMOND / MMseqs2 / BLASTP) and C-score + Top-K filtering."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd

from omnisyn.utils.runner import ExternalToolError, find_executable, run_subprocess

M8_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
]


def load_m8_hits(
    m8_path: str | Path,
    source: str = "seq",
) -> pd.DataFrame:
    """Load a BLAST/DIAMOND/MMseqs2 tabular outfmt-6 (.m8 or .m8.gz) file.

    Also accepts simplified 4-column TSV files (`qseqid`, `sseqid`, `evalue`, `bitscore`)
    with or without a header row.
    """
    p = Path(m8_path)
    if not p.exists():
        raise FileNotFoundError(f"Homology hit file not found: {p}")
    if p.stat().st_size == 0:
        df = pd.DataFrame(columns=["qseqid", "sseqid", "pident", "evalue", "bitscore", "source"])
        return df

    # Sniff first non-empty, non-comment line
    first_line = ""
    if p.suffix.lower() == ".gz":
        import gzip

        with gzip.open(p, "rt", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if s and not s.startswith("#"):
                    first_line = s
                    break
    else:
        with open(p, "rt", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if s and not s.startswith("#"):
                    first_line = s
                    break

    if not first_line:
        return pd.DataFrame(columns=["qseqid", "sseqid", "pident", "evalue", "bitscore", "source"])

    parts = first_line.split("\t")
    has_header = parts[0].lower() in ("qseqid", "query", "gene_a")

    if has_header:
        df = pd.read_csv(p, sep="\t", comment="#", dtype={"qseqid": str, "sseqid": str})
        # Normalize common column aliases
        rename_map = {}
        if "query" in df.columns and "qseqid" not in df.columns:
            rename_map["query"] = "qseqid"
        if "target" in df.columns and "sseqid" not in df.columns:
            rename_map["target"] = "sseqid"
        if "subject" in df.columns and "sseqid" not in df.columns:
            rename_map["subject"] = "sseqid"
        if rename_map:
            df = df.rename(columns=rename_map)
    else:
        ncols = len(parts)
        if ncols >= 12:
            df = pd.read_csv(
                p,
                sep="\t",
                header=None,
                comment="#",
                usecols=list(range(12)),
                names=M8_COLUMNS,
                dtype={"qseqid": str, "sseqid": str},
            )
        elif ncols == 4:
            df = pd.read_csv(
                p,
                sep="\t",
                header=None,
                comment="#",
                names=["qseqid", "sseqid", "evalue", "bitscore"],
                dtype={"qseqid": str, "sseqid": str},
            )
            df["pident"] = np.nan
        elif ncols == 2:
            df = pd.read_csv(
                p,
                sep="\t",
                header=None,
                comment="#",
                names=["qseqid", "sseqid"],
                dtype={"qseqid": str, "sseqid": str},
            )
            df["pident"] = np.nan
            df["evalue"] = 1e-10
            df["bitscore"] = 100.0
        else:
            raise ValueError(
                f"Unsupported tabular hit format with {ncols} columns in {p}; "
                "expected 12-column BLAST outfmt 6, 4-column, or headered TSV."
            )

    df.attrs['unscored'] = (not has_header and len(parts)==2) or not {'bitscore','evalue'} <= set(df)
    df["qseqid"] = df["qseqid"].astype(str)
    df["sseqid"] = df["sseqid"].astype(str)
    if "evalue" not in df.columns:
        df["evalue"] = 1e-10
    if "bitscore" not in df.columns:
        df["bitscore"] = 100.0
    if "pident" not in df.columns:
        df["pident"] = np.nan
    df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce").fillna(1.0)
    df["bitscore"] = pd.to_numeric(df["bitscore"], errors="coerce").fillna(0.0)
    if "source" not in df.columns:
        df["source"] = source
    return df


def filter_hits_cscore_topk(
    hits: pd.DataFrame,
    evalue_cutoff: float = 1e-5,
    cscore_cutoff: float = 0.7,
    top_k: int = 5,
    is_self: bool = False,
) -> pd.DataFrame:
    """Deduplicate HSPs and filter homology hits by E-value, C-score, and Top-K per query.

    C-score(a, b) = bitscore(a, b) / max(best_bitscore(a), best_bitscore(b)).
    For intra-species (`is_self=True`), self-hits (`qseqid == sseqid`) are excluded BEFORE
    computing `best_bitscore` so identical self-alignments do not suppress true paralogs.
    """
    if len(hits) == 0:
        return hits.copy()

    df = hits.copy()
    if is_self:
        df = df[df["qseqid"] != df["sseqid"]]

    df = df[df["evalue"] <= evalue_cutoff]
    if len(df) == 0:
        return df.reset_index(drop=True)

    # Deduplicate multiple HSPs for the same (qseqid, sseqid) pair, keeping highest bitscore
    df = (
        df.sort_values(["bitscore", "evalue"], ascending=[False, True])
        .drop_duplicates(subset=["qseqid", "sseqid"], keep="first")
        .reset_index(drop=True)
    )

    if cscore_cutoff > 0.0:
        best_q: Dict[str, float] = df.groupby("qseqid")["bitscore"].max().to_dict()
        best_s: Dict[str, float] = df.groupby("sseqid")["bitscore"].max().to_dict()
        denom = np.maximum(
            df["qseqid"].map(best_q).to_numpy(dtype=np.float64),
            df["sseqid"].map(best_s).to_numpy(dtype=np.float64),
        )
        cscores = np.where(denom > 0.0, df["bitscore"].to_numpy(dtype=np.float64) / denom, 0.0)
        df["cscore"] = cscores
        df = df[df["cscore"] >= cscore_cutoff]
    else:
        df["cscore"] = 1.0

    if top_k > 0 and len(df) > 0:
        df = (
            df.sort_values(["qseqid", "bitscore", "evalue"], ascending=[True, False, True])
            .groupby("qseqid", sort=False)
            .head(top_k)
        )

    return df.reset_index(drop=True)


def run_sequence_search(
    query_pep: str | Path,
    target_pep: str | Path,
    out_m8: str | Path,
    aligner: str = "auto",
    evalue: float = 1e-5,
    max_target_seqs: int = 10,
    threads: int = 8,
    sensitivity: str = "sensitive",
    workdir: Optional[str | Path] = None,
) -> Path:
    """Run DIAMOND, MMseqs2, or BLASTP to generate a tabular .m8 homology file."""
    q_path = Path(query_pep)
    t_path = Path(target_pep)
    out_path = Path(out_m8)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    work = Path(workdir) if workdir is not None else out_path.parent / "_align_tmp"
    work.mkdir(parents=True, exist_ok=True)

    chosen = aligner.lower()
    if chosen == "auto":
        if find_executable(["diamond"]):
            chosen = "diamond"
        elif find_executable(["mmseqs"]):
            chosen = "mmseqs"
        elif find_executable(["blastp"]) and find_executable(["makeblastdb"]):
            chosen = "blastp"
        else:
            raise ExternalToolError(
                "No sequence aligner (diamond, mmseqs, or blastp) found on PATH. "
                "Install diamond/mmseqs2 via conda or pass a precomputed --hits file."
            )

    if chosen == "diamond":
        exe = find_executable(["diamond"])
        if exe is None:
            raise ExternalToolError("Requested aligner 'diamond' not found on PATH.")
        import sys
        if sys.platform == 'win32' and any(not str(p).isascii() or len(str(p.absolute()))>180
                                          for p in (q_path,t_path,out_path,work)):
            # DIAMOND builds with narrow Windows file APIs cannot open some
            # otherwise valid Unicode paths. Give the child only ASCII basenames.
            import shutil, tempfile
            with tempfile.TemporaryDirectory(prefix='osyn_') as td:
                stage=Path(td)
                shutil.copyfile(q_path,stage/'query.fa')
                shutil.copyfile(t_path,stage/'target.fa')
                run_subprocess([exe,'makedb','--in','target.fa','-d','db','--threads',str(threads)],
                               cwd=stage,log_path=work/'diamond_makedb.log')
                cmd=[exe,'blastp','-q','query.fa','-d','db','-o','hits.m8','--outfmt','6',
                     '--evalue',str(evalue),'--max-target-seqs',str(max_target_seqs),'--threads',str(threads)]
                if sensitivity in ('mid-sensitive','sensitive','more-sensitive','very-sensitive','ultra-sensitive'):
                    cmd.append('--'+sensitivity)
                run_subprocess(cmd,cwd=stage,log_path=work/'diamond_blastp.log')
                shutil.copyfile(stage/'hits.m8',out_path)
            return out_path
        db_prefix = work / "target_db"
        run_subprocess(
            [exe, "makedb", "--in", str(t_path), "-d", str(db_prefix), "--threads", str(threads)],
            log_path=work / "diamond_makedb.log",
        )
        cmd = [
            exe, "blastp",
            "-q", str(q_path),
            "-d", str(db_prefix),
            "-o", str(out_path),
            "--outfmt", "6",
            "--evalue", str(evalue),
            "--max-target-seqs", str(max_target_seqs),
            "--threads", str(threads),
        ]
        if sensitivity in ("fast", "mid-sensitive", "sensitive", "more-sensitive", "very-sensitive", "ultra-sensitive"):
            if sensitivity != "fast":
                cmd.append(f"--{sensitivity}")
        run_subprocess(cmd, log_path=work / "diamond_blastp.log")

    elif chosen == "mmseqs":
        exe = find_executable(["mmseqs"])
        if exe is None:
            raise ExternalToolError("Requested aligner 'mmseqs' not found on PATH.")
        tmp_dir = work / "mmseqs_tmp"
        tmp_dir.mkdir(parents=True, exist_ok=True)
        run_subprocess(
            [
                exe, "easy-search",
                str(q_path), str(t_path), str(out_path), str(tmp_dir),
                "-e", str(evalue),
                "--max-seqs", str(max_target_seqs),
                "--threads", str(threads),
            ],
            log_path=work / "mmseqs_search.log",
        )

    elif chosen == "blastp":
        mkdb = find_executable(["makeblastdb"])
        blastp = find_executable(["blastp"])
        if mkdb is None or blastp is None:
            raise ExternalToolError("Requested aligner 'blastp' (with makeblastdb) not found on PATH.")
        db_prefix = work / "blast_target_db"
        run_subprocess(
            [mkdb, "-in", str(t_path), "-dbtype", "prot", "-out", str(db_prefix)],
            log_path=work / "makeblastdb.log",
        )
        run_subprocess(
            [
                blastp,
                "-query", str(q_path),
                "-db", str(db_prefix),
                "-out", str(out_path),
                "-outfmt", "6",
                "-evalue", str(evalue),
                "-max_target_seqs", str(max_target_seqs),
                "-num_threads", str(threads),
            ],
            log_path=work / "blastp.log",
        )
    else:
        raise ValueError(f"Unsupported aligner '{aligner}'. Choose auto, diamond, mmseqs, or blastp.")

    return out_path
