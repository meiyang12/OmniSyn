"""Safe subprocess execution and binary discovery utilities (with bundled Windows bin/ support)."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Sequence


class ExternalToolError(RuntimeError):
    """Raised when a required external binary is missing or exits non-zero."""


def _bundled_bin_dirs() -> List[Path]:
    """Return candidate bundled `bin/` directories (frozen PyInstaller EXE + source repo)."""
    dirs: List[Path] = []
    if getattr(sys, "frozen", False):
        exe_dir = Path(sys.executable).resolve().parent
        dirs.append(exe_dir / "bin")
        meipass = getattr(sys, "_MEIPASS", None)
        if meipass:
            dirs.append(Path(meipass) / "bin")
    repo_root = Path(__file__).resolve().parents[2]
    dirs.append(repo_root / "bin")
    return dirs


def find_executable(candidates: Sequence[str]) -> Optional[str]:
    """Return the first executable found in OmniSyn's bundled bin/ dirs or on PATH, else None."""
    exts = (".exe", "") if sys.platform == "win32" else ("",)
    for bdir in _bundled_bin_dirs():
        if not bdir.is_dir():
            continue
        for name in candidates:
            for ext in exts:
                cand = bdir / (name if name.lower().endswith(ext) and ext else f"{name}{ext}")
                if cand.is_file():
                    return str(cand)

    for name in candidates:
        if name == "foldseek" and os.environ.get("OMNISYN_FOLDSEEK_EXE"):
            explicit = Path(os.environ["OMNISYN_FOLDSEEK_EXE"])
            if explicit.is_absolute() and explicit.is_file():
                return str(explicit)
            return None
        path = shutil.which(name)
        if path is not None:
            return path
    return None


def run_subprocess(
    cmd: Sequence[str],
    cwd: Optional[str | Path] = None,
    log_path: Optional[str | Path] = None,
) -> subprocess.CompletedProcess:
    """Run an external command safely without shell interpolation and capture logs."""
    cmd_list: List[str] = [str(x) for x in cmd]
    creationflags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" and hasattr(subprocess, "CREATE_NO_WINDOW") else 0
    proc = subprocess.run(
        cmd_list,
        cwd=str(cwd) if cwd is not None else None,
        capture_output=True,
        text=True, encoding="utf-8", errors="replace",
        check=False,
        creationflags=creationflags,
    )
    if log_path is not None:
        lp = Path(log_path)
        lp.parent.mkdir(parents=True, exist_ok=True)
        with open(lp, "w", encoding="utf-8") as fh:
            fh.write(f"CMD: {' '.join(cmd_list)}\n")
            fh.write(f"EXIT: {proc.returncode}\n")
            fh.write("--- STDOUT ---\n")
            fh.write(proc.stdout or "")
            fh.write("\n--- STDERR ---\n")
            fh.write(proc.stderr or "")
    if proc.returncode != 0:
        raise ExternalToolError(
            f"Command failed (exit {proc.returncode}): {' '.join(cmd_list)}\n"
            f"STDERR: {(proc.stderr or '').strip()[:800]}"
        )
    return proc
