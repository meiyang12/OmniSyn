"""Frozen Windows EXE entry point for OmniSyn Studio."""

from __future__ import annotations

import multiprocessing
import os
import sys


def main() -> int:
    multiprocessing.freeze_support()
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    # Ensure Numba cache writes to user-writable temp directory inside frozen EXE
    if getattr(sys, "frozen", False):
        cache_dir = os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "OmniSyn", "numba_cache")
        os.makedirs(cache_dir, exist_ok=True)
        os.environ.setdefault("NUMBA_CACHE_DIR", cache_dir)

    os.environ.setdefault("LOKY_MAX_CPU_COUNT",str(os.cpu_count() or 1))
    if sys.argv[1:2] == ["--pipeline"]:
        for name,fd in [('stdout',1),('stderr',2)]:
            stream=getattr(sys,name)
            if stream is None:
                try:
                    stream=os.fdopen(os.dup(fd),'w',encoding='utf8',buffering=1)
                except OSError:
                    stream=open(os.devnull,'w')
                setattr(sys,name,stream)
            elif hasattr(stream,'reconfigure'):
                stream.reconfigure(encoding='utf8',errors='replace',line_buffering=True)
        from omnisyn.cli import main as cli
        try:
            return cli(sys.argv[2:])
        except Exception:
            import traceback
            traceback.print_exc()
            return 1
    if sys.argv[1:] == ["--test-example"]:
        os.environ["QT_QPA_PLATFORM"]="offscreen"
        from omnisyn.gui.check import example_check
        return example_check()
    if sys.argv[1:] == ["--self-test"]:
        os.environ["QT_QPA_PLATFORM"] = "offscreen"
        from omnisyn.gui.check import check
        return check()
    from omnisyn.gui.studio import launch_studio

    return launch_studio()


if __name__ == "__main__":
    sys.exit(main())
