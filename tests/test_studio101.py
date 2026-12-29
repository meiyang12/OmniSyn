"""Desktop release: validate local structure settings without running external binaries."""
import os
import pytest

os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
pytest.importorskip("PySide6")
from omnisyn.gui.workspace import Projects
from omnisyn.utils.runner import find_executable

def test_local_structure_paths(tmp_path,monkeypatch):
    folder=tmp_path/"中文 tools"
    folder.mkdir()
    program=folder/"foldseek.exe"
    program.touch()
    model=folder/"prostt5-f16.gguf"
    with pytest.raises(ValueError,match="folder"):
        Projects.check_structure(None,str(program),str(folder))
    model.write_bytes(b"bad")
    with pytest.raises(ValueError,match="GGUF"):
        Projects.check_structure(None,str(program),str(folder))
    model.write_bytes(b"GGUF")
    Projects.check_structure(None,str(program),str(folder))
    monkeypatch.setenv("OMNISYN_FOLDSEEK_EXE",str(program))
    assert find_executable(["foldseek"])==str(program)
    monkeypatch.setenv("OMNISYN_FOLDSEEK_EXE","not-an-absolute-path")
    assert find_executable(["foldseek"]) is None

def test_button_roundtrip(tmp_path,monkeypatch):
    from omnisyn.gui.check import example_check
    if not find_executable(["diamond"]):
        pytest.skip("needs DIAMOND")
    monkeypatch.setenv("OMP_NUM_THREADS","1")
    import subprocess,sys
    subprocess.run([sys.executable,"-B","-c","from omnisyn.gui.check import example_check;raise SystemExit(example_check())"],
                   timeout=290,check=True)
