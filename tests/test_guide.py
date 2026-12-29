import os, time, runpy
from pathlib import Path
import pytest

os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
pytest.importorskip("PySide6")
from omnisyn.gui.preflight import inspect_species, inspect_manifest, identify


def test_file_checks(tmp_path):
    g=tmp_path/"A.gff3"
    g.write_text("chr1\ts\tCDS\t1\t9\t.\t+\t0\tParent=rna-A\n")
    f=tmp_path/"A.fa"
    f.write_text(">chr1\nATGATGTAA\n")
    assert "1/1" in inspect_species("A",g,f,"","")[0]
    f.write_text(">chr2\nATGATGTAA\n")
    with pytest.raises(ValueError,match="matching"):
        inspect_species("A",g,f,"","")
    f.write_text(">A\nMPRPR\n>A\nMPRPR\n")
    with pytest.raises(ValueError,match="Duplicate"):
        inspect_species("A",g,f,"pep","")
    assert identify("A.CDS.fasta.gz")=="cds"
    assert identify("A.gff3.gz")=="gff"
    m=tmp_path/"species.tsv"
    m.write_text("species\tgff\tgenome\nA\tA.gff3\tA.fa\nB\tB.gff3\tB.fa\n")
    assert list(inspect_manifest(m))[0]==("A",str(g),str(f),"genome","")


def test_import_roundtrip(tmp_path,monkeypatch):
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication,QMessageBox,QFileDialog
    import omnisyn.gui.language as lang
    from omnisyn.gui.studio import OmniSynStudioWindow
    monkeypatch.setattr(lang,"QSettings",lambda *_:QSettings(str(tmp_path/"prefs.ini"),QSettings.IniFormat))
    messages=[]
    monkeypatch.setattr(QMessageBox,"warning",lambda *a:messages.append(str(a[-1])))
    app=QApplication.instance() or QApplication([])
    w=OmniSynStudioWindow()
    assert w.pages.currentWidget() is w.home
    folder=tmp_path/"输入 文件"
    runpy.run_path(str(Path(__file__).parents[1]/"examples/replay.py"))["example"](folder)
    w.new_run()
    w.run_outdir.setText(str(folder))
    w.inspect_btn.click()
    assert messages.pop() and w.pages.currentWidget() is w.import_page
    for tag in "ab":
        w.assign_files(tag,[str(folder/(tag.upper()+suffix)) for suffix in (".gff3",".pep.fa")])
    def wait_for(done):
        deadline=time.monotonic()+120
        while not done() and time.monotonic()<deadline:
            app.processEvents()
            time.sleep(.025)
        assert done(),messages
    w.inspect_btn.click()
    wait_for(lambda:not w._checking)
    assert not messages and w.pages.currentWidget() is w.settings_page,messages
    w.switch_language(True,False)
    w.run_hits.setText(str(folder/"pair.m8"))
    w.params["threads"].setValue(2)
    w.btn_run_pipe.click()
    wait_for(lambda:w._worker is None)
    assert not messages and w.pages.currentWidget() is w.gallery,messages
    assert len(w._dataset.anchors)==20
    w.cards.itemAt(0).widget().click()
    assert w.pages.currentWidget() is w.editor and w._last_prefix
    target=folder/"导出.svg"
    monkeypatch.setattr(QFileDialog,"getSaveFileName",lambda *a:(str(target),""))
    w._export_figure("svg")
    assert target.stat().st_size>1000
    assert w._load_run_dir(w._root)
    assert w.history.count()==1
    w.new_run(1)
    w.reset_advanced()
    w.inspect_btn.click()
    wait_for(lambda:not w._checking)
    assert w.pages.currentWidget() is w.settings_page
    calls=[]
    monkeypatch.setattr(w,"_launch_worker",lambda argv,*a,**kw:calls.append(argv))
    w.btn_run_pipe.click()
    assert "--self" in calls[0] and "--gff-b" not in calls[0] and "--hits" not in calls[0]
    w.close()
