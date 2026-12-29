import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import pytest
pytest.importorskip('PySide6')
from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication
from omnisyn.gui.studio import OmniSynStudioWindow

def test_live_language(tmp_path,monkeypatch):
    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr('omnisyn.gui.language.QSettings',lambda *_:QSettings(str(tmp_path/'lang.ini'),QSettings.IniFormat))
    w=OmniSynStudioWindow()
    w.switch_language(False)
    w.run_gff_a.setText('目录/ann.gff3')
    w.run_mode.setCurrentIndex(1)
    w.tabs.setCurrentIndex(2)
    w.lang_btn.click()
    assert w.zh and w.tabs.tabText(2)=='运行分析' and w.run_mode.currentText()=='混合'
    assert w._prefs.value('language')=='zh'
    assert w.option(w.run_mode)=='hybrid'
    assert w.run_gff_a.text()=='目录/ann.gff3'
    w.lang_btn.click()
    assert w.tabs.currentIndex()==2 and w.run_mode.currentText()=='hybrid'
    assert w._prefs.value('language')=='en'
    w.close()
