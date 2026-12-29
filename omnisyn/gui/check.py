"""Offline Windows bundle check: no user files, network or preference changes."""
def check():
    import pandas as pd
    from PySide6.QtWidgets import QApplication
    from .studio import OmniSynStudioWindow
    from ..core.dag_chain import ChainConfig,run_dag_chaining
    app = QApplication.instance() or QApplication([])
    w = OmniSynStudioWindow()
    assert w.pages.currentWidget() is w.home
    w._on_load_demo()
    w.edit_title.setText("中文 / Synteny")
    w.run_mode.setCurrentIndex(1)
    for lang in (True,False):
        w.switch_language(lang,False)
        if w.tabs.tabText(2) != ('运行分析' if lang else 'Analysis') or w.option(w.run_mode)!='hybrid':
            return 2
        if w.edit_title.text()!='中文 / Synteny' or w._last_prefix is None:
            return 3
    w.close()
    def bed(p):
        return pd.DataFrame([(p,i*100+1,i*100+80,p+str(i),i,'+') for i in range(10)],
                            columns=['chr','start','end','gene_id','gene_idx_on_chr','strand'])
    h=pd.DataFrame([('a'+str(i),'b'+str(i),100,1e-30) for i in range(10)],
                   columns=['qseqid','sseqid','bitscore','evalue'])
    result=run_dag_chaining(bed('a'),bed('b'),h,config=ChainConfig(threads=1))
    return 0 if len(result.anchors)==10 and result.summary['calibration']=='joint_conditional_v2' else 4


def example_check():
    """Run the actual example button, including the packaged subprocess."""
    import tempfile,time
    from pathlib import Path
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication,QMessageBox
    from . import language
    from .studio import OmniSynStudioWindow
    app=QApplication.instance() or QApplication([])
    path=Path(tempfile.mkdtemp(prefix='OmniSyn-QA-'))
    language.QSettings=lambda *_:QSettings(str(path/'test.ini'),QSettings.IniFormat)
    errors=[]
    QMessageBox.warning=lambda *args:errors.append(str(args[-1]))
    w=OmniSynStudioWindow()
    w._test_docs=path/('示例 数据 A' * 4)/('长路径 测试' * 5)
    w.switch_language(True,False)
    w.run_mode.setCurrentIndex(1)
    w.run_hits.setText('must-not-use.m8')
    w.example_btn.click()
    deadline=time.monotonic()+240
    while w._worker is not None and time.monotonic()<deadline:
        app.processEvents()
        time.sleep(.025)
    if w._worker is not None:
        w.stop_process()
        return 6
    if errors or not w._root:
        raise RuntimeError(str(errors)+w.log_box.toPlainText())
    assert w.pages.currentWidget() is w.gallery and w.cards.count() >= 3
    assert any(not w.cards.itemAt(i).widget().icon().isNull() for i in range(w.cards.count()))
    assert w._last_prefix and w._meta['status']=='complete'
    assert len(w._dataset.anchors)==40 and len(w._dataset.blocks)==1
    assert all(list(w._root.rglob('*.'+ext)) for ext in ('svg','pdf','html'))
    assert w.run_hits.text()=='must-not-use.m8' and w.example_btn.isEnabled()
    w.cards.itemAt(0).widget().click()
    assert w.quick_chart.currentIndex()==0
    first=w._last_prefix
    w.next_chart.click()
    assert w.quick_chart.currentIndex()==1 and w._last_prefix and w._last_prefix!=first
    w.prev_chart.click()
    assert w._last_prefix==first
    w.overview.click()
    assert w.pages.currentWidget()==w.gallery and not errors
    w.close()
    return 0
