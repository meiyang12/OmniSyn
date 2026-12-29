"""Regression tests for project isolation and the desktop/CLI boundary."""
from pathlib import Path
import json, runpy, time, os
import pytest
from omnisyn.cli import main
from omnisyn.gui.projects import read_project,available


@pytest.fixture
def pair(tmp_path):
    folder=tmp_path/'双物种 test'
    runpy.run_path(str(Path(__file__).parents[1]/'examples/replay.py'))['example'](folder)
    out=folder/'results'
    args=['run','--hits',str(folder/'pair.m8'),'--outdir',str(out),'--threads','2','--permutations','200']
    for x in 'AB':
        args.extend(['--gff-'+x.lower(),str(folder/(x+'.gff3')),'--pep-'+x.lower(),str(folder/(x+'.pep.fa'))])
    return folder,out,args


def test_isolation(pair):
    folder,out,args=pair
    with pytest.raises((ValueError,OSError)):
        read_project(folder)
    assert main(args)==0
    ds,meta=read_project(out)
    assert meta['status']=='complete' and len(ds.anchors)==20
    assert all(getattr(ds,f) is None for f in ('dup_genes','wgd_blocks','wgd_peaks','seq_blocks','hybrid_blocks'))
    assert not {'gain','dup-ks','multi-macro','circos'} & available(ds)
    with pytest.raises(ValueError,match='empty output'):
        main(args)
    p=out/'03_chain/synteny_anchors.tsv'
    p.write_bytes(p.read_bytes()+b'\n')
    with pytest.raises(ValueError,match='changed'):
        read_project(out)


def test_no_implicit_self(pair):
    folder,out,args=pair
    for bad in [args[:-4],args[:-2],args+['--self'],args+['--fdr','-1']]:
        with pytest.raises(ValueError):
            main(bad)
    assert not out.exists()


def test_invalid_ids(pair):
    folder,out,args=pair
    f=folder/'pair.m8'
    f.write_text(f.read_text().replace('B','invalid'))
    with pytest.raises(ValueError,match='ID'):
        main(args)
    with pytest.raises(ValueError,match='Incomplete'):
        read_project(out)


def test_old_cds_blocked(pair):
    folder,out,args=pair
    stale=out/'01_prep_a/representative.cds.fa'
    stale.parent.mkdir(parents=True)
    stale.write_text('old')
    with pytest.raises(ValueError,match='empty output'):
        main(args)
    assert stale.read_text()=='old'


def test_desktop_job(pair,monkeypatch,tmp_path):
    os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
    pytest.importorskip('PySide6')
    from PySide6.QtWidgets import QApplication,QMessageBox,QFileDialog
    from PySide6.QtCore import QSettings
    import omnisyn.gui.language as lang
    from omnisyn.gui.studio import OmniSynStudioWindow as W
    monkeypatch.setattr(lang,'QSettings',lambda *_:QSettings(str(tmp_path/'prefs.ini'),QSettings.IniFormat))
    app=QApplication.instance() or QApplication([])
    folder,out,args=pair
    warnings=[]
    monkeypatch.setattr(QMessageBox,'warning',lambda *a:warnings.append(str(a[-1])))
    monkeypatch.setattr(W,'_render',lambda self:None)
    w=W()
    for field,f in [(w.run_gff_a,'A.gff3'),(w.run_fa_a,'A.pep.fa'),(w.run_fa_b,'B.pep.fa'),(w.run_hits,'pair.m8'),(w.run_outdir,'out')]:
        field.setText(str(folder/f))
    w._on_run_pipeline()
    assert w._worker is None and 'GFF3 B' in warnings.pop()
    w.run_gff_b.setText(str(folder/'B.gff3'))
    w.params['threads'].setValue(2)
    def wait_for(done):
        start=time.monotonic()
        while not done() and time.monotonic()-start<90:
            app.processEvents()
            time.sleep(.02)
        assert done(),w.log_box.toPlainText()
    w._on_run_pipeline()
    wait_for(lambda:w._worker is None)
    assert not warnings,warnings
    assert len(w._dataset.anchors)==20
    assert w._last_prefix is None
    w.gene.setText('B10')
    w.browse()
    assert 'B10' in w.rows.toPlainText()
    assert w._meta['parameters']['threads']==2
    assert w._root.parent==folder/'out'
    target=tmp_path/'tables.zip'
    monkeypatch.setattr(QFileDialog,'getSaveFileName',lambda *_a,**_k:(str(target),''))
    w.archive()
    import zipfile
    with zipfile.ZipFile(target) as z:
        z.extractall(tmp_path/'copy')
    assert len(read_project(tmp_path/'copy')[0].anchors)==20
    w._last_prefix=Path('prior')
    monkeypatch.setattr(w,'_render',lambda:(_ for _ in ()).throw(ValueError('invalid')))
    w.render_current_figure()
    assert w._last_prefix is None and warnings.pop()=='invalid'
    w._on_run_pipeline()
    wait_for(lambda:w._worker is None or w._worker.processId()>0)
    assert not w.close()
    w.stop_process()
    wait_for(lambda:w._worker is None)
    assert w.cancelled and w._root!=w.current_root
    w.close()


def test_multi_isolated(pair):
    folder,out,args=pair
    m=folder/'species.tsv'
    m.write_text('species\tgff\tpep\nA\tA.gff3\tA.pep.fa\nB\tB.gff3\tB.pep.fa\n')
    assert main(['multi','--manifest',str(m),'--outdir',str(out),'--threads','2','--hits-list',str(folder/'pair.m8')])==0
    ds,meta=read_project(out)
    assert available(ds)=={'multi-macro','multi-micro'}
    assert ds.anchors is None and len(ds.multi_micro_anchors[0])==20
    assert meta['inputs']
    from omnisyn.gui.projects import adjacent_view,ks_values
    view=adjacent_view(ds,0)
    assert available(view)=={'macro','micro','dotplot'}
    assert view.anchors is ds.multi_micro_anchors[0]
    assert view.bed_b is ds.multi_beds[1] and view.bed_a is ds.multi_beds[0]
    assert ks_values(view)==(None,0)
    with pytest.raises(IndexError):
        adjacent_view(ds,-1)
    with pytest.raises(IndexError):
        adjacent_view(ds,1)
    index=out/'multi_index.json'
    doc=json.loads(index.read_text(encoding='utf8'))
    doc['pairs'][0]['species_a']='B'
    index.write_text(json.dumps(doc),encoding='utf8')
    with pytest.raises(ValueError, match='changed'):
        read_project(out)
    (out/'project.json').rename(out/'legacy-record')
    with pytest.raises(ValueError, match='species order'):
        read_project(out)


def test_switch_adjacent_views(pair,monkeypatch,tmp_path):
    os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
    pytest.importorskip('PySide6')
    from PySide6.QtWidgets import QApplication,QMessageBox
    from PySide6.QtCore import QSettings
    import omnisyn.gui.language as lang
    import omnisyn.gui.workspace as workspace
    from omnisyn.gui.studio import OmniSynStudioWindow
    from omnisyn.gui.projects import ks_values
    folder,out,args=pair
    assert main(args)==0
    ds,meta=read_project(out)
    ds.multi_species=['A','B','C']
    ds.multi_beds=[ds.bed_a,ds.bed_b,ds.bed_a]
    ds.multi_blocks=[ds.blocks.copy(),ds.blocks.copy()]
    ds.multi_micro_anchors=[ds.anchors.assign(ks_yn00=.1),ds.anchors.assign(ks_yn00=-1.)]
    ds.multi_micro_anchors[1]['gene_a']='other'
    ds.anchors=ds.blocks=None
    ds.evidence=[None,None]
    monkeypatch.setattr(lang,'QSettings',lambda *_:QSettings(str(tmp_path/'prefs.ini'),QSettings.IniFormat))
    monkeypatch.setattr(workspace,'read_project',lambda p:(ds,meta))
    warnings=[]
    monkeypatch.setattr(QMessageBox,'warning',lambda *a:warnings.append(a[-1]))
    app=QApplication.instance() or QApplication([])
    w=OmniSynStudioWindow()
    monkeypatch.setattr(w,'start_process',lambda *a,**kw:warnings.append('rerun'))
    monkeypatch.setattr(w,'_render',lambda:None)
    assert w._load_run_dir(out)
    assert w.scope_box.count()==3 and w.cards.count()==2
    w.scope_box.setCurrentIndex(1)
    assert w.cards.count()==3 and ks_values(w._dataset)==('ks_yn00',20)
    w.chart_buttons['dotplot'].click()
    w.edit_title.setText('A-B only')
    w.edit_around_gene.setText('A11')
    w.scope_box.setCurrentIndex(2)
    assert w.combo_chart.currentData()=='dotplot'
    assert w.edit_title.text()=='' and w.edit_around_gene.text()=='other'
    assert ks_values(w._dataset)==(None,0)
    ds.multi_blocks[1]['median_ks']=.3
    assert ks_values(w._dataset)==('median_ks',1)
    w.scope_box.setCurrentIndex(1)
    assert w.edit_title.text()=='A-B only' and w.edit_around_gene.text()=='A11'
    w.scope_box.setCurrentIndex(0)
    assert w.combo_chart.currentData()=='multi-macro' and w.quick_chart.count()==2
    assert not warnings
    w.close()


def test_legacy_cannot_borrow_optional_results(pair):
    folder,out,args=pair
    assert main(args)==0
    (out/'project.json').rename(out/'legacy-record')
    ks=out/'05_ks'
    ks.mkdir(exist_ok=True)
    (ks/'synteny_blocks_ks.tsv').write_text('invalid')
    ds,meta=read_project(out)
    assert not meta and ds.wgd_blocks is None and len(ds.blocks)==1


def test_rearrangement_and_deletion(pair):
    folder,out,args=pair
    # Reverse order, two missing pairs. Source labels should survive chaining.
    hits=folder/'pair.m8'
    rows=[x.split('\t') for x in hits.read_text().splitlines()]
    for i,row in enumerate(rows):
        row[1]=f'B{35-i}'
    hits.write_text(''.join('\t'.join(r)+'\n' for i,r in enumerate(rows) if i not in (6,13)))
    assert main(args)==0
    ds,_=read_project(out)
    assert set(ds.blocks.orientation)=={'-'}
    assert len(ds.anchors)==18 and set(ds.anchors.source)=={'seq'}
