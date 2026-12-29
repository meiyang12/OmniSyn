"""Full scaffold coverage and manual sequence selection are drawing-only."""
import os
from types import SimpleNamespace
import pandas as pd
import pytest
from omnisyn.plotting.sequence_view import selected_pair,ordered_map
from omnisyn.plotting.ks_dotplot import plot_ks_dotplot
from omnisyn.plotting.macro_ribbon import plot_macro_ribbon


def assembly(n=47):
    a,b,blocks,anchors=[],[],[],[]
    for i in range(n):
        ca,cb=("first" if i%2 else "second"),f"scaffold_{i:04d}"
        start=1000*(n-i)
        a.append((ca,start,start+75,f"A{i}",i,"+"))
        b.append((cb,100,190,f"B{i}",0,"+"))
        row=dict(chr_a=ca,chr_b=cb,start_a=start,end_a=start+75,start_b=100,end_b=190,block_id=str(i))
        blocks.append(dict(row,n_anchors=1,orientation="+"))
        anchors.append(dict(row,ks_yn00=.2,gene_a=f"A{i}",gene_b=f"B{i}",source="seq"))
    cols=["chr","start","end","gene_id","gene_idx_on_chr","strand"]
    return SimpleNamespace(bed_a=pd.DataFrame(a,columns=cols),bed_b=pd.DataFrame(b,columns=cols),
                           blocks=pd.DataFrame(blocks),anchors=pd.DataFrame(anchors))


def test_manual_selection():
    ds=assembly()
    chosen=({"first"},{"scaffold_0045","scaffold_0046"})
    v=selected_pair(ds,ds.blocks,chosen)
    assert v.center()=="A45" and len(v.blocks)==len(v.anchors)==1
    assert set(v.bed_b.chr)=={"scaffold_0045"} and len(ds.blocks)==47
    with pytest.raises(ValueError,match="No links"):
        selected_pair(ds,ds.blocks,({"first"},{"scaffold_0046"}))
    with pytest.raises(ValueError,match="No links"):
        selected_pair(ds,ds.blocks,min_anchors=2)

def test_sparse_layout_and_counts(tmp_path):
    ds=assembly()
    view=selected_pair(ds,ds.blocks)
    for k,draw,args,kw in (
        ("macro",plot_macro_ribbon,[],{"min_anchors_plot":1}),
        ("dot",plot_ks_dotplot,[ds.anchors],{})):
        _,layout=draw(ds.bed_a,ds.bed_b,ds.blocks,*args,tmp_path/k,formats=["svg"],**kw)
        assert len(layout.track_b.chrom_order)==47 and layout.crossings_after==0
        lookup=ordered_map(view,layout,("A","B"))
        assert lookup[lookup.track=="B"].sequence_id.tolist()==layout.track_b.chrom_order
        assert lookup.groupby("track").anchors.sum().tolist()==[47,47]
        _,narrow=draw(ds.bed_a,ds.bed_b,ds.blocks,*args,tmp_path/("one"+k),
                      chroms_b=["scaffold_0045"],formats=["svg"],**kw)
        assert narrow.track_a.chrom_order==["first"]
        assert narrow.track_b.chrom_order==["scaffold_0045"]
    assert "Showing 1 of 47 anchors" in (tmp_path/"onedot.svg").read_text(encoding="utf8")


def test_picker():
    os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication
    from omnisyn.gui.sequence_picker import SequencePicker
    app=QApplication.instance() or QApplication([])
    ds=assembly()
    dlg=SequencePicker(None,selected_pair(ds,ds.blocks),(None,None),True,("A","B"))
    assert dlg.selection()==(None,None)
    dlg.choose(0,"clear")
    assert not dlg.apply.isEnabled()
    dlg.search[0].setText("first")
    dlg.choose(0,"search")
    dlg.choose(1,"linked")
    assert len(dlg.chosen(1))==23
    dlg.search[1].setText("scaffold_0041 scaffold_0043")
    dlg.choose(1,"search")
    assert dlg.apply.isEnabled() and len(dlg.chosen(1))==2
    dlg.choose(1,"top")
    assert len(dlg.chosen(1))==30
    dlg.close()

