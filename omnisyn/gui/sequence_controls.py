"""Sequence filters are presentation state, scoped to one project and comparison."""
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QFileDialog, QMessageBox
from omnisyn.analysis.syntenic_depth import filter_blocks_by_quota, parse_quota
from omnisyn.plotting.sequence_view import selected_pair
from .sequence_picker import SequencePicker


class SequenceControls:
    def build_sequences(self,root):
        self._choices={}
        self._sequence_map=None
        self.sequence_bar=QFrame()
        row=QHBoxLayout(self.sequence_bar)
        row.setContentsMargins(10,2,10,2)
        self.select_sequences=self.action("Select sequences…","选择染色体 / 序列…",self.pick_sequences,"PrimaryBtn")
        self.all_sequences=self.action("Show all links","恢复全部连接",self.clear_sequences)
        self.map_button=self.action("Export sequence key","导出序列对照表",self.export_sequence_map)
        self.sequence_stats=QLabel()
        self.sequence_stats.setWordWrap(True)
        row.addWidget(self.select_sequences)
        row.addWidget(self.sequence_stats,1)
        row.addWidget(self.all_sequences)
        row.addWidget(self.map_button)
        root.addWidget(self.sequence_bar)
        self.sequence_bar.hide()

    def pair_blocks(self):
        ds=self._dataset
        quota=self.option(self.combo_quota)
        if quota=="None":
            return ds.blocks
        qa,qb=parse_quota(quota)
        return filter_blocks_by_quota(ds.bed_a,ds.bed_b,ds.blocks,quota_a=qa,quota_b=qb,prefer_low_ks=True)

    def current_pair(self,unfiltered=False):
        choice=(None,None) if unfiltered else self._choices.get(self._scope,(None,None))
        return selected_pair(self._dataset,self.pair_blocks(),choice,self.spin_min_anc.value())

    def sync_sequences(self):
        ds=self._dataset
        editing=self.pages.currentWidget() is self.editor
        key=self.combo_chart.currentData()
        visible=(self._root is not None and ds.anchors is not None and not ds.anchors.empty
                 and (self.pages.currentWidget() is self.gallery or (editing and key in ("macro","dotplot","micro"))))
        self.sequence_bar.setVisible(visible)
        if not visible:
            return
        self.map_button.setVisible(editing and key in ("macro","dotplot"))
        self.map_button.setEnabled(self._sequence_map is not None)
        try:
            view=self.current_pair()
            count=f"A {view.bed_a.chr.nunique()} · B {view.bed_b.chr.nunique()}"
            nb=f"{len(view.blocks):,}/{len(ds.blocks):,}"
            na=f"{len(view.anchors):,}/{len(ds.anchors):,}"
            msg=(f"选区 {count}　·　区块 {nb}　·　锚点 {na}" if self.zh
                 else f"Selection {count}   ·   Blocks {nb}   ·   Anchors {na}")
        except ValueError:
            msg="没有匹配，请重置" if self.zh else "No matches; reset filters"
        self.sequence_stats.setText(msg)

    def pick_sequences(self):
        ds=self._dataset
        try:
            base=self.current_pair(True)
        except ValueError as exc:
            QMessageBox.warning(self,"OmniSyn",str(exc))
            return
        dialog=SequencePicker(self,base,self._choices.get(self._scope,(None,None)),
                              self.zh,(ds.species_a,ds.species_b))
        if dialog.exec():
            self.apply_sequences(dialog.selection())

    def clear_sequences(self):
        self.spin_min_anc.setValue(1)
        self.combo_quota.setCurrentIndex(0)
        self.apply_sequences((None,None))

    def apply_sequences(self,choice):
        ds=self._dataset
        view=selected_pair(ds,self.pair_blocks(),choice,self.spin_min_anc.value())
        self._choices[self._scope]=choice
        if self.edit_around_gene.text().strip() not in set(view.anchors.gene_a.astype(str)):
            self.edit_around_gene.setText(view.center())
        self.edit_region.clear()
        for key in ("macro","micro","dotplot"):
            self._thumbs.pop((self._scope,key),None)
        self.reset_view()
        self.fill_gallery()
        if self.pages.currentWidget() is self.editor:
            self.render_current_figure()
        else:
            self.message("已更新选区，点击图表查看" if self.zh else "Selection updated. Choose a plot.")

    def export_sequence_map(self):
        if self._sequence_map is None:
            return
        name=f"omnisyn_{self._scope:02d}_{self.combo_chart.currentData()}_sequences.tsv"
        dest,_=QFileDialog.getSaveFileName(self,"Sequence key / 序列对照表",name,"TSV (*.tsv)")
        if dest:
            try:
                self._sequence_map.to_csv(dest,sep="\t",index=False,encoding="utf-8-sig")
                self.message("TSV → "+dest)
            except OSError as exc:
                QMessageBox.warning(self,"OmniSyn",str(exc))

