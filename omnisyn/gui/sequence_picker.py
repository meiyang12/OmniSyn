"""Bidirectional selection of linked sequences in a completed pair."""
from PySide6.QtCore import Qt, QSignalBlocker
from PySide6.QtWidgets import (QDialog, QDialogButtonBox, QHBoxLayout, QVBoxLayout, QGroupBox,
                               QLabel, QTreeWidget, QTreeWidgetItem, QLineEdit, QSpinBox,
                               QPushButton, QHeaderView)
from omnisyn.analysis.chr_order import natural_chrom_key


class SequencePicker(QDialog):
    def __init__(self, parent, pair, choice, zh, species):
        super().__init__(parent)
        self.zh=zh
        tr=self.tr2
        self.setWindowTitle(tr("Displayed chromosomes & scaffolds","选择染色体和序列"))
        self.resize(min(1010,self.screen().availableGeometry().width()-60),
                    min(680,self.screen().availableGeometry().height()-85))
        box=QVBoxLayout(self)
        tip=QLabel(tr("Only sequences with links are listed. Counts are for each side before selection. Only links between checked rows are drawn.",
                      "仅列出有共线性关系的序列，按锚点数排序。各行统计为筛选前的数量，绘图只保留两侧勾选项之间的连接。"))
        tip.setWordWrap(True)
        box.addWidget(tip)
        self.pair=pair
        self.trees=[]
        self.search=[]
        self.items=[]
        self.sizes=[]
        self.links=list(pair.blocks[["chr_a","chr_b","n_anchors"]].itertuples(index=False,name=None))
        sides=QHBoxLayout()
        box.addLayout(sides,1)
        for i,(name,col) in enumerate(zip(species,("chr_a","chr_b"))):
            group=QGroupBox("AB"[i]+"   ·   "+name)
            sides.addWidget(group,1)
            panel=QVBoxLayout(group)
            query=QLineEdit()
            query.setPlaceholderText(tr("Search or paste IDs (space separated)","搜索或粘贴序列 ID（用空格分隔）"))
            query.setClearButtonEnabled(True)
            self.search.append(query)
            panel.addWidget(query)
            tree=QTreeWidget()
            tree.setRootIsDecorated(False)
            tree.setAlternatingRowColors(True)
            tree.setUniformRowHeights(True)
            tree.setHeaderLabels([tr("Sequence ID","染色体 / 序列 ID"),tr("Blocks","区块"),tr("Anchors","锚点")])
            tree.header().setStretchLastSection(False)
            tree.header().setSectionResizeMode(0,QHeaderView.Stretch)
            for k in (1,2):
                tree.header().setSectionResizeMode(k,QHeaderView.ResizeToContents)
            self.trees.append(tree)
            panel.addWidget(tree,1)
            weight=pair.anchors[col].astype(str).value_counts()
            counts=pair.blocks[col].astype(str).value_counts()
            items={}
            for c in sorted(counts.index,key=lambda s:(-int(weight.get(s,0)),natural_chrom_key(s))):
                it=QTreeWidgetItem(tree,[c,str(counts[c]),str(weight.get(c,0))])
                it.setCheckState(0,Qt.Checked if choice[i] is None or c in choice[i] else Qt.Unchecked)
                it.setToolTip(0,c)
                items[c]=it
            self.items.append(items)
            def action(row,text,mode):
                btn=QPushButton(text)
                btn.setAutoDefault(False)
                btn.clicked.connect(lambda _,side=i:self.choose(side,mode))
                row.addWidget(btn)
            buttons=QHBoxLayout()
            panel.addLayout(buttons)
            action(buttons,tr("All","全选"),"all")
            action(buttons,tr("Clear","清空"),"clear")
            action(buttons,tr("Only matches","仅选搜索结果"),"search")
            buttons=QHBoxLayout()
            panel.addLayout(buttons)
            spin=QSpinBox()
            spin.setRange(1,len(items))
            spin.setValue(min(30,len(items)))
            self.sizes.append(spin)
            buttons.addWidget(spin)
            action(buttons,tr("Top N","选前 N 条"),"top")
            action(buttons,tr("Linked to other side","匹配对侧已选项"),"linked")
            tree.itemChanged.connect(self.update_summary)
            query.textChanged.connect(lambda text,side=i:self.filter(side,text))
        self.summary=QLabel()
        self.summary.setStyleSheet("background:#e5f4f1; padding:10px; color:#095954; font-weight:600;")
        self.summary.setWordWrap(True)
        box.addWidget(self.summary)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        self.apply=buttons.button(QDialogButtonBox.Ok)
        self.apply.setText(tr("Apply selection","应用选择"))
        buttons.button(QDialogButtonBox.Cancel).setText(tr("Cancel","取消"))
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        box.addWidget(buttons)
        self.update_summary()

    def tr2(self,en,zh):
        return zh if self.zh else en

    def filter(self,side,text):
        terms=text.lower().replace(","," ").replace("，"," ").split()
        for c,it in self.items[side].items():
            it.setHidden(bool(terms) and not (terms[0] in c.lower() if len(terms)==1 else c.lower() in terms))

    def chosen(self,side):
        return {c for c,it in self.items[side].items() if it.checkState(0)==Qt.Checked}

    def choose(self,side,mode):
        items=self.items[side]
        if mode=="linked":
            other=self.chosen(1-side)
            keep={str(p[side]) for p in self.links if str(p[1-side]) in other}
        elif mode=="search":
            keep={c for c,it in items.items() if not it.isHidden()}
        elif mode=="top":
            keep=set(list(items)[:self.sizes[side].value()])
        else:
            keep=set(items) if mode=="all" else set()
        with QSignalBlocker(self.trees[side]):
            for c,it in items.items():
                it.setCheckState(0,Qt.Checked if c in keep else Qt.Unchecked)
        self.search[side].clear()
        self.update_summary()

    def update_summary(self):
        a,b=self.chosen(0),self.chosen(1)
        linked=[p for p in self.links if str(p[0]) in a and str(p[1]) in b]
        self.apply.setEnabled(bool(linked))
        active_a=len({p[0] for p in linked})
        active_b=len({p[1] for p in linked})
        count=sum(int(p[2]) for p in linked)
        self.summary.setText(self.tr2(
            f"Linked / checked: A {active_a}/{len(a)}   B {active_b}/{len(b)}   ·   {len(linked):,} blocks   ·   {count:,} anchors",
            f"有连接 / 已勾选：A {active_a}/{len(a)}　B {active_b}/{len(b)}　·　{len(linked):,} 区块　·　{count:,} 锚点")
            if linked else self.tr2("No links. Select a connected pair.","两侧没有匹配的连接，请调整选择。"))

    def selection(self):
        return tuple(None if len(self.chosen(i))==len(self.items[i]) else self.chosen(i) for i in (0,1))

