"""Guided desktop workflow. Keep the existing CLI as the only analysis backend."""
from pathlib import Path
import os
from PySide6.QtCore import Qt, QSize, QSignalBlocker
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (
    QWidget, QPushButton, QLabel, QFrame, QVBoxLayout, QHBoxLayout, QGridLayout,
    QFormLayout, QScrollArea, QStackedWidget, QGroupBox, QMessageBox, QCheckBox,
    QLineEdit, QComboBox, QToolButton, QSizePolicy, QPlainTextEdit
)
from .preflight import Inspector, identify
from .projects import pair_view, available, ks_values


class DropZone(QPushButton):
    def __init__(self, owner, side):
        super().__init__()
        self.owner, self.side = owner, side
        self.setAcceptDrops(True)
        self.setStyleSheet("QPushButton{border:1px dashed #0D9488;background:#F0FDFA;color:#115E59;padding:12px} QPushButton:hover{background:#CCFBF1}")
        self.clicked.connect(lambda: owner.select_batch(side))

    def dragEnterEvent(self,event):
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self,event):
        self.owner.assign_files(self.side,[url.toLocalFile() for url in event.mimeData().urls()])
        event.acceptProposedAction()


from .sequence_controls import SequenceControls


class Guide(SequenceControls):
    _checking = False

    def caption(self, widget, en, zh, setter="setText"):
        self.wording.append((getattr(widget,setter),en,zh))
        getattr(widget,setter)(zh if getattr(self,"zh",False) else en)
        return widget

    def action(self,en,zh,slot,style=""):
        btn = self.caption(QPushButton(),en,zh)
        btn.clicked.connect(lambda:slot())
        if style:
            btn.setObjectName(style)
        return btn

    def note(self,en,zh,title=False):
        label = self.caption(QLabel(),en,zh)
        label.setWordWrap(True)
        label.setStyleSheet("font-size:23px;font-weight:700;color:#183556" if title else "font-size:13px;color:#456078;padding:3px")
        return label

    def panel(self):
        area = QScrollArea()
        area.setFrameShape(QFrame.NoFrame)
        area.setWidgetResizable(True)
        body = QWidget()
        body.setStyleSheet("QWidget#page {background:#F8FAFC}")
        body.setObjectName("page")
        box = QVBoxLayout(body)
        box.setContentsMargins(38,22,38,22)
        box.setSpacing(13)
        box.setAlignment(Qt.AlignTop)
        area.setWidget(body)
        self.pages.addWidget(area)
        return area,box

    def build_comparison_bar(self, root):
        self._multi_project=None
        self._scope=0
        self._view_states={}
        self._thumbs={}
        self.scope_bar=QFrame()
        self.scope_bar.setObjectName("ComparisonBar")
        self.scope_bar.setStyleSheet("""
            QFrame#ComparisonBar {background:#E5F4F1; border-radius:7px;}
            QComboBox {font-size:14px;font-weight:600;padding:6px;border:1px solid #78B8AC;}
        """)
        row=QHBoxLayout(self.scope_bar)
        row.setContentsMargins(14,6,14,6)
        row.addWidget(self.caption(QLabel(),"Compare","查看物种对"))
        self.scope_box=QComboBox()
        self.scope_box.setAccessibleName("Comparison / 物种对")
        self.scope_box.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.scope_box.setMinimumContentsLength(18)
        row.addWidget(self.scope_box,1)
        self.scope_counts=QLabel()
        self.scope_counts.setWordWrap(True)
        row.addWidget(self.scope_counts,1)
        self.scope_box.currentIndexChanged.connect(self.change_scope)
        self.scope_bar.hide()
        root.addWidget(self.scope_bar)
        self.build_sequences(root)

    def sync_scope(self):
        self.sync_sequences()
        ds=self._multi_project
        visible=ds is not None and self.pages.currentWidget() in (self.gallery,self.editor)
        self.scope_bar.setVisible(visible)
        if ds is None:
            return
        with QSignalBlocker(self.scope_box):
            self.scope_box.clear()
            self.scope_box.addItem("全物种总览" if self.zh else "All species")
            for index in range(len(ds.multi_blocks)):
                a,b=ds.pair_labels(index)
                self.scope_box.addItem(f"{index+1:02d}    {a}   →   {b}")
            self.scope_box.setCurrentIndex(self._scope)
        if not self._scope:
            total=len(ds.multi_species)*(len(ds.multi_species)-1)//2
            self.scope_counts.setText(f"已计算 {len(ds.multi_blocks)}/{total} 对 · 总览按相邻顺序连接" if self.zh
                                      else f"{len(ds.multi_blocks)}/{total} pairs · overview links adjacent tracks")
            return
        pair=self._dataset
        na,nb=len(pair.anchors),len(pair.blocks)
        col,n=ks_values(pair)
        info=(f"{na:,} 锚点 · {nb:,} 区块" if self.zh else f"{na:,} anchors · {nb:,} blocks")
        if col=="ks_yn00":
            info+=f"  ·  YN00 Ks {n:,}/{na:,}"
        elif col:
            info+=("  ·  区块中位 Ks" if self.zh else "  ·  Block median Ks")
        else:
            info+=("  ·  无有效 Ks" if self.zh else "  ·  No valid Ks")
        if ds.pair_origins:
            origin=ds.pair_origins[self._scope-1]
            if origin in ("reused","computed"):
                info+=" · "+({"reused":"复用","computed":"新算"}[origin] if self.zh else origin)
        self.scope_counts.setText(info)

    def change_scope(self, row):
        project=self._multi_project
        if project is None or row==self._scope or not 0<=row<=len(project.multi_blocks):
            return
        editing=self.pages.currentWidget() is self.editor
        key=self.combo_chart.currentData()
        fields=(self.edit_sp_a,self.edit_sp_b,self.edit_around_gene,self.edit_region,
                self.edit_hl_groups,self.edit_chroms_a,self.edit_hl_chrom)
        if self._current_key:
            self._chart_titles[self._current_key]=self.edit_title.text()
        self._view_states[self._scope]=(self._chart_titles,[field.text() for field in fields],
                                        self.spin_min_anc.value(),self.combo_quota.currentIndex())
        self._scope=row
        self.activate_dataset(pair_view(project,row-1) if row else project)
        if row in self._view_states:
            self._chart_titles,values,minimum,quota=self._view_states[row]
            self.spin_min_anc.setValue(minimum)
            self.combo_quota.setCurrentIndex(quota)
            for field,value in zip(fields,values):
                field.setText(value)
        mapped={"multi-macro":"macro","multi-micro":"micro"} if row else {"macro":"multi-macro","micro":"multi-micro"}
        preferred=mapped.get(key,key)
        if preferred in available(self._dataset):
            with QSignalBlocker(self.combo_chart):
                self.combo_chart.setCurrentIndex(self.combo_chart.findData(preferred))
        self.fill_gallery()
        self.gallery.verticalScrollBar().setValue(0)
        if not self.chart_buttons:
            self.pages.setCurrentWidget(self.gallery)
        elif editing:
            self.render_current_figure()
        else:
            self.message("选择图表查看" if self.zh else "Choose a plot")

    def setup_pages(self,root,splitter):
        self.build_comparison_bar(root)
        self.pages = QStackedWidget()
        root.addWidget(self.pages,1)
        self.home,layout = self.panel()
        layout.addSpacing(20)
        layout.addWidget(self.note("Start a comparative genomics project","开始共线性分析",True))
        layout.addWidget(self.note("Have GFF3 and FASTA files? Start here. Choose a result folder only for a completed run.",
                                   "第一次使用？从下方选择分析类型，直接导入 GFF3 和 FASTA。已有结果才需要打开项目。"))
        options = QHBoxLayout()
        for i,(en,zh) in enumerate([("Compare two species","双物种比较"),("Within one genome","单物种自比对"),("Multiple species","多物种比较")]):
            btn = self.action(en+"\n\n"+["2 × GFF3 + FASTA","1 × GFF3 + FASTA","TSV / YAML"][i],
                              zh+"\n\n"+["两套注释和序列","一套注释和序列","导入物种清单"][i],
                              lambda n=i:self.new_run(n))
            btn.setMinimumHeight(110)
            btn.setStyleSheet("QPushButton{background:white;border:1px solid #CDDBE6;border-radius:10px;font-weight:600;font-size:16px;color:#16405B} QPushButton:hover{background:#ECFDF5;border-color:#0D9488}")
            options.addWidget(btn,1)
        layout.addLayout(options)
        row=QHBoxLayout()
        for btn in [self.action("Open existing results","打开已有结果",self._on_open_run_dir,"PrimaryBtn"),
                    self.action("Run example","一键分析示例",self.run_example,"AccentBtn"),
                    self.action("Preview demo figures","预览模拟图",self._on_load_demo)]:
            row.addWidget(btn)
        row.addStretch()
        layout.addLayout(row)
        layout.addSpacing(16)
        layout.addWidget(self.note("Recently opened","最近打开",True))
        self.recent = QVBoxLayout()
        layout.addLayout(self.recent)
        self.empty_recent = self.note("Completed projects will appear here.","分析完成后，可从这里再次打开结果。")
        layout.addWidget(self.empty_recent)
        self.import_page,imports=self.panel()
        self.settings_page,settings=self.panel()
        self.progress_page,progress=self.panel()
        self.gallery,results=self.panel()
        self.editor=splitter
        self.pages.addWidget(splitter)
        self.tabs.setTabVisible(2,False)
        self.build_inputs(imports,settings,progress)
        results.addWidget(self.note("Results   /   Select a figure to edit and export","分析结果   /   点击图表进行编辑和导出",True))
        self.summary=QLabel()
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setWordWrap(True)
        self.summary.setStyleSheet("background:#E2F4F1;color:#115E59;padding:14px;font-size:15px;border-radius:6px")
        results.addWidget(self.summary)
        row=QHBoxLayout()
        row.addWidget(self.action("Browse tables & genes","查看数据表与基因",lambda:self.edit(3),"PrimaryBtn"))
        row.addWidget(self.action("Open output folder","打开结果文件夹",self.open_results))
        self.complete_btn=self.action("Compute missing pairs…","补齐两两比较…",self.complete_pairs,"AccentBtn")
        row.addWidget(self.complete_btn)
        row.addStretch()
        results.addLayout(row)
        results.addWidget(self.note("Thumbnails show saved plots. Other views render on demand. Export SVG, PDF or PNG in the editor.",
                                    "缩略图来自已保存的结果，其他图点击后生成。在编辑页可导出 SVG、PDF 或 PNG。"))
        self.cards=QGridLayout()
        results.addLayout(self.cards)
        self.pages.currentChanged.connect(self.sync_scope)
        self.pages.setCurrentWidget(self.home)

    @staticmethod
    def clear_layout(layout):
        while layout.count():
            widget=layout.takeAt(0).widget()
            widget.hide()
            widget.deleteLater()

    def refresh_guide(self):
        for put,en,zh in self.wording:
            put(zh if self.zh else en)
        self.clear_layout(self.recent)
        self.empty_recent.setVisible(not self.history.count())
        for i in range(min(5,self.history.count())):
            path=self.history.itemText(i)
            btn=QPushButton(Path(path).name+"     ·     "+str(Path(path).parent)[-65:])
            btn.setToolTip(path)
            btn.setStyleSheet("text-align:left;padding:9px")
            btn.clicked.connect(lambda _,p=path:self._load_run_dir(p))
            self.recent.addWidget(btn)
        if self._root:
            self.fill_gallery()

    def edit(self,index):
        self.tabs.setCurrentIndex(index)
        self.pages.setCurrentWidget(self.editor)

    def fill_gallery(self):
        ds=self._dataset
        self.sync_scope()
        self.sync_chart_nav()
        self.chart_buttons={}
        self.clear_layout(self.cards)
        anchors = ds.multi_micro_anchors if ds.multi_blocks else [ds.anchors]
        blocks = ds.multi_blocks or [ds.blocks]
        na,nb=[sum(len(d) for d in group if d is not None) for group in (anchors,blocks)]
        label=(f"锚点 {na:,}    ·    区块 {nb:,}" if self.zh else f"{na:,} anchors    ·    {nb:,} blocks")
        if self._scope:
            label=f"{ds.species_a} → {ds.species_b}   ·   "+label
        project=self._multi_project
        count=len(project.multi_species) if project else 0
        self.complete_btn.setVisible(bool(project and self._meta and len(project.multi_blocks)<count*(count-1)//2))
        if ds.multi_blocks:
            label=("全部已算物种对合计 · " if self.zh else "All computed pairs · ")+label
        if not nb:
            label += "   |   No blocks / 无区块，请检查输入与参数"
        if not self._meta:
            label += "   |   Legacy / 旧版未核验"
        self.summary.setText(label+"\n"+str(self._root))
        files={"macro":"macro_synteny_ribbon","micro":"micro_synteny_locus","dotplot":"ks_synteny_dotplot",
               "depth":"syntenic_depth_histogram","dup-ks":"wgd_duplication_panel","multi-macro":"multi_species_macro_synteny"}
        keys=available(ds)
        index=0
        for i in range(self.combo_chart.count()):
            key=self.combo_chart.itemData(i)
            if key not in keys:
                continue
            btn=QToolButton()
            btn.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
            btn.setSizePolicy(QSizePolicy.Expanding,QSizePolicy.Fixed)
            btn.setMinimumHeight(156)
            btn.setStyleSheet("QToolButton{background:white;border:1px solid #D1DFEB;border-radius:8px;padding:8px} QToolButton:hover{border-color:#008478;background:#F0FDFA}")
            title=self.combo_chart.itemText(i)
            btn.setText(title)
            path=self._root/("03_plots" if ds.multi_blocks else "06_plots")/(files.get(key,key)+".svg")
            cached=self._thumbs.get((self._scope,key))
            if cached is not None:
                btn.setIcon(QIcon(cached))
                btn.setIconSize(cached.size())
            elif not self._scope and (key not in ("macro","dotplot","micro") or
                    (self._meta.get("version")=="1.0.9" and not self._choices and self.combo_quota.currentIndex()==0
                     and self.spin_min_anc.value()==1 and self._meta.get("parameters",{}).get("min_anchors",5)>=5)) and path.is_file() and path.stat().st_size<16000000 and path.resolve().is_relative_to(self._root):
                svg=QSvgRenderer(str(path))
                if svg.isValid():
                    pic=QPixmap(260,110)
                    pic.fill(Qt.white)
                    painter=QPainter(pic)
                    svg.setAspectRatioMode(Qt.KeepAspectRatio)
                    svg.render(painter)
                    painter.end()
                    btn.setIcon(QIcon(pic))
                    btn.setIconSize(pic.size())
            if btn.icon().isNull():
                btn.setText(title+("\n\n点击生成 →" if self.zh else "\n\nRender →"))
            btn.clicked.connect(lambda _,idx=i:self.show_chart(idx))
            self.chart_buttons[key]=btn
            self.cards.addWidget(btn,index//2,index%2)
            index+=1

    def add_navigation(self, layout):
        from PySide6.QtGui import QShortcut
        strip = QHBoxLayout()
        self.overview = self.action("All plots", "返回总览", lambda:self.pages.setCurrentWidget(self.gallery), "PrimaryBtn")
        self.prev_chart = self.action("‹ Previous", "‹ 上一张", lambda:self.step_chart(-1))
        self.next_chart = self.action("Next ›", "下一张 ›", lambda:self.step_chart(1), "AccentBtn")
        self.chart_pos = QLabel()
        self.quick_chart = QComboBox()
        self.quick_chart.setMinimumContentsLength(8)
        self.quick_chart.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.quick_chart.activated.connect(lambda row:self.show_chart(self.quick_chart.itemData(row)))
        for key,btn in (("Alt+Left",self.prev_chart),("Alt+Right",self.next_chart),("Alt+Up",self.overview)):
            shortcut=QShortcut(key,btn)
            shortcut.setContext(Qt.WindowShortcut)
            shortcut.activated.connect(lambda b=btn:b.click() if b.isVisible() else None)
            btn.setToolTip(key)
        for widget in (self.overview,self.prev_chart,self.chart_pos,self.quick_chart,self.next_chart):
            strip.addWidget(widget,1 if widget==self.quick_chart else 0)
        layout.addLayout(strip)
        self._chart_titles={}
        self._current_key=None

    def sync_chart_nav(self):
        keys=available(self._dataset)
        if not self._root:
            for i,original in enumerate(self._options[self.combo_chart]):
                self.combo_chart.setItemText(i,self.local(original))
        if self._root:
            ds=self._dataset
            names={"dup-ks":("Block Ks distribution","区块 Ks 分布") if ds.dup_genes is None else ("Duplication & Ks","复制类型与 Ks"),
                   "multi-micro":("Local synteny by block","按区块查看局部共线性"),
                   "fractionation":("Reference gene retention","参考序列基因保留率")}
            if ds.circos_bed is not None:
                names.update({"macro":("Within-genome ribbons","基因组内共线性连线图"),"micro":("Local synteny","局部共线性图"),"circos":("Circular synteny","基因组内共线性圈图")})
            if ds.multi_blocks:
                names["multi-micro"]=("Multi-species local synteny","多物种微共线性图")
                names["multi-macro"]=("Multi-species ribbons","多物种宏观共线性图")
            if ds.anchors is not None:
                col,_=ks_values(ds)
                if not col:
                    names["dotplot"]=("Synteny dotplot (no Ks)","共线性点阵图（无有效 Ks）")
                elif col=="median_ks":
                    names["dotplot"]=("Block median Ks dotplot","区块中位 Ks 点阵图")
                else:
                    names["dotplot"]=("Ks dotplot","Ks 点阵图")
            for i,original in enumerate(self._options[self.combo_chart]):
                pair=names.get(self.combo_chart.itemData(i))
                self.combo_chart.setItemText(i,pair[int(self.zh)] if pair else self.local(original))
        current=self.combo_chart.currentData()
        self.overview.setVisible(bool(self._root))
        with QSignalBlocker(self.quick_chart):
            self.quick_chart.clear()
            for i in range(self.combo_chart.count()):
                if self.combo_chart.itemData(i) in keys:
                    self.quick_chart.addItem(self.combo_chart.itemText(i),i)
            row=self.quick_chart.findData(self.combo_chart.currentIndex())
            self.quick_chart.setCurrentIndex(row)
        count=self.quick_chart.count()
        self.chart_pos.setText(f"{row+1} / {count}" if row>=0 else "—")
        self.prev_chart.setEnabled(count>1)
        self.next_chart.setEnabled(count>1)
        if current != self._current_key:
            if self._current_key:
                self._chart_titles[self._current_key]=self.edit_title.text()
            self.edit_title.setText(self._chart_titles.get(current,""))
            self._current_key=current

    def update_thumbnail(self,key):
        if self._root and key in getattr(self,"chart_buttons",{}):
            btn=self.chart_buttons[key]
            preview=self.canvas._pixmap_item.pixmap().scaled(260,110,Qt.KeepAspectRatio,Qt.SmoothTransformation)
            self._thumbs[self._scope,key]=preview
            btn.setIcon(QIcon(preview))
            btn.setIconSize(preview.size())
            btn.setText(self.combo_chart.currentText())

    def step_chart(self,delta):
        count=self.quick_chart.count()
        if count:
            row=(self.quick_chart.currentIndex()+delta)%count
            self.show_chart(self.quick_chart.itemData(row))

    def show_chart(self,i):
        self.edit(0)
        with QSignalBlocker(self.combo_chart):
            self.combo_chart.setCurrentIndex(i)
        self.render_current_figure()

    def build_inputs(self,imports,settings,progress):
        imports.addWidget(self.note("01    Import data","01    导入数据",True))
        self.analysis_type=QComboBox()
        self.analysis_type.addItems(["Pairwise / 双物种","Self / 自比对","Multi / 多物种"])
        imports.addWidget(self.analysis_type)
        self.species_groups=[]
        self.species_names=[]
        self.source_fields=[]
        row=QHBoxLayout()
        imports.addLayout(row)
        for i,tag in enumerate("ab"):
            group=self.caption(QGroupBox(),"Species "+tag.upper(),"物种 "+tag.upper(),"setTitle")
            form=QFormLayout(group)
            form.setRowWrapPolicy(QFormLayout.WrapLongRows)
            form.addRow(self.caption(DropZone(self,tag),"Drop files here or click to browse","拖放该物种的文件到这里，或点击多选"))
            name=QLineEdit()
            self.caption(name,"Optional plot label","可选，如 R. padi","setPlaceholderText")
            form.addRow(self.note("Label","物种名称"),name)
            self.species_names.append(name)
            fields={"label":name}
            for key,label in [("gff","GFF3 *"),("fa","FASTA *"),("cds","CDS")]:
                field,box=self.picker({"gff":"*.gff3 / *.gff","fa":"genome.fa / pep.fa","cds":"Optional / 可选 cds.fa"}[key])
                fields[key]=field
                setattr(self,"run_"+key+"_"+tag,field)
                form.addRow(label,box)
                if key=="fa":
                    form.addRow(self.note("Type","类型"),self.fa_types[i])
            self.source_fields.append(fields)
            form.addRow(self.action("Clear species","清空此物种",lambda d=fields,t=self.fa_types[i]:self.clear_species(d,t)))
            row.addWidget(group,1)
            self.species_groups.append(group)
        self.pair_help=self.note("* Required. Use genome DNA or protein FASTA. Add matching CDS with proteins for Ks. DNA alone is not necessarily genomic: check the type.",
                                 "* 为必填项。FASTA 可用基因组或蛋白；用蛋白计算 Ks 时另加 CDS。请勿把 CDS 当作整套基因组。")
        imports.addWidget(self.pair_help)
        self.manifest_box=QGroupBox()
        form=QFormLayout(self.manifest_box)
        self.run_manifest,box=self.picker("species.tsv / YAML")
        form.addRow("TSV / YAML",box)
        form.addRow(self.note("Tab-separated columns: species, gff, genome (or pep, cds). Relative paths start at the manifest folder.",
                               "制表符分列：species、gff、genome（或 pep、cds）。相对路径以清单所在目录为准。"))
        self.comparison=QComboBox()
        self.comparison.addItem("相邻物种比较 / Adjacent (N−1)","adjacent")
        self.comparison.addItem("全部两两比较 / All pairs (N×(N−1)/2)","all")
        form.addRow(self.note("Comparisons","比较范围"),self.comparison)
        self.reuse_folder,box=self.picker("Previous multi project / 原多物种结果目录",True)
        form.addRow(self.note("Reuse from (optional)","复用已有结果（可选）"),box)
        form.addRow(self.note("Same species order, inputs and parameters required. Only missing pairs run; a new folder is created.",
                              "选择已有多物种项目目录后，将核对物种顺序、输入和参数，只补算缺失的物种对。留空则全部新算。"))
        imports.addWidget(self.manifest_box)
        self.analysis_type.currentIndexChanged.connect(self.change_type)
        self.change_type(0)
        form=QFormLayout()
        self.run_outdir,box=self.picker("Output parent folder",True)
        self.run_multi_out=self.run_outdir
        form.addRow(self.note("Save results in *","结果保存到 *"),box)
        imports.addLayout(form)
        imports.addWidget(self.note("A new timestamped folder is created for every run.","每次运行自动新建带时间戳的子目录，不覆盖原结果。"))
        self.inspect_btn=self.action("Check files and IDs →","检查文件与 ID →",self.inspect_inputs,"AccentBtn")
        imports.addWidget(self.inspect_btn)
        settings.addWidget(self.note("02    Check inputs and choose settings","02    确认数据与分析参数",True))
        self.check_text=QPlainTextEdit()
        self.check_text.setReadOnly(True)
        self.check_text.setFixedHeight(105)
        settings.addWidget(self.check_text)
        settings.addWidget(self.note("ID overlap, not assembly identity. Denominator: CDS chromosomes for genomes, FASTA IDs otherwise. Review partial matches.",
                                     "ID 交集仅供初筛。分母为有 CDS 的染色体数，蛋白或 CDS 则为序列数。⚠ 部分匹配，请核对数据版本。"))
        self.back_btn=self.action("← Change inputs","← 返回修改输入",lambda:self.pages.setCurrentWidget(self.import_page))
        settings.addWidget(self.back_btn)
        basic=QFormLayout()
        basic.addRow(self.note("Search mode","搜索模式"),self.run_mode)
        settings.addLayout(basic)
        settings.addWidget(self.note("Start with seq (bundled DIAMOND). Hybrid and 3Di require external tools or precomputed hits.",
                                     "首次建议用“序列”（内置 DIAMOND）。Hybrid 和 3Di 需外部工具或预计算结果。"))
        settings.addWidget(self.tool_status)
        self.plots=self.caption(QCheckBox(),"Generate plots with analysis (adds time)","同步生成图表和预览（耗时稍长）")
        self.plots.setChecked(True)
        settings.addWidget(self.plots)
        self.expand=self.caption(QCheckBox(),"Show advanced settings","展开高级设置")
        settings.addWidget(self.expand)
        self.extra=QGroupBox()
        form=QFormLayout(self.extra)
        form.setRowWrapPolicy(QFormLayout.WrapLongRows)
        self.pair_opts=QGroupBox()
        opts=QFormLayout(self.pair_opts)
        opts.addRow(self.verify)
        for name,title,folder in [("diagnostics","Evidence",False),("run_hits","Seq Hits .m8:",False),
                                  ("run_hits_3di","3Di Hits .m8:",False),("run_struct_a","Struct Dir A:",True),
                                  ("run_struct_b","Struct Dir B:",True)]:
            field,box=self.picker("Optional / 可选",folder)
            setattr(self,name,field)
            opts.addRow(title,box)
        form.addRow(self.pair_opts)
        form.addRow("Selective 3Di:",self.run_selective_3di)
        form.addRow(self.run_cpu_only)
        self.advanced(form,self.picker)
        self.extra.hide()
        self.expand.toggled.connect(self.extra.setVisible)
        self.default_values={k:v.value() for k,v in self.params.items()}
        form.addRow(self.action("Reset advanced settings","恢复高级参数默认值",self.reset_advanced))
        settings.addWidget(self.extra)
        self.run_mode.currentIndexChanged.connect(lambda i:self.expand.setChecked(True) if i else None)
        self.btn_run_pipe=self.action("Run analysis →","开始分析 →",self._on_run_pipeline,"AccentBtn")
        self.btn_run_multi=self.action("Run multiple species →","运行多物种分析 →",self._on_run_multi,"AccentBtn")
        settings.addWidget(self.btn_run_pipe)
        settings.addWidget(self.btn_run_multi)
        progress.addWidget(self.note("03    Analysis log","03    分析进度与日志",True))
        progress.addWidget(self.run_label)
        progress.addLayout(self.controls)
        progress.addWidget(self.log_box)
        progress.addWidget(self.action("Return to input","返回数据导入",lambda:self.new_run(self.analysis_type.currentIndex())))

    @staticmethod
    def clear_species(fields,typ):
        for field in fields.values():
            field.clear()
        typ.setCurrentIndex(0)

    def reset_advanced(self):
        for key,value in self.default_values.items():
            self.params[key].setValue(value)
        for opt in (self.adapt,self.compete,self.auto_perm,self.verify):
            opt.setChecked(False)
        for field in (self.tandem_profile,self.run_hits,self.run_hits_3di,self.run_struct_a,self.run_struct_b,self.diagnostics):
            field.clear()
        for menu in (self.aligner,self.policy,self.run_selective_3di):
            menu.setCurrentIndex(0)
        self.run_cpu_only.setChecked(True)

    def change_type(self,i):
        self.kind.setCurrentIndex(min(i,1))
        self.species_groups[0].setVisible(i<2)
        self.species_groups[1].setVisible(i==0)
        self.pair_help.setVisible(i<2)
        self.manifest_box.setVisible(i==2)

    def new_run(self,i=0):
        if self._worker is not None:
            self.pages.setCurrentWidget(self.progress_page)
            return
        self.analysis_type.setCurrentIndex(i)
        self.pages.setCurrentWidget(self.import_page)

    def select_batch(self,side):
        from PySide6.QtWidgets import QFileDialog
        files,_=QFileDialog.getOpenFileNames(self,"GFF3 + FASTA")
        if files:
            self.assign_files(side,files)

    def assign_files(self,side,paths):
        batch={}
        fields=self.source_fields["ab".index(side)]
        for p in paths:
            key=identify(p)
            if not Path(p).is_file() or key in batch or (fields[key].text() and fields[key].text()!=p):
                QMessageBox.warning(self,"OmniSyn","Ambiguous or occupied field. Clear it or browse separately. / 文件类型重复或已填写，请先清空或逐项选择。")
                return
            batch[key]=p
        for key,p in batch.items():
            fields[key].setText(p)

    def inspect_inputs(self):
        if self._checking:
            return
        i=self.analysis_type.currentIndex()
        rows=[]
        manifest=self.run_manifest.text().strip() if i==2 else ""
        folder=self.run_outdir.text().strip()
        if not folder or not Path(folder).is_dir() or not os.access(folder,os.W_OK):
            QMessageBox.warning(self,"OmniSyn","Choose a writable output folder / 请选择可写的结果目录")
            return
        for n in range((2,1,0)[i]):
            data=self.source_fields[n]
            rows.append(("AB"[n],data["gff"].text().strip(),data["fa"].text().strip(),
                         ["","pep","genome"][self.fa_types[n].currentIndex()],data["cds"].text().strip()))
        if (i==2 and not manifest) or any(not a or not b for _,a,b,_,_ in rows):
            QMessageBox.warning(self,"OmniSyn","Fill all required fields / 请补齐每个物种的注释和序列或物种清单")
            return
        self._checking=True
        self.import_page.setEnabled(False)
        self.nav.setEnabled(False)
        self.message("Checking IDs… / 正在核对文件和 ID…")
        self.checker=Inspector(rows,manifest)
        self.checker.finished.connect(self.checked)
        self.checker.start()

    def checked(self):
        self._checking=False
        self.import_page.setEnabled(True)
        self.nav.setEnabled(True)
        self.message("")
        if self.checker.error:
            QMessageBox.warning(self,"OmniSyn",self.checker.error)
            return
        i=self.analysis_type.currentIndex()
        lines=self.checker.lines+[self.run_outdir.text()]
        if i==2:
            n=len(self.checker.species_names)
            total=n*(n-1)//2 if self.comparison.currentData()=="all" else n-1
            counts=f"{n} 个物种 · {total} 组比较" if self.zh else f"{n} species · {total} comparisons"
            lines=[counts+"    "+self.comparison.currentText(), self.reuse_folder.text().strip() or "New analysis / 全部新算"]+lines
        self.check_text.setPlainText("\n".join(lines))
        self.btn_run_pipe.setVisible(i!=2)
        self.btn_run_multi.setVisible(i==2)
        self.pair_opts.setVisible(i!=2)
        self.verify.setEnabled(i==0)
        self.run_struct_b.setToolTip("B only / 仅双物种")
        self.run_struct_b.setEnabled(i==0)
        self.pages.setCurrentWidget(self.settings_page)
        if any(v.value()!=self.default_values[k] for k,v in self.params.items()) or any(
                f.text() for f in (self.run_hits,self.run_hits_3di,self.run_struct_a,self.run_struct_b,self.tandem_profile,self.diagnostics)):
            self.expand.setChecked(True)
        self.settings_page.verticalScrollBar().setValue(0)

