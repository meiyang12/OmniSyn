"""Presentation strings only: IDs, arguments and plot text remain unchanged."""
from PySide6.QtCore import QSettings, QSignalBlocker, QLocale
from PySide6.QtWidgets import QLabel, QGroupBox, QAbstractButton, QLineEdit, QPlainTextEdit
ZH = {
  "Comparative genomics": "比较基因组分析",
  "Run example": "一键分析示例",
  "Preview charts": "预览示例图",
  "Open result folder": "打开结果文件夹",
  "Select foldseek.exe (optional)": "选择 foldseek.exe（可选）",
  "Check and save 3Di settings": "检查并保存 3Di 配置",
  "Synthetic example complete • Open Project for files": "模拟示例已完成 · 在项目页打开结果文件夹",
  "Running synthetic example…": "正在分析模拟数据，首次运行可能需要几分钟…",
  "OmniSyn Studio": "OmniSyn Studio",
  "Windows Interactive Synteny, WGD & Publication Figure Workbench": "共线性、全基因组复制与科研绘图工作台",
  "Load Demo": "载入示例",
  "Open Run Folder": "打开分析目录",
  "Open Multi-Species Folder": "打开多物种目录",
  "Dataset: Built-in Demo Dataset": "数据集：内置示例",
  "Zoom +": "放大 +",
  "Zoom -": "缩小 −",
  "Fit": "适应窗口",
  "Export SVG (Illustrator)": "导出 SVG（Illustrator）",
  "Export PDF": "导出 PDF",
  "Export PNG (300/600 DPI)": "导出 PNG（300/600 DPI）",
  "Copy CLI Command": "复制命令行",
  "1. Chart Type & Labels": "1. 图表类型与标签",
  "Figure:": "图表：",
  "(Auto title — type custom title to override)": "留空自动生成标题",
  "Title:": "标题：",
  "Species A:": "物种 A：",
  "Species B:": "物种 B：",
  "2. Circos / Macro / Dotplot Options": "2. 圈图、宏观共线性与点图",
  "Color ribbons by:": "连接带颜色：",
  "Max Ks scale:": "Ks 上限：",
  "Min anchors / block:": "每块最少锚点数：",
  "Syntenic Quota:": "共线性配额：",
  "e.g. Chr1,Chr2,Chr3 (blank = all)": "例如 Chr1,Chr2（留空为全部）",
  "Circos chromosomes:": "圈图染色体：",
  "Multi-macro spotlight, e.g. Chr3": "多物种高亮，例如 Chr3",
  "Spotlight Chrom:": "高亮染色体：",
  "Auto-order chromosomes (min crossings)": "自动排序染色体，减少交叉",
  "Auto-flip inverted chromosomes (-)": "自动翻转反向染色体",
  "Circos Track b: Smooth gene density curve": "圈图 b 轨：平滑基因密度",
  "Circos Track c: Heatmap / GC% track": "圈图 c 轨：热图或 GC 含量",
  "Optional genome.fa for Circos GC% track": "可选：GC 轨道 genome.fa",
  "Browse": "浏览",
  "Genome FASTA:": "基因组 FASTA：",
  "Optional RepeatMasker .gff/.out or TE .bed": "可选：RepeatMasker .gff/.out 或 TE .bed",
  "Repeat/TE Track:": "重复序列 / TE：",
  "3. Micro-Synteny Region & Gene Families": "3. 微共线性区域与基因家族",
  "Center Gene:": "中心基因：",
  "Flanking Genes:": "侧翼基因数：",
  "Optional override, e.g. Chr1:100kb-220kb": "可选，例如 Chr1:100kb-220kb",
  "Region (kb/Mb):": "区间（kb/Mb）：",
  "Family Groups:": "家族分组：",
  "4. Figure Size & Export DPI": "4. 图幅与导出分辨率",
  "W:": "宽：",
  "H:": "高：",
  "Inches (0=auto):": "英寸（0 自动）：",
  "Use recommended figure aspect ratio": "使用推荐宽高比",
  "PNG DPI:": "PNG 分辨率：",
  "Render / Refresh Figure": "绘制 / 刷新图表",
  "Journal Theme & Ks Colormap": "期刊主题与 Ks 色带",
  "Preset Theme:": "预设主题：",
  "Ks Colormap:": "Ks 色带：",
  "Chrom Palette:": "染色体配色：",
  "Click Any Color Swatch to Customize": "点击色块自定义",
  "Load Palette YAML": "读取 YAML 配色",
  "Save Palette YAML": "保存 YAML 配色",
  "Apply Colors & Refresh": "应用配色并刷新",
  "Run Pairwise / Self Pipeline (GFF3 + Genome FASTA)": "双物种 / 自比对（GFF3 + FASTA）",
  "...": "...",
  "CPU-only mode (--cpu, no GPU required)": "仅使用 CPU（无需 GPU）",
  "Species A .gff3": "物种 A 的 .gff3",
  "Species A genome.fa OR pep.fa (auto-detected!)": "物种 A 基因组或蛋白 FASTA（自动识别）",
  "Optional Species A cds.fa (if pep.fa supplied)": "可选：物种 A 的 cds.fa",
  "Species B .gff3 (leave blank for self WGD)": "物种 B 的 .gff3（自比对留空）",
  "Species B genome.fa OR pep.fa (auto-detected!)": "物种 B 基因组或蛋白 FASTA（自动识别）",
  "Optional Species B cds.fa": "可选：物种 B 的 cds.fa",
  "Optional precomputed seq .m8 (blank = auto DIAMOND)": "可选：序列 .m8（留空用 DIAMOND）",
  "Optional precomputed 3Di .m8 (for hybrid/3di)": "可选：预计算 3Di .m8",
  "Optional PDB/CIF folder or Foldseek DB (A)": "可选：A 的 PDB/CIF 目录或 Foldseek 库",
  "Optional PDB/CIF folder or Foldseek DB (B)": "可选：B 的 PDB/CIF 目录或 Foldseek 库",
  "Output folder": "输出文件夹",
  "Mode:": "模式：",
  "Selective 3Di:": "选择性 3Di：",
  "GFF3 A:": "GFF3 A：",
  "FASTA A:": "FASTA A：",
  "CDS A (opt):": "CDS A（可选）：",
  "GFF3 B:": "GFF3 B：",
  "FASTA B:": "FASTA B：",
  "CDS B (opt):": "CDS B（可选）：",
  "Seq Hits .m8:": "序列命中 .m8：",
  "3Di Hits .m8:": "3Di 命中 .m8：",
  "Struct Dir A:": "结构目录 A：",
  "Struct Dir B:": "结构目录 B：",
  "Outdir:": "输出目录：",
  "Run Pairwise / Self & Load Results": "运行双物种 / 自比对并载入结果",
  "Multi-Species One-Click (3+ Genomes Manifest TSV)": "多物种分析（至少 3 个基因组）",
  "3-col species.tsv (species, gff, genome/pep)": "三列 TSV：物种、GFF、基因组或蛋白",
  "Multi-species output folder": "多物种输出目录",
  "Manifest TSV:": "清单 TSV：",
  "Run Multi-Species & Load 4-Track Macro": "运行多物种分析并载入四轨图",
  "Pipeline status & reproducible CLI logs appear here...": "流程状态和可复现命令日志显示在这里…",
  "Circos WGD Ring (4-Track)": "全基因组复制圈图（四轨）",
  "Macro-Synteny Ribbon (2-Species)": "双物种宏观共线性图",
  "Multi-Species Macro-Synteny (4-Track)": "多物种宏观共线性图（四轨）",
  "Whole-Genome Ks Dotplot": "全基因组 Ks 点图",
  "Micro-Synteny (Multi-Family Locus)": "多家族微共线性图",
  "Pairwise Micro-Synteny Locus": "双物种微共线性图",
  "WGD Ks Peaks + 6-Class Duplication": "Ks 峰与六类基因复制",
  "Syntenic Depth Histogram": "共线性深度直方图",
  "Subgenome Fractionation Bias": "染色体基因保留率",
  "Sequence vs 3Di Structural Gain": "序列与 3Di 对比",
  "Collinear (+)": "正向 (+)",
  "Inverted (-)": "反向 (-)",
  "3Di Rescued": "3Di 候选",
  "Highlight": "高亮",
  "Sequence": "序列",
  "Track A Bar": "轨道 A",
  "Track B Bar": "轨道 B",
  "Gene (+)": "基因 (+)",
  "WGD Dup": "全基因组复制",
  "Tandem Dup": "串联复制",
  "Proximal Dup": "近端复制",
  "Transposed": "转座复制",
  "Select Directory": "选择目录",
  "Select File": "选择文件",
  "Missing Index": "缺少索引",
  "Render Error": "绘图错误",
  "Export Error": "导出错误",
  "Pipeline Error": "分析失败",
  "Missing Inputs": "缺少输入",
  "Please select GFF3 A, FASTA A (genome or pep), and Output Folder.": "请选择物种 A 的 GFF3、基因组或蛋白 FASTA 和输出目录。",
  "Please select a 3-column Manifest TSV and Output Folder.": "请选择三列 TSV 清单和输出目录。",
  "Select Genome FASTA for GC% Track": "选择 GC 轨道的基因组 FASTA",
  "Select RepeatMasker .gff/.out or TE .bed Track": "选择 RepeatMasker 或 TE 轨道",
  "Open OmniSyn Run Directory (--run-dir)": "打开分析目录 (--run-dir)",
  "Open OmniSyn Multi-Species Directory (--multi-dir)": "打开多物种目录 (--multi-dir)",
  "Copied reproducible CLI command to clipboard!": "分析命令已复制到剪贴板。",
  "auto": "自动",
  "ks": "Ks",
  "orientation": "方向",
  "chrom": "染色体",
  "None": "不限",
  "seq": "序列",
  "hybrid": "混合",
  "3di": "3Di",
  "query": "查询端",
  "both": "两端",
  "off": "关闭",
  "Chromosome retention": "染色体基因保留率",
  "3Di candidate": "3Di 候选"
}

ZH.update({
    "Reopen recent project": "重新打开最近项目",
    "Filter rows by gene ID or text": "按基因 ID 或关键词过滤，回车搜索",
    "Locate anchor": "定位锚点",
    "Previous": "上一页",
    "Next": "下一页",
    "Export verified results ZIP": "打包导出已核验的结果表",
    "Only verified projects can be exported": "仅可导出已核验的项目",
    "Enter an exact anchor gene in a pair or self project": "请输入双物种或自比对项目中的完整锚点基因 ID",
    "Cannot open project": "无法打开项目",
    "Project loaded; select a chart to preview": "项目已加载，可选择图表预览",
    "ProstT5 model folder": "ProstT5 模型目录",
    "Cancel task": "取消任务",
    "Cancelled": "任务已取消",
    "Pairwise": "双物种",
    "Self": "单物种自比对",
    "Analysis type": "分析类型",
    "Output parent folder": "项目保存位置（自动建子目录）",
    "Hybrid policy": "融合策略",
    "Aligner": "比对工具",
    "permutations": "置换次数（0 不检验）",
    "threads": "线程（0 自动）",
    "seed": "随机种子",
    "fdr": "经验 FDR 阈值",
    "cscore": "序列 C-score",
    "cscore-3di": "结构 C-score",
    "top-k": "保留命中数",
    "max-gap": "最大步长",
    "min-anchors": "最少锚点数",
    "min-score": "最低链分数",
    "min-pep-len": "最短蛋白长度",
    "Species B .gff3": "物种 B 注释 GFF3",
    "No current plot": "暂无有效图形",
    "Copy analysis CLI": "复制分析命令",
    "No saved command": "没有已保存的命令",
    "Advanced settings": "高级参数",
    "Run and load results": "运行并加载结果",
    "No results for this chart": "当前项目没有此项数据",
    "Task running; cancel before closing": "任务运行中，请先取消任务再关闭"
})

ZH.update({"Reverse sequence check (paired seq/hybrid)":"反向序列验证（双物种序列或混合模式）","Independent TSV (optional)":"外部双向验证 TSV（可选）","Evidence":"证据表"})
ZH["Clear pair-only verification fields for multi mode"]="多物种分析请清空双物种反向验证与外部证据选项"
class Languages:
    def setup_language(self):
        self._prefs = QSettings("OmniSyn", "Studio")
        self._en_title = self.windowTitle()
        self._labels = []
        for cls, get, put in [(QLabel,'text','setText'),(QGroupBox,'title','setTitle'),
                              (QAbstractButton,'text','setText'),(QLineEdit,'placeholderText','setPlaceholderText'),
                              (QPlainTextEdit,'placeholderText','setPlaceholderText')]:
            for w in self.findChildren(cls):
                if w is self.data_badge:
                    continue
                s=getattr(w,get)()
                if s in ZH:
                    self._labels.append((getattr(w,put),s))
                elif s.startswith('Seq Aligner:'):
                    self._labels.append((getattr(w,put),s))
        self._swatch_labels={k:w.label_text for k,w in self._color_swatches.items()}
        self._options={}
        for box in (self.kind,self.combo_chart,self.run_mode,self.run_selective_3di,self.combo_color_by,self.combo_quota):
            self._options[box]=[box.itemText(i) for i in range(box.count())]
        self.lang_btn.clicked.connect(lambda: self.switch_language(not self.zh))
        default='zh' if QLocale.system().name().startswith('zh') else 'en'
        self.switch_language(self._prefs.value("language",default)=='zh',False)

    def local(self,s):
        if not self.zh:
            return s
        if s in ZH:
            return ZH[s]
        if s.startswith('Seq Aligner:'):
            return s.replace('Seq Aligner:', '序列比对：').replace('missing','未检测到').replace('use precomputed 3Di .m8 or Linux HPC','使用预计算 .m8 或 Linux 集群')
        for a,b in [('Dataset: ','数据集：'),('Saved palette YAML','配色文件已保存'),('Rendered .','找不到已绘制的 .'),('Export Publication','导出图片'),('Exported ','已导出 '),('Render error: ','绘图错误：'),('Rendered ','已绘制 ')]:
            if s.startswith(a):
                return b+s[len(a):].replace('  |  Theme:', '  |  主题：').replace('  |  Cmap:', '  |  色带：').replace(' file not available.', ' 文件。')
        return s

    def option(self,box):
        return self._options[box][box.currentIndex()] if hasattr(self,'_options') else box.currentText()

    def badge(self,s):
        self._badge=s
        self.data_badge.setText(self.local(s))

    def message(self,s):
        self._status=s
        self.status_bar.showMessage(self.local(s))

    def switch_language(self,zh,save=True):
        self.zh=zh
        self.lang_btn.setText("English" if zh else "简体中文")
        self.setWindowTitle(self._en_title.split(' — ')[0]+' — 比较基因组与科研绘图工作台' if zh else self._en_title)
        for put,s in self._labels:
            put(self.local(s))
        for i,s in enumerate(['图表参数','配色主题','运行分析','项目'] if zh else ['Figure','Colors','Analysis','Project']):
            self.tabs.setTabText(i,s)
        for w,items in self._options.items():
            with QSignalBlocker(w):
                for i,label in enumerate(items):
                    w.setItemText(i,self.local(label))
        for k,w in self._color_swatches.items():
            w.label_text=self.local(self._swatch_labels[k])
            w._refresh_style()
        self.badge(getattr(self,'_badge','Dataset: Built-in Demo Dataset'))
        self.message(getattr(self,'_status',''))
        if save:
            self._prefs.setValue("language","zh" if zh else "en")
            self._prefs.sync()
        self.refresh_tools()
        self.refresh_guide()
        self.sync_chart_nav()
