"""OmniSyn Studio — Native PySide6 (Qt 6) Windows Desktop Workbench for Interactive Publication Plotting."""

from __future__ import annotations

import json
import shutil
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QColor, QFont, QPixmap
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGraphicsPixmapItem,
    QGraphicsScene,
    QGraphicsView,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QStatusBar,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from omnisyn import __version__
from omnisyn.analysis.pan_synteny import compute_fractionation_bias, plot_fractionation_bias
from omnisyn.analysis.syntenic_depth import compute_syntenic_depth, filter_blocks_by_quota, parse_quota
from omnisyn.gui.demo_data import StudioDataset, build_demo_dataset
from omnisyn.io.fasta import detect_fasta_alphabet
from omnisyn.io.gff_prep import load_bed
from omnisyn.plotting import (
    parse_genomic_region,
    parse_highlight_groups,
    plot_circos_wgd,
    plot_dual_mode_gain,
    plot_dup_ks_panel,
    plot_ks_dotplot,
    plot_macro_ribbon,
    plot_micro_locus,
    plot_multi_macro_ribbon,
    plot_multi_micro_locus,
    plot_syntenic_depth,
)
from omnisyn.plotting.style import PALETTE, THEMES, set_active_theme


CHART_TYPES = [
    ("Circos WGD Ring (4-Track)", "circos"),
    ("Macro-Synteny Ribbon (2-Species)", "macro"),
    ("Multi-Species Macro-Synteny (4-Track)", "multi-macro"),
    ("Whole-Genome Ks Dotplot", "dotplot"),
    ("Micro-Synteny (Multi-Family Locus)", "multi-micro"),
    ("Pairwise Micro-Synteny Locus", "micro"),
    ("WGD Ks Peaks + 6-Class Duplication", "dup-ks"),
    ("Syntenic Depth Histogram", "depth"),
    ("Chromosome retention", "fractionation"),
    ("Sequence vs 3Di Structural Gain", "gain"),
]

CMAP_CHOICES = [
    "RdYlBu_r",
    "viridis_r",
    "plasma_r",
    "coolwarm",
    "Spectral_r",
    "cividis_r",
    "magma_r",
    "YlGnBu",
    "PuBu",
]


class ZoomableCanvas(QGraphicsView):
    """Smooth high-DPI zoomable & draggable figure preview canvas."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self._pixmap_item: Optional[QGraphicsPixmapItem] = None
        self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setStyleSheet("QGraphicsView { background: #F1F5F9; border: 1px solid #CBD5E1; border-radius: 8px; }")

    def set_image(self, image_path: Path) -> None:
        self._pixmap_item=None
        self._scene.clear()
        pm = QPixmap(str(image_path))
        if pm.isNull():
            return
        self._pixmap_item = self._scene.addPixmap(pm)
        self._pixmap_item.setTransformationMode(Qt.TransformationMode.SmoothTransformation)
        self._scene.setSceneRect(pm.rect())
        self.fit_view()

    def fit_view(self) -> None:
        if self._pixmap_item is not None:
            self.fitInView(self._pixmap_item, Qt.AspectRatioMode.KeepAspectRatio)

    def wheelEvent(self, event) -> None:  # type: ignore[override]
        factor = 1.15 if event.angleDelta().y() > 0 else (1.0 / 1.15)
        self.scale(factor, factor)


class ColorSwatchButton(QPushButton):
    """Clickable color swatch button launching native Qt color picker."""

    colorChanged = Signal(str, str)

    def __init__(self, key: str, label: str, hex_color: str, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.key = key
        self.label_text = label
        self._hex = hex_color
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setFixedHeight(26)
        self._refresh_style()
        self.clicked.connect(self._pick)

    @property
    def hex_color(self) -> str:
        return self._hex

    def set_hex(self, hex_color: str) -> None:
        self._hex = hex_color
        self._refresh_style()

    def _refresh_style(self) -> None:
        c = QColor(self._hex)
        lum = 0.299 * c.red() + 0.587 * c.green() + 0.114 * c.blue()
        fg = "#0F172A" if lum > 150 else "#FFFFFF"
        self.setText(f"{self.label_text}  {self._hex.upper()}")
        self.setStyleSheet(
            f"QPushButton {{ background-color: {self._hex}; color: {fg}; "
            f"border: 1px solid #94A3B8; border-radius: 5px; font-size: 11px; font-weight: 600; padding: 2px 6px; }}"
            f"QPushButton:hover {{ border: 1.5px solid #0F172A; }}"
        )

    def _pick(self) -> None:
        chosen = QColorDialog.getColor(QColor(self._hex), self, f"Pick color for {self.label_text}")
        if chosen.isValid():
            self.set_hex(chosen.name())
            self.colorChanged.emit(self.key, self._hex)


from .workspace import Projects
from .projects import available
from PySide6.QtCore import QTimer, QSignalBlocker
from PySide6.QtWidgets import QProgressBar
import subprocess, shlex

from .language import Languages


from .guide import Guide


class OmniSynStudioWindow(Guide, Projects, Languages, QMainWindow):
    """Main window for OmniSyn Studio."""

    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle(f"OmniSyn Studio v{__version__} — Interactive Comparative Genomics & Publication Figure Workbench")
        screen = QApplication.primaryScreen().availableGeometry()
        self.resize(min(1280, screen.width()-40), min(820, screen.height()-70))

        self._tmp_dir = Path(tempfile.mkdtemp(prefix="omnisyn_studio_"))
        self._last_prefix: Optional[Path] = None
        self._dataset: StudioDataset = build_demo_dataset()
        self._color_swatches: Dict[str, ColorSwatchButton] = {}
        self._worker = None

        self._apply_qt_stylesheet()
        self.wording=[]
        self._build_ui()
        self.setup_language()
        self.restore_tools()
        self.history.addItems(self._prefs.value('projects',[],type=list) or [])
        self.refresh_guide()
        self.refresh_tables()
        self._sync_swatches_from_theme("default")
        self.combo_cmap.setCurrentText("RdYlBu_r")
        self.reset_view()
        with QSignalBlocker(self.combo_chart):
            self.combo_chart.setCurrentIndex(-1)
        self.message("")

    def closeEvent(self, event) -> None:  # type: ignore[override]
        if self._checking or self._worker is not None:
            event.ignore()
            self.message(self.local("Task running; cancel before closing"))
            return
        shutil.rmtree(self._tmp_dir, ignore_errors=True)
        super().closeEvent(event)

    def _apply_qt_stylesheet(self) -> None:
        self.setStyleSheet(
            """
            QMainWindow { background: #F8FAFC; }
            QWidget { font-family: "Segoe UI", "Microsoft YaHei UI", Arial, sans-serif; color: #0F172A; }
            QGroupBox {
                font-weight: 700; font-size: 12px; color: #1E293B;
                border: 1px solid #E2E8F0; border-radius: 8px;
                margin-top: 10px; padding-top: 10px; background: #FFFFFF;
            }
            QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 6px; }
            QPushButton {
                background: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 6px;
                padding: 5px 10px; font-size: 12px; color: #1E293B;
            }
            QPushButton:hover { background: #F1F5F9; border-color: #94A3B8; }
            QPushButton#PrimaryBtn {
                background: #1D3557; color: #FFFFFF; border: none; font-weight: 700; padding: 8px 14px;
            }
            QPushButton#PrimaryBtn:hover { background: #274C77; }
            QPushButton#AccentBtn {
                background: #0F766E; color: #FFFFFF; border: none; font-weight: 600; padding: 6px 12px;
            }
            QPushButton#AccentBtn:hover { background: #115E59; }
            QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox {
                background: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 5px;
                padding: 4px 6px; font-size: 12px;
            }
            QTabWidget::pane { border: 1px solid #E2E8F0; border-radius: 8px; background: #F8FAFC; }
            QTabBar::tab {
                background: #E2E8F0; color: #334155; padding: 7px 14px;
                border-top-left-radius: 6px; border-top-right-radius: 6px; margin-right: 2px; font-weight: 600;
            }
            QTabBar::tab:selected { background: #FFFFFF; color: #0F172A; }
            """
        )

    def _build_ui(self) -> None:
        central = QWidget()
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(10, 8, 10, 8)
        root.setSpacing(8)

        # --- Top Brand & Quick Actions Bar ---
        top_bar = QFrame()
        top_bar.setStyleSheet("QFrame { background: #1D3557; border-radius: 8px; }")
        tb_lay = QHBoxLayout(top_bar)
        tb_lay.setContentsMargins(14, 8, 14, 8)

        brand = QLabel("OmniSyn Studio")
        brand.setStyleSheet("color: #FFFFFF; font-size: 17px; font-weight: 800;")
        sub_lbl = QLabel("Comparative genomics")
        sub_lbl.setStyleSheet("color: #CBD5E1; font-size: 12px; margin-left: 8px;")
        tb_lay.addWidget(brand)
        self.nav=top_bar
        sub_lbl.hide()
        tb_lay.addStretch(1)

        self.example_btn = QPushButton("Run example")
        self.example_btn.clicked.connect(self.run_example)
        btn_demo = QPushButton("Preview charts")
        btn_demo.clicked.connect(self._on_load_demo)
        btn_open_run = QPushButton("Open Run Folder")
        btn_open_run.clicked.connect(self._on_open_run_dir)
        btn_open_multi = QPushButton("Open Multi-Species Folder")
        btn_open_multi.clicked.connect(self._on_open_multi_dir)
        self.lang_btn = QPushButton("简体中文")
        self.lang_btn.setAccessibleName("Language / 语言")
        self.result_btn=self.action("Results","分析结果",lambda:self.pages.setCurrentWidget(self.gallery))
        self.result_btn.setEnabled(False)
        self.task_btn=self.action("Task log","任务日志",lambda:self.pages.setCurrentWidget(self.progress_page))
        self.task_btn.hide()
        for b in (self.action("Home","首页",lambda:self.pages.setCurrentWidget(self.home)),
                  self.action("Import data","导入数据",self.new_run),btn_open_run,
                  self.task_btn,self.result_btn,self.example_btn,self.lang_btn):
            b.setStyleSheet(
                "QPushButton { background: rgba(255,255,255,0.14); color: #FFFFFF; "
                "border: 1px solid rgba(255,255,255,0.28); border-radius: 5px; padding: 5px 10px; font-weight: 600; }"
                "QPushButton:hover { background: rgba(255,255,255,0.24); }"
            )
            tb_lay.addWidget(b)
        self.example_btn.setStyleSheet("QPushButton{background:#0F766E;color:white;border-radius:5px;padding:6px 12px;font-weight:700} QPushButton:hover{background:#115E59} QPushButton:disabled{background:#64748B}")
        root.addWidget(top_bar)

        # --- Main Horizontal Splitter: Left Controls | Right Live Preview ---
        splitter = QSplitter(Qt.Orientation.Horizontal)
        

        # Left Panel (Tabs)
        self.tabs = tabs = QTabWidget()
        tabs.setMinimumWidth(420)
        tabs.setMaximumWidth(500)
        tabs.addTab(self._build_design_tab(), "图表参数")
        tabs.addTab(self._build_colors_tab(), "配色主题")
        tabs.addTab(self._build_pipeline_tab(), "运行分析")
        tabs.addTab(self.project_tab(), "Project")
        splitter.addWidget(tabs)

        # Right Panel (Canvas + Export Toolbar)
        right_panel = QWidget()
        r_lay = QVBoxLayout(right_panel)
        r_lay.setContentsMargins(6, 0, 0, 0)
        r_lay.setSpacing(6)

        # Canvas toolbar
        self.add_navigation(r_lay)
        c_bar = QHBoxLayout()
        self.data_badge = QLabel("Dataset: Built-in Demo Dataset")
        self.data_badge.setWordWrap(True)
        self.data_badge.setStyleSheet("font-weight: 600; color: #334155;")
        c_bar.addWidget(self.data_badge)
        c_bar.addStretch(1)

        btn_zin = QPushButton("Zoom +")
        btn_zin.clicked.connect(lambda: self.canvas.scale(1.2, 1.2))
        btn_zout = QPushButton("Zoom -")
        btn_zout.clicked.connect(lambda: self.canvas.scale(1 / 1.2, 1 / 1.2))
        btn_fit = QPushButton("Fit")
        btn_fit.clicked.connect(lambda: self.canvas.fit_view())
        for b in (btn_zin, btn_zout, btn_fit):
            c_bar.addWidget(b)
        r_lay.addLayout(c_bar)

        self.canvas = ZoomableCanvas()
        r_lay.addWidget(self.canvas, stretch=1)

        # Bottom export bar
        exp_bar = QHBoxLayout()
        btn_svg = QPushButton("Export SVG (Illustrator)")
        btn_svg.setObjectName("AccentBtn")
        btn_svg.clicked.connect(lambda: self._export_figure("svg"))

        btn_pdf = QPushButton("Export PDF")
        btn_pdf.setObjectName("AccentBtn")
        btn_pdf.clicked.connect(lambda: self._export_figure("pdf"))

        btn_png = QPushButton("Export PNG (300/600 DPI)")
        btn_png.clicked.connect(lambda: self._export_figure("png"))

        self.export_buttons = (btn_svg,btn_pdf,btn_png)
        btn_cli = QPushButton("Copy analysis CLI")
        btn_cli.clicked.connect(self._copy_cli_command)

        exp_bar.addWidget(btn_svg)
        exp_bar.addWidget(btn_pdf)
        exp_bar.addWidget(btn_png)
        exp_bar.addStretch(1)
        exp_bar.addWidget(btn_cli)
        r_lay.addLayout(exp_bar)

        splitter.addWidget(right_panel)
        splitter.setSizes([440, 940])

        self.setup_pages(root,splitter)
        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self.status_bar.showMessage("Ready — Interactive OmniSyn Studio loaded with demo data.")

    def _build_design_tab(self) -> QWidget:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setSpacing(8)

        # 1. Chart type & titles
        gb_chart = QGroupBox("1. Chart Type & Labels")
        f1 = QFormLayout(gb_chart)
        self.combo_chart = QComboBox()
        for label, key in CHART_TYPES:
            self.combo_chart.addItem(label, key)
        self.combo_chart.setCurrentIndex(-1)
        self.combo_chart.currentIndexChanged.connect(self.render_current_figure)
        f1.addRow("Figure:", self.combo_chart)

        self.edit_title = QLineEdit()
        self.edit_title.setPlaceholderText("(Auto title — type custom title to override)")
        f1.addRow("Title:", self.edit_title)

        self.edit_sp_a = QLineEdit(self._dataset.species_a)
        self.edit_sp_b = QLineEdit(self._dataset.species_b)
        f1.addRow("Species A:", self.edit_sp_a)
        f1.addRow("Species B:", self.edit_sp_b)
        lay.addWidget(gb_chart)

        # 2. Circos & Macro controls
        gb_macro = QGroupBox("2. Circos / Macro / Dotplot Options")
        f2 = QFormLayout(gb_macro)

        self.combo_color_by = QComboBox()
        self.combo_color_by.addItems(["auto", "ks", "chrom", "orientation"])
        f2.addRow("Color ribbons by:", self.combo_color_by)

        self.spin_ks_vmax = QDoubleSpinBox()
        self.spin_ks_vmax.setRange(0.2, 5.0)
        self.spin_ks_vmax.setSingleStep(0.2)
        self.spin_ks_vmax.setValue(1.6)
        f2.addRow("Max Ks scale:", self.spin_ks_vmax)

        self.spin_min_anc = QSpinBox()
        self.spin_min_anc.setRange(1, 500)
        self.spin_min_anc.setValue(5)
        f2.addRow("Min anchors / block:", self.spin_min_anc)

        self.combo_quota = QComboBox()
        self.combo_quota.addItems(["None", "1:1", "1:2", "2:1", "2:2"])
        f2.addRow("Syntenic Quota:", self.combo_quota)

        self.edit_chroms_a = QLineEdit()
        self.edit_chroms_a.setPlaceholderText("e.g. Chr1,Chr2,Chr3 (blank = all)")
        f2.addRow("Circos chromosomes:", self.edit_chroms_a)

        self.edit_hl_chrom = QLineEdit()
        self.edit_hl_chrom.setPlaceholderText("Multi-macro spotlight, e.g. Chr3")
        f2.addRow("Spotlight Chrom:", self.edit_hl_chrom)

        self.chk_auto_order = QCheckBox("Auto-order chromosomes (min crossings)")
        self.chk_auto_order.setChecked(True)
        self.chk_auto_flip = QCheckBox("Auto-flip inverted chromosomes (-)")
        self.chk_auto_flip.setChecked(True)
        self.chk_circos_dens = QCheckBox("Circos Track b: Smooth gene density curve")
        self.chk_circos_dens.setChecked(True)
        self.chk_circos_sec = QCheckBox("Circos Track c: Heatmap / GC% track")
        self.chk_circos_sec.setChecked(True)
        f2.addRow(self.chk_auto_order)
        f2.addRow(self.chk_auto_flip)
        f2.addRow(self.chk_circos_dens)
        f2.addRow(self.chk_circos_sec)

        row_gfa = QHBoxLayout()
        self.edit_genome_fa = QLineEdit()
        self.edit_genome_fa.setPlaceholderText("Optional genome.fa for Circos GC% track")
        btn_gfa = QPushButton("Browse")
        btn_gfa.clicked.connect(self._browse_genome_fa)
        row_gfa.addWidget(self.edit_genome_fa)
        row_gfa.addWidget(btn_gfa)
        f2.addRow("Genome FASTA:", row_gfa)

        row_rep = QHBoxLayout()
        self.edit_repeat_track = QLineEdit()
        self.edit_repeat_track.setPlaceholderText("Optional RepeatMasker .gff/.out or TE .bed")
        btn_rep = QPushButton("Browse")
        btn_rep.clicked.connect(self._browse_repeat_track)
        row_rep.addWidget(self.edit_repeat_track)
        row_rep.addWidget(btn_rep)
        f2.addRow("Repeat/TE Track:", row_rep)
        lay.addWidget(gb_macro)

        # 3. Micro-synteny controls
        gb_micro = QGroupBox("3. Micro-Synteny Region & Gene Families")
        f3 = QFormLayout(gb_micro)

        self.edit_around_gene = QLineEdit("CYP6CY2")
        f3.addRow("Center Gene:", self.edit_around_gene)

        self.spin_flank = QSpinBox()
        self.spin_flank.setRange(2, 30)
        self.spin_flank.setValue(8)
        f3.addRow("Flanking Genes:", self.spin_flank)

        self.edit_region = QLineEdit()
        self.edit_region.setPlaceholderText("Optional override, e.g. Chr1:100kb-220kb")
        f3.addRow("Region (kb/Mb):", self.edit_region)

        self.edit_hl_groups = QLineEdit("P450:CYP6CY1,CYP6CY2,CYP6CY3;UGT:UGT344A1,UGT344A2;ABC:ABCG1,ABCG2")
        f3.addRow("Family Groups:", self.edit_hl_groups)
        lay.addWidget(gb_micro)

        # 4. Canvas dimensions & Render button
        gb_dim = QGroupBox("4. Figure Size & Export DPI")
        f4 = QFormLayout(gb_dim)
        dim_row = QHBoxLayout()
        self.spin_w = QDoubleSpinBox()
        self.spin_w.setRange(4.0, 24.0)
        self.spin_w.setValue(10.5)
        self.spin_h = QDoubleSpinBox()
        self.spin_h.setRange(3.0, 20.0)
        self.spin_h.setValue(6.5)
        dim_row.addWidget(QLabel("W:"))
        dim_row.addWidget(self.spin_w)
        dim_row.addWidget(QLabel("H:"))
        dim_row.addWidget(self.spin_h)
        f4.addRow("Inches (0=auto):", dim_row)

        self.chk_auto_size = QCheckBox("Use recommended figure aspect ratio")
        self.chk_auto_size.setChecked(True)
        f4.addRow(self.chk_auto_size)

        self.combo_dpi = QComboBox()
        self.combo_dpi.addItems(["300", "600", "150"])
        f4.addRow("PNG DPI:", self.combo_dpi)
        lay.addWidget(gb_dim)

        btn_render = QPushButton("Render / Refresh Figure")
        btn_render.setObjectName("PrimaryBtn")
        btn_render.clicked.connect(self.render_current_figure)
        lay.addWidget(btn_render)
        lay.addStretch(1)

        scroll.setWidget(w)
        return scroll

    def _build_colors_tab(self) -> QWidget:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setSpacing(8)

        gb_th = QGroupBox("Journal Theme & Ks Colormap")
        f = QFormLayout(gb_th)
        self.combo_theme = QComboBox()
        self.combo_theme.addItems(list(THEMES.keys()))
        self.combo_theme.currentTextChanged.connect(self._on_theme_changed)
        f.addRow("Preset Theme:", self.combo_theme)

        self.combo_cmap = QComboBox()
        self.combo_cmap.addItems(CMAP_CHOICES)
        self.combo_cmap.currentTextChanged.connect(self.render_current_figure)
        f.addRow("Ks Colormap:", self.combo_cmap)

        self.edit_chrom_palette = QLineEdit(
            "#4E79A7,#6B9AC4,#59A14F,#76B7B2,#E19D5B,#D3725B,#9C759F,#8D99AE"
        )
        f.addRow("Chrom Palette:", self.edit_chrom_palette)
        lay.addWidget(gb_th)

        gb_sw = QGroupBox("Click Any Color Swatch to Customize")
        grid = QGridLayout(gb_sw)
        swatch_defs = [
            ("collinear", "Collinear (+)"),
            ("inverted", "Inverted (-)"),
            ("3di_accent", "3Di candidate"),
            ("highlight", "Highlight"),
            ("seq", "Sequence"),
            ("chr_a", "Track A Bar"),
            ("chr_b", "Track B Bar"),
            ("gene_plus", "Gene (+)"),
            ("wgd", "WGD Dup"),
            ("tandem", "Tandem Dup"),
            ("proximal", "Proximal Dup"),
            ("transposed", "Transposed"),
        ]
        for idx, (key, lbl) in enumerate(swatch_defs):
            sw = ColorSwatchButton(key, lbl, PALETTE.get(key, "#334155"))
            sw.colorChanged.connect(self._on_swatch_changed)
            self._color_swatches[key] = sw
            grid.addWidget(sw, idx // 2, idx % 2)
        lay.addWidget(gb_sw)

        row_yml = QHBoxLayout()
        btn_load_yml = QPushButton("Load Palette YAML")
        btn_load_yml.clicked.connect(self._load_palette_yaml)
        btn_save_yml = QPushButton("Save Palette YAML")
        btn_save_yml.clicked.connect(self._save_palette_yaml)
        row_yml.addWidget(btn_load_yml)
        row_yml.addWidget(btn_save_yml)
        lay.addLayout(row_yml)

        btn_apply = QPushButton("Apply Colors & Refresh")
        btn_apply.setObjectName("PrimaryBtn")
        btn_apply.clicked.connect(self.render_current_figure)
        lay.addWidget(btn_apply)
        lay.addStretch(1)

        scroll.setWidget(w)
        return scroll

    def _build_pipeline_tab(self) -> QWidget:
        def _picker_row(placeholder: str, is_dir: bool = False) -> tuple[QLineEdit, QHBoxLayout]:
            le = QLineEdit()
            le.setPlaceholderText(placeholder)
            btn = self.caption(QPushButton(),"Browse","选择")
            btn.setMinimumWidth(66)

            def _browse() -> None:
                if is_dir:
                    p = QFileDialog.getExistingDirectory(self, self.local("Select Directory"))
                else:
                    p, _ = QFileDialog.getOpenFileName(self, self.local("Select File"))
                if p:
                    le.setText(p)

            btn.clicked.connect(_browse)
            row = QHBoxLayout()
            row.addWidget(le)
            row.addWidget(btn)
            return le, row

        self.picker=_picker_row
        self.kind = QComboBox()
        self.kind.addItems(["Pairwise","Self"])

        self.fa_types=[]
        for tag in "AB":
            typ=QComboBox()
            typ.addItems(["Auto / 自动","Protein / 蛋白","Genome / 基因组"])

            self.fa_types.append(typ)
        self.run_mode = QComboBox()
        self.run_mode.addItems(["seq", "hybrid", "3di"])
        self.run_selective_3di = QComboBox()
        self.run_selective_3di.addItems(["both", "query", "off"])
        self.run_cpu_only = QCheckBox("CPU-only mode (--cpu, no GPU required)")
        self.run_cpu_only.setChecked(True)

        self.verify=QCheckBox("Reverse sequence check (paired seq/hybrid)")
        from omnisyn.utils.runner import find_executable

        dia_path = find_executable(["diamond", "mmseqs", "blastp"])
        fs_path = find_executable(["foldseek"])
        dia_txt = f"Seq Aligner: {Path(dia_path).name}" if dia_path else "Seq Aligner: missing"
        fs_txt = f"3Di Foldseek: {Path(fs_path).name}" if fs_path else "3Di Foldseek: use precomputed 3Di .m8 or Linux HPC"
        lbl_tool = self.tool_status = QLabel(f"{dia_txt}  |  {fs_txt}")
        lbl_tool.setWordWrap(True)
        lbl_tool.setStyleSheet(
            f"font-size: 11px; font-weight: 600; color: {'#0F766E' if dia_path else '#B45309'}; padding: 2px 4px;"
        )
        self.run_label=QLabel()
        self.run_label.setWordWrap(True)

        self.progress=QProgressBar()
        self.progress.setRange(0,1)
        self.progress.setValue(0)
        self.elapsed=QLabel()
        self.cancel_btn=QPushButton("Cancel task")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self.stop_process)
        self.clock=QTimer(self)
        self.clock.timeout.connect(self.update_clock)
        bar=QHBoxLayout()
        for item in [self.progress,self.elapsed,self.cancel_btn]:
            bar.addWidget(item)
        self.controls=bar
        self.log_box = QPlainTextEdit()
        self.log_box.setMaximumBlockCount(1000)
        self.log_box.setReadOnly(True)
        self.log_box.setMinimumHeight(120)
        self.log_box.setPlaceholderText("Pipeline status & reproducible CLI logs appear here...")
        return QWidget()

    # --- Event Handlers ---

    def _sync_swatches_from_theme(self, theme_name: str) -> None:
        set_active_theme(theme=theme_name)
        for key, sw in self._color_swatches.items():
            if key in PALETTE:
                sw.set_hex(PALETTE[key])
        t_cmap = str(THEMES[theme_name]["ks_cmap"])
        idx = self.combo_cmap.findText(t_cmap)
        if idx >= 0:
            self.combo_cmap.blockSignals(True)
            self.combo_cmap.setCurrentIndex(idx)
            self.combo_cmap.blockSignals(False)

    def _on_theme_changed(self, theme_name: str) -> None:
        self._sync_swatches_from_theme(theme_name)
        self.render_current_figure()

    def _on_swatch_changed(self, _key: str, _hex: str) -> None:
        self.render_current_figure()

    def _browse_genome_fa(self) -> None:
        p, _ = QFileDialog.getOpenFileName(self, self.local("Select Genome FASTA for GC% Track"))
        if p:
            self.edit_genome_fa.setText(p)
            self._dataset.genome_fa_path = p
            self.render_current_figure()

    def _browse_repeat_track(self) -> None:
        p, _ = QFileDialog.getOpenFileName(self, self.local("Select RepeatMasker .gff/.out or TE .bed Track"))
        if p:
            self.edit_repeat_track.setText(p)
            self.render_current_figure()

    def _on_load_demo(self) -> None:
        self._chart_titles.clear()
        self._current_key=None
        self.edit(0)
        self.result_btn.setEnabled(False)
        self._root,self._meta=None,{}
        self._multi_project=None
        self._scope=0
        self._view_states.clear()
        self._choices.clear()
        self._thumbs.clear()
        self.sync_scope()
        self._dataset = build_demo_dataset()
        with QSignalBlocker(self.combo_chart):
            self.combo_chart.setCurrentIndex(0)
        self.refresh_tables()
        for edit in (self.edit_genome_fa,self.edit_repeat_track,self.edit_title,self.edit_region,self.edit_around_gene,self.edit_hl_groups,self.edit_chroms_a):
            edit.clear()
        self.edit_sp_a.setText(self._dataset.species_a)
        self.edit_sp_b.setText(self._dataset.species_b)
        self.badge("Dataset: Built-in Demo Dataset")
        self.render_current_figure()

    def _on_open_run_dir(self) -> None:
        d = QFileDialog.getExistingDirectory(self, self.local("Open OmniSyn Run Directory (--run-dir)"))
        if not d:
            return
        self._load_run_dir(Path(d))

    def _load_palette_yaml(self) -> None:
        p, _ = QFileDialog.getOpenFileName(self, self.local("Load Palette YAML"), filter="YAML (*.yaml *.yml)")
        if not p:
            return
        set_active_theme(theme=self.combo_theme.currentText(), palette_yaml=p)
        for key, sw in self._color_swatches.items():
            if key in PALETTE:
                sw.set_hex(PALETTE[key])
        self.render_current_figure()

    def _save_palette_yaml(self) -> None:
        p, _ = QFileDialog.getSaveFileName(self, self.local("Save Palette YAML"), "omnisyn_palette.yaml", "YAML (*.yaml)")
        if not p:
            return
        import yaml

        data = {
            "ks_cmap": self.combo_cmap.currentText(),
            "chrom_colors": [c.strip() for c in self.edit_chrom_palette.text().split(",") if c.strip()],
            "palette": {k: sw.hex_color for k, sw in self._color_swatches.items()},
        }
        Path(p).write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        self.message(f"Saved palette YAML -> {p}")

    def _apply_current_palette(self) -> None:
        overrides = {k: sw.hex_color for k, sw in self._color_swatches.items()}
        chrom_cols = [c.strip() for c in self.edit_chrom_palette.text().split(",") if c.strip()]
        set_active_theme(
            theme=self.combo_theme.currentText(),
            color_overrides=overrides,
            chrom_colors=chrom_cols if chrom_cols else None,
            ks_cmap=self.combo_cmap.currentText(),
        )

    def render_current_figure(self) -> None:
        """Render the selected chart with all current customizations and display on the live canvas."""
        self.sync_chart_nav()
        self.reset_view()
        self.sync_sequences()
        if self.combo_chart.currentData() not in available(self._dataset):
            self.message(self.local('No results for this chart'))
            return
        try:
            self._render()
            self.sync_sequences()
        except Exception as exc:
            self.message(str(exc))
            QMessageBox.warning(self,self.local('Render Error'),str(exc))

    def _render(self):
        t0 = time.perf_counter()
        self._apply_current_palette()
        chart_key = str(self.combo_chart.currentData())
        prefix = self._tmp_dir / f"preview_{self._scope}_{chart_key}"
        title = self.edit_title.text().strip() or None
        sp_a = self.edit_sp_a.text().strip() or "Species A"
        sp_b = self.edit_sp_b.text().strip() or "Species B"
        color_by = self.option(self.combo_color_by)
        ks_vmax = float(self.spin_ks_vmax.value())
        min_anc = int(self.spin_min_anc.value())
        chroms_a = [c.strip() for c in self.edit_chroms_a.text().split(",") if c.strip()] or None
        auto_order = self.chk_auto_order.isChecked()
        auto_flip = self.chk_auto_flip.isChecked()
        figsize = None if self.chk_auto_size.isChecked() else (float(self.spin_w.value()), float(self.spin_h.value()))

        ds = self._dataset
        selected = None
        layout = None
        quota_str = self.option(self.combo_quota)
        blocks_use = ds.blocks
        if self._root and chart_key in ("macro","micro","dotplot"):
            selected = self.current_pair()
            blocks_use = selected.blocks
            min_anc = 1
            chroms_a = None
        elif quota_str != "None" and ds.bed_a is not None and ds.bed_b is not None and blocks_use is not None:
            qa, qb = parse_quota(quota_str)
            blocks_use = filter_blocks_by_quota(ds.bed_a, ds.bed_b, blocks_use, quota_a=qa, quota_b=qb, prefer_low_ks=True)

        try:
            if chart_key == "circos":
                gfa = self.edit_genome_fa.text().strip() or ds.genome_fa_path
                rep = self.edit_repeat_track.text().strip() or None
                kw = {"figsize": figsize} if figsize else {}
                plot_circos_wgd(
                    ds.circos_bed,
                    ds.circos_blocks,
                    prefix,
                    species_name=sp_a,
                    genome_fa=gfa,
                    repeat_track=rep,
                    color_by=color_by,
                    ks_vmax=ks_vmax,
                    ks_cmap_override=self.combo_cmap.currentText(),
                    min_anchors_plot=min_anc,
                    chroms=chroms_a,
                    show_gene_density=self.chk_circos_dens.isChecked(),
                    show_secondary_track=self.chk_circos_sec.isChecked(),
                    formats=("png", "svg", "pdf"),
                    title=title,
                    **kw,
                )
            elif chart_key == "macro":
                kw = {"figsize": figsize} if figsize else {}
                pair = selected or ds
                if selected:
                    kw.update(max_chroms=max(pair.bed_a.chr.nunique(),pair.bed_b.chr.nunique()),
                              total_blocks=len(ds.blocks))
                _,layout = plot_macro_ribbon(
                    pair.bed_a, pair.bed_b, blocks_use, prefix,
                    species_a=sp_a, species_b=sp_b, color_by=color_by,
                    ks_vmax=ks_vmax, min_anchors_plot=min_anc, chroms_a=chroms_a,
                    auto_order=auto_order, auto_flip=auto_flip,
                    formats=("png", "svg", "pdf"), title=title, **kw,
                )
            elif chart_key == "multi-macro":
                hl_c = self.edit_hl_chrom.text().strip() or None
                plot_multi_macro_ribbon(
                    ds.multi_beds, ds.multi_blocks[:len(ds.multi_beds)-1], ds.multi_species, prefix,
                    color_by="chrom" if color_by == "auto" else color_by,
                    highlight_chrom=hl_c, ks_vmax=ks_vmax, min_anchors_plot=min_anc,
                    auto_order=auto_order, auto_flip=auto_flip,
                    figsize=figsize, formats=("png", "svg", "pdf"), title=title,
                )
            elif chart_key == "dotplot":
                kw = {"figsize": figsize} if figsize else {}
                sub_anc = ds.anchors[ds.anchors["block_id"].isin(set(blocks_use["block_id"]))] if quota_str != "None" else ds.anchors
                pair = selected or ds
                if selected:
                    sub_anc=pair.anchors
                    kw.update(max_chroms=max(pair.bed_a.chr.nunique(),pair.bed_b.chr.nunique()),
                              total_anchors=len(ds.anchors))
                _,layout = plot_ks_dotplot(
                    pair.bed_a, pair.bed_b, blocks_use, sub_anc, prefix,
                    species_a=sp_a, species_b=sp_b, ks_vmax=ks_vmax,
                    auto_order=auto_order, formats=("png", "svg", "pdf"), title=title, **kw,
                )
            elif chart_key == "multi-micro":
                groups = parse_highlight_groups(self.edit_hl_groups.text().strip()) or None
                reg = parse_genomic_region(self.edit_region.text().strip()) if self.edit_region.text().strip() else None
                ag = None if reg else (self.edit_around_gene.text().strip() or None)
                if reg is None and ds.multi_micro_beds:
                    valid_g0 = set(ds.multi_micro_beds[0]["gene_id"].astype(str))
                    if (not ag) or (ag not in valid_g0):
                        if ds.multi_micro_anchors and len(ds.multi_micro_anchors[0]) > 0:
                            anc0 = ds.multi_micro_anchors[0]
                            ag = str(anc0.iloc[len(anc0) // 2]["gene_a"])
                        elif len(ds.multi_micro_beds[0]) > 0:
                            ag = str(ds.multi_micro_beds[0].iloc[len(ds.multi_micro_beds[0]) // 2]["gene_id"])
                plot_multi_micro_locus(
                    ds.multi_micro_beds, ds.multi_micro_anchors[:len(ds.multi_micro_beds)-1], (ds.multi_micro_species if ds.multi_blocks or not self._root else [sp_a,sp_b]), prefix,
                    around_gene=ag, region_0=reg, flank_genes=int(self.spin_flank.value()),
                    highlight_groups=groups, auto_flip_tracks=auto_flip,
                    figsize=figsize, formats=("png", "svg", "pdf"), title=title,
                )
            elif chart_key == "micro":
                kw = {"figsize": figsize} if figsize else {}
                groups = parse_highlight_groups(self.edit_hl_groups.text().strip()) or None
                reg = parse_genomic_region(self.edit_region.text().strip()) if self.edit_region.text().strip() else None
                ag = None if reg else (self.edit_around_gene.text().strip() or None)
                # Use multi_micro_beds[0..1] if around_gene lives there (e.g. demo CYP6CY2), else bed_a/bed_b
                if selected:
                    ba,bb,anc=selected.bed_a,selected.bed_b,selected.anchors
                elif ag and ds.multi_micro_beds and ag in set(ds.multi_micro_beds[0]["gene_id"].astype(str)):
                    ba, bb, anc = ds.multi_micro_beds[0], ds.multi_micro_beds[1], ds.multi_micro_anchors[0]
                else:
                    ba, bb, anc = ds.bed_a, ds.bed_b, ds.anchors
                plot_micro_locus(
                    ba, bb, anc, prefix, around_gene=ag, region_a=reg,
                    flank_genes=int(self.spin_flank.value()), species_a=sp_a, species_b=sp_b,
                    highlight_groups=groups, formats=("png", "svg", "pdf"), title=title, **kw,
                )
            elif chart_key == "dup-ks":
                plot_dup_ks_panel(
                    prefix, blocks_ks=ds.wgd_blocks, wgd_peaks=ds.wgd_peaks, dup_genes=ds.dup_genes,
                    ks_max=max(2.0, ks_vmax), species_name=(sp_a if ds.dup_genes is not None else f"{sp_a} vs {sp_b}"), figsize=figsize, formats=("png", "svg", "pdf"),
                )
            elif chart_key == "depth":
                kw = {"figsize": figsize} if figsize else {}
                dres = compute_syntenic_depth(ds.bed_a, ds.bed_b, blocks_use)
                plot_syntenic_depth(
                    dres, prefix, species_a=sp_a, species_b=sp_b, formats=("png", "svg", "pdf"), title=title, **kw,
                )
            elif chart_key == "fractionation":
                kw = {"figsize": figsize} if figsize else {}
                fres = compute_fractionation_bias(ds.bed_a, blocks_use, ds.anchors, window_genes=60, step_genes=10)
                plot_fractionation_bias(fres, prefix, formats=("png", "svg", "pdf"), title=title, **kw)
            elif chart_key == "gain":
                kw = {"figsize": figsize} if figsize else {}
                plot_dual_mode_gain(
                    ds.seq_blocks, ds.hybrid_blocks, prefix, formats=("png", "svg", "pdf"), title=title, **kw,
                )

            self.canvas.set_image(prefix.with_suffix(".png"))
            if self.canvas._pixmap_item is None:
                raise ValueError("Invalid preview")
            if selected and layout:
                from omnisyn.plotting.sequence_view import ordered_map
                self._sequence_map=ordered_map(selected,layout,(sp_a,sp_b))
            self.update_thumbnail(chart_key)
            self._last_prefix=prefix
            for btn in self.export_buttons:
                btn.setEnabled(True)
            dt = time.perf_counter() - t0
            self.message(f"Rendered '{chart_key}' in {dt:.2f}s  |  Theme: {self.combo_theme.currentText()}  |  Cmap: {self.combo_cmap.currentText()}")
        except Exception as exc:
            self.message(f"Render error: {exc}")
            QMessageBox.warning(self, self.local("Render Error"), str(exc))

    def _export_figure(self, ext: str) -> None:
        if self._last_prefix is None:
            return
        src = self._last_prefix.with_suffix(f".{ext}")
        if not src.exists():
            QMessageBox.warning(self, self.local("Export Error"), self.local(f"Rendered .{ext} file not available."))
            return
        chart_key = str(self.combo_chart.currentData())
        name="omnisyn_"
        if self._scope:
            import re
            pair=f"{self._dataset.species_a}_vs_{self._dataset.species_b}"
            name+=f"{self._scope:02d}_"+re.sub(r"[^\w-]+","_",pair)[:100]+"_"
        dest, _ = QFileDialog.getSaveFileName(
            self, self.local(f"Export Publication {ext.upper()}"), f"{name}{chart_key}.{ext}", f"{ext.upper()} (*.{ext})"
        )
        if not dest:
            return
        if ext == "png" and int(self.combo_dpi.currentText()) == 600:
            # Re-render at 600 DPI directly to destination
            from omnisyn.plotting import style as st_mod

            old_dpi = st_mod.plt.rcParams["savefig.dpi"]
            st_mod.plt.rcParams["savefig.dpi"] = 600
            try:
                self.render_current_figure()
            finally:
                st_mod.plt.rcParams["savefig.dpi"] = old_dpi
        if self._last_prefix != src.with_suffix(""):
            return
        try:
            shutil.copy2(src, dest)
        except OSError as exc:
            QMessageBox.warning(self, self.local("Export Error"), str(exc))
            return
        self.message(f"Exported {ext.upper()} -> {dest}")

    def _copy_cli_command(self):
        if not self._meta:
            self.message(self.local("No saved command"))
            return
        argv = ["omnisyn", *self._meta["argv"]]
        argv[argv.index("--outdir")+1] = str(self._root.with_name(self._root.name+"_replay"))
        if sys.platform=="win32":
            cmd="Set-Location -LiteralPath '"+self._meta["cwd"].replace("'","''")+"'\n& "+" ".join("'"+a.replace("'","''")+"'" for a in argv)
        else:
            cmd="cd "+shlex.quote(self._meta["cwd"])+" && "+shlex.join(argv)
        QApplication.clipboard().setText(cmd)
        self.message(self.local("Copied reproducible CLI command to clipboard!"))

    def _on_run_pipeline(self) -> None:
        try:
            self.prepare_run()
        except (ValueError,OSError,IndexError) as exc:
            QMessageBox.warning(self,self.local("Pipeline Error"),str(exc))

    def prepare_run(self):
        pair=self.kind.currentIndex()==0
        other=[field.text().strip() for field in (self.run_gff_b,self.run_fa_b,self.run_cds_b,self.run_struct_b)]
        if pair and not all(other[:2]):
            raise ValueError("Pairwise: GFF3 B + FASTA B required / 双物种分析请补全 B 的注释和序列")

        gff_a = self.run_gff_a.text().strip()
        fa_a = self.run_fa_a.text().strip()
        outdir = self.run_outdir.text().strip()
        if not gff_a or not fa_a or not outdir:
            QMessageBox.warning(self, self.local("Missing Inputs"), self.local("Please select GFF3 A, FASTA A (genome or pep), and Output Folder."))
            return
        mode = self.option(self.run_mode)
        kind_a = (None,"protein","dna")[self.fa_types[0].currentIndex()] or detect_fasta_alphabet(fa_a)
        flag_a = "--genome-a" if kind_a == "dna" else "--pep-a"
        argv = [
            "run",
            "--mode", mode,
            "--selective-3di", self.option(self.run_selective_3di),
            "--gff-a", gff_a,
            flag_a, fa_a,
            "--outdir", outdir,
        ]
        for tag,field in zip("ab" if pair else "a", self.species_names):
            if field.text().strip():
                argv.extend(["--species-"+tag,field.text().strip()])
        if self.run_cds_a.text().strip():
            argv.extend(["--cds-a", self.run_cds_a.text().strip()])
        if self.run_cpu_only.isChecked():
            argv.append("--cpu")
        if pair:
            argv.extend(["--gff-b", self.run_gff_b.text().strip()])
            fa_b = self.run_fa_b.text().strip()
            if fa_b:
                kind_b = (None,"protein","dna")[self.fa_types[1].currentIndex()] or detect_fasta_alphabet(fa_b)
                argv.extend(["--genome-b" if kind_b == "dna" else "--pep-b", fa_b])
            if self.run_cds_b.text().strip():
                argv.extend(["--cds-b", self.run_cds_b.text().strip()])
        else:
            argv.append("--self")
        if pair and mode!="3di" and self.verify.isChecked():
            if not pair or mode=="3di":
                raise ValueError(self.local("Reverse sequence check (paired seq/hybrid)"))
            argv.append("--verify-reverse")
        if self.diagnostics.text().strip():
            argv.extend(["--diagnostics",self.diagnostics.text().strip()])
        if mode!="3di" and self.run_hits.text().strip():
            argv.extend(["--hits", self.run_hits.text().strip()])
        if mode!="seq" and self.run_hits_3di.text().strip():
            argv.extend(["--hits-3di", self.run_hits_3di.text().strip()])
        if mode!="seq" and self.run_struct_a.text().strip():
            argv.extend(["--struct-a", self.run_struct_a.text().strip()])
        if mode!="seq" and pair and self.run_struct_b.text().strip():
            argv.extend(["--struct-b", self.run_struct_b.text().strip()])

        self._launch_worker(argv, outdir, is_multi=False)

    def _on_run_multi(self) -> None:
        manifest = self.run_manifest.text().strip()
        outdir = self.run_multi_out.text().strip()
        if not manifest or not outdir:
            QMessageBox.warning(self, self.local("Missing Inputs"), self.local("Please select a 3-column Manifest TSV and Output Folder."))
            return
        argv = [
            "multi",
            "--manifest", manifest,
            "--comparison", self.comparison.currentData(),
            "--mode", self.option(self.run_mode),
            "--outdir", outdir,
        ]
        if self.run_cpu_only.isChecked():
            argv.append("--cpu")
        if self.reuse_folder.text().strip():
            argv.extend(["--reuse-from",self.reuse_folder.text().strip()])
        self._launch_worker(argv, outdir, is_multi=True)

def launch_studio() -> int:
    """Launch the native Qt 6 OmniSyn Studio desktop application."""
    import os
    os.environ.setdefault("OMP_NUM_THREADS","1")
    app = QApplication.instance()
    owns_app = app is None
    if app is None:
        app = QApplication(sys.argv)
        app.setStyle("Fusion")
        app.setFont(QFont("Segoe UI", 9))
    win = OmniSynStudioWindow()
    win.show()
    return int(app.exec()) if owns_app else 0


if __name__ == "__main__":
    sys.exit(launch_studio())
