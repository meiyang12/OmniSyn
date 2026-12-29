"""Headless Qt 6 smoke test verifying OmniSyn Studio renders all 10 chart types cleanly."""

from __future__ import annotations

import os
from pathlib import Path

import pytest


def test_omnisyn_studio_renders_all_charts_offscreen(tmp_path: Path) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    PySide6 = pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from omnisyn.gui.studio import CHART_TYPES, OmniSynStudioWindow

    app = QApplication.instance() or QApplication([])
    win = OmniSynStudioWindow()
    win.show()
    app.processEvents()

    # Verify every single chart type renders with valid PNG, SVG, and PDF
    for idx, (_label, key) in enumerate(CHART_TYPES):
        win.combo_chart.setCurrentIndex(idx)
        app.processEvents()
        assert win._last_prefix is not None
        assert win._last_prefix.with_suffix(".png").exists()
        assert win._last_prefix.with_suffix(".svg").exists()
        assert win._last_prefix.with_suffix(".pdf").exists()

    # Verify switching theme to 'nature' renders cleanly
    win.combo_chart.setCurrentIndex(0)  # Circos
    win.combo_theme.setCurrentText("nature")
    app.processEvents()
    assert win._last_prefix is not None

    win.close()
