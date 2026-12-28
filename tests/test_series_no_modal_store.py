"""No modal box may stop a Series run in a store or load path (finding 37 follow-up).

Simple Fits, Carbon and Modeling routed their own boxes through
``SeriesHostMixin._tell_user``; still modal were the shared store gate
(``fit_stamp``: "Settings changed since the fit", in all six fit panels),
Unified Fit's "No fit results" question, WAXS's "No file" box and the data
loader's "Load Error" boxes and text-conversion questions.
"""
import importlib
import os

import numpy as np
import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

PANELS = [
    ("pyirena.gui.sizes_panel", "SizesFitPanel"),
    ("pyirena.gui.unified_fit", "UnifiedFitPanel"),
    ("pyirena.gui.simple_fits_panel", "SimpleFitsPanel"),
    ("pyirena.gui.modeling_panel", "ModelingPanel"),
    ("pyirena.gui.carbon_fit_panel", "CarbonFitPanel"),
]


@pytest.fixture
def no_boxes(tmp_path, monkeypatch):
    monkeypatch.setenv("PYIRENA_STATE_DIR", str(tmp_path))
    from pyirena.gui._qt import QApplication, QMessageBox
    QApplication.instance() or QApplication([])

    def boom(*a, **k):
        raise AssertionError("modal box during a Series run")

    for name in ("information", "warning", "critical", "question"):
        monkeypatch.setattr(QMessageBox, name, boom)
    monkeypatch.setattr(QMessageBox, "exec", boom)


def _panel(module, cls):
    return getattr(importlib.import_module(module), cls)()


@pytest.mark.parametrize("module, cls", PANELS)
def test_store_gate_reports_on_the_status_line(no_boxes, module, cls, monkeypatch):
    panel = _panel(module, cls)
    try:
        monkeypatch.setattr(panel, "_fit_edits_since_fit", lambda: ["q_min"])
        panel._series_running = True
        assert panel._store_blocked_by_edits() is True
        assert "settings changed" in panel._series_status_text().lower()
    finally:
        panel._series_running = False
        panel.close()


def test_unified_store_without_a_fit_does_not_ask(no_boxes):
    panel = _panel("pyirena.gui.unified_fit", "UnifiedFitPanel")
    try:
        q = np.geomspace(1e-3, 0.3, 50)
        panel.data = {"Q": q, "Intensity": 1 / q, "Error": 0.05 / q}
        panel.fit_result = None
        panel._series_running = True
        assert panel.store_results_to_file() is False
        assert "No fit result" in panel._series_status_text()
    finally:
        panel._series_running = False
        panel.close()


def test_waxs_store_without_a_file_reports_on_its_status_line(no_boxes):
    panel = _panel("pyirena.gui.waxs_peakfit_panel", "WAXSPeakFitPanel")
    try:
        panel._series_running = True
        assert panel._store_in_file() is False
        assert "No data file" in panel._series_status_text()
    finally:
        panel._series_running = False
        panel.close()


def test_series_load_of_an_unreadable_file_reports_on_the_status_line(no_boxes, tmp_path):
    bad = tmp_path / "broken.h5"
    bad.write_bytes(b"not an HDF5 file")
    panel = _panel("pyirena.gui.simple_fits_panel", "SimpleFitsPanel")
    try:
        panel._series_running = True
        assert panel.series_load(str(bad)) is False
        assert "broken.h5" in panel._series_status_text()
    finally:
        panel._series_running = False
        panel.close()
