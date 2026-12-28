"""Smaller GUI items of the 2026 year-end review, finding 37 (offscreen).

One test (or a few) per item of ``planning/TODO.md`` → "Smaller GUI items
from the year-end review (finding 37)", fixed 26-12-2026.
"""

from __future__ import annotations

import os
import threading

import numpy as np
import pytest


def _require_qt() -> None:
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6/PyQt6) not available", allow_module_level=True)


_require_qt()
pytest.importorskip("pyqtgraph")

from pyirena.gui._qt import QApplication, QThread, QWidget, Signal  # noqa: E402

_APP = None


@pytest.fixture(scope="module")
def qapp():
    global _APP
    _APP = QApplication.instance() or QApplication([])
    yield _APP


def _curve(n=200):
    q = np.geomspace(1e-3, 0.5, n)
    I = 1e-3 * q ** -3 + 0.05
    return q, I, 0.03 * I


# ── a running thread outlives the window that closed (SAXS Morph, AI advisor) ──

class _BlockingThread(QThread):
    done = Signal(object)

    def __init__(self, gate, parent=None):
        super().__init__(parent)
        self._gate = gate

    def run(self):
        self._gate.wait(10)
        self.done.emit("result")


def test_a_detached_thread_survives_its_parent_and_delivers_nothing(qapp):
    from pyirena.gui import fit_worker

    gate = threading.Event()
    owner = QWidget()
    thread = _BlockingThread(gate, parent=owner)
    received = []
    thread.done.connect(received.append)
    thread.start()

    fit_worker.detach_thread(thread)
    assert thread.parent() is None
    owner.deleteLater()               # what WA_DeleteOnClose does
    qapp.processEvents()

    gate.set()
    assert thread.wait(5000)
    qapp.processEvents()
    assert received == []             # the result reaches no widget
    fit_worker.detach_thread(None)    # prunes the finished thread
    assert thread not in fit_worker._DETACHED


def test_detaching_an_idle_thread_does_nothing(qapp):
    from pyirena.gui.fit_worker import _DETACHED, detach_thread

    owner = QWidget()
    thread = _BlockingThread(threading.Event(), parent=owner)
    detach_thread(thread)
    assert thread.parent() is owner and thread not in _DETACHED


# ── cursors placed on a data point give that point back exactly ──────────────

def test_a_placed_cursor_returns_its_exact_q_until_moved(qapp):
    import pyqtgraph as pg

    from pyirena.gui.sas_plot import log_cursor_q, place_log_cursor

    line = pg.InfiniteLine(angle=90)
    q0 = 0.0031692916640118436
    place_log_cursor(line, q0)
    assert log_cursor_q(line) == q0
    # Simulate a libm whose 10**log10(q) misses by one ulp: the remembered
    # value is still returned while the line has not moved.
    line._pyirena_exact_q = (line.value(), np.nextafter(q0, 0.0))
    assert log_cursor_q(line) == np.nextafter(q0, 0.0)
    line.setValue(line.value() + 0.1)  # dragged by the user
    assert log_cursor_q(line) == pytest.approx(10 ** (np.log10(q0) + 0.1), rel=1e-12)


def test_sizes_default_cursors_include_the_data_points_they_sit_on(qapp):
    from pyirena.gui.sizes_panel import SizesFitPanel

    q, I, dI = _curve()
    panel = SizesFitPanel()
    try:
        # Defaults (no saved range from an earlier session or test).
        panel._pending_cursor_q_range = None
        panel.set_data(q, I, dI, label="A")
        lo, hi = panel.graph_window.get_cursor_range()
        assert lo == q[len(q) // 10] and hi == q[9 * len(q) // 10]
        qf, _, _ = panel._get_q_filtered_data()
        assert qf[0] == lo and qf[-1] == hi
        # A range set on data points (typed, restored, clamped).
        panel.graph_window.set_cursor_range(q[3], q[150])
        qf, _, _ = panel._get_q_filtered_data()
        assert qf[0] == q[3] and qf[-1] == q[150]
    finally:
        panel.close()


# ── Sizes Fit All stops on a failed pre-fit ──────────────────────────────────

def test_sizes_fit_all_stops_when_the_power_law_prefit_fails(qapp, monkeypatch):
    from pyirena.gui.sizes_panel import SizesFitPanel

    q, I, dI = _curve()
    panel = SizesFitPanel()
    try:
        panel.set_data(q, I, dI, label="A")
        panel.fit_B_check.setChecked(True)
        ran = []
        monkeypatch.setattr(panel, "run_fit", lambda: ran.append(True))
        # A failing fit that leaves no "Error"/"failed" text on the status line
        # (the old check) must still stop Fit All.
        monkeypatch.setattr(panel, "fit_power_law_action", lambda: False)
        panel.fit_all_action()
        assert ran == []
        monkeypatch.setattr(panel, "fit_power_law_action", lambda: True)
        panel.bg_q_min_edit.setText("")
        panel.fit_all_action()
        assert ran == [True]
    finally:
        panel.close()


def test_sizes_power_law_prefit_reports_failure(qapp):
    from pyirena.gui.sizes_panel import SizesFitPanel

    panel = SizesFitPanel()
    try:
        assert panel.fit_power_law_action() is False      # no data
        q, I, dI = _curve()
        panel.set_data(q, I, dI, label="A")
        panel.fit_B_check.setChecked(False)
        panel.fit_P_check.setChecked(False)
        assert panel.fit_power_law_action() is False      # nothing to fit
    finally:
        panel.close()


# ── reports keep their data summary and quality metrics ──────────────────────

def test_modeling_report_has_its_data_summary(qapp):
    from pyirena.gui.modeling_panel import ModelingPanel

    q, I, dI = _curve()
    panel = ModelingPanel()
    try:
        assert panel._data_info_for_report() is None
        panel.set_data(q, I, dI, "A", filepath="")
        info = panel._data_info_for_report()
        assert info is not None
        np.testing.assert_array_equal(info["Q"], q)
        np.testing.assert_array_equal(info["I"], I)
    finally:
        panel.close()


def test_simple_fits_keeps_its_quality_metrics_for_the_report(qapp):
    from pyirena.gui.simple_fits_panel import SimpleFitsPanel

    q, I, dI = _curve()
    panel = SimpleFitsPanel()
    try:
        panel.set_data(q, I, dI, label="A")
        panel._run_fit()
        assert panel._jobs.wait(120)
        assert panel.fit_result is not None and panel.fit_result.get("success")
        report = panel.results_for_report()
        assert isinstance(report["fit_quality"], dict) and report["fit_quality"]
        panel.set_data(q, I, dI, label="B")             # new data clears them
        assert panel._last_quality_metrics is None
    finally:
        panel.close()


# ── Data Manipulation reads a file again when it changed ─────────────────────

def test_data_manipulation_rereads_a_rewritten_file(qapp, tmp_path):
    from pyirena.gui.data_manipulation_panel import DataManipulationPanel

    q, I, dI = _curve(50)
    path = tmp_path / "s.dat"
    np.savetxt(path, np.column_stack([q, I, dI]))
    panel = DataManipulationPanel()
    try:
        panel._fb.type_combo.setCurrentText("Text (.dat/.txt/.csv)")
        panel.set_folder(str(tmp_path))
        first = panel._get_or_load("s.dat")
        assert first is not None
        assert panel._get_or_load("s.dat") is first     # unchanged: cached
        np.savetxt(path, np.column_stack([q, 2 * I, dI]))
        st = os.stat(path)
        os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns + 10_000_000_000))
        second = panel._get_or_load("s.dat")
        assert second is not first
        np.testing.assert_allclose(second["Intensity"], 2 * first["Intensity"])
    finally:
        panel.close()


# ── AI advisor ───────────────────────────────────────────────────────────────

def test_ai_prompt_reports_the_background_flag_and_a_stale_chi2():
    from pyirena.gui.ai_advisor import _format_param_table

    levels = [{"Rg": 50.0, "G": 1.0, "B": 1e-4, "P": 4.0, "RgCutoff": 0.0}]
    fixed = _format_param_table(levels, 0.1, 1, 1.5, None, fit_background=False)
    assert "Fixed: Yes" in fixed
    assert "Fixed: No" in _format_param_table(levels, 0.1, 1, 1.5, None)
    stale = _format_param_table(levels, 0.1, 1, 1.5, None, chi_sq_stale=True)
    assert "edited since" in stale
    assert "edited since" not in _format_param_table(levels, 0.1, 1, 1.5, None)


def test_ai_config_shows_only_the_stored_key_and_blank_clears_it(qapp, monkeypatch):
    from pyirena.gui import ai_advisor
    from pyirena.state.state_manager import StateManager

    store = {"anthropic": "sk-stored"}
    monkeypatch.setattr(ai_advisor, "_get_stored_api_key", lambda p: store.get(p, ""))
    monkeypatch.setattr(ai_advisor, "_set_api_key", lambda p, k: store.__setitem__(p, k))
    monkeypatch.setattr(ai_advisor, "_clear_api_key", lambda p: store.pop(p, None))
    monkeypatch.setenv("ANTHROPIC_API_KEY", "sk-from-env")

    sm = StateManager()
    dlg = ai_advisor.AiAdvisorConfigDialog(sm)
    assert dlg._key_edit.text() == "sk-stored"         # never the env key
    dlg._key_edit.setText("")
    dlg._save_and_accept()
    assert "anthropic" not in store                     # cleared
    dlg = ai_advisor.AiAdvisorConfigDialog(sm)
    assert dlg._key_edit.text() == ""
    assert "ANTHROPIC_API_KEY" in dlg._key_edit.placeholderText()
    dlg._save_and_accept()
    assert "anthropic" not in store                     # env key not copied in


# ── plot_saxs leaves the matplotlib backend alone ────────────────────────────

def test_plot_saxs_does_not_switch_the_backend(tmp_path, monkeypatch):
    matplotlib = pytest.importorskip("matplotlib")
    from pyirena.plotting.plot_saxs import plot_saxs

    calls = []
    monkeypatch.setattr(matplotlib, "use", lambda *a, **k: calls.append(a))
    q, I, dI = _curve(50)
    path = tmp_path / "s.dat"
    np.savetxt(path, np.column_stack([q, I, dI]))
    out = plot_saxs(str(path), output_dir=str(tmp_path), verbose=False)
    assert calls == []
    assert len(out) == 1 and out[0].exists() and out[0].stat().st_size > 0


# ── Contrast density keeps gas densities ─────────────────────────────────────

@pytest.mark.parametrize("rho", [0.000166, 8.99e-5, 0.0012, 1.0, 2.33, 19.32])
def test_density_field_keeps_small_densities(qapp, rho):
    from pyirena.gui.contrast_panel import _DensitySpinBox

    box = _DensitySpinBox()
    box.setRange(0.0, 99.0)
    box.setValue(rho)
    assert box.value() == pytest.approx(rho, rel=1e-6)
    assert "e" not in box.text()
    box.lineEdit().setText(box.text())
    box.interpretText()
    assert box.value() == pytest.approx(rho, rel=1e-6)


# ── Series: unattended messages and non-converged fits ───────────────────────

def test_result_summary_marks_a_fit_that_did_not_converge():
    from pyirena.gui.series.host import NOT_CONVERGED_NOTE, result_summary

    assert NOT_CONVERGED_NOTE in result_summary(
        {"success": True, "converged": False, "reduced_chi_squared": 1.2})
    assert NOT_CONVERGED_NOTE not in result_summary(
        {"success": True, "converged": True, "reduced_chi_squared": 1.2})
    assert NOT_CONVERGED_NOTE not in result_summary({"reduced_chi_squared": 1.2})


def test_no_message_box_during_a_series_run(qapp, monkeypatch):
    from pyirena.gui._qt import QMessageBox
    from pyirena.gui.simple_fits_panel import SimpleFitsPanel

    def boom(*a, **k):
        raise AssertionError("modal box during a Series run")

    for name in ("information", "warning", "critical"):
        monkeypatch.setattr(QMessageBox, name, boom)
    panel = SimpleFitsPanel()
    try:
        panel._series_running = True
        panel._run_fit()                                # no data loaded
        assert "Load data first" in panel._series_status_text()
    finally:
        panel._series_running = False
        panel.close()


def test_modeling_series_status_reads_the_graph_label(qapp):
    from pyirena.gui.modeling_panel import ModelingPanel

    panel = ModelingPanel()
    try:
        panel._series_running = True
        panel.run_fit()                                 # no data loaded
        assert "open an HDF5 file" in panel._series_status_text()
    finally:
        panel._series_running = False
        panel.close()
