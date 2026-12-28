"""Store writes only a fit that still matches the controls (review finding 27).

Before, Store paired the last fit's curve and χ² with whatever the controls
held: Unified after Revert or a typed Rg, Size Distribution after a new
contrast (wrong by 1e4), Simple Fits after moving cursors. Now each panel
stamps its fit-relevant setup when a fit is applied and Store refuses after
any change. Unified also stores the fitted values at full precision instead
of the 3-digit text of its fields, and Simple Fits keeps fitted values in its
model for models without a linearisation.
"""
from __future__ import annotations

import os
import time

import h5py
import numpy as np
import pytest

try:
    from pyirena.gui._qt import QApplication, QMessageBox
except ImportError:                                   # pragma: no cover
    pytest.skip("Qt not available", allow_module_level=True)

from pyirena.io.nxcansas_unified import create_nxcansas_file

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def quiet_dialogs(monkeypatch):
    warned = []
    monkeypatch.setattr(QMessageBox, "question",
                        staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    monkeypatch.setattr(QMessageBox, "warning",
                        staticmethod(lambda *a, **k: warned.append(a[1] if len(a) > 1 else "")))
    for fn in ("information", "critical"):
        monkeypatch.setattr(QMessageBox, fn, staticmethod(lambda *a, **k: None))
    return warned


def _file(tmp_path, name="s.h5"):
    q = np.geomspace(1e-3, 0.3, 150)
    rng = np.random.default_rng(3)
    I = (1e3 * np.exp(-(q * 60) ** 2 / 3) + 0.05) * (1 + 0.02 * rng.standard_normal(q.size))
    path = tmp_path / name
    create_nxcansas_file(path, q, I, error=0.03 * np.abs(I), sample_name="s")
    return str(path)


def _wait(app, p):
    t0 = time.time()
    while p.series_fit_busy() and time.time() - t0 < 120:
        app.processEvents()
        time.sleep(0.01)
    app.processEvents()


def _has_group(path, group):
    with h5py.File(path, "r") as f:
        return group in f


def _unified(app, path):
    from pyirena.gui.unified_fit import UnifiedFitPanel
    p = UnifiedFitPanel()
    assert p.series_load(path)
    lw = p.level_widgets[0]
    lw.g_fit.setChecked(True)
    lw.rg_fit.setChecked(True)
    p.series_fit_start()
    _wait(app, p)
    assert p.fit_result is not None
    return p


def test_unified_store_refused_after_typed_background(app, tmp_path, quiet_dialogs):
    path = _file(tmp_path)
    p = _unified(app, path)
    try:
        p.background_value.setText("123")
        assert p.store_results_to_file() is False
        assert not _has_group(path, "entry/unified_fit_results")
        assert quiet_dialogs                          # the user was told why
    finally:
        p.close()


def test_unified_store_refused_after_revert(app, tmp_path):
    path = _file(tmp_path)
    p = _unified(app, path)
    try:
        p.revert_to_backup()
        assert p.store_results_to_file() is False
    finally:
        p.close()


def test_unified_store_right_after_fit_writes_full_precision(app, tmp_path):
    from pyirena.io.nxcansas_unified import load_unified_fit_results
    path = _file(tmp_path)
    p = _unified(app, path)
    try:
        assert p.store_results_to_file() is True
        stored = load_unified_fit_results(path)
        lv = stored["levels"][0]
        assert lv["Rg"] == pytest.approx(p.model.levels[0].Rg, rel=1e-12)
        assert lv["G"] == pytest.approx(p.model.levels[0].G, rel=1e-12)
        assert stored["background"] == pytest.approx(p.model.background, rel=1e-12)
    finally:
        p.close()


def test_sizes_store_refused_after_contrast_change(app, tmp_path):
    from pyirena.gui.sizes_panel import SizesFitPanel
    path = _file(tmp_path)
    p = SizesFitPanel()
    try:
        assert p.series_load(path)
        p.run_fit()
        _wait(app, p)
        if p.fit_result is None:
            pytest.skip("Size Distribution fit did not succeed with defaults")
        p.contrast_edit.setText("100")
        assert p.store_results_to_file() is False
        assert not _has_group(path, "entry/sizes_results")
        p.contrast_edit.setText(str(p.sizes.contrast))     # undo the edit
        assert p.store_results_to_file() is True
    finally:
        p.close()


def test_simple_fits_store_refused_after_param_edit_and_keeps_fitted_values(app, tmp_path):
    from pyirena.gui.simple_fits_panel import SimpleFitsPanel
    path = _file(tmp_path)
    p = SimpleFitsPanel()
    try:
        assert p.series_load(path)
        p._run_fit()
        _wait(app, p)
        if p.fit_result is None or not p.fit_result.get("success"):
            pytest.skip("Simple Fits default model did not fit")
        fitted = p.fit_result["params"]
        for name, value in fitted.items():
            if name in p.model.params:
                assert p.model.params[name] == pytest.approx(value, rel=1e-12)
        name = next(iter(p._param_value_edits))
        p._param_value_edits[name].setText("12345")
        assert p._store_results() is False
    finally:
        p.close()


def test_modeling_store_refused_after_background_edit(app, tmp_path):
    from pyirena.gui.modeling_panel import ModelingPanel
    path = _file(tmp_path)
    p = ModelingPanel()
    try:
        assert p.series_load(path)
        p.run_fit()
        _wait(app, p)
        if p._last_result is None:
            pytest.skip("Modeling default setup did not fit")
        p.bg_edit.setText("7.5")
        assert p.save_results() is False
        assert not _has_group(path, "entry/modeling_results")
    finally:
        p.close()


def test_display_only_switch_does_not_block_store(app, tmp_path):
    from pyirena.gui.modeling_panel import ModelingPanel
    path = _file(tmp_path)
    p = ModelingPanel()
    try:
        assert p.series_load(path)
        p.run_fit()
        _wait(app, p)
        if p._last_result is None:
            pytest.skip("Modeling default setup did not fit")
        p.show_individual_cb.setChecked(not p.show_individual_cb.isChecked())
        p.n_runs_spin.setValue(p.n_runs_spin.value() + 3)
        assert p.save_results() is True
    finally:
        p.close()
