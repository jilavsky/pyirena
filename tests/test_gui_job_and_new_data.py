"""A fit started on file A never lands on file B (review finding 26).

While a fit or Monte Carlo job runs the panel's data loader is disabled and
the Series walker refuses to start; data pushed in anyway (the Data Selector
calls set_data directly) makes the running job stale, and its result is
dropped instead of being written into the widgets and stored for B.
"""
from __future__ import annotations

import os
import time

import numpy as np
import pytest

try:
    from pyirena.gui._qt import QApplication
except ImportError:                                   # pragma: no cover
    pytest.skip("Qt not available", allow_module_level=True)

from pyirena.io.nxcansas_unified import create_nxcansas_file

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _files(tmp_path):
    q = np.geomspace(1e-3, 0.3, 150)
    out = []
    for name, rg in (("A.h5", 60.0), ("B.h5", 25.0)):
        I = 1e3 * np.exp(-(q * rg) ** 2 / 3) + 1e-4 * q ** -4 * 1e-3 + 0.05
        path = tmp_path / name
        create_nxcansas_file(path, q, I, error=0.03 * I, sample_name=name[:-3])
        out.append(str(path))
    return out


def _wait(app, cond, t=120):
    t0 = time.time()
    while not cond() and time.time() - t0 < t:
        app.processEvents()
        time.sleep(0.01)


def _panel(name):
    if name == "unified":
        from pyirena.gui.unified_fit import UnifiedFitPanel
        p = UnifiedFitPanel()
        return p
    if name == "sizes":
        from pyirena.gui.sizes_panel import SizesFitPanel
        return SizesFitPanel()
    if name == "simple":
        from pyirena.gui.simple_fits_panel import SimpleFitsPanel
        return SimpleFitsPanel()
    if name == "modeling":
        from pyirena.gui.modeling_panel import ModelingPanel
        return ModelingPanel()
    raise ValueError(name)


@pytest.mark.parametrize("name", ["unified", "sizes", "simple", "modeling"])
def test_result_of_fit_on_a_is_dropped_when_b_arrives(app, tmp_path, monkeypatch, name):
    from pyirena.gui._qt import QMessageBox
    monkeypatch.setattr(QMessageBox, "question",
                        staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    for fn in ("information", "warning", "critical"):
        monkeypatch.setattr(QMessageBox, fn, staticmethod(lambda *a, **k: None))

    A, B = _files(tmp_path)
    p = _panel(name)
    try:
        if name == "unified":
            lw = p.level_widgets[0]
            lw.g_fit.setChecked(True)
            lw.rg_fit.setChecked(True)
        assert p.series_load(A)
        token = p.series_fit_start()
        if not p.series_fit_busy():
            pytest.skip(f"{name}: fit did not start in the background with defaults")
        # Open / drag-and-drop are off, the Series walker refuses.
        assert not p.data_loader.isEnabled()
        assert p._series_drawer._walker.run([B], "fit") is False
        # The Data Selector path: data pushed in while the job runs.
        assert p.series_load(B)
        _wait(app, lambda: not p.series_fit_busy())
        assert p.data_loader.isEnabled()
        result = getattr(p, p._series_result_attr, None)
        assert result is None or result is token, \
            f"{name}: the fit started on A was applied after B was loaded"
    finally:
        p.close()
