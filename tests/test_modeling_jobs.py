"""Modeling runs its fit and Monte Carlo through the shared FitJobRunner (26-12-2026).

It used to keep its own threads, with Cancel done by patching engine methods at
run time and no stop at window close.
"""

from __future__ import annotations

import os
import time

import numpy as np
import pytest


def _curve():
    q = np.geomspace(2e-3, 0.3, 80)
    I = 0.01 * np.exp(-(q * 40) ** 2 / 3) * 1e3 + 1e-5 * q ** -3 + 0.02
    return q, I, 0.03 * I


def test_engine_stops_when_cancel_cb_says_so():
    from pyirena.core.modeling import (
        FitCancelled,
        ModelingConfig,
        ModelingEngine,
        UnifiedLevelPopulation,
    )

    q, I, dI = _curve()
    cfg = ModelingConfig(populations=[UnifiedLevelPopulation(G=5.0, Rg=30.0, B=1e-5, P=3.5)],
                         q_min=float(q[0]), q_max=float(q[-1]))
    with pytest.raises(FitCancelled):
        ModelingEngine().fit(cfg, q, I, dI, cancel_cb=lambda: True)
    eng = ModelingEngine()
    res = eng.fit(cfg, q, I, dI, cancel_cb=lambda: False)
    assert res is not None and eng._cancel_cb is None       # cleared after the fit


@pytest.fixture
def panel():
    try:
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from pyirena.gui._qt import QApplication
    except ImportError:
        pytest.skip("Qt not available")
    QApplication.instance() or QApplication([])
    from pyirena.gui.modeling_panel import ModelingPanel

    p = ModelingPanel()
    q, I, dI = _curve()
    p.set_data(q, I, dI, "x", filepath="")
    yield p
    p._jobs.abandon()
    p.deleteLater()


def test_fit_and_mc_run_through_the_runner(panel):
    panel.run_fit()
    assert panel._jobs.busy and not panel.btn_graph.isEnabled()
    assert panel.btn_fit.text() == "Cancel Fit"
    assert panel._jobs.wait(120)
    assert panel._last_result is not None and panel.btn_fit.text() == "Fit"
    assert panel.btn_mc.isEnabled()
    panel.n_runs_spin.setValue(2)
    panel.calc_uncertainty_mc()
    assert panel._jobs.busy and panel.btn_mc.text() == "Cancel MC"
    assert panel._jobs.wait(120)
    assert panel.series_fit_busy() is False


def test_result_on_old_data_is_dropped(panel):
    panel.run_fit()
    q, I, dI = _curve()
    panel.set_data(q, 2 * I, dI, "y", filepath="")      # new data while fitting
    assert panel._jobs.wait(120)
    assert panel._last_result is None


def test_close_mid_fit_does_not_wait(panel):
    panel.run_fit()
    start = time.monotonic()
    panel.close()
    assert time.monotonic() - start < 1.0
    assert not panel._jobs.busy
