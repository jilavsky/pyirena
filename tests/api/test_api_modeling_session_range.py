"""A Modeling session has one fit Q range (2026 year-end review #47).

Before: ``set_fit_q_range`` on a Modeling session reported 75 points, the fit
then used all 150, and ``export_results`` recorded 0.01–0.1 as the fitted
range. ``set_modeling_q_range`` limited the fit but the export reported no
range at all.
"""
from __future__ import annotations

import logging

import numpy as np
import pytest

import pyirena.api.control as ctrl

logging.disable(logging.CRITICAL)

Q = np.geomspace(0.003, 0.3, 150)
_X = Q * 50
_F = 3 * (np.sin(_X) - _X * np.cos(_X)) / _X**3
I0 = 1e3 * _F**2 + 0.05
ERR = 0.03 * I0
I_DATA = I0 + np.random.default_rng(7).normal(0, ERR)


def _n_in(lo, hi):
    return int(np.sum((Q >= lo) & (Q <= hi)))


@pytest.fixture
def modeling_session():
    sids = []

    def make(select=True):
        sid = ctrl.open_dataset_from_data(Q.tolist(), I_DATA.tolist(),
                                          ERR.tolist())["session_id"]
        sids.append(sid)
        if select:
            ctrl.select_modeling_model(sid)
            ctrl.add_population(sid)
        return sid

    yield make
    for sid in sids:
        ctrl.close_session(sid)


def _fit_and_export(sid):
    fit = ctrl.run_modeling_fit(sid)
    assert "error" not in fit, fit
    return fit, ctrl.export_results(sid)


def test_session_range_limits_the_modeling_fit(modeling_session):
    sid = modeling_session()
    rng = ctrl.set_fit_q_range(sid, 0.01, 0.1)
    fit, ex = _fit_and_export(sid)

    assert fit["n_data"] == rng["n_fit_points"] == _n_in(0.01, 0.1)
    assert ex["quality"]["n_points_fitted"] == fit["n_data"]
    assert ex["fit_q_range"] == {"q_min": 0.01, "q_max": 0.1}
    assert ex["config"]["q_min"] == pytest.approx(0.01)
    assert ex["config"]["q_max"] == pytest.approx(0.1)


def test_modeling_range_is_reported_as_the_fitted_range(modeling_session):
    sid = modeling_session()
    ctrl.set_modeling_q_range(sid, 0.01, 0.1)
    assert ctrl.get_fit_q_range(sid)["n_fit_points"] == _n_in(0.01, 0.1)
    fit, ex = _fit_and_export(sid)
    assert fit["n_data"] == _n_in(0.01, 0.1)
    assert ex["fit_q_range"] == {"q_min": 0.01, "q_max": 0.1}


@pytest.mark.parametrize("modeling_last", [True, False])
def test_the_last_range_set_wins(modeling_session, modeling_last):
    sid = modeling_session()
    if modeling_last:
        ctrl.set_fit_q_range(sid, 0.01, 0.1)
        ctrl.set_modeling_q_range(sid, 0.02, 0.05)
        lo, hi = 0.02, 0.05
    else:
        ctrl.set_modeling_q_range(sid, 0.02, 0.05)
        ctrl.set_fit_q_range(sid, 0.01, 0.1)
        lo, hi = 0.01, 0.1
    fit, ex = _fit_and_export(sid)
    assert fit["n_data"] == _n_in(lo, hi)
    assert ex["quality"]["n_points_fitted"] == _n_in(lo, hi)
    assert ex["fit_q_range"] == {"q_min": lo, "q_max": hi}


def test_reset_restores_the_full_range_for_the_model(modeling_session):
    sid = modeling_session()
    ctrl.set_modeling_q_range(sid, 0.02, 0.05)
    ctrl.reset_fit_q_range(sid)
    fit, ex = _fit_and_export(sid)
    assert fit["n_data"] == len(Q)
    assert ex["fit_q_range"] == {"q_min": None, "q_max": None}


def test_range_set_before_selecting_modeling_carries_over(modeling_session):
    sid = modeling_session(select=False)
    ctrl.set_fit_q_range(sid, 0.01, 0.1)
    ctrl.select_modeling_model(sid)
    ctrl.add_population(sid)
    cfg = ctrl.get_modeling_config(sid)["config"]
    assert cfg["q_min"] == pytest.approx(0.01)
    assert cfg["q_max"] == pytest.approx(0.1)
    fit, _ = _fit_and_export(sid)
    assert fit["n_data"] == _n_in(0.01, 0.1)
