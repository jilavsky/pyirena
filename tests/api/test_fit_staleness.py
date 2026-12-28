"""A stored fit goes stale when the session's settings change after it.

2026 year-end code review, finding #5. Two reproduced cases:

* Fit a Unified level, set the background to 123, save without refitting:
  the file paired the new background and recomputed curve with the old χ².
* Fit the first 50 Q points, move the range to the last 50, export arrays:
  the exported data rows came from the new window, the model from the old.

The fix stamps each stored fit with a fingerprint of the settings it was
computed with (``Session.last_fit_result``); any later change makes the fit
read as absent, and save / export / quality refuse with ``FIT_STALE`` until
the fit is run again.
"""
from __future__ import annotations

import h5py
import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.api.control.session import get_session
from pyirena.io.nxcansas_unified import create_nxcansas_file

from .test_export_results import TOOLS, _open

Q = np.geomspace(0.001, 0.2, 100)
I = 10 * np.exp(-(40 * Q) ** 2 / 3) + 0.1


def _unified_session(tmp_path=None):
    if tmp_path is not None:
        fp = tmp_path / "a.h5"
        create_nxcansas_file(fp, Q, I, error=0.05 * I, sample_name="a")
        sid = ctrl.open_dataset(str(fp))["session_id"]
    else:
        sid = ctrl.open_dataset_from_data(list(Q), list(I), error=list(0.05 * I))["session_id"]
    assert "error" not in ctrl.select_model(sid, "unified_fit")
    assert "error" not in ctrl.add_unified_level(sid)
    assert "error" not in ctrl.run_fit(sid)
    return sid


def _assert_stale(res):
    assert res.get("code") == "FIT_STALE", res


# ── The two reproduced cases ─────────────────────────────────────────────────

def test_parameter_edit_then_save_is_refused(tmp_path):
    sid = _unified_session(tmp_path)
    fp = tmp_path / "a.h5"
    before = fp.read_bytes()
    assert "error" not in ctrl.set_parameter_value(sid, "background", 123.0)
    _assert_stale(ctrl.save_fit(sid))
    assert fp.read_bytes() == before
    _assert_stale(ctrl.export_results(sid))
    _assert_stale(ctrl.get_chi_squared(sid))
    _assert_stale(ctrl.get_residuals(sid))

    # Refit: the saved χ² now agrees with the saved residuals.
    assert "error" not in ctrl.run_fit(sid)
    assert "error" not in ctrl.save_fit(sid)
    with h5py.File(fp) as f:
        g = f["entry/unified_fit_results"]
        chi2 = float(g["chi_squared"][()])
        resid = np.asarray(g["residuals"][()])
    assert np.sum(resid ** 2) == pytest.approx(chi2, rel=1e-6)


def test_range_change_then_export_is_refused_and_refit_rows_agree():
    sid = _unified_session()
    assert "error" not in ctrl.set_fit_q_range(sid, q_max=float(Q[49]))
    assert "error" not in ctrl.run_fit(sid)
    assert "error" not in ctrl.set_fit_q_range(sid, q_min=float(Q[50]), q_max=float(Q[-1]))
    _assert_stale(ctrl.export_results(sid, include_arrays=True))

    assert "error" not in ctrl.run_fit(sid)
    rep = ctrl.export_results(sid, include_arrays=True)
    assert rep.get("ok"), rep
    arr = rep["arrays"]
    np.testing.assert_allclose(arr["q"], Q[50:])
    np.testing.assert_allclose(arr["intensity"], I[50:])
    # The model row belongs to the same Q: rebuild it from the session model.
    model = get_session(sid).model
    np.testing.assert_allclose(arr["intensity_model"], model.calculate_intensity(Q[50:]),
                               rtol=1e-9)


# ── Every kind of edit makes the fit stale ───────────────────────────────────

@pytest.mark.parametrize("edit", [
    lambda sid: ctrl.set_parameter_value(sid, "Rg_1", 55.0),
    lambda sid: ctrl.set_parameter_bounds(sid, "Rg_1", 1.0, 1e4),
    lambda sid: ctrl.fix_parameter(sid, "G_1"),
    lambda sid: (ctrl.fix_parameter(sid, "background"), ctrl.run_fit(sid),
                 ctrl.free_parameter(sid, "background")),
    lambda sid: ctrl.fix_all_except(sid, ["Rg_1"]),
    lambda sid: ctrl.set_level_option(sid, 1, "correlations", True),
    lambda sid: ctrl.add_unified_level(sid),
    lambda sid: ctrl.set_fit_q_range(sid, q_min=0.01),
    lambda sid: ctrl.set_fit_q_range(sid, q_min=0.5, q_max=0.4),   # invalid: reset
], ids=["value", "bounds", "fix", "free", "fix_all_except", "level_option",
        "add_level", "range", "invalid_range"])
def test_edits_make_fit_stale(edit):
    sid = _unified_session()
    # An invalid range request resets the range, which only changes it if one
    # was set; set one first so every case is a real change.
    ctrl.set_fit_q_range(sid, q_max=0.15)
    ctrl.run_fit(sid)
    assert get_session(sid).last_fit_result is not None
    edit(sid)
    res = ctrl.export_results(sid)
    # add_unified_level rebuilds the model and drops the fit outright.
    assert res.get("code") in ("FIT_STALE", "NO_FIT"), res
    assert get_session(sid).last_fit_result is None


def test_reset_range_makes_fit_stale():
    sid = _unified_session()
    ctrl.set_fit_q_range(sid, q_max=0.1)
    ctrl.run_fit(sid)
    ctrl.reset_fit_q_range(sid)
    _assert_stale(ctrl.save_fit(sid, output_path="/nonexistent/never_written.h5"))


def test_unchanged_settings_keep_the_fit(tmp_path):
    sid = _unified_session(tmp_path)
    ctrl.set_fit_q_range(sid, q_max=float(Q[-1]) * 2)    # clamps to the data: no change
    ctrl.set_parameter_value(sid, "background",
                             get_session(sid).model.background)   # same value
    for call in (ctrl.get_chi_squared, ctrl.get_residuals, ctrl.get_fit_quality,
                 ctrl.get_parameter_uncertainties, ctrl.export_results):
        assert "error" not in call(sid), call.__name__
    assert "error" not in ctrl.save_fit(sid)
    assert get_session(sid).last_fit_result is not None


def test_uncertainty_goes_stale_with_its_fit():
    sid = ctrl.open_dataset_from_data(list(Q), list(I), error=list(0.05 * I))["session_id"]
    ctrl.select_model(sid, "unified_fit")
    ctrl.add_unified_level(sid)
    assert "error" not in ctrl.run_fit(sid, n_mc_runs=3, random_seed=1)
    s = get_session(sid)
    assert s.last_uncertainty is not None
    ctrl.set_parameter_value(sid, "Rg_1", 60.0)
    assert s.last_uncertainty is None


# ── The mechanism covers all six tools ───────────────────────────────────────

@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_every_tool_goes_stale_on_range_change(tool):
    build, fit = TOOLS[tool]
    sid = _open(build())
    try:
        fit(sid)
        s = get_session(sid)
        assert s.last_fit_result is not None, f"{tool}: fit not stored"
        assert s._fit_signature is not None, f"{tool}: model has no fingerprint"
        assert ctrl.export_results(sid).get("ok"), tool
        q = s.q
        ctrl.set_fit_q_range(sid, q_min=float(q[len(q) // 3]))
        _assert_stale(ctrl.export_results(sid))
    finally:
        ctrl.close_session(sid)
