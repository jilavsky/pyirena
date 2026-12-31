"""Calculated models (stored without a fit) through the API, reports and tables.

On a model-data template the control API's ``save_fit`` stores the model
calculated from the session's parameters, as the GUI's Store in File does: no
fit to the I = 1 placeholder, ``result_kind = "calculated"``, χ² NaN. The
readers, the results table and the Markdown report say "calculated", so a
calculated model never passes for a fit. On measured data, saving still needs
a fit.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.api.control.session import drop_session
from pyirena.core.model_data import ModelDataSpec
from pyirena.io.model_data import write_model_data_file
from pyirena.io.nxcansas_modeling import load_modeling_results
from pyirena.io.nxcansas_unified import create_nxcansas_file, load_unified_fit_results


@pytest.fixture
def template(tmp_path) -> Path:
    spec = ModelDataSpec(q_min=1e-3, q_max=0.5, n_points=120)
    return write_model_data_file(tmp_path / "model_data.h5", spec)


@pytest.fixture
def measured(tmp_path) -> Path:
    q = np.geomspace(1e-3, 0.3, 100)
    I = 1e2 * np.exp(-(q * 50) ** 2 / 3) + 1e-4 * q**-4 + 0.01
    path = tmp_path / "measured.h5"
    create_nxcansas_file(path, q, I, 0.03 * I, sample_name="measured")
    return path


def _open(path: Path) -> str:
    out = ctrl.open_dataset(str(path))
    assert "session_id" in out, out
    return out["session_id"]


def _modeling(sid: str) -> None:
    ctrl.select_modeling_model(sid)
    ctrl.add_population(sid, "size_dist", label="Au")


def _unified(sid: str) -> None:
    out = ctrl.select_model(sid, model_name="unified_fit", nlevels=1)
    assert out.get("ok", True) is not False, out


# ── Control API: save_fit on a template stores the calculated model ──────────

@pytest.mark.parametrize("tool", ["modeling", "unified"])
def test_save_fit_on_a_template_needs_no_fit(template, tool):
    sid = _open(template)
    try:
        (_modeling if tool == "modeling" else _unified)(sid)
        out = ctrl.save_fit(sid)
        assert out.get("ok") is True, out
        assert out["result_kind"] == "calculated"
        if tool == "modeling":
            back = load_modeling_results(template)
            model = back["model_I"]
        else:
            back = load_unified_fit_results(template)
            model = back["intensity_model"]
        assert back["result_kind"] == "calculated"
        assert np.isnan(back["chi_squared"])
        assert not np.allclose(model, 1.0)           # the model, not the placeholder
        assert back.get("fit_quality") is None
    finally:
        drop_session(sid)


@pytest.mark.parametrize("tool", ["modeling", "unified"])
def test_save_fit_on_measured_data_still_needs_a_fit(measured, tool):
    sid = _open(measured)
    try:
        (_modeling if tool == "modeling" else _unified)(sid)
        out = ctrl.save_fit(sid)
        assert out.get("ok") is not True
        assert out.get("code") in ("NO_FIT", "FIT_STALE"), out
    finally:
        drop_session(sid)


# ── Readers, results table and report say "calculated" ───────────────────────

def test_readers_tables_and_reports_show_a_calculated_model(template):
    from pyirena.api import read_modeling, read_unified_fit
    from pyirena.core.reporting import build_report
    from pyirena.io.results_table import tabulate

    sid = _open(template)
    try:
        _modeling(sid)
        assert ctrl.save_fit(sid)["ok"]
    finally:
        drop_session(sid)
    sid = _open(template)
    try:
        _unified(sid)
        assert ctrl.save_fit(sid)["ok"]
    finally:
        drop_session(sid)

    assert read_modeling(str(template))["result_kind"] == "calculated"
    assert read_unified_fit(str(template))["result_kind"] == "calculated"

    headers, rows = tabulate([str(template)], ["unified_fit", "modeling"])
    assert rows[0][headers.index("UF_result_kind")] == "calculated"
    assert rows[0][headers.index("MOD_result_kind")] == "calculated"
    # Appended last: existing columns keep their place.
    assert headers.index("UF_result_kind") > headers.index("UF_num_levels")
    assert headers[-1] == "MOD_result_kind"

    report = build_report(str(template),
                          fit_results=load_unified_fit_results(template),
                          modeling_results=load_modeling_results(template))
    assert "## Calculated model (not fitted)" in report
    assert "## Fit Quality" not in report
    assert "| Result | Calculated model (not fitted) |" in report
    assert report.count("N/A (not fitted)") == 2
    assert "nan" not in report.lower().replace("nanometer", "")


def test_unified_report_without_a_fit_is_calculated_not_perfect():
    """The panel/API report with no fit said χ² = 0.0, which reads as a perfect fit."""
    from pyirena.core.unified import UnifiedFitModel, result_to_report_dict

    model = UnifiedFitModel()
    q = np.geomspace(1e-3, 0.3, 50)
    levels = [{"G": 1.0, "Rg": 10.0, "B": 0.0, "P": 4.0, "G_err": 0.1}]
    d = result_to_report_dict(model, None, q=q, intensity=np.ones_like(q),
                              levels=levels, fit_quality={"x": 1})
    assert d["result_kind"] == "calculated"
    assert np.isnan(d["chi_squared"])
    assert "G_err" not in d["levels"][0] and d["fit_quality"] is None
    fitted = result_to_report_dict(model, {"chi_squared": 2.5}, q=q,
                                   intensity=np.ones_like(q), levels=levels)
    assert fitted["result_kind"] == "fitted" and fitted["chi_squared"] == 2.5


def test_unknown_kinds_are_never_read_as_fits(tmp_path):
    import h5py

    from pyirena.io.result_kind import is_fitted, read_result_kind, stored_result_kind
    assert read_result_kind({}) == "fitted"                  # older files
    assert read_result_kind({"result_kind": "simulated"}) == "simulated"
    assert not is_fitted("simulated") and not is_fitted("calculated")
    assert is_fitted("fitted") and is_fitted(None)

    path = tmp_path / "f.h5"
    with h5py.File(path, "w") as f:
        f.create_group("entry/modeling_results").attrs["result_kind"] = "simulated"
    assert stored_result_kind(path, "modeling_results") == "simulated"
