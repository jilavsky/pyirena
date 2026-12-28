"""Smaller API items of the 2026 year-end review (#51)."""
from __future__ import annotations

import inspect
import logging
from pathlib import Path

import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.api import data_ops
from pyirena.api._json import is_strict_json
from pyirena.api.control.schemas import TOOL_SCHEMA_BY_NAME

logging.disable(logging.CRITICAL)

Q = np.geomspace(0.003, 0.3, 150)
_X = Q * 50
I0 = 1e3 * (3 * (np.sin(_X) - _X * np.cos(_X)) / _X**3) ** 2 + 0.05
ERR = 0.03 * I0
I_DATA = I0 + np.random.default_rng(7).normal(0, ERR)
NAN = float("nan")


@pytest.fixture
def session():
    sids = []

    def make():
        sid = ctrl.open_dataset_from_data(Q.tolist(), I_DATA.tolist(),
                                          ERR.tolist())["session_id"]
        sids.append(sid)
        return sid

    yield make
    for sid in sids:
        ctrl.close_session(sid)


# --- setters refuse NaN / Inf and leave the state as it was ----------------

@pytest.mark.parametrize("kwargs", [{"q_min": NAN}, {"q_max": NAN}, {"q_min": float("inf")}])
def test_set_fit_q_range_refuses_non_finite(session, kwargs):
    sid = session()
    ctrl.set_fit_q_range(sid, 0.01, 0.1)
    reply = ctrl.set_fit_q_range(sid, **kwargs)
    assert reply["code"] == "BAD_VALUE"
    assert ctrl.get_fit_q_range(sid)["n_fit_points"] == int(np.sum((Q >= 0.01) & (Q <= 0.1)))


@pytest.mark.parametrize("kwargs", [{"r_min": NAN}, {"r_max": float("inf")},
                                    {"r_min": -5.0}, {"r_min": 900.0}])
def test_set_size_grid_refuses_bad_radii_without_changing_the_grid(session, kwargs):
    sid = session()
    ctrl.select_sizes_model(sid)
    ctrl.set_size_grid(sid, 10, 500, 40)
    before = ctrl.get_sizes_config(sid)
    reply = ctrl.set_size_grid(sid, **kwargs)
    assert "error" in reply
    assert is_strict_json(reply)
    assert ctrl.get_sizes_config(sid) == before


@pytest.mark.parametrize("value", [NAN, float("inf")])
def test_set_modeling_background_refuses_non_finite(session, value):
    sid = session()
    ctrl.select_modeling_model(sid)
    ctrl.set_modeling_background(sid, value=0.05)
    reply = ctrl.set_modeling_background(sid, value=value)
    assert reply["code"] == "BAD_VALUE"
    assert ctrl.get_modeling_config(sid)["config"]["background"] == pytest.approx(0.05)


def test_set_modeling_q_range_refuses_non_finite(session):
    sid = session()
    ctrl.select_modeling_model(sid)
    assert ctrl.set_modeling_q_range(sid, q_min=NAN)["code"] == "BAD_VALUE"


# --- exports and saves carry their fit quality --------------------------------

def test_unified_export_reports_dof_and_parameter_count(session):
    sid = session()
    ctrl.select_model(sid, "unified_fit", 1)
    assert "error" not in ctrl.run_fit(sid)
    quality = ctrl.export_results(sid)["quality"]
    assert quality["n_parameters"] is not None and quality["n_parameters"] > 0
    assert quality["dof"] == quality["n_points_fitted"] - quality["n_parameters"]
    assert quality["reduced_chi_squared"] == pytest.approx(
        quality["chi_squared"] / quality["dof"])


def test_modeling_control_save_writes_fit_quality(session, tmp_path):
    from pyirena.io.nxcansas_modeling import load_modeling_results

    sid = session()
    ctrl.select_modeling_model(sid)
    ctrl.add_population(sid)
    assert "error" not in ctrl.run_modeling_fit(sid)
    out = tmp_path / "mod.h5"
    assert ctrl.save_modeling_fit(sid, output_path=str(out))["ok"] is True
    loaded = load_modeling_results(out)
    assert loaded["fit_quality"], "control save wrote no fit_quality group"
    assert loaded["dof"] > 0 and np.isfinite(loaded["chi_squared"])


# --- schemas -----------------------------------------------------------------

def test_every_schema_default_matches_its_function():
    """run_carbon_fit.weighting said 'auto' while the function default is None
    (None keeps the model's own weighting, e.g. a restored config's)."""
    mismatches = []
    for name, schema in TOOL_SCHEMA_BY_NAME.items():
        fn = getattr(ctrl, name, None)
        if fn is None:
            continue
        params = inspect.signature(fn).parameters
        for arg, spec in (schema.get("input_schema", {}).get("properties") or {}).items():
            if arg in params and "default" in spec \
                    and params[arg].default is not inspect.Parameter.empty \
                    and spec["default"] != params[arg].default:
                mismatches.append((name, arg, spec["default"], params[arg].default))
    assert mismatches == []


def test_carbon_peak_at_zero_q_lists_as_json(session):
    sid = session()
    ctrl.select_carbon_model(sid)
    reply = ctrl.add_carbon_peak(sid, "test", 0.0)
    assert is_strict_json(reply)
    assert ctrl.list_carbon_peaks(sid)["peaks"][-1]["d_spacing"] is None


def test_open_dataset_from_data_docs_do_not_promise_unweighted_fits():
    doc = ctrl.open_dataset_from_data.__doc__
    assert "Omit it to fit unweighted" not in doc
    assert "error_fraction" in doc and "estimate" in doc
    desc = TOOL_SCHEMA_BY_NAME["open_dataset_from_data"]["input_schema"]["properties"]["error"]
    assert "Omit for an unweighted fit" not in desc["description"]


def test_omitted_errors_weight_sizes_with_estimated_sigma(session):
    """Pins the behaviour the docstring describes (1.5.0): a session without
    uncertainties is weighted by σ estimated from the data, the same σ
    ``estimate_uncertainty`` gives (it was error_fraction × |I|)."""
    from pyirena.core.uncertainty_estimate import estimate_uncertainty

    est = estimate_uncertainty(Q, I_DATA, fallback_fraction=0.05).sigma
    chi = []
    for err in (None, est.tolist()):
        sid = ctrl.open_dataset_from_data(Q.tolist(), I_DATA.tolist(), err)["session_id"]
        try:
            ctrl.select_sizes_model(sid)
            ctrl.set_size_grid(sid, 10, 500, 40)
            chi.append(ctrl.run_sizes_fit(sid)["chi_squared"])
        finally:
            ctrl.close_session(sid)
    assert chi[0] == pytest.approx(chi[1], rel=1e-9)


# --- data operations -----------------------------------------------------------

def _write_dat(path: Path, scale=1.0):
    q = np.geomspace(0.001, 0.2, 60)
    intensity = scale * (10 * np.exp(-(40 * q) ** 2 / 3) + 0.1)
    np.savetxt(path, np.column_stack([q, intensity, 0.05 * intensity]))
    return path


def _write_h5(path: Path, scale=1.0):
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    q = np.geomspace(0.001, 0.2, 60)
    intensity = scale * (10 * np.exp(-(40 * q) ** 2 / 3) + 0.1)
    path.parent.mkdir(parents=True, exist_ok=True)
    create_nxcansas_file(path, q, intensity, 0.05 * intensity, sample_name=path.stem)
    return path


def test_refused_output_folder_writes_no_converted_sibling(tmp_path, monkeypatch):
    root = tmp_path / "root"
    root.mkdir()
    src = _write_dat(root / "sample.dat")
    monkeypatch.setenv("PYIRENA_DATA_ROOT", str(root))
    before = sorted(p.name for p in root.iterdir())

    reply = data_ops.scale_data(str(src), scale_I=2.0,
                                output_folder=str(tmp_path / "outside"))
    assert "error" in reply
    assert sorted(p.name for p in root.iterdir()) == before


def test_refused_default_output_folder_writes_no_converted_sibling(tmp_path, monkeypatch):
    """The default <folder>_manip sibling lies outside a root set to the data folder."""
    root = tmp_path / "data"
    root.mkdir()
    src = _write_dat(root / "sample.dat")
    other = _write_dat(root / "buffer.dat", scale=0.5)
    monkeypatch.setenv("PYIRENA_DATA_ROOT", str(root))
    before = sorted(p.name for p in root.iterdir())

    for reply in (data_ops.scale_data(str(src)),
                  data_ops.subtract_data(str(src), str(other)),
                  data_ops.average_data([str(src), str(other)]),
                  data_ops.merge_datasets(str(src), str(other))):
        assert "error" in reply, reply
    assert sorted(p.name for p in root.iterdir()) == before


def test_same_stem_into_one_folder_is_refused_not_overwritten(tmp_path):
    a = _write_h5(tmp_path / "A" / "s1.h5")
    b = _write_h5(tmp_path / "B" / "s1.h5", scale=7.0)
    out = tmp_path / "out"

    first = data_ops.scale_data(str(a), output_folder=str(out))
    assert first["success"] is True
    written = Path(first["output_path"]).read_bytes()

    second = data_ops.scale_data(str(b), output_folder=str(out))
    assert second["code"] == "OUTPUT_EXISTS"
    assert str(a) in second["error"]
    assert Path(first["output_path"]).read_bytes() == written

    # Repeating the operation on the same input still replaces its result.
    again = data_ops.scale_data(str(a), scale_I=3.0, output_folder=str(out))
    assert again["success"] is True


def test_same_stem_merge_into_one_folder_is_refused(tmp_path):
    a1 = _write_h5(tmp_path / "A" / "s1.h5")
    a2 = _write_h5(tmp_path / "A" / "s2.h5")
    b1 = _write_h5(tmp_path / "B" / "s1.h5", scale=3.0)
    out = tmp_path / "merged"
    first = data_ops.merge_datasets(str(a1), str(a2), output_folder=str(out),
                                    fit_scale=True, fit_background=False,
                                    q_overlap_min=0.01, q_overlap_max=0.1)
    assert first.get("success") is True, first
    second = data_ops.merge_datasets(str(b1), str(a2), output_folder=str(out),
                                     fit_scale=True, fit_background=False,
                                     q_overlap_min=0.01, q_overlap_max=0.1)
    assert second["code"] == "OUTPUT_EXISTS"
