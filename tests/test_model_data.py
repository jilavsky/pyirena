"""Model-data templates (Irena "model input"): core grid, io files, api, dialog.

A template is a Q grid with I = 1 cm⁻¹ that any tool can open and calculate a
model on. These tests pin the grid, the file contents every reader relies on
(Q, I, Idev, dQl), the never-overwrite-a-measurement rule, and that a
slit-smeared template really makes the tools smear.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pytest

from pyirena.core.model_data import (
    MODEL_DATA_ERROR_FRACTION,
    MODEL_DATA_INTENSITY,
    ModelDataSpec,
)
from pyirena.io.model_data import (
    MODEL_DATA_ATTR,
    create_model_data_files,
    is_model_data_file,
    plan_model_data_files,
    read_model_data_spec,
)

# ── core ────────────────────────────────────────────────────────────────────


def test_log_grid_is_geometric_with_exact_end_points():
    q = ModelDataSpec(q_min=1e-4, q_max=1.0, n_points=401, spacing="log").q_grid()
    assert q.size == 401
    assert q[0] == 1e-4 and q[-1] == 1.0
    ratios = q[1:] / q[:-1]
    np.testing.assert_allclose(ratios, ratios[0], rtol=1e-12)
    assert ratios[0] == pytest.approx(10 ** (4 / 400), rel=1e-12)


def test_linear_grid_is_evenly_spaced():
    q = ModelDataSpec(q_min=0.01, q_max=0.5, n_points=50, spacing="linear").q_grid()
    assert q[0] == 0.01 and q[-1] == 0.5
    np.testing.assert_allclose(np.diff(q), 0.49 / 49, rtol=1e-10)


def test_intensity_and_uncertainty_placeholders():
    spec = ModelDataSpec(n_points=7)
    np.testing.assert_array_equal(spec.intensity(), np.full(7, MODEL_DATA_INTENSITY))
    np.testing.assert_allclose(spec.uncertainty(),
                               MODEL_DATA_INTENSITY * MODEL_DATA_ERROR_FRACTION)


@pytest.mark.parametrize("kwargs, message", [
    ({"q_min": 0.0}, "Qmin"),
    ({"q_min": -1e-3}, "Qmin"),
    ({"q_min": 0.5, "q_max": 0.1}, "Qmax"),
    ({"q_min": 0.1, "q_max": 0.1}, "Qmax"),
    ({"n_points": 1}, "points"),
    ({"n_points": 10_000_000}, "points"),
    ({"spacing": "cubic"}, "spacing"),
    ({"slit_length": -0.01}, "Slit length"),
    ({"q_max": float("nan")}, "finite"),
])
def test_invalid_specs_are_refused_with_a_readable_message(kwargs, message):
    with pytest.raises(ValueError, match=message):
        ModelDataSpec(**kwargs).validate()


def test_from_dict_round_trip_and_defaults():
    spec = ModelDataSpec(q_min=2e-4, q_max=0.3, n_points=123, spacing="linear",
                         slit_length=0.027)
    assert ModelDataSpec.from_dict(spec.to_dict()) == spec
    assert ModelDataSpec.from_dict({}) == ModelDataSpec()
    assert ModelDataSpec.from_dict(None) == ModelDataSpec()
    # Unknown keys ignored, unreadable values fall back to the default.
    odd = ModelDataSpec.from_dict({"q_min": "abc", "n_points": None,
                                   "spacing": "LOG", "future_key": 1})
    assert odd == ModelDataSpec()
    assert json.loads(json.dumps(spec.to_dict())) == spec.to_dict()


# ── io: names ───────────────────────────────────────────────────────────────


def test_plan_names_for_each_geometry(tmp_path):
    spec = ModelDataSpec(slit_length=0.02)
    names = lambda plan: [p.name for p, _ in plan]  # noqa: E731
    assert names(plan_model_data_files(tmp_path, "Au", spec)) == ["Au.h5"]
    assert names(plan_model_data_files(tmp_path, "Au.h5", spec, n_files=3)) == [
        "Au_01.h5", "Au_02.h5", "Au_03.h5"]
    both = plan_model_data_files(tmp_path, "Au", spec, geometry="both")
    assert names(both) == ["Au_pinhole.h5", "Au_slit.h5"]
    assert [s.slit_length for _, s in both] == [0.0, 0.02]
    # A slit length typed while "pinhole" is selected does not leak into the file.
    (pin,) = plan_model_data_files(tmp_path, "Au", spec, geometry="pinhole")
    assert pin[1].slit_length == 0.0
    many = plan_model_data_files(tmp_path, "m", spec, n_files=100)
    assert many[0][0].name == "m_001.h5" and many[-1][0].name == "m_100.h5"
    assert names(plan_model_data_files(tmp_path, " Au 50 nm ", spec)) == ["Au_50_nm.h5"]


@pytest.mark.parametrize("kwargs, message", [
    ({"geometry": "slit"}, "slit length"),          # slit length 0
    ({"geometry": "cone"}, "geometry"),
    ({"n_files": 0}, "Number of files"),
    ({"base_name": "a/b"}, "folder"),
    ({"base_name": "  "}, "empty"),
])
def test_plan_refuses_bad_requests(tmp_path, kwargs, message):
    args = {"folder": tmp_path, "base_name": "x", "spec": ModelDataSpec(), **kwargs}
    with pytest.raises(ValueError, match=message):
        plan_model_data_files(**args)


# ── io: files ───────────────────────────────────────────────────────────────


def test_written_files_read_back_through_the_normal_reader(tmp_path):
    from pyirena.io.hdf5 import readGenericNXcanSAS

    spec = ModelDataSpec(q_min=1e-4, q_max=0.5, n_points=200, slit_length=0.025)
    pin, slit = create_model_data_files(tmp_path, "Au50", spec, geometry="both")
    for path, sl in ((pin, 0.0), (slit, 0.025)):
        d = readGenericNXcanSAS(str(path.parent), path.name)
        np.testing.assert_allclose(d["Q"], spec.q_grid())
        np.testing.assert_array_equal(d["Intensity"], 1.0)
        np.testing.assert_allclose(d["Error"], MODEL_DATA_ERROR_FRACTION)
        # σ is taken as written, never re-estimated from the flat line.
        assert d["error_generated"] is False
        assert d["uncertainty"]["source"] == "fraction"
        assert d["slit_length"] == pytest.approx(sl)
        assert d["is_slit_smeared"] is (sl > 0)
        assert is_model_data_file(path)
        assert read_model_data_spec(path).slit_length == pytest.approx(sl)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["Au50_pinhole.h5", "Au50_slit.h5"]


def test_folder_is_created(tmp_path):
    (path,) = create_model_data_files(tmp_path / "new" / "deeper", "m", ModelDataSpec())
    assert path.is_file()


def test_existing_templates_need_overwrite(tmp_path):
    create_model_data_files(tmp_path, "m", ModelDataSpec(n_points=10))
    with pytest.raises(FileExistsError, match="already exists"):
        create_model_data_files(tmp_path, "m", ModelDataSpec(n_points=20))
    (path,) = create_model_data_files(tmp_path, "m", ModelDataSpec(n_points=20),
                                      overwrite=True)
    assert read_model_data_spec(path).n_points == 20


def test_a_measured_file_is_never_overwritten(tmp_path):
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    q = np.geomspace(1e-3, 0.3, 20)
    measured = tmp_path / "m_02.h5"
    create_nxcansas_file(measured, q, 1 / q, error=0.05 / q, sample_name="m_02")
    before = measured.read_bytes()
    assert not is_model_data_file(measured)
    with pytest.raises(FileExistsError, match="not a pyIrena model-data file"):
        create_model_data_files(tmp_path, "m", ModelDataSpec(), n_files=3, overwrite=True)
    assert measured.read_bytes() == before
    # Checked before writing: the refused request wrote none of its files.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["m_02.h5"]


def test_not_a_model_file_when_attribute_missing_or_garbage(tmp_path):
    from pyirena.io.h5open import open_h5

    (path,) = create_model_data_files(tmp_path, "m", ModelDataSpec())
    with open_h5(path, "a") as f:
        f.attrs[MODEL_DATA_ATTR] = "not json"
    assert not is_model_data_file(path)
    assert not is_model_data_file(tmp_path / "missing.h5")


def test_slit_template_makes_modeling_smear(tmp_path):
    """The point of a slit template: the tool's model comes out smeared."""
    from pyirena.api.control import (
        add_population,
        close_session,
        open_dataset,
        select_modeling_model,
    )
    from pyirena.api.control.session import get_session
    from pyirena.core.modeling import ModelingEngine
    from pyirena.core.smearing import SlitSmearer

    (path,) = create_model_data_files(
        tmp_path, "Au", ModelDataSpec(q_min=1e-4, q_max=0.3, n_points=150,
                                      slit_length=0.025), geometry="slit")
    sid = open_dataset(str(path))["session_id"]
    try:
        select_modeling_model(sid)
        add_population(sid)
        s = get_session(sid)
        config = s.model
        assert config.use_slit_smearing and config.slit_length == pytest.approx(0.025)

        smeared, *_ = ModelingEngine().total_intensity_maybe_smeared(config, s.q)
        smearer = SlitSmearer(s.q, 0.025)
        ideal_ext, *_ = ModelingEngine().total_intensity(config, smearer.q_ext,
                                                         use_cache=False)
        np.testing.assert_allclose(smeared, smearer.smear(ideal_ext), rtol=1e-10)
        ideal, *_ = ModelingEngine().total_intensity(config, s.q, use_cache=False)
        assert smeared[0] < 0.9 * ideal[0]      # smearing lowers the Guinier plateau
    finally:
        close_session(sid)


# ── api ─────────────────────────────────────────────────────────────────────


def test_api_create_model_data(tmp_path):
    from pyirena.api import create_model_data

    r = create_model_data(str(tmp_path), name="Au50nm", geometry="both",
                          slit_length=0.025, n_points=100)
    assert r["success"] is True
    assert [f["name"] for f in r["files"]] == ["Au50nm_pinhole.h5", "Au50nm_slit.h5"]
    assert [f["is_slit_smeared"] for f in r["files"]] == [False, True]
    assert r["files"][1]["slit_length"] == pytest.approx(0.025)
    json.dumps(r)                                   # JSON-safe

    again = create_model_data(str(tmp_path), name="Au50nm", geometry="both",
                              slit_length=0.025)
    assert again["code"] == "OUTPUT_EXISTS"
    assert create_model_data(str(tmp_path), name="Au50nm", geometry="both",
                             slit_length=0.025, overwrite=True)["success"]


def test_default_slit_length_is_the_usaxs_value(tmp_path):
    from pyirena.api import create_model_data
    from pyirena.core.model_data import DEFAULT_SLIT_LENGTH
    from pyirena.state.state_manager import StateManager

    assert DEFAULT_SLIT_LENGTH == 0.03
    assert (StateManager.DEFAULT_STATE["data_selector"]["model_data"]["slit_length"]
            == DEFAULT_SLIT_LENGTH)
    r = create_model_data(str(tmp_path), geometry="slit")
    assert r["files"][0]["slit_length"] == pytest.approx(DEFAULT_SLIT_LENGTH)
    pin = create_model_data(str(tmp_path), name="p")      # pinhole ignores it
    assert pin["files"][0]["slit_length"] == 0.0


@pytest.mark.parametrize("kwargs", [
    {"q_min": 0}, {"geometry": "slit", "slit_length": 0.0}, {"spacing": "x"},
    {"n_points": "many"},
])
def test_api_returns_errors_not_exceptions(tmp_path, kwargs):
    from pyirena.api import create_model_data

    r = create_model_data(str(tmp_path), **kwargs)
    assert r["code"] == "INVALID_ARGUMENT" and "error" in r
    assert list(tmp_path.iterdir()) == []


def test_api_respects_data_root(tmp_path, monkeypatch):
    from pyirena.api import create_model_data

    monkeypatch.setenv("PYIRENA_DATA_ROOT", str(tmp_path / "root"))
    (tmp_path / "root").mkdir()
    r = create_model_data(str(tmp_path / "outside"))
    assert "error" in r
    assert not (tmp_path / "outside").exists()
    assert create_model_data("inside", name="m")["success"]
    assert (tmp_path / "root" / "inside" / "m.h5").is_file()


def test_api_is_dispatched_as_a_file_tool():
    from pyirena.api.dispatch import _REGISTRY

    entry = _REGISTRY["create_model_data"]
    assert entry["category"] == "data" and entry["touches_files"]


# ── GUI ─────────────────────────────────────────────────────────────────────


@pytest.fixture(scope="module")
def app():
    # Probe PySide6 itself, not the shim: the shim re-raises a plain
    # ImportError, and since pytest 9.1 importorskip only skips on
    # ModuleNotFoundError.
    pytest.importorskip("PySide6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from pyirena.gui._qt import QApplication
    return QApplication.instance() or QApplication([])


def test_dialog_defaults_match_the_state_file_defaults(app):
    from pyirena.core.model_data import DEFAULT_SLIT_LENGTH
    from pyirena.gui.data_selector.model_data_dialog import DEFAULT_MODEL_DATA_STATE
    from pyirena.state.state_manager import StateManager

    assert DEFAULT_MODEL_DATA_STATE["slit_length"] == DEFAULT_SLIT_LENGTH
    assert (StateManager.DEFAULT_STATE["data_selector"]["model_data"]
            == DEFAULT_MODEL_DATA_STATE)


def test_dialog_state_round_trip_and_preview(app, tmp_path):
    from pyirena.gui.data_selector.model_data_dialog import ModelDataDialog

    state = {"q_min": 2e-4, "q_max": 0.4, "n_points": 222, "spacing": "linear",
             "slit_length": 0.03, "geometry": "both", "name": "Au", "n_files": 2}
    dlg = ModelDataDialog(str(tmp_path), state=state)
    assert dlg.state() == state
    assert "Au_01_pinhole.h5" in dlg._preview.text()
    assert dlg._ok_button.isEnabled() and dlg._slit_row.isEnabled()

    dlg._qmin_edit.setText("abc")
    assert not dlg._ok_button.isEnabled()
    assert "Qmin" in dlg._preview.text()
    assert dlg.state()["q_min"] == ModelDataSpec().q_min   # unreadable -> default

    dlg._qmin_edit.setText("1e-4")
    dlg._geometry_combo.setCurrentIndex(0)                  # pinhole
    assert not dlg._slit_row.isEnabled()
    dlg._slit_edit.setText("")                               # ignored for pinhole
    assert dlg._ok_button.isEnabled()
    dlg.close()


def test_dialog_refuses_a_measured_file_name(app, tmp_path):
    from pyirena.gui.data_selector.model_data_dialog import ModelDataDialog
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    q = np.geomspace(1e-3, 0.3, 20)
    create_nxcansas_file(tmp_path / "sample.h5", q, 1 / q, sample_name="sample")
    dlg = ModelDataDialog(str(tmp_path), state={"name": "sample"})
    dlg.accept()
    assert dlg.result() != dlg.DialogCode.Accepted
    assert "never overwritten" in dlg._preview.text()
    dlg.close()


def test_data_selector_creates_and_selects_files(app, tmp_path, monkeypatch):
    from pyirena.gui._qt import QDialog
    from pyirena.gui.data_selector import model_data_dialog
    from pyirena.gui.data_selector.panel import DataSelectorPanel

    monkeypatch.setattr(model_data_dialog.ModelDataDialog, "exec",
                        lambda self: QDialog.DialogCode.Accepted)
    p = DataSelectorPanel()
    p.state_manager.set("data_selector", "model_data",
                        {"name": "Au", "n_files": 2, "n_points": 50})
    p.current_folder = str(tmp_path)
    p.launch_model_data()
    assert sorted(i.text() for i in p.visible_selection()) == ["Au_01.h5", "Au_02.h5"]
    assert all(is_model_data_file(tmp_path / n) for n in ("Au_01.h5", "Au_02.h5"))
    assert p.state_manager.get("data_selector", "model_data")["n_points"] == 50
    p.close()
