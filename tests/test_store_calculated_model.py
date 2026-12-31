"""Store a model calculated from the parameters, without a fit.

Model-data templates (:mod:`pyirena.io.model_data`) hold an I = 1 placeholder;
a fit to them is meaningless, yet the model has to reach the file so Matilda's
scattering simulator can read it. Modeling and Unified Fit therefore store the
model calculated from the current parameters:

* on a template, without asking;
* on measured data with no fit, after the user agrees (Unified already asked;
  Modeling refused before).

Either way the result group carries ``result_kind = "calculated"`` and χ² is
NaN, never 0 (which reads as a perfect fit). Files without the attribute are
fits. The GUI tests skip cleanly without a Qt binding.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from pyirena.io.nxcansas_modeling import load_modeling_results
from pyirena.io.nxcansas_unified import load_unified_fit_results, save_unified_fit_results

# The writers and readers (result_kind, χ² NaN, fit-only items dropped,
# old files = fitted) are covered in test_nxcansas_roundtrips.py.


# ── GUI: Store on a template, and on measured data without a fit ─────────────

def _qt_or_skip():
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6/PyQt6) not available")
    pytest.importorskip("pyqtgraph")
    from pyirena.gui._qt import QApplication
    return QApplication.instance() or QApplication([])


def _template(tmp_path: Path, slit_length: float = 0.0) -> Path:
    from pyirena.core.model_data import ModelDataSpec
    from pyirena.io.model_data import write_model_data_file
    spec = ModelDataSpec(q_min=1e-3, q_max=0.5, n_points=120, slit_length=slit_length)
    return write_model_data_file(tmp_path / "model_data.h5", spec)


def _measured(tmp_path: Path) -> Path:
    from pyirena.io.nxcansas_unified import create_nxcansas_file
    q = np.geomspace(1e-3, 0.3, 100)
    I = 1e2 * np.exp(-(q * 50) ** 2 / 3) + 1e-4 * q**-4 + 0.01
    path = tmp_path / "measured.h5"
    create_nxcansas_file(path, q, I, 0.03 * I, sample_name="measured")
    return path


def _read(path: Path) -> dict:
    from pyirena.io.hdf5 import readGenericNXcanSAS
    return readGenericNXcanSAS(str(path.parent), path.name)


def _no_question(monkeypatch):
    from pyirena.gui._qt import QMessageBox

    def boom(*a, **k):
        raise AssertionError("Store on model data must not ask")
    monkeypatch.setattr(QMessageBox, "question", boom)


def _answer(monkeypatch, yes: bool):
    from pyirena.gui._qt import QMessageBox
    button = QMessageBox.StandardButton.Yes if yes else QMessageBox.StandardButton.No
    asked = []

    def question(*a, **k):
        asked.append(a)
        return button
    monkeypatch.setattr(QMessageBox, "question", question)
    return asked


def _group(path: Path, name: str):
    with h5py.File(path, "r") as f:
        if f"entry/{name}" not in f:
            return None
        g = f[f"entry/{name}"]
        return {"attrs": dict(g.attrs), "keys": set(g.keys()),
                "chi2": float(g["chi_squared"][()])}


def _modeling_panel(path: Path):
    from pyirena.gui.modeling_panel import ModelingPanel
    d = _read(path)
    panel = ModelingPanel()
    panel.set_data(d["Q"], d["Intensity"], d.get("Error"), path.name, filepath=str(path),
                   slit_length=float(d.get("slit_length", 0.0) or 0.0),
                   is_slit_smeared=bool(d.get("is_slit_smeared", False)))
    return panel


@pytest.mark.parametrize("slit_length", [0.0, 0.03])
def test_modeling_stores_a_calculated_model_on_a_template(tmp_path, monkeypatch, slit_length):
    _qt_or_skip()
    path = _template(tmp_path, slit_length)
    _no_question(monkeypatch)
    panel = _modeling_panel(path)
    try:
        assert panel._is_model_data and panel.btn_save.isEnabled()
        assert panel.save_results() is True
        g = _group(path, "modeling_results")
        assert g is not None
        assert g["attrs"]["result_kind"] == "calculated"
        assert np.isnan(g["chi2"])
        assert "residuals" in g["keys"]
        # A smeared template also gets the pinhole model Matilda prefers.
        assert ("model_I_ideal" in g["keys"]) == (slit_length > 0)
        back = load_modeling_results(path)
        assert not np.allclose(back["model_I"], 1.0)     # the model, not the placeholder
    finally:
        panel.close()


@pytest.mark.parametrize("yes", [True, False])
def test_modeling_asks_before_storing_without_a_fit(tmp_path, monkeypatch, yes):
    _qt_or_skip()
    path = _measured(tmp_path)
    asked = _answer(monkeypatch, yes)
    panel = _modeling_panel(path)
    try:
        assert not panel._is_model_data and panel.btn_save.isEnabled()
        assert panel.save_results() is yes
        assert len(asked) == 1
        g = _group(path, "modeling_results")
        if yes:
            assert g["attrs"]["result_kind"] == "calculated" and np.isnan(g["chi2"])
        else:
            assert g is None
    finally:
        panel.close()


def test_modeling_series_store_without_a_fit_does_not_ask(tmp_path, monkeypatch):
    _qt_or_skip()
    path = _measured(tmp_path)
    _no_question(monkeypatch)
    panel = _modeling_panel(path)
    try:
        panel._series_running = True
        assert panel.save_results() is False
        assert "No fit result" in panel._series_status_text()
        assert _group(path, "modeling_results") is None
    finally:
        panel._series_running = False
        panel.close()


def _unified_panel(path: Path):
    from pyirena.gui.unified_fit import UnifiedFitPanel
    d = _read(path)
    panel = UnifiedFitPanel()
    panel.set_data(d["Q"], d["Intensity"], d.get("Error"), label=path.name,
                   filepath=str(path), is_nxcansas=True)
    panel.num_levels_spin.setValue(1)
    return panel


def test_unified_stores_a_calculated_model_on_a_template(tmp_path, monkeypatch):
    _qt_or_skip()
    path = _template(tmp_path)
    _no_question(monkeypatch)
    panel = _unified_panel(path)
    try:
        assert panel.data["is_model_data"]
        # Even a (meaningless) fit result on the template is not what is stored.
        panel.fit_result = {"chi_squared": 3.0}
        panel.fit_uncertainties["levels"][0]["G"] = 1.234
        assert panel.store_results_to_file() is True
        back = load_unified_fit_results(path)
        assert back["result_kind"] == "calculated"
        assert np.isnan(back["chi_squared"])
        assert "G_err" not in back["levels"][0]
        assert not np.allclose(back["intensity_model"], 1.0)
    finally:
        panel.close()


def test_unified_store_without_a_fit_is_marked_calculated(tmp_path, monkeypatch):
    _qt_or_skip()
    path = _measured(tmp_path)
    asked = _answer(monkeypatch, True)
    panel = _unified_panel(path)
    try:
        assert not panel.data["is_model_data"]
        assert panel.store_results_to_file() is True
        assert len(asked) == 1
        back = load_unified_fit_results(path)
        assert back["result_kind"] == "calculated"
        assert np.isnan(back["chi_squared"])          # was 0.0 before
    finally:
        panel.close()


# ── A model-data file sets its own slit geometry ─────────────────────────────

@pytest.mark.parametrize("slit_length", [0.0, 0.03])
def test_template_geometry_overrides_a_typed_in_slit(tmp_path, slit_length):
    """A pinhole template is never smeared with a slit length typed in earlier."""
    _qt_or_skip()
    from pyirena.gui.modeling_panel import ModelingPanel
    path = _template(tmp_path, slit_length)
    d = _read(path)
    panel = ModelingPanel()
    try:
        panel._manual_slit = 0.05            # the user's own slit, from before
        panel.set_data(d["Q"], d["Intensity"], d.get("Error"), path.name,
                       filepath=str(path),
                       slit_length=float(d.get("slit_length", 0.0) or 0.0),
                       is_slit_smeared=bool(d.get("is_slit_smeared", False)))
        assert panel.slit_smear_check.isChecked() == (slit_length > 0)
        # The field follows the checkbox; an edit to an enabled field with
        # the box unticked would forget the remembered slit.
        assert panel.slit_length_edit.isEnabled() == (slit_length > 0)
        if slit_length > 0:
            assert panel.current_slit_length() == pytest.approx(slit_length)
        assert "model data" in panel.slit_status_label.text()
        assert panel._manual_slit == 0.05    # kept for the next measured file
    finally:
        panel.close()


# ── The question warns before replacing a stored fit ─────────────────────────

def _capture_question(monkeypatch, yes: bool):
    from pyirena.gui._qt import QMessageBox
    calls = []

    def question(parent, title, text, buttons=None, default=None):
        calls.append({"text": text, "default": default})
        return QMessageBox.StandardButton.Yes if yes else QMessageBox.StandardButton.No
    monkeypatch.setattr(QMessageBox, "question", question)
    return calls


@pytest.mark.parametrize("tool", ["modeling", "unified"])
@pytest.mark.parametrize("stored", [None, "fitted", "calculated"])
def test_question_warns_before_replacing_a_stored_fit(tmp_path, monkeypatch, tool, stored):
    _qt_or_skip()
    from pyirena.gui._qt import QMessageBox
    path = _measured(tmp_path)
    if stored is not None:
        d = _read(path)
        q, I = np.asarray(d["Q"]), np.asarray(d["Intensity"])
        group = "modeling_results" if tool == "modeling" else "unified_fit_results"
        save_unified_fit_results(
            filepath=path, q=q, intensity_data=I, intensity_model=I,
            residuals=np.zeros_like(q), levels=[{"G": 1.0, "Rg": 10.0, "B": 0.0, "P": 4.0}],
            background=0.0, chi_squared=1.0, num_levels=1, result_kind=stored)
        if group == "modeling_results":      # same attribute, on the Modeling group
            with h5py.File(path, "a") as f:
                g = f.create_group("entry/modeling_results")
                g.attrs["result_kind"] = stored
    calls = _capture_question(monkeypatch, yes=False)
    panel = _modeling_panel(path) if tool == "modeling" else _unified_panel(path)
    try:
        stored_ok = (panel.save_results() if tool == "modeling"
                     else panel.store_results_to_file())
        assert stored_ok is False and len(calls) == 1
        warns = "already holds a stored fit" in calls[0]["text"]
        assert warns == (stored == "fitted")
        expected_default = (QMessageBox.StandardButton.No if stored == "fitted"
                            else QMessageBox.StandardButton.Yes)
        assert calls[0]["default"] == expected_default
    finally:
        panel.close()
