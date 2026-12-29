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

from pyirena.core.modeling import ModelingConfig, ModelingEngine, SizeDistPopulation
from pyirena.io.nxcansas_modeling import load_modeling_results, save_modeling_results
from pyirena.io.nxcansas_unified import load_unified_fit_results, save_unified_fit_results
from pyirena.io.result_kind import read_result_kind

# ── I/O: the attribute, χ² and the default for older files ───────────────────


def _modeling_result():
    q = np.geomspace(1e-3, 0.3, 80)
    pop = SizeDistPopulation()
    pop.enabled = True
    cfg = ModelingConfig(populations=[pop], background=0.01)
    eng = ModelingEngine()
    I_true, _, _, _ = eng.total_intensity_maybe_smeared(cfg, q, use_cache=True)
    dI = I_true * 0.02
    return eng.fit(cfg, q, I_true * 1.01, dI)


def test_modeling_writer_marks_a_calculated_model(tmp_path):
    res = _modeling_result()
    out = tmp_path / "mod.h5"
    save_modeling_results(out, res, result_kind="calculated")
    back = load_modeling_results(out)
    assert back["result_kind"] == "calculated"
    assert np.isnan(back["chi_squared"]) and np.isnan(back["reduced_chi_squared"])
    np.testing.assert_allclose(back["model_I"], res.model_I)
    assert back["residuals"] is not None     # residuals are kept


def test_modeling_writer_defaults_to_fitted(tmp_path):
    res = _modeling_result()
    out = tmp_path / "mod.h5"
    save_modeling_results(out, res)
    back = load_modeling_results(out)
    assert back["result_kind"] == "fitted"
    assert back["chi_squared"] == pytest.approx(res.chi_squared)


def _unified_kwargs():
    q = np.geomspace(1e-3, 0.3, 50)
    I = 1e2 * np.exp(-(q * 50) ** 2 / 3) + 1e-4 * q**-4
    return dict(q=q, intensity_data=I, intensity_model=I, residuals=np.zeros_like(q),
                levels=[{"G": 100.0, "Rg": 50.0, "B": 1e-4, "P": 4.0}],
                background=0.0, chi_squared=12.5, num_levels=1)


def test_unified_writer_marks_a_calculated_model(tmp_path):
    out = tmp_path / "uf.h5"
    save_unified_fit_results(filepath=out, result_kind="calculated", **_unified_kwargs())
    back = load_unified_fit_results(out)
    assert back["result_kind"] == "calculated"
    assert np.isnan(back["chi_squared"])          # 12.5 passed, NaN written


def test_unified_writer_defaults_to_fitted(tmp_path):
    out = tmp_path / "uf.h5"
    save_unified_fit_results(filepath=out, **_unified_kwargs())
    back = load_unified_fit_results(out)
    assert back["result_kind"] == "fitted"
    assert back["chi_squared"] == pytest.approx(12.5)


def test_files_without_the_attribute_are_fits(tmp_path):
    out = tmp_path / "uf.h5"
    save_unified_fit_results(filepath=out, **_unified_kwargs())
    with h5py.File(out, "a") as f:
        del f["entry/unified_fit_results"].attrs["result_kind"]
    assert load_unified_fit_results(out)["result_kind"] == "fitted"
    assert read_result_kind({"result_kind": b"calculated"}) == "calculated"
    assert read_result_kind({"result_kind": "nonsense"}) == "fitted"


@pytest.mark.parametrize("writer", ["modeling", "unified"])
def test_writers_refuse_an_unknown_kind(tmp_path, writer):
    with pytest.raises(ValueError, match="result_kind"):
        if writer == "modeling":
            save_modeling_results(tmp_path / "m.h5", _modeling_result(), result_kind="guess")
        else:
            save_unified_fit_results(filepath=tmp_path / "u.h5", result_kind="guess",
                                     **_unified_kwargs())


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
        if slit_length > 0:
            assert panel.current_slit_length() == pytest.approx(slit_length)
        assert "model data" in panel.slit_status_label.text()
        assert panel._manual_slit == 0.05    # kept for the next measured file
    finally:
        panel.close()
