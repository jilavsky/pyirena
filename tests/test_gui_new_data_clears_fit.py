"""Loading new data into a fit panel must drop the previous file's fit.

Found while planning the Series walker (30-11-2026,
``planning/series-walker/README.md`` §2). Three panels kept per-fit state
across ``set_data``:

* **Modeling** kept ``_last_result`` and left *Store in File* enabled, so
  load A → Fit → load B → Store wrote A's model curve, parameters and χ²
  into B's file.
* **Unified Fit** kept ``fit_result``, the Monte-Carlo uncertainties and the
  fit-quality metrics, so Store after loading another file skipped the "no fit
  yet" question and wrote A's χ² and σ into B's file.
* **WAXS Peak Fit** kept the cached last fit, from which Store takes the
  peak and background σ, so B's file got A's uncertainties.

Both wrote wrong numbers silently. The parameters themselves must *stay*: the
next fit starts from them, which is what a user stepping through a series
expects.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest


def _require_qt() -> None:
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6/PyQt6) not available", allow_module_level=True)


_require_qt()
pytest.importorskip("pyqtgraph")

from pyirena.gui._qt import QApplication  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
UNIFIED_A = ROOT / "validationData" / "unified" / "unified_two_level.h5"
UNIFIED_B = ROOT / "validationData" / "unified" / "unified_one_level.h5"
MODELING_A = ROOT / "validationData" / "modeling" / "modeling_hardsphere.h5"
MODELING_B = ROOT / "validationData" / "modeling" / "modeling_mass_fractal.h5"

_APP = None


@pytest.fixture(scope="module")
def qapp():
    global _APP
    _APP = QApplication.instance() or QApplication([])
    yield _APP


def _read(path: Path) -> dict:
    from pyirena.io.hdf5 import readGenericNXcanSAS

    return readGenericNXcanSAS(str(path.parent), path.name)


def _has_group(path: Path, group: str) -> bool:
    from pyirena.io.h5open import open_h5

    with open_h5(path, "r") as f:
        return group in f


# ── Unified Fit ──────────────────────────────────────────────────────────────


@pytest.mark.skipif(not (UNIFIED_A.is_file() and UNIFIED_B.is_file()),
                    reason="validationData not present")
def test_unified_new_data_drops_previous_fit(qapp, tmp_path, monkeypatch):
    from pyirena.gui import unified_fit as uf

    a = shutil.copy(UNIFIED_A, tmp_path / UNIFIED_A.name)
    b = Path(shutil.copy(UNIFIED_B, tmp_path / UNIFIED_B.name))
    da, db = _read(Path(a)), _read(b)

    panel = uf.UnifiedFitPanel()
    try:
        panel.set_data(da["Q"], da["Intensity"], da.get("Error"), label="A",
                       filepath=str(a), is_nxcansas=True)
        panel.num_levels_spin.setValue(2)
        panel.run_fit()
        assert panel._jobs.wait(120)
        assert panel.fit_result is not None
        # Pretend an MC run and quality metrics belong to file A as well.
        panel.fit_uncertainties["levels"][0]["G"] = 1.234
        panel._last_quality_metrics = {"marker": "A"}
        g_after_fit = panel.level_widgets[0].get_parameters()["G"]

        panel.set_data(db["Q"], db["Intensity"], db.get("Error"), label="B",
                       filepath=str(b), is_nxcansas=True)

        assert panel.fit_result is None
        assert panel.fit_uncertainties["levels"][0]["G"] == 0.0
        assert panel._last_quality_metrics is None
        # The parameters are kept, so the next fit starts from A's result.
        assert panel.level_widgets[0].get_parameters()["G"] == g_after_fit

        # Store now asks "no fit yet — calculate the model first?". Answer No:
        # nothing may be written into B.
        monkeypatch.setattr(uf.QMessageBox, "question",
                            staticmethod(lambda *a, **k: uf.QMessageBox.StandardButton.No))
        panel.store_results_to_file()
        assert not _has_group(b, "entry/unified_fit_results")
    finally:
        panel.close()


# ── Modeling ─────────────────────────────────────────────────────────────────


@pytest.mark.skipif(not (MODELING_A.is_file() and MODELING_B.is_file()),
                    reason="validationData not present")
def test_modeling_new_data_drops_previous_result(qapp, tmp_path, monkeypatch):
    from pyirena.gui import modeling_panel as mp
    from pyirena.gui.modeling_panel import ModelingPanel

    a = Path(shutil.copy(MODELING_A, tmp_path / MODELING_A.name))
    b = Path(shutil.copy(MODELING_B, tmp_path / MODELING_B.name))
    da, db = _read(a), _read(b)

    panel = ModelingPanel()
    try:
        panel.set_data(da["Q"], da["Intensity"], da.get("Error"), "A", filepath=str(a))
        # A finished fit of file A, as _on_fit_done leaves it.
        sentinel = object()
        panel._last_result = sentinel
        panel._last_quality_metrics = {"marker": "A"}
        panel.btn_save.setEnabled(True)
        panel.btn_mc.setEnabled(True)
        bg_before = panel.bg_edit.text()

        panel.set_data(db["Q"], db["Intensity"], db.get("Error"), "B", filepath=str(b))

        assert panel._last_result is None
        assert panel._last_quality_metrics is None
        # Store stays available: with no fit it offers to store the
        # calculated model (asks first), never A's result.
        assert panel.btn_save.isEnabled()
        assert not panel.btn_mc.isEnabled()
        assert panel.bg_edit.text() == bg_before           # parameters kept
        assert np.array_equal(panel._data_q, np.asarray(db["Q"], dtype=float))

        # Store now asks "no fit yet — calculate the model?". Answer No:
        # nothing may be written into B.
        monkeypatch.setattr(mp.QMessageBox, "question",
                            staticmethod(lambda *a, **k: mp.QMessageBox.StandardButton.No))
        assert panel.save_results() is False
        assert not _has_group(b, "entry/modeling_results")
    finally:
        panel.close()


# ── WAXS Peak Fit ────────────────────────────────────────────────────────────

WAXS_A = ROOT / "validationData" / "waxs" / "waxs_three_gauss.h5"
WAXS_B = ROOT / "validationData" / "waxs" / "waxs_pseudovoigt.h5"


@pytest.mark.skipif(not (WAXS_A.is_file() and WAXS_B.is_file()),
                    reason="validationData not present")
def test_waxs_new_data_drops_cached_uncertainties(qapp, tmp_path):
    """Store in File takes peak/background σ from the cached last fit."""
    from pyirena.gui.waxs_peakfit_panel import WAXSPeakFitPanel

    a = Path(shutil.copy(WAXS_A, tmp_path / WAXS_A.name))
    b = Path(shutil.copy(WAXS_B, tmp_path / WAXS_B.name))
    da, db = _read(a), _read(b)

    panel = WAXSPeakFitPanel()
    try:
        panel.set_data(da["Q"], da["Intensity"], da.get("Error"), label="A",
                       filepath=a, is_nxcansas=True)
        panel._last_fit_result = {"success": True, "chi2": 1.0,
                                  "peaks_std": [{"A": 0.5}], "bg_params_std": {"bg0": 0.1}}

        panel.set_data(db["Q"], db["Intensity"], db.get("Error"), label="B",
                       filepath=b, is_nxcansas=True)

        assert panel._last_fit_result is None
    finally:
        panel.close()
