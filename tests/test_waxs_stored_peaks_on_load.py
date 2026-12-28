"""WAXS Peak Fit: what an interactive load does with a file's stored peaks.

Decision (Jan, 25-12-2026; was planning/TODO.md "WAXS Peak Fit: should loading
a file replace the current peaks"): the current setup wins. Scripts and Series
runs never read stored peaks. An interactive load (Data Selector, Open…,
drag-and-drop) asks when the panel already has peaks, and restores without a
question when it has none. The Q range follows the same choice.
"""

from __future__ import annotations

import shutil
from pathlib import Path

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
WAXS = ROOT / "validationData" / "waxs" / "waxs_three_gauss.h5"

pytestmark = pytest.mark.skipif(not WAXS.is_file(), reason="validationData not present")

_APP = None


@pytest.fixture(scope="module")
def qapp():
    global _APP
    _APP = QApplication.instance() or QApplication([])
    yield _APP


@pytest.fixture
def stored_file(tmp_path):
    """A copy of the three-Gauss file with fitted results stored in it."""
    from pyirena.batch.waxs import fit_waxs_peaks
    from pyirena.core.waxs_peakfit import default_peak_params

    f = Path(shutil.copy(WAXS, tmp_path / WAXS.name))
    peaks = [default_peak_params("Gauss", Q0=q0, A=a, FWHM=w)
             for q0, a, w in ((1.85, 90.0, 0.1), (2.55, 50.0, 0.1), (3.05, 30.0, 0.1))]
    res = fit_waxs_peaks(f, {"bg_shape": "Linear", "peaks": peaks},
                         q_min=1.5, q_max=3.5, save_to_nexus=True, verbose=False)
    assert res is not None and res.get("success")
    return f


@pytest.fixture
def panel(qapp, tmp_path, monkeypatch):
    from pyirena.gui.waxs_peakfit_panel import WAXSPeakFitPanel
    from pyirena.state.state_manager import STATE_DIR_ENV_VAR

    state_dir = tmp_path / "state"
    state_dir.mkdir()
    monkeypatch.setenv(STATE_DIR_ENV_VAR, str(state_dir))
    p = WAXSPeakFitPanel()
    yield p
    p.close()


def _load(panel, path: Path):
    from pyirena.io.hdf5 import readGenericNXcanSAS

    d = readGenericNXcanSAS(str(path.parent), path.name)
    panel.set_data(d["Q"], d["Intensity"], d.get("Error"), label=path.stem,
                   filepath=path, is_nxcansas=True)


def _one_peak_setup(panel, q0=2.0):
    from pyirena.core.waxs_peakfit import default_peak_params

    panel._apply_state({"peaks": [default_peak_params("Lorentz", Q0=q0, A=7.0, FWHM=0.05)]})


def test_keep_current_setup(panel, stored_file, monkeypatch):
    asked = []
    monkeypatch.setattr(panel, "_ask_use_stored_peaks",
                        lambda fp, res: asked.append(fp) or False)
    _load(panel, WAXS)                      # no stored results: no question
    assert asked == []
    _one_peak_setup(panel)
    panel._graph.set_q_range(1.9, 2.8)
    before = panel._get_peaks()

    _load(panel, stored_file)

    assert asked == [stored_file]
    assert panel._get_peaks() == before
    assert panel._graph.get_q_range() == pytest.approx((1.9, 2.8))


def test_use_stored_peaks(panel, stored_file, monkeypatch):
    monkeypatch.setattr(panel, "_ask_use_stored_peaks", lambda fp, res: True)
    _load(panel, WAXS)
    _one_peak_setup(panel)

    _load(panel, stored_file)

    peaks = panel._get_peaks()
    assert len(peaks) == 3
    assert [p["shape"] for p in peaks] == ["Gauss"] * 3
    assert panel._graph.get_q_range() == pytest.approx((1.5, 3.5), abs=0.01)


def test_empty_panel_restores_without_asking(panel, stored_file, monkeypatch):
    def _no(*a):
        raise AssertionError("must not ask when the panel has no peaks")

    monkeypatch.setattr(panel, "_ask_use_stored_peaks", _no)
    panel._apply_state({"peaks": []})
    _load(panel, stored_file)
    assert len(panel._get_peaks()) == 3


def test_q_range_kept_and_clamped_on_plain_load(panel, tmp_path):
    """No stored results: the cursor range is kept, clamped to the new data."""
    _load(panel, WAXS)                       # data span 1.2–4.0
    panel._graph.set_q_range(0.5, 2.5)       # lower bound outside the data
    _load(panel, WAXS)
    lo, hi = panel._graph.get_q_range()
    assert lo == pytest.approx(1.2, abs=1e-3)
    assert hi == pytest.approx(2.5)


def test_saved_q_range_used_on_first_load(panel):
    """Q range from saved state / Load Setup with no data yet applies on load."""
    panel._apply_state({"q_min": 2.0, "q_max": 3.0})
    _load(panel, WAXS)
    assert panel._graph.get_q_range() == pytest.approx((2.0, 3.0))
