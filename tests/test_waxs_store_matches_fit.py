"""WAXS Store in File saves the fit itself (review finding 28).

Before: σ values were matched to peak rows by list position, so Sort peaks
swapped them; χ² was recomputed over the whole data range with σ weights
whatever weighting the fit used (reduced χ² 544.9 became 17.4); and an
adaptive background was re-evaluated on the full data instead of the fitted
window (up to 6.5 % different at the edges).
"""
from __future__ import annotations

import numpy as np
import pytest

try:
    from pyirena.gui._qt import QApplication
    from pyirena.gui.waxs_peakfit_panel import WAXSPeakFitPanel
except ImportError:                                   # pragma: no cover
    pytest.skip("Qt not available", allow_module_level=True)

from pyirena.core.waxs_peakfit import default_peak_params
from pyirena.io.nxcansas_unified import create_nxcansas_file
from pyirena.io.nxcansas_waxs_peakfit import load_waxs_peakfit_results

Q_RANGE = (1.6, 3.6)


def _g(q, q0, a, fw):
    return a * np.exp(-4 * np.log(2) * (q - q0) ** 2 / fw ** 2)


@pytest.fixture
def fitted(tmp_path):
    app = QApplication.instance() or QApplication([])  # noqa: F841
    rng = np.random.default_rng(1)
    q = np.linspace(1.0, 4.0, 1500)
    I0 = 50 + 30 * np.exp(-q) + _g(q, 3.0, 2000, 0.03) + _g(q, 2.0, 400, 0.05) \
        + _g(q, 1.3, 500, 0.04)            # third peak outside the fit range
    dI = np.sqrt(I0)
    I = I0 + rng.normal(0, dI)
    path = tmp_path / "waxs.h5"
    create_nxcansas_file(path, q, I, error=dI, sample_name="waxs")

    p = WAXSPeakFitPanel()
    p.set_data(q, I, dI, label="waxs", filepath=str(path), is_nxcansas=True)
    p._ps_crosscorr_cb.setChecked(False)
    p._ps_scan_cb.setChecked(False)
    p._bg_combo.setCurrentText("SNIP")
    p._weight_combo.setCurrentIndex(2)                 # relative weighting
    p._clear_peaks()
    p._add_peak_row(default_peak_params("Gauss", Q0=3.0, A=1500, FWHM=0.03))  # strong first
    p._add_peak_row(default_peak_params("Gauss", Q0=2.0, A=350, FWHM=0.05))
    p._graph.set_q_range(*Q_RANGE)
    p._run_fit()
    p._jobs.wait()
    assert p._last_fit_result["success"], p._status.text()
    yield p, path, q, I
    p._jobs.shutdown()
    p.close()


def _by_q0(peaks, stds):
    return {round(float(pk["Q0"]["value"]), 2): sd for pk, sd in zip(peaks, stds)}


def test_sort_then_store_keeps_each_peaks_uncertainty(fitted):
    p, path, *_ = fitted
    fit = p._last_fit_result
    expected = _by_q0(fit["peaks"], fit["peaks_std"])
    p._sort_peaks_by_q()
    assert p._store_in_file() is True
    s = load_waxs_peakfit_results(path)
    q0s = [float(pk["Q0"]["value"]) for pk in s["peaks"]]
    assert q0s == sorted(q0s)                           # stored in the order shown
    stored = _by_q0(s["peaks"], s["peaks_std"])
    assert set(stored) == set(expected)
    for q0, sd in expected.items():
        assert stored[q0]["A"] == pytest.approx(sd["A"])
        assert stored[q0]["Q0"] == pytest.approx(sd["Q0"])
    # Full precision, not the 6 digits the fields show.
    for pk in s["peaks"]:
        fitpk = next(f for f in fit["peaks"]
                     if abs(f["Q0"]["value"] - pk["Q0"]["value"]) < 1e-12)
        assert pk["A"]["value"] == fitpk["A"]["value"]


def test_stored_statistics_and_weighting_are_the_fits(fitted):
    p, path, *_ = fitted
    fit = p._last_fit_result
    assert p._store_in_file() is True
    s = load_waxs_peakfit_results(path)
    assert s["chi_squared"] == pytest.approx(fit["chi2"])
    assert s["reduced_chi_squared"] == pytest.approx(fit["reduced_chi2"])
    assert s["dof"] == fit["dof"]
    assert s["weight_mode"] == "relative"
    assert s["chi2_weighting"] == fit["chi2_weighting"]
    assert s["q_min"] == pytest.approx(Q_RANGE[0]) and s["q_max"] == pytest.approx(Q_RANGE[1])


def test_adaptive_background_and_model_are_the_fits(fitted):
    p, path, q, I = fitted
    fit = p._last_fit_result
    ctx_q = p._last_fit_context["q"]
    assert p._store_in_file() is True
    s = load_waxs_peakfit_results(path)
    np.testing.assert_allclose(s["Q"], ctx_q)
    np.testing.assert_allclose(s["I_bg"], fit["I_bg"])
    np.testing.assert_allclose(s["I_fit"], fit["I_model"])
    # The drawn background inside the range is the fitted one too.
    _, I_bg_drawn, _ = p._compute_model()
    inside = (q >= Q_RANGE[0]) & (q <= Q_RANGE[1])
    np.testing.assert_allclose(I_bg_drawn[inside], fit["I_bg"], rtol=1e-12)


def test_store_refused_without_a_fit_or_after_edits(fitted):
    p, path, *_ = fitted
    rows = p._peak_rows
    # A peak value typed after the fit.
    val = rows[0]._param_rows["A"]["val"]
    old = val.float_value()
    val.set_float(old * 1.5)
    assert p._store_in_file() is False
    assert "fit again" in p._status.text()
    val.set_float(old)                                  # back to the fitted value
    assert p._store_in_file() is True
    # A peak added after the fit.
    p._add_peak_row(default_peak_params("Gauss", Q0=2.5, A=10, FWHM=0.05))
    assert p._store_in_file() is False
    p._remove_peak_row_silent(p._peak_rows[-1])
    assert p._store_in_file() is True
    # Revert brings back the starting values.
    p._revert()
    assert p._store_in_file() is False
    # No fit at all (new data clear it).
    p.set_data(*[np.asarray(a) for a in (fitted[2], fitted[3])], None,
               label="again", filepath=str(path), is_nxcansas=True)
    assert p._store_in_file() is False
