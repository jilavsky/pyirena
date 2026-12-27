"""WAXS Peak Fit: LogNormal height, χ² meaning per weighting, bad points.

The LogNormal peak used to be normalised to the largest value on the q grid
it was evaluated on, so a peak whose mode lay outside that grid had its tail
scaled up to full height, and the curve disagreed with ``peak_area``.
"""

import copy

import numpy as np
import pytest

from pyirena.core import waxs_peakfit as W


def test_lognormal_subset_equals_full_evaluation_restricted():
    q = np.linspace(0.02, 0.4, 2001)
    full = W.lognormal_peak(q, 3.0, 0.1, 0.01)
    for sl in (slice(1200, 1700), slice(0, 300), slice(400, 460), slice(500, 501)):
        np.testing.assert_allclose(W.lognormal_peak(q[sl], 3.0, 0.1, 0.01), full[sl],
                                   rtol=1e-12, atol=0.0)


def test_lognormal_tail_window_is_not_rescaled():
    qt = np.linspace(0.2, 0.3, 5)              # mode at 0.1 lies outside
    assert np.all(W.lognormal_peak(qt, 1.0, 0.1, 0.01) < 1e-50)


def test_lognormal_height_is_A_at_mode_on_any_grid():
    assert W.lognormal_peak(np.array([0.1]), 2.5, 0.1, 0.02)[0] == pytest.approx(2.5)
    coarse = np.linspace(0.05, 0.15, 21) + 0.0025   # straddles the mode
    assert W.lognormal_peak(coarse, 1.0, 0.1, 0.004).max() < 1.0


def test_lognormal_curve_integrates_to_peak_area():
    q = np.linspace(1e-3, 1.0, 400001)
    for Q0, F in ((0.1, 0.01), (0.3, 0.12), (1.5e-2, 6e-3)):
        y = W.lognormal_peak(q, 2.0, Q0, F)
        area = W.peak_area("LogNormal", {"A": 2.0, "Q0": Q0, "FWHM": F})
        assert np.trapezoid(y, q) == pytest.approx(area, rel=1e-6)


def _data(rng=1):
    r = np.random.default_rng(rng)
    q = np.linspace(1, 3, 400)
    I = 5 + 2 * q + 50 * W.gauss_peak(q, 1, 2.0, 0.05) + r.normal(0, 0.2, 400)
    return q, I, np.full(400, 0.2)


def _fit(bg, I, dI, q, weight_mode="standard"):
    pk = [W.default_peak_params("Gauss", Q0=2.01, A=40, FWHM=0.06)]
    m = W.WAXSPeakFitModel(bg, copy.deepcopy(pk))
    return m.fit(q, I, dI, W.default_bg_params(bg), copy.deepcopy(pk),
                 weight_mode=weight_mode)


@pytest.mark.parametrize("bg", ["SNIP", "Rolling Ball", "Rolling Quantile Spline"])
def test_nan_intensity_with_adaptive_background_fits(bg):
    q, I, dI = _data()
    clean = _fit(bg, I, dI, q)
    I2 = I.copy()
    I2[100] = np.nan
    r = _fit(bg, I2, dI, q)
    assert r["success"], r["message"]
    assert r["peaks"][0]["A"]["value"] == pytest.approx(
        clean["peaks"][0]["A"]["value"], rel=0.02)
    assert np.isnan(r["residuals"][100])


@pytest.mark.parametrize("mode", ["standard", "equal", "relative"])
def test_result_states_which_weighting_produced_chi2(mode):
    q, I, dI = _data()
    r = _fit("Linear", I, dI, q, weight_mode=mode)
    assert r["weight_mode"] == mode
    assert r["chi2_weighting"] == W._CHI2_WEIGHTING[mode]
    # The residual array is σ-normalised whatever the mode.
    assert np.nansum(r["residuals"] ** 2) / r["dof"] == pytest.approx(0.83, abs=0.05)


def test_standard_without_uncertainties_estimates_sigma():
    """A direct call without σ estimates it (shared rule), as the GUI, batch
    and API do — it used to fit unweighted."""
    q, I, dI = _data()
    r = _fit("Linear", I, None, q)
    assert r["success"], r["message"]
    assert r["chi2_weighting"] == W._CHI2_WEIGHTING["standard"]
    # The estimate is close to the true noise (0.2), so χ²/dof is near 1.
    assert 0.5 < r["reduced_chi2"] < 1.5
    ref = _fit("Linear", I, dI, q)
    assert r["peaks"][0]["Q0"]["value"] == pytest.approx(
        ref["peaks"][0]["Q0"]["value"], rel=1e-3)


def test_zero_sigma_point_is_repaired_not_dropped():
    """σ ≤ 0 on a direct call: |I| × 0.05 (shared rule); it used to be dropped."""
    q, I, dI = _data()
    dI2 = dI.copy()
    dI2[150] = 0.0
    r = _fit("Linear", I, dI2, q)
    assert r["success"], r["message"]
    assert np.isfinite(r["residuals"][150])
    assert r["dof"] == _fit("Linear", I, dI, q)["dof"]


def test_unknown_weight_mode_raises():
    q, I, dI = _data()
    with pytest.raises(ValueError, match="weight_mode"):
        _fit("Linear", I, dI, q, weight_mode="sigma")


def test_fewer_points_than_parameters_is_a_failure_not_an_exception():
    q, I, dI = _data()
    pk = [W.default_peak_params("Gauss", Q0=2.01, A=40, FWHM=0.06)]
    m = W.WAXSPeakFitModel("5th Polynomial", copy.deepcopy(pk), no_limits=True)
    r = m.fit(q[:8], I[:8], dI[:8], W.default_bg_params("5th Polynomial"),
              copy.deepcopy(pk))
    assert r["success"] is False
    assert "free parameters" in r["message"]


# ── The saved file states what its χ² measures ──────────────────────────────

@pytest.mark.parametrize("mode", ["standard", "equal", "relative"])
def test_saved_waxs_result_records_weighting(tmp_path, mode):
    import pyirena.api.control as ctrl
    from pyirena.io.nxcansas_waxs_peakfit import load_waxs_peakfit_results

    rng = np.random.default_rng(4)
    q = np.linspace(0.5, 5.0, 300)
    I = 10.0 + 2.0 / q + 50.0 * np.exp(-((q - 1.8) ** 2) / (2 * 0.12 ** 2))
    I = I * (1 + 0.01 * rng.standard_normal(q.size))
    sid = ctrl.open_dataset_from_data(list(q), list(I), error=list(0.01 * I))["session_id"]
    assert "error" not in ctrl.select_waxs_model(sid)
    assert "error" not in ctrl.find_waxs_peaks(sid)
    assert "error" not in ctrl.run_waxs_fit(sid, weight_mode=mode)
    out = tmp_path / f"waxs_{mode}.h5"
    assert "error" not in ctrl.save_waxs_fit(sid, output_path=str(out))
    back = load_waxs_peakfit_results(out)
    assert back["weight_mode"] == mode
    assert back["chi2_weighting"]
    assert back["chi2_weighting"].split(":")[0] in ("chi-squared", "unweighted", "relative")


def test_old_waxs_files_load_without_weighting(tmp_path):
    import h5py

    import pyirena.api.control as ctrl
    from pyirena.io.nxcansas_waxs_peakfit import load_waxs_peakfit_results

    q = np.linspace(0.5, 5.0, 300)
    I = 10.0 + 2.0 / q + 50.0 * np.exp(-((q - 1.8) ** 2) / (2 * 0.12 ** 2))
    sid = ctrl.open_dataset_from_data(list(q), list(I), error=list(0.01 * I))["session_id"]
    ctrl.select_waxs_model(sid)
    ctrl.find_waxs_peaks(sid)
    ctrl.run_waxs_fit(sid)
    out = tmp_path / "old.h5"
    ctrl.save_waxs_fit(sid, output_path=str(out))
    with h5py.File(out, "r+") as f:
        g = f["entry/waxs_peakfit_results"]
        del g.attrs["weight_mode"], g.attrs["chi2_weighting"]
    back = load_waxs_peakfit_results(out)
    assert back["weight_mode"] is None and back["chi2_weighting"] is None
