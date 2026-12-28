"""Scientific conventions settled 26-12-2026 (year-end review, finding 52).

* Rg of Size Distribution and Modeling is the Guinier radius of gyration of
  the particles; the old values stay as ``r_rms_volume`` / ``Rg_volume``, and
  files written before 1.5.0 are converted on load.
* The Modeling scale is the volume fraction φ.
* Rebin ('log' / 'linear') averages the points in each bin, as Igor does.
* Fractals Monte Carlo: points per primary sphere ∝ R³.
"""

from __future__ import annotations

import h5py
import numpy as np
import pytest

from pyirena.core.form_factors import (
    bin_widths,
    build_g_matrix,
    ensemble_rg,
    volume_rms_radius,
)


def _lognormal(r, median, sigma, total=1.0):
    p = np.exp(-(np.log(r / median)) ** 2 / (2 * sigma ** 2)) / (r * sigma * np.sqrt(2 * np.pi))
    return total * p


# ── Rg ───────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("sigma", [0.25, 0.5])
def test_sphere_rg_matches_the_lognormal_formula(sigma):
    r = np.geomspace(1, 1e5, 20000)
    P = _lognormal(r, 200.0, sigma)
    mu = np.log(200.0)
    assert ensemble_rg("sphere", r, P) == pytest.approx(np.sqrt(0.6) * np.exp(mu + 4 * sigma ** 2),
                                                        rel=1e-4)
    assert volume_rms_radius(r, P) == pytest.approx(np.exp(mu + sigma ** 2), rel=1e-4)


@pytest.mark.parametrize("shape, params", [
    ("sphere", {}),
    ("spheroid", {"aspect_ratio": 3.0}),
    ("spheroid", {"aspect_ratio": 0.3}),
    ("cylinder_ar", {"aspect_ratio": 2.0}),
    ("cylinder_length", {"length": 400.0}),
    ("cs_sphere_by_core", {"sld_core": 10.0, "sld_shell": 1.0, "sld_solvent": 9.46,
                           "t_shell": 20.0}),
])
def test_rg_is_the_guinier_slope_of_the_model(shape, params):
    """Rg equals −3·d ln I/dQ² at Q → 0 of the population's own G-matrix curve."""
    r = np.geomspace(20, 400, 300)
    P = _lognormal(r, 80.0, 0.3)
    q = np.array([1e-5, 2e-5])
    I = build_g_matrix(q, r, shape, 1.0, **params) @ (P * bin_widths(r))
    rg_guinier = np.sqrt(-3 * np.log(I[1] / I[0]) / (q[1] ** 2 - q[0] ** 2))
    assert ensemble_rg(shape, r, P, **params) == pytest.approx(rg_guinier, rel=2e-4)


def test_sizes_fit_reports_both_radii():
    from pyirena.core.sizes import SizesDistribution

    q = np.geomspace(2e-3, 0.3, 150)
    r_true = np.geomspace(5, 2000, 3000)
    P_true = _lognormal(r_true, 100.0, 0.3, total=0.01)
    I = build_g_matrix(q, r_true, "sphere", 100.0) @ (P_true * bin_widths(r_true))
    s = SizesDistribution()
    s.r_min, s.r_max, s.n_bins, s.contrast, s.method = 20, 600, 120, 100.0, "maxent"
    res = s.fit(q, I, 0.02 * I)
    assert res["rg"] == pytest.approx(ensemble_rg("sphere", res["r_grid"], res["distribution"]))
    assert res["r_rms_volume"] == pytest.approx(
        volume_rms_radius(res["r_grid"], res["distribution"]))
    # Roughly the true values of the generating distribution.
    assert res["rg"] == pytest.approx(ensemble_rg("sphere", r_true, P_true), rel=0.05)
    assert res["r_rms_volume"] == pytest.approx(volume_rms_radius(r_true, P_true), rel=0.05)


def _sizes_file(path, r, P, legacy: bool):
    from pyirena.io.nxcansas_sizes import save_sizes_results
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    q = np.geomspace(1e-3, 0.3, 50)
    I = np.ones_like(q)
    create_nxcansas_file(path, q, I, 0.05 * I, sample_name="s")
    params = {"chi_squared": 1.0, "volume_fraction": 0.01, "shape": "sphere",
              "rg": 123.0, "r_rms_volume": 77.0}
    if legacy:
        params.pop("r_rms_volume")
    save_sizes_results(path, q, I, I, np.zeros_like(q), r, P, params)
    if legacy:
        with h5py.File(path, "a") as f:
            del f["entry/sizes_results"].attrs["rg_definition"]


def test_sizes_files_round_trip_and_old_files_are_converted(tmp_path):
    from pyirena.io.nxcansas_sizes import load_sizes_results

    r = np.geomspace(10, 1000, 80)
    P = _lognormal(r, 100.0, 0.3, total=0.01)
    new = tmp_path / "new.h5"
    _sizes_file(new, r, P, legacy=False)
    res = load_sizes_results(new)
    assert res["rg"] == 123.0 and res["r_rms_volume"] == 77.0

    old = tmp_path / "old.h5"
    _sizes_file(old, r, P, legacy=True)
    res = load_sizes_results(old)
    assert res["r_rms_volume"] == 123.0             # the old 'rg'
    assert res["rg"] == pytest.approx(ensemble_rg("sphere", r, P))


# ── Modeling: scale is φ; Rg and Rg_volume ───────────────────────────────────

def test_modeling_volume_fraction_is_the_scale():
    from pyirena.core.modeling import ModelingEngine, SizeDistPopulation, compute_derived

    pop = SizeDistPopulation(dist_type="lognormal",
                             dist_params={"min_size": 10.0, "mean_size": 50.0, "sdeviation": 0.3},
                             form_factor="sphere", contrast=100.0, scale=0.2)
    eng = ModelingEngine()
    r = eng.build_radius_grid(pop)
    vd, nd = eng.build_distributions(pop, r)
    d = compute_derived(r, vd, nd, pop)
    assert d["volume_fraction"] == pytest.approx(0.2)          # was 0.276 from φ(1−φ)
    assert np.sum(vd * bin_widths(r)) == pytest.approx(0.2)    # distribution agrees
    assert d["Rg"] == pytest.approx(ensemble_rg("sphere", r, vd), rel=1e-9)
    rg_vol = np.sqrt(np.sum(0.6 * r ** 2 * vd * bin_widths(r)) / np.sum(vd * bin_widths(r)))
    assert d["Rg_volume"] == pytest.approx(rg_vol, rel=1e-9)


def test_old_modeling_files_get_todays_derived_values():
    from pyirena.io.nxcansas_modeling import _convert_legacy_derived

    r = np.geomspace(10, 500, 100)
    vd = _lognormal(r, 50.0, 0.3, total=0.2)
    pop = {"pop_type": "size_dist", "form_factor": "sphere", "ff_params": {},
           "scale": 0.2, "radius_grid": r, "volume_dist": vd,
           "derived": {"volume_fraction": 0.2764, "Rg": 44.0}}
    _convert_legacy_derived(pop)
    assert pop["derived"]["volume_fraction"] == 0.2
    assert pop["derived"]["Rg_volume"] == 44.0
    assert pop["derived"]["Rg"] == pytest.approx(ensemble_rg("sphere", r, vd))


# ── Rebin averages ───────────────────────────────────────────────────────────

def _rebin(q, I, dI, dQ=None, n=200, mode="log"):
    from pyirena.core.data_manipulation import DataManipulation, RebinConfig

    return DataManipulation.rebin(q, I, dI, dQ, RebinConfig(mode=mode, n_points=n))


def test_rebin_keeps_the_area_of_a_narrow_peak():
    q = np.geomspace(1e-3, 1.0, 5000)
    s = 0.005 * 0.1 / 2.355
    I = 1e-4 * q ** -4 + 0.05 + 30.0 * np.exp(-0.5 * ((q - 0.1) / s) ** 2)
    r = _rebin(q, I, 0.02 * I)

    def area(qq, yy):
        m = (qq > 0.09) & (qq < 0.11)
        return np.trapezoid(yy[m] - (1e-4 * qq[m] ** -4 + 0.05), qq[m])

    assert area(r.q, r.I) == pytest.approx(area(q, I), rel=0.03)


def test_rebin_sigma_is_the_error_of_the_mean_and_q_is_the_points_mean():
    q = np.linspace(1.0, 2.0, 1000)
    I = np.full_like(q, 10.0)
    dI = np.full_like(q, 1.0)
    r = _rebin(q, I, dI, n=10, mode="linear")
    assert r.q.size == 10
    counts = np.round(1.0 / r.dI ** 2)           # σ = 1/√n for unit σᵢ
    assert counts.sum() == 1000
    np.testing.assert_allclose(r.I, 10.0)
    assert np.all(np.diff(r.q) > 0)


def test_rebin_leaves_out_empty_bins():
    q = np.geomspace(1e-3, 1.0, 50)               # sparser than the grid
    I = q ** -2
    r = _rebin(q, I, 0.01 * I, n=200)
    assert r.q.size == 50                         # one point per occupied bin
    np.testing.assert_allclose(r.q, q)
    np.testing.assert_allclose(r.I, I)


def test_rebin_dq_includes_the_spread_within_the_bin():
    q = np.linspace(1.0, 2.0, 1000)
    I = np.ones_like(q)
    dQ = np.full_like(q, 1e-3)
    r = _rebin(q, I, 0.01 * I, dQ=dQ, n=10, mode="linear")
    assert np.all(r.dQ > 1e-3)
    width = 1.0 / 9                                # 10 centres from 1 to 2
    assert r.dQ[5] == pytest.approx(np.sqrt(1e-6 + width ** 2 / 12), rel=0.05)


def test_rebin_rejects_an_unknown_mode():
    from pyirena.core.data_manipulation import DataManipulation, RebinConfig

    q = np.geomspace(1e-3, 1, 100)
    with pytest.raises(ValueError):
        DataManipulation.rebin(q, q, q, None, RebinConfig(mode="cubic"))


# ── Fractals: points per sphere ∝ R³ ─────────────────────────────────────────

def test_fractal_point_density_is_the_same_in_every_sphere(monkeypatch):
    from pyirena.core import fractals

    calls = []
    real = fractals._uniform_points_in_sphere

    def spy(n, radius, rng):
        calls.append((n, radius))
        return real(n, radius, rng)

    monkeypatch.setattr(fractals, "_uniform_points_in_sphere", spy)
    positions = np.array([[i, 0, 0] for i in range(200)])
    cloud = fractals._point_cloud_from_aggregate(positions, 20.0, 50, seed=1,
                                                 polydispersity=0.2)
    n = np.array([c[0] for c in calls], dtype=float)
    R = np.array([c[1] for c in calls])
    assert len(cloud) == n.sum()
    assert abs(n.mean() - 50) < 1                 # mean still n per sphere
    density = n / R ** 3
    big = n > 20                                  # rounding matters for few points
    assert np.std(density[big]) / np.mean(density[big]) < 0.03


def test_fractal_monodisperse_cloud_is_unchanged():
    from pyirena.core.fractals import _point_cloud_from_aggregate

    positions = np.array([[i, 0, 0] for i in range(10)])
    assert len(_point_cloud_from_aggregate(positions, 20.0, 50, seed=1)) == 500


def test_single_value_readers_convert_old_sizes_files(tmp_path):
    """HDF5 viewer Collect Values and api.aggregate agree with the loader."""
    pytest.importorskip("PySide6")      # the HDF5 viewer readers live in pyirena.gui
    from pyirena.api.aggregate import _extract_scalar
    from pyirena.gui.hdf5viewer.pyirena_readers import collect_value

    r = np.geomspace(10, 1000, 80)
    P = _lognormal(r, 100.0, 0.3, total=0.01)
    true_rg = ensemble_rg("sphere", r, P)
    for name, legacy, rg, rms in (("old.h5", True, true_rg, 123.0),
                                  ("new.h5", False, 123.0, 77.0)):
        path = tmp_path / name
        _sizes_file(path, r, P, legacy=legacy)
        assert collect_value(path, {"type": "sizes", "item": "rg"}) == pytest.approx(rg)
        assert collect_value(path, {"type": "sizes", "item": "r_rms_volume"}) == pytest.approx(rms)
        with h5py.File(path, "r") as f:
            assert _extract_scalar(f, "size_distribution", "rg")[0] == pytest.approx(rg)
            assert _extract_scalar(f, "size_distribution", "r_rms_volume")[0] == pytest.approx(rms)
