"""Carbon model Monte Carlo: noise amplitude, bounds and bookkeeping.

The MC pass must perturb the data by their measured uncertainty, not by the
residual weights. Under relative weighting the weights are ``|I|``, and using
them as the noise amplitude added 100 % noise and inflated every Monte-Carlo
uncertainty about a hundredfold.
"""

import numpy as np
import pytest

from pyirena.core.carbon_fit import CarbonFitModel
from pyirena.core.fit_runner import run_carbon


@pytest.fixture(scope="module")
def data():
    q = np.geomspace(1e-3, 6, 300)
    I_true = CarbonFitModel().evaluate(q)
    err = 0.01 * I_true
    rng = np.random.default_rng(0)
    return q, I_true + rng.normal(0.0, err), err


def _fit(data, weighting, n_mc=8, error="measured", **kw):
    q, I, err = data
    m = CarbonFitModel()
    m.weighting = weighting
    m.n_mc_runs = n_mc
    return m.fit(q, I, err if error == "measured" else None, **kw)


def test_mc_uncertainty_does_not_depend_on_weighting(data):
    r_sig = _fit(data, "sigma")
    r_rel = _fit(data, "relative")
    assert r_sig.mc["available"] and r_rel.mc["available"]
    assert r_rel.mc["sigma_source"] == "measured"
    for key in ("background.S_macro", "saxs.phi", "saxs.pore_radius"):
        ratio = r_rel.errors[key] / r_sig.errors[key]
        assert 0.5 < ratio < 2.0, (key, ratio)


def test_mc_agrees_with_covariance_under_relative_weighting(data):
    r_cov = _fit(data, "relative", n_mc=0)
    r_mc = _fit(data, "relative")
    key = "background.S_macro"
    assert r_mc.errors[key] < 3.0 * r_cov.errors[key]


def test_mc_without_uncertainties_uses_estimated_sigma(data):
    """A direct call without σ estimates it (shared point/σ rule), exactly as
    run_carbon does, and MC is labelled with where σ came from. Until 1.5.0
    the core refused MC here unless the caller passed mc_noise_sigma."""
    q, I, _ = data
    r = _fit(data, "relative", error=None)
    assert r.mc["available"] is True
    assert r.mc["sigma_source"] in ("estimated", "generated")
    assert r.I_error is not None and np.all(r.I_error > 0)
    # The estimated σ wins over an explicit mc_noise_sigma, as on the runner path.
    r2 = _fit(data, "relative", error=None, mc_noise_sigma=0.5 * np.abs(I))
    assert r2.mc["sigma_source"] == r.mc["sigma_source"]
    assert r2.errors == pytest.approx(r.errors, rel=1e-12, nan_ok=True)


def test_zero_sigma_is_repaired_not_whole_curve_relative(data):
    """One σ = 0 point on a direct call: repaired to |I| × 0.05 (shared rule).
    It used to switch 'auto' to relative weighting for the whole curve."""
    q, I, err = data
    e2 = err.copy()
    e2[100] = 0.0
    ref = CarbonFitModel()
    ref.weighting = "auto"
    r_ref = ref.fit(q, I, err)
    m = CarbonFitModel()
    m.weighting = "auto"
    r = m.fit(q, I, e2)
    assert r.I_error[100] == pytest.approx(0.05 * abs(I[100]))
    assert r.chi_squared == pytest.approx(r_ref.chi_squared, rel=0.05)


def test_mc_records_counts_and_seed(data):
    r = _fit(data, "sigma", n_mc=5, mc_seed=7)
    assert r.mc["n_runs"] == 5
    assert r.mc["n_done"] == 5
    assert 2 <= r.mc["n_ok"] <= 5
    assert r.mc["seed"] == 7
    assert r.to_dict()["mc"]["n_ok"] == r.mc["n_ok"]


def test_mc_is_reproducible_for_a_seed(data):
    a = _fit(data, "sigma", n_mc=4, mc_seed=3)
    b = _fit(data, "sigma", n_mc=4, mc_seed=3)
    assert a.errors == pytest.approx(b.errors, nan_ok=True)


def test_mc_skips_non_converged_passes(data, monkeypatch):
    """A refit that returns a vector without converging is not a sample."""
    import pyirena.core.carbon_fit as cf

    real = cf.least_squares
    calls = {"n": 0}

    def flaky(*args, **kwargs):
        sol = real(*args, **kwargs)
        calls["n"] += 1
        if calls["n"] > 1 and calls["n"] % 2 == 0:   # every other MC pass
            sol.success = False
            sol.status = 0
        return sol

    monkeypatch.setattr(cf, "least_squares", flaky)
    r = _fit(data, "sigma", n_mc=6)
    assert r.mc["n_done"] == 6
    assert r.mc["n_ok"] == 3


def test_mc_not_run_after_unconverged_main_fit(data, monkeypatch):
    import pyirena.core.carbon_fit as cf

    real = cf.least_squares

    def budget_exhausted(*args, **kwargs):
        sol = real(*args, **kwargs)
        sol.success = False
        sol.status = 0
        return sol

    monkeypatch.setattr(cf, "least_squares", budget_exhausted)
    q, I, err = data
    m = CarbonFitModel()
    m.n_mc_runs = 4
    r = m.fit(q, I, err)
    assert r.success is False
    assert r.mc["available"] is False
    assert "did not converge" in r.mc["reason"]


def test_mc_uses_main_fit_bounds_with_no_limits(data, monkeypatch):
    import pyirena.core.carbon_fit as cf

    real = cf.least_squares
    seen = []

    def spy(*args, **kwargs):
        seen.append(tuple(np.asarray(b, dtype=float).copy() for b in kwargs["bounds"]))
        return real(*args, **kwargs)

    monkeypatch.setattr(cf, "least_squares", spy)
    _fit(data, "sigma", n_mc=3, no_limits=True)
    main_lo, main_hi = seen[0]
    for lo, hi in seen[1:]:
        np.testing.assert_array_equal(lo, main_lo)
        np.testing.assert_array_equal(hi, main_hi)


def test_runner_passes_generated_fraction_for_mc(data):
    q, I, _ = data
    m = CarbonFitModel()
    m.weighting = "relative"
    run = run_carbon(m, q, I, None, n_mc_runs=4, mc_noise_fraction=0.01)
    assert run.result.mc["available"] is True
    # No σ: prepare_fit_arrays supplies it (estimated, or the fallback
    # fraction for a noise-free curve) and MC is labelled accordingly (1.5.0).
    assert run.result.mc["sigma_source"] in ("estimated", "generated")
    assert m.n_mc_runs == 0                      # restored
