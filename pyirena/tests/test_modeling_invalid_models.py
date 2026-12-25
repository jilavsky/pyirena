"""Modeling refuses models it cannot evaluate instead of scoring them well.

Covers: non-finite model curves, degenerate size distributions, the
display G-matrix cache, Guinier-Porod outside its domain, the surface-fractal
Porod crossover, the Unified-level invariant for P ≤ 3, and the fractal
aggregate's Unified levels.
"""

import math
import warnings

import numpy as np
import pytest

from pyirena.core import modeling as M

Q = np.geomspace(1e-3, 0.5, 80)


def _sz_config(width=20.0):
    pop = M.SizeDistPopulation(
        dist_type='schulz_zimm', dist_params={'mean_size': 100.0, 'width': width},
        dist_params_fit={'mean_size': True, 'width': True},
        dist_params_limits={'mean_size': (1, 1e4), 'width': (1, 1e3)}, scale=0.01)
    return M.ModelingConfig(populations=[pop], background=0.01, no_limits=True)


# ── Non-finite model ──────────────────────────────────────────────────────────

def test_non_finite_model_is_a_failed_trial_not_a_perfect_fit():
    eng = M.ModelingEngine()
    cfg = _sz_config()
    I = eng.total_intensity(cfg, Q, use_cache=False)[0]
    dI = 0.03 * I
    x0, _, _, keys = eng._pack_params(cfg)
    x_bad = np.array(x0, float)
    x_bad[keys.index(('pop', 0, 'dist', 'width'))] = -5.0
    chi2_truth = eng._chi2(np.array(x0, float), keys, cfg, Q, I, dI)
    chi2_bad = eng._chi2(x_bad, keys, cfg, Q, I, dI)
    assert chi2_truth == pytest.approx(0.0, abs=1e-12)
    assert chi2_bad > 1e10
    assert eng._eval_failures >= 1


def test_nan_background_is_a_failed_trial():
    eng = M.ModelingEngine()
    cfg = _sz_config()
    I = eng.total_intensity(cfg, Q, use_cache=False)[0]
    x0, _, _, keys = eng._pack_params(cfg)
    x = np.array(x0, float)
    x[keys.index(('background',))] = np.nan
    resid = eng._residuals(x, keys, cfg, Q, I, 0.03 * I)
    assert np.all(resid == M._FAILED_TRIAL_RESIDUAL)


def test_non_finite_data_points_still_get_zero_weight():
    eng = M.ModelingEngine()
    cfg = _sz_config()
    I = eng.total_intensity(cfg, Q, use_cache=False)[0]
    I_obs = I.copy()
    I_obs[5] = np.nan
    x0, _, _, keys = eng._pack_params(cfg)
    resid = eng._residuals(np.array(x0, float), keys, cfg, Q, I_obs, 0.03 * I)
    assert resid[5] == 0.0
    assert np.all(np.abs(resid) < 1e-9)


def test_fit_starting_from_a_non_finite_model_raises():
    eng = M.ModelingEngine()
    cfg = _sz_config()
    I = eng.total_intensity(cfg, Q, use_cache=False)[0]
    cfg.populations[0].dist_params['width'] = -5.0
    with pytest.raises(M.PopulationEvaluationError):
        eng.fit(cfg, Q, I, 0.03 * I)


# ── Degenerate distributions ──────────────────────────────────────────────────

@pytest.mark.parametrize('dist_type,params', [
    ('lognormal', {'min_size': 0.0, 'mean_size': 100.0, 'sdeviation': -0.3}),
    ('lognormal', {'min_size': 0.0, 'mean_size': -100.0, 'sdeviation': 0.3}),
    ('gauss', {'mean_size': 100.0, 'width': -5.0}),
    ('gauss', {'mean_size': 100.0, 'width': 0.0}),
    ('schulz_zimm', {'mean_size': 100.0, 'width': -5.0}),
])
def test_degenerate_distribution_is_refused_not_replaced_by_a_flat_one(dist_type, params):
    eng = M.ModelingEngine()
    pop = M.SizeDistPopulation(dist_type=dist_type, dist_params=params, scale=0.01)
    cfg = M.ModelingConfig(populations=[pop])
    with pytest.raises(M.PopulationEvaluationError):
        eng.total_intensity(cfg, Q, use_cache=False, strict=True)
    # Display path: warned about and left out, never drawn as a flat distribution.
    with pytest.warns(RuntimeWarning, match='Population 1 failed'):
        I, idx, _, _ = eng.total_intensity(cfg, Q, use_cache=False)
    assert idx == []
    np.testing.assert_array_equal(I, np.zeros_like(Q))


# ── Display G-matrix cache ────────────────────────────────────────────────────

def test_display_cache_distinguishes_grids_with_equal_first_points():
    eng = M.ModelingEngine()
    cfg = M.ModelingConfig(populations=[M.SizeDistPopulation()], background=0.0)
    q1 = np.logspace(-3, 0, 200)
    q2 = q1.copy()
    q2[2:] *= 1.5
    eng.total_intensity(cfg, q1)
    I2 = eng.total_intensity(cfg, q2)[0]
    I2_fresh = M.ModelingEngine().total_intensity(cfg, q2)[0]
    np.testing.assert_array_equal(I2, I2_fresh)


def test_display_cache_handles_a_shorter_grid_with_equal_first_points():
    eng = M.ModelingEngine()
    cfg = M.ModelingConfig(populations=[M.SizeDistPopulation()], background=0.0)
    q1 = np.logspace(-3, 0, 200)
    eng.total_intensity(cfg, q1)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        I3 = eng.total_intensity(cfg, q1[:150])[0]
    np.testing.assert_array_equal(I3, M.ModelingEngine().total_intensity(cfg, q1[:150])[0])


def test_fit_clears_the_display_cache():
    eng = M.ModelingEngine()
    cfg = _sz_config()
    I = eng.total_intensity(cfg, Q)[0]
    assert eng._g_cache
    stale_keys = set(eng._g_cache)
    eng.fit(cfg, Q, I, 0.03 * I)
    assert not (stale_keys & set(eng._g_cache))


# ── Guinier-Porod outside its domain ─────────────────────────────────────────

def test_guinier_porod_s_at_or_above_3_is_rejected_clearly():
    with pytest.raises(ValueError, match='s1'):
        M._guinier_porod_intensity(Q, M.GuinierPorodPopulation(s1=3.5))
    with pytest.raises(ValueError, match='s2'):
        M._guinier_porod_intensity(Q, M.GuinierPorodPopulation(s2=3.0))


def test_guinier_porod_s1_above_3_does_not_abort_a_fit_evaluation():
    """It used to escape the per-population handler as a complex-cast error."""
    eng = M.ModelingEngine()
    cfg = M.ModelingConfig(populations=[M.GuinierPorodPopulation(s1=3.5)])
    x0, _, _, keys = eng._pack_params(cfg)
    I = 1.0 / Q
    resid = eng._residuals(np.array(x0, float), keys, cfg, Q, I, 0.05 * I)
    assert np.all(resid == M._FAILED_TRIAL_RESIDUAL)
    assert eng._eval_failures == 1
    with pytest.warns(RuntimeWarning, match='Population 1 failed'):
        eng.total_intensity(cfg, Q)


def test_complex_population_curve_is_caught_by_the_population_handler(monkeypatch):
    monkeypatch.setattr(M, '_guinier_porod_intensity',
                        lambda q, pop: np.ones_like(q) * (1 + 1j))
    eng = M.ModelingEngine()
    cfg = M.ModelingConfig(populations=[M.GuinierPorodPopulation()])
    with pytest.raises(M.PopulationEvaluationError, match='complex'):
        eng.total_intensity(cfg, Q, strict=True)


# ── Surface fractal Porod crossover ──────────────────────────────────────────

def test_surface_fractal_porod_tail_does_not_depend_on_the_grid():
    pop = M.SurfaceFractalPopulation(Ds=2.3, Ksi=300.0, use_porod_transition=True,
                                     Qc=0.05, QcWidth=0.1)
    coarse = np.geomspace(1e-3, 0.5, 12)
    fine = np.unique(np.concatenate([np.geomspace(1e-3, 0.5, 400), coarse]))
    I_coarse = M._surface_fractal_intensity(coarse, pop)
    I_fine = M._surface_fractal_intensity(fine, pop)
    np.testing.assert_allclose(I_coarse, np.interp(coarse, fine, I_fine), rtol=1e-12)


def test_surface_fractal_porod_tail_is_continuous_with_the_fractal_at_qc():
    pop = M.SurfaceFractalPopulation(Ds=2.3, Ksi=300.0, use_porod_transition=True,
                                     Qc=0.05, QcWidth=0.1)
    plain = M.SurfaceFractalPopulation(Ds=2.3, Ksi=300.0)
    I_fr = M._surface_fractal_intensity(np.array([0.05]), plain)[0]
    # Far above Qc only the Porod term remains: A·Q⁻⁴ with A = I_fractal(Qc)·Qc⁴.
    q_hi = np.array([0.4])
    I_hi = M._surface_fractal_intensity(q_hi, pop)[0]
    assert I_hi == pytest.approx(I_fr * 0.05 ** 4 * 0.4 ** -4, rel=1e-9)


# ── Unified-level invariant ──────────────────────────────────────────────────

@pytest.mark.parametrize('P', [2.0, 2.9, 3.0])
def test_unified_level_invariant_is_nan_for_p_up_to_3_without_cutoff(P):
    pop = M.UnifiedLevelPopulation(G=100.0, Rg=50.0, B=1e-3, P=P)
    assert math.isnan(M._uf_invariant(pop))
    assert M.compute_derived(None, None, None, pop)['invariant'] is None


def test_unified_level_invariant_still_computed_for_porod_level():
    pop = M.UnifiedLevelPopulation(G=100.0, Rg=50.0, B=1e-3, P=4.0)
    inv = M._uf_invariant(pop)
    assert np.isfinite(inv) and inv > 0


# ── Fractal aggregate Unified levels ─────────────────────────────────────────

def test_fractal_aggregate_level_uses_igor_g2_equal_z_minus_1():
    from types import SimpleNamespace

    from pyirena.core.fractals import intensity_unified
    p = SimpleNamespace(rg_primary=10.0, rg_aggregate=200.0, df=1.8, z=10)
    I0 = intensity_unified(p, np.array([1e-6]))[0]
    assert I0 == pytest.approx(10.0, rel=1e-3)       # G1 + G2 = 1 + (z - 1)
    single = SimpleNamespace(rg_primary=10.0, rg_aggregate=200.0, df=1.8, z=1)
    I_single = intensity_unified(single, np.geomspace(1e-4, 1.0, 50))
    I_primary = intensity_unified(
        SimpleNamespace(rg_primary=10.0, rg_aggregate=float('nan'), df=1.8, z=1),
        np.geomspace(1e-4, 1.0, 50))
    np.testing.assert_allclose(I_single, I_primary, rtol=1e-12)
