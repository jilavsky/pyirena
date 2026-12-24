"""Tests for Unified Fit limit walking (fit_with_limit_walking).

The Unified panel keeps per-parameter fit limits centred on the current value
(B: value×0.2 … ×5, etc. — `panel_auto_limits`). When the optimum lies far
outside that window — e.g. changing P by ~1 moves the matching B by orders of
magnitude — a single bounded fit ends with B pinned at a limit and users had
to press Fit repeatedly. `fit_with_limit_walking` automates that loop.

Reproduces the user report on temp/Example2.h5 (P changed 3.8 → 3 and B set
to 1.41e-4: three Fit presses were needed to reach B ≈ 1.4e-6, P ≈ 3.86).
"""

import numpy as np
import pytest

from pyirena.core.unified import UnifiedFitModel, panel_auto_limits


def _power_law_model(B_start, P_start, *, panel_limits=True):
    m = UnifiedFitModel(1)
    L = m.levels[0]
    L.G = 0.0
    L.fit_G = False
    L.Rg = 1e10
    L.fit_Rg = False
    L.B = B_start
    L.fit_B = True
    L.P = P_start
    L.fit_P = True
    L.fit_ETA = False
    L.fit_PACK = False
    if panel_limits:
        L.B_limits = panel_auto_limits('B', B_start)
        L.P_limits = panel_auto_limits('P', P_start)
    m.background = 0.2
    m.fit_background = True
    return m


def _synthetic_data(B_true=1.4e-6, P_true=3.86, background=0.24):
    q = np.logspace(-4, -0.7, 120)
    I = B_true * q ** (-P_true) + background
    dI = 0.01 * I
    return q, I, dI


# ── panel_auto_limits policy ─────────────────────────────────────────────────

def test_panel_auto_limits_policy():
    assert panel_auto_limits('B', 1.41e-4) == (1.41e-4 * 0.2, 1.41e-4 * 5)
    assert panel_auto_limits('P', 3.0) == (1.5, 4.5)
    assert panel_auto_limits('P', 4.0) == (2.0, 5.0)      # hi clamped to 5
    lo, hi = panel_auto_limits('Rg', 0.3)
    assert lo == 0.1                                       # lo clamped to 0.1
    lo, hi = panel_auto_limits('PACK', 5.0)
    assert hi == 12.0                                      # hi clamped to 12


# ── pinned detection ─────────────────────────────────────────────────────────

def test_pinned_fitted_parameters_detects_bounds():
    m = _power_law_model(1e-4, 3.0)
    L = m.levels[0]
    L.B = L.B_limits[0]                      # sitting exactly at the low limit
    assert (0, 'B') in m.pinned_fitted_parameters()
    L.B = 5e-5                               # interior again
    assert m.pinned_fitted_parameters() == []


def test_pinned_ignores_fixed_parameters():
    m = _power_law_model(1e-4, 3.0)
    L = m.levels[0]
    L.fit_B = False
    L.B = L.B_limits[0]
    assert m.pinned_fitted_parameters() == []


# ── The walking fit itself ───────────────────────────────────────────────────

def test_plain_fit_ends_pinned_when_optimum_is_outside_window():
    q, I, dI = _synthetic_data()
    m = _power_law_model(1.41e-4, 3.0)       # true B is 100× below the window
    m.fit(q, I, dI)
    assert (0, 'B') in m.pinned_fitted_parameters()


def test_walking_fit_reaches_distant_optimum_in_one_call():
    B_true, P_true, bkg_true = 1.4e-6, 3.86, 0.24
    q, I, dI = _synthetic_data(B_true, P_true, bkg_true)
    m = _power_law_model(1.41e-4, 3.0)
    m.fit_with_limit_walking(q, I, dI)
    L = m.levels[0]
    assert m.pinned_fitted_parameters() == []
    assert abs(L.P - P_true) < 0.05
    assert abs(L.B - B_true) / B_true < 0.25
    assert abs(m.background - bkg_true) < 0.05


def test_walking_fit_no_op_when_nothing_pinned():
    """A well-posed start must behave exactly like a plain fit."""
    B_true, P_true = 1.4e-6, 3.86
    q, I, dI = _synthetic_data(B_true, P_true)
    m = _power_law_model(1.5e-6, 3.8)        # optimum inside the window
    m.fit_with_limit_walking(q, I, dI)
    L = m.levels[0]
    assert abs(L.P - P_true) < 0.05
    assert abs(L.B - B_true) / B_true < 0.25


# ── Values outside the sensible range (year-end review 2026) ─────────────────

def test_panel_auto_limits_always_contain_the_value():
    """A value outside the clamp range gets a window that contains it and
    reaches back into the range; low < high always."""
    for name, v in (('P', 0.9), ('P', 0.5), ('P', 1e-17), ('P', 5.4),
                    ('PACK', 14.0), ('Rg', 0.05), ('ETA', 0.02)):
        lo, hi = panel_auto_limits(name, v)
        assert lo < hi, (name, v)
        assert lo <= v <= hi, (name, v)
    assert panel_auto_limits('P', 0.9) == pytest.approx((0.45, 1.35))
    assert panel_auto_limits('P', 1e-17)[1] == 1.0      # reaches back to P = 1
    assert panel_auto_limits('P', 5.4)[0] == pytest.approx(2.7)
    assert panel_auto_limits('PACK', 14.0)[0] == pytest.approx(2.8)


def _one_level_with_p(P_true, P_start, B_factor):
    q = np.geomspace(1e-3, 0.3, 150)
    t = UnifiedFitModel(1)
    lt = t.levels[0]
    lt.Rg, lt.G, lt.P = 300.0, 1e3, P_true
    lt.B = 1e3 * np.exp(-P_true / 2) * (1.5 * P_true) ** (P_true / 2) / 300 ** P_true
    t.background = 1e-3
    I = t.calculate_intensity(q)
    m = UnifiedFitModel(1)
    L = m.levels[0]
    L.Rg, L.G, L.P, L.fit_P = 300.0, 1e3, P_start, True
    L.B = lt.B * B_factor
    for n in ('Rg', 'G', 'B'):
        setattr(L, n + '_limits', panel_auto_limits(n, getattr(L, n)))
    m.background = 1e-3
    return m, q, I, 0.02 * I, lt


def test_walking_recovers_p_below_one_from_a_poor_start():
    """P = 0.9 with B started 40x too high used to build inverted P limits
    during the walk and raise from SciPy."""
    m, q, I, dI, true_level = _one_level_with_p(0.9, 1.3, 40.0)
    res = m.fit_with_limit_walking(q, I, dI)
    assert res['success']
    assert abs(m.levels[0].P - 0.9) < 0.01
    assert abs(m.levels[0].B / true_level.B - 1) < 0.02


def test_start_value_outside_limits_is_clipped_not_rejected(caplog):
    m = _power_law_model(1e-3, 3.86)
    q, I, dI = _synthetic_data()
    m.levels[0].B_limits = (1e-7, 5e-4)            # start 1e-3 lies above
    with caplog.at_level('INFO', logger='pyirena.core.unified'):
        res = m.fit(q, I, dI)
    assert res['success']
    assert 'outside its limits' in caplog.text
    assert 1e-7 <= m.levels[0].B <= 5e-4


def test_inverted_limits_raise_a_clear_error():
    m = _power_law_model(1.4e-6, 3.86)
    q, I, dI = _synthetic_data()
    m.levels[0].P_limits = (4.0, 3.0)
    with pytest.raises(ValueError, match='Level 1 P'):
        m.fit(q, I, dI)


def test_walking_leaves_derived_b_limits_alone():
    """Under link_B, B is computed from G, Rg and P; walking must not rewrite
    its limits or count it as pinned."""
    m = UnifiedFitModel(1)
    L = m.levels[0]
    L.Rg, L.G, L.P, L.link_B, L.fit_B = 50.0, 100.0, 4.0, True, True
    L.B_limits = (1.0, 2.0)            # deliberately far from the derived B
    q = np.geomspace(1e-3, 0.3, 100)
    I = m.calculate_intensity(q)
    m.calculate_intensity(q)           # sets the derived B
    assert (0, 'B') not in m.pinned_fitted_parameters()
    m.fit_with_limit_walking(q, I, 0.02 * I)
    assert L.B_limits == (1.0, 2.0)


def test_unified_mc_keeps_negative_perturbed_points(monkeypatch):
    """Monte Carlo refits see I + σ·N(0,1) unclipped, like the main fit,
    which keeps measured I <= 0."""
    m = _power_law_model(1.4e-6, 3.86, panel_limits=False)
    q, I, dI = _synthetic_data(background=0.0)
    dI = dI + 0.5 * I.min()            # weak high-Q points can go negative
    seen = []
    real_fit = UnifiedFitModel.fit

    def spy(self, q_, I_, err_=None, **kw):
        seen.append(float(np.min(I_)))
        return real_fit(self, q_, I_, err_, **kw)

    m.fit(q, I, dI)
    monkeypatch.setattr(UnifiedFitModel, 'fit', spy)
    out = m.calculate_uncertainty_mc(q, I, 50 * dI, n_runs=4, seed=3)
    assert out['n_ok'] >= 2
    assert min(seen) < 0
