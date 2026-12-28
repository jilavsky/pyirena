"""Particle geometry used by Modeling agrees with the G matrices it fits with.

Each test writes the expected geometry out independently (textbook volumes,
Guinier slope of the model's own form factor) rather than calling the helper
under test, so a drift between the G-matrix normalisation and the volume,
Rg or surface reported to the user shows up here.
"""

import math

import numpy as np
import pytest

from pyirena.core import distributions as D
from pyirena.core import modeling as M
from pyirena.core.form_factors import (
    FORM_FACTOR_PARAMS,
    bin_widths,
    build_g_matrix,
    form_factor_volume,
    particle_geometry,
)

# Non-default shape parameters, so a helper that silently used a default
# (or ignored a parameter) cannot pass.
PARAMS = {
    'sphere': {},
    'spheroid': {'aspect_ratio': 5.0},
    'cylinder_ar': {'aspect_ratio': 2.0},
    'cylinder_length': {'length': 50.0},
    'cs_sphere_by_core': {'sld_core': 20.0, 'sld_shell': 10.0, 'sld_solvent': 0.0,
                          't_shell': 30.0},
    'cs_sphere_by_shell': {'sld_core': 20.0, 'sld_shell': 10.0, 'sld_solvent': 0.0,
                           'r_core_fixed': 70.0},
    'cs_sphere_by_total': {'sld_core': 20.0, 'sld_shell': 10.0, 'sld_solvent': 0.0,
                           't_shell': 30.0},
    'css_sphere_by_core': {'sld_core': 10.0, 'sld_shell1': 1.0, 'sld_shell2': 5.0,
                           'sld_solvent': 9.46, 't_shell1': 50.0, 't_shell2': 50.0},
    'cs_spheroid_by_core': {'sld_core': 20.0, 'sld_shell': 10.0, 'sld_solvent': 0.0,
                            't_shell': 30.0, 'aspect_ratio': 3.0},
    'cs_spheroid_by_total': {'sld_core': 20.0, 'sld_shell': 10.0, 'sld_solvent': 0.0,
                             't_shell': 30.0, 'aspect_ratio': 0.5},
}


def sph(R):
    return 4.0 / 3.0 * math.pi * R ** 3


def _true_volume(shape, r, p):
    """Whole-particle volume, written out per shape [Å³]."""
    if shape == 'sphere':
        return sph(r)
    if shape == 'spheroid':
        return sph(r) * p['aspect_ratio']
    if shape == 'cylinder_ar':
        return math.pi * r ** 2 * (2.0 * p['aspect_ratio'] * r)
    if shape == 'cylinder_length':
        return math.pi * r ** 2 * p['length']
    if shape == 'cs_sphere_by_core':
        return sph(r + p['t_shell'])
    if shape == 'cs_sphere_by_shell':
        return sph(p['r_core_fixed'] + r)
    if shape == 'cs_sphere_by_total':
        return sph(r)
    if shape == 'css_sphere_by_core':
        return sph(r + p['t_shell1'] + p['t_shell2'])
    if shape == 'cs_spheroid_by_core':
        return sph(r + p['t_shell']) * p['aspect_ratio']
    if shape == 'cs_spheroid_by_total':
        return sph(r) * p['aspect_ratio']
    raise AssertionError(shape)


def _forward_amplitude(shape, r, p):
    """Σ Δρ·V at Q = 0 in 10⁻⁶ Å⁻²·Å³ (contrast-carrying shapes only)."""
    if shape == 'css_sphere_by_core':
        rc, rm = r, r + p['t_shell1']
        rt = rm + p['t_shell2']
        return ((p['sld_core'] - p['sld_shell1']) * sph(rc)
                + (p['sld_shell1'] - p['sld_shell2']) * sph(rm)
                + (p['sld_shell2'] - p['sld_solvent']) * sph(rt))
    AR = p.get('aspect_ratio', 1.0) if 'spheroid' in shape else 1.0
    if shape.endswith('by_core'):
        rc, rt = r, r + p['t_shell']
    elif shape.endswith('by_shell'):
        rc, rt = p['r_core_fixed'], p['r_core_fixed'] + r
    else:
        rc, rt = r - p['t_shell'], r
    return AR * ((p['sld_core'] - p['sld_shell']) * sph(rc)
                 + (p['sld_shell'] - p['sld_solvent']) * sph(rt))


def _guinier_rg(shape, r, p):
    """Rg from the low-Q slope of the shape's own G-matrix column."""
    q = np.array([1e-4, 2e-4])
    G = build_g_matrix(q=q, r_grid=np.array([r]), shape=shape, contrast=1.0, **p)[:, 0]
    return math.sqrt(-3.0 * math.log(G[1] / G[0]) / (q[1] ** 2 - q[0] ** 2))


def test_every_registered_shape_is_covered():
    assert set(PARAMS) == set(FORM_FACTOR_PARAMS)


@pytest.mark.parametrize('shape', sorted(PARAMS))
def test_volume_matches_g_matrix_normalisation(shape):
    """G(Q→0) is V·contrast·1e-4 for homogeneous shapes and (ΣΔρV)²/V·1e-4
    for core-shell shapes, with V the whole particle."""
    p = PARAMS[shape]
    r = 100.0
    V = _true_volume(shape, r, p)
    assert form_factor_volume(shape, np.array([r]), **p)[0] == pytest.approx(V, rel=1e-12)
    G0 = build_g_matrix(q=np.array([1e-7]), r_grid=np.array([r]), shape=shape,
                        contrast=1.0, **p)[0, 0]
    if shape in ('sphere', 'spheroid', 'cylinder_ar', 'cylinder_length'):
        expected = V * 1e-4
    else:
        expected = _forward_amplitude(shape, r, p) ** 2 / V * 1e-4
    assert G0 == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize('shape', sorted(PARAMS))
def test_number_distribution_times_volume_integrates_to_scale(shape):
    p = PARAMS[shape]
    pop = M.SizeDistPopulation(
        dist_type='lognormal',
        dist_params={'min_size': 0.0, 'mean_size': 80.0, 'sdeviation': 0.3},
        scale=0.01, form_factor=shape, ff_params=dict(p), use_number_dist=True)
    eng = M.ModelingEngine()
    rg = eng.build_radius_grid(pop)
    vd, nd = eng.build_distributions(pop, rg)
    V = np.array([_true_volume(shape, r, p) for r in rg]) * 1e-24   # cm³
    dr = bin_widths(rg)
    assert np.sum(nd * V * dr) == pytest.approx(0.01, rel=1e-9)
    # And the volume distribution has the analytic number-distribution shape.
    pdf = D.pdf('lognormal', rg, pop.dist_params)
    ref = pdf * V
    ref *= 0.01 / np.sum(ref * dr)
    np.testing.assert_allclose(vd, ref, rtol=1e-9)


@pytest.mark.parametrize('shape', sorted(PARAMS))
def test_single_particle_rg_matches_guinier_slope(shape):
    p = PARAMS[shape]
    r = 100.0
    rg2 = particle_geometry(shape, np.array([r]), **p)['rg2'][0]
    assert math.sqrt(rg2) == pytest.approx(_guinier_rg(shape, r, p), rel=2e-3)


@pytest.mark.parametrize('shape', ['sphere', 'spheroid', 'cylinder_ar',
                                   'cs_sphere_by_core', 'css_sphere_by_core',
                                   'cs_spheroid_by_core'])
def test_narrow_population_rg_matches_guinier_slope(shape):
    """Derived Rg of a narrow population equals the Guinier Rg of its own model."""
    p = PARAMS[shape]
    pop = M.SizeDistPopulation(
        dist_type='gauss', dist_params={'mean_size': 100.0, 'width': 0.5},
        scale=0.01, contrast=1.0, form_factor=shape, ff_params=dict(p))
    eng = M.ModelingEngine()
    rg = eng.build_radius_grid(pop)
    vd, nd = eng.build_distributions(pop, rg)
    derived = M.compute_derived(rg, vd, nd, pop)
    q = np.array([1e-4, 2e-4])
    I = eng.calculate_pop_intensity(pop, q, use_cache=False)[0]
    rg_guinier = math.sqrt(-3.0 * math.log(I[1] / I[0]) / (q[1] ** 2 - q[0] ** 2))
    assert derived['Rg'] == pytest.approx(rg_guinier, rel=2e-3)


def test_homogeneous_core_shell_is_a_sphere():
    """Core and shell of equal SLD: a homogeneous 120 Å sphere, Rg = √(3/5)·120."""
    p = {'sld_core': 10.0, 'sld_shell': 10.0, 'sld_solvent': 0.0, 't_shell': 20.0}
    rg2 = particle_geometry('cs_sphere_by_core', np.array([100.0]), **p)['rg2'][0]
    assert math.sqrt(rg2) == pytest.approx(math.sqrt(0.6) * 120.0, rel=1e-12)


def test_cylinder_specific_surface_counts_two_end_caps():
    r = 100.0
    sv_ar = particle_geometry('cylinder_ar', np.array([r]), aspect_ratio=2.0)['sv'][0]
    H = 400.0
    assert sv_ar == pytest.approx((2 * math.pi * r * H + 2 * math.pi * r ** 2)
                                  / (math.pi * r ** 2 * H), rel=1e-12)
    assert sv_ar == pytest.approx(0.025, rel=1e-12)
    sv_len = particle_geometry('cylinder_length', np.array([r]), length=50.0)['sv'][0]
    assert sv_len == pytest.approx(2.0 / r + 2.0 / 50.0, rel=1e-12)


def test_spheroid_specific_surface_is_not_the_sphere_value():
    # Prolate spheroid a = b = 100, c = 500: surface by the standard formula.
    a, c = 100.0, 500.0
    e = math.sqrt(1 - a ** 2 / c ** 2)
    S = 2 * math.pi * a ** 2 * (1 + c / (a * e) * math.asin(e))
    V = 4.0 / 3.0 * math.pi * a ** 2 * c
    sv = particle_geometry('spheroid', np.array([a]), aspect_ratio=5.0)['sv'][0]
    assert sv == pytest.approx(S / V, rel=1e-12)


def test_missing_shape_parameters_use_the_g_builder_defaults():
    """A config without t_shell must not get a 0 Å shell in the volume while
    the G matrix uses the 20 Å default."""
    r = np.array([100.0])
    V = form_factor_volume('cs_sphere_by_core', r)
    assert V[0] == pytest.approx(4.0 / 3.0 * math.pi * 120.0 ** 3)
    G0 = build_g_matrix(q=np.array([1e-7]), r_grid=r, shape='cs_sphere_by_core')[0, 0]
    F0 = (10.0 - 1.0) * 4 / 3 * math.pi * 100.0 ** 3 + (1.0 - 9.46) * V[0]
    assert G0 == pytest.approx(F0 ** 2 / V[0] * 1e-4, rel=1e-6)
