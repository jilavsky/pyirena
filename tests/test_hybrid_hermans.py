"""Simple Fits "Hybrid Hermans" against the published model.

Camara, Rishi, Beaucage & Sukumaran, Polymer 237 (2021) 124281, eq. (3),
which Irena's ``IR3S_HybridHermans`` implements (with its level-2 cut-off of
the level-3 power law switched on).  ``_igor`` below is a line-by-line scalar
port of that Igor function.
"""

import cmath
import math

import numpy as np
import pytest

from pyirena.core.simple_fits import MODEL_REGISTRY, _hermans, _hybrid_hermans


def _igor(q, B, amoth, amosig, cryth, crysig, G2, Rg2, G3, Rg3, B3, P3):
    """IR3S_HybridHermans (IR3_SystemSpecificModels.ipf), cutoff == 1."""
    qstar2 = q / math.erf(1.06 * q * abs(Rg2) / math.sqrt(6)) ** 3
    qstar3 = q / math.erf(1.06 * q * abs(Rg3) / math.sqrt(6)) ** 3
    if P3 > 3:
        qstar3 = q / math.erf(q * abs(Rg3) / math.sqrt(6)) ** 3
    s = qstar2 / (2 * math.pi)
    H1 = cmath.exp(2 * math.pi * 1j * amoth * s - 2 * math.pi ** 2 * amosig ** 2 * s ** 2)
    H2 = cmath.exp(2 * math.pi * 1j * cryth * s - 2 * math.pi ** 2 * crysig ** 2 * s ** 2)
    Bs = abs(B) / (2 * math.pi) ** 4
    v = (Bs / s ** 4) * ((1 - H1) * (1 - H2) / (1 - H1 * H2)).real
    v += G2 * math.exp(-Rg2 ** 2 * q ** 2 / 3)
    v += (G3 * math.exp(-Rg3 ** 2 * q ** 2 / 3)
          + B3 * math.exp(-Rg2 ** 2 * q ** 2 / 3) * qstar3 ** (-abs(P3)))
    return v


Q = np.logspace(-4, 0, 200)


@pytest.mark.parametrize("P3", [1.5, 2.5, 3.0, 3.5, 4.0])
def test_matches_irena_function(P3):
    rng = np.random.default_rng(int(P3 * 10))
    for _ in range(20):
        p = (10 ** rng.uniform(-6, -2), rng.uniform(10, 200), rng.uniform(1, 100),
             rng.uniform(20, 400), rng.uniform(1, 150), 10 ** rng.uniform(-2, 3),
             rng.uniform(30, 1000), 10 ** rng.uniform(-2, 5), rng.uniform(100, 1e4),
             10 ** rng.uniform(-8, -2), P3)
        ref = np.array([_igor(q, *p) for q in Q])
        np.testing.assert_allclose(_hybrid_hermans(Q, *p), ref, rtol=1e-10)


def test_level3_K_switches_above_P3_3():
    """K = 1.06 up to P3 = 3, 1 above (Unified rule, eq. 2 and 9)."""
    base = (1e-4, 53, 47, 142.9, 65, 0.0, 120.0, 0.0, 2000.0, 1e-4)
    no_hermans = (0.0,) + base[1:]
    q = np.array([1e-3])
    for P3, K in ((3.0, 1.06), (3.0001, 1.0)):
        got = _hybrid_hermans(q, *no_hermans, P3)
        q3 = q / math.erf(K * q[0] * 2000.0 / math.sqrt(6)) ** 3
        want = 1e-4 * q3 ** (-P3) * math.exp(-q[0] ** 2 * 120.0 ** 2 / 3)
        np.testing.assert_allclose(got, want, rtol=1e-12)


def test_low_q_limit_is_G2_plus_G3():
    """Q2*, Q3* -> infinity as Q -> 0: the Hermans term and the level-3
    power law vanish, leaving the two Guinier plateaus (finite at Q = 0)."""
    p = (1e-4, 47, 23, 146, 65, 20.0, 120.0, 5.0, 2000.0, 1e-4, 2.5)
    I = _hybrid_hermans(np.array([0.0, 1e-7]), *p)
    assert np.all(np.isfinite(I))
    np.testing.assert_allclose(I, 25.0, rtol=1e-6)


def test_hermans_term_is_eq1_at_q2star():
    """With G2 = G3 = B3 = 0, eq. (3) is eq. (1) evaluated at Q2*."""
    herm = (1e-4, 47, 23, 146, 65)
    Rg2 = 120.0
    q2s = Q / np.array([math.erf(1.06 * q * Rg2 / math.sqrt(6)) for q in Q]) ** 3
    got = _hybrid_hermans(Q, *herm, 0.0, Rg2, 0.0, 1000.0, 0.0, 2.0)
    np.testing.assert_allclose(got, _hermans(q2s, *herm), rtol=1e-12)


def test_defaults_are_irena_defaults():
    p = {name: v for name, v, _, _ in MODEL_REGISTRY["Hybrid Hermans"]["params"]}
    assert (p["G2"], p["Rg2"]) == (20.0, 120.0)
