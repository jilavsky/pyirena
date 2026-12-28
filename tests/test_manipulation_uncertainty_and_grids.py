"""Division keeps its uncertainty at zero; averaging keeps matched samples.

Before: dividing a zero numerator with σA = 0.05·B reported σ = 0 (the
relative formula zeroes the numerator term at A = 0). Averaging two
identical curves with Q = [1, 2, 4], I = [1, −1, 1] returned [1, 0, 1]: the
reference kept −1 while log interpolation of the other copy bridged it.
"""
from __future__ import annotations

import numpy as np
import pytest

from pyirena.core.data_manipulation import DataManipulation as DM
from pyirena.core.data_manipulation import DivideConfig, SubtractConfig

Q3 = np.array([1.0, 2.0, 4.0])


def test_division_by_nonzero_keeps_numerator_error_at_zero():
    B = np.array([2.0, 4.0, 8.0])
    r = DM.divide(Q3, np.zeros(3), 0.05 * B, None, Q3, B, np.zeros(3), DivideConfig())
    np.testing.assert_allclose(r.I, 0.0)
    np.testing.assert_allclose(r.dI, 0.05)


def test_division_matches_independent_error_formula():
    rng = np.random.default_rng(3)
    A = rng.uniform(-2, 5, 3)
    B = rng.uniform(1, 3, 3)
    sA, sB = 0.1 * np.abs(A) + 0.01, 0.05 * B
    r = DM.divide(Q3, A, sA, None, Q3, B, sB, DivideConfig())
    np.testing.assert_allclose(r.dI, np.hypot(sA / B, A * sB / B ** 2), rtol=1e-12)


def test_average_of_identical_curves_is_that_curve():
    I = np.array([1.0, -1.0, 1.0])
    r = DM.average([(Q3, I, 0.1 * np.ones(3), None)] * 2)
    np.testing.assert_allclose(r.q, Q3)
    np.testing.assert_allclose(r.I, I)


@pytest.mark.parametrize("ref", [0, 1])
def test_average_order_of_reference_does_not_matter_on_one_grid(ref):
    I1 = np.array([1.0, -1.0, 1.0])
    I2 = np.array([3.0, 1.0, 3.0])
    r = DM.average([(Q3, I1, 0.1 * np.ones(3), None),
                    (Q3, I2, 0.1 * np.ones(3), None)], reference_index=ref)
    np.testing.assert_allclose(r.I, [2.0, 0.0, 2.0])


def test_no_value_is_invented_across_a_negative_point():
    q_known = np.array([1.0, 2.0, 3.0, 4.0])
    I_known = np.array([1.0, -0.5, 1.0, 1.0])
    out = DM._interp_loglog(np.array([1.5, 2.5, 3.5]), q_known, I_known)
    assert np.isnan(out[0]) and np.isnan(out[1])
    assert out[2] == pytest.approx(1.0)


def test_subtract_on_shared_grid_subtracts_negative_buffer_points():
    sample = np.array([5.0, 3.0, 2.0])
    buf = np.array([1.0, -1.0, 1.0])
    r = DM.subtract(Q3, sample, 0.1 * np.ones(3), None,
                    Q3, buf, 0.1 * np.ones(3), SubtractConfig())
    np.testing.assert_allclose(r.I, sample - buf)


def test_positive_data_interpolate_as_before():
    q_known = np.geomspace(1e-3, 0.3, 50)
    I_known = 2.0 * q_known ** -3
    q_t = np.geomspace(1.5e-3, 0.25, 37)
    np.testing.assert_allclose(DM._interp_loglog(q_t, q_known, I_known),
                               2.0 * q_t ** -3, rtol=1e-10)
