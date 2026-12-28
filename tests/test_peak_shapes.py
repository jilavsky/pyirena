"""Shared peak shapes (core/peak_shapes.py, 26-12-2026).

WAXS (FWHM convention) and Modeling (width = σ of the Gaussian, HWHM of the
Lorentzian — kept on purpose) call the same functions with their own widths.
"""

from __future__ import annotations

import numpy as np
import pytest

from pyirena.core import peak_shapes as ps


def test_unit_height_and_half_maxima():
    assert ps.gaussian(0.0, 0.3) == 1.0 and ps.lorentzian(0.0, 0.3) == 1.0
    fwhm = 0.2
    assert ps.gaussian(fwhm / 2, fwhm / ps.FWHM_PER_SIGMA) == pytest.approx(0.5)
    assert ps.lorentzian(fwhm / 2, fwhm / 2) == pytest.approx(0.5)


@pytest.mark.parametrize("fn, derivs", [(ps.gaussian, ps.gaussian_derivs),
                                        (ps.lorentzian, ps.lorentzian_derivs)])
def test_derivatives_match_finite_differences(fn, derivs):
    dq = np.linspace(-0.5, 0.5, 41)
    w, h = 0.07, 1e-7
    _, d_centre, d_width = derivs(dq, w)
    np.testing.assert_allclose(d_centre, (fn(dq - h, w) - fn(dq + h, w)) / (2 * h), atol=1e-6)
    np.testing.assert_allclose(d_width, (fn(dq, w + h) - fn(dq, w - h)) / (2 * h), atol=1e-5)


def test_waxs_and_modeling_use_their_own_widths():
    from pyirena.core.modeling import DiffractionPeakPopulation, _diffraction_peak_intensity
    from pyirena.core.waxs_peakfit import gauss_peak, pseudo_voigt_peak

    q = np.linspace(0.5, 1.5, 201)
    np.testing.assert_array_equal(gauss_peak(q, 2.0, 1.0, 0.1),
                                  2.0 * ps.gaussian(q - 1.0, 0.1 / ps.FWHM_PER_SIGMA))
    np.testing.assert_allclose(pseudo_voigt_peak(q, 2.0, 1.0, 0.1, 0.3),
                               2.0 * ps.pseudo_voigt(q - 1.0, 0.1 / ps.FWHM_PER_SIGMA, 0.05, 0.3))
    pop = DiffractionPeakPopulation(peak_type="pseudo_voigt", position=1.0, amplitude=2.0,
                                    width=0.05, eta_voigt=0.3)
    np.testing.assert_allclose(_diffraction_peak_intensity(q, pop),
                               2.0 * ps.pseudo_voigt(q - 1.0, 0.05, 0.05, 0.3))
