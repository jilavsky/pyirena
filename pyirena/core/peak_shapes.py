"""Unit-height peak shapes and their derivatives, shared by the peak models.

One definition of the Gaussian and the Lorentzian (decided 26-12-2026); each
tool keeps its own parameterisation and calls these with explicit widths:

* WAXS Peak Fit (and the Carbon model, which uses WAXS's peaks): one FWHM,
  σ = FWHM / :data:`FWHM_PER_SIGMA` and HWHM = FWHM / 2;
* Modeling diffraction peaks: one ``width`` used as σ of the Gaussian and as
  HWHM of the Lorentzian (its pseudo-Voigt therefore mixes two widths — a
  convention decided to be kept, see ``modeling._diffraction_peak_intensity``).

``dq`` is ``q - centre``. Derivatives are with respect to the centre and the
width given; callers chain to their own parameters.
"""

from __future__ import annotations

import numpy as np

#: FWHM of a Gaussian in units of its σ: 2·√(2·ln 2) ≈ 2.3548.
FWHM_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))


def gaussian(dq, sigma: float):
    """exp(−½ (dq/σ)²): height 1 at dq = 0."""
    return np.exp(-0.5 * (dq / sigma) ** 2)


def lorentzian(dq, hwhm: float):
    """γ² / (dq² + γ²) with γ = HWHM: height 1 at dq = 0."""
    return hwhm ** 2 / (dq ** 2 + hwhm ** 2)


def pseudo_voigt(dq, sigma: float, hwhm: float, eta: float):
    """η·Lorentzian(HWHM) + (1 − η)·Gaussian(σ), η clipped to [0, 1]."""
    eta = float(np.clip(eta, 0.0, 1.0))
    return eta * lorentzian(dq, hwhm) + (1.0 - eta) * gaussian(dq, sigma)


def gaussian_derivs(dq, sigma: float):
    """``(g, ∂g/∂centre, ∂g/∂σ)`` of :func:`gaussian`."""
    g = gaussian(dq, sigma)
    return g, g * dq / sigma ** 2, g * dq ** 2 / sigma ** 3


def lorentzian_derivs(dq, hwhm: float):
    """``(l, ∂l/∂centre, ∂l/∂HWHM)`` of :func:`lorentzian`."""
    den = dq ** 2 + hwhm ** 2
    lor = hwhm ** 2 / den
    return lor, hwhm ** 2 * 2.0 * dq / den ** 2, 2.0 * hwhm * dq ** 2 / den ** 2
