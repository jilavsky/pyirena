"""
Simple Fits model library for SAS data.

Provides single-model fits ported from the Irena Igor Pro package
(IR3_SimpleFits.ipf and IR3_SystemSpecificModels.ipf).

Models
------
From SimpleFits:
  * Guinier          — I0·exp(−Q²Rg²/3)
  * Guinier Rod      — I0·exp(−Q²Rc²/2)/Q
  * Guinier Sheet    — I0·exp(−Q²Rg²)/Q²
  * Porod            — Kp·Q⁻⁴ + Background
  * Power Law        — Prefactor·Q⁻Exponent + Background
  * Sphere           — Scale·|FF(QR)|²
  * Spheroid         — orientationally-averaged sphere FF with aspect ratio
  * Debye Polymer Chain — Scale·2(exp(−x)−1+x)/x² where x=Q²Rg²

From SystemSpecificModels:
  * Debye-Bueche         — Prefactor·Eta²·ξ³/(1+Q²ξ²)²
  * Teubner-Strey        — I0/(1+C1·Q²+C2·Q⁴), fitted as I0, CorrLength ξ,
                           RepeatDist d
  * Benedetti-Ciccariello — coated-interface Porod law
  * Hermans               — lamellar structure (complex exponential form)
  * Hybrid Hermans        — Hermans at Q2* + Unified levels 2 and 3
                            (Camara et al. 2021, eq. 3)
  * Unified Born Green    — two-level Unified with structure factor

Calculation (no least-squares) methods:
  * Invariant            — Porod invariant Q* = ∫q²I(q)dq and volume fraction
                           (registry entries with ``'calculation': True``)

Usage example
-------------
>>> from pyirena.core.simple_fits import SimpleFitModel
>>> import numpy as np
>>> model = SimpleFitModel()
>>> model.model = 'Guinier'
>>> model.params['I0'] = 10.0
>>> model.params['Rg'] = 80.0
>>> result = model.fit(q, intensity, error)
>>> print(result['chi2'], result['params'])
"""

from __future__ import annotations

import logging
from typing import Optional

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import curve_fit
from scipy.special import erf

from pyirena.core.unified import unified_K

log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Gauss-Legendre quadrature nodes on [0, 1] — used for spheroid orientation
# averaging (precomputed at module load, shared across all calls).
# ---------------------------------------------------------------------------
_GL_N = 50
_GL_X_11, _GL_W_11 = leggauss(_GL_N)        # nodes on [-1, 1]
_GL_X = (_GL_X_11 + 1.0) / 2.0              # remapped to [0, 1]
_GL_W = _GL_W_11 / 2.0                      # scaled weights

# ---------------------------------------------------------------------------
# UBG angular quadrature (matches Igor 20-point Riemann sum)
# ---------------------------------------------------------------------------
_UBG_N_ANGLES = 20
_UBG_ANGLES = np.arange(_UBG_N_ANGLES) * (np.pi / (2 * _UBG_N_ANGLES))
_UBG_COS_A = np.cos(_UBG_ANGLES)            # shape (20,)

# ---------------------------------------------------------------------------
# Complex background parameter spec
# ---------------------------------------------------------------------------
# (name, default, lower_bound, upper_bound)
_BG_PARAMS: list[tuple] = [
    ('BG_B',    0.0,  0.0,  None),   # power-law prefactor (was BG_G; symbol B, matches Unified Fit)
    ('BG_P',    4.0,  0.1,  10.0),   # power-law exponent P
    ('BG_flat', 0.0,  None, None),   # flat background
]


# ===========================================================================
# Private model formula functions
# ===========================================================================

def _guinier(q: np.ndarray, I0: float, Rg: float) -> np.ndarray:
    """I(Q) = I0·exp(−Q²·Rg²/3)"""
    return I0 * np.exp(-q**2 * Rg**2 / 3.0)


def _guinier_rod(q: np.ndarray, I0: float, Rc: float) -> np.ndarray:
    """I(Q) = I0·exp(−Q²·Rc²/2) / Q"""
    with np.errstate(divide='ignore', invalid='ignore'):
        val = I0 * np.exp(-q**2 * Rc**2 / 2.0) / q
    return np.where(q > 0, val, 0.0)


def _guinier_sheet(q: np.ndarray, I0: float, Rg: float) -> np.ndarray:
    """I(Q) = I0·exp(−Q²·Rg²) / Q²"""
    with np.errstate(divide='ignore', invalid='ignore'):
        val = I0 * np.exp(-q**2 * Rg**2) / q**2
    return np.where(q > 0, val, 0.0)


def _porod(q: np.ndarray, Kp: float, Background: float) -> np.ndarray:
    """I(Q) = Kp·Q⁻⁴ + Background"""
    with np.errstate(divide='ignore', invalid='ignore'):
        val = Kp / q**4
    return np.where(q > 0, val, 0.0) + Background


def _power_law(q: np.ndarray, Prefactor: float, Exponent: float,
               Background: float) -> np.ndarray:
    """I(Q) = Prefactor·Q⁻Exponent + Background"""
    with np.errstate(divide='ignore', invalid='ignore'):
        val = Prefactor * q**(-Exponent)
    return np.where(q > 0, val, 0.0) + Background


def _debye_polymer_chain(q: np.ndarray, Scale: float, Rg: float) -> np.ndarray:
    """I(Q) = Scale·2(exp(−x)−1+x)/x²  where x = Q²·Rg²

    Debye form factor for an ideal Gaussian polymer chain (Debye 1947).
    P(q)→1 as q→0; asymptotically ∝ q⁻² at high q (fractal dimension 2).
    """
    x = q**2 * Rg**2
    with np.errstate(divide='ignore', invalid='ignore'):
        val = np.where(
            x < 1e-6,
            1.0 - x / 3.0,          # Taylor expansion avoids 0/0
            2.0 * (np.exp(-x) - 1.0 + x) / x**2,
        )
    return Scale * val


def _sphere_ff_sq(u: np.ndarray) -> np.ndarray:
    """Sphere form factor squared: [3(sin u − u cos u)/u³]²"""
    with np.errstate(divide='ignore', invalid='ignore'):
        ff = np.where(
            np.abs(u) < 1e-6,
            1.0,
            3.0 * (np.sin(u) - u * np.cos(u)) / u**3,
        )
    return ff**2


def _sphere(q: np.ndarray, Scale: float, R: float) -> np.ndarray:
    """I(Q) = Scale·|FF(QR)|²"""
    return Scale * _sphere_ff_sq(q * R)


def _spheroid(q: np.ndarray, Scale: float, R: float, Beta: float) -> np.ndarray:
    """Orientationally-averaged spheroid form factor.

    Uses Gauss-Legendre quadrature over cos(θ) from 0 to 1.
    The semi-axes are (R, R, Beta·R); Beta=1 gives a sphere.
    """
    # x = cos(θ), r(x) = R·sqrt(1 + (Beta²−1)·x²)
    x = _GL_X                                     # shape (N,)
    w = _GL_W
    r = R * np.sqrt(1.0 + (Beta**2 - 1.0) * x**2)  # (N,)

    # ff_sq[i, j] = sphere FF² at q[i] * r[j]
    u = q[:, None] * r[None, :]                   # (n_q, N)
    ff_sq = _sphere_ff_sq(u)                       # (n_q, N)
    avg = np.einsum('ij,j->i', ff_sq, w)          # weighted sum over j

    return Scale * avg


def _debye_bueche(q: np.ndarray, Prefactor: float, Eta: float,
                  CorrLength: float) -> np.ndarray:
    """I(Q) = Prefactor·Eta²·ξ³/(1+Q²ξ²)²

    The Prefactor absorbs the wavelength-dependent constant from the
    original Debye-Bueche formula: 32π³·λ⁻⁴ (Igor-compatible form).
    """
    return Prefactor * Eta**2 * CorrLength**3 / (1.0 + q**2 * CorrLength**2)**2


def teubner_strey(q: np.ndarray, Prefactor: float, A: float,
                    C1: float, C2: float) -> np.ndarray:
    """Teubner-Strey in coefficient form, I(Q) = Prefactor/(A + C1·Q² + C2·Q⁴).

    The form Igor Irena fits. Only three combinations of the four numbers
    are determined by data; the Simple Fits model fits the physical ones
    instead (:func:`teubner_strey_physical`). Kept for the Carbon model.
    """
    denom = A + C1 * q**2 + C2 * q**4
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(denom != 0.0, Prefactor / denom, 0.0)


# ---------------------------------------------------------------------------
# Teubner-Strey in physical parameters (decided 26-12-2026)
#
# Teubner & Strey, J. Chem. Phys. 87 (1987) 3195, doi:10.1063/1.453006:
#     I(Q) = Prefactor / (A + C1·Q² + C2·Q⁴)
#     1/ξ² = ½·√(A/C2) + C1/(4·C2)        (correlation length ξ)
#     k²   = ½·√(A/C2) − C1/(4·C2),  d = 2π/k   (repeat distance d)
# Multiplying Prefactor, A, C1 and C2 by one factor leaves I(Q) unchanged, so
# a fit of the four coefficients has a free direction (Igor Irena's form).
# Only I(0) = Prefactor/A, ξ and d are determined.  Solving the two lines
# above with A = 1 (u = 1/ξ², v = k²):
#     C2 = 1/(u + v)²,   C1 = 2·(u − v)·C2
# so I(Q) = I0 / (1 + C1·Q² + C2·Q⁴).  Any ξ > 0, d > 0 gives a physically
# valid curve: the amphiphilicity factor f_a = C1/√(4·A·C2) = (u − v)/(u + v)
# stays inside (−1, 1) (Schubert et al., J. Chem. Phys. 101 (1994) 5343,
# doi:10.1063/1.467387),
# where the coefficient form could wander outside it.
# ---------------------------------------------------------------------------

def teubner_strey_coefficients(CorrLength: float,
                               RepeatDist: float) -> tuple[float, float]:
    """(C1, C2) of the Teubner-Strey denominator normalised to A = 1.

    Args:
        CorrLength: correlation length ξ [Å].
        RepeatDist: repeat distance d [Å].

    Returns:
        ``(C1, C2)`` in Å² and Å⁴, for I = I0/(1 + C1·Q² + C2·Q⁴).
    """
    u = 1.0 / float(CorrLength) ** 2
    v = (2.0 * np.pi / float(RepeatDist)) ** 2
    C2 = 1.0 / (u + v) ** 2
    return 2.0 * (u - v) * C2, C2


def teubner_strey_physical_from_coefficients(
        Prefactor: float, A: float, C1: float, C2: float) -> Optional[dict]:
    """I0, CorrLength and RepeatDist of a coefficient-form Teubner-Strey curve.

    Returns ``None`` when the coefficients describe no Teubner-Strey
    structure (A ≤ 0, C2 ≤ 0, or 4·A·C2 ≤ C1², i.e. |f_a| ≥ 1), where ξ or d
    would be imaginary.
    """
    Prefactor, A, C1, C2 = (float(x) for x in (Prefactor, A, C1, C2))
    if not (A > 0.0 and C2 > 0.0 and 4.0 * A * C2 > C1 * C1):
        return None
    root = 0.5 * np.sqrt(A / C2)
    u = root + C1 / (4.0 * C2)
    v = root - C1 / (4.0 * C2)
    return {'I0': Prefactor / A,
            'CorrLength': float(1.0 / np.sqrt(u)),
            'RepeatDist': float(2.0 * np.pi / np.sqrt(v))}


def teubner_strey_derived(CorrLength: float, RepeatDist: float) -> dict:
    """Derived Teubner-Strey quantities, for comparison with the coefficient form.

    Returns ``AmphiphilicityFactor`` f_a = C1/√(4·A·C2) = (1 − k²ξ²)/(1 + k²ξ²),
    k = 2π/d, always inside (−1, 1): −1 is the lamellar limit, I(Q) has a
    peak only for f_a < 0 (k·ξ > 1), and +1 is the disorder line; and the
    coefficients ``C1_norm`` = C1/A [Å²] and ``C2_norm`` = C2/A [Å⁴].
    """
    xi, d = abs(float(CorrLength)), abs(float(RepeatDist))
    if not (xi > 0.0 and d > 0.0):
        return {}
    C1, C2 = teubner_strey_coefficients(xi, d)
    return {'AmphiphilicityFactor': float(C1 / (2.0 * np.sqrt(C2))),
            'C1_norm': float(C1), 'C2_norm': float(C2)}


def teubner_strey_physical(q: np.ndarray, I0: float, CorrLength: float,
                           RepeatDist: float) -> np.ndarray:
    """Teubner-Strey, I(Q) = I0/(1 + C1·Q² + C2·Q⁴), from I0, ξ and d.

    Args:
        q:          Q [Å⁻¹].
        I0:         intensity at Q = 0 [cm⁻¹].
        CorrLength: correlation length ξ [Å].
        RepeatDist: repeat distance (domain period) d [Å].

    Reference:
        M. Teubner, R. Strey, "Origin of the scattering peak in
        microemulsions", J. Chem. Phys. 87 (1987) 3195,
        https://doi.org/10.1063/1.453006.
    """
    C1, C2 = teubner_strey_coefficients(abs(CorrLength), abs(RepeatDist))
    return I0 / (1.0 + C1 * q**2 + C2 * q**4)



_teubner_strey = teubner_strey   # old private name (Carbon used to import it)

def _benedetti_ciccariello(q: np.ndarray, SolidSLD: float, VoidSLD: float,
                            LayerSLD: float, Sp: float, t: float) -> np.ndarray:
    """Benedetti-Ciccariello model for coated interfaces.

    Parameters
    ----------
    SolidSLD, VoidSLD, LayerSLD : float
        Scattering length densities [10¹⁰ cm⁻²].
    Sp : float
        Porod's specific surface area [cm⁻¹].
    t : float
        Coating layer thickness [Å].
    """
    # Contrast (convert SLD from 10^10 cm^-2 → cm^-2)
    n12 = (SolidSLD - VoidSLD) * 1e10
    denom = SolidSLD - VoidSLD
    if abs(denom) < 1e-30:
        NuValue = 0.0
    else:
        NuValue = (SolidSLD - 2.0 * LayerSLD + VoidSLD) / denom
    Alpha = (1.0 + NuValue**2) / 2.0
    Rnu = (1.0 - NuValue**2) / (1.0 + NuValue**2)
    # Q in Å⁻¹; Q^4 in Å⁻⁴; factor 1e32 converts to cm⁻⁴ for unit consistency
    with np.errstate(divide='ignore', invalid='ignore'):
        prefact = 2.0 * np.pi * n12**2 * Alpha * Sp / (q**4 * 1e32)
    return np.where(q > 0, prefact * (1.0 + Rnu * np.cos(q * t)), 0.0)


def _hermans_core(q: np.ndarray, B: float, d1: float, sigma1: float,
                  d2: float, sigma2: float) -> np.ndarray:
    """Hermans lamellar model (complex-plane form).

    I(Q) = B/(2π)⁴·s⁴ · Re[(1−H1)(1−H2)/(1−H1·H2)]
    where s = Q/(2π) and H_k = exp(2πi·d_k·s − 2π²σ_k²s²).  In Q this is
    eq. (1) of the reference, I = (B/Q⁴)·Re[(1−H_L)(1−H_a)/(1−H_L·H_a)] with
    H = exp(i·t·Q − σ²Q²/2); written in s as in Irena's ``IR3S_Hermans``.

    References:
        J. J. Hermans, Recl. Trav. Chim. Pays-Bas 63 (1944) 211–218,
        https://doi.org/10.1002/recl.19440631102.
        R. Hosemann, Z. Phys. 127 (1950) 16–40,
        https://doi.org/10.1007/BF01338981.
        M. Camara, K. Rishi, G. Beaucage, S. K. Sukumaran, "A scattering
        function for correlated lamellae", Polymer 237 (2021) 124281,
        https://doi.org/10.1016/j.polymer.2021.124281, eq. (1).
    """
    s = q / (2.0 * np.pi)
    H1 = np.exp(2j * np.pi * d1 * s - 2.0 * np.pi**2 * sigma1**2 * s**2)
    H2 = np.exp(2j * np.pi * d2 * s - 2.0 * np.pi**2 * sigma2**2 * s**2)
    Bs = B / (2.0 * np.pi)**4
    denom = 1.0 - H1 * H2
    # Guard against near-zero denominator
    denom = np.where(np.abs(denom) < 1e-30, 1e-30 + 0j, denom)
    with np.errstate(divide='ignore', invalid='ignore'):
        result = (Bs / s**4) * np.real((1.0 - H1) * (1.0 - H2) / denom)
    return np.maximum(result, 0.0)


def _hermans(q: np.ndarray, B: float, AmorphThick: float, AmorphSigma: float,
             LamThick: float, LamSigma: float) -> np.ndarray:
    """Hermans model.  See _hermans_core for formula."""
    return _hermans_core(q, B, AmorphThick, AmorphSigma, LamThick, LamSigma)


def _qstar(q: np.ndarray, Rg: float, K: float = 1.0) -> np.ndarray:
    """Unified Q* = Q / erf(K·Q·|Rg|/√6)³ (Beaucage cut-off function).

    K is the Unified constant: 1.06 for a mass-fractal level (P ≤ 3), 1 for
    surface scattering (P > 3); see :func:`pyirena.core.unified.unified_K`.
    """
    arg = K * q * abs(Rg) / np.sqrt(6.0)
    erf_val = erf(arg)
    with np.errstate(divide='ignore', invalid='ignore'):
        qs = np.where(erf_val > 1e-30, q / erf_val**3, q)
    return qs


def _hybrid_hermans(q: np.ndarray,
                    B: float, AmorphThick: float, AmorphSigma: float,
                    LamThick: float, LamSigma: float,
                    G2: float, Rg2: float,
                    G3: float, Rg3: float, B3: float, P3: float) -> np.ndarray:
    """Hybrid Hermans/Unified Function (HHF), eq. (3) of Camara et al. (2021).

    Three structural levels: lamellar thickness (1), lamellar lateral size (2)
    and a meso-structure such as fibrils or stacks of lamellae (3)::

        I = G3·exp(−Q²Rg3²/3) + B3·(Q3*)^(−P3)·exp(−Q²Rg2²/3)
          + G2·exp(−Q²Rg2²/3) + I_Hermans(Q2*)

        Q2* = Q / erf(1.06·Q·Rg2/√6)³
        Q3* = Q / erf(K·Q·Rg3/√6)³,  K = 1.06 for P3 ≤ 3, 1 for P3 > 3

    The Hermans term is evaluated at Q2*, not Q: that ends its Q⁻² power law
    at the lamellar size Rg2, below which the level-2 Guinier term takes over.
    K for level 3 follows the Unified rule of the paper's eq. (2) and (9);
    eq. (3) prints 1.06, which is the P3 ≤ 3 case. Level 2 always cuts off the
    level-3 power law, as in eq. (3) (Irena's ``IR3S_HybridHermans`` with its
    cut-off switch on).

    Reference:
        M. Camara, K. Rishi, G. Beaucage, S. K. Sukumaran, "A scattering
        function for correlated lamellae", Polymer 237 (2021) 124281,
        https://doi.org/10.1016/j.polymer.2021.124281, eq. (3).
    """
    qs2 = _qstar(q, Rg2, 1.06)
    qs3 = _qstar(q, Rg3, unified_K(abs(P3)))
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        # Q → 0 sends Q* → ∞, where the Hermans term and the level-3 power
        # law both vanish; q = 0 itself would give Q* = 0, so pin it there.
        I_herm = np.where(
            q > 0,
            _hermans_core(qs2, B, AmorphThick, AmorphSigma, LamThick, LamSigma),
            0.0)
        cut2 = np.exp(-q**2 * Rg2**2 / 3.0)
        power3 = np.where(q > 0, B3 * qs3**(-abs(P3)) * cut2, 0.0)
    level2 = G2 * cut2
    level3 = G3 * np.exp(-q**2 * Rg3**2 / 3.0) + power3
    return I_herm + level2 + level3


def _ubg(q: np.ndarray, Rg1: float, B1: float, Pack: float,
         CorrDist: float, StackIrreg: float, kI: float) -> np.ndarray:
    """Unified Born Green model (Formula 8).

    Two-level Unified low-Q fit with a Born-Green structure factor.
    Parameters:  Rg1, B1, Pack (packing factor), CorrDist (correlation
    distance ξ), StackIrreg (stacking irregularity δ), kI (damping).

    Reference: https://doi.org/10.1016/j.polymer.2021.124281, Formula 8
    """
    if Rg1 <= 0 or B1 <= 0 or CorrDist <= 0:
        return np.zeros_like(q)

    # Derived structural parameters
    Rad = np.sqrt(abs(Pack * CorrDist * Rg1) / 4.0)
    denom12 = 2.0 * Rg1 + Rad
    G1 = B1 * Rg1**4 * Rad / denom12 if denom12 > 0 else 0.0
    B2 = 2.0 * G1 / Rg1**2
    Rg2 = np.sqrt(Rad**2 / 2.0 + Rg1**2 / 3.0)
    G2 = G1 * (Rad / Rg1)**2

    qs1 = _qstar(q, Rg1)
    qs2 = _qstar(q, Rg2)

    with np.errstate(divide='ignore', invalid='ignore'):
        base = (G1 * np.exp(-q**2 * Rg1**2 / 3.0) + B1 * qs1**(-4.0)
                + G2 * np.exp(-q**2 * Rg2**2 / 3.0)
                + np.exp(-q**2 * Rg1**2 / 3.0) * B2 * qs2**(-2.0))

    if Pack == 0.0:
        return np.maximum(base, 0.0)

    # Structure factor (vectorised over q and angles, matching Igor 20-pt sum)
    # Apply stacking irregularity: Q' = Q·exp(δ·(Q − 2π/ξ)/Q)
    two_pi_over_xi = 2.0 * np.pi / CorrDist
    with np.errstate(divide='ignore', invalid='ignore'):
        q_corr = np.where(
            q > 1e-30,
            q * np.exp(StackIrreg * (q - two_pi_over_xi) / q),
            q,
        )
    corrnum = q_corr * CorrDist                   # shape (n_q,)

    # (n_q, 20) sinc matrix
    args = corrnum[:, None] * _UBG_COS_A[None, :]  # (n_q, 20)
    sinc = np.where(np.abs(args) < 1e-10, 1.0, np.sin(args) / args)

    # Average with π/2 factor matching Igor: sumtheta += sinc * π/2; sumtheta/N
    avg = np.sum(sinc * (np.pi / 2.0), axis=1) / _UBG_N_ANGLES   # (n_q,)
    S = 1.0 + Pack * avg * np.exp(-corrnum**2 * kI)

    with np.errstate(divide='ignore', invalid='ignore'):
        result = np.where(S != 0.0, base / S, base)

    return np.maximum(result, 0.0)


# ===========================================================================
# Invariant calculation (no fitting — direct integration)
# ===========================================================================

def _invariant_formula(q: np.ndarray, Contrast: float) -> np.ndarray:
    """Placeholder formula for the Invariant registry entry.

    The Invariant is a calculation, not a fit; there is no model intensity.
    Returning zeros means that with the complex background enabled the
    "Graph model" curve shows just the background B·Q⁻ᴾ + flat — the curve
    that will be subtracted before integration (matches the black background
    curve in Igor's Simple Fits panel).
    """
    return np.zeros_like(q)


def calculate_invariant(
    q: np.ndarray,
    intensity: np.ndarray,
    contrast: float = 100.0,
    bg_B: float = 0.0,
    bg_P: float = 4.0,
    bg_flat: float = 0.0,
    porod_tail: bool = False,
) -> dict:
    """
    Calculate the Porod invariant Q* = ∫q²I(q)dq and the two-phase volume
    fraction.  Port of Igor Irena ``IR3J_CalculateInvariant``
    (IR3_SimpleFits.ipf).

    The method assumes a two-phase system with sharp interfaces on absolute
    intensity scale [cm⁻¹], for which

        Q* = 2π²·(Δρ)²·φ(1−φ)

    holds independent of morphology.  Data are background-corrected with the
    complex background (bg_B·q⁻ᵇᵍ_ᴾ + bg_flat), extended to Q=0 by repeating
    the first integrand value (Igor behaviour — the contribution is
    negligible, ≈ I₁q₁³), and integrated by the trapezoid rule.  The
    invariant is read from the running integral at the point where its
    smoothed derivative first turns negative (plateau detection), which
    guards against slightly over/under-subtracted background at high Q.

    Parameters
    ----------
    q : array
        Scattering vector [Å⁻¹], ascending, already trimmed to the user's
        Q range (cursors).
    intensity : array
        Measured intensity on absolute scale [cm⁻¹].
    contrast : float
        Scattering contrast Δρ² in units of 10²⁰ cm⁻⁴.
    bg_B, bg_P, bg_flat : float
        Complex background parameters; the background
        ``bg_B·q^(−bg_P) + bg_flat`` is subtracted before integration.
    porod_tail : bool
        When True, extend the integral beyond QmaxUsed by the Porod tail
        ∫_{Qmax}^{∞} Kp·q⁻⁴·q² dq = Kp/Qmax, with Kp estimated as the median
        of I_corr·q⁴ over the last decade of points before QmaxUsed.
        (Improvement over Igor, which truncates at QmaxUsed.)

    Returns
    -------
    dict with keys:
        success, error,
        invariant          — Q* [cm⁻⁴] (10²⁴ × cm⁻¹Å⁻³), incl. tail if enabled
        volume_fraction    — φ (lower root of φ(1−φ); NaN if unphysical)
        phi_one_minus_phi  — raw φ(1−φ) value
        q_max_used         — Q where the invariant was read [Å⁻¹]
        porod_tail         — tail contribution [cm⁻⁴] (0 when disabled)
        porod_kp           — estimated Porod constant [cm⁻¹Å⁻⁴] (NaN if off)
        Q_integral         — Q grid of the running integral (incl. Q=0 point)
        running_integral   — cumulative ∫q²I_corr dq [cm⁻⁴]
        I_corrected        — background-corrected intensity on input grid
        warning            — human-readable warning string or ''
    """
    q = np.asarray(q, dtype=float)
    I = np.asarray(intensity, dtype=float)

    def _fail(msg: str) -> dict:
        return {
            'success': False, 'error': msg,
            'invariant': float('nan'), 'volume_fraction': float('nan'),
            'phi_one_minus_phi': float('nan'), 'q_max_used': float('nan'),
            'porod_tail': 0.0, 'porod_kp': float('nan'),
            'Q_integral': None, 'running_integral': None,
            'I_corrected': None, 'warning': '',
        }

    mask = np.isfinite(q) & np.isfinite(I) & (q > 0)
    q, I = q[mask], I[mask]
    if len(q) < 5:
        return _fail('Not enough valid data points for invariant (need ≥ 5).')
    order = np.argsort(q)
    q, I = q[order], I[order]

    # ── Background subtraction ────────────────────────────────────────────
    with np.errstate(divide='ignore', invalid='ignore'):
        bg = np.where(q > 0, bg_B * q**(-bg_P), 0.0) + bg_flat
    I_corr = I - bg

    # ── Integrand q²·I, extended to Q=0 (Igor: integrand[0]=integrand[1]) ──
    integrand = I_corr * q**2
    q_ext = np.concatenate(([0.0], q))
    integrand_ext = np.concatenate(([integrand[0]], integrand))

    # ── Running (cumulative trapezoid) integral, converted to cm⁻⁴ ─────────
    # I [cm⁻¹] × q² dq [Å⁻³]  →  cm⁻¹Å⁻³;  1 Å⁻³ = 10²⁴ cm⁻³.
    dq = np.diff(q_ext)
    seg = 0.5 * (integrand_ext[1:] + integrand_ext[:-1]) * dq
    running = np.concatenate(([0.0], np.cumsum(seg))) * 1e24   # cm⁻⁴

    # ── Plateau detection (Igor: smoothed derivative crosses zero) ─────────
    with np.errstate(divide='ignore', invalid='ignore'):
        deriv = np.gradient(running, q_ext)
    n = len(deriv)
    box = min(21, n if n % 2 == 1 else n - 1)   # centered boxcar ≈ Smooth/B 20
    if box >= 3:
        kernel = np.ones(box) / box
        deriv_smth = np.convolve(deriv, kernel, mode='same')
    else:
        deriv_smth = deriv

    warning = ''
    neg = np.where(deriv_smth < 0)[0]
    if len(neg) > 0 and neg[0] > 0:
        idx = int(neg[0])
    else:
        idx = n - 1
        warning = ('Running integral never flattened within the selected '
                   'Q range — invariant taken at the last point. Consider '
                   'extending Q max or checking the background.')
    invariant = float(running[idx])
    q_max_used = float(q_ext[idx])

    # ── Optional Porod tail extension Kp/QmaxUsed ───────────────────────────
    tail = 0.0
    kp = float('nan')
    if porod_tail and q_max_used > 0:
        lo = max(q_max_used / 10 ** 0.5, q[0])   # last ~half-decade
        sel = (q >= lo) & (q <= q_max_used) & (I_corr > 0)
        if sel.sum() >= 3:
            kp = float(np.median(I_corr[sel] * q[sel] ** 4))   # cm⁻¹Å⁻⁴
            if kp > 0:
                tail = kp / q_max_used * 1e24                  # cm⁻⁴
                invariant += tail
        else:
            warning = (warning + ' ' if warning else '') + (
                'Porod tail requested but too few positive points near '
                'QmaxUsed to estimate Kp — tail not applied.')

    # ── Volume fraction:  Q* = 2π²·Δρ²·φ(1−φ),  Δρ² in 10²⁰ cm⁻⁴ ──────────
    phi = float('nan')
    x = float('nan')
    if contrast > 0:
        x = invariant / (2.0 * np.pi**2 * contrast * 1e20)
        if x > 0.249:
            warning = (warning + ' ' if warning else '') + (
                f'phi*(1-phi) = {x:.4g} > 0.249 — check absolute intensity '
                'calibration and contrast; volume fraction set to NaN.')
        elif x > 0:
            phi = float((1.0 - np.sqrt(1.0 - 4.0 * x)) / 2.0)

    return {
        'success': True, 'error': None,
        'invariant': invariant,
        'volume_fraction': phi,
        'phi_one_minus_phi': x,
        'q_max_used': q_max_used,
        'porod_tail': tail,
        'porod_kp': kp,
        'Q_integral': q_ext,
        'running_integral': running,
        'I_corrected': I_corr,
        'warning': warning,
    }


# ===========================================================================
# Analytic model derivatives (for the fit Jacobian)
# ===========================================================================
# Each ``_d_<model>(q, *params)`` returns an ``(len(q), n_params)`` array whose
# columns are ∂formula/∂param, in the same parameter order as the formula.
# Supplying these to curve_fit removes the N_params+1 model evaluations scipy
# otherwise spends per iteration estimating the Jacobian by finite differences.
#
# Only the elementary closed-form models have a derivative here; the registry's
# optional ``'jacobian'`` key wires them in, and curve_fit falls back to finite
# differences for any model without one (Sphere, Spheroid, Benedetti-Ciccariello,
# Hermans, Hybrid Hermans, Unified Born Green — quadratures, parameter branches
# and clamps make their closed-form derivatives impractical/error-prone).  Each
# derivative mirrors its formula's ``np.where(q > 0, …, 0)`` guards so it stays
# consistent with the model at every point.


def _d_guinier(q, I0, Rg):
    e = np.exp(-q**2 * Rg**2 / 3.0)
    return np.stack([e, I0 * e * (-2.0 * q**2 * Rg / 3.0)], axis=1)


def _d_guinier_rod(q, I0, Rc):
    with np.errstate(divide='ignore', invalid='ignore'):
        e = np.exp(-q**2 * Rc**2 / 2.0)
        d_I0 = np.where(q > 0, e / q, 0.0)
        d_Rc = np.where(q > 0, -I0 * q * Rc * e, 0.0)  # (e/q)·(-q²Rc) = -q·Rc·e
    return np.stack([d_I0, d_Rc], axis=1)


def _d_guinier_sheet(q, I0, Rg):
    with np.errstate(divide='ignore', invalid='ignore'):
        e = np.exp(-q**2 * Rg**2)
        d_I0 = np.where(q > 0, e / q**2, 0.0)
        d_Rg = np.where(q > 0, -2.0 * I0 * Rg * e, 0.0)  # (e/q²)·(-2q²Rg)
    return np.stack([d_I0, d_Rg], axis=1)


def _d_porod(q, Kp, Background):
    with np.errstate(divide='ignore', invalid='ignore'):
        d_Kp = np.where(q > 0, 1.0 / q**4, 0.0)
    return np.stack([d_Kp, np.ones_like(q)], axis=1)


def _d_power_law(q, Prefactor, Exponent, Background):
    with np.errstate(divide='ignore', invalid='ignore'):
        pw = np.where(q > 0, q**(-Exponent), 0.0)
        d_Exp = np.where(q > 0, -Prefactor * q**(-Exponent) * np.log(q), 0.0)
    return np.stack([pw, d_Exp, np.ones_like(q)], axis=1)


def _d_debye_polymer_chain(q, Scale, Rg):
    x = q**2 * Rg**2
    with np.errstate(divide='ignore', invalid='ignore'):
        val = np.where(x < 1e-6, 1.0 - x / 3.0,
                       2.0 * (np.exp(-x) - 1.0 + x) / x**2)
        # dval/dx, with the matching Taylor limit as x→0
        dval_dx = np.where(x < 1e-6, -1.0 / 3.0 + x / 6.0,
                           2.0 * (2.0 - x - (x + 2.0) * np.exp(-x)) / x**3)
    return np.stack([val, Scale * dval_dx * (2.0 * q**2 * Rg)], axis=1)


def _d_debye_bueche(q, Prefactor, Eta, CorrLength):
    xi = CorrLength
    denom = 1.0 + q**2 * xi**2
    d_Pref = Eta**2 * xi**3 / denom**2
    d_Eta = Prefactor * 2.0 * Eta * xi**3 / denom**2
    d_xi = Prefactor * Eta**2 * (3.0 * xi**2 / denom**2
                                 - 4.0 * q**2 * xi**4 / denom**3)
    return np.stack([d_Pref, d_Eta, d_xi], axis=1)


def _d_teubner_strey_physical(q, I0, CorrLength, RepeatDist):
    # u = 1/ξ², v = (2π/d)², S = u + v;  C2 = S⁻²,  C1 = 2(u − v)S⁻²
    xi, d = abs(CorrLength), abs(RepeatDist)
    u = 1.0 / xi**2
    v = (2.0 * np.pi / d) ** 2
    S = u + v
    C2 = S**-2
    C1 = 2.0 * (u - v) * C2
    denom = 1.0 + C1 * q**2 + C2 * q**4
    base = -I0 / denom**2
    dC2_du = dC2_dv = -2.0 * S**-3
    dC1_du = 2.0 * S**-2 - 4.0 * (u - v) * S**-3
    dC1_dv = -2.0 * S**-2 - 4.0 * (u - v) * S**-3
    du_dxi = -2.0 / xi**3
    dv_dd = -2.0 * v / d
    d_xi = base * (dC1_du * q**2 + dC2_du * q**4) * du_dxi
    d_d = base * (dC1_dv * q**2 + dC2_dv * q**4) * dv_dd
    return np.stack([1.0 / denom, d_xi, d_d], axis=1)


# ===========================================================================
# MODEL_REGISTRY
# ===========================================================================
# Each entry:
#   'params'        : list of (name, default, lower_bound, upper_bound)
#                     lower/upper_bound: None → −inf / +inf
#   'formula'       : callable (q, *params) → np.ndarray
#   'jacobian'      : (optional) callable (q, *params) → (len(q), n_params)
#                     analytic derivative columns.  When present, fit() hands it
#                     to curve_fit; absent → scipy uses finite differences.
#   'linearization' : str key or None
#                     'guinier' | 'guinier_rod' | 'guinier_sheet' | 'porod'
#   'complex_bg'    : True if a complex background (A·Q^-n + flat) can be
#                     added; False if the formula already includes Background
#   'calculation'   : (optional) True for direct-calculation methods with no
#                     least-squares step (e.g. Invariant).  fit() routes these
#                     to their calculate function; χ²/residuals are None.

MODEL_REGISTRY: dict[str, dict] = {
    'Guinier': {
        'params': [
            ('I0', 1.0,   1e-30, None),
            ('Rg', 50.0,  0.1,   10_000.0),
        ],
        'formula': _guinier,
        'jacobian': _d_guinier,
        'linearization': 'guinier',
        'complex_bg': True,
    },
    'Guinier Rod': {
        'params': [
            ('I0', 1.0,  1e-30, None),
            ('Rc', 10.0, 0.1,   10_000.0),
        ],
        'formula': _guinier_rod,
        'jacobian': _d_guinier_rod,
        'linearization': 'guinier_rod',
        'complex_bg': True,
    },
    'Guinier Sheet': {
        'params': [
            ('I0', 1.0,  1e-30, None),
            ('Rg', 10.0, 0.1,   10_000.0),
        ],
        'formula': _guinier_sheet,
        'jacobian': _d_guinier_sheet,
        'linearization': 'guinier_sheet',
        'complex_bg': True,
    },
    'Porod': {
        'params': [
            ('Kp',         1.0, 1e-30, None),
            ('Background', 0.0, None,  None),
        ],
        'formula': _porod,
        'jacobian': _d_porod,
        'linearization': 'porod',
        'complex_bg': False,
    },
    'Power Law': {
        'params': [
            ('Prefactor',  1.0, 1e-30, None),
            ('Exponent',   4.0, 1.0,   6.0),
            ('Background', 0.0, None,  None),
        ],
        'formula': _power_law,
        'jacobian': _d_power_law,
        'linearization': None,
        'complex_bg': False,
    },
    'Debye Polymer Chain': {
        'params': [
            ('Scale', 1.0,  1e-30, None),
            ('Rg',    50.0, 0.1,   100_000.0),
        ],
        'formula': _debye_polymer_chain,
        'jacobian': _d_debye_polymer_chain,
        'linearization': None,
        'complex_bg': True,
    },
    'Sphere': {
        'params': [
            ('Scale', 1.0,  1e-30, None),
            ('R',     50.0, 0.1,   10_000.0),
        ],
        'formula': _sphere,
        'linearization': None,
        'complex_bg': True,
    },
    'Spheroid': {
        'params': [
            ('Scale', 1.0,  1e-30,  None),
            ('R',     50.0, 0.1,    10_000.0),
            ('Beta',  1.0,  0.001,  1000.0),
        ],
        'formula': _spheroid,
        'linearization': None,
        'complex_bg': True,
    },
    'Debye-Bueche': {
        'params': [
            ('Prefactor',  1.0,   1e-30, None),
            ('Eta',        0.01,  1e-30, None),
            ('CorrLength', 100.0, 0.1,   100_000.0),
        ],
        'formula': _debye_bueche,
        'jacobian': _d_debye_bueche,
        'linearization': None,
        'complex_bg': True,
    },
    'Teubner-Strey': {
        # Fitted in the quantities the data determine (decided 26-12-2026);
        # see teubner_strey_physical.  Before 1.5.0: Prefactor, A, C1, C2,
        # converted on read by upgrade_legacy_params.
        'params': [
            ('I0',         10.0,  1e-30, None),
            ('CorrLength', 37.0,  0.1,   100_000.0),
            ('RepeatDist', 100.0, 0.1,   100_000.0),
        ],
        'formula': teubner_strey_physical,
        'jacobian': _d_teubner_strey_physical,
        'linearization': None,
        'complex_bg': True,
    },
    'Benedetti-Ciccariello': {
        'params': [
            ('SolidSLD', 1.0,  None,  None),
            ('VoidSLD',  0.0,  None,  None),
            ('LayerSLD', 0.5,  None,  None),
            ('Sp',       1e5,  1e-30, None),
            ('t',        10.0, 0.1,   10_000.0),
        ],
        'formula': _benedetti_ciccariello,
        'linearization': None,
        'complex_bg': True,
    },
    'Hermans': {
        'params': [
            ('B',           1e-4, 1e-30, None),
            ('AmorphThick', 47.0, 0.1,   10_000.0),
            ('AmorphSigma', 23.0, 0.0,   10_000.0),
            ('LamThick',   146.0, 0.1,   10_000.0),
            ('LamSigma',    58.0, 0.0,   10_000.0),
        ],
        'formula': _hermans,
        'linearization': None,
        'complex_bg': True,
    },
    'Hybrid Hermans': {
        'params': [
            ('B',           1e-4,  1e-30, None),
            ('AmorphThick', 47.0,  0.1,   10_000.0),
            ('AmorphSigma', 23.0,  0.0,   10_000.0),
            ('LamThick',   146.0,  0.1,   10_000.0),
            ('LamSigma',    65.0,  0.0,   10_000.0),
            ('G2',          20.0,  1e-30, None),    # G2, Rg2: Irena's defaults,
            ('Rg2',        120.0,  0.1,   10_000.0),  # Camara et al. Table 2
            ('G3',           0.1,  1e-30, None),
            ('Rg3',        200.0,  0.1,   100_000.0),
            ('B3',          1e-4,  1e-30, None),
            ('P3',           2.0,  0.1,   6.0),
        ],
        'formula': _hybrid_hermans,
        'linearization': None,
        'complex_bg': True,
    },
    'Unified Born Green': {
        'params': [
            ('Rg1',        50.0,  0.1,   10_000.0),
            ('B1',         1e-3,  1e-30, None),
            ('Pack',      100.0,  0.0,   None),
            ('CorrDist',  200.0,  0.1,   100_000.0),
            ('StackIrreg', 0.17,  None,  None),
            ('kI',         0.02,  0.0,   None),
        ],
        'formula': _ubg,
        'linearization': None,
        'complex_bg': True,
    },
    'Invariant': {
        # Contrast Δρ² in 10²⁰ cm⁻⁴ (same convention/default as Igor Irena).
        'params': [
            ('Contrast', 100.0, 1e-30, None),
        ],
        'formula': _invariant_formula,
        'linearization': None,
        'complex_bg': True,
        'calculation': True,
    },
}

# Ordered list of all model names (for combo boxes etc.)
MODEL_NAMES: list[str] = list(MODEL_REGISTRY.keys())

# ---------------------------------------------------------------------------
# Legacy model-name aliases.
#
# "Teubner-Strey" (M. Teubner & R. Strey, J. Chem. Phys. 87, 1987) was
# misspelled "Treubner-Strey" through pyIrena 1.1.0b1.  Result files, saved
# GUI state, and exported h5xp waves written by those versions persist the
# old spelling as plain strings (e.g. the ``model`` attribute on
# ``simple_fit_results`` in NXcanSAS files, or the ``simple_fits.model``
# entry in the app's saved StateManager config).  ``_resolve_model_name``
# lets everything that turns an arbitrary string into a registry lookup
# accept either spelling so those older files keep loading correctly.
_LEGACY_MODEL_ALIASES: dict[str, str] = {
    'Treubner-Strey': 'Teubner-Strey',
}


def _resolve_model_name(name: str) -> str:
    """Map a legacy (misspelled) model name to its current registry key."""
    return _LEGACY_MODEL_ALIASES.get(name, name)


#: Parameters a model had before 1.5.0, by model.  Teubner-Strey was fitted
#: as Prefactor, A, C1, C2 (the coefficient form, one free direction).
LEGACY_PARAMS: dict[str, tuple[str, ...]] = {
    'Teubner-Strey': ('Prefactor', 'A', 'C1', 'C2'),
}


def upgrade_legacy_params(model: str, params: dict,
                          *extra: Optional[dict]) -> bool:
    """Convert a model's pre-1.5.0 parameters to the current ones, in place.

    Teubner-Strey's Prefactor, A, C1, C2 become I0, CorrLength, RepeatDist
    (:func:`teubner_strey_physical_from_coefficients`); coefficients that
    describe no Teubner-Strey structure fall back to the registry defaults.
    The old keys are removed from *params* and from every dict in *extra*
    (limits, fixed flags, …), whose entries for them have no meaning now.

    Returns:
        True when something was converted.
    """
    model = _resolve_model_name(model)
    old = LEGACY_PARAMS.get(model)
    if not old or not any(k in params for k in old):
        return False
    if model == 'Teubner-Strey' and 'CorrLength' not in params:
        defaults = {name: d for name, d, *_ in MODEL_REGISTRY[model]['params']}
        values = [params.get(k, d) for k, d in zip(old, (1.0, 0.1, -30.0, 5000.0),
                                                     strict=True)]
        new = teubner_strey_physical_from_coefficients(*values)
        params.update(new if new is not None else defaults)
    for k in old:
        params.pop(k, None)
        for d in extra:
            if d is not None:
                d.pop(k, None)
    return True


# ===========================================================================
# SimpleFitModel
# ===========================================================================

def _on_input_grid(model_fn, q: np.ndarray) -> np.ndarray:
    """Evaluate *model_fn* for every point of the caller's Q array.

    The model (possibly slit smeared, which needs a strictly increasing grid)
    is evaluated once on the sorted unique valid Q values and mapped back, so
    an unsorted or duplicated input grid works. Invalid Q (non-finite or ≤ 0)
    gets NaN.
    """
    q = np.asarray(q, dtype=float)
    out = np.full(q.shape, np.nan)
    ok = np.isfinite(q) & (q > 0)
    if not np.any(ok):
        return out
    q_unique, inverse = np.unique(q[ok], return_inverse=True)
    out[ok] = np.asarray(model_fn(q_unique), dtype=float)[inverse]
    return out


class SimpleFitModel:
    """
    Single-model fitting for SAS data.

    Attributes
    ----------
    model : str
        Active model name (must be a key in ``MODEL_REGISTRY``).
    params : dict[str, float]
        Current parameter values.  Populated from registry defaults when
        the model is changed via ``set_model()``.
    limits : dict[str, tuple]
        Fitting bounds ``(lower, upper)`` for each parameter.
        ``None`` entries map to ±∞ for ``scipy.optimize.curve_fit``.
    use_complex_bg : bool
        When True (and the model supports it), add a complex background
        ``BG_B·Q^(−BG_P) + BG_flat`` as extra fit parameters.
    n_mc_runs : int
        Number of Monte Carlo runs used by the batch ``fit_simple()``
        uncertainty estimation.
    invariant_porod_tail : bool
        Invariant only — when True, extend the invariant integral beyond
        QmaxUsed by the Porod tail Kp/QmaxUsed.
    bg_prefit : dict
        Remembered background prefit setup, recorded by the GUI when the
        "Fit B/P btwn cursors" / "Fit Flat btwn cursors" buttons are used::

            {'enabled':   bool,        # replay before Invariant calculation
             'power_law': {'use': bool, 'q_min': float, 'q_max': float,
                           'fit_P': bool},
             'flat':      {'use': bool, 'q_min': float, 'q_max': float}}

        When ``enabled``, callers invoke :meth:`prefit_background` with the
        FULL data (not the integration-trimmed range) before ``fit()`` so
        that scripted/batch runs re-determine the background per file the
        same way the GUI user did interactively.  Invariant only.
    """

    def __init__(self) -> None:
        self.model: str = 'Guinier'
        self.params: dict[str, float] = {}
        self.limits: dict[str, tuple] = {}
        self.use_complex_bg: bool = False
        self.n_mc_runs: int = 50
        self.invariant_porod_tail: bool = False
        self.bg_prefit: dict = {}
        # Slit smearing: analytic models are smeared before comparison with
        # slit-smeared data, so fitted parameters are ideal-space.  The
        # Invariant calculation model cannot be computed from smeared data
        # without desmearing and is disabled when smearing is active (Q5).
        self.use_slit_smearing: bool = False
        self.slit_length: float = 0.0
        # When on (default), fit() hands curve_fit the model's analytic Jacobian
        # (registry 'jacobian' key) instead of finite differences — cheaper and
        # an exact gradient.  Models without an analytic derivative, or any
        # failure, transparently fall back to finite differences.
        # Implementation detail — not serialised.
        self.use_analytic_jacobian: bool = True
        self._reset_to_defaults()

    # ── Calculation-model helpers ─────────────────────────────────────────────

    @property
    def is_calculation(self) -> bool:
        """True when the active model is a direct calculation (no least-squares)."""
        return bool(MODEL_REGISTRY[self.model].get('calculation', False))

    def prefit_background(self, q: np.ndarray, intensity: np.ndarray,
                          fixed_params: Optional[dict] = None) -> dict:
        """Refit the complex-background terms over the remembered Q ranges.

        Replays the GUI's "Fit B/P btwn cursors" / "Fit Flat btwn cursors"
        actions from the ranges stored in :attr:`bg_prefit`, updating
        ``BG_B`` / ``BG_P`` / ``BG_flat`` in :attr:`params`.  This makes the
        Invariant calculation robust in scripted/batch runs: the background
        is re-determined per file instead of assuming exported values fit.

        Call with the FULL data arrays — the saved background windows
        typically lie outside the integration (cursor) range.

        Order matters and matches the GUI workflow: power-law first, then
        flat (the flat estimate subtracts the current power-law).

        Parameters
        ----------
        q, intensity : ndarray
            FULL data arrays (not trimmed to the integration range).
        fixed_params : dict or None
            Parameters the user has held fixed ("Fit?" unchecked), in the
            same form :meth:`fit` takes — only the keys are used.  A held
            background parameter is NOT refit: ``BG_flat`` fixed skips the
            flat replay, ``BG_P`` fixed refits B at the current P, and
            ``BG_B`` fixed skips the power-law replay entirely (fitting P
            alone from a log-log window is not meaningful, and a user who
            has fixed B — e.g. to 0, disabling the power law — does not want
            it re-determined).  None means "nothing held fixed", preserving
            the pre-1.1.0 behaviour for callers that do not track it.

        Returns
        -------
        dict — refit values actually applied, e.g.
        ``{'BG_B': …, 'BG_P': …, 'BG_flat': …}``.  Empty when
        ``bg_prefit['enabled']`` is False, ``use_complex_bg`` is False,
        no section is in use, or every background parameter is held fixed.
        A ``'warning'`` key is added when a saved window contains too few
        points in this dataset.
        """
        applied: dict = {}
        cfg = self.bg_prefit or {}
        if not cfg.get('enabled') or not self.use_complex_bg:
            return applied

        held = set(fixed_params or ())

        from pyirena.core.backgrounds import (
            fit_flat_bg,
            fit_power_law_bg,
            fit_power_law_bg_fixed_p,
        )

        q = np.asarray(q, dtype=float)
        I = np.asarray(intensity, dtype=float)
        mask = np.isfinite(q) & np.isfinite(I) & (q > 0)
        q, I = q[mask], I[mask]
        warnings = []

        def _n_in(q_min, q_max):
            return int(np.sum((q >= q_min) & (q <= q_max)))

        # Smear the prefit models when the data are slit smeared so the
        # replayed background is ideal-space and consistent with a smeared main
        # model (F1).  (Note: the Invariant itself refuses smeared data, but
        # prefit_background is also usable ahead of complex-background fits.)
        sl = float(self.slit_length) if (self.use_slit_smearing and self.slit_length > 0) else 0.0

        pl = cfg.get('power_law') or {}
        if pl.get('use') and 'BG_B' not in held:
            q_min, q_max = float(pl['q_min']), float(pl['q_max'])
            if _n_in(q_min, q_max) >= 2:
                if pl.get('fit_P', True) and 'BG_P' not in held:
                    B, P = fit_power_law_bg(q, I, q_min, q_max, slit_length=sl)
                    self.params['BG_P'] = float(P)
                    applied['BG_P'] = float(P)
                else:
                    P = float(self.params.get('BG_P', 4.0))
                    B = fit_power_law_bg_fixed_p(q, I, q_min, q_max, P, slit_length=sl)
                self.params['BG_B'] = float(B)
                applied['BG_B'] = float(B)
            else:
                warnings.append(
                    f'power-law window [{q_min:g}, {q_max:g}] has <2 points '
                    'in this dataset — BG_B/BG_P not refit')

        fl = cfg.get('flat') or {}
        if fl.get('use') and 'BG_flat' not in held:
            q_min, q_max = float(fl['q_min']), float(fl['q_max'])
            if _n_in(q_min, q_max) >= 1:
                flat = fit_flat_bg(
                    q, I, q_min, q_max,
                    power_law_B=float(self.params.get('BG_B', 0.0)),
                    power_law_P=float(self.params.get('BG_P', 4.0)),
                    slit_length=sl,
                )
                self.params['BG_flat'] = float(flat)
                applied['BG_flat'] = float(flat)
            else:
                warnings.append(
                    f'flat window [{q_min:g}, {q_max:g}] has no points '
                    'in this dataset — BG_flat not refit')

        if warnings:
            applied['warning'] = '; '.join(warnings)
        return applied

    # ── Model switching ───────────────────────────────────────────────────────

    def set_model(self, model_name: str) -> None:
        """Switch to a different model and reset params to registry defaults.

        Accepts legacy (pre-1.1.0) model-name spellings via
        :func:`_resolve_model_name` — e.g. ``'Treubner-Strey'`` is
        transparently mapped to ``'Teubner-Strey'`` — so older saved state
        and result files keep working after the name was corrected.
        """
        model_name = _resolve_model_name(model_name)
        if model_name not in MODEL_REGISTRY:
            raise ValueError(
                f"Unknown model '{model_name}'.  "
                f"Available: {MODEL_NAMES}"
            )
        self.model = model_name
        self._reset_to_defaults()

    def _reset_to_defaults(self) -> None:
        """Populate params/limits from registry defaults for the current model."""
        entry = MODEL_REGISTRY[self.model]
        self.params = {name: default for name, default, lo, hi in entry['params']}
        self.limits = {name: (lo, hi) for name, default, lo, hi in entry['params']}
        if self.use_complex_bg and entry['complex_bg']:
            for name, default, lo, hi in _BG_PARAMS:
                self.params.setdefault(name, default)
                self.limits.setdefault(name, (lo, hi))

    # ── Forward model evaluation ───────────────────────────────────────────────

    def compute(self, q: np.ndarray) -> np.ndarray:
        """Evaluate the model at *q* with current parameter values (no fitting).

        Returns the model intensity array (same shape as *q*).
        Negative or non-finite values are replaced with NaN.

        When slit smearing is active the analytic model is smeared (Lake
        infinite-slit) before it is returned, so the displayed "Graph model"
        curve matches what the fit compares against the slit-smeared data.
        Without this, form-factor oscillations (e.g. Sphere) would be drawn
        sharp even though the fit sees them smeared.
        """
        q = np.asarray(q, dtype=float)
        func = self._build_fit_func()
        specs = self._active_param_specs()
        vals = [s[1] for s in specs]
        with np.errstate(divide='ignore', invalid='ignore'):
            if self.use_slit_smearing and self.slit_length > 0:
                from pyirena.core.smearing import SlitSmearer
                smearer = SlitSmearer(q, self.slit_length)
                result = smearer.smear_model(lambda qq: func(qq, *vals))
            else:
                result = func(q, *vals)
        return np.where(np.isfinite(result) & (result > 0), result, np.nan)

    # ── Helpers ───────────────────────────────────────────────────────────────

    def _active_param_specs(self) -> list[tuple]:
        """Return ordered list of (name, value, lo, hi) for the active model."""
        entry = MODEL_REGISTRY[self.model]
        specs = []
        for name, default, lo_def, hi_def in entry['params']:
            val = self.params.get(name, default)
            lo, hi = self.limits.get(name, (lo_def, hi_def))
            specs.append((name, val, lo, hi))
        if self.use_complex_bg and entry['complex_bg']:
            for name, default, lo_def, hi_def in _BG_PARAMS:
                val = self.params.get(name, default)
                lo, hi = self.limits.get(name, (lo_def, hi_def))
                specs.append((name, val, lo, hi))
        return specs

    def _build_fit_func(self):
        """Return a callable ``f(q, *params)`` for ``scipy.optimize.curve_fit``."""
        entry = MODEL_REGISTRY[self.model]
        formula = entry['formula']
        n_model = len(entry['params'])
        use_bg = self.use_complex_bg and entry['complex_bg']

        if use_bg:
            def func(q, *all_params):
                model_params = all_params[:n_model]
                BG_B, BG_P, BG_flat = all_params[n_model:]
                with np.errstate(divide='ignore', invalid='ignore'):
                    bg = np.where(q > 0, BG_B * q**(-BG_P), 0.0) + BG_flat
                return formula(q, *model_params) + bg
        else:
            def func(q, *all_params):
                return formula(q, *all_params)

        return func

    def _build_jac_func(self):
        """Return an analytic Jacobian ``jac(q, *params) → (len(q), n_params)``.

        Returns ``None`` when the active model has no analytic derivative, so
        the caller leaves ``curve_fit`` on its finite-difference default.  The
        column order matches :meth:`_build_fit_func`'s parameter order — the
        model's own columns first, then, when the complex background is active,
        the three background columns (∂/∂BG_B, ∂/∂BG_P, ∂/∂BG_flat), which are
        elementary and always analytic.
        """
        entry = MODEL_REGISTRY[self.model]
        model_jac = entry.get('jacobian')
        if model_jac is None:
            return None
        n_model = len(entry['params'])
        use_bg = self.use_complex_bg and entry['complex_bg']

        if use_bg:
            def jac(q, *all_params):
                model_params = all_params[:n_model]
                BG_B, BG_P, _BG_flat = all_params[n_model:]
                cols = model_jac(q, *model_params)
                with np.errstate(divide='ignore', invalid='ignore'):
                    pw = np.where(q > 0, q**(-BG_P), 0.0)         # ∂/∂BG_B
                    d_P = np.where(q > 0, -BG_B * pw * np.log(q), 0.0)  # ∂/∂BG_P
                bg_cols = np.stack([pw, d_P, np.ones_like(q)], axis=1)
                return np.concatenate([cols, bg_cols], axis=1)
        else:
            def jac(q, *all_params):
                return model_jac(q, *all_params)

        return jac

    # ── Fitting ───────────────────────────────────────────────────────────────

    def fit(
        self,
        q: np.ndarray,
        intensity: np.ndarray,
        error: Optional[np.ndarray] = None,
        fixed_params: Optional[dict] = None,
        no_limits: bool = False,
    ) -> dict:
        """
        Fit the active model to experimental SAS data.

        Parameters
        ----------
        q : array
            Scattering vector [Å⁻¹].
        intensity : array
            Measured intensity.
        error : array or None
            Measurement uncertainty.  If None, relative weights
            ``|intensity| × 0.05`` are used.  Points with σ ≤ 0 or non-finite
            σ get ``|I| × 0.05`` (the shared rule of
            :func:`pyirena.core.fit_data.prepare_fit_arrays`, which the GUI,
            batch and API apply first with the user's generated-uncertainty
            fraction); a point with I = 0 and no usable σ is dropped. Unsorted
            or duplicated Q is sorted and merged the same way.
        fixed_params : dict or None
            Parameters that should be held fixed during fitting.
            Keys are parameter names; values are the fixed values to use.
            Parameters not in this dict are fitted normally.
        no_limits : bool
            When True, ignore all lower/upper bounds (fit unconstrained).

        Returns
        -------
        dict with keys:
            success, model, params, params_std, I_model, q, residuals,
            chi2, dof, derived, error (error message if success is False).
        """
        # ── Calculation models (Invariant): no least-squares, delegate ───────
        if self.is_calculation:
            return self._run_calculation(q, intensity)

        q = np.asarray(q, dtype=float)
        I = np.asarray(intensity, dtype=float)
        # Track whether sigma is a true measurement uncertainty so we can
        # tell curve_fit how to compute the covariance matrix.  Synthesised
        # 5%-of-intensity weights are NOT true 1-σ errors; treating them as
        # such would yield meaningless parameter uncertainties (pcov absolute).
        # When no real error is supplied, absolute_sigma=False makes scipy
        # rescale pcov by reduced χ² so parameter stds reflect the actual
        # residual scatter (the textbook "unknown σ scale" behaviour).
        # σ ≤ 0 used to be floored at 1e-30 here, giving that one point ~1e60
        # weight (a Guinier Rg moved from 59.4 to 14.8 Å with success
        # reported). Use the shared point/σ rule instead.
        from pyirena.core.fit_data import _usable_sigma, prepare_fit_arrays
        if error is None:
            error_in = np.abs(I) * 0.05
            absolute_sigma_for_cov = False
        else:
            error_in = np.asarray(error, dtype=float)
            absolute_sigma_for_cov = True
        prep = prepare_fit_arrays(q, I, error_in, error_fraction=0.05)
        qf, If, dIf = prep.q, prep.intensity, prep.error

        if len(qf) < 2:
            return self._failure('Not enough valid data points (need ≥ 2).')

        # Per-point σ aligned with the caller's arrays, for the full-range
        # residuals (NaN where a point was dropped).
        dI = np.full(q.shape, np.nan)
        e_kept = error_in[prep.mask]
        dI[prep.mask] = np.where(_usable_sigma(e_kept),
                                 e_kept, np.abs(I[prep.mask]) * 0.05)

        fixed = dict(fixed_params) if fixed_params else {}
        specs = self._active_param_specs()
        all_names = [s[0] for s in specs]

        # Split parameters into free (to be fitted) and fixed
        free_specs = [(n, v, lo, hi) for (n, v, lo, hi) in specs if n not in fixed]
        free_names = [s[0] for s in free_specs]

        base_func = self._build_fit_func()
        # Analytic model Jacobian (None when the active model has no closed-form
        # derivative — curve_fit then falls back to finite differences).
        base_jac = self._build_jac_func() if self.use_analytic_jacobian else None

        # ── Slit smearing: wrap the analytic model so it is smeared before
        # comparison with the (smeared) data.  The model is analytic, so
        # smearing it on the given q grid's extended range is exact (E2 handled
        # by build_extended_q inside SlitSmearer).  A single SlitSmearer is held
        # across the whole fit — q is constant, so the extended grid and sparse
        # W are built once instead of on every objective/Jacobian evaluation.
        _slit_warning = None
        if self.use_slit_smearing and self.slit_length > 0:
            from pyirena.core.smearing import SlitSmearer
            _raw_func = base_func
            _fit_smearer = SlitSmearer(qf, self.slit_length)

            def base_func(q_arr, *vals):  # noqa: F811 - intentional shadow
                q_arr = np.asarray(q_arr, dtype=float)
                # Fast path: the fit always evaluates on qf, so reuse the
                # cached operator.  Any other grid (e.g. full-data plotting)
                # falls back to a one-off smear on that grid.
                if q_arr.shape == qf.shape and q_arr is qf:
                    return _fit_smearer.smear_model(lambda qq: _raw_func(qq, *vals))
                from pyirena.core.smearing import smear_model as _smear_model
                return _smear_model(lambda qq: _raw_func(qq, *vals),
                                    q_arr, self.slit_length)

            # Smearing is a fixed linear operator W (I_smeared = W·I_ideal on the
            # extended grid), so it commutes with differentiation: the smeared
            # Jacobian is just W applied to each ideal-model derivative column.
            # smear_columns applies the same cached W the model uses, in one
            # sparse matmul, keeping residual and Jacobian consistent.
            if base_jac is not None:
                _raw_jac = base_jac

                def base_jac(q_arr, *vals):  # noqa: F811 - intentional shadow
                    q_arr = np.asarray(q_arr, dtype=float)
                    if q_arr.shape == qf.shape and q_arr is qf:
                        cols_ext = _raw_jac(_fit_smearer.q_ext, *vals)
                        return _fit_smearer.smear_columns(cols_ext)
                    # Off-grid (rare): fall back to finite differences.
                    raise RuntimeError("analytic Jacobian only cached for fit grid")

            if float(np.max(qf)) < self.slit_length:
                _slit_warning = (
                    f"Fit range qmax={float(np.max(qf)):.4g} is below the slit "
                    f"length {self.slit_length:.4g}; smeared fit is weakly determined."
                )

        # ── All parameters fixed: just evaluate the model ─────────────────────
        if not free_names:
            all_vals = [fixed.get(n, v) for (n, v, lo, hi) in specs]
            try:
                I_model_fit = base_func(qf, *all_vals)
                residuals_fit = (If - I_model_fit) / dIf
                chi2 = float(np.sum(residuals_fit**2))
                dof = max(len(qf), 1)
                I_model = _on_input_grid(lambda qq: base_func(qq, *all_vals), q)
                residuals_full = (I - I_model) / dI
            except Exception as exc:
                return self._failure(str(exc))
            all_fitted = {n: fixed.get(n, v) for (n, v, lo, hi) in specs}
            self.params.update(all_fitted)
            derived = self._compute_derived(all_fitted)
            return {
                'success': True,
                'model': self.model,
                'params': all_fitted,
                'params_std': {n: 0.0 for n in all_names},
                'I_model': I_model,
                'q': q,
                'residuals': residuals_full,
                'chi2': chi2,
                'dof': dof,
                'reduced_chi2': chi2 / dof,
                'derived': derived,
                'error': None,
            }

        # ── Build wrapper that only accepts free parameters ───────────────────
        def func(q_arr, *free_vals):
            free_map = dict(zip(free_names, free_vals))
            all_vals = [
                fixed[n] if n in fixed else free_map[n]
                for n in all_names
            ]
            return base_func(q_arr, *all_vals)

        # Column indices (into the full parameter list) of the free params, in
        # the order curve_fit passes them — used to slice the full analytic
        # Jacobian down to the free columns.
        _free_col_idx = [all_names.index(n) for n in free_names]

        def jac(q_arr, *free_vals):
            free_map = dict(zip(free_names, free_vals))
            all_vals = [
                fixed[n] if n in fixed else free_map[n]
                for n in all_names
            ]
            full_cols = base_jac(q_arr, *all_vals)   # (len(q), n_all_params)
            return full_cols[:, _free_col_idx]

        p0 = [s[1] for s in free_specs]
        if no_limits:
            bounds_lo = [-np.inf] * len(free_names)
            bounds_hi = [np.inf] * len(free_names)
        else:
            bounds_lo = [-np.inf if s[2] is None else s[2] for s in free_specs]
            bounds_hi = [np.inf if s[3] is None else s[3] for s in free_specs]

        # Clamp p0 to bounds
        p0 = [max(lo, min(hi, v)) if not (np.isinf(lo) and np.isinf(hi)) else v
              for v, lo, hi in zip(p0, bounds_lo, bounds_hi)]

        cf_kwargs = dict(
            p0=p0, sigma=dIf, absolute_sigma=absolute_sigma_for_cov,
            bounds=(bounds_lo, bounds_hi), maxfev=100_000,
        )
        try:
            if base_jac is not None:
                # Analytic Jacobian removes the N_params+1 model evaluations
                # scipy spends per iteration on finite differences.  If it ever
                # raises (e.g. off the cached smearing grid), retry once on
                # finite differences so a fit never fails because of it.
                try:
                    popt, pcov = curve_fit(func, qf, If, jac=jac, **cf_kwargs)
                except Exception:
                    popt, pcov = curve_fit(func, qf, If, **cf_kwargs)
            else:
                popt, pcov = curve_fit(func, qf, If, **cf_kwargs)
        except Exception as exc:
            return self._failure(str(exc))

        # Combine free fitted values + fixed values into full result dict
        free_fitted = dict(zip(free_names, popt))
        fitted_params = {}
        for (n, v, lo, hi) in specs:
            fitted_params[n] = fixed[n] if n in fixed else free_fitted[n]
        fitted_params = {k: float(v) for k, v in fitted_params.items()}
        self.params.update(fitted_params)

        # Parameter uncertainties (0 for fixed params, from pcov for free).
        # Per-element extraction so a single non-finite diagonal entry
        # (e.g. a parameter pinned at a bound) does not wipe the whole
        # std vector.
        param_std: dict[str, float] = {n: 0.0 for n in fixed}
        try:
            diag = np.diag(pcov)
            for name, d in zip(free_names, diag):
                if np.isfinite(d):
                    param_std[name] = float(np.sqrt(abs(d)))
                else:
                    param_std[name] = float('nan')
        except Exception:
            for name in free_names:
                param_std[name] = float('nan')

        # Model intensity and residuals (using free_vals order)
        free_vals_opt = [free_fitted[n] for n in free_names]
        I_model = _on_input_grid(lambda qq: func(qq, *free_vals_opt), q)
        residuals_full = (I - I_model) / dI
        I_model_fit = func(qf, *free_vals_opt)
        residuals_fit = (If - I_model_fit) / dIf
        chi2 = float(np.sum(residuals_fit**2))
        dof = max(len(qf) - len(free_names), 1)

        derived = self._compute_derived(fitted_params)

        # Ideal (pinhole) model curve for saving alongside the smeared one.
        I_model_ideal = None
        if self.use_slit_smearing and self.slit_length > 0:
            raw = self._build_fit_func()
            all_vals_opt = [fitted_params[n] for n in all_names]
            I_model_ideal = _on_input_grid(lambda qq: raw(qq, *all_vals_opt), q)

        notes = prep.notes()
        warning = '; '.join([w for w in [_slit_warning, *notes] if w]) or None

        return {
            'success': True,
            'model': self.model,
            'params': fitted_params,
            'params_std': param_std,
            'I_model': I_model,
            'I_model_ideal': I_model_ideal,
            'q': q,
            'residuals': residuals_full,
            'chi2': chi2,
            'dof': dof,
            'reduced_chi2': chi2 / dof,
            'derived': derived,
            'slit_length': float(self.slit_length) if self.use_slit_smearing else 0.0,
            'data_is_slit_smeared': bool(self.use_slit_smearing and self.slit_length > 0),
            'warning': warning,
            'error': None,
        }

    def calculate_uncertainty_mc(self, q, intensity, error, n_runs: int = 10,
                                 fixed_params: Optional[dict] = None,
                                 no_limits: bool = False, seed=None,
                                 progress_cb=None, cancel_cb=None,
                                 noise_sigma=None) -> dict:
        """Monte-Carlo parameter uncertainties by refitting perturbed data.

        Each pass refits a copy of this model to ``I + σ·N(0,1)`` with the
        same *fixed_params*, *no_limits* and slit smearing as the main fit,
        and reports the standard deviation of every fitted parameter.

        Args:
            q, intensity: The fitted Q range.
            error: Measured 1σ; also what every refit weights by, as in the
                main fit.
            noise_sigma: σ to perturb with when *error* is None (see
                :meth:`UnifiedFitModel.calculate_uncertainty_mc`). With
                neither, the estimate is refused.
            n_runs: Number of perturbed refits.
            fixed_params, no_limits: As passed to :meth:`fit` for the main fit.
            seed: RNG seed for the perturbations; None = nondeterministic.
            progress_cb, cancel_cb: As for
                :meth:`UnifiedFitModel.calculate_uncertainty_mc`.

        Returns:
            dict with ``available``, ``reason``, ``n_runs``, ``n_ok``,
            ``seed`` and, when available, ``params_std``
            (``{name: σ}``, NaN where fewer than two values were finite).
        """
        import copy

        from pyirena.core import mc_uncertainty as mcu

        n_runs = int(n_runs)
        if self.is_calculation:
            return mcu.not_available(
                f"'{self.model}' is a calculation, not a fit; Monte-Carlo "
                "uncertainty does not apply", n_runs, 0, seed)
        if n_runs < mcu.MIN_SUCCESSFUL_RUNS:
            return mcu.not_available(
                f"n_runs must be at least {mcu.MIN_SUCCESSFUL_RUNS}", n_runs, 0, seed)
        I = np.asarray(intensity, dtype=float)
        sigma, source, why = mcu.resolve_noise_sigma(error, noise_sigma, len(I))
        if why:
            return mcu.not_available(why, n_runs, 0, seed)

        start = copy.deepcopy(self)
        samples: dict[str, list] = {}
        n_ok = n_done = 0
        for I_k in mcu.perturbed_intensities(I, sigma, n_runs, seed):
            if mcu.cancelled(cancel_cb):
                break
            try:
                res = copy.deepcopy(start).fit(
                    q, I_k, error, fixed_params=fixed_params or None,
                    no_limits=no_limits)
            except Exception:
                res = None
            n_done += 1
            mcu.report_progress(progress_cb, n_done, n_runs)
            if not res or not res.get('success'):
                continue
            n_ok += 1
            for k, v in res['params'].items():
                samples.setdefault(k, []).append(v)

        if n_ok < mcu.MIN_SUCCESSFUL_RUNS:
            return mcu.not_available(
                f"only {n_ok} of {n_done} perturbed refits succeeded",
                n_runs, n_ok, seed)
        out = mcu.base_result(n_runs, n_ok, seed)
        out['n_done'] = n_done
        out['sigma_source'] = source
        out['params_std'] = {k: mcu.std_of(v) for k, v in samples.items()}
        return out

    def _run_calculation(self, q: np.ndarray, intensity: np.ndarray) -> dict:
        """Run a direct-calculation model (currently only 'Invariant').

        Returns a dict shaped like ``fit()`` output so all downstream
        consumers (GUI, HDF5 saver, batch, browsers) work unchanged:
        χ²/dof/residuals are None, results land in ``derived``, and the
        running-integral arrays are attached under ``extra_arrays`` (saved
        as datasets by ``save_simple_fit_results``).  ``I_model`` is the
        complex-background curve (the curve subtracted before integration).
        """
        # Invariant integrates the DATA directly; slit-smeared data cannot be
        # integrated to a correct invariant without desmearing (Q5).  Refuse
        # with a clear message rather than returning a wrong number.
        if self.use_slit_smearing and self.slit_length > 0:
            return self._failure(
                "Invariant cannot be computed from slit-smeared data without "
                "desmearing. Load the desmeared dataset, or use Unified Fit "
                "(its invariant is model-based and works from smeared data)."
            )

        q = np.asarray(q, dtype=float)
        I = np.asarray(intensity, dtype=float)

        contrast = float(self.params.get('Contrast', 100.0))
        bg_B = bg_P = bg_flat = 0.0
        if self.use_complex_bg:
            bg_B    = float(self.params.get('BG_B',    0.0))
            bg_P    = float(self.params.get('BG_P',    4.0))
            bg_flat = float(self.params.get('BG_flat', 0.0))

        res = calculate_invariant(
            q, I,
            contrast=contrast,
            bg_B=bg_B, bg_P=bg_P, bg_flat=bg_flat,
            porod_tail=self.invariant_porod_tail,
        )
        if not res['success']:
            return self._failure(res['error'])

        derived = {
            'Invariant':        res['invariant'],          # [cm⁻⁴]
            'VolumeFraction':   res['volume_fraction'],
            'PhiOneMinusPhi':   res['phi_one_minus_phi'],
            'QmaxUsed':         res['q_max_used'],          # [Å⁻¹]
        }
        if self.invariant_porod_tail:
            derived['PorodTail'] = res['porod_tail']        # [cm⁻⁴]
            derived['PorodKp']   = res['porod_kp']          # [cm⁻¹Å⁻⁴]

        # I_model = background curve over the data grid (may be all-zero)
        with np.errstate(divide='ignore', invalid='ignore'):
            bg_curve = np.where(q > 0, bg_B * q**(-bg_P), 0.0) + bg_flat

        specs = self._active_param_specs()
        all_params = {n: self.params.get(n, v) for (n, v, lo, hi) in specs}

        return {
            'success': True,
            'model': self.model,
            'params': all_params,
            'params_std': {n: 0.0 for n in all_params},
            'I_model': bg_curve,
            'q': q,
            'residuals': None,
            'chi2': None,
            'dof': None,
            'reduced_chi2': None,
            'derived': derived,
            'error': None,
            'warning': res['warning'],
            'extra_arrays': {
                'Q_integral':       res['Q_integral'],
                'running_integral': res['running_integral'],
                'I_corrected':      res['I_corrected'],
            },
        }

    def _failure(self, message: str) -> dict:
        return {
            'success': False,
            'model': self.model,
            'params': dict(self.params),
            'params_std': {},
            'I_model': None,
            'q': None,
            'residuals': None,
            'chi2': None,
            'dof': None,
            'reduced_chi2': None,
            'derived': {},
            'error': message,
        }

    def _compute_derived(self, fitted: dict) -> dict:
        """Compute model-specific derived quantities from fitted parameters."""
        derived: dict[str, float] = {}
        if self.model == 'Guinier Sheet':
            Rg = fitted.get('Rg', 0.0)
            derived['Thickness'] = Rg * 2.0 * np.sqrt(3.0)
        elif self.model == 'Teubner-Strey':
            # ξ and d are fitted; for comparison with the coefficient form
            # (Igor Irena) report C1/A, C2/A and the amphiphilicity factor.
            derived.update(teubner_strey_derived(fitted.get('CorrLength', 37.0),
                                                 fitted.get('RepeatDist', 100.0)))
        elif self.model == 'Unified Born Green':
            Rg1 = fitted.get('Rg1', 50.0)
            B1 = fitted.get('B1', 1e-3)
            Pack = fitted.get('Pack', 0.5)
            CorrDist = fitted.get('CorrDist', 100.0)
            if Rg1 > 0 and CorrDist > 0:
                Rad = np.sqrt(abs(Pack * CorrDist * Rg1) / 4.0)
                derived['Rad'] = float(Rad)
                denom12 = 2.0 * Rg1 + Rad
                if denom12 > 0:
                    derived['G1'] = float(B1 * Rg1**4 * Rad / denom12)
                Rg2 = np.sqrt(Rad**2 / 2.0 + Rg1**2 / 3.0)
                derived['Rg2'] = float(Rg2)
        return derived

    # ── Linearization helpers ─────────────────────────────────────────────────

    def linearize(
        self,
        q: np.ndarray,
        intensity: np.ndarray,
        error: Optional[np.ndarray] = None,
        q_min: Optional[float] = None,
        q_max: Optional[float] = None,
    ) -> Optional[dict]:
        """
        Return linearized (X, Y, dY) arrays and a model line for the current
        model.  Returns None if the model has no linearization.

        Data points are background-corrected: when ``use_complex_bg`` is True
        the fitted complex background (BG_B·Q⁻BG_P + BG_flat) is subtracted
        before applying the log/Porod transform so that the resulting data
        points are linear in the transformed space.

        The model line (``Y_fit``) is computed **analytically** from the
        currently fitted model parameters, not by linear regression.  This
        ensures the line matches the fit shown in the main I(Q) plot even
        when background is present.

        slope/intercept are derived analytically from the model params and
        displayed in the panel title; R² is computed by comparing the
        (background-subtracted) **in-range** data points to the analytic model
        line.  Out-of-range points (outside [q_min, q_max]) are included in the
        returned X/Y arrays for display (plotted grey in the panel) but are
        excluded from the R² calculation so that curvature outside the Guinier
        regime does not corrupt the goodness-of-fit metric.

        Returns
        -------
        dict with keys:
            x_label, y_label, X, Y, dY, X_fit, Y_fit,
            slope, intercept, r_squared
        """
        lin = MODEL_REGISTRY[self.model]['linearization']
        if lin is None:
            return None

        q = np.asarray(q, dtype=float)
        I = np.asarray(intensity, dtype=float)
        # σ ≤ 0 → |I| × 0.05 (the shared fit_data rule), not a 1e-30 floor that
        # would give one point all the weight in R². I > 0 is required below.
        if error is None:
            dI = np.abs(I) * 0.05
        else:
            dI = np.asarray(error, dtype=float)
            dI = np.where(np.isfinite(dI) & (dI > 0), dI, np.abs(I) * 0.05)

        mask = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
        q, I, dI = q[mask], I[mask], dI[mask]

        # ── Subtract complex background (Guinier-family only) ─────────────────
        # Porod and Power Law have an explicit Background param in their formula;
        # they are not combined with the complex background widget.
        I_corr = I.copy()
        if lin != 'porod' and self.use_complex_bg and MODEL_REGISTRY[self.model].get('complex_bg', False):
            BG_B    = self.params.get('BG_B',    0.0)
            BG_P    = self.params.get('BG_P',    4.0)
            BG_flat = self.params.get('BG_flat', 0.0)
            with np.errstate(divide='ignore', invalid='ignore'):
                bg = np.where(q > 0, BG_B * q**(-BG_P), 0.0) + BG_flat
            I_corr = I - bg

        # Only keep points where background-corrected intensity is positive
        pos = I_corr > 0
        q, I_corr, dI = q[pos], I_corr[pos], dI[pos]

        if len(q) < 2:
            return None

        # ── Transform data ────────────────────────────────────────────────────
        if lin == 'guinier':
            # I_model = I0·exp(−Q²·Rg²/3)  →  ln(I_model) = ln(I0) − Q²·Rg²/3
            X = q**2
            Y = np.log(I_corr)
            dY = dI / I_corr           # d(ln I) = dI/I
            x_label, y_label = 'Q²  [Å⁻²]', 'ln(I)'
            I0 = self.params.get('I0', 1.0)
            Rg = self.params.get('Rg', 50.0)
            slope     = -Rg**2 / 3.0
            intercept = np.log(max(I0, 1e-300))
        elif lin == 'guinier_rod':
            # Q·I_model = I0·exp(−Q²·Rc²/2)  →  ln(Q·I) = ln(I0) − Q²·Rc²/2
            X = q**2
            Y = np.log(q * I_corr)
            dY = dI / I_corr
            x_label, y_label = 'Q²  [Å⁻²]', 'ln(Q·I)'
            I0 = self.params.get('I0', 1.0)
            Rc = self.params.get('Rc', 10.0)
            slope     = -Rc**2 / 2.0
            intercept = np.log(max(I0, 1e-300))
        elif lin == 'guinier_sheet':
            # Q²·I_model = I0·exp(−Q²·Rg²)  →  ln(Q²·I) = ln(I0) − Q²·Rg²
            X = q**2
            Y = np.log(q**2 * I_corr)
            dY = dI / I_corr
            x_label, y_label = 'Q²  [Å⁻²]', 'ln(Q²·I)'
            I0 = self.params.get('I0', 1.0)
            Rg = self.params.get('Rg', 10.0)
            slope     = -Rg**2
            intercept = np.log(max(I0, 1e-300))
        elif lin == 'porod':
            # I = Kp·Q⁻⁴ + Background  →  I·Q⁴ = Kp + Background·Q⁴
            X = q**4
            Y = I_corr * q**4          # I_corr == I for Porod (no bg subtraction)
            dY = dI * q**4
            x_label, y_label = 'Q⁴  [Å⁻⁴]', 'I·Q⁴'
            Kp         = self.params.get('Kp',         1.0)
            Background = self.params.get('Background', 0.0)
            slope     = Background      # coefficient of Q⁴
            intercept = Kp             # constant term
        else:
            return None

        # ── Analytic model line ───────────────────────────────────────────────
        Y_fit = slope * X + intercept

        # ── R² of in-range data vs analytic model ─────────────────────────────
        # R² is computed ONLY for points inside [q_min, q_max] (the fitting
        # range).  Including out-of-range points would give a misleadingly bad
        # (even negative) R² because the Guinier/Porod approximation naturally
        # breaks down outside that region.
        in_range = np.ones(len(q), dtype=bool)
        if q_min is not None:
            in_range &= (q >= q_min)
        if q_max is not None:
            in_range &= (q <= q_max)

        Y_r  = Y[in_range]
        Yf_r = Y_fit[in_range]
        dY_r = dY[in_range]

        if len(Y_r) < 2:
            r_sq = float('nan')
        else:
            w = 1.0 / np.maximum(dY_r, 1e-30)**2
            sw   = np.sum(w)
            Y_mean_w = np.sum(w * Y_r) / sw
            ss_res = np.sum(w * (Y_r - Yf_r)**2)
            ss_tot = np.sum(w * (Y_r - Y_mean_w)**2)
            r_sq = 1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan')

        # Slit-smeared data have no closed-form Guinier/Porod linearization:
        # the transform and the analytic model line are ideal-space, so the
        # points will not fall on the line the way they do for pinhole data.
        # This is a deliberate best-effort display (see Simple Fits docs); the
        # panel surfaces the caveat in its title.
        best_effort = bool(self.use_slit_smearing and self.slit_length > 0)

        return {
            'x_label':   x_label,
            'y_label':   y_label,
            'q':         q,         # original Q values (for Q-range highlighting)
            'X':         X,
            'Y':         Y,
            'dY':        dY,
            'X_fit':     X,
            'Y_fit':     Y_fit,
            'slope':     float(slope),
            'intercept': float(intercept),
            'r_squared': float(r_sq),
            'best_effort_smeared': best_effort,
        }

    # ── Serialisation ─────────────────────────────────────────────────────────

    def to_dict(self) -> dict:
        """Serialise to a plain dict (for state persistence and JSON export)."""
        return {
            'model': self.model,
            'params': dict(self.params),
            'limits': {k: list(v) for k, v in self.limits.items()},
            'use_complex_bg': self.use_complex_bg,
            'n_mc_runs': self.n_mc_runs,
            'invariant_porod_tail': self.invariant_porod_tail,
            'bg_prefit': dict(self.bg_prefit) if self.bg_prefit else {},
            'use_slit_smearing': self.use_slit_smearing,
            'slit_length': self.slit_length,
            # A performance switch, not a scientific setting — but it is read
            # unconditionally by fit(), so a model rebuilt without it cannot
            # fit at all. Serialise it rather than rely on from_dict
            # remembering to default it.
            'use_analytic_jacobian': self.use_analytic_jacobian,
        }

    @classmethod
    def from_dict(cls, d: dict) -> 'SimpleFitModel':
        """Deserialise from a plain dict."""
        obj = cls.__new__(cls)
        obj.model = _resolve_model_name(d.get('model', 'Guinier'))
        if obj.model not in MODEL_REGISTRY:
            obj.model = 'Guinier'
        obj.params = dict(d.get('params', {}))
        raw_lims = d.get('limits', {})
        obj.limits = {k: tuple(v) for k, v in raw_lims.items()}
        upgrade_legacy_params(obj.model, obj.params, obj.limits)
        obj.use_complex_bg = bool(d.get('use_complex_bg', False))
        obj.n_mc_runs = int(d.get('n_mc_runs', 50))
        obj.invariant_porod_tail = bool(d.get('invariant_porod_tail', False))
        obj.bg_prefit = dict(d.get('bg_prefit') or {})
        obj.use_slit_smearing = bool(d.get('use_slit_smearing', False))
        obj.slit_length = float(d.get('slit_length', 0.0) or 0.0)
        # Default True to match __init__: this class is rebuilt with
        # cls.__new__, so every field __init__ sets has to be set here too or
        # the object is missing it entirely. Omitting this one made fit()
        # raise AttributeError on any model loaded from a config file.
        obj.use_analytic_jacobian = bool(d.get('use_analytic_jacobian', True))
        # Fill in any missing params/limits from registry defaults
        entry = MODEL_REGISTRY[obj.model]
        for name, default, lo, hi in entry['params']:
            obj.params.setdefault(name, default)
            obj.limits.setdefault(name, (lo, hi))
        if obj.use_complex_bg and entry['complex_bg']:
            for name, default, lo, hi in _BG_PARAMS:
                obj.params.setdefault(name, default)
                obj.limits.setdefault(name, (lo, hi))
        return obj


def result_to_report_dict(result: Optional[dict], use_complex_bg: bool = False,
                          fit_quality: Optional[dict] = None) -> Optional[dict]:
    """A Simple Fits result in the dict shape ``load_simple_fit_results()`` returns.

    The one definition of what a Simple Fits report holds; ``core.reporting``
    renders it. ``SimpleFitModel.fit()`` says ``chi2`` / ``reduced_chi2``,
    the saved form ``chi_squared`` / ``reduced_chi_squared``; the mapping is
    here and nowhere else.
    """
    if result is None:
        return None
    from datetime import datetime as _dt

    q_fit = result.get("q")
    has_q = q_fit is not None and len(q_fit)
    return {
        "model":               result.get("model"),
        "chi_squared":         result.get("chi2"),
        "reduced_chi_squared": result.get("reduced_chi2"),
        "dof":                 result.get("dof"),
        "q_min":               float(np.min(q_fit)) if has_q else None,
        "q_max":               float(np.max(q_fit)) if has_q else None,
        "use_complex_bg":      bool(use_complex_bg),
        "params":              result.get("params", {}),
        "params_std":          result.get("params_std", {}),
        "derived":             result.get("derived", {}),
        "slit_length":         float(result.get("slit_length", 0.0) or 0.0),
        "fit_quality":         fit_quality,
        "timestamp":           _dt.now().strftime("%Y-%m-%d %H:%M:%S"),
    }
