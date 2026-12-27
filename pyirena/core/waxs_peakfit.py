"""
WAXS Peak-Fitting core: profile functions, background models, peak finder, fit engine.

All peak shapes are parameterized with **amplitude A** (= peak height at Q0) and
**FWHM** (full-width at half-maximum in Å⁻¹) so users see intuitive physical
quantities rather than the raw σ/γ fitting parameters.

Supported peak shapes
---------------------
* Gauss
* Lorentz  (Cauchy / Lorentzian)
* Pseudo-Voigt  (η·Lorentz + (1−η)·Gauss, η ∈ [0, 1])
* LogNormal  (asymmetric, mode at Q0, width set by FWHM)

Supported background shapes
---------------------------
Polynomial (optimised by curve_fit simultaneously with peaks):
* Constant   (1 parameter:  bg0)
* Linear     (2 parameters: bg0, bg1)
* Cubic      (4 parameters: bg0…bg3)
* 5th Poly   (6 parameters: bg0…bg5)

Adaptive / data-driven (pre-computed from data, not optimised):
* SNIP                  — iterative peak-clipping (standard for XRD/powder)
* Rolling Quantile Spline — percentile filter + cubic spline (Watier method)
* Rolling Ball          — morphological erosion + dilation

Peak finding
------------
Uses ``scipy.signal.find_peaks`` with a Savitzky-Golay baseline subtraction so
that peaks standing above a slowly-varying background are correctly identified.
"""

from __future__ import annotations

import copy
import logging
import warnings
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize, signal

from pyirena.core import peak_shapes as _ps

log = logging.getLogger(__name__)

# ===========================================================================
# Constants
# ===========================================================================

PEAK_SHAPES  = ("Gauss", "Lorentz", "Pseudo-Voigt", "Voigt", "LogNormal")
BG_SHAPES    = (
    "Constant", "Linear", "Cubic", "5th Polynomial",
    "SNIP", "Rolling Quantile Spline", "Rolling Ball",
)

# Adaptive background shapes: pre-computed from data, NOT fitted by curve_fit
BG_ADAPTIVE: frozenset = frozenset({"SNIP", "Rolling Quantile Spline", "Rolling Ball"})

# Number of polynomial background coefficients per shape
_BG_NCOEFFS: Dict[str, int] = {
    "Constant":      1,
    "Linear":        2,
    "Cubic":         4,
    "5th Polynomial": 6,
}

# Parameters for adaptive background shapes (value, bounds, display label)
_BG_ADAPTIVE_PARAMS: Dict[str, Dict[str, Dict]] = {
    "SNIP": {
        "half_width": {
            "value": 0.10, "lo": 0.02, "hi": 0.60,
            "label": "Half-width (fraction of data)",
        },
    },
    "Rolling Quantile Spline": {
        "window": {
            "value": 0.12, "lo": 0.02, "hi": 0.60,
            "label": "Window (fraction of data)",
        },
        "quantile": {
            "value": 0.10, "lo": 0.00, "hi": 0.49,
            "label": "Quantile  (0 = min)",
        },
    },
    "Rolling Ball": {
        "radius": {
            "value": 0.10, "lo": 0.02, "hi": 0.60,
            "label": "Radius (fraction of data)",
        },
    },
}

# Parameter names for each peak shape (A, Q0, then shape-specific widths)
_PEAK_PARAM_NAMES: Dict[str, List[str]] = {
    "Gauss":        ["A", "Q0", "FWHM"],
    "Lorentz":      ["A", "Q0", "FWHM"],
    "Pseudo-Voigt": ["A", "Q0", "FWHM", "eta"],
    # True Voigt (Lorentz ⊗ Gauss).  "FWHM" is the **Gaussian** component so
    # that every generic consumer of a peak's width (io/schema.py, Igor export,
    # ASCII export, reporting, the Data Selector tabulation) keeps working
    # unchanged; the Lorentzian component is the extra "FWHM_L" parameter, and
    # the observed total width is the derived ``voigt_fwhm()``.
    "Voigt":        ["A", "Q0", "FWHM", "FWHM_L"],
    "LogNormal":    ["A", "Q0", "FWHM"],
}

# Default initial values and sensible fitting bounds per parameter name
_PARAM_DEFAULTS: Dict[str, Dict] = {
    "A":    {"value": 1.0,  "lo": 0.0,   "hi": None},
    "Q0":   {"value": 0.1,  "lo": 0.0,   "hi": None},
    "FWHM": {"value": 0.01, "lo": 1e-6,  "hi": None},
    "FWHM_L": {"value": 0.01, "lo": 0.0,  "hi": None},
    "eta":  {"value": 0.5,  "lo": 0.0,   "hi": 1.0},
    "bg0":  {"value": 0.0,  "lo": None,  "hi": None},
    "bg1":  {"value": 0.0,  "lo": None,  "hi": None},
    "bg2":  {"value": 0.0,  "lo": None,  "hi": None},
    "bg3":  {"value": 0.0,  "lo": None,  "hi": None},
    "bg4":  {"value": 0.0,  "lo": None,  "hi": None},
    "bg5":  {"value": 0.0,  "lo": None,  "hi": None},
}


# ===========================================================================
# Peak profile functions
# ===========================================================================

_LN2 = np.log(2.0)


def gauss_peak(q: np.ndarray, A: float, Q0: float, FWHM: float) -> np.ndarray:
    """Gaussian peak: height A at Q0, full-width-half-max = FWHM.

    Shapes come from :mod:`pyirena.core.peak_shapes` (shared with Modeling).
    """
    return A * _ps.gaussian(q - Q0, FWHM / _ps.FWHM_PER_SIGMA)


def lorentz_peak(q: np.ndarray, A: float, Q0: float, FWHM: float) -> np.ndarray:
    """Lorentzian (Cauchy) peak: height A at Q0, FWHM = FWHM."""
    return A * _ps.lorentzian(q - Q0, FWHM / 2.0)


def pseudo_voigt_peak(q: np.ndarray, A: float, Q0: float, FWHM: float,
                      eta: float) -> np.ndarray:
    """Pseudo-Voigt: linear mix η·Lorentz + (1−η)·Gauss, η ∈ [0, 1]."""
    eta = float(np.clip(eta, 0.0, 1.0))
    return eta * lorentz_peak(q, A, Q0, FWHM) + (1.0 - eta) * gauss_peak(q, A, Q0, FWHM)


def voigt_peak(q: np.ndarray, A: float, Q0: float, FWHM: float,
               FWHM_L: float) -> np.ndarray:
    """True Voigt peak — Gaussian ⊗ Lorentzian, height A at Q0.

    Unlike :func:`pseudo_voigt_peak`, which mixes the two shapes linearly,
    this is the actual convolution, evaluated in closed form through the
    Faddeeva function (``scipy.special.voigt_profile``).  It is the physically
    correct profile when two broadening mechanisms act together — for
    turbostratic carbon, finite crystallite size (Gaussian) and layer
    curvature / distortions of the second kind (Lorentzian), which is why the
    Carbon model tool needs it (Saurel et al. 2019, Annex 3 §A3.6).

    Args:
        q:      Scattering vector [Å⁻¹].
        A:      Peak height at Q0 (same convention as the other shapes).
        Q0:     Peak centre [Å⁻¹].
        FWHM:   Gaussian component FWHM [Å⁻¹].
        FWHM_L: Lorentzian component FWHM [Å⁻¹].

    Returns:
        Intensity array, peak height exactly A.

    Notes:
        With FWHM_L = 0 this reduces to :func:`gauss_peak`; with FWHM → 0 it
        reduces to :func:`lorentz_peak`.  Both limits are tested.
    """
    from scipy.special import voigt_profile

    q = np.asarray(q, dtype=float)
    sigma = max(float(FWHM), 0.0) / (2.0 * np.sqrt(2.0 * _LN2))
    gamma = max(float(FWHM_L), 0.0) / 2.0
    if sigma <= 0.0 and gamma <= 0.0:
        return np.zeros_like(q)
    peak = float(voigt_profile(0.0, sigma, gamma))
    if not np.isfinite(peak) or peak <= 0.0:
        return np.zeros_like(q)
    return A * voigt_profile(q - Q0, sigma, gamma) / peak


def voigt_fwhm(FWHM: float, FWHM_L: float) -> float:
    """Observed total FWHM of a Voigt profile from its two components.

    Olivero & Longbothum (1977) approximation, accurate to ~0.02 % over the
    whole Gauss→Lorentz range::

        f_V ≈ 0.5346·f_L + sqrt(0.2166·f_L² + f_G²)
    """
    fG, fL = max(float(FWHM), 0.0), max(float(FWHM_L), 0.0)
    return float(0.5346 * fL + np.sqrt(0.2166 * fL * fL + fG * fG))


def lognormal_peak(q: np.ndarray, A: float, Q0: float, FWHM: float) -> np.ndarray:
    """Log-normal peak with mode at Q0, height A at the mode, approximate FWHM.

    The log-normal is defined for q > 0.  For Q0 ≤ 0 or non-positive q
    values the function returns zero to avoid numerical issues.

    The height is fixed analytically: the log-normal density at its mode is
    ``exp(-σ²/2) / (Q0·σ·√(2π))``, so the curve is the density divided by
    that value times A.  It used to be divided by the largest value on the
    supplied q grid, which scaled a tail up to full height whenever the mode
    lay outside the evaluated window and disagreed with :func:`peak_area`.
    """
    q = np.asarray(q, dtype=float)
    out = np.zeros_like(q)
    if Q0 <= 0 or FWHM <= 0:
        return out
    # Relate sigma_ln to FWHM numerically: FWHM of log-normal in q-space.
    # For a log-normal with log-space sigma σ_ln, FWHM ≈ mode*(exp(σ_ln*√(2ln2)) − exp(−σ_ln*√(2ln2)))
    # We solve this implicitly via a Newton step approximation.
    # Good approximation valid for σ_ln < 1: FWHM ≈ Q0 * 2*sinh(σ_ln * √(2ln2))
    # => σ_ln ≈ arcsinh(FWHM / (2*Q0)) / √(2ln2)
    try:
        sigma_ln = float(np.arcsinh(FWHM / (2.0 * Q0)) / np.sqrt(2.0 * _LN2))
    except Exception:
        return out
    if sigma_ln <= 0:
        return out
    # Log-normal mode = exp(mu - sigma_ln^2), so mu = ln(Q0) + sigma_ln^2
    mu = np.log(Q0) + sigma_ln ** 2
    pos = q > 0
    # density(q) / density(Q0) = (Q0/q) · exp(−½((ln q − μ)/σ)² + σ²/2)
    out[pos] = A * (Q0 / q[pos]) * np.exp(
        -0.5 * ((np.log(q[pos]) - mu) / sigma_ln) ** 2 + 0.5 * sigma_ln ** 2)
    return out


def eval_peak(q: np.ndarray, shape: str, params: Dict) -> np.ndarray:
    """Evaluate a single peak on q from a parameter dict."""
    A, Q0, FWHM = float(params["A"]), float(params["Q0"]), float(params["FWHM"])
    if shape == "Gauss":
        return gauss_peak(q, A, Q0, FWHM)
    elif shape == "Lorentz":
        return lorentz_peak(q, A, Q0, FWHM)
    elif shape == "Pseudo-Voigt":
        return pseudo_voigt_peak(q, A, Q0, FWHM, float(params.get("eta", 0.5)))
    elif shape == "Voigt":
        return voigt_peak(q, A, Q0, FWHM, float(params.get("FWHM_L", 0.0)))
    elif shape == "LogNormal":
        return lognormal_peak(q, A, Q0, FWHM)
    raise ValueError(f"Unknown peak shape: {shape!r}")


# ---------------------------------------------------------------------------
# Analytic peak derivatives (for the fit Jacobian)
# ---------------------------------------------------------------------------
#
# Gauss, Lorentz and Pseudo-Voigt are elementary closed forms, so their partial
# derivatives w.r.t. each parameter are exact and cheap.  Supplying them to
# curve_fit removes the N_params+1 model evaluations scipy spends per iteration
# estimating the Jacobian by finite differences.  LogNormal and Voigt have no
# analytic derivative here; those peaks stay on the finite-difference path
# (see PEAK_SHAPES_WITH_JAC).

#: Peak shapes with an analytic derivative available.  A fit whose peaks are all
#: in this set uses an analytic Jacobian; any LogNormal peak drops the whole fit
#: back to scipy's finite-difference Jacobian.
PEAK_SHAPES_WITH_JAC: frozenset = frozenset({"Gauss", "Lorentz", "Pseudo-Voigt"})


def _gauss_peak_derivs(q, A, Q0, FWHM):
    """Partial derivatives of :func:`gauss_peak` → dict keyed by param name."""
    g, dg_c, dg_s = _ps.gaussian_derivs(q - Q0, FWHM / _ps.FWHM_PER_SIGMA)
    # σ = FWHM / FWHM_PER_SIGMA, so ∂/∂FWHM = ∂/∂σ / FWHM_PER_SIGMA
    return {"A": g, "Q0": A * dg_c, "FWHM": A * dg_s / _ps.FWHM_PER_SIGMA}


def _lorentz_peak_derivs(q, A, Q0, FWHM):
    """Partial derivatives of :func:`lorentz_peak` → dict keyed by param name."""
    lor, dl_c, dl_h = _ps.lorentzian_derivs(q - Q0, FWHM / 2.0)
    # HWHM = FWHM / 2, so ∂/∂FWHM = ½ ∂/∂HWHM
    return {"A": lor, "Q0": A * dl_c, "FWHM": A * dl_h * 0.5}


def eval_peak_derivs(q: np.ndarray, shape: str, params: Dict) -> Dict[str, np.ndarray]:
    """Analytic partial derivatives of one peak, keyed by parameter name.

    Only defined for the shapes in :data:`PEAK_SHAPES_WITH_JAC`; raises
    ``KeyError`` for LogNormal and Voigt (no analytic derivative coded),
    signalling the caller to fall back to finite differences.
    """
    A, Q0, FWHM = float(params["A"]), float(params["Q0"]), float(params["FWHM"])
    if shape == "Gauss":
        return _gauss_peak_derivs(q, A, Q0, FWHM)
    if shape == "Lorentz":
        return _lorentz_peak_derivs(q, A, Q0, FWHM)
    if shape == "Pseudo-Voigt":
        eta = float(np.clip(params.get("eta", 0.5), 0.0, 1.0))
        dl = _lorentz_peak_derivs(q, A, Q0, FWHM)
        dg = _gauss_peak_derivs(q, A, Q0, FWHM)
        d = {k: eta * dl[k] + (1.0 - eta) * dg[k] for k in ("A", "Q0", "FWHM")}
        # d/deta = Lorentz − Gauss
        d["eta"] = lorentz_peak(q, A, Q0, FWHM) - gauss_peak(q, A, Q0, FWHM)
        return d
    raise KeyError(f"No analytic derivative for peak shape {shape!r}")


# Closed-form integrals of the supported peak shapes (∫ peak(q) dq from
# −∞ to +∞, in the same units as I·Q — typically cm⁻¹·Å⁻¹).
#
#   Gauss   : A·FWHM·√(π/(4·ln2))      = A·FWHM·_GAUSS_AREA_K
#   Lorentz : A·FWHM·π/2               = A·FWHM·_LORENTZ_AREA_K
#   PVoigt  : A·FWHM·(η·π/2 + (1−η)·√(π/(4·ln2)))
#   LogNorm : A·Q0·σ_ln·√(2π)·exp(σ_ln²/2)
#             where σ_ln = arcsinh(FWHM/(2·Q0))/√(2·ln2)
#             (because the GUI normalises the curve so height-at-mode = A)
_GAUSS_AREA_K   = float(np.sqrt(np.pi / (4.0 * _LN2)))    # ≈ 1.0644670
_LORENTZ_AREA_K = float(np.pi / 2.0)                       # ≈ 1.5707963


def peak_area(shape: str, params: Dict) -> float:
    """Return the analytic integral of one peak (area under the curve).

    Parameters
    ----------
    shape : str
        One of ``PEAK_SHAPES``.
    params : dict
        Either the GUI nested form ``{name: {"value": x, ...}}`` or the
        flat form ``{name: x}``.  Required keys: ``A``, ``Q0``, ``FWHM``
        plus ``eta`` for Pseudo-Voigt.

    Returns
    -------
    float
        Area in (intensity-units · Å⁻¹).  Returns NaN if the parameters are
        non-physical (e.g. LogNormal with Q0 ≤ 0).
    """
    def _v(name, default=None):
        if name not in params:
            return default
        v = params[name]
        return float(v["value"]) if isinstance(v, dict) else float(v)

    A    = _v("A",    0.0)
    Q0   = _v("Q0",   0.0)
    FWHM = _v("FWHM", 0.0)
    if not (np.isfinite(A) and np.isfinite(FWHM)) or FWHM <= 0:
        return float("nan")

    if shape == "Gauss":
        return A * FWHM * _GAUSS_AREA_K
    if shape == "Lorentz":
        return A * FWHM * _LORENTZ_AREA_K
    if shape == "Pseudo-Voigt":
        eta = float(np.clip(_v("eta", 0.5), 0.0, 1.0))
        K   = eta * _LORENTZ_AREA_K + (1.0 - eta) * _GAUSS_AREA_K
        return A * FWHM * K
    if shape == "Voigt":
        # voigt_profile is unit-area, so a height-A profile has area
        # A / voigt_profile(0, sigma, gamma).
        from scipy.special import voigt_profile
        sigma = FWHM / (2.0 * np.sqrt(2.0 * _LN2))
        gamma = max(_v("FWHM_L", 0.0), 0.0) / 2.0
        peak  = float(voigt_profile(0.0, sigma, gamma))
        return A / peak if peak > 0 else float("nan")
    if shape == "LogNormal":
        if not np.isfinite(Q0) or Q0 <= 0:
            return float("nan")
        sigma_ln = float(np.arcsinh(FWHM / (2.0 * Q0)) / np.sqrt(2.0 * _LN2))
        if sigma_ln <= 0:
            return float("nan")
        return A * Q0 * sigma_ln * np.sqrt(2.0 * np.pi) * np.exp(0.5 * sigma_ln ** 2)
    raise ValueError(f"Unknown peak shape: {shape!r}")


def peak_area_std(shape: str, params: Dict, params_std: Dict) -> float:
    """Linearised 1-σ uncertainty on ``peak_area`` (error propagation).

    Treats the per-parameter uncertainties as independent (no covariances) —
    the same simplification already used elsewhere in this module when the
    GUI presents fit results.

    Parameters
    ----------
    shape : str
        Peak shape name.
    params : dict
        Parameter dict (GUI or flat form), as for ``peak_area``.
    params_std : dict
        Per-parameter standard deviations, ``{name: float}``.  Missing or
        non-finite entries contribute zero variance.

    Returns
    -------
    float
        1-σ uncertainty on the area, or NaN if the area itself is NaN.
    """
    def _v(name, default=0.0):
        if name not in params:
            return default
        v = params[name]
        return float(v["value"]) if isinstance(v, dict) else float(v)

    def _s(name):
        v = params_std.get(name, 0.0) if params_std else 0.0
        try:
            v = float(v)
        except (TypeError, ValueError):
            return 0.0
        return v if np.isfinite(v) and v > 0 else 0.0

    A      = _v("A")
    Q0     = _v("Q0")
    FWHM   = _v("FWHM")
    sA     = _s("A")
    sFWHM  = _s("FWHM")
    if not (np.isfinite(A) and np.isfinite(FWHM)) or FWHM <= 0:
        return float("nan")

    if shape == "Gauss":
        # area = A * FWHM * K  →  σ² = (FWHM·K·σ_A)² + (A·K·σ_FWHM)²
        K = _GAUSS_AREA_K
        return float(np.sqrt((FWHM * K * sA) ** 2 + (A * K * sFWHM) ** 2))
    if shape == "Lorentz":
        K = _LORENTZ_AREA_K
        return float(np.sqrt((FWHM * K * sA) ** 2 + (A * K * sFWHM) ** 2))
    if shape == "Pseudo-Voigt":
        eta  = float(np.clip(_v("eta", 0.5), 0.0, 1.0))
        sEta = _s("eta")
        K    = eta * _LORENTZ_AREA_K + (1.0 - eta) * _GAUSS_AREA_K
        dK_deta = _LORENTZ_AREA_K - _GAUSS_AREA_K
        var = (FWHM * K * sA) ** 2 + (A * K * sFWHM) ** 2 \
            + (A * FWHM * dK_deta * sEta) ** 2
        return float(np.sqrt(var))
    if shape == "Voigt":
        # area = A / V(0; sigma, gamma).  Propagate A and both widths by
        # central differences on the two width parameters — the closed-form
        # derivative of the Faddeeva function buys nothing here.
        fL   = max(_v("FWHM_L", 0.0), 0.0)
        sfL  = _s("FWHM_L")
        base = peak_area("Voigt", {"A": A, "Q0": Q0, "FWHM": FWHM, "FWHM_L": fL})
        if not np.isfinite(base):
            return float("nan")
        # area ∝ A exactly, so ∂area/∂A = area/A.
        var = (base / A * sA) ** 2 if A != 0 else 0.0
        for nm, val, sv in (("FWHM", FWHM, sFWHM), ("FWHM_L", fL, sfL)):
            if sv <= 0:
                continue
            h = max(1e-4 * max(abs(val), 1e-6), 1e-12)
            lo_val = max(val - h, 0.0)
            span = (val + h) - lo_val
            pr = {"A": A, "Q0": Q0, "FWHM": FWHM, "FWHM_L": fL}
            pr[nm] = val + h
            up = peak_area("Voigt", pr)
            pr[nm] = lo_val
            dn = peak_area("Voigt", pr)
            if np.isfinite(up) and np.isfinite(dn) and span > 0:
                var += ((up - dn) / span * sv) ** 2
        return float(np.sqrt(var))
    if shape == "LogNormal":
        sQ0 = _s("Q0")
        if not np.isfinite(Q0) or Q0 <= 0:
            return float("nan")
        # area(A, Q0, FWHM) = A · Q0 · σ_ln · √(2π) · exp(σ_ln²/2)
        # with σ_ln = arcsinh(u)/√(2·ln2),  u = FWHM/(2·Q0).
        s2ln2   = float(np.sqrt(2.0 * _LN2))
        u       = FWHM / (2.0 * Q0)
        sigma_ln = float(np.arcsinh(u) / s2ln2)
        if sigma_ln <= 0:
            return float("nan")
        # ∂σ_ln/∂u = 1 / (√(1+u²)·√(2·ln2))
        dsigma_du = 1.0 / (np.sqrt(1.0 + u * u) * s2ln2)
        # ∂u/∂FWHM = 1/(2·Q0);  ∂u/∂Q0 = −FWHM/(2·Q0²)
        # Let f(σ) = σ·exp(σ²/2); f'(σ) = (1 + σ²)·exp(σ²/2)
        f       = sigma_ln * np.exp(0.5 * sigma_ln ** 2)
        df      = (1.0 + sigma_ln ** 2) * np.exp(0.5 * sigma_ln ** 2)
        s2pi    = np.sqrt(2.0 * np.pi)
        dA_dA    = Q0 * f * s2pi
        # ∂area/∂FWHM = A·Q0·√(2π)·df·dσ/du·∂u/∂FWHM
        dA_dFWHM = A * Q0 * s2pi * df * dsigma_du * (1.0 / (2.0 * Q0))
        # ∂area/∂Q0  = A·√(2π)·[f + Q0·df·dσ/du·∂u/∂Q0]
        dA_dQ0   = A * s2pi * (f + Q0 * df * dsigma_du * (-FWHM / (2.0 * Q0 ** 2)))
        var = (dA_dA * sA) ** 2 + (dA_dFWHM * sFWHM) ** 2 + (dA_dQ0 * sQ0) ** 2
        return float(np.sqrt(var))
    raise ValueError(f"Unknown peak shape: {shape!r}")


# ===========================================================================
# Background functions
# ===========================================================================

def eval_background(q: np.ndarray, bg_shape: str, coeffs: List[float]) -> np.ndarray:
    """Evaluate polynomial background on q."""
    q = np.asarray(q, dtype=float)
    n = _BG_NCOEFFS[bg_shape]
    coeffs = list(coeffs)[:n]
    result = np.zeros_like(q)
    for i, c in enumerate(coeffs):
        result += float(c) * q ** i
    return result


def bg_param_names(bg_shape: str) -> List[str]:
    """Return the parameter names for the given background shape."""
    if bg_shape in BG_ADAPTIVE:
        return list(_BG_ADAPTIVE_PARAMS[bg_shape].keys())
    return [f"bg{i}" for i in range(_BG_NCOEFFS[bg_shape])]


# ===========================================================================
# Adaptive (data-driven) background functions
# ===========================================================================

def snip_background(I: np.ndarray, half_width_frac: float) -> np.ndarray:
    """SNIP background estimation via iterative peak-clipping.

    The Statistics-sensitive Non-linear Iterative Peak-clipping (SNIP)
    algorithm iteratively replaces each point with the average of its
    neighbours at increasing separation, clipping from above so that
    peaks are progressively removed while the underlying background is
    retained.  It is the standard background estimator for XRD/powder
    diffraction and is particularly robust for data with many narrow
    peaks sitting on a slowly-varying continuum.

    Parameters
    ----------
    I : array_like
        Intensity values (1-D, linear scale).
    half_width_frac : float
        Maximum clip half-width expressed as a fraction of the data
        length.  For *n* data points the algorithm iterates p from 1 to
        ``max(2, int(half_width_frac * n))``.
    """
    I = np.asarray(I, float)
    n = len(I)
    hw = max(2, int(half_width_frac * n))
    bg = I.copy()
    for p in range(1, hw + 1):
        left           = np.empty_like(bg)
        right          = np.empty_like(bg)
        left[:p]       = bg[:p]
        left[p:]       = bg[:-p]
        right[:-p]     = bg[p:]
        right[-p:]     = bg[-p:]
        avg            = 0.5 * (left + right)
        bg             = np.minimum(bg, avg)
    return bg


def rolling_quantile_background(
    q: np.ndarray,
    I: np.ndarray,
    window_frac: float,
    quantile: float,
) -> np.ndarray:
    """Estimate background as a rolling low-quantile spline (Watier method).

    1. Apply ``scipy.ndimage.percentile_filter`` with a window of
       ``window_frac × n`` points and the given *quantile* (0 = minimum).
    2. Fit a ``CubicSpline`` through the resulting anchor points.

    Parameters
    ----------
    q, I : array_like
        Scattering vector and intensity (1-D).
    window_frac : float
        Rolling window width as a fraction of the data length.
    quantile : float
        Quantile fraction in [0, 0.5).  0 = rolling minimum.
    """
    from scipy.interpolate import CubicSpline
    from scipy.ndimage import percentile_filter

    q = np.asarray(q, float)
    I = np.asarray(I, float)
    n = len(I)
    window_pts = max(3, int(window_frac * n))
    if window_pts % 2 == 0:
        window_pts += 1          # percentile_filter works best with odd size
    pct = float(np.clip(quantile * 100.0, 0.0, 100.0))
    anchors = percentile_filter(I, pct, size=window_pts)
    # Prevent the spline from exceeding the actual data
    anchors = np.clip(anchors, I.min(), I.max())
    return CubicSpline(q, anchors)(q)


def rolling_ball_background(I: np.ndarray, radius_frac: float) -> np.ndarray:
    """Estimate background via morphological rolling-ball (erosion + dilation).

    Equivalent to rolling a ball of given radius along the underside of the
    spectrum.  Implemented as a grey erosion followed by grey dilation with a
    flat structuring element of size ``2*r+1`` where *r* = ``radius_frac × n``.

    Parameters
    ----------
    I : array_like
        Intensity values (1-D, linear scale).
    radius_frac : float
        Ball radius as a fraction of the data length.
    """
    from scipy.ndimage import grey_dilation, grey_erosion

    I = np.asarray(I, float)
    r = max(1, int(radius_frac * len(I)))
    size = 2 * r + 1
    eroded = grey_erosion(I,  size=size)
    return   grey_dilation(eroded, size=size)


def compute_adaptive_background(
    q: np.ndarray,
    I: np.ndarray,
    bg_shape: str,
    bg_params: Dict,
) -> np.ndarray:
    """Dispatch to the requested adaptive background algorithm.

    Parameters
    ----------
    q, I : array_like
        Scattering vector and intensity within the fit range.
    bg_shape : str
        One of the names in ``BG_ADAPTIVE``.
    bg_params : dict
        Parameter dict as returned by ``default_bg_params()`` or the GUI,
        e.g. ``{"half_width": {"value": 0.10}}``.

    Returns
    -------
    np.ndarray
        Background curve on the same grid as *q*.
    """
    q = np.asarray(q, float)
    I = np.asarray(I, float)
    if bg_shape == "SNIP":
        hw = float(bg_params.get("half_width", {}).get("value", 0.10))
        return snip_background(I, hw)
    if bg_shape == "Rolling Quantile Spline":
        win = float(bg_params.get("window",   {}).get("value", 0.12))
        qu  = float(bg_params.get("quantile", {}).get("value", 0.10))
        return rolling_quantile_background(q, I, win, qu)
    if bg_shape == "Rolling Ball":
        rad = float(bg_params.get("radius", {}).get("value", 0.10))
        return rolling_ball_background(I, rad)
    raise ValueError(f"Not an adaptive background: {bg_shape!r}")


def _adaptive_background_on_finite(
    q: np.ndarray,
    I: np.ndarray,
    bg_shape: str,
    bg_params: Dict,
) -> np.ndarray:
    """:func:`compute_adaptive_background` over the finite points only.

    The adaptive algorithms (SNIP, rolling ball, rolling-quantile spline)
    propagate a single NaN across a window, or raise from the spline fit, so
    one bad point used to abort the whole fit with "Residuals are not
    finite".  The background is computed on the points with finite q > 0 and
    finite I, and is NaN elsewhere — for clean data this is the same call as
    before.
    """
    q = np.asarray(q, float)
    I = np.asarray(I, float)
    ok = np.isfinite(q) & np.isfinite(I) & (q > 0)
    out = np.full_like(I, np.nan)
    if np.count_nonzero(ok) < 3:
        return out
    if np.all(ok):
        return np.asarray(compute_adaptive_background(q, I, bg_shape, bg_params), float)
    out[ok] = compute_adaptive_background(q[ok], I[ok], bg_shape, bg_params)
    return out


# ===========================================================================
# Default state helpers
# ===========================================================================

def default_bg_params(bg_shape: str) -> Dict:
    """Return a fresh background params dict for bg_shape.

    For polynomial shapes the dict follows the standard GUI format::

        {name: {"value": float, "fit": bool, "lo": float|None, "hi": float|None}}

    For adaptive shapes only ``"value"`` is stored (no Fit?/lo/hi)::

        {name: {"value": float}}
    """
    if bg_shape in BG_ADAPTIVE:
        return {
            name: {"value": info["value"]}
            for name, info in _BG_ADAPTIVE_PARAMS[bg_shape].items()
        }
    names = bg_param_names(bg_shape)
    return {
        name: {
            "value": _PARAM_DEFAULTS[name]["value"],
            "fit":   True,
            "lo":    _PARAM_DEFAULTS[name]["lo"],
            "hi":    _PARAM_DEFAULTS[name]["hi"],
        }
        for name in names
    }


def default_peak_params(shape: str, Q0: float = 0.1, A: float = 1.0,
                        FWHM: float = 0.01) -> Dict:
    """Return a fresh peak parameter dict with sensible initial guesses."""
    params: Dict = {
        "shape": shape,
        "A":     {"value": max(A, 1e-30),  "fit": True, "lo": 0.0,  "hi": None},
        "Q0":    {"value": Q0,             "fit": True, "lo": 0.0,  "hi": None},
        "FWHM":  {"value": max(FWHM, 1e-6),"fit": True, "lo": 1e-6, "hi": None},
    }
    if shape == "Pseudo-Voigt":
        params["eta"] = {"value": 0.5, "fit": True, "lo": 0.0, "hi": 1.0}
    if shape == "Voigt":
        params["FWHM_L"] = {"value": max(FWHM, 1e-6), "fit": True,
                            "lo": 0.0, "hi": None}
    return params


# ===========================================================================
# Peak finder
# ===========================================================================

def find_peaks_in_data(
    q: np.ndarray,
    I: np.ndarray,
    prominence_frac: float = 0.05,
    min_fwhm: float = 0.001,
    max_fwhm: float = 0.5,
    min_distance: float = 0.005,
    sg_window_frac: float = 0.15,
    default_shape: str = "Gauss",
) -> List[Dict]:
    """Identify peaks in I(q) data above a smooth background.

    Parameters
    ----------
    q, I : array
        Scattering vector (Å⁻¹) and intensity.  Must be 1-D and already
        sorted in ascending q order.
    prominence_frac : float
        Minimum peak prominence expressed as a fraction of (max − min) of I.
    min_fwhm, max_fwhm : float
        FWHM bounds in Å⁻¹.  Peaks narrower than *min_fwhm* or wider than
        *max_fwhm* are discarded.
    min_distance : float
        Minimum separation between adjacent peaks in Å⁻¹.
    sg_window_frac : float
        Savitzky-Golay baseline window as a fraction of len(q).  Larger
        values → smoother baseline.
    default_shape : str
        Peak shape assigned to every found peak.

    Returns
    -------
    list of dict
        Each dict has keys ``shape``, ``A``, ``Q0``, ``FWHM``, plus ``eta``
        for Pseudo-Voigt.  Suitable as input to ``default_peak_params``.
    """
    q = np.asarray(q, dtype=float)
    I = np.asarray(I, dtype=float)
    n = len(q)
    if n < 10:
        return []

    # ── 1. Savitzky-Golay baseline ────────────────────────────────────────
    sg_win = max(5, int(sg_window_frac * n))
    if sg_win % 2 == 0:
        sg_win += 1           # must be odd
    sg_win = min(sg_win, n if n % 2 == 1 else n - 1)
    try:
        baseline = signal.savgol_filter(I, window_length=sg_win, polyorder=3)
    except Exception:
        baseline = np.zeros_like(I)
    I_sub = I - baseline

    # ── 2. Convert physical params → sample-space params ─────────────────
    q_span = float(q[-1] - q[0])
    q_per_sample = q_span / max(n - 1, 1)
    min_width_samples = max(1, min_fwhm / q_per_sample)
    max_width_samples = max(min_width_samples + 1, max_fwhm / q_per_sample)
    min_dist_samples  = max(1, int(min_distance / q_per_sample))
    prominence_abs    = prominence_frac * (float(I.max()) - float(I.min()))

    # ── 3. Find peaks ─────────────────────────────────────────────────────
    try:
        peak_indices, props = signal.find_peaks(
            I_sub,
            prominence=max(prominence_abs, 0.0),
            width=(min_width_samples, max_width_samples),
            distance=min_dist_samples,
        )
    except Exception:
        return []

    # ── 4. Convert results back to physical units ─────────────────────────
    results: List[Dict] = []
    widths_samples = props.get("widths", np.ones(len(peak_indices)))
    for idx, w_s in zip(peak_indices, widths_samples):
        q0   = float(q[idx])
        amp  = max(float(I[idx] - baseline[idx]), 1e-30)
        fwhm = float(w_s * q_per_sample)
        fwhm = float(np.clip(fwhm, min_fwhm, max_fwhm))
        results.append(default_peak_params(default_shape, Q0=q0, A=amp, FWHM=fwhm))

    return results


# ===========================================================================
# Full model evaluation
# ===========================================================================

def eval_model(
    q: np.ndarray,
    bg_shape: str,
    bg_params: Dict,
    peaks: List[Dict],
    I: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Evaluate the full model (background + all peaks) on q.

    Parameters are provided as nested dicts (GUI representation) with
    ``{'value': float, 'fit': bool, 'lo': ..., 'hi': ...}`` sub-dicts.

    For adaptive background shapes (*bg_shape* in ``BG_ADAPTIVE``) the raw
    intensity array *I* must be supplied so that the background can be
    computed from the data.
    """
    q = np.asarray(q, dtype=float)
    # Background
    if bg_shape in BG_ADAPTIVE:
        if I is None:
            raise ValueError(
                f"eval_model: I (intensity) must be provided for adaptive "
                f"background '{bg_shape}'."
            )
        result = _adaptive_background_on_finite(q, np.asarray(I, float), bg_shape, bg_params)
    else:
        coeffs = [float(bg_params[n]["value"]) for n in bg_param_names(bg_shape)]
        result = eval_background(q, bg_shape, coeffs)
    # Peaks
    for peak in peaks:
        shape = peak["shape"]
        p = {k: float(peak[k]["value"]) for k in _PEAK_PARAM_NAMES[shape]
             if k in peak}
        result += eval_peak(q, shape, p)
    return result



def eval_model_components(
    q: np.ndarray,
    bg_shape: str,
    bg_params: Dict,
    peaks: List[Dict],
    I: Optional[np.ndarray] = None,
    fit_range: Optional[Tuple[float, float]] = None,
) -> Tuple[Optional[np.ndarray], Optional[np.ndarray], List[np.ndarray]]:
    """Background, total model and each peak on *q*, as the WAXS panel draws them.

    Returns ``(I_model, I_bg, peak_curves)``; ``(None, None, [])`` when an
    adaptive background is requested without the intensity *I*.

    An adaptive background depends on the window it is computed from (up to
    ~6 % at its edges). The fit computes it from the data inside the fit range
    only, so with *fit_range* given the background inside the range is
    computed the same way, and outside it from the whole curve. Moved out of
    the WAXS panel in December 2026 (review section F).
    """
    q = np.asarray(q, dtype=float)
    if bg_shape in BG_ADAPTIVE:
        if I is None:
            return None, None, []
        I = np.asarray(I, dtype=float)
        I_bg = compute_adaptive_background(q, I, bg_shape, bg_params)
        if fit_range is not None and fit_range[0] is not None:
            qmin, qmax = fit_range
            inside = ((q >= qmin) & (q <= qmax) & np.isfinite(I)
                      & np.isfinite(q) & (q > 0))
            if inside.sum() >= 3:
                I_bg = np.asarray(I_bg, float).copy()
                I_bg[inside] = compute_adaptive_background(
                    q[inside], I[inside], bg_shape, bg_params)
    else:
        names = bg_param_names(bg_shape)
        coeffs = [float(bg_params[n]["value"]) for n in names if n in bg_params]
        I_bg = eval_background(q, bg_shape, coeffs)

    I_model = np.array(I_bg, dtype=float, copy=True)
    peak_curves = []
    for peak in peaks:
        shape = peak["shape"]
        pnames = _PEAK_PARAM_NAMES.get(shape, [])
        pvals = {pn: float(peak[pn]["value"]) for pn in pnames if pn in peak}
        I_pk = eval_peak(q, shape, pvals)
        I_model += I_pk
        peak_curves.append(I_pk)
    return I_model, I_bg, peak_curves

# ===========================================================================
# Q0 pre-search helpers
# ===========================================================================

def cross_corr_q_shift(
    q: np.ndarray,
    I_data: np.ndarray,
    I_model: np.ndarray,
    max_shift: float = 0.05,
) -> float:
    """Estimate a global Q-shift between data peaks and the current model.

    The data and model are interpolated onto a uniform Q grid, mean-centred,
    and cross-correlated via FFT.  The lag at the cross-correlation maximum
    (within ±*max_shift* Å⁻¹) is returned as the estimated shift.

    Parameters
    ----------
    q : ndarray
        Q values (Å⁻¹) — may be non-uniform.
    I_data : ndarray
        Measured intensities on *q*.
    I_model : ndarray
        Current model intensities on *q*.
    max_shift : float
        Maximum shift to search (Å⁻¹).  Lags outside this range are ignored.

    Returns
    -------
    float
        Estimated shift in Å⁻¹.  Adding this value to all Q0 starting
        parameters aligns the model peaks with the data peaks.
        Returns 0.0 if the shift cannot be determined reliably.
    """
    q       = np.asarray(q,       float)
    I_data  = np.asarray(I_data,  float)
    I_model = np.asarray(I_model, float)
    n = len(q)
    if n < 8:
        return 0.0

    # Re-grid onto a uniform Q axis so FFT lag → physical Q shift
    q_uniform = np.linspace(q[0], q[-1], n)
    dq        = float(q_uniform[1] - q_uniform[0])
    if dq <= 0:
        return 0.0

    d = np.interp(q_uniform, q, I_data)
    m = np.interp(q_uniform, q, I_model)

    # Mean-centre (removes DC offset that can dominate correlation)
    d = d - d.mean()
    m = m - m.mean()

    # FFT cross-correlation: cc[k] = Σ d[i] · m[i−k]
    cc = np.real(np.fft.irfft(np.fft.rfft(d) * np.conj(np.fft.rfft(m)), n=n))

    # Lag axis: element k corresponds to shift = k*dq for k in [0, n/2),
    # and shift = (k-n)*dq for k in [n/2, n).  np.fft.fftfreq gives this.
    lags = np.fft.fftfreq(n) * (n * dq)  # Å⁻¹

    mask = np.abs(lags) <= max_shift
    if not mask.any():
        return 0.0

    best_shift = float(lags[mask][np.argmax(cc[mask])])
    return best_shift


def presearch_q0_per_peak(
    q: np.ndarray,
    I: np.ndarray,
    bg_shape: str,
    bg_params: Dict,
    peaks: List[Dict],
    search_window: float = 0.05,
    n_steps: int = 50,
) -> List[Dict]:
    """Refine Q0 starting values by an independent brute-force grid scan.

    For each peak *i*, Q0 is scanned over
    ``[Q0_i − search_window, Q0_i + search_window]`` in *n_steps* steps while
    all other peaks and the background are held fixed.  The trial Q0 that
    minimises the total sum-of-squares residual against *I* is adopted as the
    new Q0 starting value.

    Peaks whose ``Q0['fit']`` flag is False are skipped — their Q0 is left
    untouched so the user's locked starting value is honoured.

    Parameters
    ----------
    q, I : ndarray
        Q values and intensities in the fit range.
    bg_shape : str
        Background shape name (polynomial or adaptive).
    bg_params : dict
        Background parameter dict (GUI-format, from ``_get_bg_params()``).
    peaks : list of dict
        Peak parameter dicts in GUI format (from ``_get_peaks()``).
    search_window : float
        Half-width of the scan range in Å⁻¹.
    n_steps : int
        Number of trial Q0 values per peak.

    Returns
    -------
    list of dict
        Deep-copied peak dicts with updated Q0 ``'value'`` fields.
        The input ``peaks`` list is never modified.
    """
    import copy as _copy

    q = np.asarray(q, float)
    I = np.asarray(I, float)

    # Deep copy so we never mutate the caller's list
    updated = _copy.deepcopy(peaks)

    for i in range(len(updated)):
        # Honour the per-peak Fit? flag for Q0 — skip locked peaks entirely.
        if not bool(updated[i].get("Q0", {}).get("fit", True)):
            continue
        q0_center = float(updated[i]["Q0"]["value"])
        q0_trials = np.linspace(
            q0_center - search_window,
            q0_center + search_window,
            max(int(n_steps), 2),
        )
        q0_trials = q0_trials[q0_trials > 0]
        if len(q0_trials) == 0:
            continue

        best_ss = np.inf
        best_q0 = q0_center

        for q0_trial in q0_trials:
            # Modify Q0 of peak i in-place in the working copy; all others unchanged
            updated[i]["Q0"]["value"] = float(q0_trial)
            I_model = eval_model(q, bg_shape, bg_params, updated, I=I)
            ss = float(np.sum((I - I_model) ** 2))
            if ss < best_ss:
                best_ss = ss
                best_q0 = q0_trial

        # Lock in the best Q0 for this peak before moving to the next
        updated[i]["Q0"]["value"] = float(best_q0)

    return updated


# ===========================================================================
# Fit engine
# ===========================================================================

#: What ``chi2`` / ``reduced_chi2`` measure for each ``weight_mode``.
_CHI2_WEIGHTING = {
    "standard": "chi-squared: residuals divided by the uncertainty dI "
                "(measured, or estimated from the data)",
    "equal": "unweighted: sum of squared differences (I - model)^2, intensity^2 units",
    "relative": "relative: residuals divided by dI/I (or 1/I without dI)",
}


def _chi2_weighting(weight_mode: str, has_dI: bool) -> str:
    """Plain-language statement of what the fit's χ² is for *weight_mode*."""
    if weight_mode == "standard" and not has_dI:
        return "unweighted: no uncertainties, sum of squared differences (I - model)^2"
    return _CHI2_WEIGHTING[weight_mode]


#: Public name: savers record this next to a stored χ² (``chi2_weighting``).
describe_chi2_weighting = _chi2_weighting


class WAXSPeakFitModel:
    """Fit engine for WAXS peak fitting.

    Parameters
    ----------
    bg_shape : str
        One of ``BG_SHAPES``.
    peaks : list of dict
        Each dict from ``default_peak_params()`` / GUI state.
    no_limits : bool
        When True, fitting is unconstrained (bounds ignored).
    """

    def __init__(
        self,
        bg_shape: str,
        peaks: List[Dict],
        no_limits: bool = False,
    ):
        self.bg_shape   = bg_shape
        self.peaks      = peaks          # list of param dicts (shape + per-param sub-dicts)
        self.no_limits  = no_limits

        # When on (default), fit() supplies curve_fit an analytic Jacobian
        # instead of finite differences — cheaper per iteration (the FD cost
        # scales with the peak count) and an exact gradient.  Convergence
        # tolerances are unaffected: both paths use 1e-5, see fit().  Only used
        # when every peak shape has an analytic derivative (see
        # PEAK_SHAPES_WITH_JAC); a LogNormal peak or any failure transparently
        # falls back to the finite-difference path, so the fitted result is
        # never worse.  Implementation detail — not serialised.
        self.use_analytic_jacobian = True

    #: Settings deliberately absent from :meth:`to_dict`, each with the reason.
    #: See ``tests/test_config_contract.py`` for the contract this satisfies.
    _NOT_SERIALISED = {
        'use_analytic_jacobian':
            'An implementation detail of how the solver gets its gradient. It '
            'does not change the fitted result, and the fit falls back to '
            'finite differences by itself for any peak shape without one.',
    }

    # ── Parameter vector helpers ──────────────────────────────────────────

    def _build_param_list(self) -> List[Tuple[str, float, bool, Optional[float], Optional[float]]]:
        """Return list of (name_tag, value, fit, lo, hi) for every free/fixed param.

        For adaptive background shapes the background parameters are NOT
        included — the background is pre-computed and captured in the model
        function closure, so curve_fit only optimises the peak parameters.
        """
        items = []
        # Background — polynomial shapes only (adaptive bg is fixed in closure)
        if self.bg_shape not in BG_ADAPTIVE:
            for name in bg_param_names(self.bg_shape):
                pd = self.bg_params[name]
                items.append((f"bg:{name}", float(pd["value"]), bool(pd["fit"]),
                              pd.get("lo"), pd.get("hi")))
        # Peaks
        for i, peak in enumerate(self.peaks):
            shape = peak["shape"]
            for pname in _PEAK_PARAM_NAMES[shape]:
                if pname not in peak:
                    continue
                pd = peak[pname]
                items.append((f"p{i}:{pname}", float(pd["value"]), bool(pd["fit"]),
                              pd.get("lo"), pd.get("hi")))
        return items

    def _pack(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[Tuple]]:
        """Pack GUI state into p0, lb, ub, free_mask for curve_fit."""
        all_params = self._build_param_list()
        p0, lb, ub = [], [], []
        free_tags  = []
        fixed_vals = {}

        for tag, val, fit, lo, hi in all_params:
            if fit:
                p0.append(val)
                lo_v = -np.inf if (self.no_limits or lo is None) else float(lo)
                hi_v =  np.inf if (self.no_limits or hi is None) else float(hi)
                # Guard: swap if limits are accidentally inverted (e.g. negative
                # background coefficients where lo*frac > hi*frac after sign flip).
                if lo_v > hi_v:
                    lo_v, hi_v = hi_v, lo_v
                lb.append(lo_v)
                ub.append(hi_v)
                free_tags.append(tag)
            else:
                fixed_vals[tag] = val

        return np.array(p0), np.array(lb), np.array(ub), free_tags, fixed_vals

    def _make_model_func(self, free_tags, fixed_vals, adaptive_bg=None):
        """Return a callable f(q, *free_params) → I_model.

        Parameters
        ----------
        adaptive_bg : np.ndarray or None
            Pre-computed background array (same length as the q passed to
            curve_fit).  When provided (*bg_shape* in BG_ADAPTIVE) the
            background is constant inside curve_fit — only peak parameters
            are optimised.
        """
        bg_shape    = self.bg_shape
        bg_names    = bg_param_names(bg_shape) if bg_shape not in BG_ADAPTIVE else []
        n_peaks     = len(self.peaks)
        peak_shapes = [p["shape"] for p in self.peaks]
        peak_pnames = [_PEAK_PARAM_NAMES[s] for s in peak_shapes]

        def f(q, *free_vals):
            # Reconstruct full param dict from free + fixed
            full: Dict[str, float] = dict(fixed_vals)
            for tag, v in zip(free_tags, free_vals):
                full[tag] = float(v)

            # Background
            if adaptive_bg is not None:
                result = np.array(adaptive_bg, dtype=float)
            else:
                coeffs = [full[f"bg:{n}"] for n in bg_names]
                result = eval_background(q, bg_shape, coeffs)

            # Peaks
            for i in range(n_peaks):
                shape = peak_shapes[i]
                p = {pn: full[f"p{i}:{pn}"] for pn in peak_pnames[i]}
                result += eval_peak(q, shape, p)
            return result

        return f

    def _can_use_analytic_jac(self) -> bool:
        """True when an analytic Jacobian is available for this fit.

        Requires the flag on and every peak shape to have an analytic
        derivative.  A single LogNormal or Voigt peak (no analytic derivative
        coded) sends the whole fit back to finite differences.
        """
        if not getattr(self, "use_analytic_jacobian", True):
            return False
        return all(p["shape"] in PEAK_SHAPES_WITH_JAC for p in self.peaks)

    def _make_jac_func(self, free_tags, fixed_vals, adaptive_bg=None):
        """Return ``jac(q, *free_params) → (len(q), n_free)`` for curve_fit.

        Column order matches *free_tags* exactly (the order curve_fit passes and
        expects back).  Each free tag is either a polynomial-background
        coefficient (``bg:bg{i}`` → column ``q**i``; adaptive backgrounds carry
        no free params) or a peak parameter (``p{i}:name`` → that peak's analytic
        partial).  Peaks are summed independently, so a peak-parameter column
        depends only on its own peak; fixed params get no column.
        """
        n_peaks     = len(self.peaks)
        peak_shapes = [p["shape"] for p in self.peaks]
        peak_pnames = [_PEAK_PARAM_NAMES[s] for s in peak_shapes]

        def jac(q, *free_vals):
            q = np.asarray(q, dtype=float)
            full: Dict[str, float] = dict(fixed_vals)
            for tag, v in zip(free_tags, free_vals):
                full[tag] = float(v)

            # Per-peak analytic derivative dicts, computed once.
            peak_derivs: List[Dict[str, np.ndarray]] = []
            for i in range(n_peaks):
                p = {pn: full[f"p{i}:{pn}"] for pn in peak_pnames[i]}
                peak_derivs.append(eval_peak_derivs(q, peak_shapes[i], p))

            cols = np.empty((len(q), len(free_tags)), dtype=float)
            for j, tag in enumerate(free_tags):
                if tag.startswith("bg:"):
                    # Polynomial background coefficient bg{i} → ∂/∂c_i = q**i.
                    # Tag is "bg:bg{i}"; the coefficient index is the trailing
                    # integer.  (Not reached for adaptive backgrounds, which are
                    # constant.)
                    idx = int(tag.rsplit("bg", 1)[1])
                    cols[:, j] = q ** idx
                else:
                    # p{i}:name
                    pi, pname = tag[1:].split(":", 1)
                    cols[:, j] = peak_derivs[int(pi)][pname]
            return cols

        return jac

    # ── Public API ────────────────────────────────────────────────────────

    def set_state(self, bg_params: Dict, peaks: List[Dict]):
        """Set the parameter state from GUI dicts."""
        self.bg_params = bg_params
        self.peaks     = peaks

    # ── Serialisation ─────────────────────────────────────────────────────

    def to_dict(self) -> dict:
        """The fit setup as a plain dict: background shape, its parameters, peaks.

        WAXS keeps its parameters in ``{"value": …, "fit": …, "lo": …, "hi": …}``
        dicts already, so this is mostly a deep copy — its job is to be the one
        named place that says *which* pieces constitute the setup, and to make
        the tool answer the same ``to_dict``/``from_dict`` pair as the others.
        Results (fitted values, χ², the background curve) are not included.
        """
        return {
            'bg_shape':  str(self.bg_shape),
            'bg_params': copy.deepcopy(getattr(self, 'bg_params', None)
                                       or default_bg_params(self.bg_shape)),
            'peaks':     copy.deepcopy(self.peaks or []),
            'no_limits': bool(self.no_limits),
        }

    @classmethod
    def from_dict(cls, d: dict) -> 'WAXSPeakFitModel':
        """Rebuild a model from :meth:`to_dict`.

        A missing background shape falls back to the first supported one and a
        missing parameter dict to that shape's defaults, so a partial or older
        file opens with a usable model instead of raising.  Peaks are taken as
        given: they are the user's, and silently dropping one that lacks a key
        would be worse than letting the fitter report it.
        """
        d = d or {}
        bg_shape = str(d.get('bg_shape') or BG_SHAPES[0])
        if bg_shape not in BG_SHAPES:
            log.warning("unknown WAXS background shape %r; using %r",
                        bg_shape, BG_SHAPES[0])
            bg_shape = BG_SHAPES[0]

        model = cls(bg_shape=bg_shape,
                    peaks=copy.deepcopy(d.get('peaks') or []),
                    no_limits=bool(d.get('no_limits', False)))
        model.bg_params = copy.deepcopy(d.get('bg_params')
                                        or default_bg_params(bg_shape))
        return model

    def predict(
        self,
        q: np.ndarray,
        bg_params: Dict,
        peaks: List[Dict],
        I: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """Evaluate model at q without fitting.

        Parameters
        ----------
        I : array_like or None
            Raw intensity data at *q*, required when *bg_shape* is an
            adaptive shape (in ``BG_ADAPTIVE``).
        """
        self.set_state(bg_params, peaks)
        p0, lb, ub, free_tags, fixed_vals = self._pack()

        # Precompute adaptive background if needed
        adaptive_bg = None
        if self.bg_shape in BG_ADAPTIVE:
            if I is None:
                raise ValueError(
                    f"predict(): I (intensity) required for adaptive background '{self.bg_shape}'."
                )
            adaptive_bg = _adaptive_background_on_finite(
                np.asarray(q, float), np.asarray(I, float), self.bg_shape, bg_params
            )

        f = self._make_model_func(free_tags, fixed_vals, adaptive_bg=adaptive_bg)
        return f(np.asarray(q, float), *p0)

    def fit(
        self,
        q: np.ndarray,
        I: np.ndarray,
        dI: Optional[np.ndarray],
        bg_params: Dict,
        peaks: List[Dict],
        weight_mode: str = "standard",
    ) -> Dict:
        """Fit the model to data.

        Parameters
        ----------
        weight_mode : str
            How to weight the least-squares residuals:

            * ``"standard"`` — standard ``1/σ²`` weighting (default).
              Uses the uncertainties *dI*; when *dI* is None they are
              estimated from the data.
            * ``"equal"``    — all points weighted equally (σ_eff = 1).
              Prevents background points with small σ from dominating.
            * ``"relative"`` — relative weighting ``σ_eff = dI / I``.
              Emphasises peaks relative to the smooth background.

        Returns
        -------
        dict with keys:
            success, message, chi2, reduced_chi2, dof,
            weight_mode, chi2_weighting,
            bg_params (updated), peaks (updated),
            bg_params_std, peaks_std,
            I_model, I_bg, residuals

        ``chi2`` and ``reduced_chi2`` are the objective the fit minimised,
        so their meaning follows *weight_mode*: a true χ² only for
        ``"standard"``; a plain sum of squared
        differences (intensity² units) for ``"equal"``; for ``"relative"``,
        residuals divided by ``dI/I``.  The same fit gives very different
        numbers in the three modes — compare them only between fits with the
        same mode.  ``chi2_weighting`` states which one it is.  The
        ``residuals`` array is always (I − model)/dI, whatever the mode, so
        it is comparable across modes.

        Points follow the shared rule of
        :func:`pyirena.core.fit_data.prepare_fit_arrays` (σ ≤ 0 repaired to
        ``|I| × 0.05``, missing σ estimated, I ≤ 0 kept, unsorted or
        duplicated Q sorted and merged). The GUI, batch and API apply it
        first with the user's generated-uncertainty fraction, so for them
        this is a no-op; σ ≤ 0 points used to be dropped on a direct call.
        """
        self.set_state(bg_params, peaks)
        q  = np.asarray(q, float)
        I  = np.asarray(I, float)

        # The shared point/σ rule. q_/I_/dI_ are the fitted points (in Q
        # order); mask selects them in the caller's arrays, and dI_full is
        # the matching per-point σ there, for the full-length residuals.
        from pyirena.core.fit_data import prepare_fit_arrays, residual_sigma
        prep = prepare_fit_arrays(q, I, dI, error_fraction=0.05)
        q_, I_, dI_ = prep.q, prep.intensity, prep.error
        mask = prep.mask.copy()
        dI_full = residual_sigma(I, dI, 0.05, q)
        dI_full[~mask] = np.nan

        if len(q_) < 3:
            return {"success": False, "message": "Too few valid data points."}
        if weight_mode not in _CHI2_WEIGHTING:
            raise ValueError(f"Unknown weight_mode {weight_mode!r}; "
                             f"expected one of {sorted(_CHI2_WEIGHTING)}.")

        # ── Weight selection ─────────────────────────────────────────────
        # absolute_sigma_for_cov controls how covariance is computed:
        #   True  → sigma is taken as true 1-σ measurement uncertainty, so
        #            pcov diagonals are absolute variances of the parameters.
        #   False → sigma is treated as relative weights only; pcov is
        #            rescaled by reduced χ² so parameter stds reflect the
        #            actual residual scatter regardless of σ scale.
        # Only the "standard" mode uses real measurement uncertainties.
        if weight_mode == "equal":
            sigma_ = np.ones_like(I_)
            absolute_sigma_for_cov = False
        elif weight_mode == "relative":
            if np.all(I_ > 0):
                sigma_ = dI_ / np.clip(I_, 1e-30, None)
            else:
                sigma_ = 1.0 / np.clip(I_, 1e-30, None)
            absolute_sigma_for_cov = False
        else:  # "standard"
            sigma_ = dI_
            absolute_sigma_for_cov = True

        # ── Adaptive background pre-computation ──────────────────────────
        adaptive_bg_fit = None   # subset for curve_fit
        adaptive_bg_full = None  # full-array version for _package_result
        if self.bg_shape in BG_ADAPTIVE:
            adaptive_bg_full_arr = _adaptive_background_on_finite(
                q, I, self.bg_shape, bg_params
            )
            adaptive_bg_fit  = adaptive_bg_full_arr[prep.index]
            adaptive_bg_full = adaptive_bg_full_arr

        p0, lb, ub, free_tags, fixed_vals = self._pack()
        if len(p0) == 0:
            # All parameters fixed — just evaluate
            f = self._make_model_func(free_tags, fixed_vals, adaptive_bg=adaptive_bg_fit)
            I_model = f(q_)
            resid   = (I_ - I_model) / sigma_
            chi2    = float(np.sum(resid ** 2))
            out = self._package_result(
                q, I, dI_full, mask, free_tags, fixed_vals, p0,
                np.zeros((0, 0)), chi2, len(q_), True,
                "All parameters fixed — no fitting performed.",
                adaptive_bg_full=adaptive_bg_full,
            )
            out["weight_mode"] = weight_mode
            out["chi2_weighting"] = _chi2_weighting(weight_mode, True)
            return out

        if self.bg_shape in BG_ADAPTIVE:
            # A point the adaptive background could not cover (non-finite
            # neighbours) cannot be fitted.
            ok_bg = np.isfinite(adaptive_bg_fit)
            if not np.all(ok_bg):
                mask &= ~np.isin(q, q_[~ok_bg])
                q_, I_, sigma_ = q_[ok_bg], I_[ok_bg], sigma_[ok_bg]
                dI_ = dI_[ok_bg]
                adaptive_bg_fit = adaptive_bg_fit[ok_bg]
        if len(q_) <= len(p0):
            return {"success": False,
                    "message": (f"Fit range holds {len(q_)} valid points but the "
                                f"model has {len(p0)} free parameters.")}

        f = self._make_model_func(free_tags, fixed_vals, adaptive_bg=adaptive_bg_fit)

        # Clamp p0 inside bounds
        p0 = np.clip(p0, lb, ub)

        # Common curve_fit arguments.  With finite differences scipy spends
        # N_params+1 model evaluations per iteration probing the Jacobian; when
        # every peak has an analytic derivative we hand curve_fit an exact
        # Jacobian instead and that cost disappears.  Any peak without a
        # derivative (LogNormal) stays on the finite-difference path.
        #
        # Tolerances stay at 1e-5 on BOTH paths.  This is a deliberate choice,
        # not a leftover from the finite-difference era: WAXS data with real
        # counting statistics does not support convergence criteria far below
        # its own uncertainties, and Igor Irena has always fitted these peaks
        # with comparably loose settings.  Tightening to 1e-8 was tried and
        # reverted — it does not merely cost time, it interacts with
        # maxfev=10_000 to make large many-peak fits exceed the evaluation
        # budget, at which point curve_fit raises and the handler below returns
        # the user's *starting* parameters.  Measured on 15 Gaussians / 4000
        # points / 47 free parameters: 1e-5 converges in 27 s, while 1e-8 spent
        # 268 s and then failed outright.  Do not tighten these without also
        # raising maxfev and re-testing at that scale.
        fit_kwargs = dict(
            sigma=sigma_, absolute_sigma=absolute_sigma_for_cov,
            bounds=(lb, ub), maxfev=10_000,
            ftol=1e-5, xtol=1e-5, gtol=1e-5,
        )
        if self._can_use_analytic_jac():
            fit_kwargs["jac"] = self._make_jac_func(
                free_tags, fixed_vals, adaptive_bg=adaptive_bg_fit)

        def _run_curve_fit(kwargs):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return optimize.curve_fit(f, q_, I_, p0=p0, **kwargs)

        try:
            try:
                popt, pcov = _run_curve_fit(fit_kwargs)
            except Exception:
                # Analytic-Jacobian path failed — retry once on finite
                # differences so a fit never fails because of the Jacobian.
                # Tolerances are already 1e-5 on both paths, so the retry
                # differs from the first attempt only in dropping `jac`.
                if "jac" not in fit_kwargs:
                    raise
                fd_kwargs = {k: v for k, v in fit_kwargs.items() if k != "jac"}
                popt, pcov = _run_curve_fit(fd_kwargs)
            success = True
            message = "Fit converged."
        except optimize.OptimizeWarning as exc:
            popt    = p0
            pcov    = np.full((len(p0), len(p0)), np.inf)
            success = False
            message = f"OptimizeWarning: {exc}"
        except RuntimeError as exc:
            popt    = p0
            pcov    = np.full((len(p0), len(p0)), np.inf)
            success = False
            message = f"Fit did not converge: {exc}"

        I_model = f(q_, *popt)
        resid   = (I_ - I_model) / sigma_
        chi2    = float(np.sum(resid ** 2))
        dof     = max(1, len(q_) - len(popt))

        out = self._package_result(
            q, I, dI_full, mask, free_tags, fixed_vals, popt, pcov,
            chi2, dof, success, message,
            adaptive_bg_full=adaptive_bg_full,
        )
        out["weight_mode"] = weight_mode
        out["chi2_weighting"] = _chi2_weighting(weight_mode, True)
        return out

    def _package_result(
        self, q, I, dI, mask, free_tags, fixed_vals, popt, pcov,
        chi2, dof, success, message, adaptive_bg_full=None,
    ) -> Dict:
        """Unpack fit result into updated param dicts.

        Parameters
        ----------
        adaptive_bg_full : np.ndarray or None
            Pre-computed adaptive background on the full *q* grid.  When
            provided it is used directly for I_bg instead of calling
            ``eval_background()``.
        """
        import copy

        # Std deviations from covariance diagonal — per-element so that a
        # single inf (parameter at a bound) doesn't wipe out all other stds.
        if pcov.size > 0:
            diag = np.diag(pcov)
            pstd = np.where(np.isfinite(diag), np.sqrt(np.abs(diag)), np.nan)
        else:
            pstd = np.full(len(popt), np.nan)

        full_vals = dict(fixed_vals)
        full_stds: Dict[str, float] = {tag: 0.0 for tag in fixed_vals}
        for tag, v, s in zip(free_tags, popt, pstd):
            full_vals[tag] = float(v)
            full_stds[tag] = float(s)

        # Rebuild bg_params dict with fitted values (adaptive params unchanged)
        bg_params_out = copy.deepcopy(self.bg_params)
        bg_params_std: Dict[str, float] = {}
        if self.bg_shape not in BG_ADAPTIVE:
            for n in bg_param_names(self.bg_shape):
                tag = f"bg:{n}"
                bg_params_out[n]["value"] = full_vals.get(tag, float(self.bg_params[n]["value"]))
            bg_params_std = {n: full_stds.get(f"bg:{n}", 0.0)
                             for n in bg_param_names(self.bg_shape)}
        # For adaptive shapes: bg_params_std is empty (no fitted bg params)

        # Rebuild peaks list with fitted values
        peaks_out = copy.deepcopy(self.peaks)
        peaks_std = []
        for i, peak in enumerate(peaks_out):
            shape = peak["shape"]
            p_std = {}
            for pn in _PEAK_PARAM_NAMES[shape]:
                if pn not in peak:
                    continue
                tag = f"p{i}:{pn}"
                peak[pn]["value"] = full_vals.get(tag, float(self.peaks[i][pn]["value"]))
                p_std[pn] = full_stds.get(tag, 0.0)
            peaks_std.append(p_std)

        # Full-array model and residuals
        q_arr   = np.asarray(q, float)
        I_model = np.full_like(q_arr, np.nan)
        I_bg    = np.full_like(q_arr, np.nan)
        resids  = np.full_like(q_arr, np.nan)
        valid   = np.isfinite(q_arr) & (q_arr > 0)

        # Reconstruct adaptive or polynomial background on valid points
        if self.bg_shape in BG_ADAPTIVE:
            if adaptive_bg_full is not None:
                I_bg[valid] = np.asarray(adaptive_bg_full, float)[valid]
            adaptive_bg_valid = I_bg[valid]  # may be NaN if not provided
        else:
            bg_names = bg_param_names(self.bg_shape)
            coeffs   = [full_vals.get(f"bg:{n}", float(self.bg_params[n]["value"]))
                        for n in bg_names]
            I_bg[valid] = eval_background(q_arr[valid], self.bg_shape, coeffs)
            adaptive_bg_valid = None

        # Full model = bg + peaks on valid points
        f_full = self._make_model_func(
            free_tags, full_vals,
            adaptive_bg=adaptive_bg_valid if self.bg_shape in BG_ADAPTIVE else None,
        )
        I_model[valid] = f_full(q_arr[valid])

        if dI is not None:
            dI_arr = np.asarray(dI, float)
            s_arr  = np.where((dI_arr > 0) & np.isfinite(dI_arr), dI_arr, 1.0)
        else:
            s_arr = np.ones_like(q_arr)
        I_arr = np.asarray(I, float)
        resids[valid & mask] = ((I_arr - I_model) / s_arr)[valid & mask]

        return {
            "success":       success,
            "message":       message,
            "chi2":          chi2,
            "reduced_chi2":  chi2 / dof,
            "dof":           dof,
            "bg_params":     bg_params_out,
            "bg_params_std": bg_params_std,
            "peaks":         peaks_out,
            "peaks_std":     peaks_std,
            "I_model":       I_model,
            "I_bg":          I_bg,
            "residuals":     resids,
        }


def result_to_report_dict(peaks: list, fit_result: Optional[dict] = None, *,
                          peaks_std: Optional[list] = None, bg_shape: str = "",
                          q_range: tuple = (None, None),
                          fit_quality: Optional[dict] = None) -> Optional[dict]:
    """A WAXS peak fit in the dict shape ``load_waxs_peakfit_results()`` returns.

    The one definition of what a WAXS report holds; ``core.reporting``
    renders it. *peaks* is passed in rather than taken from the result: the
    panel reports the peak rows on screen (also after a hand edit), the API
    the model's peaks. ``fit()`` says ``chi2`` / ``reduced_chi2``, the saved
    form ``chi_squared`` / ``reduced_chi_squared``.
    """
    if not peaks:
        return None
    from datetime import datetime as _dt

    cached = fit_result or {}
    q_min, q_max = q_range
    return {
        "n_peaks":             len(peaks),
        "bg_shape":            bg_shape,
        "chi_squared":         cached.get("chi2"),
        "reduced_chi_squared": cached.get("reduced_chi2"),
        "dof":                 cached.get("dof"),
        "q_min":               q_min,
        "q_max":               q_max,
        "peaks":               peaks,
        "peaks_std":           peaks_std if peaks_std is not None else cached.get("peaks_std"),
        "fit_quality":         fit_quality,
        "timestamp":           _dt.now().strftime("%Y-%m-%d %H:%M:%S"),
    }
