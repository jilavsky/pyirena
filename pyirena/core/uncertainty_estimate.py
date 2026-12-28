"""Estimate intensity uncertainties from the data themselves.

Used for every input curve that arrives without uncertainties (two-column
text files, Igor waves without an error wave, NXcanSAS without ``Idev``,
arrays passed with ``error=None``). Until 1.5.0 such data got σ = 5 % of I,
which is wrong most of the time and badly wrong where the signal is weak
against background (``planning/sigma-estimate/README.md``).

Method
------
1. Pseudo-residuals (Gasser, Sroka & Jennen-Steinmetz, *Biometrika* **73**,
   625–633, 1986): each point is compared with the straight line through its
   two neighbours. For a curve that is locally linear on the scale of the
   point spacing, the scaled squared pseudo-residual has expectation σ²,
   with no smoother and no smoothing parameter to choose.
2. The comparison is done in ``y = asinh(I / c)`` against ``ln q``: like
   log I where I ≫ c (power laws are straight lines, so curvature does not
   leak into σ), linear near zero, so negative high-q points are fine. *c* is
   the noise level where |I| is smallest.
3. The squared pseudo-residuals, converted back to intensity units, are fitted
   by the noise model ``σ² = c0 + c1·I + c2·I²`` (background floor + counting
   statistics + relative error), by gamma-weighted least squares with
   ``c ≥ 0``. When that model does not describe the scatter (noise that
   steps between amplifier gains or between merged detectors), a windowed
   local estimate is used instead.

What it measures, and what it cannot
------------------------------------
Only random, point-to-point noise. Systematic errors (calibration,
background, transmission) are invisible to it. Noise that is correlated
between neighbouring points (interpolation rebinning, desmearing, smoothing,
fly-scan amplifier time constants) is underestimated, typically 2–3×. That
case is detected by the lag-1 correlation of the pseudo-residuals, about −⅔
for uncorrelated noise, and reported as ``correlated=True``. The estimate is
still returned; what to do about it is the caller's decision (the GUI asks,
everything else follows the Data Selector setting).

Very short curves (fewer than :data:`MIN_POINTS` usable points) and curves
with no measurable noise (calculated data) fall back to
σ = |I| × *fallback_fraction*, recorded as such.

numpy/scipy only.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import numpy as np

#: Bumped when the algorithm changes enough to move numbers. Recorded with
#: every estimate so a stored σ can be traced to the code that made it.
ESTIMATOR_VERSION = 1

#: Fewer usable points than this and σ falls back to a fraction of I.
MIN_POINTS = 20

#: Half-width (points) of the window for the local variance estimate.
HALF_WINDOW = 10

#: Wider half-window used only to test whether the noise model fits.
_CHECK_HALF_WINDOW = 15

#: Model checks (see ``_choose_variance``): the local estimate counts as far
#: from the noise model when the two differ by more than this factor in σ.
_MODEL_MISFIT_FACTOR = 1.6
#: The model is rejected when the local estimate is far BELOW it over more
#: than this fraction of the curve ...
_MISFIT_FRACTION = 0.05
#: ... or far ABOVE it over more than this fraction (more than curvature at
#: knees and oscillations explains).
_MAX_CURVATURE_FRACTION = 0.30

#: Lag-1 correlation of pseudo-residuals for uncorrelated noise on a locally
#: uniform grid: corr(e_i, e_{i+1}) = −(2 · ½ · 1) / (¼ + 1 + ¼) = −⅔.
WHITE_NOISE_LAG1 = -2.0 / 3.0

#: Median σ/|I| below this means the curve has no real noise (calculated
#: data, or written with full precision): σ falls back to a fraction of I.
_NOISE_FREE_RELATIVE = 1e-5
#: Lag-1 correlation of pseudo-residuals above this means they are smooth
#: curvature, not noise (independent noise ≈ −0.67, 3-point smoothing ≈ 0).
_NOISE_FREE_LAG1 = 0.5

#: Values of the ``uncertainty_source`` attribute / field.
SOURCE_ESTIMATED = "estimated"
SOURCE_FRACTION = "fraction"
SOURCE_FILE = "file"


@dataclass
class UncertaintyEstimate:
    """σ estimated from a curve, and how it was obtained.

    Attributes:
        sigma: 1σ per input point, in intensity units; NaN where the input
            point was not usable (non-finite Q or I, Q ≤ 0).
        source: ``"estimated"`` or ``"fraction"`` (fallback).
        method: ``"noise_model"``, ``"local"`` or ``"fraction"``.
        coefficients: ``(c0, c1, c2)`` of ``σ² = c0 + c1·I + c2·I²`` when
            *method* is ``"noise_model"``, else None.
        lag1: Lag-1 correlation of the pseudo-residuals (≈ −0.67 for
            uncorrelated noise; NaN for the fallback).
        correlated: True when *lag1* says neighbouring points share noise,
            so *sigma* is probably too small.
        n_points: Usable points the estimate was made from.
        fallback_fraction: The fraction used when *source* is "fraction".
        warnings: Plain-language warnings for logs, notes and reports.
        version: :data:`ESTIMATOR_VERSION` at the time of the estimate.
    """

    sigma: np.ndarray
    source: str
    method: str
    coefficients: Optional[tuple] = None
    lag1: float = float("nan")
    correlated: bool = False
    n_points: int = 0
    fallback_fraction: float = 0.05
    warnings: List[str] = field(default_factory=list)
    version: int = ESTIMATOR_VERSION

    def as_fraction(self, intensity, reason: str) -> "UncertaintyEstimate":
        """The fraction fallback instead of this estimate, keeping its diagnostics.

        For a caller that decided not to use the estimate (correlated noise
        and the user chose the fraction): σ = |I| × ``fallback_fraction``,
        with *reason* and this estimate's lag-1 correlation recorded.
        """
        I = np.asarray(intensity, dtype=float)
        s = np.abs(I) * self.fallback_fraction
        s[~np.isfinite(self.sigma)] = np.nan
        pos = s[np.isfinite(s) & (s > 0)]
        if pos.size:
            s[np.isfinite(s) & ~(s > 0)] = float(np.min(pos))
        return UncertaintyEstimate(
            sigma=s, source=SOURCE_FRACTION, method="fraction", lag1=self.lag1,
            correlated=self.correlated, n_points=self.n_points,
            fallback_fraction=self.fallback_fraction,
            warnings=[reason] + list(self.warnings), version=self.version)

    # ── Descriptions ────────────────────────────────────────────────────────

    def note(self) -> str:
        """One sentence describing where σ came from, for files and reports."""
        if self.source == SOURCE_FRACTION:
            text = (f"Uncertainties generated as |I| x {self.fallback_fraction:g} "
                    f"(fallback)")
            if self.warnings:
                text += ": " + "; ".join(self.warnings)
            return text + "."
        if self.method == "noise_model" and self.coefficients is not None:
            c0, c1, c2 = self.coefficients
            how = (f"noise model sigma^2 = c0 + c1*I + c2*I^2 with c0={c0:.4g}, "
                   f"c1={c1:.4g}, c2={c2:.4g}")
        else:
            how = f"local scatter in a {2 * HALF_WINDOW + 1}-point window"
        text = (f"Uncertainties estimated from the point-to-point scatter of the data "
                f"(pyIrena estimator v{self.version}, {self.n_points} points): {how}; "
                f"neighbour correlation {self.lag1:+.2f}")
        text += (" - CORRELATED, see uncertainty_warnings"
                 if self.correlated else " (uncorrelated)")
        return text + "."

    def attrs(self) -> Dict[str, Any]:
        """HDF5 attributes for the uncertainty dataset (``Idev``).

        Plain str / float / int / bool values only, so they write directly
        with h5py and read back with :meth:`info_from_attrs`.
        """
        out: Dict[str, Any] = {
            "uncertainty_source": self.source,
            "uncertainty_method": self.method,
            "uncertainty_note": self.note(),
            "uncertainty_estimator_version": int(self.version),
            "uncertainty_n_points": int(self.n_points),
        }
        if self.source == SOURCE_FRACTION:
            out["uncertainty_fraction"] = float(self.fallback_fraction)
        if np.isfinite(self.lag1):
            out["noise_lag1_correlation"] = float(self.lag1)
            out["noise_correlated"] = bool(self.correlated)
        if self.coefficients is not None:
            out["noise_model_coefficients"] = np.asarray(self.coefficients, dtype=float)
        if self.warnings:
            out["uncertainty_warnings"] = "; ".join(self.warnings)
        return out

    def info(self) -> Dict[str, Any]:
        """JSON-serialisable description (no σ array), for dicts and the api."""
        return {
            "source": self.source,
            "method": self.method,
            "coefficients": (None if self.coefficients is None
                             else [float(c) for c in self.coefficients]),
            "lag1": None if not np.isfinite(self.lag1) else float(self.lag1),
            "correlated": bool(self.correlated),
            "n_points": int(self.n_points),
            "fallback_fraction": float(self.fallback_fraction),
            "warnings": list(self.warnings),
            "version": int(self.version),
            "note": self.note(),
        }


def info_from_attrs(attrs) -> Optional[Dict[str, Any]]:
    """Read back what :meth:`UncertaintyEstimate.attrs` wrote, or None.

    *attrs* is an h5py ``AttributeManager`` or any mapping. Returns None when
    the dataset carries no ``uncertainty_source`` attribute (uncertainties
    from an instrument, or a file written before 1.5.0).
    """
    if attrs is None or "uncertainty_source" not in attrs:
        return None

    def _s(v):
        if isinstance(v, bytes):
            return v.decode("utf-8", errors="replace")
        if isinstance(v, np.ndarray) and v.shape == ():
            v = v[()]
        return v.decode("utf-8", errors="replace") if isinstance(v, bytes) else v

    coeffs = attrs.get("noise_model_coefficients")
    lag1 = attrs.get("noise_lag1_correlation")
    warnings = _s(attrs.get("uncertainty_warnings", ""))
    return {
        "source": str(_s(attrs.get("uncertainty_source"))),
        "method": str(_s(attrs.get("uncertainty_method", ""))),
        "coefficients": None if coeffs is None else [float(c) for c in np.ravel(coeffs)],
        "lag1": None if lag1 is None else float(lag1),
        "correlated": bool(attrs.get("noise_correlated", False)),
        "n_points": int(attrs.get("uncertainty_n_points", 0)),
        "fallback_fraction": float(attrs.get("uncertainty_fraction", 0.0)),
        "warnings": [w for w in str(warnings).split("; ") if w],
        "version": int(attrs.get("uncertainty_estimator_version", 0)),
        "note": str(_s(attrs.get("uncertainty_note", ""))),
    }


# ── Estimator ─────────────────────────────────────────────────────────────────

def _local_mean(v: np.ndarray, k: int) -> np.ndarray:
    """Mean over ±k points, window shrinking at the ends."""
    c = np.concatenate([[0.0], np.cumsum(v)])
    n = len(v)
    i = np.arange(n)
    lo, hi = np.maximum(0, i - k), np.minimum(n, i + k + 1)
    return (c[hi] - c[lo]) / (hi - lo)


def _pseudo_residuals(x: np.ndarray, y: np.ndarray):
    """Scaled pseudo-residuals e_i/√(a²+b²+1) for points 1..n-2 (Gasser et al.)."""
    span = x[2:] - x[:-2]
    with np.errstate(invalid="ignore", divide="ignore"):
        a = np.where(span > 0, (x[2:] - x[1:-1]) / span, 0.5)
        b = np.where(span > 0, (x[1:-1] - x[:-2]) / span, 0.5)
    e = a * y[:-2] + b * y[2:] - y[1:-1]
    return e / np.sqrt(a * a + b * b + 1.0)


def _pad_ends(v: np.ndarray) -> np.ndarray:
    """Extend an n-2 interior array to n points by repeating the end values."""
    return np.concatenate([[v[0]], v, [v[-1]]])


def _asinh_scale(x: np.ndarray, I: np.ndarray) -> float:
    """Noise floor c for asinh(I/c): linear-space scatter where |I| is smallest."""
    e2 = _pad_ends(_pseudo_residuals(x, I) ** 2)
    s_lin = np.sqrt(_local_mean(e2, HALF_WINDOW))
    absI = np.abs(I)
    low = absI <= np.percentile(absI, 20)
    c = float(np.median(s_lin[low]))
    floor = 1e-12 * float(np.max(absI)) if np.max(absI) > 0 else 1e-300
    return c if np.isfinite(c) and c > floor else max(floor, 1e-300)


def _fit_noise_model(e2: np.ndarray, I_level: np.ndarray, start: np.ndarray,
                     n_iter: int = 8) -> np.ndarray:
    """c ≥ 0 for σ² = c0 + c1·I + c2·I², gamma-weighted (IRLS) least squares."""
    from scipy.optimize import nnls

    X = np.column_stack([np.ones_like(I_level), I_level, I_level ** 2])
    # Columns are scaled to unit norm so NNLS is not defeated by I spanning
    # many decades; coefficients are rescaled at the end.
    m = np.maximum(start, 1e-300)
    coef = np.zeros(3)
    for _ in range(n_iter):
        w = 1.0 / m
        A = X * w[:, None]
        norms = np.linalg.norm(A, axis=0)
        norms[norms == 0] = 1.0
        sol, _ = nnls(A / norms, e2 * w)
        coef = sol / norms
        m_new = X @ coef
        if not np.all(np.isfinite(m_new)) or np.max(m_new) <= 0:
            break
        m = np.maximum(m_new, 1e-12 * np.max(m_new))
    return coef


def _model_variance(coef: np.ndarray, level: np.ndarray) -> np.ndarray:
    return coef[0] + coef[1] * level + coef[2] * level ** 2


def _gamma_deviance(e2: np.ndarray, m: np.ndarray) -> float:
    t = np.maximum(e2, 1e-300) / m
    return float(np.sum(t - np.log(t) - 1.0))


def _misfit(check: np.ndarray, m: np.ndarray):
    """Fractions of points where the local estimate is far above / below *m*."""
    ratio = np.sqrt(np.maximum(check, 1e-300) / m)
    above = ratio > _MODEL_MISFIT_FACTOR
    below = ratio < 1.0 / _MODEL_MISFIT_FACTOR
    return above, below


def _choose_variance(e2: np.ndarray, level: np.ndarray, local: np.ndarray):
    """Pick the noise model or the local estimate; return (method, σ², coef).

    Curvature that the pseudo-residuals did not remove (a sharp knee,
    oscillations narrower than the point spacing) only ever inflates the
    local estimate, so stretches where it lies far ABOVE the model are
    tolerated, and refitted without. A model far above the local estimate
    over a stretch is wrong, whatever the cause: a noise level that steps
    (amplifier gains, merged detectors) or a poor IRLS solution. Then the
    local estimate is used.
    """
    good_level = level > 0
    starts = [local, np.full_like(e2, np.median(e2))]
    if np.any(good_level):
        rel = np.median(e2[good_level] / level[good_level] ** 2)
        starts.append(np.maximum(rel * level ** 2, 1e-300))
    best = None
    for st in starts:
        coef = _fit_noise_model(e2, level, st)
        m = _model_variance(coef, level)
        if not (np.all(np.isfinite(m)) and np.all(m > 0)):
            continue
        dev = _gamma_deviance(e2, m)
        if best is None or dev < best[0]:
            best = (dev, coef, m)
    if best is None:
        return "local", local, None
    _, coef, model = best

    check = _local_mean(e2, _CHECK_HALF_WINDOW)
    above, below = _misfit(check, model)
    if np.mean(below) > _MISFIT_FRACTION or np.mean(above) > _MAX_CURVATURE_FRACTION:
        return "local", local, None
    if np.any(above) and np.sum(~above) >= MIN_POINTS:
        coef2 = _fit_noise_model(e2[~above], level[~above], model[~above])
        m2 = _model_variance(coef2, level)
        if np.all(np.isfinite(m2)) and np.all(m2 > 0):
            _, below2 = _misfit(check, m2)
            if np.mean(below2) <= _MISFIT_FRACTION:
                return "noise_model", m2, coef2
    return "noise_model", model, coef


def estimate_uncertainty(q, intensity, *, fallback_fraction: float = 0.05
                         ) -> UncertaintyEstimate:
    """Estimate σ(I) for a curve from its own point-to-point scatter.

    Args:
        q: Scattering vector [Å⁻¹] (any monotonic spacing; order does not
            matter, points are sorted internally).
        intensity: Intensity, in any units; σ comes back in the same units.
            Negative values are allowed.
        fallback_fraction: σ = |I| × this when the curve is too short to
            estimate from (fewer than :data:`MIN_POINTS` usable points) or
            the estimate fails.

    Returns:
        :class:`UncertaintyEstimate`; ``sigma`` matches *intensity* point for
        point, NaN where the input point was unusable.
    """
    q = np.asarray(q, dtype=float).ravel()
    I = np.asarray(intensity, dtype=float).ravel()
    if q.shape != I.shape:
        raise ValueError(f"q and intensity differ in length ({q.size} vs {I.size})")
    frac = float(fallback_fraction) if fallback_fraction and fallback_fraction > 0 else 0.05
    usable = np.isfinite(q) & (q > 0) & np.isfinite(I)
    n = int(np.sum(usable))
    sigma = np.full(I.shape, np.nan)

    def _fallback(reason: str) -> UncertaintyEstimate:
        s = np.abs(I) * frac
        s[~usable] = np.nan
        # A point with I = 0 still needs a usable σ.
        pos = s[usable & (s > 0)]
        if pos.size:
            s[usable & ~(s > 0)] = float(np.min(pos))
        return UncertaintyEstimate(sigma=s, source=SOURCE_FRACTION, method="fraction",
                                   n_points=n, fallback_fraction=frac, warnings=[reason])

    if n < MIN_POINTS:
        return _fallback(f"only {n} usable points, at least {MIN_POINTS} are needed "
                         "to estimate uncertainties from the data")

    idx = np.flatnonzero(usable)
    order = idx[np.argsort(q[idx], kind="stable")]
    x = np.log(q[order])
    Iu = I[order]
    if np.all(Iu == Iu[0]):
        return _fallback("the intensity is constant; no scatter to estimate from")

    c = _asinh_scale(x, Iu)
    y = np.arcsinh(Iu / c)
    jac2 = Iu * Iu + c * c                     # (dI/dy)²
    r = _pseudo_residuals(x, y)
    e2 = _pad_ends(r ** 2) * jac2              # σ² samples in intensity units

    local = _local_mean(e2, HALF_WINDOW)
    level = np.abs(_local_mean(Iu, 3))
    method, var, coef = _choose_variance(e2, level, local)
    warnings: List[str] = []

    s_sorted = np.sqrt(np.maximum(var, 0.0))
    good = np.isfinite(s_sorted) & (s_sorted > 0)
    if not np.any(good):
        return _fallback("the data show no measurable point-to-point scatter")
    if not np.all(good):
        s_sorted[~good] = float(np.min(s_sorted[good]))

    # Neighbour correlation of the locally normalised pseudo-residuals.
    rn = r / np.sqrt(np.maximum(_local_mean(r ** 2, HALF_WINDOW), 1e-300))
    lag1 = float(np.corrcoef(rn[:-1], rn[1:])[0, 1]) if rn.size > 3 else float("nan")
    # No random noise visible: the "scatter" is rounding, or curvature the
    # pseudo-residuals did not remove, which is smooth (lag-1 near +1).
    # Calculated (model) curves, or very heavily smoothed data; σ estimated
    # from it would make χ² meaningless.
    nz = np.abs(Iu) > 0
    rel = float(np.median(s_sorted[nz] / np.abs(Iu[nz]))) if np.any(nz) else 0.0
    if rel < _NOISE_FREE_RELATIVE or (np.isfinite(lag1) and lag1 > _NOISE_FREE_LAG1):
        return _fallback("the data show no measurable random noise (calculated or "
                         f"heavily smoothed data? relative scatter {rel:.2g}, lag-1 "
                         f"correlation {lag1:+.2f})")
    # Threshold: three standard errors above the uncorrelated value.
    correlated = bool(np.isfinite(lag1) and lag1 > WHITE_NOISE_LAG1 + 3.0 / np.sqrt(n))
    if correlated:
        warnings.append(
            f"the scatter of neighbouring points is correlated (lag-1 correlation "
            f"{lag1:+.2f}, about {WHITE_NOISE_LAG1:+.2f} expected for independent noise). "
            "Either the data were rebinned by interpolation, desmeared or smoothed, and "
            "the estimated uncertainties are too small, or the curve has structure "
            "narrower than the point spacing, and they are too large there")

    sigma[order] = s_sorted
    return UncertaintyEstimate(
        sigma=sigma, source=SOURCE_ESTIMATED, method=method,
        coefficients=None if coef is None else tuple(float(v) for v in coef),
        lag1=lag1, correlated=correlated, n_points=n, fallback_fraction=frac,
        warnings=warnings)
