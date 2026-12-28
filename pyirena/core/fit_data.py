"""
Which points a fit sees, and with what σ — one rule for every path.

Decided for issue #38 (``planning/fit-runner/README.md``, D2/D3), after an
audit found every path doing something different:

* **I ≤ 0 points are kept.** Background-subtracted data have real negative
  values at high Q; dropping only the negative half of the noise biases a
  fitted background upward. (Text-file import keeps its own cleaning, and
  core math that needs I > 0 — e.g. the Size Distribution inversion — masks
  internally as before.)
* **σ ≤ 0, non-finite σ, or σ so small (subnormal) that 1/σ overflows is
  repaired** to ``|I| × error_fraction`` — the
  Data Selector's "Generated uncertainty fraction", the same rule text import
  uses. It used to be clamped to 1e-30 on some paths, giving that one point
  ~1e60 weight so it dominated χ².
* A point whose σ cannot be repaired (I = 0 and no valid σ) is dropped and
  counted — the alternative is an infinite weight.
* Non-finite Q or I, and Q ≤ 0, are dropped (nothing can be fitted there).
* ``err=None`` (no uncertainties at all): **σ is estimated from the data**
  (:mod:`pyirena.core.uncertainty_estimate`, 1.5.0) from all usable points,
  before the Q range is applied, and recorded in ``FitArrays.uncertainty``.
  The fit, its Monte-Carlo refits and the residuals then all use that σ.
  (Until 1.5.0 it stayed None and each tool chose its own weighting.)
* **The kept points are returned sorted by Q, and points at exactly the same
  Q are merged into one** (inverse-variance weighted mean of I, combined σ;
  plain mean when there is no σ). Least squares finds the same optimum either
  way, but slit smearing needs a strictly increasing grid: unsorted or
  duplicated Q used to raise from inside the fit (Size Distribution: an
  uncaught exception). Both are counted in :meth:`FitArrays.notes`.

numpy (and core.uncertainty_estimate) only.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass
class FitArrays:
    """The prepared arrays plus what was done to get them."""

    q: np.ndarray
    intensity: np.ndarray
    error: Optional[np.ndarray]
    #: Boolean mask over the *input* arrays selecting the kept points (as a
    #: set; the output arrays are in Q order, see ``index``).
    mask: np.ndarray
    n_sigma_repaired: int = 0
    n_dropped: int = 0
    #: For each output point, the index of the input point it came from (the
    #: first one, when duplicates were merged). Use it to carry along other
    #: per-point arrays, e.g. ``dq[fit.index]``.
    index: Optional[np.ndarray] = None
    #: True when the kept input points were not already in increasing Q order.
    was_reordered: bool = False
    #: Input points absorbed into another point at the same Q.
    n_duplicates_merged: int = 0
    #: When the input had no uncertainties: how ``error`` was estimated
    #: (:meth:`UncertaintyEstimate.info` dict), else None.
    uncertainty: Optional[dict] = None

    def notes(self) -> list:
        out = []
        if self.uncertainty is not None:
            out.append("The data have no uncertainties; " + self.uncertainty["note"])
            out.extend(f"Warning: {w}." for w in self.uncertainty.get("warnings", [])
                       if self.uncertainty.get("source") == "estimated")
        if self.n_sigma_repaired:
            out.append(f"{self.n_sigma_repaired} point(s) with uncertainty <= 0 "
                       "were given σ = I × the generated-uncertainty fraction.")
        if self.n_dropped:
            out.append(f"{self.n_dropped} point(s) dropped (non-finite Q/I, Q <= 0, "
                       "or I = 0 with no valid uncertainty).")
        if self.was_reordered:
            out.append("The data were not in increasing Q order; they were sorted "
                       "for the fit.")
        if self.n_duplicates_merged:
            out.append(f"{self.n_duplicates_merged} point(s) at a Q value already "
                       "present were merged with it (weighted mean of I).")
        return out


#: Smallest σ that can serve as a weight: below the smallest normal double,
#: 1/σ overflows to inf. (A 1e-30 floor used to hide such values.)
_MIN_USABLE_SIGMA = np.finfo(float).tiny


def _usable_sigma(e: np.ndarray) -> np.ndarray:
    """σ that is finite and large enough for 1/σ to be finite."""
    return np.isfinite(e) & (e >= _MIN_USABLE_SIGMA)


def prepare_fit_arrays(q, intensity, error=None, error_fraction: float = 0.05,
                       base_mask=None) -> FitArrays:
    """Apply the shared point/σ rule. See the module docstring.

    Args:
        q, intensity, error: Input arrays (error may be None).
        error_fraction: Fraction of |I| used for σ ≤ 0 points, and the fallback
            when σ must be estimated and the data are too short for it.
        base_mask: Optional extra selection (e.g. the fit Q range), ANDed in.
    """
    q = np.asarray(q, dtype=float)
    I = np.asarray(intensity, dtype=float)
    mask = np.isfinite(q) & (q > 0) & np.isfinite(I)
    if base_mask is not None:
        mask &= np.asarray(base_mask, dtype=bool)
    n_repaired = 0
    err_out = None
    uncertainty = None
    if error is None:
        from pyirena.core.uncertainty_estimate import estimate_uncertainty
        usable = np.isfinite(q) & (q > 0) & np.isfinite(I)
        est = estimate_uncertainty(np.where(usable, q, np.nan), I,
                                   fallback_fraction=error_fraction)
        uncertainty = est.info()
        error = est.sigma
    if error is not None:
        e = np.array(error, dtype=float)          # copy: never edit the caller's
        bad = ~_usable_sigma(e)
        repair = bad & mask
        e[repair] = np.abs(I[repair]) * float(error_fraction)
        still_bad = mask & ~_usable_sigma(e)
        n_repaired = int(np.sum(repair & ~still_bad))
        mask &= ~still_bad
        err_out = e[mask]
    n_in = int(np.sum(base_mask)) if base_mask is not None else len(q)
    n_dropped = max(0, n_in - int(np.sum(mask)))

    index = np.flatnonzero(mask)
    q_out, I_out = q[mask], I[mask]
    was_reordered = bool(np.any(np.diff(q_out) < 0))
    if was_reordered:
        order = np.argsort(q_out, kind="stable")
        index, q_out, I_out = index[order], q_out[order], I_out[order]
        err_out = err_out[order] if err_out is not None else None

    n_merged = 0
    if q_out.size > 1 and np.any(np.diff(q_out) == 0):
        q_out, I_out, err_out, index = _merge_equal_q(q_out, I_out, err_out, index)
        n_merged = int(np.sum(mask)) - q_out.size

    return FitArrays(q=q_out, intensity=I_out, error=err_out, mask=mask,
                     n_sigma_repaired=n_repaired, n_dropped=n_dropped,
                     index=index, was_reordered=was_reordered,
                     n_duplicates_merged=n_merged, uncertainty=uncertainty)


def _merge_equal_q(q, I, err, index):
    """Merge runs of identical Q in sorted arrays into single points.

    With σ: inverse-variance weighted mean of I and σ = 1/√Σ(1/σ²), so the
    least-squares optimum is the one the separate points give. Without σ:
    plain mean of I. ``index`` keeps the first input index of each run.
    """
    starts = np.flatnonzero(np.concatenate(([True], np.diff(q) != 0)))
    if err is None:
        counts = np.diff(np.append(starts, q.size))
        I_m = np.add.reduceat(I, starts) / counts
        return q[starts], I_m, None, index[starts]
    w = 1.0 / err ** 2
    w_sum = np.add.reduceat(w, starts)
    I_m = np.add.reduceat(w * I, starts) / w_sum
    return q[starts], I_m, 1.0 / np.sqrt(w_sum), index[starts]


def q_range_mask(q, q_min=None, q_max=None) -> np.ndarray:
    """Inclusive Q-range selection; either bound may be None (open)."""
    q = np.asarray(q, dtype=float)
    m = np.ones(q.shape, dtype=bool)
    if q_min is not None:
        m &= q >= float(q_min)
    if q_max is not None:
        m &= q <= float(q_max)
    return m


def residual_sigma(intensity, error, error_fraction: float = 0.05, q=None):
    """σ for full-range residual curves, repaired exactly as for the fit.

    Points with σ ≤ 0 or non-finite σ get ``|I| × error_fraction`` (the rule
    of :func:`prepare_fit_arrays`); where that is still not positive (I = 0)
    the σ is NaN, so that point shows no residual rather than an infinite
    one. Without uncertainties, σ is estimated from the data as
    :func:`prepare_fit_arrays` does, which needs *q*; with neither, returns
    ``None`` and the matching residual is the unscaled ``I − model``.
    """
    if error is None:
        if q is None:
            return None
        from pyirena.core.uncertainty_estimate import estimate_uncertainty
        error = estimate_uncertainty(q, intensity, fallback_fraction=error_fraction).sigma
    I = np.asarray(intensity, dtype=float)
    sig = np.array(error, dtype=float)
    bad = ~_usable_sigma(sig)
    sig[bad] = np.abs(I[bad]) * float(error_fraction)
    sig[~_usable_sigma(sig)] = np.nan
    return sig


def fit_residuals(intensity, model, error, error_fraction: float = 0.05, q=None):
    """Residuals with the fit's own weighting: ``(I − M)/σ``, or ``I − M``.

    The convention every Unified writer stores. With uncertainties it is
    normalised by :func:`residual_sigma`; without them the fit used unit
    weights, so the residual is unscaled (never divided by I).
    """
    I = np.asarray(intensity, dtype=float)
    resid = I - np.asarray(model, dtype=float)
    sig = residual_sigma(I, error, error_fraction, q)
    return resid if sig is None else resid / sig

