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
* ``err=None`` (no uncertainties at all) stays None: each tool keeps its own
  weighting for that case, and Monte-Carlo uses the generated fraction.
* **The kept points are returned sorted by Q, and points at exactly the same
  Q are merged into one** (inverse-variance weighted mean of I, combined σ;
  plain mean when there is no σ). Least squares finds the same optimum either
  way, but slit smearing needs a strictly increasing grid: unsorted or
  duplicated Q used to raise from inside the fit (Size Distribution: an
  uncaught exception). Both are counted in :meth:`FitArrays.notes`.

numpy only.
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

    def notes(self) -> list:
        out = []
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
        error_fraction: Fraction of |I| used for σ ≤ 0 points.
        base_mask: Optional extra selection (e.g. the fit Q range), ANDed in.
    """
    q = np.asarray(q, dtype=float)
    I = np.asarray(intensity, dtype=float)
    mask = np.isfinite(q) & (q > 0) & np.isfinite(I)
    if base_mask is not None:
        mask &= np.asarray(base_mask, dtype=bool)
    n_repaired = 0
    err_out = None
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
                     n_duplicates_merged=n_merged)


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


def residual_sigma(intensity, error, error_fraction: float = 0.05):
    """σ for full-range residual curves, repaired exactly as for the fit.

    Points with σ ≤ 0 or non-finite σ get ``|I| × error_fraction`` (the rule
    of :func:`prepare_fit_arrays`); where that is still not positive (I = 0)
    the σ is NaN, so that point shows no residual rather than an infinite
    one. Returns ``None`` when the data carry no uncertainties: the fit then
    used unit weights, and the matching residual is the unscaled
    ``I − model``.
    """
    if error is None:
        return None
    I = np.asarray(intensity, dtype=float)
    sig = np.array(error, dtype=float)
    bad = ~np.isfinite(sig) | (sig <= 0)
    sig[bad] = np.abs(I[bad]) * float(error_fraction)
    sig[~np.isfinite(sig) | (sig <= 0)] = np.nan
    return sig


def fit_residuals(intensity, model, error, error_fraction: float = 0.05):
    """Residuals with the fit's own weighting: ``(I − M)/σ``, or ``I − M``.

    The convention every Unified writer stores. With uncertainties it is
    normalised by :func:`residual_sigma`; without them the fit used unit
    weights, so the residual is unscaled (never divided by I).
    """
    I = np.asarray(intensity, dtype=float)
    resid = I - np.asarray(model, dtype=float)
    sig = residual_sigma(I, error, error_fraction)
    return resid if sig is None else resid / sig

