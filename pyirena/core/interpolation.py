"""Log-log interpolation of a measured curve onto other Q values.

The one implementation for the data tools (decided 26-12-2026): Data
Manipulation (rebin to a reference grid, average, subtract, divide), Data
Merge, the CorMap similarity check and the ASCII export. The rule:

* a target that coincides with a measured Q (relative 1e-12) gets the
  measured value, also a zero or negative one;
* between two positive, finite points the value is linear in log I vs log Q;
* anything else is NaN: outside the measured range (no extrapolation), or
  bracketed by an I <= 0 or non-finite point (values are never invented
  across an invalid interval);
* uncertainties carry the relative error dI/I, linear in log Q.

Inputs need not be sorted. Model-internal resampling (SAXS Morph's spectrum
table) has different needs and keeps its own code.
"""

from __future__ import annotations

import numpy as np


def interp_brackets(q_target: np.ndarray, q_known: np.ndarray, I_known: np.ndarray):
    """Shared validity rule for every interpolation here.

    Returns ``(order, exact, j, ok)`` for a target grid against a known
    curve (sorted internally by Q):

    * ``exact[k]`` — target *k* coincides with a known Q (relative 1e-12);
      ``j[k]`` is that known point. Its own value is used as measured,
      including a zero or negative intensity: on a shared grid nothing is
      interpolated (averaging two identical curves returns that curve).
    * otherwise ``j[k]`` is the upper bracketing point, and ``ok[k]`` says
      both bracketing points are positive and finite, so log-log
      interpolation between them is defined. A target bracketed by a
      non-positive or non-finite point gets NaN — values are not invented
      across an invalid interval.
    * targets outside the known range are never ``ok`` (no extrapolation).
    """
    q_target = np.asarray(q_target, dtype=float)
    order = np.argsort(q_known, kind="stable")
    qk = np.asarray(q_known, dtype=float)[order]
    Ik = np.asarray(I_known, dtype=float)[order]
    n = qk.size
    j = np.searchsorted(qk, q_target)            # qk[j-1] < q <= qk[j]
    jc = np.clip(j, 0, n - 1)
    tol = 1e-12 * np.maximum(np.abs(q_target), 1e-300)
    exact = (j < n) & (np.abs(qk[jc] - q_target) <= tol)
    jm = np.clip(j - 1, 0, n - 1)
    exact_lo = (~exact) & (j > 0) & (np.abs(qk[jm] - q_target) <= tol)
    j = np.where(exact_lo, jm, jc)
    exact = exact | exact_lo
    good = (qk > 0) & (Ik > 0) & np.isfinite(qk) & np.isfinite(Ik)
    inside = (j > 0) & (j < n) & (q_target > qk[0]) & (q_target < qk[-1])
    jl = np.clip(j - 1, 0, n - 1)
    ok = (~exact) & inside & good[j] & good[jl]
    return order, exact, j, ok


def interp_loglog(
    q_target: np.ndarray,
    q_known: np.ndarray,
    I_known: np.ndarray,
) -> np.ndarray:
    """Intensity at *q_target* from a known curve (see :func:`interp_brackets`).

    Coinciding Q values return the measured intensity unchanged; between
    two positive points the value is log-log linear; anything else
    (outside the range, or bracketed by I ≤ 0 or non-finite points) is
    NaN. Returns I in linear units.
    """
    q_target = np.asarray(q_target, dtype=float)
    out = np.full(q_target.shape, np.nan, dtype=float)
    if np.asarray(q_known).size < 2:
        return out
    order, exact, j, ok = interp_brackets(q_target, q_known, I_known)
    qk = np.asarray(q_known, dtype=float)[order]
    Ik = np.asarray(I_known, dtype=float)[order]
    out[exact] = Ik[j[exact]]
    if np.any(ok):
        jj = j[ok]
        x0, x1 = np.log10(qk[jj - 1]), np.log10(qk[jj])
        y0, y1 = np.log10(Ik[jj - 1]), np.log10(Ik[jj])
        t = (np.log10(q_target[ok]) - x0) / (x1 - x0)
        out[ok] = 10.0 ** (y0 + t * (y1 - y0))
    return out


def interp_uncertainty_loglog(
    q_target: np.ndarray,
    q_known: np.ndarray,
    I_known: np.ndarray,
    dI_known: np.ndarray,
) -> np.ndarray:
    """Propagate uncertainty through log-log interpolation.

    Same validity rule as :func:`interp_loglog`. Coinciding Q values keep
    their measured σ. Between two positive points the *relative*
    uncertainty (dI/I) is interpolated linearly in log10(Q) and multiplied
    by the interpolated I, which preserves the signal-to-noise character
    of counting-statistics data.
    """
    q_target = np.asarray(q_target, dtype=float)
    out = np.full(q_target.shape, np.nan, dtype=float)
    if np.asarray(q_known).size < 2:
        return out
    order, exact, j, ok = interp_brackets(q_target, q_known, I_known)
    qk = np.asarray(q_known, dtype=float)[order]
    Ik = np.asarray(I_known, dtype=float)[order]
    dIk = np.asarray(dI_known, dtype=float)[order]
    out[exact] = np.abs(dIk[j[exact]])
    if np.any(ok):
        jj = j[ok]
        x0, x1 = np.log10(qk[jj - 1]), np.log10(qk[jj])
        r0, r1 = dIk[jj - 1] / Ik[jj - 1], dIk[jj] / Ik[jj]
        t = (np.log10(q_target[ok]) - x0) / (x1 - x0)
        rel = r0 + t * (r1 - r0)
        I_t = interp_loglog(q_target[ok], q_known, I_known)
        out[ok] = np.abs(rel * I_t)
    return out
