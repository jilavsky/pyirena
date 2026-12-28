"""Probe: can σ be estimated from the data alone, well enough for Sizes χ²?

Three estimators, all heteroscedastic (σ varies with q), compared on synthetic
data with exactly known σ:

  A  Difference-based (Gasser, Sroka & Jennen-Steinmetz 1986) pseudo-residuals
     of ln I vs ln q, windowed. No smoother, no tuning parameter.
  B  Whittaker smoother (3rd-difference penalty) on ln I, λ chosen by weighted
     GCV, re-weighted twice with its own σ estimate. Model-free.
  C  Tikhonov "smoothest size distribution" (spheres, 2nd-derivative penalty,
     unpenalised flat background), λ by weighted GCV, re-weighted twice.
     Uses the physical model, so model misfit leaks into σ.

Downstream check: Sizes MaxEnt volume fraction with each σ.

Run:  /opt/miniconda3/envs/pyirena/bin/python planning/sigma-estimate/probe.py
"""
import logging
import time
import warnings

import numpy as np

warnings.simplefilter("ignore")
logging.disable(logging.CRITICAL)
from pyirena.core.fit_runner import run_sizes  # noqa: E402
from pyirena.core.sizes import SizesDistribution  # noqa: E402

WIN = 10  # half-window (points) for local variance


def ff(q, r):
    x = np.outer(q, r)
    return (3 * (np.sin(x) - x * np.cos(x)) / x**3) ** 2


def spheres(q, mu_r=200.0, sg=0.25, vf=0.02):
    rf = np.geomspace(5, 3000, 6000)
    pv = vf * np.exp(-(np.log(rf) - np.log(mu_r)) ** 2 / (2 * sg * sg)) / (rf * sg * np.sqrt(2 * np.pi))
    V = 4 / 3 * np.pi * rf**3
    return np.trapezoid(ff(q, rf) * V * pv, rf, axis=1) * 100 * 1e-4


def local_mean(v, k=WIN):
    """Windowed mean with shrinking window at the ends."""
    c = np.concatenate([[0.0], np.cumsum(v)])
    n = len(v)
    i = np.arange(n)
    lo, hi = np.maximum(0, i - k), np.minimum(n, i + k + 1)
    return (c[hi] - c[lo]) / (hi - lo)


# ── A: difference-based ──────────────────────────────────────────────────────
def pseudo_res2(x, y):
    """Gasser et al. (1986) squared pseudo-residuals; E = σ² for locally linear y(x)."""
    a = (x[2:] - x[1:-1]) / (x[2:] - x[:-2])
    b = (x[1:-1] - x[:-2]) / (x[2:] - x[:-2])
    e = a * y[:-2] + b * y[2:] - y[1:-1]
    e2 = e**2 / (a**2 + b**2 + 1)
    return np.concatenate([[e2[0]], e2, [e2[-1]]])


def asinh_scale(q, I):
    """Noise floor c for y = asinh(I/c): linear-space σ where |I| is smallest."""
    sl = np.sqrt(local_mean(pseudo_res2(np.log(q), I)))
    low = np.abs(I) <= np.percentile(np.abs(I), 20)
    return max(np.median(sl[low]), 1e-12 * np.max(np.abs(I)))


def est_diff(q, I):
    c = asinh_scale(q, I)
    y = np.arcsinh(I / c)
    return np.sqrt(local_mean(pseudo_res2(np.log(q), y))) * np.sqrt(I**2 + c**2)


def est_diff_param(q, I, n_iter=6):
    """A, then σ² = c0 + c1·Ĩ + c2·Ĩ² fitted to absolute pseudo-residuals (gamma IRLS)."""
    from scipy.optimize import nnls
    c = asinh_scale(q, I)
    y = np.arcsinh(I / c)
    e2 = pseudo_res2(np.log(q), y) * (I**2 + c**2)   # absolute σ² samples
    It = np.abs(local_mean(I, 3))
    X = np.column_stack([np.ones_like(I), It, It**2])
    m = local_mean(e2)
    for _ in range(n_iter):
        w = 1 / np.maximum(m, 1e-300)
        coef, _ = nnls(X * w[:, None], e2 * w)
        m = X @ coef
    return np.sqrt(np.maximum(m, 1e-300))


# ── B / C: weighted linear smoother with GCV ─────────────────────────────────
def gcv_smoother(A, P, y, s, lams):
    """min Σ (y-Ax)²/s² + λ xᵀPx. Returns fitted, residual-variance factors."""
    W = 1 / s**2
    AtWA = A.T @ (A * W[:, None])
    scale = np.trace(AtWA) / max(np.trace(P), 1e-300)
    n = len(y)
    best = None
    for lam in lams:
        M = AtWA + lam * scale * P
        try:
            Minv = np.linalg.inv(M)
        except np.linalg.LinAlgError:
            continue
        H = A @ Minv @ (A.T * W[None, :])
        r = y - H @ y
        trH = np.trace(H)
        g = n * np.sum(W * r**2) / (n - trH) ** 2
        if best is None or g < best[0]:
            best = (g, H, r, lam)
    _, H, r, lam = best
    R = np.eye(n) - H
    var_shape = np.einsum("ij,j,ij->i", R, s**2, R)  # diag((I-H) S (I-H)ᵀ)
    return r, var_shape, lam


def iterate_sigma(A, P, y, s0, lams, n_iter=3):
    s = s0.copy()
    for _ in range(n_iter):
        r, vshape, lam = gcv_smoother(A, P, y, s, lams)
        ratio = r**2 / np.maximum(vshape, 1e-300)  # ≈ (σ_i/s_i)²
        s = s * np.sqrt(local_mean(ratio))
    return s, lam


def diff_matrix(n, d):
    D = np.eye(n)
    for _ in range(d):
        D = np.diff(D, axis=0)
    return D


def est_whittaker(q, I):
    c = asinh_scale(q, I)
    y = np.arcsinh(I / c)
    J = np.sqrt(I**2 + c**2)
    n = len(y)
    D = diff_matrix(n, 3)
    s_y, _ = iterate_sigma(np.eye(n), D.T @ D, y, est_diff(q, I) / J,
                           np.geomspace(1e-8, 1e2, 41))
    return s_y * J


def est_tikhonov_sizes(q, I):
    r = np.geomspace(20, 1500, 120)
    dr = np.gradient(r)
    G = ff(q, r) * (4 / 3 * np.pi * r**3) * dr * 100 * 1e-4
    A = np.column_stack([G, np.ones_like(q)])
    L = diff_matrix(len(r), 2)
    P = np.zeros((A.shape[1], A.shape[1]))
    P[:-1, :-1] = L.T @ L
    s, _ = iterate_sigma(A, P, I, est_diff(q, I), np.geomspace(1e-12, 1e2, 57))
    return s


# ── cases ────────────────────────────────────────────────────────────────────
def make_cases():
    rng = np.random.default_rng(1)
    q = np.geomspace(1e-3, 0.3, 250)
    bg = 0.5
    cases = {}

    I = spheres(q)
    sig = 0.02 * (I + bg)
    cases["1 p8: broad spheres, 2% of I+bg"] = (q, I + bg + sig * rng.standard_normal(q.size), sig, bg)

    # counting-like: σ ∝ sqrt(I+bg), relative 0.3 % at the top
    k = (0.003 ** 2) * (I.max() + bg)
    sig = np.sqrt(k * (I + bg))
    cases["2 broad spheres, Poisson-like"] = (q, I + bg + sig * rng.standard_normal(q.size), sig, bg)

    In = spheres(q, sg=0.06)
    sig = np.sqrt(k * (In + bg))
    cases["3 narrow spheres (oscillations)"] = (q, In + bg + sig * rng.standard_normal(q.size), sig, bg)

    # rebinned / interpolated data: neighbour-correlated noise
    w = rng.standard_normal(q.size + 2)
    corr = (0.25 * w[:-2] + 0.5 * w[1:-1] + 0.25 * w[2:]) / np.sqrt(0.375)
    sig = 0.02 * (I + bg)
    cases["4 correlated noise (rebinned)"] = (q, I + bg + sig * corr, sig, bg)

    # model mismatch for spheres: Porod upturn from large aggregates
    Ip = I + 0.3 * I.max() * (1e-3 / q) ** 4
    sig = np.sqrt(k * (Ip + bg))
    cases["5 spheres + Porod q^-4 upturn"] = (q, Ip + bg + sig * rng.standard_normal(q.size), sig, bg)

    # 1000 points (USAXS-like density)
    q2 = np.geomspace(1e-3, 0.3, 1000)
    I2 = spheres(q2)
    sig = np.sqrt(k * (I2 + bg))
    cases["6 broad spheres, 1000 pts"] = (q2, I2 + bg + sig * rng.standard_normal(q2.size), sig, bg)
    return cases


def summarise(name, est, sig):
    ratio = est / sig
    chi_factor = np.mean((sig / est) ** 2)  # χ²(est σ) / χ²(true σ)
    p10, p50, p90 = np.percentile(ratio, [10, 50, 90])
    return f"   {name:3s} σ_est/σ_true median {p50:5.2f}  [10–90%: {p10:4.2f}–{p90:4.2f}]  χ² factor {chi_factor:5.2f}"


def maxent_vf(q, Iobs, err, bg):
    s = SizesDistribution()
    s.r_min, s.r_max, s.n_bins = 20, 1500, 150
    s.contrast, s.method, s.background = 100, "maxent", bg
    r = run_sizes(s, q, Iobs, err).result
    return r["volume_fraction"], r["chi_squared"] / r["n_data"]


if __name__ == "__main__":
    for title, (q, Iobs, sig, bg) in make_cases().items():
        print(f"\n== case {title}  (n={q.size})")
        ests = {}
        for tag, fn in (("A", est_diff), ("Ap", est_diff_param), ("B", est_whittaker),
                        ("C", est_tikhonov_sizes)):
            t = time.perf_counter()
            ests[tag] = fn(q, Iobs)
            dt = time.perf_counter() - t
            print(summarise(tag, ests[tag], sig) + f"   ({dt:.2f} s)")
        if title[0] in "126":
            out = [("true σ", sig), ("5% invented", None)] + [(f"σ_{t}", e) for t, e in ests.items()]
            line = "   MaxEnt vf (true 0.02): " + "  ".join(
                f"{lab} {maxent_vf(q, Iobs, e, bg)[0]:.4f}" for lab, e in out)
            print(line)
