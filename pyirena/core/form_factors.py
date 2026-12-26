"""
Form factors for SAS size distribution analysis.

All functions return the form factor contribution per unit volume fraction,
in units suitable for direct use in the G-matrix:

    sphere_ff(q, r) → V(r) × F_norm²(Q, r)   [Å³]

The G-matrix is then:

    G[i, j] = sphere_ff(q[i], r[j]) × contrast × 1e-4   [cm^-1]

where contrast = (Δρ)² in units of 10^20 cm^-4, and the factor 1e-4 converts
the volume from Å³ to cm³ (1 Å³ = 1e-24 cm³; 1e-24 × 1e20 = 1e-4).

The G-matrix columns represent the scattered intensity per unit volume fraction
from monodisperse particles of radius r[j]:

    I(Q) [cm^-1] = Σ_j G[i,j] × φ_j

where φ_j is the volume fraction of particles in bin j (dimensionless).
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import j1 as _scipy_j1

# ──────────────────────────────────────────────────────────────────────────────
# Sphere form factor
# ──────────────────────────────────────────────────────────────────────────────

def _sphere_amplitude(qr: np.ndarray) -> np.ndarray:
    """
    Normalised sphere amplitude F(Qr).

    F(Qr) = 3 [sin(Qr) - Qr·cos(Qr)] / (Qr)³

    Small-Qr branch uses a Taylor expansion to avoid catastrophic cancellation.
    Large-Qr branch uses pure NumPy trig (sin/cos), which is AVX-vectorised and
    much faster than scipy.special.spherical_jn for large arrays.
    The identity used is:  3·j₁(x)/x = 3·(sin x − x·cos x) / x³.
    """
    out = np.empty_like(qr, dtype=float)
    small = qr < 1e-3
    # Taylor: F ≈ 1 - (Qr)²/10 + (Qr)⁴/280 + …
    qr2 = qr[small] ** 2
    out[small] = 1.0 - qr2 / 10.0 + qr2 ** 2 / 280.0
    x = qr[~small]
    # 3·(sin x − x·cos x) / x³  —  algebraically identical to 3·j₁(x)/x
    out[~small] = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)
    return out


def _sin_minus_x_cos(sin_x: np.ndarray, cos_x: np.ndarray,
                     x: np.ndarray, x_min: float) -> np.ndarray:
    """sin(x) − x·cos(x), accurate all the way down to x = 0.

    This combination is the r³-free core of Δρ·V(r)·f_sph(qr) (see
    :func:`_cs_g_from_pairs`). Written literally it cancels catastrophically as
    x → 0: the true value is ~x³/3 while both terms are ~x, so at qr = 1e-5
    only ~5 significant digits survive and by qr = 1e-7 the result is worthless.
    That is the Guinier plateau of a small particle at USAXS q — a regime real
    data reaches — so below the same 1e-3 threshold :func:`_sphere_amplitude`
    uses, the exact Taylor expansion is substituted:

        sin x − x·cos x = x³/3 − x⁵/30 + x⁷/840 = (x³/3)(1 − x²/10 + x⁴/280)

    Args:
        sin_x, cos_x: sin(x) and cos(x), already computed by the caller (which
            may have obtained them by angle addition rather than directly).
        x:     the argument itself.
        x_min: a lower bound on x over the whole array. Callers pass
            ``min(q)·min(r)``, which is exact for non-negative q and r and
            costs O(M+N) instead of a full pass, so the correction is skipped
            outright whenever no element is small.
    """
    out = sin_x - x * cos_x
    if x_min >= 1e-3:
        return out
    x2 = x * x
    return np.where(x < 1e-3,
                    (x2 * x / 3.0) * (1.0 - x2 / 10.0 + x2 * x2 / 280.0),
                    out)


def _shell_step_amplitude(q, radii, d_rhos, vol_factor: float = 1.0):
    """Σₖ Δρₖ · V(Rₖ) · f_sph(q·Rₖ), vectorised over (M,N).

    The generic centrosymmetric amplitude: one term per SLD step, each weighted
    by the volume enclosed at that step's outer boundary. Uses the same identity
    as :func:`_cs_g_from_pairs` — the r³ in V(r) cancels the one in f_sph, so
    the whole sum is ``4π/q³ · Σₖ Δρₖ·[sin(q·Rₖ) − q·Rₖ·cos(q·Rₖ)]`` and no
    volume array is ever formed.

    Args:
        q:          (M,1) column of Q values [Å⁻¹].
        radii:      sequence of (1,N) radius rows, innermost first [Å].
        d_rhos:     matching sequence of SLD steps [10⁻⁶ Å⁻²].
        vol_factor: extra constant volume factor — the aspect ratio for
                    spheroids, whose V = (4/3)π R³ · AR.

    Returns:
        (M,N) amplitude array.
    """
    q_lo = float(np.min(q))
    acc = None
    for r, d_rho in zip(radii, d_rhos):
        x = q * r
        term = d_rho * _sin_minus_x_cos(
            np.sin(x), np.cos(x), x, q_lo * float(np.min(r)))
        acc = term if acc is None else acc + term
    return (4.0 * np.pi * vol_factor / (q * q * q)) * acc


def sphere_ff(q: np.ndarray, r: float) -> np.ndarray:
    """
    Sphere form factor per unit volume fraction.

    Returns V(r) × F_norm²(Q, r)   [Å³]

    where V(r) = (4/3)π r³  and  F_norm = 3[sin(Qr) - Qr·cos(Qr)]/(Qr)³.

    At Q=0:  sphere_ff → V(r).
    Multiply by (Δρ)² × 1e-4 to get the scattering intensity per unit
    volume fraction in cm^-1.

    Args:
        q:  1-D array of Q values [Å^-1]
        r:  Sphere radius [Å]

    Returns:
        1-D array of length len(q)  [Å³]
    """
    q = np.asarray(q, dtype=float)
    V = (4.0 / 3.0) * np.pi * r ** 3
    F = _sphere_amplitude(q * r)
    return V * F ** 2


# ──────────────────────────────────────────────────────────────────────────────
# Spheroid / Ellipsoid form factor
# ──────────────────────────────────────────────────────────────────────────────

# Gauss-Legendre nodes and weights cached at module level.
# 50 points match the quadrature order used in Igor IR1R_CalcSpheroidFormFactor.
_GL_NODES, _GL_WEIGHTS = leggauss(50)

#: Orientation-average quadrature order as a function of |AR - 1|, as
#: (max |AR-1|, n_nodes) in increasing order.  See _orientation_nodes.
_SPHEROID_GL_TIERS = ((0.02, 4), (0.10, 8), (0.20, 16))


@lru_cache(maxsize=None)
def _gl_half(n: int):
    """Gauss-Legendre nodes/weights mapped onto cos(theta) in [0, 1]."""
    x, w = leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def _orientation_nodes(aspect_ratio: float, tiers=_SPHEROID_GL_TIERS):
    """Quadrature nodes/weights for a spheroid orientation average.

    Returns ``(cos_theta, weights)`` on cos(theta) in [0, 1], with the node
    count chosen from how far the particle is from spherical.

    The integrand only varies through r_eff(theta)/r, which sweeps the interval
    between 1 and AR.  A near-spherical particle therefore has a nearly
    constant integrand and reaches full double precision with a handful of
    nodes, while an elongated one needs the full 50.  Using 50 nodes
    regardless made a "Spheroid, AR = 1" population — which the GUI offers
    alongside "Sphere", and which users do pick — cost ~40x a sphere for an
    identical answer.

    The tiers in :data:`_SPHEROID_GL_TIERS` are set so the result matches the
    50-node reference (Igor IR1R_CalcSpheroidFormFactor) to better than 1e-8
    relative over 5 A <= r <= 5000 A and 1e-4 A^-1 <= q <= 1 A^-1; AR outside
    the last tier keeps all 50 nodes, so elongated particles are bit-for-bit
    unchanged.  Do not widen a tier without re-running
    ``test_spheroid_quadrature_matches_50_nodes``.

    ``tiers`` overrides that table.  The core-shell spheroid passes ``()`` so
    only the exact-sphere case is reduced: its amplitude carries two length
    scales (R_core and R_total), so the integrand oscillates faster than the
    plain spheroid's and the tiers above are *not* accurate enough for it
    (measured 3e-7 at AR = 1.05).  Reducing it needs its own calibration
    against R_total and the shell thickness.
    """
    d = abs(float(aspect_ratio) - 1.0)
    if d == 0.0:
        # Sphere: r_eff(theta) is constant, so a single node integrates the
        # average exactly.  (_build_g_spheroid short-circuits to the sphere
        # builder before reaching here; the core-shell spheroid path does not.)
        return _gl_half(1)
    for d_max, n in tiers:
        if d <= d_max:
            return _gl_half(n)
    return 0.5 * (_GL_NODES + 1.0), 0.5 * _GL_WEIGHTS


def spheroid_ff(q: np.ndarray, r: float, aspect_ratio: float = 1.0) -> np.ndarray:
    """
    Spheroid (oblate or prolate) form factor per unit volume fraction.

    Returns V_spheroid × ∫₀¹ F_norm²(Q, r_eff(θ)) d(cosθ)   [Å³]

    The spheroid semi-axes are (r, r, r·AR).  The amplitude at polar angle θ
    relative to Q is V_spheroid × F_norm(Q, r_eff(θ)) where:

        r_eff(θ) = r · √[1 + (AR²-1)·cos²(θ)]

    Integration over cos(θ) ∈ [0, 1] uses 50-point Gauss-Legendre quadrature,
    matching Igor IR1R_CalcSpheroidFormFactor.

    At AR=1 the result equals sphere_ff(q, r).

    Args:
        q:            1-D array of Q values [Å^-1]
        r:            Equatorial radius [Å]
        aspect_ratio: AR = polar/equatorial axis ratio (default 1 → sphere)

    Returns:
        1-D array of length len(q)  [Å³]
    """
    q = np.asarray(q, dtype=float)
    AR = float(aspect_ratio)

    if AR == 1.0:
        return sphere_ff(q, r)

    V = (4.0 / 3.0) * np.pi * r ** 3 * AR

    # Gauss-Legendre nodes on cos(θ) ∈ [0, 1]; order follows |AR − 1|.
    cos_t, weights = _orientation_nodes(AR)

    # r_eff for each (q, cos_theta) pair → shape (len(q), 50)
    r_eff = r * np.sqrt(1.0 + (AR ** 2 - 1.0) * cos_t[np.newaxis, :] ** 2)
    qr_eff = q[:, np.newaxis] * r_eff  # (len(q), 50)

    F_eff = _sphere_amplitude(qr_eff)  # (len(q), 50)  — F_norm for each θ

    # Integrand: V × F_norm²(Q, r_eff(θ))  [Å³]
    integrand = F_eff ** 2 * V         # (len(q), 50)
    result = integrand @ weights        # (len(q),)

    return result


# ──────────────────────────────────────────────────────────────────────────────
# G-matrix builder — fully vectorized (no Python loop over r bins)
# ──────────────────────────────────────────────────────────────────────────────

def _build_g_sphere(
    q: np.ndarray,
    r_grid: np.ndarray,
    contrast: float,
) -> np.ndarray:
    """Vectorized G matrix for sphere form factor.

    Computes the entire (M × N) matrix with a single NumPy broadcast, avoiding
    the Python loop over radius bins that the old per-column approach required.

    qr[i,j] = q[i] * r[j]   → _sphere_amplitude works on any-shaped array.
    G[i,j]  = V(r[j]) * F(qr[i,j])² * contrast * 1e-4
    """
    qr = q[:, np.newaxis] * r_grid[np.newaxis, :]   # (M, N)
    V  = (4.0 / 3.0) * np.pi * r_grid ** 3          # (N,)
    F  = _sphere_amplitude(qr)                        # (M, N)
    return V[np.newaxis, :] * F ** 2 * (contrast * 1e-4)   # (M, N)


def _build_g_spheroid(
    q: np.ndarray,
    r_grid: np.ndarray,
    contrast: float,
    aspect_ratio: float = 1.0,
) -> np.ndarray:
    """G matrix for spheroid form factor, per-r-bin loop over Gauss-Legendre.

    A fully-fused (M × N × K) tensor would be memory-bandwidth-bound at
    ~16 MB.  Instead we loop over N radius bins so each (M × K) = ~80 KB
    slice fits in L2 cache.  The per-bin NumPy overhead is small because
    _sphere_amplitude uses AVX-vectorised sin/cos (no scipy overhead).

    G[i,j] = V(r[j]) * ∫₀¹ F²(Q_i, r_eff(r_j, θ)) d(cosθ)
    """
    AR = float(aspect_ratio)

    # A spheroid of AR = 1 *is* a sphere: r_eff(θ) ≡ r, so all K orientations
    # carry the identical value and the average is the sphere result (verified
    # equal to 6e-16 relative).  Skipping the average here is what keeps a
    # "Spheroid, AR = 1" population from costing ~40x a "Sphere" one.
    if AR == 1.0:
        return _build_g_sphere(q, r_grid, contrast)

    cos_t, weights = _orientation_nodes(AR)   # (K,) — K follows |AR − 1|

    M, N = len(q), len(r_grid)
    G = np.empty((M, N), dtype=float)

    for j, r in enumerate(r_grid):
        V = (4.0 / 3.0) * np.pi * r ** 3 * AR
        # r_eff(θ) for this radius bin — shape (K,)
        r_eff  = r * np.sqrt(1.0 + (AR ** 2 - 1.0) * cos_t ** 2)
        # qr_eff[i, k] = q[i] * r_eff[k] — shape (M, K)
        qr_eff = q[:, np.newaxis] * r_eff[np.newaxis, :]
        F_eff  = _sphere_amplitude(qr_eff)   # (M, K)
        G[:, j] = V * (F_eff ** 2 @ weights)

    return G * (contrast * 1e-4)


# ──────────────────────────────────────────────────────────────────────────────
# Cylinder form factor
# ──────────────────────────────────────────────────────────────────────────────

def _j1_over_x(x: np.ndarray) -> np.ndarray:
    """J₁(x)/x with Taylor expansion for x < 1e-3 to avoid cancellation.

    As x → 0:  J₁(x)/x → 1/2 − x²/16 + x⁴/384 − …
    Multiply by 2 to get the normalised cylinder radial amplitude, which → 1.
    """
    out = np.empty_like(x, dtype=float)
    small = x < 1e-3
    x2 = x[small] ** 2
    out[small] = 0.5 - x2 / 16.0 + x2 ** 2 / 384.0
    out[~small] = _scipy_j1(x[~small]) / x[~small]
    return out


def _build_g_cylinder_ar(
    q: np.ndarray,
    r_grid: np.ndarray,
    contrast: float,
    aspect_ratio: float = 1.0,
) -> np.ndarray:
    """G matrix for a finite cylinder with aspect-ratio parameterisation.

    The cylinder has equatorial radius r (from the distribution) and
    half-length L = AR * r, so total height H = 2·AR·r.

    Volume per bin:  V(r) = π r² · 2L = 2π · AR · r³

    The orientationally-averaged form factor squared is integrated via
    50-point Gauss-Legendre quadrature over cos(α) ∈ [0, 1]:

        <F²(q)> = ∫₀¹ [2J₁(qr√(1−u²)) / (qr√(1−u²))]² · sinc²(qLu/π) du

    where  sinc(x) = sin(πx)/(πx)  (NumPy convention).

    At AR → 0:  thin disk limit.
    At AR ≫ 1:  long rod limit.
    At AR = 1:  cylinder with H = 2R.
    """
    AR = float(aspect_ratio)
    cos_t   = 0.5 * (_GL_NODES + 1.0)   # cos(α) nodes ∈ [0, 1],  shape (K,)
    weights = 0.5 * _GL_WEIGHTS          # GL weights with Jacobian,  shape (K,)
    sin_t   = np.sqrt(np.maximum(1.0 - cos_t ** 2, 0.0))   # sin(α)

    M, N = len(q), len(r_grid)
    G = np.empty((M, N), dtype=float)

    for j, r in enumerate(r_grid):
        L = AR * r                            # half-length [Å]
        V = 2.0 * np.pi * AR * r ** 3        # cylinder volume [Å³]

        # Radial (perpendicular) amplitude: 2 J₁(qr sinα) / (qr sinα)
        qr_perp = q[:, np.newaxis] * (r * sin_t)        # (M, K)
        F_perp  = 2.0 * _j1_over_x(qr_perp)            # (M, K); → 1 at qr_perp=0

        # Axial (parallel) amplitude: sin(qL cosα) / (qL cosα) = sinc(qLu/π)
        qL_par = q[:, np.newaxis] * (L * cos_t)         # (M, K)
        F_par  = np.sinc(qL_par / np.pi)                # (M, K); → 1 at qL_par=0

        G[:, j] = V * ((F_perp * F_par) ** 2 @ weights)

    return G * (contrast * 1e-4)


def _build_g_cylinder_length(
    q: np.ndarray,
    r_grid: np.ndarray,
    contrast: float,
    length: float = 100.0,
) -> np.ndarray:
    """G matrix for a finite cylinder with fixed absolute length.

    The cylinder has equatorial radius r (from the distribution) and a
    fixed total height H = length [Å] (half-length L = length/2), so the
    volume is V(r) = π r² · length (scales as r², not r³).

    The form factor is identical to cylinder_ar except L is constant:

        <F²(q)> = ∫₀¹ [2J₁(qr√(1−u²)) / (qr√(1−u²))]² · sinc²(qLu/π) du

    Useful for disk-like scatterers (small length) or rod-like (large length)
    when the physical thickness/length is known independently of the radius.
    """
    L = float(length) / 2.0              # half-length [Å]
    cos_t   = 0.5 * (_GL_NODES + 1.0)
    weights = 0.5 * _GL_WEIGHTS
    sin_t   = np.sqrt(np.maximum(1.0 - cos_t ** 2, 0.0))

    M, N = len(q), len(r_grid)
    G = np.empty((M, N), dtype=float)

    # Axial factor is constant across all r bins (L is fixed)
    qL_par = q[:, np.newaxis] * (L * cos_t)             # (M, K)
    F_par  = np.sinc(qL_par / np.pi)                    # (M, K)

    for j, r in enumerate(r_grid):
        V = np.pi * r ** 2 * float(length)              # cylinder volume [Å³]

        qr_perp = q[:, np.newaxis] * (r * sin_t)        # (M, K)
        F_perp  = 2.0 * _j1_over_x(qr_perp)            # (M, K)

        G[:, j] = V * ((F_perp * F_par) ** 2 @ weights)

    return G * (contrast * 1e-4)


# ──────────────────────────────────────────────────────────────────────────────
# Core-Shell form factors
# ──────────────────────────────────────────────────────────────────────────────
#
# SLD convention: sld_core, sld_shell, sld_solvent are in units of 10⁻⁶ Å⁻².
# The contrast embedded in the amplitude is:
#   Δρ_c = (sld_core − sld_shell)   × 1e-6  [Å⁻²]
#   Δρ_s = (sld_shell − sld_solvent) × 1e-6  [Å⁻²]
#
# The scattering amplitude for a core-shell sphere (real, centrosymmetric):
#   F_cs = Δρ_c · V_core · f_sph(q·R_core)
#         + Δρ_s · V_total · f_sph(q·R_total)
#
# G[i,j] = F_cs²(q_i, R_c[j], R_t[j]) / V_total(r_t[j]) × 1e-4  [cm⁻¹]
#
# Unit derivation:
#   F_cs = Δρ [10⁻⁶ Å⁻²] × V [Å³]  →  implicit units 10⁻⁶ Å
#   Physical: F_A [cm] = F_cs × 10¹⁰ [cm⁻²/unit] × 10⁻²⁴ [cm³/ų] = F_cs × 10⁻¹⁴
#   |F_A|² [cm²] = F_cs² × 10⁻²⁸
#   I [cm⁻¹] = (φ/V_t) × |F_A|² = φ × F_cs²/(V_t × 10⁻²⁴) × 10⁻²⁸
#            = φ × F_cs²/V_t × 10⁻⁴
#   → G = F_cs²/V_t × 1e-4  where V_t in Å³
#
# VOLUME CONVENTION: V_total = (4/3)π R_total³ is the volume of the
# ENTIRE particle (core + shell).  The ``scale`` parameter encodes the
# total-particle volume fraction Vf, NOT the core-only volume fraction.
#
# DECISION (Jan Ilavsky, 26-12-2026, year-end review finding 18): this is
# the only volume definition, on purpose.  Users disagree about "the particle
# volume" of a core-shell particle (shell only when the core matches the
# solvent, core only, or core + shell), and Igor Irena lets the user declare
# it.  That choice multiplied GUI options and arguments, and every downstream
# quantity (volume fraction, number density, number<->volume conversion,
# specific surface) and every reader of saved results then had to know which
# definition was used.  pyIrena keeps one documented convention
# (docs/tools/modeling.md, "Volume convention") and converts nothing.
# Revisit only if users ask; a selectable definition would have to be stored
# with the results so old files keep their meaning.  Also applies to
# core-shell-shell and core-shell spheroids (see ensemble_rg below).
#
# The `contrast` argument is accepted for API consistency but ignored.
#
# Polydispersity modes — what the r_grid axis represents:
#   by_core:  r_grid = R_core;  R_total = R_core + t_shell
#   by_shell: r_grid = t_shell; R_total = r_core_fixed + t_shell
#   by_total: r_grid = R_total; R_core  = R_total − t_shell


def _coreshell_f(
    q: np.ndarray,
    r_c: float,
    r_t: float,
    d_rho_c: float,
    d_rho_s: float,
) -> np.ndarray:
    """Core-shell sphere amplitude for a single (R_core, R_total) pair.

    Returns F_cs(q) [Å³ · Å⁻² · 10⁻⁶] — a 1-D array over q values.

    Args:
        q:       Q values [Å⁻¹], shape (M,)
        r_c:     Core radius [Å]
        r_t:     Total (outer) radius [Å]; must be ≥ r_c
        d_rho_c: ρ_core − ρ_shell  in 10⁻⁶ Å⁻²
        d_rho_s: ρ_shell − ρ_solvent in 10⁻⁶ Å⁻²
    """
    V_c = (4.0 / 3.0) * np.pi * r_c ** 3
    V_t = (4.0 / 3.0) * np.pi * r_t ** 3
    F_c = _sphere_amplitude(q * r_c)   # (M,)
    F_t = _sphere_amplitude(q * r_t)   # (M,)
    return d_rho_c * V_c * F_c + d_rho_s * V_t * F_t


def _cs_g_from_pairs(
    q: np.ndarray,
    r_c_arr: np.ndarray,
    r_t_arr: np.ndarray,
    sld_core: float,
    sld_shell: float,
    sld_solvent: float,
) -> np.ndarray:
    """Build G matrix from pre-computed (R_core, R_total) arrays.

    G[i,j] = F_cs²(q_i, r_c[j], r_t[j]) / V_total(r_t[j]) × 1e-4  [cm⁻¹]

    Unit derivation (SLDs in 10⁻⁶ Å⁻², volumes in Å³):
      F_cs has implicit units 10⁻⁶ Å⁻² × Å³ = 10⁻⁶ Å
      Physical amplitude F_A [cm] = F_cs × 10⁻¹⁴
      Intensity per Vf = |F_A|² / V_total = F_cs² × 10⁻²⁸ / (V_t × 10⁻²⁴)
                       = F_cs² / V_t × 10⁻⁴  [cm⁻¹]

    Fully vectorised over both axes — this runs once per fit iteration, so the
    former Python loop over radius bins dominated the whole Modeling fit. Two
    algebraic identities keep the vectorised form cheap:

    1. Δρ·V(r)·f_sph(qr) = 4π·Δρ·[sin(qr) − qr·cos(qr)] / q³, because the r³ in
       V(r) cancels the r³ in f_sph's denominator. One divide by q³ replaces a
       full (M,N) volume array.
    2. When the shell thickness R_total − R_core is the same in every bin (the
       ``by_core`` and ``by_total`` polydispersity modes), sin/cos(q·R_core)
       follow from sin/cos(q·R_total) by angle addition, halving the
       transcendental work.

    Agreement with the per-bin loop was verified to ~1e-13 relative-to-peak
    across all three polydispersity modes, and per-element down to qr = 1e-8.
    """
    d_rho_c = float(sld_core)   - float(sld_shell)    # 10⁻⁶ Å⁻²
    d_rho_s = float(sld_shell)  - float(sld_solvent)  # 10⁻⁶ Å⁻²

    q   = np.asarray(q,       dtype=float)[:, None]   # (M,1)
    r_c = np.asarray(r_c_arr, dtype=float)[None, :]   # (1,N)
    r_t = np.asarray(r_t_arr, dtype=float)[None, :]   # (1,N)

    x_t = q * r_t
    sin_t = np.sin(x_t)
    cos_t = np.cos(x_t)

    t_shell = r_t - r_c
    if t_shell.shape[1] > 1 and np.ptp(t_shell) <= 1e-12 * max(abs(float(t_shell[0, 0])), 1.0):
        # Constant shell: sin/cos(q·R_core) = sin/cos(q·R_total − q·t) by angle
        # addition, using only a length-M pair of trig evaluations.
        a = q * float(t_shell[0, 0])
        sin_a = np.sin(a)
        cos_a = np.cos(a)
        sin_c = sin_t * cos_a - cos_t * sin_a
        cos_c = cos_t * cos_a + sin_t * sin_a
    else:
        x_c0 = q * r_c
        sin_c = np.sin(x_c0)
        cos_c = np.cos(x_c0)

    x_c = q * r_c
    q_lo = float(np.min(q))
    core  = _sin_minus_x_cos(sin_c, cos_c, x_c, q_lo * float(np.min(r_c)))
    total = _sin_minus_x_cos(sin_t, cos_t, x_t, q_lo * float(np.min(r_t)))

    pre = 4.0 * np.pi / (q * q * q)
    F = pre * (d_rho_c * core + d_rho_s * total)

    V_t = (4.0 / 3.0) * np.pi * r_t ** 3              # total sphere volume [Å³]
    return (F * F) / V_t * 1e-4   # convert to cm⁻¹ per unit vol-frac


def _build_g_cs_sphere_by_core(
    q: np.ndarray, r_grid: np.ndarray, contrast: float,
    sld_core: float = 10.0, sld_shell: float = 1.0,
    sld_solvent: float = 9.46, t_shell: float = 20.0,
) -> np.ndarray:
    """Core-Shell Sphere G matrix — distribution over core radius.

    r_grid = R_core;  R_total = R_core + t_shell (constant)
    """
    r_t = r_grid + float(t_shell)
    return _cs_g_from_pairs(q, r_grid, r_t, sld_core, sld_shell, sld_solvent)


def _build_g_cs_sphere_by_shell(
    q: np.ndarray, r_grid: np.ndarray, contrast: float,
    sld_core: float = 10.0, sld_shell: float = 1.0,
    sld_solvent: float = 9.46, r_core_fixed: float = 50.0,
) -> np.ndarray:
    """Core-Shell Sphere G matrix — distribution over shell thickness.

    r_grid = t_shell;  R_core = r_core_fixed (constant);  R_total = R_core + t_shell
    """
    r_c = np.full_like(r_grid, float(r_core_fixed))
    r_t = r_c + r_grid
    return _cs_g_from_pairs(q, r_c, r_t, sld_core, sld_shell, sld_solvent)


def _build_g_cs_sphere_by_total(
    q: np.ndarray, r_grid: np.ndarray, contrast: float,
    sld_core: float = 10.0, sld_shell: float = 1.0,
    sld_solvent: float = 9.46, t_shell: float = 20.0,
) -> np.ndarray:
    """Core-Shell Sphere G matrix — distribution over total outer radius.

    r_grid = R_total;  R_core = R_total − t_shell (constant shell thickness)
    Bins where R_total ≤ t_shell are treated as zero-shell (R_core = 0).
    """
    t = float(t_shell)
    r_c = np.maximum(r_grid - t, 0.0)
    return _cs_g_from_pairs(q, r_c, r_grid, sld_core, sld_shell, sld_solvent)


# ──────────────────────────────────────────────────────────────────────────────
# Core-Shell-Shell sphere form factor
# ──────────────────────────────────────────────────────────────────────────────
#
# A sphere with a core and TWO concentric shells.  Same SLD/contrast and unit
# conventions as the core-shell sphere above (SLDs in 10⁻⁶ Å⁻²).  The amplitude
# is the standard sum of three centrosymmetric sphere contributions, each
# weighted by the SLD step crossed at its outer boundary:
#
#   F_css = Δρ₁ · V_core  · f_sph(q·R_core)
#         + Δρ₂ · V_mid   · f_sph(q·R_mid)
#         + Δρ₃ · V_total · f_sph(q·R_total)
#
#   Δρ₁ = (sld_core   − sld_shell1)   × 1e-6  [Å⁻²]
#   Δρ₂ = (sld_shell1 − sld_shell2)   × 1e-6  [Å⁻²]
#   Δρ₃ = (sld_shell2 − sld_solvent)  × 1e-6  [Å⁻²]
#
# G[i,j] = F_css²(q_i) / V_total(R_total[j]) × 1e-4  [cm⁻¹]
# V_total = (4/3)π R_total³ is the ENTIRE particle, so ``scale`` encodes the
# total-particle volume fraction.
#
# Polydispersity is over the CORE radius only:
#   r_grid = R_core;  R_mid = R_core + t_shell1;  R_total = R_mid + t_shell2
# Both shell thicknesses are fixed parameters.


def _coreshell_shell_f(
    q: np.ndarray,
    r_c: float,
    r_m: float,
    r_t: float,
    d_rho_1: float,
    d_rho_2: float,
    d_rho_3: float,
) -> np.ndarray:
    """Core-shell-shell sphere amplitude for a single (R_core, R_mid, R_total).

    Returns F_css(q) [Å³ · Å⁻² · 10⁻⁶] — a 1-D array over q values.
    """
    V_c = (4.0 / 3.0) * np.pi * r_c ** 3
    V_m = (4.0 / 3.0) * np.pi * r_m ** 3
    V_t = (4.0 / 3.0) * np.pi * r_t ** 3
    F_c = _sphere_amplitude(q * r_c)
    F_m = _sphere_amplitude(q * r_m)
    F_t = _sphere_amplitude(q * r_t)
    return d_rho_1 * V_c * F_c + d_rho_2 * V_m * F_m + d_rho_3 * V_t * F_t


def _build_g_css_sphere_by_core(
    q: np.ndarray, r_grid: np.ndarray, contrast: float,
    sld_core: float = 10.0, sld_shell1: float = 1.0, sld_shell2: float = 5.0,
    sld_solvent: float = 9.46, t_shell1: float = 20.0, t_shell2: float = 20.0,
) -> np.ndarray:
    """Core-Shell-Shell Sphere G matrix — distribution over core radius.

    r_grid = R_core;  R_mid = R_core + t_shell1;  R_total = R_mid + t_shell2.
    The ``contrast`` argument is accepted for API consistency but ignored.

    Vectorised over both axes with the same r³-cancellation identity as
    :func:`_cs_g_from_pairs`, one term per SLD step instead of two.
    """
    r_c = np.asarray(r_grid, dtype=float)
    r_m = r_c + float(t_shell1)
    r_t = r_m + float(t_shell2)

    d_rho_1 = float(sld_core)   - float(sld_shell1)
    d_rho_2 = float(sld_shell1) - float(sld_shell2)
    d_rho_3 = float(sld_shell2) - float(sld_solvent)

    q2 = np.asarray(q, dtype=float)[:, None]              # (M,1)
    F = _shell_step_amplitude(
        q2,
        (r_c[None, :], r_m[None, :], r_t[None, :]),
        (d_rho_1, d_rho_2, d_rho_3),
    )
    V_t = (4.0 / 3.0) * np.pi * r_t[None, :] ** 3
    return (F * F) / V_t * 1e-4


def _cs_spheroid_g_from_pairs(
    q: np.ndarray,
    r_c_arr: np.ndarray,
    r_t_arr: np.ndarray,
    sld_core: float,
    sld_shell: float,
    sld_solvent: float,
    aspect_ratio: float,
) -> np.ndarray:
    """Core-Shell Spheroid G matrix from (R_core, R_total) arrays.

    Orientational average via 50-point Gauss-Legendre quadrature over
    cos(α) ∈ [0, 1].  The spheroid semi-axes are (R, R, R·AR) for
    both the core and total particle, sharing the same AR.

    The core-shell spheroid amplitude at angle α:
      F(q, α) = Δρ_c · V_core · f_sph(q · r_eff(R_core, α))
               + Δρ_s · V_total· f_sph(q · r_eff(R_total, α))
    where r_eff(R, α) = R · √[1 + (AR²−1)·cos²(α)]

    The exact orientation average of the squared amplitude is:
      ⟨F²⟩ = ∫₀¹ F²(q, α) d(cosα)  ≈  Σₖ wₖ · F²(q, αₖ)

    The quadrature loop runs over the K orientations rather than the N radius
    bins: each iteration is then one fully vectorised (M,N) evaluation, and
    there are far fewer of them (K = 50 against N = 200 or more in a typical
    fit). Stretching a radius by ``stretch[k]`` is the same as stretching q, so
    each orientation reduces to the ordinary sphere-shell amplitude evaluated
    on a scaled q.
    """
    AR = float(aspect_ratio)
    # tiers=() — only AR == 1 is reduced here; see _orientation_nodes.
    cos_a, weights = _orientation_nodes(AR, tiers=())
    stretch = np.sqrt(1.0 + (AR ** 2 - 1.0) * cos_a ** 2)   # (K,)

    d_rho_c = float(sld_core)  - float(sld_shell)
    d_rho_s = float(sld_shell) - float(sld_solvent)

    q   = np.asarray(q,       dtype=float)[:, None]   # (M,1)
    r_c = np.asarray(r_c_arr, dtype=float)[None, :]   # (1,N)
    r_t = np.asarray(r_t_arr, dtype=float)[None, :]   # (1,N)

    acc = np.zeros((q.shape[0], r_c.shape[1]), dtype=float)
    for w_k, s_k in zip(weights, stretch):
        F = _shell_step_amplitude(
            q * s_k, (r_c, r_t), (d_rho_c, d_rho_s), vol_factor=AR)
        acc += w_k * F * F

    V_t = (4.0 / 3.0) * np.pi * r_t ** 3 * AR
    return acc / V_t * 1e-4


def _build_g_cs_spheroid_by_core(
    q: np.ndarray, r_grid: np.ndarray, contrast: float,
    sld_core: float = 10.0, sld_shell: float = 1.0,
    sld_solvent: float = 9.46, t_shell: float = 20.0,
    aspect_ratio: float = 1.0,
) -> np.ndarray:
    """Core-Shell Spheroid G matrix — distribution over core radius.

    r_grid = R_core;  R_total = R_core + t_shell.
    Both core and shell share the same aspect ratio AR.
    """
    r_t = r_grid + float(t_shell)
    return _cs_spheroid_g_from_pairs(
        q, r_grid, r_t, sld_core, sld_shell, sld_solvent, aspect_ratio
    )


def _build_g_cs_spheroid_by_total(
    q: np.ndarray, r_grid: np.ndarray, contrast: float,
    sld_core: float = 10.0, sld_shell: float = 1.0,
    sld_solvent: float = 9.46, t_shell: float = 20.0,
    aspect_ratio: float = 1.0,
) -> np.ndarray:
    """Core-Shell Spheroid G matrix — distribution over total outer radius.

    r_grid = R_total;  R_core = R_total − t_shell.
    """
    t = float(t_shell)
    r_c = np.maximum(r_grid - t, 0.0)
    return _cs_spheroid_g_from_pairs(
        q, r_c, r_grid, sld_core, sld_shell, sld_solvent, aspect_ratio
    )


#: Vectorized G-matrix builders, keyed by shape name.
_G_BUILDERS: dict[str, callable] = {
    'sphere':               _build_g_sphere,
    'spheroid':             _build_g_spheroid,
    'cylinder_ar':          _build_g_cylinder_ar,
    'cylinder_length':      _build_g_cylinder_length,
    'cs_sphere_by_core':    _build_g_cs_sphere_by_core,
    'cs_sphere_by_shell':   _build_g_cs_sphere_by_shell,
    'cs_sphere_by_total':   _build_g_cs_sphere_by_total,
    'css_sphere_by_core':   _build_g_css_sphere_by_core,
    'cs_spheroid_by_core':  _build_g_cs_spheroid_by_core,
    'cs_spheroid_by_total': _build_g_cs_spheroid_by_total,
}


#: Extra parameters each form factor takes, beyond the radius grid.
#:
#: The single source of truth for "which knobs does this shape have".  It used
#: to live in ``gui/modeling_panel.py``, which meant the api/control layer —
#: ``core`` and ``api`` may not import ``gui`` — could not tell an agent what a
#: core-shell model needs.  The GUI now reads these lists too, so a new form
#: factor is declared once, here, next to its G-matrix builder.
FORM_FACTOR_PARAMS: dict[str, list[str]] = {
    'sphere':               [],
    'spheroid':             ['aspect_ratio'],
    'cylinder_ar':          ['aspect_ratio'],
    'cylinder_length':      ['length'],
    'cs_sphere_by_core':    ['sld_core', 'sld_shell', 'sld_solvent', 't_shell'],
    'cs_sphere_by_shell':   ['sld_core', 'sld_shell', 'sld_solvent', 'r_core_fixed'],
    'cs_sphere_by_total':   ['sld_core', 'sld_shell', 'sld_solvent', 't_shell'],
    'css_sphere_by_core':   ['sld_core', 'sld_shell1', 'sld_shell2', 'sld_solvent',
                             't_shell1', 't_shell2'],
    'cs_spheroid_by_core':  ['sld_core', 'sld_shell', 'sld_solvent', 't_shell',
                             'aspect_ratio'],
    'cs_spheroid_by_total': ['sld_core', 'sld_shell', 'sld_solvent', 't_shell',
                             'aspect_ratio'],
}

#: Starting value and fitting bounds for each form-factor parameter,
#: as ``(value, lo, hi)``.  SLDs are in 10⁻⁶ Å⁻²; thicknesses and radii in Å.
#: The solvent default is water (9.46 × 10⁻⁶ Å⁻²).
FORM_FACTOR_PARAM_DEFAULTS: dict[str, tuple] = {
    'aspect_ratio':  (1.0,   0.001,  1000.0),
    'length':        (100.0, 0.1,    1e6),
    'sld_core':      (10.0,  -100.0, 100.0),
    'sld_shell':     (1.0,   -100.0, 100.0),
    'sld_shell1':    (1.0,   -100.0, 100.0),
    'sld_shell2':    (5.0,   -100.0, 100.0),
    'sld_solvent':   (9.46,  -100.0, 100.0),
    't_shell':       (20.0,  0.1,    1e4),
    't_shell1':      (20.0,  0.1,    1e4),
    't_shell2':      (20.0,  0.1,    1e4),
    'r_core_fixed':  (50.0,  0.1,    1e6),
}

#: Form factors whose SLDs encode the contrast internally, so a separate
#: contrast multiplier is meaningless and is pinned to 1.0.
CONTRAST_FREE_FORM_FACTORS: frozenset = frozenset(FORM_FACTOR_PARAMS) - {
    'sphere', 'spheroid', 'cylinder_ar', 'cylinder_length',
}


# ──────────────────────────────────────────────────────────────────────────────
# Particle geometry — volume, Rg², S/V per radius bin
# ──────────────────────────────────────────────────────────────────────────────
#
# The single definition of each shape's geometry, kept beside the G builders so
# the volume the G matrix is normalised by and the volume Modeling uses to turn
# a volume distribution into a number distribution cannot drift apart again
# (they had: core-shell-shell fell back to the core sphere, spheroids lost their
# aspect ratio).  ``test_form_factor_geometry.py`` checks every registered shape
# against its own G matrix at Q → 0.
#
# VOLUME CONVENTION (unchanged): the volume of the ENTIRE particle, core plus
# all shells, so ``scale`` is the whole-particle volume fraction.  The only
# definition by decision; see the DECISION note at the core-shell builders.

#: Core-shell shapes: polydispersity axis → concentric interfaces.
_CORE_SHELL_SHAPES = frozenset({
    'cs_sphere_by_core', 'cs_sphere_by_shell', 'cs_sphere_by_total',
    'css_sphere_by_core', 'cs_spheroid_by_core', 'cs_spheroid_by_total',
})


def _param(params: dict, name: str) -> float:
    """Shape parameter *name*, falling back to the same default the builders use."""
    value = params.get(name)
    if value is None:
        value = FORM_FACTOR_PARAM_DEFAULTS[name][0]
    return float(value)


def spheroid_sv_factor(aspect_ratio: float) -> float:
    """Surface-to-volume factor C of a spheroid: ``S/V = C / r``.

    Semi-axes ``r, r, r·AR``.  C = 1.5·g(AR)/AR with g the surface shape factor
    (g = 2, C = 3 for a sphere).  Same formula as Size Distribution uses.
    """
    AR = float(aspect_ratio)
    if AR <= 0.0 or abs(AR - 1.0) < 1e-6:
        return 3.0
    if AR > 1.0:                       # prolate
        e = math.sqrt(1.0 - 1.0 / AR ** 2)
        g = 1.0 + (AR / e) * math.asin(e)
    else:                              # oblate
        e = math.sqrt(1.0 - AR ** 2)
        g = 1.0 + (AR ** 2 / e) * math.atanh(e)
    return 1.5 * g / AR


def core_shell_interfaces(
    shape: str, r_grid: np.ndarray, **shape_params,
) -> tuple[list[tuple[np.ndarray, float]], float]:
    """Concentric interfaces of a core-shell shape.

    Returns ``(interfaces, aspect_ratio)`` where ``interfaces`` lists
    ``(R_k, Δρ_k)`` from the innermost interface outward: ``R_k`` is the radius
    array of that interface per bin [Å] and ``Δρ_k`` the SLD step crossed going
    outward through it [10⁻⁶ Å⁻²].  The amplitude is ``Σ Δρ_k V_k f(q R_k)``,
    exactly as in the G builders.  Spheres return ``aspect_ratio = 1``.

    Raises:
        ValueError: *shape* is not a core-shell shape.
    """
    r = np.asarray(r_grid, dtype=float)
    p = shape_params
    if shape == 'css_sphere_by_core':
        r_m = r + _param(p, 't_shell1')
        r_t = r_m + _param(p, 't_shell2')
        s_c, s_1, s_2, s_0 = (_param(p, 'sld_core'), _param(p, 'sld_shell1'),
                              _param(p, 'sld_shell2'), _param(p, 'sld_solvent'))
        return [(r, s_c - s_1), (r_m, s_1 - s_2), (r_t, s_2 - s_0)], 1.0
    if shape in ('cs_sphere_by_core', 'cs_spheroid_by_core'):
        r_c, r_t = r, r + _param(p, 't_shell')
    elif shape == 'cs_sphere_by_shell':
        r_c = np.full_like(r, _param(p, 'r_core_fixed'))
        r_t = r_c + r
    elif shape in ('cs_sphere_by_total', 'cs_spheroid_by_total'):
        r_c, r_t = np.maximum(r - _param(p, 't_shell'), 0.0), r
    else:
        raise ValueError(f"'{shape}' is not a core-shell shape")
    s_c, s_s, s_0 = _param(p, 'sld_core'), _param(p, 'sld_shell'), _param(p, 'sld_solvent')
    AR = _param(p, 'aspect_ratio') if 'spheroid' in shape else 1.0
    return [(r_c, s_c - s_s), (r_t, s_s - s_0)], AR


def particle_geometry(shape: str, r_grid: np.ndarray, **shape_params) -> dict:
    """Per-bin geometry of one particle of *shape* at each radius in *r_grid*.

    Returns a dict of arrays matching ``r_grid``:

    * ``volume``  — whole-particle volume [Å³] (the G-matrix normalisation).
    * ``rg2``     — squared radius of gyration [Å²] of the particle's own
      scattering, i.e. what the Guinier slope of its form factor gives.  For
      core-shell shapes this is contrast weighted:
      ``Σ Δρ_k V_k g R_k² / Σ Δρ_k V_k`` with ``g = (2 + AR²)/5``; where the
      particle is contrast matched (denominator ≈ 0) the geometric value of the
      outer surface is used.
    * ``sv``      — surface-to-volume ratio S/V [Å⁻¹]; outer surface only for
      core-shell shapes.
    * ``r_outer`` — outer equatorial radius [Å].
    * ``i0_weight`` — forward intensity per unit volume fraction, up to the
      population's common contrast factor: ``V`` for uniform shapes,
      ``(Σ Δρ_k V_k)² / V`` for core-shell shapes (number density =
      φ / V, the module's volume convention). Weights the per-particle Rg² in
      :func:`ensemble_rg`.

    Raises:
        ValueError: unknown *shape*.
    """
    r = np.asarray(r_grid, dtype=float)
    p = shape_params
    with np.errstate(divide='ignore', invalid='ignore'):
        safe_r = np.maximum(r, 1e-30)
        if shape == 'sphere':
            V = (4.0 / 3.0) * np.pi * r ** 3
            return {'volume': V, 'rg2': 0.6 * r ** 2,
                    'sv': 3.0 / safe_r, 'r_outer': r, 'i0_weight': V}
        if shape == 'spheroid':
            AR = _param(p, 'aspect_ratio')
            V = (4.0 / 3.0) * np.pi * r ** 3 * AR
            return {'volume': V,
                    'rg2': (2.0 + AR ** 2) / 5.0 * r ** 2,
                    'sv': spheroid_sv_factor(AR) / safe_r, 'r_outer': r,
                    'i0_weight': V}
        if shape in ('cylinder_ar', 'cylinder_length'):
            # Total height H: 2·AR·r (half-length AR·r) or the fixed length.
            if shape == 'cylinder_ar':
                H = 2.0 * _param(p, 'aspect_ratio') * r
            else:
                H = np.full_like(r, _param(p, 'length'))
            safe_H = np.maximum(H, 1e-30)
            V = np.pi * r ** 2 * H
            return {'volume': V,
                    'rg2': r ** 2 / 2.0 + H ** 2 / 12.0,
                    'sv': 2.0 / safe_r + 2.0 / safe_H,      # side + two end caps
                    'r_outer': r, 'i0_weight': V}
        if shape in _CORE_SHELL_SHAPES:
            interfaces, AR = core_shell_interfaces(shape, r, **p)
            r_out = interfaces[-1][0]
            g = (2.0 + AR ** 2) / 5.0
            weights = [d_rho * (4.0 / 3.0) * np.pi * R ** 3 for R, d_rho in interfaces]
            den = sum(weights)
            num = sum(w * g * R ** 2 for w, (R, _) in zip(weights, interfaces))
            scale = sum(np.abs(w) for w in weights)
            matched = np.abs(den) <= 1e-12 * np.maximum(scale, 1e-300)
            rg2 = np.where(matched, g * r_out ** 2, num / np.where(matched, 1.0, den))
            V = (4.0 / 3.0) * np.pi * r_out ** 3 * AR
            # Forward amplitude Σ Δρ_k V_k (weights carry AR through R_k³ only,
            # so multiply it in here); I(0) per volume fraction = A0² / V.
            A0 = den * AR
            return {'volume': V,
                    'rg2': rg2,
                    'sv': spheroid_sv_factor(AR) / np.maximum(r_out, 1e-30),
                    'r_outer': r_out,
                    'i0_weight': A0 ** 2 / np.maximum(V, 1e-300)}
    raise ValueError(f"Unknown shape '{shape}'. Supported: {sorted(_G_BUILDERS)}")


def ensemble_rg(shape: str, r_grid: np.ndarray, distribution: np.ndarray,
                **shape_params) -> float:
    """Radius of gyration of a size distribution of *shape* particles [Å].

    The Guinier Rg of the population's form-factor scattering, i.e. what a
    Guinier fit to the model curve extended to Q → 0 gives:

        Rg² = Σ w_k Rg_k² / Σ w_k,    w_k = P(r_k) Δr_k · i0_weight_k

    with ``Rg_k`` and ``i0_weight_k`` from :func:`particle_geometry` (for
    uniform particles w_k ∝ φ_k V_k, the familiar ⟨R⁸⟩/⟨R⁶⟩ number
    weighting for spheres). Structure factors are not included.

    This replaces the volume-weighted RMS radius √(∫r²P dr / ∫P dr) that
    Igor Irena reports as "Rg" (``IR2L_CalculateRg``, which notes it is
    "valid for spheres only"); that quantity is still available as
    :func:`volume_rms_radius` (decided 26-12-2026, year-end review 52).

    Note: the weight grows as R³ times the volume fraction, so Rg is
    dominated by the largest particles and by any spurious weight in the
    largest bins of an inversion.

    Args:
        shape: Particle shape (see :func:`particle_geometry`).
        r_grid: Bin-centre radii [Å].
        distribution: Volume distribution P(r) [volume fraction / Å].
        **shape_params: Shape parameters (aspect ratio, length, SLDs …).

    Returns:
        Rg in Å; 0.0 when the distribution carries no scattering weight.
    """
    r = np.asarray(r_grid, dtype=float)
    P = np.asarray(distribution, dtype=float)
    geom = particle_geometry(shape, r, **shape_params)
    w = P * geom["i0_weight"] * bin_widths(r)          # per-bin amounts × I(0) weight
    den = float(np.sum(w))
    if not np.isfinite(den) or den <= 0:
        return 0.0
    return float(np.sqrt(max(float(np.sum(w * geom['rg2'])) / den, 0.0)))


def volume_rms_radius(r_grid: np.ndarray, distribution: np.ndarray) -> float:
    """Volume-weighted RMS radius √(∫r² P dr / ∫P dr) [Å].

    What Size Distribution reported as "Rg" before 1.5.0, and what Igor Irena
    reports as "Rg"; kept under its own name for comparison with Igor.
    """
    r = np.asarray(r_grid, dtype=float)
    P = np.asarray(distribution, dtype=float)
    dr = bin_widths(r)
    vf = float(np.sum(P * dr))
    if not np.isfinite(vf) or vf <= 0:
        return 0.0
    return float(np.sqrt(np.sum(r ** 2 * P * dr) / vf))


def form_factor_volume(shape: str, r_grid: np.ndarray, **shape_params) -> np.ndarray:
    """Whole-particle volume [Å³] per bin — the volume the G matrix is normalised by."""
    return particle_geometry(shape, r_grid, **shape_params)['volume']


def list_form_factors() -> list[str]:
    """Names of every supported form factor, in declaration order."""
    return list(FORM_FACTOR_PARAMS)


def form_factor_params(shape: str) -> list[str]:
    """Extra parameter names for *shape* ([] for a plain sphere, [] if unknown)."""
    return list(FORM_FACTOR_PARAMS.get(shape, []))


def form_factor_param_defaults(name: str) -> tuple:
    """``(value, lo, hi)`` for a form-factor parameter; a generic default if new."""
    return FORM_FACTOR_PARAM_DEFAULTS.get(name, (1.0, 0.01, 100.0))


def build_g_matrix(
    q: np.ndarray,
    r_grid: np.ndarray,
    shape: str = 'sphere',
    contrast: float = 1.0,
    **shape_params,
) -> np.ndarray:
    """
    Build the instrument/shape-independent G matrix for size distribution fitting.

    G[i, j] = FF²(q[i], r[j]) × contrast × 1e-4   [cm^-1 per unit vol-frac]

    Fully vectorised — no Python loop over radius bins.

    The form factor is sampled at the bin centre, not averaged over the bin
    (decided 26-12-2026, year-end review 52). Irena once averaged it, with an
    adaptive number of points per bin; that is not needed with the default
    200 bins: on a lognormal test (σ = 0.25, true φ = 0.02) MaxEnt and
    Regularization recover φ within 0.5–1.7 % at χ²/M ≈ 1 with 200–300 log
    bins. At 40 bins the error is about 6 % with χ²/M ≈ 31, which reflects
    a grid too coarse for the size range, not a missing average.

    Args:
        q:           1-D array of Q values [Å^-1], shape (M,)
        r_grid:      1-D array of radius bin centres [Å], shape (N,)
        shape:       Particle shape: 'sphere', 'spheroid', 'cylinder_ar',
                     'cylinder_length', or any 'cs_*' core-shell variant.
        contrast:    (Δρ)² in units of 10^20 cm^-4.  Ignored for core-shell
                     shapes (SLDs encode the contrast internally).
        **shape_params: Extra parameters for the form factor.
                        For spheroid:           aspect_ratio=<float>
                        For cylinder_ar:        aspect_ratio=<float>  (L = AR·r)
                        For cylinder_length:    length=<float> [Å]
                        For cs_sphere_by_core:  sld_core, sld_shell, sld_solvent
                                                [10⁻⁶ Å⁻²], t_shell [Å]
                        For cs_sphere_by_shell: …, r_core_fixed [Å]
                        For cs_sphere_by_total: …, t_shell [Å]
                        For cs_spheroid_*:      above + aspect_ratio

    Returns:
        G matrix of shape (M, N)

    Raises:
        ValueError: if shape is not recognised.
    """
    q      = np.asarray(q,      dtype=float)
    r_grid = np.asarray(r_grid, dtype=float)

    if shape not in _G_BUILDERS:
        raise ValueError(
            f"Unknown shape '{shape}'. Supported: {sorted(_G_BUILDERS)}"
        )

    return _G_BUILDERS[shape](q, r_grid, contrast, **shape_params)


# ──────────────────────────────────────────────────────────────────────────────
# Radius grid helpers
# ──────────────────────────────────────────────────────────────────────────────

def make_r_grid(
    r_min: float,
    r_max: float,
    n_bins: int,
    log_spacing: bool = False,
) -> np.ndarray:
    """
    Create a radius bin-centre grid.

    Args:
        r_min:       Minimum radius [Å]
        r_max:       Maximum radius [Å]
        n_bins:      Number of bins
        log_spacing: If True, bins are equally spaced in log(r)

    Returns:
        1-D array of bin centres [Å], shape (n_bins,)
    """
    if log_spacing:
        return np.logspace(np.log10(r_min), np.log10(r_max), n_bins)
    return np.linspace(r_min, r_max, n_bins)


def bin_widths(r_grid: np.ndarray) -> np.ndarray:
    """
    Compute trapezoidal bin widths at each radius, matching the Igor Pro
    function IR1R_BinWidthInRadia.

    Rules:
        First point:    Δr[0]    = r[1]   - r[0]
        Last point:     Δr[-1]   = r[-1]  - r[-2]
        Interior:       Δr[i]    = (r[i+1] - r[i-1]) / 2

    Args:
        r_grid: 1-D array of radius bin centres [Å]

    Returns:
        1-D array of bin widths [Å], same shape as r_grid
    """
    r = np.asarray(r_grid, dtype=float)
    n = len(r)
    dw = np.empty(n, dtype=float)

    if n == 1:
        dw[0] = 1.0
        return dw

    dw[0] = r[1] - r[0]
    dw[-1] = r[-1] - r[-2]
    if n > 2:
        dw[1:-1] = (r[2:] - r[:-2]) / 2.0

    return dw


# ──────────────────────────────────────────────────────────────────────────────
# Q-range → radius-grid bounds
# ──────────────────────────────────────────────────────────────────────────────

def _nice_round(value: float, direction: str) -> float:
    """Round *value* outward to a 1-2-5 "nice" number.

    direction='down' → largest nice number ≤ value  (for r_min)
    direction='up'   → smallest nice number ≥ value  (for r_max)

    Nice numbers are {1, 2, 5} × 10ᵏ.  Used so the suggested size grid has tidy,
    slightly-padded limits (e.g. 43 → 40 down / 50 up, 1287 → 1000 / 2000).
    """
    if not np.isfinite(value) or value <= 0:
        return value
    exp = math.floor(math.log10(value))
    base = 10.0 ** exp
    mant = value / base                      # in [1, 10)
    steps = (1.0, 2.0, 5.0, 10.0)
    if direction == "down":
        pick = steps[0]
        for s in steps:
            if s <= mant + 1e-9:
                pick = s
        return pick * base
    else:  # up
        for s in steps:
            if s >= mant - 1e-9:
                return s * base
        return 10.0 * base


def r_bounds_from_q_range(
    q_min: float,
    q_max: float,
    pad: bool = True,
) -> tuple[float, float]:
    """Convert an inversion Q-range to radius-grid bounds (r_min, r_max) [Å].

    Uses the standard resolvable-size relation ``r ≈ π/Q``:

        r_min ≈ π / q_max      (smallest resolvable radius, from the high-Q end)
        r_max ≈ π / q_min       (largest resolvable radius,  from the low-Q end)

    With ``pad=True`` (default) the bounds are rounded *outward* to tidy 1-2-5
    numbers so the grid comfortably brackets the resolvable range rather than
    clipping exactly at π/Q — a too-tight grid piles the distribution at an edge.
    Shared by the GUI "From Q range" button, ``recommend_sizes_setup``, and the
    control-surface tools so all three agree.

    Args:
        q_min, q_max: inversion Q-range limits [Å⁻¹]  (q_min < q_max).
        pad:          round outward to nice numbers (True) or return the exact
                      π/Q values (False).

    Returns:
        (r_min, r_max) in Å.
    """
    q_min, q_max = float(q_min), float(q_max)
    if q_min > q_max:
        q_min, q_max = q_max, q_min
    r_min = math.pi / q_max if q_max > 0 else float("nan")
    r_max = math.pi / q_min if q_min > 0 else float("nan")
    if pad:
        r_min = _nice_round(r_min, "down")
        r_max = _nice_round(r_max, "up")
    return r_min, r_max
