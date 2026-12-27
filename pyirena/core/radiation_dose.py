"""
Radiation dose delivered to a sample by an X-ray beam — core engine.

numpy only. The tabulated absorption coefficients come from the caller,
normally :mod:`radiation_dose_tables` (numpy + xraydb). Matilda carries
byte-identical copies of both files in ``matilda/dose/``: **edit only
pyIrena's copy**, bump ``__version__``, then run
``python scripts/sync_dose_modules.py --write`` from the pyIrena checkout.

Physics (Möller et al., *IUCrJ* 6, 794–803 (2019), Eq. 10, after Meisburger
et al. 2013), the mean absorbed dose over the irradiated volume::

    D = Φ · E · (1 − T) · t / (ρ · d · A)          [Gy = J/kg]

(1 − T) is the *attenuated* fraction. Elastic and Compton photons mostly
leave the sample, so the *absorbed* fraction is::

    f_abs = (1 − T) · μ_en / μ_tot

The corrected dose (with f_abs) is the headline result. The literal Eq. 10
(with 1 − T) is reported next to it as an upper bound; it never
underestimates.

Without a density the mass in the beam is unknown, but the irradiated volume
d·A is not, so the energy per volume is reported in every case::

    w = Φ · E · t · f / (d · A)                    [J/cm³]

and D[kGy] = w[J/cm³] / ρ[g/cm³]. No density is ever assumed.

Units: flux ph/s (or ph/s/mm² with ``flux_is_per_mm2``), energy keV, time s,
area mm², thickness mm, density g/cm³, mass per area g/cm², dose Gy.

Design record: ``planning/radiation-dose/PLAN.md``.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field, fields

import numpy as np

__version__ = "1.0.0"

# Physical constants
KEV_TO_J = 1.602176634e-16        # 1 keV in J (exact, SI 2019)
ELECTRON_REST_ENERGY_KEV = 510.99895000   # m_e c² [keV], CODATA 2018

#: Transmission above which (1 − T) is dominated by the transmission error.
HIGH_TRANSMISSION_WARNING = 0.98

#: Entrance-to-mean dose ratio above which the dose is flagged as non-uniform.
NONUNIFORM_DOSE_WARNING = 1.5

_METHODS = ("theory", "measured_chemistry", "measured_density", "measured_volume_only")

_COMMON_ASSUMPTIONS = (
    "Physical dose only: dose-rate effects, heating and convection are not "
    "modelled; this is not a damage prediction.",
    "Top-hat beam: the result is the mean dose over the illuminated area. For a "
    "Gaussian beam, A = 1.133·FWHMx·FWHMy gives the peak dose.",
    "A is the illuminated sample area (beam not larger than the sample); "
    "container walls are ignored.",
)

_FLUORESCENCE_ABSORBED = (
    "Fluorescence is counted as absorbed. For heavy elements above an absorption "
    "edge some escapes, so the dose can be an overestimate (up to ~2× for Zr at "
    "20 keV in a thin sample).")

_FLUORESCENCE_ESCAPE = (
    "Fluorescence escaping through the sample faces is subtracted (infinite slab, "
    "normal incidence; K, L and M shells, no cascades or Coster–Kronig). "
    "Fluorescence reabsorbed outside the beam footprint is still counted, so the "
    "dose remains a modest overestimate.")


# ---------------------------------------------------------------------------
# Result
# ---------------------------------------------------------------------------

@dataclass
class DoseResult:
    """Dose and related quantities for one exposure.

    A quantity that cannot be determined from the inputs is ``None``, never 0.
    When ``computed`` is False, ``reason`` says why and every result is None.

    Attributes:
        computed: True when at least the energy per volume was computed.
        reason: Why nothing was computed (empty when ``computed``).
        method: ``"theory"``, ``"measured_chemistry"``, ``"measured_density"``
            or ``"measured_volume_only"``.
        energy_keV: Photon energy [keV].
        flux_ph_s: Flux on the sample [ph/s], or [ph/s/mm²] when
            ``flux_is_per_mm2``.
        flux_is_per_mm2: Flux was given per mm²; ``area_mm2`` is then 1 and
            power and mass are per mm² of beam.
        area_mm2: Illuminated area [mm²].
        exposure_s: Exposure time [s].
        transmission: Transmission used for (1 − T).
        thickness_mm: Sample thickness [mm], None if not given.
        flux_density_ph_s_mm2: Flux per illuminated area [ph/s/mm²].
        attenuated_fraction: 1 − T.
        mu_en_over_mu_tot: Absorbed share of the attenuation, None if unknown.
        absorbed_fraction: (1 − T)·μ_en/μ_tot, None if the ratio is unknown.
        mass_per_area_g_cm2: Mass per beam area in the beam path [g/cm²].
        irradiated_mass_mg: Mass in the beam [mg] (per mm² if flux per mm²).
        attenuated_power_W: Φ·E·(1 − T) [W].
        absorbed_power_W: Φ·E·f_abs [W], None if the ratio is unknown.
        dose_rate_Gy_s: Corrected dose rate [Gy/s]; None without μ_en/μ_tot
            or mass.
        dose_Gy: Corrected dose for the exposure [Gy].
        dose_rate_upper_Gy_s: Literal Eq. 10 dose rate [Gy/s] (upper bound);
            None without mass.
        dose_upper_Gy: Literal Eq. 10 dose for the exposure [Gy].
        energy_density_rate_J_cm3_s: Energy per irradiated volume per second
            [J/cm³/s]; None without thickness.
        energy_density_J_cm3: Energy per irradiated volume for the exposure
            [J/cm³]. Divided by ρ [g/cm³] it gives kGy.
        energy_density_is_absorbed: True when the energy density uses the
            absorbed fraction, False when it is the attenuated energy (an upper
            bound on the absorbed energy).
        entrance_to_mean_dose_ratio: μd/(1 − T); how much more dose the
            entrance face gets than the mean.
        fluorescence_escape_share: Fraction of the energy absorbed by
            photoabsorption and Compton that leaves the sample as fluorescence
            and was subtracted, or None when no escape correction was made.
        dose_limit_Gy: Dose limit the caller asked about, if any.
        time_to_limit_s: Exposure time to reach ``dose_limit_Gy`` [s].
        time_to_limit_basis: ``"dose"`` or ``"upper_bound"`` — which dose rate
            ``time_to_limit_s`` uses (the upper bound gives a shorter time).
        assumptions: Plain-language assumptions behind the number.
        warnings: Plain-language warnings about the inputs.
    """

    computed: bool = False
    reason: str = ""
    method: str = ""

    energy_keV: float | None = None
    flux_ph_s: float | None = None
    flux_is_per_mm2: bool = False
    area_mm2: float | None = None
    exposure_s: float | None = None
    transmission: float | None = None
    thickness_mm: float | None = None

    flux_density_ph_s_mm2: float | None = None
    attenuated_fraction: float | None = None
    mu_en_over_mu_tot: float | None = None
    absorbed_fraction: float | None = None
    mass_per_area_g_cm2: float | None = None
    irradiated_mass_mg: float | None = None
    attenuated_power_W: float | None = None
    absorbed_power_W: float | None = None

    dose_rate_Gy_s: float | None = None
    dose_Gy: float | None = None
    dose_rate_upper_Gy_s: float | None = None
    dose_upper_Gy: float | None = None

    energy_density_rate_J_cm3_s: float | None = None
    energy_density_J_cm3: float | None = None
    energy_density_is_absorbed: bool = False

    entrance_to_mean_dose_ratio: float | None = None
    fluorescence_escape_share: float | None = None

    dose_limit_Gy: float | None = None
    time_to_limit_s: float | None = None
    time_to_limit_basis: str = ""

    assumptions: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        """JSON-safe dict: plain floats, None for anything not finite."""
        out = asdict(self)
        for key, value in out.items():
            if isinstance(value, float) and not math.isfinite(value):
                out[key] = None
        return out

    @classmethod
    def from_dict(cls, data: dict | None) -> DoseResult:
        """Rebuild from :meth:`to_dict` output; every missing field defaults.

        Unknown keys are ignored, so a dict written by a newer version loads.
        """
        data = dict(data or {})
        kwargs = {}
        for f in fields(cls):
            if f.name not in data:
                continue
            value = data[f.name]
            if f.name in ("assumptions", "warnings"):
                value = [str(v) for v in (value or [])]
            elif f.name in ("computed", "flux_is_per_mm2", "energy_density_is_absorbed"):
                value = bool(value)
            elif f.name in ("reason", "method", "time_to_limit_basis"):
                value = "" if value is None else str(value)
            else:
                value = None if value is None else float(value)
            kwargs[f.name] = value
        return cls(**kwargs)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def klein_nishina_energy_transfer_fraction(energy_keV):
    """Mean fraction of the photon energy given to the Compton electron.

    ⟨T_e⟩/E averaged over the Klein–Nishina angular distribution for a free
    electron at rest. Multiplied by the (bound-electron) incoherent mass
    attenuation coefficient it gives the Compton part of μ_en/ρ; with Elam
    photoabsorption this reproduces NIST μ_en/ρ for water within ~1 % from
    8 to 80 keV.

    Computed by 64-point Gauss–Legendre quadrature over cos θ; the integrand
    is smooth, so this is exact to machine precision. (The closed form loses
    digits to cancellation below a few keV.)

    Args:
        energy_keV: Photon energy [keV], scalar or array.

    Returns:
        Fraction in [0, 1), same shape as the input (float for a scalar).
    """
    E = np.asarray(energy_keV, dtype=float)
    k = E.ravel() / ELECTRON_REST_ENERGY_KEV
    x, w = np.polynomial.legendre.leggauss(64)          # x = cos θ
    P = 1.0 / (1.0 + k[:, None] * (1.0 - x[None, :]))   # E'/E
    dsig = P**2 * (P + 1.0 / P - (1.0 - x**2))          # ∝ dσ_KN/dcos θ
    frac = (dsig * (1.0 - P)) @ w / (dsig @ w)
    if E.ndim == 0:
        return float(frac[0])
    return frac.reshape(E.shape)


def beam_area_mm2(width_mm: float, height_mm: float) -> float:
    """Illuminated area of a rectangular (slit-defined) beam [mm²].

    For a Gaussian beam pass 1.133·FWHM for one of the sizes, or use
    1.133·FWHMx·FWHMy as the area; the dose is then the peak dose.
    Validation (positive, finite) is done by the dose functions.
    """
    return float(width_mm) * float(height_mm)


def _g(x):
    """(1 − e⁻ˣ)/x, with the limit 1 at x = 0; x ≥ 0, any shape."""
    x = np.asarray(x, dtype=float)
    out = np.ones_like(x)
    nz = x > 1e-12
    out[nz] = -np.expm1(-x[nz]) / x[nz]
    return out


def slab_escape_probability(optical_depth_in, optical_depth_fluor):
    """Probability that a fluorescence photon escapes a flat sample.

    The beam enters at normal incidence; photons are absorbed with the depth
    profile μ·exp(−μz); fluorescence is emitted isotropically at the point of
    absorption and escapes through either face if it is not reabsorbed. The
    sample is an infinite slab: what reaches the sides of the beam footprint
    and is reabsorbed there counts as not escaped.

    Only optical depths enter, so no density is needed: ``τ_in = μ_in·d``
    (= −ln T) for the beam and ``τ_f = μ_f·d`` for the fluorescence line,
    with μ_f the sample's total attenuation at the line energy.

    Integrated analytically over depth and by 128-point Gauss–Legendre over
    the direction cosine. For a thick sample (τ_in, τ_f ≫ 1) it gives the
    known semi-infinite result ½[1 − (τ_f/τ_in)·ln(1 + τ_in/τ_f)].

    Args:
        optical_depth_in: τ_in ≥ 0, scalar or array.
        optical_depth_fluor: τ_f ≥ 0, broadcastable against τ_in.

    Returns:
        Escape probability in [0, 1], broadcast shape (float for scalars).
    """
    t_in = np.asarray(optical_depth_in, dtype=float)
    t_f = np.asarray(optical_depth_fluor, dtype=float)
    scalar = t_in.ndim == 0 and t_f.ndim == 0
    t_in, t_f = np.broadcast_arrays(np.maximum(t_in, 0.0), np.maximum(t_f, 0.0))
    x, w = np.polynomial.legendre.leggauss(128)
    u = 0.5 * (x + 1.0)                       # direction cosine to the face, (0, 1)
    wu = 0.5 * w
    ti = t_in[..., None]
    b = t_f[..., None] / u                    # fluorescence path to a face per unit depth
    # Depth integrals, divided by τ_in so τ_in = 0 (uniform creation) is finite:
    front = _g(ti + b)                        # out through the entrance face
    back = np.exp(-np.minimum(b, ti)) * _g(np.abs(ti - b))   # out through the exit face
    p = 0.5 * ((front + back) * wu).sum(axis=-1) / _g(t_in)
    p = np.clip(p, 0.0, 1.0)
    return float(p) if scalar else p


def dose_per_fluence(energy_keV, transmission, mass_per_area_g_cm2, absorbed_share=None):
    """Dose per incident fluence [Gy per ph/mm²], vectorised (for energy scans).

    D/F = E·(1 − T)·r / (ρd), with r = μ_en/μ_tot (or 1 for the Eq. 10 upper
    bound when ``absorbed_share`` is None). Multiply by 10¹² for the dose
    from 10¹² ph/mm², which is the Scattering Contrast panel's default beam
    (10¹² ph/s on 1 mm² for 1 s). NaN where the mass per area is not positive.
    """
    E = np.asarray(energy_keV, dtype=float)
    T = np.asarray(transmission, dtype=float)
    m = np.asarray(mass_per_area_g_cm2, dtype=float)
    r = 1.0 if absorbed_share is None else np.asarray(absorbed_share, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        # ph/mm² → ph/cm²: ×100;  g → kg: ×1e-3
        out = np.where(m > 0, 1e5 * E * KEV_TO_J * (1.0 - T) * r / m, np.nan)
    return float(out) if out.ndim == 0 else out


def time_to_dose(dose_rate_Gy_s: float | None, dose_limit_Gy: float | None) -> float | None:
    """Exposure time to reach a dose limit [s] (the Eq. 11 analogue).

    The number of frames is this time divided by the frame time.

    Returns:
        Time in s, or None when either input is missing, not finite or ≤ 0.
    """
    if dose_rate_Gy_s is None or dose_limit_Gy is None:
        return None
    rate, limit = float(dose_rate_Gy_s), float(dose_limit_Gy)
    if not (math.isfinite(rate) and math.isfinite(limit)) or rate <= 0 or limit <= 0:
        return None
    return limit / rate


def _positive(value) -> bool:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return False
    return math.isfinite(v) and v > 0


def _optional_positive(value, name: str) -> tuple[float | None, str]:
    """(value, "") for a positive finite number, (None, "") for None, else a reason."""
    if value is None:
        return None, ""
    if not _positive(value):
        return None, f"{name} must be a positive finite number (got {value!r})."
    return float(value), ""


def _not_computed(reason: str, method: str = "", **inputs) -> DoseResult:
    return DoseResult(computed=False, reason=reason, method=method, **inputs)


# ---------------------------------------------------------------------------
# The formula
# ---------------------------------------------------------------------------

def dose_from_attenuation(
    flux_ph_s: float,
    energy_keV: float,
    exposure_s: float,
    area_mm2: float | None,
    transmission: float,
    mass_per_area_g_cm2: float | None = None,
    mu_en_over_mu_tot: float | None = None,
    thickness_mm: float | None = None,
    flux_is_per_mm2: bool = False,
    dose_limit_Gy: float | None = None,
    method: str = "theory",
    fluorescence_escape_share: float | None = None,
) -> DoseResult:
    """Dose from the attenuated fraction (Möller et al. 2019, Eq. 10).

    The single formula; :func:`dose_from_measurement` and the GUI/API theory
    path only build its inputs.

    Args:
        flux_ph_s: Photon flux on the sample [ph/s], or [ph/s/mm²] when
            ``flux_is_per_mm2``.
        energy_keV: Photon energy [keV].
        exposure_s: Exposure time [s]; 0 gives rates only (doses are 0).
        area_mm2: Illuminated sample area [mm²]. Ignored (set to 1) when
            ``flux_is_per_mm2``.
        transmission: Sample transmission T, 0 < T ≤ 1.
        mass_per_area_g_cm2: Mass per area in the beam path [g/cm²], ρ·d for
            a homogeneous sample. None: no dose in Gy, only energy per volume.
        mu_en_over_mu_tot: Absorbed share of the attenuation, 0 < r ≤ 1.
            None: only the Eq. 10 upper bound is reported.
        thickness_mm: Sample thickness [mm], for the energy per volume.
        flux_is_per_mm2: The flux is per mm² of beam.
        dose_limit_Gy: Optional dose limit; fills ``time_to_limit_s``.
        method: Label stored in the result (see :class:`DoseResult`).
        fluorescence_escape_share: When ``mu_en_over_mu_tot`` already has the
            escaping fluorescence subtracted, the share subtracted (for the
            record and the assumptions); None when it was not.

    Returns:
        DoseResult. Invalid flux, energy, exposure, area or transmission, or
        neither mass nor thickness, gives ``computed=False`` with a reason —
        never 0 Gy.
    """
    if method not in _METHODS:
        raise ValueError(f"Unknown dose method {method!r}; expected one of {_METHODS}.")

    echo = {
        "energy_keV": None if energy_keV is None else float(energy_keV),
        "flux_ph_s": None if flux_ph_s is None else float(flux_ph_s),
        "flux_is_per_mm2": bool(flux_is_per_mm2),
        "exposure_s": None if exposure_s is None else float(exposure_s),
        "transmission": None if transmission is None else float(transmission),
        "thickness_mm": None if thickness_mm is None else float(thickness_mm),
    }

    if not _positive(flux_ph_s):
        return _not_computed(f"Flux must be a positive number (got {flux_ph_s!r}).",
                             method, **echo)
    if not _positive(energy_keV):
        return _not_computed(f"Energy must be a positive number (got {energy_keV!r}).",
                             method, **echo)
    try:
        t_exp = float(exposure_s)
    except (TypeError, ValueError):
        t_exp = float("nan")
    if not math.isfinite(t_exp) or t_exp < 0:
        return _not_computed(f"Exposure time must be ≥ 0 (got {exposure_s!r}).",
                             method, **echo)
    if flux_is_per_mm2:
        area = 1.0
    elif not _positive(area_mm2):
        return _not_computed(f"Beam area must be a positive number (got {area_mm2!r}).",
                             method, **echo)
    else:
        area = float(area_mm2)
    echo["area_mm2"] = area
    try:
        T = float(transmission)
    except (TypeError, ValueError):
        T = float("nan")
    if not math.isfinite(T) or T <= 0 or T > 1:
        return _not_computed(f"Transmission must be in (0, 1] (got {transmission!r}).",
                             method, **echo)

    mass, why = _optional_positive(mass_per_area_g_cm2, "Mass per area")
    if why:
        return _not_computed(why, method, **echo)
    d_mm, why = _optional_positive(thickness_mm, "Thickness")
    if why:
        return _not_computed(why, method, **echo)
    ratio, why = _optional_positive(mu_en_over_mu_tot, "mu_en/mu_tot")
    if why:
        return _not_computed(why, method, **echo)
    if ratio is not None and ratio > 1.0 + 1e-9:
        return _not_computed(f"mu_en/mu_tot cannot exceed 1 (got {ratio!r}).", method, **echo)
    if mass is None and d_mm is None:
        return _not_computed(
            "Neither the mass per area nor the thickness is known, so neither a dose "
            "nor an energy per volume can be computed.", method, **echo)

    flux = float(flux_ph_s)
    E_J = float(energy_keV) * KEV_TO_J
    area_cm2 = area * 1e-2
    power_in = flux * E_J                              # W on the sample

    att = 1.0 - T
    absorbed = att * ratio if ratio is not None else None
    used_fraction = absorbed if absorbed is not None else att

    res = DoseResult(computed=True, method=method, **echo)
    res.flux_density_ph_s_mm2 = flux / area
    res.attenuated_fraction = att
    res.mu_en_over_mu_tot = ratio
    res.absorbed_fraction = absorbed
    res.attenuated_power_W = power_in * att
    res.absorbed_power_W = power_in * absorbed if absorbed is not None else None
    res.entrance_to_mean_dose_ratio = (-math.log(T) / att) if att > 0 else 1.0

    if mass is not None:
        mass_kg = mass * area_cm2 * 1e-3
        res.mass_per_area_g_cm2 = mass
        res.irradiated_mass_mg = mass * area_cm2 * 1e3
        res.dose_rate_upper_Gy_s = power_in * att / mass_kg
        res.dose_upper_Gy = res.dose_rate_upper_Gy_s * t_exp
        if absorbed is not None:
            res.dose_rate_Gy_s = power_in * absorbed / mass_kg
            res.dose_Gy = res.dose_rate_Gy_s * t_exp

    if d_mm is not None:
        volume_cm3 = d_mm * 0.1 * area_cm2
        res.energy_density_rate_J_cm3_s = power_in * used_fraction / volume_cm3
        res.energy_density_J_cm3 = res.energy_density_rate_J_cm3_s * t_exp
        res.energy_density_is_absorbed = absorbed is not None

    if dose_limit_Gy is not None:
        res.dose_limit_Gy = float(dose_limit_Gy)
        if res.dose_rate_Gy_s is not None:
            res.time_to_limit_s = time_to_dose(res.dose_rate_Gy_s, dose_limit_Gy)
            res.time_to_limit_basis = "dose"
        elif res.dose_rate_upper_Gy_s is not None:
            res.time_to_limit_s = time_to_dose(res.dose_rate_upper_Gy_s, dose_limit_Gy)
            res.time_to_limit_basis = "upper_bound"

    res.assumptions = list(_COMMON_ASSUMPTIONS)
    if fluorescence_escape_share is not None:
        res.fluorescence_escape_share = float(fluorescence_escape_share)
        res.assumptions.append(_FLUORESCENCE_ESCAPE)
    else:
        res.assumptions.append(_FLUORESCENCE_ABSORBED)
    res.assumptions.append(
        f"Mean dose over the sample thickness; the entrance face receives "
        f"μd/(1 − T) = {res.entrance_to_mean_dose_ratio:.3g}× the mean.")
    if flux_is_per_mm2:
        res.assumptions.append(
            "Flux given per mm²: absorbed power and irradiated mass are per mm² of beam.")
    if absorbed is None:
        res.assumptions.append(
            "μ_en/μ_tot unknown: (1 − T) is the attenuated fraction, so the reported "
            "dose is the Eq. 10 upper bound and the energy per volume is the attenuated "
            "energy. Give the sample composition to get the absorbed dose.")
    if mass is None:
        res.assumptions.append(
            "Density unknown: no dose in Gy. Energy per volume [J/cm³] divided by the "
            "density [g/cm³] gives the dose in kGy.")
    if res.entrance_to_mean_dose_ratio > NONUNIFORM_DOSE_WARNING:
        res.warnings.append(
            f"Thick sample (T = {T:.3g}): the entrance face receives "
            f"{res.entrance_to_mean_dose_ratio:.2f}× the mean dose.")
    return res


# ---------------------------------------------------------------------------
# Measured transmission (Matilda; "use measured transmission" in pyIrena)
# ---------------------------------------------------------------------------

def dose_from_measurement(
    flux_ph_s: float,
    energy_keV: float,
    exposure_s: float,
    area_mm2: float | None,
    transmission_measured: float,
    thickness_mm: float,
    density: float | None = None,
    mu_tot_over_rho: float | None = None,
    mu_en_over_mu_tot: float | None = None,
    flux_is_per_mm2: bool = False,
    dose_limit_Gy: float | None = None,
    fluorescence_escape_share: float | None = None,
) -> DoseResult:
    """Dose from a measured transmission, with whatever is known of the sample.

    Implements the tiers of PLAN.md §2b:

    =========================== ============================ ===================
    Known                        Mass per area                Reported as
    =========================== ============================ ===================
    μ_tot/ρ and μ_en/μ_tot       −ln T / (μ_tot/ρ)            dose (+ bound)
    density only (or μ_tot/ρ)    ρ·d  (or −ln T / (μ_tot/ρ))  upper bound only
    nothing                      —                            energy per volume
    =========================== ============================ ===================

    The mass per area from −ln T / (μ_tot/ρ) does not depend on packing, so it
    is right for powders. Without μ_en/μ_tot the result is the Eq. 10 upper
    bound, which overestimates by at most ~2.5× (light polymers, 21 keV) and
    never underestimates. No water default is used for μ_en/ρ: it can be
    wrong by 100× for inorganic samples.

    Args:
        flux_ph_s: Flux on sample [ph/s] (or [ph/s/mm²] with ``flux_is_per_mm2``).
        energy_keV: Photon energy [keV].
        exposure_s: Exposure time [s].
        area_mm2: Illuminated area [mm²].
        transmission_measured: Measured sample transmission (USAXS: against the
            blank, so cell windows mostly cancel).
        thickness_mm: Sample thickness [mm], for the irradiated volume.
        density: Sample density [g/cm³], optional.
        mu_tot_over_rho: Total mass attenuation coefficient [cm²/g] of the
            sample, from its composition, optional. In pyIrena use the same
            (Chantler) tables that give the calculated transmission, so the
            measured path equals the theory path when T_meas = T_theory.
        mu_en_over_mu_tot: Absorbed share of the attenuation, from the
            composition, optional.
        flux_is_per_mm2: The flux is per mm² of beam.
        dose_limit_Gy: Optional dose limit; fills ``time_to_limit_s``.
        fluorescence_escape_share: See :func:`dose_from_attenuation`.

    Returns:
        DoseResult with ``method`` set to the tier used.
    """
    density_v, why = _optional_positive(density, "Density")
    mu_rho, why2 = _optional_positive(mu_tot_over_rho, "mu_tot/rho")
    why = why or why2
    common = dict(flux_ph_s=flux_ph_s, energy_keV=energy_keV, exposure_s=exposure_s,
                  area_mm2=area_mm2, flux_is_per_mm2=flux_is_per_mm2,
                  dose_limit_Gy=dose_limit_Gy,
                  fluorescence_escape_share=(fluorescence_escape_share
                                             if mu_en_over_mu_tot is not None else None))
    if why:
        return _not_computed(why, "", transmission=transmission_measured,
                             thickness_mm=thickness_mm)

    try:
        T = float(transmission_measured)
    except (TypeError, ValueError):
        T = float("nan")
    d_mm = float(thickness_mm) if _positive(thickness_mm) else None
    have_chemistry = mu_rho is not None and mu_en_over_mu_tot is not None

    # Fall back to theory (PLAN §2b) when T_meas is too close to 1 to be
    # trusted, or above 1 from noise, and the composition and density are known.
    if math.isfinite(T) and T > HIGH_TRANSMISSION_WARNING:
        if have_chemistry and density_v is not None and d_mm is not None:
            T_theory = math.exp(-mu_rho * density_v * d_mm * 0.1)
            res = dose_from_attenuation(
                transmission=T_theory, mass_per_area_g_cm2=density_v * d_mm * 0.1,
                mu_en_over_mu_tot=mu_en_over_mu_tot, thickness_mm=d_mm,
                method="theory", **common)
            res.warnings.insert(0, (
                f"Measured transmission {T:.4g} > {HIGH_TRANSMISSION_WARNING}: (1 − T) "
                f"would be dominated by its error, so T = {T_theory:.4g} was calculated "
                f"from the composition, density and measured thickness."))
            return res

    mass = None
    mass_note = ""
    if mu_rho is not None and math.isfinite(T) and 0 < T < 1:
        mass = -math.log(T) / mu_rho
        mass_note = ("Mass per area from −ln(T_meas)/(μ_tot/ρ): independent of packing, "
                     "valid for powders.")
    elif density_v is not None and d_mm is not None:
        mass = density_v * d_mm * 0.1
        mass_note = "Mass per area from density × thickness."

    if mass is not None and mu_en_over_mu_tot is not None:
        method = "measured_chemistry"
    elif mass is not None:
        method = "measured_density"
    else:
        method = "measured_volume_only"

    res = dose_from_attenuation(
        transmission=transmission_measured, mass_per_area_g_cm2=mass,
        mu_en_over_mu_tot=mu_en_over_mu_tot, thickness_mm=d_mm, method=method, **common)
    if not res.computed:
        return res
    if mass_note:
        res.assumptions.append(mass_note)
    if T > HIGH_TRANSMISSION_WARNING:
        res.warnings.insert(0, (
            f"Measured transmission {T:.4g} > {HIGH_TRANSMISSION_WARNING}: (1 − T) is "
            f"dominated by the transmission error, so the dose is uncertain. Give the "
            f"composition and density to calculate T instead."))
    return res
