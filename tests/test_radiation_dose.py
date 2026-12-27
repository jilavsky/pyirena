"""Radiation dose: core formula, measured-transmission tiers, μ_en physics.

Design record: planning/radiation-dose/PLAN.md (Möller et al., IUCrJ 6,
794–803 (2019), Eq. 10, corrected by μ_en/μ_tot).
"""

import json
import math
import subprocess
import sys

import numpy as np
import pytest

from pyirena.core import radiation_dose as rd

KEV_J = 1.602176634e-16


def _kn_closed_form(E_keV):
    """Klein–Nishina σ_tr/σ in closed form (Attix, Introduction to Radiological
    Physics and Radiation Dosimetry, ch. 7). Loses digits below a few keV."""
    k = E_keV / 510.99895
    L = math.log1p(2 * k)
    sigma = ((1 + k) / k**2 * (2 * (1 + k) / (1 + 2 * k) - L / k)
             + L / (2 * k) - (1 + 3 * k) / (1 + 2 * k) ** 2)
    sigma_tr = (2 * (1 + k) ** 2 / (k**2 * (1 + 2 * k))
                - (1 + 3 * k) / (1 + 2 * k) ** 2
                - (1 + k) * (2 * k**2 - 2 * k - 1) / (k**2 * (1 + 2 * k) ** 2)
                - 4 * k**2 / (3 * (1 + 2 * k) ** 3)
                - ((1 + k) / k**3 - 1 / (2 * k) + 1 / (2 * k**3)) * L)
    return sigma_tr / sigma


# ---------------------------------------------------------------------------
# Klein–Nishina energy-transfer fraction
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("E", [10.0, 20.0, 80.0, 300.0, 800.0])
def test_kn_fraction_matches_closed_form(E):
    assert rd.klein_nishina_energy_transfer_fraction(E) == pytest.approx(
        _kn_closed_form(E), rel=1e-8)


def test_kn_fraction_reference_values():
    # PLAN §4: about 0.036 at 20 keV and 0.117 at 80 keV.
    assert rd.klein_nishina_energy_transfer_fraction(20.0) == pytest.approx(0.03605, abs=5e-5)
    assert rd.klein_nishina_energy_transfer_fraction(80.0) == pytest.approx(0.11713, abs=5e-5)


def test_kn_fraction_shape_and_monotonic():
    E = np.array([[5.0, 10.0], [50.0, 500.0]])
    f = rd.klein_nishina_energy_transfer_fraction(E)
    assert f.shape == E.shape
    assert isinstance(rd.klein_nishina_energy_transfer_fraction(12.0), float)
    flat = f.ravel()
    assert np.all(np.diff(flat) > 0) and np.all((flat > 0) & (flat < 1))


# ---------------------------------------------------------------------------
# The formula: a hand-checked case
# ---------------------------------------------------------------------------

def test_hand_calculated_water_case():
    """1 mm water, 21 keV, 1e13 ph/s, 0.8 × 0.8 mm (PLAN §4)."""
    T = 0.9303805204734096           # Chantler, 1 mm water at 21 keV
    ratio = 0.6498252819968051        # Elam μ_en/μ_tot for water at 21 keV
    flux, E, area_cm2, rho_d = 1e13, 21.0, 0.64e-2, 0.1
    hand_upper = flux * E * KEV_J * (1 - T) / (rho_d * area_cm2 * 1e-3)
    assert hand_upper == pytest.approx(3660.0, rel=1e-3)      # "3.66 kGy/s"

    r = rd.dose_from_attenuation(flux, E, 10.0, rd.beam_area_mm2(0.8, 0.8), T,
                                 mass_per_area_g_cm2=rho_d, mu_en_over_mu_tot=ratio,
                                 thickness_mm=1.0)
    assert r.computed and r.method == "theory"
    assert r.dose_rate_upper_Gy_s == pytest.approx(hand_upper, rel=1e-12)
    assert r.dose_rate_Gy_s == pytest.approx(hand_upper * ratio, rel=1e-12)
    assert r.dose_rate_Gy_s == pytest.approx(2378.36, rel=1e-5)   # frozen
    assert r.dose_Gy == pytest.approx(10 * r.dose_rate_Gy_s)
    assert r.dose_upper_Gy == pytest.approx(10 * r.dose_rate_upper_Gy_s)
    assert r.irradiated_mass_mg == pytest.approx(0.64)
    assert r.absorbed_power_W == pytest.approx(flux * E * KEV_J * (1 - T) * ratio)
    # ρ = 1 g/cm³: J/cm³ equals kGy
    assert r.energy_density_J_cm3 == pytest.approx(r.dose_Gy / 1000.0)
    assert r.energy_density_is_absorbed
    assert r.entrance_to_mean_dose_ratio == pytest.approx(-math.log(T) / (1 - T))


def test_upper_bound_is_never_below_the_dose():
    for ratio in (0.2, 0.64, 0.97, 1.0):
        r = rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 0.5, 0.05, ratio, 0.5)
        assert r.dose_upper_Gy >= r.dose_Gy


def test_thin_sample_limit_is_independent_of_thickness():
    """d → 0: D → (Φ/A)·E·(μ_en/ρ)·t."""
    mu_tot_rho, mu_en_rho, rho = 0.72, 0.47, 1.0
    flux, E, A = 1e12, 21.0, 1.0
    limit = flux / (A * 1e-2) * E * KEV_J * mu_en_rho * 1e3    # Gy/s
    rates = []
    for d_mm in (1e-4, 2e-4):
        md = rho * d_mm * 0.1
        r = rd.dose_from_attenuation(flux, E, 1.0, A, math.exp(-mu_tot_rho * md),
                                     md, mu_en_rho / mu_tot_rho, d_mm)
        rates.append(r.dose_rate_Gy_s)
    assert rates[0] == pytest.approx(limit, rel=1e-5)
    assert rates[1] == pytest.approx(rates[0], rel=1e-5)


def test_flux_per_mm2_gives_the_same_dose():
    a = rd.dose_from_attenuation(4e12, 12.0, 1.0, 4.0, 0.6, 0.1, 0.9, 1.0)
    b = rd.dose_from_attenuation(1e12, 12.0, 1.0, None, 0.6, 0.1, 0.9, 1.0,
                                 flux_is_per_mm2=True)
    assert b.computed and b.area_mm2 == 1.0
    assert b.dose_rate_Gy_s == pytest.approx(a.dose_rate_Gy_s)
    assert b.energy_density_J_cm3 == pytest.approx(a.energy_density_J_cm3)
    assert b.flux_density_ph_s_mm2 == pytest.approx(a.flux_density_ph_s_mm2)
    assert any("per mm²" in s for s in b.assumptions)


@pytest.mark.parametrize("kwargs, word", [
    (dict(flux_ph_s=0.0), "Flux"),
    (dict(flux_ph_s=-1.0), "Flux"),
    (dict(flux_ph_s=float("nan")), "Flux"),
    (dict(area_mm2=0.0), "area"),
    (dict(energy_keV=0.0), "Energy"),
    (dict(exposure_s=-1.0), "Exposure"),
    (dict(transmission=0.0), "Transmission"),
    (dict(transmission=1.01), "Transmission"),
    (dict(mass_per_area_g_cm2=0.0), "Mass"),
    (dict(mass_per_area_g_cm2=None, thickness_mm=None), "Neither"),
    (dict(mu_en_over_mu_tot=1.5), "exceed"),
])
def test_invalid_inputs_are_not_computed_never_zero(kwargs, word):
    args = dict(flux_ph_s=1e12, energy_keV=12.0, exposure_s=1.0, area_mm2=1.0,
                transmission=0.5, mass_per_area_g_cm2=0.1, mu_en_over_mu_tot=0.9,
                thickness_mm=1.0)
    args.update(kwargs)
    r = rd.dose_from_attenuation(**args)
    assert not r.computed
    assert word.lower() in r.reason.lower()
    assert r.dose_Gy is None and r.dose_upper_Gy is None and r.energy_density_J_cm3 is None


def test_unit_transmission_gives_zero_dose_not_an_error():
    r = rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 1.0, 0.1, 0.9, 1.0)
    assert r.computed and r.dose_Gy == 0.0 and r.entrance_to_mean_dose_ratio == 1.0


def test_thick_sample_warns_about_non_uniform_dose():
    r = rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 0.1, 0.1, 0.9, 1.0)
    assert r.entrance_to_mean_dose_ratio > 2.5
    assert any("entrance face" in w for w in r.warnings)


def test_time_to_dose_and_dose_limit():
    assert rd.time_to_dose(500.0, 1000.0) == pytest.approx(2.0)
    for bad in [(0.0, 1.0), (1.0, 0.0), (None, 1.0), (1.0, None), (float("inf"), 1.0)]:
        assert rd.time_to_dose(*bad) is None
    r = rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 0.5, 0.1, 0.5, 1.0, dose_limit_Gy=1e3)
    assert r.time_to_limit_basis == "dose"
    assert r.time_to_limit_s == pytest.approx(1e3 / r.dose_rate_Gy_s)
    u = rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 0.5, 0.1, None, 1.0, dose_limit_Gy=1e3)
    assert u.time_to_limit_basis == "upper_bound"
    assert u.time_to_limit_s == pytest.approx(1e3 / u.dose_rate_upper_Gy_s)
    v = rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 0.5, None, None, 1.0, dose_limit_Gy=1e3)
    assert v.time_to_limit_s is None and v.time_to_limit_basis == ""


# ---------------------------------------------------------------------------
# Measured-transmission tiers (PLAN §2b)
# ---------------------------------------------------------------------------

_MEAS = dict(flux_ph_s=1e12, energy_keV=21.0, exposure_s=2.0, area_mm2=0.5,
             transmission_measured=0.6, thickness_mm=1.0)


def test_tier_chemistry_uses_packing_independent_mass():
    mu_rho = 2.0
    r = rd.dose_from_measurement(**_MEAS, density=3.0, mu_tot_over_rho=mu_rho,
                                 mu_en_over_mu_tot=0.9)
    assert r.method == "measured_chemistry"
    # −ln T / (μ/ρ), not ρ·d = 0.3 g/cm² (a powder at ~85 % packing)
    assert r.mass_per_area_g_cm2 == pytest.approx(-math.log(0.6) / mu_rho)
    assert r.dose_Gy is not None and r.dose_upper_Gy >= r.dose_Gy
    assert r.energy_density_is_absorbed
    rho_eff = r.mass_per_area_g_cm2 / 0.1
    assert r.energy_density_J_cm3 / rho_eff == pytest.approx(r.dose_Gy / 1e3)
    assert any("packing" in a for a in r.assumptions)


def test_tier_density_reports_upper_bound_only():
    r = rd.dose_from_measurement(**_MEAS, density=1.2)
    assert r.method == "measured_density"
    assert r.dose_Gy is None and r.dose_rate_Gy_s is None
    assert r.dose_upper_Gy is not None
    assert r.mass_per_area_g_cm2 == pytest.approx(0.12)
    assert not r.energy_density_is_absorbed
    assert r.energy_density_J_cm3 / 1.2 == pytest.approx(r.dose_upper_Gy / 1e3)
    assert any("upper bound" in a for a in r.assumptions)


def test_tier_volume_only_gives_energy_per_volume_and_no_gray():
    r = rd.dose_from_measurement(**_MEAS)
    assert r.computed and r.method == "measured_volume_only"
    assert r.dose_Gy is None and r.dose_upper_Gy is None
    assert r.mass_per_area_g_cm2 is None and r.irradiated_mass_mg is None
    hand = 1e12 * 21.0 * KEV_J * 2.0 * 0.4 / (0.1 * 0.5e-2)
    assert r.energy_density_J_cm3 == pytest.approx(hand)
    assert not r.energy_density_is_absorbed
    assert any("Density unknown" in a for a in r.assumptions)


def test_high_measured_transmission_warns():
    r = rd.dose_from_measurement(**{**_MEAS, "transmission_measured": 0.99}, density=1.0)
    assert r.method == "measured_density"
    assert r.warnings and "0.98" in r.warnings[0]


def test_high_measured_transmission_falls_back_to_theory_with_chemistry():
    mu_rho, rho = 0.72, 1.0
    for T_meas in (0.99, 1.003):         # noisy, and above 1 from noise
        r = rd.dose_from_measurement(**{**_MEAS, "transmission_measured": T_meas},
                                     density=rho, mu_tot_over_rho=mu_rho,
                                     mu_en_over_mu_tot=0.65)
        assert r.computed and r.method == "theory"
        assert r.transmission == pytest.approx(math.exp(-mu_rho * rho * 0.1))
        assert r.mass_per_area_g_cm2 == pytest.approx(0.1)
        assert "calculated" in r.warnings[0]


def test_measured_transmission_above_one_without_chemistry_is_not_computed():
    r = rd.dose_from_measurement(**{**_MEAS, "transmission_measured": 1.01}, density=1.0)
    assert not r.computed and r.dose_upper_Gy is None


def test_invalid_density_is_not_computed():
    r = rd.dose_from_measurement(**_MEAS, density=-1.0)
    assert not r.computed and "Density" in r.reason


# ---------------------------------------------------------------------------
# Serialisation
# ---------------------------------------------------------------------------

def test_from_dict_of_nothing_is_a_usable_result():
    for empty in ({}, None):
        r = rd.DoseResult.from_dict(empty)
        assert not r.computed and r.dose_Gy is None
        assert r.assumptions == [] and r.warnings == []


def test_round_trip_through_json():
    r = rd.dose_from_measurement(**_MEAS, density=1.2, dose_limit_Gy=500.0)
    d = json.loads(json.dumps(r.to_dict()))
    back = rd.DoseResult.from_dict({**d, "a_field_from_the_future": 1})
    assert back == r


def test_to_dict_has_no_non_finite_floats():
    r = rd.DoseResult(computed=True, dose_Gy=float("nan"), energy_keV=float("inf"))
    d = r.to_dict()
    assert d["dose_Gy"] is None and d["energy_keV"] is None


def test_unknown_method_label_raises():
    with pytest.raises(ValueError):
        rd.dose_from_attenuation(1e12, 12.0, 1.0, 1.0, 0.5, 0.1, method="guess")


def test_core_module_needs_numpy_only():
    """Matilda vendors this file: no xraydb, periodictable, scipy or Qt."""
    code = ("import sys; import pyirena.core.radiation_dose; "
            "bad = [m for m in ('xraydb', 'periodictable', 'PySide6', 'PyQt6', "
            "'matplotlib') if m in sys.modules]; print(bad)")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                         check=True).stdout.strip()
    assert out == "[]"
    src = open(rd.__file__, encoding="utf-8").read()
    imports = {ln.split()[1].split(".")[0] for ln in src.splitlines()
               if ln.startswith(("import ", "from "))}
    assert imports <= {"__future__", "math", "dataclasses", "numpy"}


# ---------------------------------------------------------------------------
# Fluorescence escape geometry and dose per fluence (phase 4)
# ---------------------------------------------------------------------------

def _brute_escape(tin, tf, nz=6000, nu=3000):
    """Midpoint double integral over creation depth and direction cosine."""
    z = (np.arange(nz) + 0.5) / nz
    u = (np.arange(nu) + 0.5) / nu
    wz = np.exp(-tin * z)
    wz /= wz.sum()
    P = 0.5 * (np.exp(-tf * z[:, None] / u).mean(1)
               + np.exp(-tf * (1 - z)[:, None] / u).mean(1))
    return float((wz * P).sum())


@pytest.mark.parametrize("tin, tf", [(0.01, 0.1), (0.1, 0.01), (0.5, 2.0), (2.0, 0.5),
                                     (1.0, 1.0), (50.0, 5.0), (0.05, 30.0)])
def test_slab_escape_matches_brute_force(tin, tf):
    assert rd.slab_escape_probability(tin, tf) == pytest.approx(_brute_escape(tin, tf),
                                                                abs=2e-4)


@pytest.mark.parametrize("ratio", [0.01, 1.0, 10.0])
def test_slab_escape_semi_infinite_limit(ratio):
    """Slab thick for beam and fluorescence: ½[1 − r·ln(1 + 1/r)], r = μ_f/μ_in
    (the escape-peak formula for a semi-infinite absorber)."""
    tin = 1e5
    expected = 0.5 * (1 - ratio * math.log1p(1 / ratio))
    assert rd.slab_escape_probability(tin, ratio * tin) == pytest.approx(expected, rel=1e-5)


def test_slab_escape_uniform_source_closed_form():
    """τ_in = 0 (uniform creation): P = [1 − 2·E₃(τ_f)]/(2τ_f)."""
    u = np.linspace(1e-7, 1.0, 400001)
    for tf in (0.05, 0.3, 3.0):
        E3 = np.trapezoid(np.exp(-tf / u) * u, u)
        assert rd.slab_escape_probability(0.0, tf) == pytest.approx(
            (1 - 2 * E3) / (2 * tf), rel=1e-6)


def test_slab_escape_limits_shape_and_monotonic():
    assert rd.slab_escape_probability(0.0, 0.0) == pytest.approx(1.0)
    assert rd.slab_escape_probability(1e-6, 1e-6) == pytest.approx(1.0, abs=1e-4)
    assert rd.slab_escape_probability(5.0, 1e6) == pytest.approx(0.0, abs=1e-5)
    assert isinstance(rd.slab_escape_probability(1.0, 1.0), float)
    tf = np.geomspace(1e-3, 1e3, 40)
    p = rd.slab_escape_probability(np.full((2, 40), 0.7), tf)
    assert p.shape == (2, 40)
    assert np.all(np.diff(p[0]) < 0) and np.all((p >= 0) & (p <= 1))


def test_dose_per_fluence_matches_the_dose():
    T, ratio = 0.9303805204734096, 0.6498252819968051
    dpf = rd.dose_per_fluence(21.0, T, 0.1, ratio)
    r = rd.dose_from_attenuation(1e13, 21.0, 1.0, 0.64, T, 0.1, ratio, 1.0)
    fluence = 1e13 * 1.0 / 0.64                              # ph/mm²
    assert dpf * fluence == pytest.approx(r.dose_Gy, rel=1e-12)
    assert rd.dose_per_fluence(21.0, T, 0.1) * fluence == pytest.approx(r.dose_upper_Gy)
    arr = rd.dose_per_fluence(np.array([10.0, 20.0]), np.array([0.5, 0.9]), 0.0)
    assert np.all(np.isnan(arr))


def test_escape_share_is_recorded_and_changes_the_assumption():
    r = rd.dose_from_attenuation(1e12, 21.0, 1.0, 1.0, 0.5, 0.1, 0.7, 1.0,
                                 fluorescence_escape_share=0.25)
    assert r.fluorescence_escape_share == 0.25
    assert any("escaping through the sample faces" in a for a in r.assumptions)
    plain = rd.dose_from_attenuation(1e12, 21.0, 1.0, 1.0, 0.5, 0.1, 0.7, 1.0)
    assert plain.fluorescence_escape_share is None
    assert any("counted as absorbed" in a for a in plain.assumptions)
    # Without μ_en/μ_tot there is nothing the share could have corrected.
    m = rd.dose_from_measurement(1e12, 21.0, 1.0, 1.0, 0.5, 1.0, density=1.0,
                                 fluorescence_escape_share=0.25)
    assert m.fluorescence_escape_share is None
