"""Energy-absorption coefficient μ_en (Elam + Klein–Nishina) for the dose.

Checks against NIST and the hookup in scattering_contrast; the dose formula
itself is tested in test_radiation_dose.py. Design record:
planning/radiation-dose/PLAN.md §1.2.
"""

import math

import numpy as np
import pytest

pytest.importorskip("xraydb")
pytest.importorskip("periodictable")

from pyirena.core import radiation_dose as rd  # noqa: E402
from pyirena.core import scattering_contrast as sc  # noqa: E402

# NIST X-ray mass energy-absorption coefficients for liquid water [cm²/g]
# https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/water.html
NIST_WATER_MU_EN = {8: 9.915, 10: 4.944, 15: 1.374, 20: 0.5503,
                    30: 0.1557, 40: 0.06947, 50: 0.04223, 80: 0.02597}


@pytest.mark.parametrize("E, nist", sorted(NIST_WATER_MU_EN.items()))
def test_water_mu_en_matches_nist(E, nist):
    water = sc.compute_compound("H2O", 1.0)
    mu_en, mu_tot = sc.compute_mu_energy_absorption(water, float(E))
    assert mu_en == pytest.approx(nist, rel=0.02)
    assert 0 < mu_en < mu_tot


def test_mu_en_array_matches_scalar_and_density_scales():
    water = sc.compute_compound("H2O", 1.0)
    E = np.array([8.0, 21.0, 40.0])
    en, tot = sc.compute_mu_energy_absorption(water, E)
    assert en.shape == E.shape
    assert en[1] == pytest.approx(sc.compute_mu_energy_absorption(water, 21.0)[0])
    dense = sc.compute_compound("H2O", 2.0)
    assert sc.compute_mu_energy_absorption(dense, 21.0)[0] == pytest.approx(2 * en[1])


def test_absorbed_share_spans_the_range_in_the_plan():
    """At 21 keV, μ_en/μ_tot runs from ~0.4 (polyethylene) to ~0.97 (PbS)."""
    def share(formula):
        en, tot = sc.compute_mu_energy_absorption(sc.compute_compound(formula, 1.0), 21.0)
        return en / tot
    assert share("CH2") == pytest.approx(0.41, abs=0.02)
    assert share("H2O") == pytest.approx(0.65, abs=0.02)
    assert share("PbS") == pytest.approx(0.97, abs=0.01)


def test_elam_total_close_to_chantler_total_for_water():
    """The Elam ratio is applied to the Chantler (1 − T); the totals must agree."""
    a = sc.compute_anomalous(sc.compute_compound("H2O", 1.0), 21.0)
    assert a.mu_tot_elam == pytest.approx(a.mu_linear, rel=0.02)


def test_mu_en_outside_elam_tables_raises_but_anomalous_still_works():
    water = sc.compute_compound("H2O", 1.0)
    with pytest.raises(ValueError, match="Elam"):
        sc.compute_mu_energy_absorption(water, 0.05)
    a = sc.compute_anomalous(water, 0.05)      # inside Chantler, below Elam
    assert math.isnan(a.mu_en) and math.isnan(a.mu_tot_elam)
    assert a.mu_linear > 0


def test_mu_en_isotopes_use_parent_tables_and_own_mass():
    h = sc.compute_anomalous(sc.compute_compound("H2O", 1.0), 12.0)
    d = sc.compute_anomalous(sc.compute_compound("H2O", 1.0, isotope_overrides={"H": "2"}),
                             12.0)
    d2 = sc.compute_anomalous(sc.compute_compound("D2O", 1.0), 12.0)
    assert d.mu_en == pytest.approx(d2.mu_en, rel=1e-9)
    assert d.mu_en < h.mu_en          # same electrons, heavier molecule


def test_contrast_result_mixes_mu_en_by_volume():
    c1 = sc.compute_compound("SiO2", 2.2)
    c2 = sc.compute_compound("H2O", 1.0)
    vf = 0.1
    res = sc.compute_contrast_anomalous(c1, c2, 21.0, 1.0, vf)
    a1, a2 = sc.compute_anomalous(c1, 21.0), sc.compute_anomalous(c2, 21.0)
    assert res.mu_en_1 == pytest.approx(a1.mu_en)
    assert res.mu_en_2 == pytest.approx(a2.mu_en)
    assert res.mu_en_sample == pytest.approx(vf * a1.mu_en + (1 - vf) * a2.mu_en)
    assert res.mu_tot_elam_sample == pytest.approx(
        vf * a1.mu_tot_elam + (1 - vf) * a2.mu_tot_elam)


def test_vacuum_partner_gives_zero_mu_en():
    res = sc.compute_contrast_anomalous(sc.compute_compound("H2O", 1.0), sc.VACUUM, 12.0)
    assert res.mu_en_2 == 0.0 and res.mu_en_1 > 0


def test_old_result_objects_still_construct_with_defaults():
    assert sc.AnomalousResult().mu_en == 0.0
    r = sc.ContrastResult(xray_contrast=1.0)
    assert r.mu_en_sample == 0.0 and r.mu_tot_elam_sample == 0.0


def test_theory_and_measured_paths_agree_when_transmission_agrees():
    """PLAN §4: theory ≡ measured when T_meas = T_theory."""
    rho, d_mm, E = 1.35, 1.5, 21.0
    prot = sc.compute_compound("C5H8N1O2", rho)
    a = sc.compute_anomalous(prot, E, d_mm)
    ratio = a.mu_en / a.mu_tot_elam
    common = dict(flux_ph_s=1e13, energy_keV=E, exposure_s=1.0, area_mm2=0.64)
    theory = rd.dose_from_attenuation(**common, transmission=a.transmission,
                                      mass_per_area_g_cm2=rho * d_mm * 0.1,
                                      mu_en_over_mu_tot=ratio, thickness_mm=d_mm)
    meas = rd.dose_from_measurement(**common, transmission_measured=a.transmission,
                                    thickness_mm=d_mm, mu_tot_over_rho=a.mu_linear / rho,
                                    mu_en_over_mu_tot=ratio)
    assert meas.method == "measured_chemistry"
    assert meas.mass_per_area_g_cm2 == pytest.approx(theory.mass_per_area_g_cm2, rel=1e-10)
    assert meas.dose_Gy == pytest.approx(theory.dose_Gy, rel=1e-10)
    assert meas.dose_upper_Gy == pytest.approx(theory.dose_upper_Gy, rel=1e-10)
