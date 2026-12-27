"""Fluorescence escape in the radiation dose, and the dose-vs-energy scan.

Phase 4 of planning/radiation-dose/PLAN.md (§10). The escape geometry
(slab_escape_probability) is tested numpy-only in test_radiation_dose.py;
here the xraydb shell data, the NIST check and the hookups.
"""

from __future__ import annotations

import csv

import numpy as np
import pytest

pytest.importorskip("xraydb")
pytest.importorskip("periodictable")

from pyirena.core import scattering_contrast as sc  # noqa: E402
from pyirena.core.radiation_dose import klein_nishina_energy_transfer_fraction  # noqa: E402

# NIST X-ray mass energy-absorption coefficients μ_en/ρ [cm²/g] (Hubbell &
# Seltzer), https://physics.nist.gov/PhysRefData/XrayMassCoef/ElemTab/z<Z>.html
# NIST μ_en treats all fluorescence as leaving: compare with full escape.
NIST_MU_EN = [
    ("Fe", 10, 136.9, 0.015), ("Fe", 20, 22.60, 0.015), ("Fe", 30, 7.251, 0.015),
    ("Cu", 15, 57.88, 0.015), ("Cu", 20, 27.88, 0.015),
    ("Zr", 20, 35.55, 0.05), ("Zr", 30, 16.00, 0.05), ("Zr", 40, 8.129, 0.05),
    ("Pb", 15, 91.00, 0.05), ("Pb", 20, 68.99, 0.05), ("Pb", 30, 25.36, 0.05),
]


def _full_escape_mu_en(el, E):
    comp = sc.compute_compound(el, 1.0)
    mu_en, _ = sc.compute_mu_energy_absorption(comp, E)
    coef, _lines = sc.fluorescence_emission(comp, E)
    return mu_en, mu_en - coef.sum()


@pytest.mark.parametrize("el, E, nist, tol", NIST_MU_EN)
def test_full_escape_reproduces_nist_mu_en(el, E, nist, tol):
    _no_escape, full = _full_escape_mu_en(el, float(E))
    # Residual: cascade fluorescence and Coster–Kronig, not modelled; both
    # leave the estimate high, never low.
    assert full == pytest.approx(nist, rel=tol)
    assert full >= nist * 0.985


def test_without_escape_heavy_elements_are_far_off():
    """Why the correction exists: Zr at 20 keV counts twice the NIST μ_en."""
    no_escape, _ = _full_escape_mu_en("Zr", 20.0)
    assert no_escape / 35.55 > 1.9


def test_below_the_k_edge_only_soft_l_lines_escape():
    """Below every edge with lines (Zr at 17 keV, under the 18.0 keV K edge),
    only L lines near 2 keV exist and the full-escape change is small."""
    no_esc, full = _full_escape_mu_en("Zr", 17.0)
    assert (no_esc - full) / no_esc < 0.12
    assert klein_nishina_energy_transfer_fraction(17.0) > 0


def test_light_samples_are_not_affected():
    for formula, rho in (("H2O", 1.0), ("C5H8N1O2", 1.35), ("CH2", 0.95)):
        c = sc.compute_compound(formula, rho)
        share, esc = sc.compute_absorbed_share([(c, 1.0)], 12.0, optical_depth_in=0.3)
        assert esc < 1e-5


def test_thin_samples_lose_more_than_thick():
    zr = sc.compute_compound("ZrO2", 5.68)
    thin = sc.compute_sample_dose(zr, sc.VACUUM, 21.0, 0.01, 1.0, flux_ph_s=1e12,
                                  area_mm2=1.0)
    thick = sc.compute_sample_dose(zr, sc.VACUUM, 21.0, 1.0, 1.0, flux_ph_s=1e12,
                                   area_mm2=1.0)
    off = sc.compute_sample_dose(zr, sc.VACUUM, 21.0, 0.01, 1.0, flux_ph_s=1e12,
                                 area_mm2=1.0, fluorescence_escape=False)
    assert thin.fluorescence_escape_share > thick.fluorescence_escape_share > 0.05
    assert thin.fluorescence_escape_share > 0.25
    assert thin.dose_Gy < off.dose_Gy
    assert off.fluorescence_escape_share is None
    assert thin.dose_upper_Gy == pytest.approx(off.dose_upper_Gy)   # Eq. 10 unchanged


def test_absorbed_share_does_not_depend_on_density():
    a = sc.compute_compound("ZrO2", 5.68)
    b = sc.compute_compound("ZrO2", 1.0)
    sa = sc.compute_absorbed_share([(a, 1.0)], 21.0, optical_depth_in=0.8)
    sb = sc.compute_absorbed_share([(b, 1.0)], 21.0, optical_depth_in=0.8)
    assert sa[0] == pytest.approx(sb[0], rel=1e-10)
    assert sa[1] == pytest.approx(sb[1], rel=1e-10)


def test_absorbed_share_outside_elam_and_vacuum():
    w = sc.compute_compound("H2O", 1.0)
    assert sc.compute_absorbed_share([(w, 1.0)], 0.05, 1.0) == (None, None)
    assert sc.compute_absorbed_share([(sc.VACUUM, 1.0)], 12.0, 1.0) == (None, None)
    arr, esc = sc.compute_absorbed_share([(w, 1.0)], np.array([0.05, 12.0]),
                                         np.array([1.0, 1.0]))
    assert np.isnan(arr[0]) and np.isfinite(arr[1])


def test_isotopes_use_the_parent_element_lines():
    d = sc.compute_compound("ZrO2", 5.68, isotope_overrides={"O": "18"})
    n = sc.compute_compound("ZrO2", 5.68)
    cd, ld = sc.fluorescence_emission(d, 21.0)
    cn, ln = sc.fluorescence_emission(n, 21.0)
    np.testing.assert_allclose(ld, ln)
    assert cd.sum() < cn.sum()    # heavier O → slightly smaller Zr weight fraction


# ---------------------------------------------------------------------------
# Scan
# ---------------------------------------------------------------------------

def test_scan_dose_matches_single_energy_dose():
    zr, w = sc.compute_compound("ZrO2", 5.68), sc.compute_compound("H2O", 1.0)
    s = sc.compute_anomalous_scan(zr, w, 15.0, 25.0, 41, 1.0, 0.05)
    for i in (0, 20, 40):
        r = sc.compute_sample_dose(zr, w, float(s["energy"][i]), 1.0, 0.05,
                                   flux_ph_s=1e12, area_mm2=1.0)     # 1e12 ph/mm²
        assert s["dose_per_fluence"][i] * 1e12 == pytest.approx(r.dose_Gy, rel=1e-10)
        assert s["dose_per_fluence_upper"][i] * 1e12 == pytest.approx(r.dose_upper_Gy,
                                                                      rel=1e-10)
        assert s["absorbed_share_sample"][i] == pytest.approx(r.mu_en_over_mu_tot)
    # The Zr K edge (18.0 keV) shows as a jump in the dose.
    below = s["dose_per_fluence"][s["energy"] < 17.9][-1]
    above = s["dose_per_fluence"][s["energy"] > 18.1][0]
    assert above > 1.5 * below


def test_scan_outside_elam_and_vacuum():
    w = sc.compute_compound("H2O", 1.0)
    s = sc.compute_anomalous_scan(w, sc.VACUUM, 0.05, 1.0, 20, 0.001, 1.0)
    assert np.isnan(s["dose_per_fluence"][0]) and np.isnan(s["mu_en_1"][0])
    assert np.isfinite(s["dose_per_fluence_upper"][0])     # Eq. 10 needs no μ_en
    assert np.all(np.isfinite(s["dose_per_fluence"][2:]))
    v = sc.compute_anomalous_scan(sc.VACUUM, sc.VACUUM, 5, 25, 10, 1.0, 0.5)
    assert np.all(np.isnan(v["dose_per_fluence"]))


def test_scan_csv_has_the_dose_columns(tmp_path):
    from pyirena.io.contrast_io import export_scan_csv
    w = sc.compute_compound("H2O", 1.0)
    s = sc.compute_anomalous_scan(w, sc.VACUUM, 8, 20, 5, 1.0, 1.0)
    out = tmp_path / "scan.csv"
    export_scan_csv(s, out)
    header = next(csv.reader(open(out, encoding="utf-8")))
    assert "Dose per fluence [Gy per ph/mm^2]" in header
    assert "Mu_en comp1 [cm^-1]" in header


# ---------------------------------------------------------------------------
# API
# ---------------------------------------------------------------------------

def test_api_dose_reports_the_escape_share():
    from pyirena.api import calc_contrast_energy_scan, calc_radiation_dose
    kw = dict(energy_keV=21.0, flux_ph_s=1e12, thickness_mm=0.05, flux_is_per_mm2=True,
              formula="ZrO2", density=5.68)
    on = calc_radiation_dose(**kw)
    off = calc_radiation_dose(**kw, fluorescence_escape=False)
    assert on["fluorescence_escape_share"] > 0.2 and off["fluorescence_escape_share"] is None
    assert on["dose_Gy"] < off["dose_Gy"]
    # Measured T with a formula but no density: same share as with the density.
    T = on["transmission"]
    nd = calc_radiation_dose(**{**kw, "density": None}, measured_transmission=T)
    wd = calc_radiation_dose(**kw, measured_transmission=T)
    assert nd["fluorescence_escape_share"] == pytest.approx(wd["fluorescence_escape_share"])
    assert nd["dose_Gy"] == pytest.approx(wd["dose_Gy"], rel=1e-10)
    scan = calc_contrast_energy_scan("ZrO2", 5.68, "H2O", 1.0, 15, 25, n_points=11)
    assert len(scan["dose_per_fluence"]) == 11
    assert "dose_per_fluence" in scan["units"]


# ---------------------------------------------------------------------------
# GUI (offscreen)
# ---------------------------------------------------------------------------

def test_graph_window_draws_the_dose_plot():
    try:
        from pyirena.gui._qt import QApplication
    except ImportError:
        pytest.skip("Qt not available")
    pytest.importorskip("pyqtgraph")
    QApplication.instance() or QApplication([])
    from pyirena.gui.contrast_panel import ContrastGraphWindow
    w = sc.compute_compound("H2O", 1.0)
    s = sc.compute_anomalous_scan(w, sc.VACUUM, 5, 25, 50, 1.0, 1.0)
    win = ContrastGraphWindow()
    win.update_scan(s, "water", "vacuum")
    names = [it.name() for it in win._ax_dose.listDataItems()]
    assert "Dose (sample)" in names and "Eq. 10 upper bound" in names
    assert len(win._axes_list) == 4
    win.close()
