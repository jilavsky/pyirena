"""Tests for pyirena.core.radiation_dose_tables — the xraydb half of the dose
method that Matilda vendors (planning/radiation-dose/PLAN.md §11).

The module must give the same numbers as the pyIrena compound path (which
weighs atoms with periodictable masses) and must work as a standalone pair
with radiation_dose.py, imported relatively, with only numpy and xraydb.
"""

import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("xraydb")

from pyirena.core import radiation_dose as rd  # noqa: E402
from pyirena.core import radiation_dose_tables as rdt  # noqa: E402

CORE = Path(rd.__file__).resolve().parent


# --- composition ------------------------------------------------------------

def test_weight_fractions_water():
    w = rdt.formula_weight_fractions("H2O")
    assert set(w) == {"H", "O"}
    assert sum(w.values()) == pytest.approx(1.0)
    assert w["H"] == pytest.approx(2 * 1.0078 / (2 * 1.0078 + 15.999), rel=1e-6)


def test_heavy_water_uses_deuterium_mass_under_hydrogen_tables():
    w = rdt.formula_weight_fractions("D2O")
    assert set(w) == {"H", "O"}
    assert w["H"] == pytest.approx(2 * 2.01410177784 / (2 * 2.01410177784 + 15.999), rel=1e-9)
    mixed = rdt.formula_weight_fractions("HDO")
    assert set(mixed) == {"H", "O"}


def test_symbols_starting_with_d_or_t_are_not_isotopes():
    assert set(rdt.formula_weight_fractions("Dy2O3")) == {"Dy", "O"}
    assert set(rdt.formula_weight_fractions("TiO2")) == {"Ti", "O"}


def test_parentheses_and_fractional_counts():
    w = rdt.formula_weight_fractions("Ca10(PO4)6(OH)2")
    assert set(w) == {"Ca", "P", "O", "H"}
    assert sum(w.values()) == pytest.approx(1.0)
    assert sum(rdt.formula_weight_fractions("Fe2O3.5").values()) == pytest.approx(1.0)


@pytest.mark.parametrize("bad", ["", "   ", "Xx2", "h2o", "ZrO2-x"])
def test_bad_formula_raises(bad):
    with pytest.raises(ValueError):
        rdt.formula_weight_fractions(bad)


def test_resolve_material_formula_has_no_density():
    w, rho, formula = rdt.resolve_material("H2O")
    assert rho is None and formula == "H2O"
    assert w == rdt.formula_weight_fractions("H2O")


def test_resolve_material_name_supplies_formula_and_density():
    w, rho, formula = rdt.resolve_material("Kapton")
    assert formula == "C22H10N2O5"
    assert rho == pytest.approx(1.42)
    assert w == rdt.formula_weight_fractions("C22H10N2O5")
    with pytest.raises(ValueError, match="neither"):
        rdt.resolve_material("unobtainium")


# --- agreement with the pyIrena compound path -----------------------------------

@pytest.mark.parametrize("formula,density", [("H2O", 1.0), ("ZrO2", 5.68), ("PbS", 7.6)])
def test_tables_match_compound_path(formula, density):
    sc = pytest.importorskip("pyirena.core.scattering_contrast")
    comp = sc.compute_compound(formula, density)
    part = rdt.partial_densities(rdt.formula_weight_fractions(formula), density)
    E = np.array([8.0, 12.0, 21.0, 30.0])
    for a, b in zip(rdt.mu_energy_absorption(part, E),
                    sc.compute_mu_energy_absorption(comp, E), strict=True):
        # Only the atomic masses differ (xraydb vs periodictable): < 1e-4.
        np.testing.assert_allclose(a, b, rtol=1e-4)
    assert rdt.mu_chantler(part, 21.0) == pytest.approx(
        sc.compute_anomalous(comp, 21.0).mu_linear, rel=1e-4)
    s1 = rdt.absorbed_share(part, E, np.full(E.shape, 0.7))
    s2 = sc.compute_absorbed_share([(comp, 1.0)], E, np.full(E.shape, 0.7))
    np.testing.assert_allclose(s1[0], s2[0], rtol=1e-4)
    np.testing.assert_allclose(s1[1], s2[1], rtol=1e-4, atol=1e-9)


def test_share_is_density_independent():
    w = rdt.formula_weight_fractions("ZrO2")
    a = rdt.absorbed_share(rdt.partial_densities(w, 1.0), 21.0, 0.8)
    b = rdt.absorbed_share(rdt.partial_densities(w, 5.68), 21.0, 0.8)
    assert a == pytest.approx(b, rel=1e-12)


def test_empty_material_and_out_of_range():
    assert rdt.absorbed_share({}, 21.0, 0.5) == (None, None)
    assert rdt.absorbed_share({"O": 0.0}, 21.0, 0.5) == (None, None)
    assert rdt.absorbed_share({"O": 1.0}, 0.05, 0.5) == (None, None)
    assert rdt.mu_energy_absorption({}, 21.0) == (0.0, 0.0)
    with pytest.raises(ValueError, match="Elam"):
        rdt.mu_energy_absorption({"O": 1.0}, 0.05)
    with pytest.raises(ValueError, match="Chantler"):
        rdt.mu_chantler({"O": 1.0}, 1000.0)


# --- the one call Matilda makes: golden numbers (PLAN §11, Matilda plan §5) ---------

_BEAM = dict(flux_ph_s=1e13, area_mm2=0.64, exposure_s=1.0)


def _dose(formula, T, d_mm, escape=True):
    inp = rdt.measured_dose_inputs(formula, 21.0, T, fluorescence_escape=escape)
    return rd.dose_from_measurement(
        energy_keV=21.0, transmission_measured=T, thickness_mm=d_mm,
        mu_tot_over_rho=inp["mu_tot_over_rho"],
        mu_en_over_mu_tot=inp["mu_en_over_mu_tot"],
        fluorescence_escape_share=inp["fluorescence_escape_share"], **_BEAM), inp


def test_golden_water():
    res, inp = _dose("H2O", 0.93, 1.0)
    assert res.method == "measured_chemistry"
    assert res.dose_Gy == pytest.approx(2377.88, rel=2e-4)
    assert res.dose_upper_Gy == pytest.approx(3659.26, rel=2e-4)
    assert inp["fluorescence_escape_share"] < 1e-5
    assert inp["tabulated_density"] is None


def test_golden_zirconia_with_and_without_escape():
    res, inp = _dose("ZrO2", 0.30, 0.05)
    assert res.dose_Gy == pytest.approx(102139, rel=2e-4)
    assert res.dose_upper_Gy == pytest.approx(144184, rel=2e-4)
    assert inp["fluorescence_escape_share"] == pytest.approx(0.2799, abs=2e-4)
    off, inp_off = _dose("ZrO2", 0.30, 0.05, escape=False)
    assert off.dose_Gy == pytest.approx(141841, rel=2e-4)
    assert inp_off["fluorescence_escape_share"] is None


def test_matches_api_calculator():
    from pyirena.api import calc_radiation_dose
    api = calc_radiation_dose(energy_keV=21.0, flux_ph_s=1e13, thickness_mm=0.05,
                              beam_area_mm2=0.64, formula="ZrO2", measured_transmission=0.3)
    res, _ = _dose("ZrO2", 0.30, 0.05)
    assert res.dose_Gy == pytest.approx(api["dose_Gy"], rel=1e-4)


def test_no_escape_correction_without_usable_transmission():
    inp = rdt.measured_dose_inputs("ZrO2", 21.0, None)
    assert inp["fluorescence_escape_share"] is None
    assert inp["mu_en_over_mu_tot"] is not None
    assert rdt.measured_dose_inputs("ZrO2", 21.0, 1.0)["fluorescence_escape_share"] is None


# --- vendoring: the pair works on its own -------------------------------------------

def test_pair_works_as_standalone_package(tmp_path):
    """What Matilda does: both files in a package of its own, relative import."""
    pkg = tmp_path / "vendored_dose"
    pkg.mkdir()
    (pkg / "__init__.py").write_text("")
    for name in ("radiation_dose.py", "radiation_dose_tables.py"):
        shutil.copyfile(CORE / name, pkg / name)
    code = textwrap.dedent(f"""
        import sys
        sys.path.insert(0, {str(tmp_path)!r})
        from vendored_dose import radiation_dose_tables as t
        inp = t.measured_dose_inputs("H2O", 21.0, 0.93)
        assert 0.6 < inp["mu_en_over_mu_tot"] < 0.7, inp["mu_en_over_mu_tot"]
        assert not any(m.startswith("pyirena") for m in sys.modules), "pulled in pyirena"
        assert "periodictable" not in sys.modules
        print("ok")
    """)
    out = subprocess.run([sys.executable, "-I", "-c", code], cwd=tmp_path,
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "ok"


def test_core_is_numpy_only_and_tables_import_xraydb_lazily():
    for name in ("radiation_dose.py", "radiation_dose_tables.py"):
        src = (CORE / name).read_text(encoding="utf-8")
        assert "pyirena" not in [ln.split()[1].split(".")[0] for ln in src.splitlines()
                                 if ln.startswith(("import ", "from "))], name
        top = [ln for ln in src.splitlines() if ln.startswith(("import ", "from "))]
        assert not any("xraydb" in ln or "scipy" in ln or "periodictable" in ln
                       for ln in top), (name, top)
    for name in ("radiation_dose.py", "radiation_dose_tables.py"):
        assert '__version__ = "' in (CORE / name).read_text(encoding="utf-8")
