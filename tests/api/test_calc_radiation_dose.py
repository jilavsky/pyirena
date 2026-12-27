"""calc_radiation_dose: the API/MCP face of the radiation-dose engine.

Phase 3 of planning/radiation-dose/PLAN.md. The physics is tested in
tests/test_radiation_dose.py; here: argument handling, the tiers an agent
sees, error codes, JSON safety and the dispatcher registration.
"""

from __future__ import annotations

import json
import math

import pytest

pytest.importorskip("xraydb")
pytest.importorskip("periodictable")

from pyirena import api  # noqa: E402
from pyirena.api.calculator_schemas import CALCULATOR_SCHEMA_BY_NAME  # noqa: E402
from pyirena.api.calculators import calc_compound, calc_radiation_dose  # noqa: E402
from pyirena.mcp import dispatch  # noqa: E402

WATER_21 = dict(energy_keV=21.0, flux_ph_s=1e13, beam_width_mm=0.8, beam_height_mm=0.8,
                formula="H2O", density=1.0, thickness_mm=1.0)


def _json_safe(d):
    assert json.loads(json.dumps(d, allow_nan=False)) == d


def test_hand_case_through_the_api():
    r = calc_radiation_dose(**WATER_21, exposure_s=10.0, dose_limit_Gy=1000.0)
    assert "error" not in r
    assert r["reported_as"] == "dose" and r["method"] == "theory"
    assert r["transmission_source"] == "calculated"
    assert r["dose_rate_Gy_s"] == pytest.approx(2378.36, rel=1e-5)
    assert r["dose_Gy"] == pytest.approx(23783.6, rel=1e-5)
    assert r["dose_upper_Gy"] == pytest.approx(36600, rel=1e-3)
    assert r["time_to_limit_s"] == pytest.approx(1000 / 2378.36, rel=1e-5)
    assert r["units"]["dose_Gy"] == "Gy"
    assert r["sample"]["formula"] == "H2O"
    assert r["assumptions"]
    _json_safe(r)


def test_area_and_flux_per_mm2_agree_with_width_height():
    a = calc_radiation_dose(**WATER_21)
    kw = {k: v for k, v in WATER_21.items() if not k.startswith("beam_")}
    b = calc_radiation_dose(**kw, beam_area_mm2=0.64)
    c = calc_radiation_dose(**{**kw, "flux_ph_s": 1e13 / 0.64}, flux_is_per_mm2=True)
    assert b["dose_Gy"] == pytest.approx(a["dose_Gy"])
    assert c["dose_Gy"] == pytest.approx(a["dose_Gy"])
    same = calc_radiation_dose(**WATER_21, beam_area_mm2=0.64)
    assert "error" not in same


def test_inconsistent_beam_area_is_an_error():
    r = calc_radiation_dose(**WATER_21, beam_area_mm2=2.0)
    assert r["code"] == "DOSE_MISSING_BEAM"


def test_missing_beam_is_an_error_not_a_guess():
    kw = {k: v for k, v in WATER_21.items() if not k.startswith("beam_")}
    r = calc_radiation_dose(**kw)
    assert r["code"] == "DOSE_MISSING_BEAM"
    assert "guess" in r["suggestion"]
    r = calc_radiation_dose(**{**WATER_21, "beam_height_mm": None})
    assert r["code"] == "DOSE_MISSING_BEAM"


def test_missing_thickness_and_missing_sample():
    assert calc_radiation_dose(**{**WATER_21, "thickness_mm": None})["code"] == \
        "DOSE_MISSING_THICKNESS"
    assert calc_radiation_dose(**{**WATER_21, "density": None})["code"] == "DOSE_NO_MASS"
    assert calc_radiation_dose(**{**WATER_21, "formula": ""})["code"] == "DOSE_NO_MASS"


def test_zero_flux_is_not_computed_never_zero_gray():
    r = calc_radiation_dose(**{**WATER_21, "flux_ph_s": 0.0})
    assert r["code"] == "DOSE_NOT_COMPUTED" and "Flux" in r["error"]
    assert "dose_Gy" not in r


def test_bad_density_and_formula():
    assert calc_radiation_dose(**{**WATER_21, "density": -1.0})["code"] == "BAD_VALUE"
    assert calc_radiation_dose(**{**WATER_21, "formula": "Xq2"})["code"] == "BAD_FORMULA"


def test_solute_in_solvent():
    kw = dict(energy_keV=12.0, flux_ph_s=1e12, flux_is_per_mm2=True, thickness_mm=1.5,
              formula="SiO2", density=2.2, formula_2="H2O", density_2=1.0)
    assert calc_radiation_dose(**kw)["code"] == "DOSE_MISSING_VOL_FRAC"
    r = calc_radiation_dose(**kw, vol_frac_1=0.05)
    assert r["reported_as"] == "dose"
    assert r["mass_per_area_g_cm2"] == pytest.approx((0.05 * 2.2 + 0.95) * 0.15)
    assert r["sample"]["vol_frac_1"] == 0.05
    # vol_frac_1 = 0 is pure solvent
    pure = calc_radiation_dose(**{**kw, "formula": "H2O", "density": 1.0,
                                  "formula_2": ""})
    zero = calc_radiation_dose(**kw, vol_frac_1=0.0)
    assert zero["dose_Gy"] == pytest.approx(pure["dose_Gy"], rel=1e-10)
    no_dens = calc_radiation_dose(**{**kw, "density_2": None}, vol_frac_1=0.05)
    assert no_dens["code"] == "DOSE_NO_MASS"


@pytest.mark.parametrize("extra, reported_as, method", [
    (dict(formula="H2O", density=1.0), "dose", "measured_chemistry"),
    (dict(formula="H2O"), "dose", "measured_chemistry"),
    (dict(density=1.0), "upper_bound", "measured_density"),
    (dict(), "energy_per_volume", "measured_volume_only"),
])
def test_measured_transmission_tiers(extra, reported_as, method):
    r = calc_radiation_dose(energy_keV=21.0, flux_ph_s=1e13, beam_area_mm2=0.64,
                            thickness_mm=1.0, measured_transmission=0.93, **extra)
    assert r["reported_as"] == reported_as and r["method"] == method
    assert r["transmission_source"] == "measured"
    assert r["energy_density_J_cm3"] > 0
    if reported_as == "energy_per_volume":
        assert r["dose_Gy"] is None and r["dose_upper_Gy"] is None
    if reported_as == "upper_bound":
        assert r["dose_Gy"] is None
    _json_safe(r)


def test_formula_without_density_equals_formula_with_density():
    """The packing-independent mass needs no density."""
    base = dict(energy_keV=21.0, flux_ph_s=1e13, beam_area_mm2=0.64, thickness_mm=1.0,
                measured_transmission=0.8, formula="C5H8N1O2")
    a = calc_radiation_dose(**base)
    b = calc_radiation_dose(**base, density=1.35)
    assert a["dose_Gy"] == pytest.approx(b["dose_Gy"], rel=1e-10)


def test_measured_equals_calculated_at_the_calculated_transmission():
    th = calc_radiation_dose(**WATER_21)
    me = calc_radiation_dose(**WATER_21, measured_transmission=th["transmission"])
    assert me["dose_Gy"] == pytest.approx(th["dose_Gy"], rel=1e-10)


def test_noisy_measured_transmission_falls_back_with_a_warning():
    r = calc_radiation_dose(**{**WATER_21, "thickness_mm": 0.05}, measured_transmission=0.999)
    assert r["method"] == "theory" and r["transmission_source"] == "calculated"
    assert any("0.98" in w for w in r["warnings"])


def test_energy_outside_the_elam_tables_gives_the_upper_bound():
    r = calc_radiation_dose(**{**WATER_21, "energy_keV": 0.05, "thickness_mm": 0.0001})
    assert r["reported_as"] == "upper_bound"
    assert any("Elam" in w for w in r["warnings"])


def test_calc_compound_reports_mu_en():
    r = calc_compound("H2O", 1.0, energy_keV=21.0)
    assert r["anomalous"]["mu_en"] == pytest.approx(0.4713, rel=1e-3)
    assert r["anomalous"]["units"]["mu_en"] == "cm^-1"
    low = calc_compound("H2O", 1.0, energy_keV=0.05)
    assert low["anomalous"]["mu_en"] is None
    _json_safe(low)


def test_exported_and_dispatched():
    assert api.calc_radiation_dose is calc_radiation_dose
    assert "calc_radiation_dose" in api.__all__
    names = {t["name"] for t in dispatch.list_tools("calculators")["tools"]}
    assert "calc_radiation_dose" in names
    schema = dispatch.describe_tool("calc_radiation_dose")
    assert schema["category"] == "calculators"
    assert set(schema["input_schema"]["required"]) == {"energy_keV", "flux_ph_s",
                                                       "thickness_mm"}


def test_schema_matches_the_signature():
    import inspect
    params = set(inspect.signature(calc_radiation_dose).parameters)
    props = set(CALCULATOR_SCHEMA_BY_NAME["calc_radiation_dose"]["input_schema"]
                ["properties"])
    assert props == params


def test_schema_tells_the_agent_the_rules():
    desc = CALCULATOR_SCHEMA_BY_NAME["calc_radiation_dose"]["description"]
    for phrase in ("not a damage prediction", "RNase", "BSA", "never invent",
                   "upper_bound", "Do NOT assume water density"):
        assert phrase.lower() in desc.lower(), phrase


def test_call_through_the_dispatcher():
    r = dispatch.call_tool("calc_radiation_dose", dict(WATER_21))
    assert math.isclose(r["dose_rate_Gy_s"], 2378.36, rel_tol=1e-5)
    # Same tool on the path-free (ZMQ-style) profile: it touches no files.
    assert dispatch._REGISTRY["calc_radiation_dose"]["touches_files"] is False
