"""Radiation dose in the Scattering Contrast panel, its state and CSV (offscreen).

Phase 2 of planning/radiation-dose/PLAN.md. The physics is tested in
test_radiation_dose.py; here: the panel passes the right inputs, shows the
right rows, and the settings survive a restart and an old state file.
"""

from __future__ import annotations

import csv
import json

import pytest

pytest.importorskip("xraydb")
pytest.importorskip("periodictable")

from pyirena.core import scattering_contrast as sc  # noqa: E402
from pyirena.io.contrast_io import export_results_csv  # noqa: E402
from pyirena.state.state_manager import StateManager  # noqa: E402

# ---------------------------------------------------------------------------
# Core helper used by the panel (and by the API in phase 3)
# ---------------------------------------------------------------------------


def _water():
    return sc.compute_compound("H2O", 1.0)


def test_sample_dose_theory_matches_the_hand_case():
    r = sc.compute_sample_dose(_water(), sc.VACUUM, 21.0, 1.0, 1.0,
                               flux_ph_s=1e13, area_mm2=0.64)
    assert r.method == "theory"
    assert r.dose_rate_Gy_s == pytest.approx(2378.36, rel=1e-5)
    assert r.dose_rate_upper_Gy_s == pytest.approx(3660.0, rel=1e-3)
    assert any("Elam" in a for a in r.assumptions)


def test_sample_dose_two_phase_mixes_by_volume():
    silica, water = sc.compute_compound("SiO2", 2.2), _water()
    vf, d = 0.2, 1.0
    r = sc.compute_sample_dose(silica, water, 12.0, d, vf, flux_ph_s=1e12, area_mm2=1.0,
                               fluorescence_escape=False)
    c = sc.compute_contrast_anomalous(silica, water, 12.0, d, vf)
    assert r.transmission == pytest.approx(c.transmission_sample, rel=1e-12)
    assert r.mass_per_area_g_cm2 == pytest.approx((vf * 2.2 + (1 - vf) * 1.0) * 0.1)
    assert r.mu_en_over_mu_tot == pytest.approx(c.mu_en_sample / c.mu_tot_elam_sample)
    assert r.fluorescence_escape_share is None
    # With the escape correction (default) the share can only go down.
    e = sc.compute_sample_dose(silica, water, 12.0, d, vf, flux_ph_s=1e12, area_mm2=1.0)
    assert 0 <= e.fluorescence_escape_share < 0.01
    assert e.mu_en_over_mu_tot <= r.mu_en_over_mu_tot
    assert any("Two-phase" in a for a in r.assumptions)


def test_sample_dose_measured_equals_theory_at_the_calculated_T():
    w = _water()
    th = sc.compute_sample_dose(w, sc.VACUUM, 15.0, 2.0, 1.0, flux_ph_s=1e12, area_mm2=1.0)
    me = sc.compute_sample_dose(w, sc.VACUUM, 15.0, 2.0, 1.0, flux_ph_s=1e12, area_mm2=1.0,
                                measured_transmission=th.transmission)
    assert me.method == "measured_chemistry"
    assert me.dose_Gy == pytest.approx(th.dose_Gy, rel=1e-10)


def test_sample_dose_vacuum_cases():
    r = sc.compute_sample_dose(sc.VACUUM, sc.VACUUM, 12.0, 1.0, 0.5,
                               flux_ph_s=1e12, area_mm2=1.0)
    assert not r.computed and "vacuum" in r.reason
    m = sc.compute_sample_dose(sc.VACUUM, sc.VACUUM, 12.0, 1.0, 0.5, flux_ph_s=1e12,
                               area_mm2=1.0, measured_transmission=0.7)
    assert m.method == "measured_volume_only" and m.dose_Gy is None
    assert m.energy_density_J_cm3 > 0


def test_sample_dose_zero_thickness_says_so():
    r = sc.compute_sample_dose(_water(), sc.VACUUM, 12.0, 0.0, 1.0,
                               flux_ph_s=1e12, area_mm2=1.0)
    assert not r.computed and "thickness" in r.reason.lower()


def test_sample_dose_outside_elam_gives_upper_bound_with_warning():
    r = sc.compute_sample_dose(_water(), sc.VACUUM, 0.05, 0.001, 1.0,
                               flux_ph_s=1e12, area_mm2=1.0)
    assert r.computed and r.dose_Gy is None and r.dose_upper_Gy is not None
    assert any("Elam" in w for w in r.warnings)


# ---------------------------------------------------------------------------
# CSV
# ---------------------------------------------------------------------------

def _csv_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.reader(fh))


def test_csv_has_dose_rows(tmp_path):
    w = _water()
    c = sc.compute_contrast_anomalous(w, sc.VACUUM, 21.0, 1.0, 1.0)
    dose = sc.compute_sample_dose(w, sc.VACUUM, 21.0, 1.0, 1.0,
                                  flux_ph_s=1e13, area_mm2=0.64)
    out = tmp_path / "r.csv"
    export_results_csv({"comp1": w.__dict__, "comp2": sc.VACUUM.__dict__,
                        "contrast": c.__dict__, "anomalous": {"energy_keV": 21.0},
                        "dose": dose.to_dict()}, out)
    rows = {r[0]: r for r in _csv_rows(out) if r}
    assert "--- Radiation dose ---" in rows
    assert float(rows["Dose rate"][2]) == pytest.approx(2378.36, rel=1e-3)
    assert rows["Transmission used"][3] == "calculated"
    assert "Assumption" in rows


def test_csv_without_dose_is_unchanged(tmp_path):
    """Callers that never pass 'dose' (old code, scripts) get the old file."""
    w = _water()
    c = sc.compute_contrast_anomalous(w, sc.VACUUM, 12.0)
    out = tmp_path / "r.csv"
    export_results_csv({"comp1": w.__dict__, "comp2": sc.VACUUM.__dict__,
                        "contrast": c.__dict__, "anomalous": {"energy_keV": 12.0}}, out)
    assert not any(r and "Radiation dose" in r[0] for r in _csv_rows(out))


def test_csv_not_computed_dose_gives_the_reason(tmp_path):
    w = _water()
    c = sc.compute_contrast_anomalous(w, sc.VACUUM, 12.0)
    dose = sc.compute_sample_dose(w, sc.VACUUM, 12.0, 1.0, 1.0, flux_ph_s=0.0, area_mm2=1.0)
    out = tmp_path / "r.csv"
    export_results_csv({"comp1": w.__dict__, "contrast": c.__dict__,
                        "dose": dose.to_dict()}, out)
    rows = {r[0]: r for r in _csv_rows(out) if r}
    assert "Flux" in rows["Dose not computed"][2]


# ---------------------------------------------------------------------------
# State
# ---------------------------------------------------------------------------

def test_old_state_file_gets_dose_defaults(tmp_path):
    f = tmp_path / "state.json"
    StateManager(f).save()
    data = json.loads(f.read_text(encoding="utf-8"))
    del data["contrast"]["dose"]
    data["contrast"]["energy_keV"] = 8.0
    f.write_text(json.dumps(data), encoding="utf-8")
    sm = StateManager(f)
    assert sm.state["contrast"]["energy_keV"] == 8.0
    assert sm.state["contrast"]["dose"]["flux_ph_s"] == 1e12


# ---------------------------------------------------------------------------
# Panel (offscreen)
# ---------------------------------------------------------------------------

def _require_qt():
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt not available", allow_module_level=False)
    pytest.importorskip("pyqtgraph")


@pytest.fixture(scope="module")
def qapp():
    _require_qt()
    from pyirena.gui._qt import QApplication
    yield QApplication.instance() or QApplication([])


def _panel(qapp, tmp_path, state_file=None):
    from pyirena.gui.contrast_panel import ContrastPanel
    sm = StateManager(state_file or tmp_path / "state.json")
    return ContrastPanel(state_manager=sm), sm


def _row_value(panel, label, col=2):
    from pyirena.gui.contrast_panel import _T_ROWS
    for row, entry in enumerate(_T_ROWS):
        if entry[1] == label:
            return panel._tbl.item(row, col).text()
    raise KeyError(label)


def _set_water_case(p):
    p._c1_refs["formula"].setText("H2O")
    p._c1_refs["density"].setValue(1.0)
    p._set_vacuum(2)
    p._energy_spin.setValue(21.0)
    p._thick_spin.setValue(1.0)
    p._vf_spin.setValue(1.0)
    p._flux_le.setText("1e13")
    p._beam_w_spin.setValue(0.8)
    p._beam_h_spin.setValue(0.8)
    p._exposure_spin.setValue(1.0)


def test_panel_defaults_match_state_defaults(qapp, tmp_path):
    from pyirena.gui.contrast_panel import _DOSE_DEFAULTS
    assert StateManager.DEFAULT_STATE["contrast"]["dose"] == _DOSE_DEFAULTS
    p, _ = _panel(qapp, tmp_path)
    assert p._collect_dose_state() == _DOSE_DEFAULTS
    p.deleteLater()


def test_panel_calculate_fills_the_dose_rows(qapp, tmp_path):
    from pyirena.gui.contrast_panel import _fmt
    p, _ = _panel(qapp, tmp_path)
    _set_water_case(p)
    p._on_calculate()
    assert p._dose.method == "theory"
    assert p._dose.dose_rate_Gy_s == pytest.approx(2378.36, rel=1e-5)
    assert _row_value(p, "Dose rate") == _fmt(p._dose.dose_rate_Gy_s)
    assert _row_value(p, "Dose for exposure") == _fmt(p._dose.dose_Gy)
    assert _row_value(p, "Transmission used", 3) == "calculated"
    assert _row_value(p, "Energy absorption μ_en") == _fmt(p._contrast.mu_en_1)
    assert "Dose:" in p._status_lbl.text()
    p.deleteLater()


def test_panel_measured_transmission_and_flux_per_mm2(qapp, tmp_path):
    p, _ = _panel(qapp, tmp_path)
    _set_water_case(p)
    p._flux_per_mm2_cb.setChecked(True)
    assert not p._beam_w_spin.isEnabled()
    assert p._flux_unit_lbl.text() == "ph/s/mm²"
    p._use_meas_T_cb.setChecked(True)
    assert p._meas_T_spin.isEnabled()
    p._meas_T_spin.setValue(0.9)
    p._on_calculate()
    assert p._dose.method == "measured_chemistry"
    assert p._dose.flux_is_per_mm2 and p._dose.area_mm2 == 1.0
    assert _row_value(p, "Transmission used", 3) == "measured"
    assert _row_value(p, "Irradiated mass", 3) == "per mm² of beam"
    p.deleteLater()


def test_panel_bad_flux_reports_not_computed(qapp, tmp_path):
    p, _ = _panel(qapp, tmp_path)
    _set_water_case(p)
    p._flux_le.setText("")
    p._on_calculate()
    assert not p._dose.computed
    assert "Dose not computed" in p._status_lbl.text()
    assert _row_value(p, "Dose for exposure") == "—"
    p.deleteLater()


def test_panel_dose_settings_survive_a_restart(qapp, tmp_path):
    f = tmp_path / "state.json"
    p, sm = _panel(qapp, tmp_path, f)
    _set_water_case(p)
    p._flux_per_mm2_cb.setChecked(True)
    p._use_meas_T_cb.setChecked(True)
    p._meas_T_spin.setValue(0.75)
    p._dose_limit_spin.setValue(300.0)
    p.save_state()
    saved = p._collect_dose_state()
    p.deleteLater()

    q, _ = _panel(qapp, tmp_path, f)
    assert q._collect_dose_state() == saved
    assert saved["flux_ph_s"] == 1e13 and saved["measured_transmission"] == 0.75
    assert not q._beam_w_spin.isEnabled() and q._meas_T_spin.isEnabled()
    q.deleteLater()


def test_panel_tolerates_a_damaged_dose_section(qapp, tmp_path):
    f = tmp_path / "state.json"
    sm = StateManager(f)
    sm.state["contrast"]["dose"] = {"flux_ph_s": "lots", "exposure_s": None}
    sm.save()
    from pyirena.gui.contrast_panel import _DOSE_DEFAULTS
    p, _ = _panel(qapp, tmp_path, f)
    st = p._collect_dose_state()
    assert st["flux_ph_s"] == _DOSE_DEFAULTS["flux_ph_s"]
    assert st["exposure_s"] == _DOSE_DEFAULTS["exposure_s"]
    p.deleteLater()


def test_panel_fluorescence_escape_checkbox(qapp, tmp_path):
    p, _ = _panel(qapp, tmp_path)
    _set_water_case(p)
    p._c1_refs["formula"].setText("ZrO2")
    p._c1_refs["density"].setValue(5.68)
    p._thick_spin.setValue(0.05)
    assert p._fluor_escape_cb.isChecked()
    p._on_calculate()
    on = p._dose
    assert on.fluorescence_escape_share > 0.2
    p._fluor_escape_cb.setChecked(False)
    p._on_calculate()
    assert p._dose.fluorescence_escape_share is None
    assert p._dose.dose_Gy > on.dose_Gy
    assert _row_value(p, "Fluorescence escape share", 3) == "not corrected"
    p.deleteLater()
