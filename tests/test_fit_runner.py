"""Shared fit runners and data rule (issue #38, planning/fit-runner/README.md)."""
import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.core.fit_data import prepare_fit_arrays, q_range_mask
from pyirena.core.tool_config import apply_sizes_prefits, sizes_model_from_config

Q = np.logspace(-3, -0.5, 120)


def _curve():
    from pyirena.core.unified import UnifiedFitModel
    m = UnifiedFitModel(1)
    lv = m.levels[0]
    lv.G, lv.Rg, lv.P, lv.B = 1000.0, 50.0, 4.0, 1e-3
    m.background = 0.01
    I = m.calculate_intensity(Q) * (1 + 0.02 * np.random.default_rng(2).standard_normal(Q.size))
    return I, 0.02 * I


# ── data rule ────────────────────────────────────────────────────────────────

def test_prepare_keeps_negative_I_and_repairs_sigma():
    q = np.array([0.0, 0.01, 0.02, 0.03, 0.04, np.nan])
    I = np.array([1.0, -2.0, 3.0, 0.0, 5.0, 1.0])
    e = np.array([0.1, 0.1, 0.0, 0.0, np.inf, 0.1])
    p = prepare_fit_arrays(q, I, e, error_fraction=0.1)
    assert list(p.q) == [0.01, 0.02, 0.04]           # Q<=0, NaN Q, I=0&σ=0 dropped
    assert list(p.intensity) == [-2.0, 3.0, 5.0]     # negative I kept (D3)
    assert np.allclose(p.error, [0.1, 0.3, 0.5])     # σ<=0 / inf repaired (D2)
    assert p.n_sigma_repaired == 2 and p.n_dropped == 3
    # No σ at all: estimated from the data (1.5.0); too few points here, so
    # the fallback fraction, recorded as such.
    none = prepare_fit_arrays(q, I, None, error_fraction=0.1)
    assert none.error is not None and none.uncertainty["source"] == "fraction"


def test_q_range_mask_inclusive_and_open():
    q = np.array([1.0, 2.0, 3.0])
    assert list(q_range_mask(q, 2.0, None)) == [False, True, True]
    assert list(q_range_mask(q, None, 2.0)) == [True, True, False]


# ── Sizes ────────────────────────────────────────────────────────────────────

def test_sizes_config_reads_mc_settings_and_mcsas_alias():
    s = sizes_model_from_config({"method": "mcsas", "mcsas_convergence": 2.5,
                                 "montecarlo_max_iter": 1234})
    assert s.method == "montecarlo"
    assert s.montecarlo_convergence == 2.5 and s.montecarlo_max_iter == 1234
    assert s.maxent_max_iter == 1000 and s.tnnls_max_iter == 1000
    assert s.montecarlo_n_repetitions == 1


def test_sizes_power_law_prefit_falls_back_to_cursor_range(monkeypatch):
    s = sizes_model_from_config({})
    seen = {}
    monkeypatch.setattr(type(s), "fit_power_law",
                        lambda self, q, I, lo, hi, **k: seen.update(lo=lo, hi=hi) or {})
    apply_sizes_prefits(s, {"fit_power_law_P": True}, Q, Q, fit_q_min=0.01, fit_q_max=0.1)
    assert (seen["lo"], seen["hi"]) == (0.01, 0.1)
    apply_sizes_prefits(s, {"fit_power_law_P": True}, Q, Q)
    assert (seen["lo"], seen["hi"]) == (Q.min(), Q.max())


def test_control_sizes_session_smears_and_uses_one_repetition():
    I, e = _curve()
    sid = ctrl.open_dataset_from_data(q=Q.tolist(), intensity=I.tolist(), error=e.tolist(),
                                      is_slit_smeared=True, slit_length=0.02)["session_id"]
    try:
        ctrl.select_sizes_model(sid)
        from pyirena.api.control.session import get_session
        m = get_session(sid).model
        assert m.use_slit_smearing and m.slit_length == pytest.approx(0.02)
        assert m.montecarlo_n_repetitions == 1
    finally:
        ctrl.close_session(sid)


def test_control_sizes_fit_reports_repaired_sigma():
    I, e = _curve()
    e = e.copy()
    e[40] = 0.0
    sid = ctrl.open_dataset_from_data(q=Q.tolist(), intensity=I.tolist(),
                                      error=e.tolist())["session_id"]
    try:
        ctrl.select_sizes_model(sid)
        r = ctrl.run_sizes_fit(sid)
        assert r["success"]
    finally:
        ctrl.close_session(sid)


# ── Simple Fits ──────────────────────────────────────────────────────────────

def test_run_simple_repairs_sigma_and_passes_options(monkeypatch):
    from pyirena.core.fit_runner import run_simple
    from pyirena.core.simple_fits import SimpleFitModel
    I, e = _curve()
    e = e.copy()
    e[5] = 0.0
    seen = {}
    real = SimpleFitModel.fit

    def spy(self, q, I_, err, **k):
        seen.update(n=len(q), err5=err[5], **k)
        return real(self, q, I_, err, **k)

    monkeypatch.setattr(SimpleFitModel, "fit", spy)
    run = run_simple(SimpleFitModel(), Q, I, e, q_max=0.02, no_limits=True,
                     fixed_params={"I0": 1000.0}, error_fraction=0.1)
    assert seen["no_limits"] is True and seen["fixed_params"] == {"I0": 1000.0}
    assert seen["err5"] == pytest.approx(0.1 * abs(I[5]))     # repaired, not dropped
    assert seen["n"] == int(np.sum(Q <= 0.02))
    assert any("generated-uncertainty" in n for n in run.notes)


def test_batch_simple_from_config_honours_no_limits(tmp_path, monkeypatch):
    import json
    from pathlib import Path

    import pyirena.batch as batch
    import pyirena.core.fit_runner as fr

    src = Path(__file__).resolve().parents[1] / "testData" / "Scripting"
    if not (src / "SimpleFits_Porod.json").exists():
        pytest.skip("fixtures not present")
    cfg = json.loads((src / "SimpleFits_Porod.json").read_text(encoding="utf-8"))
    cfg["simple_fits"]["no_limits"] = True
    cfg_path = tmp_path / "c.json"
    cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
    seen = {}
    real = fr.run_simple

    def spy(*a, **k):
        seen["no_limits"] = k.get("no_limits")
        return real(*a, **k)

    monkeypatch.setattr(fr, "run_simple", spy)
    batch.fit_simple_from_config(str(src / "SimpleFits_Porod.h5"), str(cfg_path),
                                 save_to_nexus=False)
    assert seen["no_limits"] is True


# ── Modeling ─────────────────────────────────────────────────────────────────

def test_modeling_builder_keeps_batch_enabled_quirk():
    from pyirena.core.tool_config import modeling_model_from_config
    cfg = modeling_model_from_config({"populations": [
        {"pop_type": "size_dist"},                       # no 'enabled' → disabled
        {"pop_type": "size_dist", "enabled": True},
    ]})
    assert [p.enabled for p in cfg.populations] == [False, True]


def test_run_modeling_fills_missing_q_range_from_data():
    from pyirena.core.fit_runner import run_modeling
    from pyirena.core.modeling import ModelingConfig, population_from_dict
    I, e = _curve()
    cfg = ModelingConfig.from_dict({})
    cfg.populations = [population_from_dict({"pop_type": "size_dist", "enabled": True})]
    run = run_modeling(cfg, Q, I, e)
    assert cfg.q_min == pytest.approx(Q.min()) and cfg.q_max == pytest.approx(Q.max())
    assert len(run.data.q) == len(Q)


def test_run_modeling_mc_without_sigma_uses_the_fit_sigma():
    """No uncertainties: σ comes from prepare_fit_arrays (estimated, or the
    fallback fraction for a noise-free curve) and MC says which (1.5.0;
    until then MC was refused)."""
    from pyirena.core.fit_runner import run_modeling
    from pyirena.core.modeling import ModelingConfig, population_from_dict
    I, _ = _curve()
    cfg = ModelingConfig.from_dict({})
    cfg.populations = [population_from_dict({"pop_type": "size_dist", "enabled": True})]
    run = run_modeling(cfg, Q, I, None, n_mc_runs=2, seed=1)
    assert run.data.uncertainty is not None
    assert run.mc["sigma_source"] in ("estimated", "generated")


def test_run_modeling_mc_reports_accepted_refits():
    from pyirena.core.fit_runner import run_modeling
    from pyirena.core.modeling import ModelingConfig, population_from_dict
    I, e = _curve()
    cfg = ModelingConfig.from_dict({})
    cfg.populations = [population_from_dict({"pop_type": "size_dist", "enabled": True})]
    run = run_modeling(cfg, Q, I, e, n_mc_runs=4, seed=1)
    assert run.mc["n_runs"] == 4 and run.mc["n_done"] == 4
    assert 0 <= run.mc["n_ok"] <= 4
    assert run.mc["available"] == (run.mc["n_ok"] >= 2)


def test_modeling_result_states_its_outcome():
    from pyirena.core.fit_runner import run_modeling
    from pyirena.core.modeling import ModelingConfig, population_from_dict
    I, e = _curve()
    cfg = ModelingConfig.from_dict({})
    cfg.populations = [population_from_dict({"pop_type": "size_dist", "enabled": True})]
    run = run_modeling(cfg, Q, I, e)
    assert run.result.success is True and run.success is True
    assert isinstance(run.result.converged, bool)
    assert isinstance(run.result.message, str) and run.result.message


# ── WAXS ─────────────────────────────────────────────────────────────────────

def _waxs_data():
    q = np.linspace(0.5, 5.0, 300)
    I = 10.0 + 2.0 / q + 50.0 * np.exp(-((q - 1.8) ** 2) / (2 * 0.12 ** 2))
    return q, I


def _waxs_model(peaks_q0=(1.8,)):
    from pyirena.core.waxs_peakfit import WAXSPeakFitModel, default_peak_params
    peaks = [default_peak_params("Gauss", q0, 40.0, 0.3) for q0 in peaks_q0]
    return WAXSPeakFitModel.from_dict({"bg_shape": "Linear", "peaks": peaks})


def test_run_waxs_without_uncertainties_and_prunes_out_of_range_peaks():
    from pyirena.core.fit_runner import run_waxs
    q, I = _waxs_data()
    model = _waxs_model((1.8, 4.5))
    run = run_waxs(model, q, I, None, q_min=1.0, q_max=3.0)
    assert run.success
    assert len(model.peaks) == 1
    assert any("outside the fitted range" in n for n in run.notes)


def test_run_waxs_respects_models_no_limits_by_default(monkeypatch):
    from pyirena.core.fit_runner import run_waxs
    from pyirena.core.waxs_peakfit import WAXSPeakFitModel
    q, I = _waxs_data()
    model = _waxs_model()
    model.no_limits = True
    seen = []
    real = WAXSPeakFitModel.fit
    monkeypatch.setattr(WAXSPeakFitModel, "fit",
                        lambda self, *a, **k: seen.append(self.no_limits) or real(self, *a, **k))
    run_waxs(model, q, I, None)
    run_waxs(model, q, I, None, no_limits=False)
    assert seen == [True, False] and model.no_limits is True


# ── Carbon ───────────────────────────────────────────────────────────────────

def test_carbon_one_sided_range_from_model_dict_is_kept():
    from pyirena.core.carbon_fit import CarbonFitModel
    from pyirena.core.tool_config import build_setup
    d = CarbonFitModel().to_dict()
    d["q_min"], d["q_max"] = 0.01, 0.0                 # 0 = open upper end
    setup = build_setup({"carbon_fit": d})
    assert setup.fit_q_min == 0.01 and setup.fit_q_max is None


def test_run_carbon_restores_mc_runs_and_keeps_model_weighting(monkeypatch):
    from pyirena.core.carbon_fit import CarbonFitModel
    from pyirena.core.fit_runner import run_carbon
    m = CarbonFitModel()
    m.weighting, m.n_mc_runs = "relative", 7
    seen = {}
    monkeypatch.setattr(CarbonFitModel, "fit",
                        lambda self, *a, **k: seen.update(w=self.weighting, n=self.n_mc_runs,
                                                          nl=k.get("no_limits")) or None)
    q = np.logspace(-3, 0.6, 50)
    run_carbon(m, q, q ** -2, None, n_mc_runs=3, no_limits=True)
    assert seen == {"w": "relative", "n": 3, "nl": True}
    assert m.n_mc_runs == 7                            # restored, as the GUI does


@pytest.mark.parametrize("tool", ["unified_fit", "sizes", "simple_fits", "modeling",
                                  "waxs_peakfit", "carbon_fit"])
def test_wrapper_without_the_tools_section_is_refused(tool):
    """A config file for another tool must not be fitted as all defaults."""
    from pyirena.core.tool_config import ConfigError, unwrap_config
    with pytest.raises(ConfigError):
        unwrap_config({"_pyirena_config": {"tool": "x"}, "other": {}}, tool)


# ── Q order and duplicate Q (year-end review 2026) ───────────────────────────

def test_prepare_sorts_q_and_carries_an_index():
    q = np.array([0.03, 0.01, 0.02])
    I = np.array([3.0, 1.0, 2.0])
    e = np.array([0.3, 0.1, 0.2])
    fa = prepare_fit_arrays(q, I, e)
    assert np.array_equal(fa.q, [0.01, 0.02, 0.03])
    assert np.array_equal(fa.intensity, [1.0, 2.0, 3.0])
    assert np.array_equal(fa.error, [0.1, 0.2, 0.3])
    assert np.array_equal(fa.index, [1, 2, 0])          # carries dq etc.
    assert fa.was_reordered
    assert any('sorted' in n for n in fa.notes())


def test_prepare_merges_equal_q_with_inverse_variance_weights():
    q = np.array([0.01, 0.02, 0.02, 0.03])
    I = np.array([1.0, 2.0, 4.0, 3.0])
    e = np.array([0.1, 1.0, 2.0, 0.3])
    fa = prepare_fit_arrays(q, I, e)
    assert np.array_equal(fa.q, [0.01, 0.02, 0.03])
    w = np.array([1.0, 0.25])
    assert fa.intensity[1] == pytest.approx(np.sum(w * [2.0, 4.0]) / w.sum())
    assert fa.error[1] == pytest.approx(1 / np.sqrt(w.sum()))
    assert fa.n_duplicates_merged == 1
    assert np.array_equal(fa.index, [0, 1, 3])
    # Without σ: σ is supplied first (the fallback fraction for 4 points), so
    # the merge is weighted by it too.
    fa = prepare_fit_arrays(q, I, None, error_fraction=0.1)
    w = 1 / (0.1 * np.array([2.0, 4.0])) ** 2
    assert fa.intensity[1] == pytest.approx(np.sum(w * [2.0, 4.0]) / w.sum())


def test_prepare_leaves_sorted_unique_data_unchanged():
    q = np.geomspace(1e-3, 0.3, 50)
    I = q ** -3
    fa = prepare_fit_arrays(q, I, 0.02 * I)
    assert np.array_equal(fa.q, q) and np.array_equal(fa.intensity, I)
    assert not fa.was_reordered and fa.n_duplicates_merged == 0
    assert fa.notes() == []


@pytest.mark.parametrize("layout", ["descending", "duplicated"])
def test_smeared_fits_accept_unsorted_or_duplicated_q(layout):
    """Slit smearing needs a strictly increasing grid; the shared point rule
    sorts and merges first, so no tool raises from inside its fit."""
    from pyirena.core.fit_runner import run_sizes, run_unified
    from pyirena.core.simple_fits import SimpleFitModel
    from pyirena.core.sizes import SizesDistribution
    from pyirena.core.unified import UnifiedFitModel

    q = np.geomspace(1e-3, 0.3, 120)
    u = UnifiedFitModel(1)
    u.levels[0].Rg, u.levels[0].G, u.levels[0].B = 50.0, 100.0, 1e-3
    u.use_slit_smearing, u.slit_length = True, 0.02
    I = u.calculate_intensity_smeared(q) + 0.01
    if layout == "descending":
        q, I = q[::-1], I[::-1]
    else:
        q, I = np.concatenate([q, q[60:63]]), np.concatenate([I, I[60:63]])
    e = 0.02 * I

    assert run_unified(u, q, I, e).success
    s = SizesDistribution()
    s.use_slit_smearing, s.slit_length = True, 0.02
    assert run_sizes(s, q, I, e).success
    m = SimpleFitModel()
    m.set_model('Guinier')
    m.use_slit_smearing, m.slit_length = True, 0.02
    r = m.fit(q, I, e)
    assert r['success'] and np.all(np.isfinite(r['I_model']))
    assert r['I_model'].shape == q.shape                 # caller's order


def test_simple_fit_repairs_zero_sigma_in_direct_use():
    """One σ = 0 point used to be floored at 1e-30 and dominate the fit
    (Guinier Rg 59 → 15 Å with success reported)."""
    from pyirena.core.simple_fits import SimpleFitModel
    rng = np.random.default_rng(4)
    q = np.geomspace(2e-3, 0.02, 60)
    I = 100 * np.exp(-(q * 60) ** 2 / 3)
    e = 0.01 * I
    I = I + e * rng.standard_normal(q.size)
    m = SimpleFitModel()
    m.set_model('Guinier')
    ref = m.fit(q, I, e)['params']['Rg']
    e2 = e.copy()
    e2[45] = 0.0
    I2 = I.copy()
    I2[45] *= 1.3
    m = SimpleFitModel()
    m.set_model('Guinier')
    r = m.fit(q, I2, e2)
    assert r['success']
    assert abs(r['params']['Rg'] - ref) / ref < 0.03


def test_simple_fit_estimates_missing_sigma_in_direct_use():
    """No σ on a direct call: estimated (shared rule), as on every other path.
    It used to mean |I| × 5 % relative weights."""
    from pyirena.core.simple_fits import SimpleFitModel
    rng = np.random.default_rng(5)
    q = np.geomspace(2e-3, 0.02, 80)
    I = 100 * np.exp(-(q * 60) ** 2 / 3)
    e = 0.01 * I
    I = I + e * rng.standard_normal(q.size)
    m = SimpleFitModel()
    m.set_model('Guinier')
    ref = m.fit(q, I, e)
    m = SimpleFitModel()
    m.set_model('Guinier')
    r = m.fit(q, I, None)
    assert r['success']
    assert abs(r['params']['Rg'] - ref['params']['Rg']) / ref['params']['Rg'] < 0.02
    assert 0.5 < r['reduced_chi2'] < 2.0
    assert np.all(np.isfinite(r['residuals']))


def test_prepare_fit_arrays_is_a_noop_on_prepared_arrays():
    """Simple Fits, WAXS and Carbon apply prepare_fit_arrays inside fit();
    the GUI, batch and API have already applied it (with the user's
    fraction), so a second pass must change nothing — that is what keeps
    their numbers unchanged (TODO cleanup 26-12-2026)."""
    from pyirena.core.fit_data import prepare_fit_arrays
    rng = np.random.default_rng(6)
    q = np.concatenate([np.geomspace(1e-3, 0.5, 200)[::-1], [0.01, -1.0, np.nan]])
    I = 1e3 * q ** -2 * (1 + 0.02 * rng.standard_normal(q.size)) - 0.5
    I[5] = 0.0
    e = 0.02 * np.abs(I)
    e[[3, 5, 7]] = [0.0, 0.0, np.nan]
    for err in (e, None):
        d = prepare_fit_arrays(q, I, err, error_fraction=0.03)
        assert d.n_sigma_repaired or err is None
        again = prepare_fit_arrays(d.q, d.intensity, d.error, error_fraction=0.05)
        np.testing.assert_array_equal(again.q, d.q)
        np.testing.assert_array_equal(again.intensity, d.intensity)
        np.testing.assert_array_equal(again.error, d.error)
        assert again.mask.all() and again.notes() == []


# ── Success vs convergence (review finding 12) ──────────────────────────────

def test_sizes_reports_not_converged_when_stopped_early():
    """MaxEnt stopped after a few iterations must not say it converged."""
    from pyirena.core.form_factors import build_g_matrix
    from pyirena.core.sizes import SizesDistribution

    q = np.geomspace(0.005, 0.3, 120)
    rg = np.geomspace(10, 300, 40)
    f = np.exp(-np.log(rg / 60) ** 2 / (2 * 0.3 ** 2))
    I = build_g_matrix(q, rg, "sphere", 1.0) @ (0.01 * f / f.sum())
    for max_iter, expect in ((3, False), (1000, True)):
        s = SizesDistribution()
        s.method, s.r_min, s.r_max, s.n_bins, s.contrast = "maxent", 10, 300, 40, 1.0
        s.maxent_max_iter = max_iter
        r = s.fit(q, I, 0.02 * I)
        assert r["success"] is True
        assert r["converged"] is expect
        assert ("converged" in r["message"]) is expect


def test_unified_result_carries_optimizer_verdict():
    from pyirena.core.unified import UnifiedFitModel

    q = np.geomspace(0.001, 0.3, 100)
    I = 10 * np.exp(-(40 * q) ** 2 / 3) + 0.1
    m = UnifiedFitModel(num_levels=1)
    m.levels[0].G, m.levels[0].Rg = 5.0, 30.0
    r = m.fit(q, I, 0.03 * I, max_iterations=2)
    assert r["success"] is True            # finite: accepted
    assert r["converged"] is False         # but the budget ran out


# ── One σ rule in the Modeling panel and SAXS Morph too (26-12-2026) ─────────

def test_saxs_morph_drops_points_without_a_usable_sigma():
    import numpy as np
    import pytest

    from pyirena.core.saxs_morph import repair_sigma

    I = np.array([1.0, 0.0, 2.0, 3.0])
    dI = np.array([0.1, -1.0, 0.0, np.nan])
    s = repair_sigma(I, dI, 0.05)
    assert s[0] == 0.1 and np.isnan(s[1])          # I = 0, no valid σ: left out
    assert s[2] == pytest.approx(0.1) and s[3] == pytest.approx(0.15)   # |I| × fraction


def test_modeling_panel_fits_the_shared_arrays(monkeypatch, tmp_path):
    import numpy as np
    import pytest

    pytest.importorskip("PySide6")
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from pyirena.gui._qt import QApplication

    QApplication.instance() or QApplication([])
    from pyirena.core.fit_data import prepare_fit_arrays
    from pyirena.gui.modeling_panel import ModelingPanel

    q = np.geomspace(1e-3, 0.3, 60)
    I = 1e-3 * q ** -3 + 0.05
    dI = 0.03 * I
    I[10], dI[10] = 0.0, -1.0                      # unusable point
    panel = ModelingPanel()
    try:
        panel.set_data(q, I, dI, "x", filepath="")
        assert np.isnan(panel._data_dI[10])         # no residual shown there
        fq, fI, fdI = panel._fit_arrays()
        ref = prepare_fit_arrays(q, I, panel._data_dI, 0.05)
        np.testing.assert_array_equal(fq, ref.q)
        assert len(fq) == len(q) - 1 and np.all(fdI > 0)
    finally:
        panel.close()
