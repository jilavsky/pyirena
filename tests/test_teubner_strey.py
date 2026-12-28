"""Simple Fits Teubner-Strey fitted as I0, CorrLength and RepeatDist (1.5.0).

The coefficient form Prefactor/(A + C1·Q² + C2·Q⁴) has one free direction
(scaling all four leaves I(Q) unchanged); only I(0) = Prefactor/A, ξ and d are
determined. The model now fits those three directly; pre-1.5.0 state, configs
and result files are converted when read.
"""

import h5py
import numpy as np
import pytest

from pyirena.core import simple_fits as S
from pyirena.core.tool_config import simple_model_from_config

Q = np.logspace(-2.3, -0.7, 200)
OLD = {"Prefactor": 1.0, "A": 0.1, "C1": -30.0, "C2": 5000.0}   # old defaults


def _old_xi_d(A, C1, C2):
    """The pre-1.5.0 derived-quantity formulas (Teubner & Strey 1987)."""
    xi = 1.0 / np.sqrt(0.5 * np.sqrt(A / C2) + C1 / (4.0 * C2))
    d = 2.0 * np.pi / np.sqrt(0.5 * np.sqrt(A / C2) - C1 / (4.0 * C2))
    return xi, d


def test_same_curve_as_coefficient_form_for_any_scale():
    rng = np.random.default_rng(0)
    for _ in range(200):
        xi, d, I0 = 10 ** rng.uniform(0.5, 3), 10 ** rng.uniform(1, 3.5), 10 ** rng.uniform(-2, 4)
        C1, C2 = S.teubner_strey_coefficients(xi, d)
        k = 10 ** rng.uniform(-3, 3)
        np.testing.assert_allclose(S.teubner_strey_physical(Q, I0, xi, d),
                                   S.teubner_strey(Q, I0 * k, k, C1 * k, C2 * k), rtol=1e-10)
        np.testing.assert_allclose(_old_xi_d(k, C1 * k, C2 * k), (xi, d), rtol=1e-10)


def test_conversion_from_coefficients():
    got = S.teubner_strey_physical_from_coefficients(**OLD)
    xi, d = _old_xi_d(OLD["A"], OLD["C1"], OLD["C2"])
    assert got == pytest.approx({"I0": 10.0, "CorrLength": xi, "RepeatDist": d})
    # 4·A·C2 ≤ C1²: no real ξ or d
    assert S.teubner_strey_physical_from_coefficients(1.0, 0.1, -300.0, 5000.0) is None


def test_amphiphilicity_factor_always_inside_minus1_plus1():
    for xi, d in ((1.0, 1e4), (37.0, 100.0), (1e4, 1.0)):
        fa = S.teubner_strey_derived(xi, d)["AmphiphilicityFactor"]
        assert -1.0 < fa < 1.0
    # peak (f_a < 0) exactly when k·ξ > 1
    assert S.teubner_strey_derived(37.0, 100.0)["AmphiphilicityFactor"] < 0
    assert S.teubner_strey_derived(10.0, 100.0)["AmphiphilicityFactor"] > 0


def test_fit_is_unique_and_gives_meaningful_uncertainties():
    m = S.SimpleFitModel()
    m.set_model("Teubner-Strey")
    I = m.compute(Q)
    dI = 0.02 * I
    I_noisy = I + dI * np.random.default_rng(1).standard_normal(I.size)
    results = []
    for start in (0.5, 2.0):
        f = S.SimpleFitModel()
        f.set_model("Teubner-Strey")
        f.params = {k: v * start for k, v in f.params.items()}
        results.append(f.fit(Q, I_noisy, dI))
    a, b = results
    for k in ("I0", "CorrLength", "RepeatDist"):
        assert a["params"][k] == pytest.approx(b["params"][k], rel=1e-6)
        # σ of the order of the scatter, not the artefact of a free direction
        assert 1e-4 < a["params_std"][k] / a["params"][k] < 0.05
        assert a["params"][k] == pytest.approx(m.params[k], abs=4 * a["params_std"][k])
    assert set(a["derived"]) == {"AmphiphilicityFactor", "C1_norm", "C2_norm"}


def test_from_dict_converts_old_parameters():
    m = S.SimpleFitModel.from_dict(
        {"model": "Treubner-Strey", "params": dict(OLD), "limits": {"A": [0, 1]}})
    assert set(m.params) == {"I0", "CorrLength", "RepeatDist"}
    assert "A" not in m.limits
    np.testing.assert_allclose(m.compute(Q), S.teubner_strey(Q, **OLD), rtol=1e-10)


def test_config_reader_converts_and_drops_old_held_flags():
    model, fixed = simple_model_from_config({
        "model": "Teubner-Strey", "params": dict(OLD),
        "param_limits": {"C1": [-100, 0]},
        "param_fixed": {"Prefactor": True, "A": False},
    })
    assert set(model.params) == {"I0", "CorrLength", "RepeatDist"}
    assert fixed == {}
    np.testing.assert_allclose(model.compute(Q), S.teubner_strey(Q, **OLD), rtol=1e-10)


def test_other_models_with_a_prefactor_are_untouched():
    p = {"Prefactor": 2.0, "Eta": 0.1, "CorrLength": 50.0}
    assert not S.upgrade_legacy_params("Debye-Bueche", p)
    assert p == {"Prefactor": 2.0, "Eta": 0.1, "CorrLength": 50.0}


def _write_old_file(path, params, std, derived, model="Teubner-Strey"):
    with h5py.File(path, "w") as f:
        g = f.create_group("entry/simple_fit_results")
        g.attrs["model"] = model
        g.attrs["success"] = True
        for name, sub in (("params", params), ("params_std", std), ("derived", derived)):
            grp = g.create_group(name)
            for k, v in sub.items():
                grp.create_dataset(k, data=v)


def test_old_result_file_reads_with_todays_parameters(tmp_path):
    from pyirena.io.nxcansas_simple_fits import load_simple_fit_results

    xi, d = _old_xi_d(OLD["A"], OLD["C1"], OLD["C2"])
    path = tmp_path / "old.h5"
    _write_old_file(path, {**OLD, "BG_flat": 0.2},
                    {"A": 3e-4, "C1": 0.1, "BG_flat": 0.01},
                    {"CorrLength": xi, "RepeatDist": d}, model="Treubner-Strey")
    r = load_simple_fit_results(path)
    assert r["params"] == pytest.approx(
        {"I0": 10.0, "CorrLength": xi, "RepeatDist": d, "BG_flat": 0.2})
    assert r["params_std"] == {"BG_flat": 0.01}
    assert set(r["derived"]) == {"AmphiphilicityFactor", "C1_norm", "C2_norm"}
    assert r["legacy_params"]["A"] == 0.1


def test_old_result_file_without_ts_structure_is_left_as_stored(tmp_path):
    from pyirena.io.nxcansas_simple_fits import load_simple_fit_results

    bad = {"Prefactor": 1.0, "A": 0.1, "C1": -300.0, "C2": 5000.0}
    path = tmp_path / "bad.h5"
    _write_old_file(path, bad, {}, {"CorrLength": 1.0})
    r = load_simple_fit_results(path)
    assert r["params"] == bad and "legacy_params" not in r


def test_new_result_round_trip(tmp_path):
    from pyirena.io.nxcansas_simple_fits import (
        load_simple_fit_results,
        save_simple_fit_results,
    )

    m = S.SimpleFitModel()
    m.set_model("Teubner-Strey")
    I = m.compute(Q)
    res = m.fit(Q, I, 0.02 * I)
    path = tmp_path / "new.h5"
    h5py.File(path, "w").close()
    save_simple_fit_results(path, res, model_obj=m)
    r = load_simple_fit_results(path)
    assert r["params"] == pytest.approx(res["params"])
    assert set(r["params_std"]) >= {"I0", "CorrLength", "RepeatDist"}
    assert "legacy_params" not in r


def test_gui_restores_old_saved_state(tmp_path, monkeypatch):
    """A pre-1.5.0 state.json with Teubner-Strey coefficients restores the
    same curve in today's parameters, without stale A/C1/C2 rows or flags."""
    pytest.importorskip("PySide6")
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    monkeypatch.setenv("PYIRENA_STATE_DIR", str(tmp_path))
    from pyirena.gui._qt import QApplication
    QApplication.instance() or QApplication([])
    from pyirena.gui.simple_fits_panel import SimpleFitsPanel

    panel = SimpleFitsPanel()
    panel.state_manager.update("simple_fits", {
        "model": "Teubner-Strey", "params": dict(OLD),
        "param_limits": {"A": [0.0, 1.0]}, "param_fixed": {"Prefactor": True}})
    panel.load_state()
    assert panel.model.model == "Teubner-Strey"
    assert set(panel.model.params) == {"I0", "CorrLength", "RepeatDist"}
    assert "Prefactor" not in panel._saved_param_fixed
    np.testing.assert_allclose(panel.model.compute(Q), S.teubner_strey(Q, **OLD), rtol=1e-10)
    panel.close()
