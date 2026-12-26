"""Modeling: per-population "neglect tails" (tail_precision), as in Igor.

The radius grid leaves ``tail_precision`` of the distribution out at each end
(Igor Modeling II "R dist neglect tails"). It was fixed at 0.01; it is now a
population setting next to ``n_bins``, saved in state and result files. The
default, and so every result made with it, is unchanged. Why it matters:
planning/TODO.md, "Modeling radius grid".
"""

import numpy as np
import pytest

import pyirena.core.distributions as D
from pyirena.core.modeling import (
    ModelingConfig,
    ModelingEngine,
    SizeDistPopulation,
    population_from_dict,
)

Q = np.logspace(-3, np.log10(0.3), 120)


def _pop(**kw):
    p = SizeDistPopulation()
    p.dist_params = {"min_size": 0.0, "mean_size": 60.0, "sdeviation": 0.4}
    p.use_number_dist = True
    for k, v in kw.items():
        setattr(p, k, v)
    return p


def _intensity(eng, pop):
    cfg = ModelingConfig(populations=[pop], background=0.0,
                         q_min=float(Q[0]), q_max=float(Q[-1]))
    return eng.total_intensity(cfg, Q, use_cache=True)[0]


def test_default_grid_is_unchanged():
    eng = ModelingEngine()
    rg, _ = eng._radius_grid_and_widths(_pop())
    np.testing.assert_array_equal(
        rg, D.generate_radius_grid("lognormal", _pop().dist_params, n_bins=200,
                                   tail_precision=0.01))


def test_setting_changes_grid_and_intensity_without_stale_caches():
    eng = ModelingEngine()
    I_default = _intensity(eng, _pop())
    I_fine = _intensity(eng, _pop(tail_precision=1e-4, n_bins=1000))
    # number distribution, width 0.4: the cut tail carries ~40 % at low Q
    assert I_fine[0] / I_default[0] > 1.3
    # back to the default on the same engine: the caches must not answer
    # with the fine grid
    np.testing.assert_allclose(_intensity(eng, _pop()), I_default, rtol=1e-12)


def test_value_is_clipped_to_its_range():
    eng = ModelingEngine()
    rg_low, _ = eng._radius_grid_and_widths(_pop(tail_precision=0.0))
    rg_min, _ = ModelingEngine()._radius_grid_and_widths(_pop(tail_precision=1e-8))
    np.testing.assert_array_equal(rg_low, rg_min)


def test_dicts_without_the_key_read_as_igor_default():
    d = _pop().to_dict()
    d.pop("tail_precision")
    assert population_from_dict(d).tail_precision == 0.01
    assert population_from_dict(_pop(tail_precision=1e-4).to_dict()).tail_precision == 1e-4


def test_result_file_round_trip_and_old_files(tmp_path):
    import h5py

    from pyirena.io.nxcansas_modeling import load_modeling_results, save_modeling_results

    pop = _pop(tail_precision=2e-4, n_bins=300)
    cfg = ModelingConfig(populations=[pop], background=0.01,
                         q_min=float(Q[0]), q_max=float(Q[-1]))
    I = ModelingEngine().total_intensity(cfg, Q, use_cache=False)[0]
    pop.fit_scale = False
    pop.dist_params_fit = {"min_size": False, "mean_size": False, "sdeviation": False}
    cfg.fit_background = False
    res = ModelingEngine().fit(cfg, Q, I, 0.02 * I)
    path = tmp_path / "m.h5"
    save_modeling_results(path, res)
    assert load_modeling_results(path)["populations"][0]["tail_precision"] == 2e-4

    with h5py.File(path, "a") as f:          # a file written before 1.5.0
        del f["entry/modeling_results/pop_01/tail_precision"]
    assert load_modeling_results(path)["populations"][0]["tail_precision"] == 0.01


def test_control_api_option():
    import pyirena.api.control as ctrl
    from pyirena.api.control.modeling import _require_population
    from pyirena.api.control.session import create_session, drop_session

    s = create_session("/tmp/synthetic_tail.h5", Q, 1.0 / Q, 0.05 / Q, label="t")
    try:
        ctrl.select_modeling_model(s.session_id)
        ctrl.add_population(s.session_id, "size_dist")
        assert ctrl.set_population_option(s.session_id, 0, "tail_precision", "1e-4")["ok"]
        assert _require_population(s.session_id, 0)[1].tail_precision == 1e-4
        bad = ctrl.set_population_option(s.session_id, 0, "tail_precision", "0.5")
        assert "error" in bad and bad["code"] == "BAD_VALUE"
    finally:
        drop_session(s.session_id)


def test_gui_field_round_trip(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    monkeypatch.setenv("PYIRENA_STATE_DIR", str(tmp_path))
    from pyirena.gui._qt import QApplication
    QApplication.instance() or QApplication([])
    from pyirena.gui.modeling_panel import ModelingPanel

    panel = ModelingPanel()
    tab = panel._pop_widgets[0]
    tab.tail_edit.setText("2e-4")
    tab._on_tail_edited()
    pop = tab._read_size_dist_population()
    assert pop.tail_precision == pytest.approx(2e-4)
    tab.tail_edit.setText("5")              # out of range → clipped
    tab._on_tail_edited()
    assert float(tab.tail_edit.text()) == pytest.approx(0.2)
    panel.close()
