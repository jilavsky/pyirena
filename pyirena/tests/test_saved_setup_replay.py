"""What a saved fit records is enough to replay it, whichever tool saved it.

Before: a control-API Unified save dropped the ``correlated`` flag from the
saved levels and always recorded ``no_limits=False``; batch Unified patched
fitted values into the incoming config in its own dialect; batch Modeling
embedded the *input* section, and the control API embedded nothing.
"""
from __future__ import annotations

import json

import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.api.control.session import get_session
from pyirena.io.nxcansas_unified import create_nxcansas_file, load_unified_fit_results
from pyirena.io.setup_config import read_setup_config

Q = np.geomspace(0.001, 0.3, 120)
I = 10 * np.exp(-(40 * Q) ** 2 / 3) + 3e-7 * Q ** -4 * (1 - np.exp(-(40 * Q) ** 2)) + 0.05
Q_MIN, Q_MAX = 0.002, 0.2


def _file(tmp_path, name="s.h5"):
    path = tmp_path / name
    create_nxcansas_file(path, Q, I, error=0.04 * I, sample_name="s")
    return path


def test_control_save_records_correlations_and_no_limits(tmp_path):
    sid = ctrl.open_dataset(str(_file(tmp_path)))["session_id"]
    assert "error" not in ctrl.select_model(sid, "unified_fit")
    assert "error" not in ctrl.add_unified_level(sid)
    assert "error" not in ctrl.set_level_option(sid, 1, "correlations", True)
    assert "error" not in ctrl.run_fit(sid, no_limits=True)
    out = tmp_path / "saved.h5"
    assert "error" not in ctrl.save_fit(sid, output_path=str(out))

    level = load_unified_fit_results(out)["levels"][0]
    assert bool(level["correlated"]) is True
    state = read_setup_config(out, "entry/unified_fit_results", expected_tool="unified_fit")
    assert state["no_limits"] is True
    assert state["levels"][0]["correlations"] is True
    model = get_session(sid).model
    assert state["levels"][0]["G"] == pytest.approx(model.levels[0].G)


def test_batch_embeds_the_fitted_model_canonically(tmp_path):
    from pyirena.batch.unified import fit_unified
    from pyirena.core.tool_config import build_setup
    from pyirena.core.unified import UnifiedFitModel

    start = UnifiedFitModel(num_levels=1)
    lv = start.levels[0]
    lv.G, lv.Rg, lv.B, lv.P = 300.0, 150.0, 1e-4, 3.5   # far from the answer
    section = start.to_dict()
    section["cursor_left"], section["cursor_right"] = Q_MIN, Q_MAX
    cfg = tmp_path / "cfg.json"
    cfg.write_text(json.dumps({"_pyirena_config": {"tool": "unified_fit"},
                               "unified_fit": section}), encoding="utf-8")
    src = _file(tmp_path)
    res = fit_unified(str(src), str(cfg), save_to_nexus=True)
    assert res and res["success"], res and res["message"]

    out = res["output_file"]
    state = read_setup_config(out, "entry/unified_fit_results", expected_tool="unified_fit")
    fitted = res["model"].levels[0]
    saved = state["levels"][0]
    assert not isinstance(saved["G"], dict)                   # core dialect
    assert saved["G"] == pytest.approx(fitted.G)
    assert saved["Rg"] == pytest.approx(fitted.Rg)
    assert saved["Rg"] != pytest.approx(150.0, rel=0.05)      # not the start
    assert state["cursor_left"] == Q_MIN and state["cursor_right"] == Q_MAX
    assert state["no_limits"] is False

    # Replaying the stored setup reproduces the stored model curve.
    replay = build_setup({"_pyirena_config": {"tool": "unified_fit"},
                          "unified_fit": state}, "unified_fit").model
    stored = load_unified_fit_results(out)
    np.testing.assert_allclose(replay.calculate_intensity(stored["Q"]),
                               stored["intensity_model"], rtol=1e-8)


def test_control_api_and_batch_level_fields_agree(tmp_path):
    """One mapping writes the saved level fields for both interfaces."""
    from pyirena.core.unified import UnifiedLevel
    from pyirena.io.nxcansas_unified import unified_level_result_fields

    lv = UnifiedLevel()
    lv.G, lv.Rg, lv.B, lv.P = 10.0, 40.0, 1e-6, 4.0
    fields = unified_level_result_fields(lv)
    assert {"G", "Rg", "B", "P", "RgCutoff", "ETA", "PACK", "correlated"} <= set(fields)
    assert "RgCO" not in fields


def test_modeling_saves_embed_the_fitted_config(tmp_path):
    sid = ctrl.open_dataset(str(_file(tmp_path)))["session_id"]
    assert "error" not in ctrl.select_modeling_model(sid)
    assert "error" not in ctrl.add_population(sid, "size_dist", label="pores")
    assert "error" not in ctrl.run_modeling_fit(sid)
    out = tmp_path / "mod.h5"
    assert "error" not in ctrl.save_modeling_fit(sid, output_path=str(out))
    state = read_setup_config(out, "entry/modeling_results", expected_tool="modeling")
    assert state is not None
    fitted = get_session(sid).last_fit_result.config.populations[0]
    assert state["populations"][0]["scale"] == pytest.approx(fitted.scale)


def test_modeling_panel_reads_flat_core_populations(tmp_path):
    try:
        import pyirena.gui.modeling_panel as mp
        from pyirena.gui._qt import QApplication
    except ImportError:
        pytest.skip("Qt not available")
    from pyirena.core.modeling import UnifiedLevelPopulation

    _app = QApplication.instance() or QApplication([])
    panel = mp.ModelingPanel()
    pop = UnifiedLevelPopulation()
    pop.G, pop.Rg = 123.0, 456.0
    d = pop.to_dict()
    d.update({"pop_type": "unified_level", "enabled": True})
    panel._pop_widgets[0].from_full_dict(d)
    back = panel._pop_widgets[0].to_full_dict()
    assert back["uf"]["G"] == pytest.approx(123.0)
    assert back["uf"]["Rg"] == pytest.approx(456.0)
    panel.close()
