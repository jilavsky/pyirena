"""Unified-only tools on another model, and a dispatcher that never raises
(2026 year-end review #48).

Before: ``get_residuals``, ``get_fit_quality``, ``save_fit``,
``fix_parameter`` and others raised ``AttributeError`` on a session holding a
Sizes, Simple Fits, Modeling, WAXS or Carbon model; ``get_chi_squared`` on a
Sizes session returned NaN (not valid JSON); and an exception inside a tool
escaped the dispatcher.
"""
from __future__ import annotations

import logging

import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.api import dispatch
from pyirena.api._json import is_strict_json

logging.disable(logging.CRITICAL)

Q = np.geomspace(0.002, 0.5, 150)
I0 = 50 * np.exp(-(Q * 40) ** 2 / 3) + 1e-6 * Q**-4 + 0.02
ERR = 0.03 * I0
I_DATA = I0 + np.random.default_rng(3).normal(0, ERR)


def _open():
    return ctrl.open_dataset_from_data(Q.tolist(), I_DATA.tolist(), ERR.tolist())["session_id"]


def _sizes(sid):
    ctrl.select_sizes_model(sid)
    ctrl.set_size_grid(sid, 10, 500, 40)
    return ctrl.run_sizes_fit(sid)


def _simple(sid):
    ctrl.select_simple_model(sid, "Guinier")
    ctrl.set_fit_q_range(sid, 0.002, 0.03)
    return ctrl.run_simple_fit(sid)


def _modeling(sid):
    ctrl.select_modeling_model(sid)
    ctrl.add_population(sid)
    return ctrl.run_modeling_fit(sid)


def _waxs(sid):
    ctrl.select_waxs_model(sid)
    ctrl.add_waxs_peak(sid, 0.1)
    return ctrl.run_waxs_fit(sid)


def _carbon(sid):
    ctrl.select_carbon_model(sid)
    return ctrl.run_carbon_fit(sid)


UNIFIED_ONLY = [
    ("get_unified_parameters", {}),
    ("get_unified_model_description", {}),
    ("set_unified_parameter", {"param_name": "Rg_1", "value": 10.0}),
    ("set_unified_parameter_bounds", {"param_name": "Rg_1", "lo": 1.0, "hi": 100.0}),
    ("fix_unified_parameter", {"param_name": "Rg_1"}),
    ("free_unified_parameter", {"param_name": "Rg_1"}),
    ("fix_all_unified_except", {"free_list": []}),
    ("reset_unified_parameters", {}),
    ("save_unified_fit", {"output_path": "/nonexistent/should_not_be_written.h5"}),
    ("export_unified_fit_report", {}),
    # pre-1.5.0 names, kept as aliases
    ("set_parameter_value", {"param_name": "Rg_1", "value": 10.0}),
    ("fix_all_except", {"free_list": []}),
]

#: Shared since 1.5.0: they dispatch on the session's model (api/control/common.py).
SHARED = [
    ("get_chi_squared", {}),
    ("get_residuals", {}),
    ("get_fit_quality", {}),
    ("export_fit_report", {}),
    ("export_fit_report", {"format": "markdown"}),
]

@pytest.fixture(scope="module", params=["sizes", "simple", "modeling", "waxs", "carbon"])
def fitted_other_model(request):
    sid = _open()
    {"sizes": _sizes, "simple": _simple, "modeling": _modeling,
     "waxs": _waxs, "carbon": _carbon}[request.param](sid)
    yield request.param, sid
    ctrl.close_session(sid)


@pytest.mark.parametrize("name,kwargs", UNIFIED_ONLY, ids=[n for n, _ in UNIFIED_ONLY])
def test_unified_only_tool_on_another_model_is_a_structured_error(
        fitted_other_model, name, kwargs):
    model, sid = fitted_other_model
    reply = getattr(ctrl, name)(sid, **kwargs)
    assert isinstance(reply, dict)
    assert reply.get("code") == "WRONG_MODEL", reply
    assert "Unified" in reply["error"]
    assert is_strict_json(reply)


def test_wrong_model_error_names_the_right_tools():
    sid = _open()
    try:
        _sizes(sid)
        reply = ctrl.fix_unified_parameter(sid, "Rg_1")
        assert reply["code"] == "WRONG_MODEL"
        assert "Size Distribution" in reply["error"]
        assert "get_sizes_results" in reply["suggestion"]
        assert "export_results" in reply["suggestion"]
    finally:
        ctrl.close_session(sid)


@pytest.mark.parametrize("name,kwargs", SHARED,
                         ids=[f"{n}-{k.get('format', '')}" for n, k in SHARED])
def test_shared_tool_works_on_every_model(fitted_other_model, name, kwargs):
    model, sid = fitted_other_model
    reply = getattr(ctrl, name)(sid, **kwargs)
    assert isinstance(reply, dict)
    assert "error" not in reply, (model, reply)
    assert is_strict_json(reply)
    if name == "get_residuals":
        assert reply["q"] and reply["residuals"]
    if name == "get_fit_quality":
        assert reply["n_valid"] > 0


def test_shared_chi_squared_matches_the_tool(fitted_other_model):
    model, sid = fitted_other_model
    chi = ctrl.get_chi_squared(sid)
    assert chi["model"] in ("sizes", "simple_fits", "modeling", "waxs_peakfit", "carbon_fit")
    assert chi["chi_squared"] is not None


def test_shared_run_fit_and_image_dispatch():
    sid = _open()
    try:
        ctrl.select_model(sid, "sizes")
        ctrl.set_size_grid(sid, 10, 500, 40)
        out = ctrl.run_fit(sid)
        assert "error" not in out and "volume_fraction" in out
        bad = ctrl.run_fit(sid, options={"not_an_option": 1})
        assert bad["code"] == "BAD_ARGUMENTS"
        assert "error" not in dispatch.call_tool("get_fit_image", {"session_id": sid})
    finally:
        ctrl.close_session(sid)


def test_legacy_names_still_dispatch():
    assert dispatch.describe_tool("set_parameter_value")["name"] == "set_unified_parameter"
    assert "set_parameter_value" not in {
        t["name"] for c in dispatch.list_categories()["categories"]
        for t in dispatch.list_tools(c["name"])["tools"]}


def test_unified_tools_still_work_on_a_unified_session():
    sid = _open()
    try:
        ctrl.select_model(sid, "unified_fit", 1)
        assert "error" not in ctrl.run_fit(sid)
        assert "error" not in ctrl.run_unified_fit(sid)
        chi = ctrl.get_chi_squared(sid)
        assert chi["chi_squared"] is not None and is_strict_json(chi)
        assert "residuals" in ctrl.get_residuals(sid)
        assert ctrl.fix_parameter(sid, "P_1")["ok"] is True
    finally:
        ctrl.close_session(sid)


# ---------------------------------------------------------------------------
# Dispatcher
# ---------------------------------------------------------------------------

def test_dispatcher_turns_an_exception_inside_a_tool_into_an_error(monkeypatch):
    def broken(session_id):
        raise RuntimeError("boom")

    monkeypatch.setattr(ctrl, "get_chi_squared", broken)
    reply = dispatch.call_tool("get_chi_squared", {"session_id": "x"})
    assert reply["code"] == "TOOL_EXCEPTION"
    assert "boom" in reply["error"] and "get_chi_squared" in reply["error"]


def test_type_error_inside_a_tool_is_not_reported_as_bad_arguments(monkeypatch):
    def broken(session_id):
        return None + 1          # TypeError raised by the tool, not the call

    monkeypatch.setattr(ctrl, "get_chi_squared", broken)
    reply = dispatch.call_tool("get_chi_squared", {"session_id": "x"})
    assert reply["code"] == "TOOL_EXCEPTION"


def test_wrong_keyword_is_still_bad_arguments():
    reply = dispatch.call_tool("get_chi_squared", {"session_id": "x", "nope": 1})
    assert reply["code"] == "BAD_ARGUMENTS"


def test_nan_number_argument_is_refused_by_the_dispatcher():
    sid = _open()
    try:
        ctrl.select_sizes_model(sid)
        before = ctrl.get_sizes_config(sid)
        reply = dispatch.call_tool("set_shape", {"session_id": sid, "contrast": float("nan")})
        assert reply["code"] == "BAD_ARGUMENTS"
        assert "contrast" in reply["error"]
        assert ctrl.get_sizes_config(sid) == before
    finally:
        ctrl.close_session(sid)
