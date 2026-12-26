"""
Every fitting panel can be driven by the Series drawer — source-level guard.

The Series drawer (``pyirena/gui/series/``, design in
``planning/series-walker/README.md``) reaches a panel only through
:class:`SeriesHostMixin`. A panel that drops the mixin, renames its Fit or
Store method, or stops returning success from Store would leave the drawer
silently doing nothing, or recording a failed store as done. Source text only:
no Qt, no display, so this runs in every CI job. The behaviour is tested in
``test_series_panels.py`` (offscreen) and ``test_series_controller.py``.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

import pyirena

GUI = Path(pyirena.__file__).parent / "gui"

#: (file, panel class). Adding a fitting tool? Add its panel here.
PANELS = [
    ("unified_fit.py", "UnifiedFitPanel"),
    ("sizes_panel.py", "SizesFitPanel"),
    ("modeling_panel.py", "ModelingPanel"),
    ("simple_fits_panel.py", "SimpleFitsPanel"),
    ("waxs_peakfit_panel.py", "WAXSPeakFitPanel"),
    ("carbon_fit_panel.py", "CarbonFitPanel"),
]


def _class(name: str, cls: str) -> ast.ClassDef:
    tree = ast.parse((GUI / name).read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == cls:
            return node
    raise AssertionError(f"{cls} not found in {name}")


def _class_attrs(node: ast.ClassDef) -> dict:
    out = {}
    for stmt in node.body:
        if (isinstance(stmt, ast.Assign) and len(stmt.targets) == 1
                and isinstance(stmt.targets[0], ast.Name)
                and isinstance(stmt.value, ast.Constant)):
            out[stmt.targets[0].id] = stmt.value.value
    return out


def _methods(node: ast.ClassDef) -> dict:
    return {n.name: n for n in node.body if isinstance(n, ast.FunctionDef)}


@pytest.mark.parametrize("name,cls", PANELS)
def test_panel_is_a_series_host(name, cls):
    node = _class(name, cls)
    bases = [b.id for b in node.bases if isinstance(b, ast.Name)]
    assert bases and bases[0] == "SeriesHostMixin", (
        f"{cls}: SeriesHostMixin must be the first base (it only adds methods, "
        "and must not be shadowed by another mixin's)")
    src = (GUI / name).read_text(encoding="utf-8")
    assert "attach_series_drawer(self," in src, f"{name} never attaches the Series drawer"


@pytest.mark.parametrize("name,cls", PANELS)
def test_series_settings_name_real_methods(name, cls):
    node = _class(name, cls)
    attrs, methods = _class_attrs(node), _methods(node)
    for key in ("_series_tool_key", "_series_fit_method", "_series_store_method",
                "_series_result_attr"):
        assert attrs.get(key), f"{cls}.{key} not set"
    assert attrs["_series_fit_method"] in methods, (
        f"{cls}._series_fit_method names {attrs['_series_fit_method']!r}, which "
        "is not a method of the panel")
    store = methods.get(attrs["_series_store_method"])
    assert store is not None, f"{cls}: no store method {attrs['_series_store_method']!r}"
    returns = [n for n in ast.walk(store) if isinstance(n, ast.Return)]
    assert any(isinstance(r.value, ast.Constant) and r.value.value is True for r in returns), (
        f"{cls}.{store.name} must `return True` on success: the Series drawer "
        "reports a store as done only then")
    assert all(r.value is not None for r in returns), (
        f"{cls}.{store.name} has a bare `return`; return False on failure")
    src = (GUI / name).read_text(encoding="utf-8")
    assert f"self.{attrs['_series_result_attr']}" in src


def test_tool_keys_are_unique():
    keys = [_class_attrs(_class(n, c))["_series_tool_key"] for n, c in PANELS]
    assert len(keys) == len(set(keys))


def test_data_selector_hands_its_selection_to_every_fitting_tool():
    src = (GUI / "data_selector" / "panel.py").read_text(encoding="utf-8")
    for window in ("unified_fit_window", "sizes_fit_window", "modeling_window",
                   "simple_fits_window", "waxs_peakfit_window", "carbon_fit_window"):
        assert f"self._hand_selection_to_series(self.{window}, selected_items)" in src, window
