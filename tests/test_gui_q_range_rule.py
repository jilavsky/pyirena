"""One rule for the fit Q range when data or a setup arrive (review finding 32).

Before: Modeling and SAXS Morph fell back to the full range when the next
file's grid ended slightly earlier than the saved range; Unified Load Setup
changed the range without moving the drawn cursors; Size Distribution held a
loaded range back for the next file; SAXS Morph never read the saved range.
"""
from __future__ import annotations

import os

import numpy as np
import pytest

try:
    from pyirena.gui.q_range_ui import clamp_q_range
except ImportError:
    # q_range_ui imports the Qt shim, which raises a plain ImportError (not
    # ModuleNotFoundError) without Qt, so pytest.importorskip would not catch it.
    # The CI core job has no Qt; the test-gui job runs this module.
    pytest.skip("Qt not available (pyirena[gui] not installed)", allow_module_level=True)

Q = np.geomspace(1e-3, 0.3, 120)


@pytest.mark.parametrize("saved, expected", [
    ((0.002, 0.1), (0.002, 0.1)),          # inside: kept
    ((0.0005, 0.1), (1e-3, 0.1)),          # low bound clamped to the data
    ((0.002, 0.35), (0.002, 0.3)),         # high bound clamped, not reset
    ((0.1, 0.002), (0.002, 0.1)),          # swapped
    ((0.5, 0.9), (1e-3, 0.3)),             # beyond the data: whole range
    ((None, None), (1e-3, 0.3)),           # nothing saved
])
def test_clamp_rule(saved, expected):
    lo, hi = clamp_q_range(*saved, Q)
    assert lo == pytest.approx(expected[0]) and hi == pytest.approx(expected[1])


def test_clamp_rule_uses_tool_default_when_nothing_saved():
    assert clamp_q_range(None, None, Q, default=(0.01, 0.1)) == (0.01, 0.1)


try:
    from pyirena.gui._qt import QApplication
    _HAVE_QT = True
except ImportError:                                   # pragma: no cover
    _HAVE_QT = False

gui = pytest.mark.skipif(not _HAVE_QT, reason="Qt not available")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _file(tmp_path, qmax=0.3):
    from pyirena.io.nxcansas_unified import create_nxcansas_file
    q = np.geomspace(1e-3, qmax, 120)
    I = 1e3 * np.exp(-(q * 60) ** 2 / 3) + 0.05
    path = tmp_path / "s.h5"
    create_nxcansas_file(path, q, I, error=0.03 * I, sample_name="s")
    return str(path)


@gui
def test_modeling_clamps_saved_range_to_shorter_grid(app, tmp_path):
    from pyirena.gui.modeling_panel import ModelingPanel
    p = ModelingPanel()
    try:
        p._state.update("modeling", {"q_min": 0.002, "q_max": 0.35})
        assert p.series_load(_file(tmp_path, qmax=0.3))
        lo, hi = p.graph.get_q_range()
        assert lo == pytest.approx(0.002, rel=1e-3)
        assert hi == pytest.approx(0.3, rel=1e-3)
    finally:
        p.close()


@gui
def test_unified_load_setup_moves_drawn_cursors(app, tmp_path):
    from pyirena.gui.unified_fit import UnifiedFitPanel
    p = UnifiedFitPanel()
    try:
        assert p.series_load(_file(tmp_path))
        state = p.series_snapshot()
        state.update({"cursor_left": 0.005, "cursor_right": 0.1})
        p.series_restore(state)
        g = p.graph_window
        assert g.cursor_left_line.value() == pytest.approx(np.log10(0.005), abs=1e-6)
        assert g.cursor_right_line.value() == pytest.approx(np.log10(0.1), abs=1e-6)
    finally:
        p.close()


@gui
def test_sizes_load_setup_applies_range_to_loaded_data(app, tmp_path):
    from pyirena.gui.sizes_panel import SizesFitPanel
    p = SizesFitPanel()
    try:
        assert p.series_load(_file(tmp_path))
        p._apply_state({"cursor_q_min": 0.005, "cursor_q_max": 0.1})
        lo, hi = p.graph_window.get_cursor_range()
        assert lo == pytest.approx(0.005, rel=1e-6) and hi == pytest.approx(0.1, rel=1e-6)
    finally:
        p.close()


# ── Simple Fits and Carbon follow the shared rule too (26-12-2026) ───────────

def test_clamp_uses_the_default_when_nothing_overlaps():
    import numpy as np

    from pyirena.gui.q_range_ui import clamp_q_range

    q = np.geomspace(0.01, 0.1, 20)
    assert clamp_q_range(0.5, 0.9, q, default=(0.02, 0.05)) == (0.02, 0.05)


@pytest.mark.parametrize("module, cls", [("simple_fits_panel", "SimpleFitsPanel"),
                                         ("carbon_fit_panel", "CarbonFitPanel")])
def test_new_file_clamps_the_cursor_range(module, cls):
    import importlib

    import numpy as np

    from pyirena.gui._qt import QApplication

    QApplication.instance() or QApplication([])
    panel = getattr(importlib.import_module(f"pyirena.gui.{module}"), cls)()
    try:
        q1 = np.geomspace(1e-3, 1.0, 100)
        panel.set_data(q1, q1 ** -2, 0.01 * q1 ** -2, label="a")
        panel.graph_window.set_cursor_range(2e-3, 0.8)
        q2 = np.geomspace(5e-3, 0.3, 80)              # narrower grid
        panel.set_data(q2, q2 ** -2, 0.01 * q2 ** -2, label="b")
        lo, hi = panel.graph_window.get_cursor_range()
        assert lo == pytest.approx(q2[0]) and hi == pytest.approx(q2[-1])
    finally:
        panel.close()
