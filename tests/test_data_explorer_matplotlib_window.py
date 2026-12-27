"""Data Explorer's "Open as matplotlib figure" must stay inside the Qt app.

``export.open_matplotlib`` used to call ``matplotlib.use("TkAgg")`` and then
``plt.show()`` from a Qt click handler. That switched the matplotlib backend of
the whole process, ran Tk's event loop inside the PySide6 application (fragile
on macOS), and blocked the pyIrena window until the figure was closed. It now
puts a plain ``Figure`` in a ``FigureCanvasQTAgg`` inside a non-modal window
parented to the graph window.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

# Probe PySide6 itself, not the shim (pytest 9.1 importorskip only skips on
# ModuleNotFoundError; the shim re-raises a plain ImportError).
pytest.importorskip("PySide6")
pytest.importorskip("matplotlib")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

GUI = Path(__file__).resolve().parents[1] / "pyirena" / "gui"

# Runs in a fresh interpreter so the backend check is not affected by whatever
# the rest of the suite did to matplotlib. "svg" stands in for the user's own
# backend; if open_matplotlib blocked, the subprocess timeout would fire.
_SCRIPT = r'''
import numpy as np
import matplotlib
matplotlib.use("svg")
from pyirena.gui._qt import QApplication
from pyirena.gui.hdf5viewer.graph_window import GraphWindow
from pyirena.gui.hdf5viewer import export

app = QApplication.instance() or QApplication([])
gw = GraphWindow(title="Backend check")
q = np.logspace(-3, -1, 50)
gw.add_curve(q, 1.0 / q**2, label="data", yerr=0.05 / q**2,
             suggest_log_x=True, suggest_log_y=True)
gw.show()
win = export.open_matplotlib(gw)
app.processEvents()
assert win is not None and win.isVisible()
assert not win.isModal()
assert matplotlib.get_backend() == "svg", matplotlib.get_backend()
print("OK")
'''


def test_open_matplotlib_keeps_backend_and_does_not_block(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "MPLBACKEND"}
    env["QT_QPA_PLATFORM"] = "offscreen"
    env["MPLCONFIGDIR"] = str(tmp_path / "mpl")
    out = subprocess.run([sys.executable, "-c", _SCRIPT], capture_output=True,
                         text=True, timeout=120, env=env)
    assert out.returncode == 0 and "OK" in out.stdout, out.stderr[-2000:]


def test_open_matplotlib_reproduces_the_graph():
    """Same curves, log axes, labels, title, legend and grid as before."""
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT

    from pyirena.gui._qt import QApplication
    from pyirena.gui.hdf5viewer import export
    from pyirena.gui.hdf5viewer.graph_window import GraphWindow

    app = QApplication.instance() or QApplication([])
    gw = GraphWindow(title="Figure contents")
    q = np.logspace(-3, -1, 40)
    gw.add_curve(q, 1.0 / q**2, label="first", suggest_log_x=True, suggest_log_y=True)
    gw.add_curve(q, 2.0 / q**2, label="second", yerr=0.1 / q**2)
    gw.set_labels(x_label="Q [1/Å]", y_label="Intensity [1/cm]")
    try:
        win = export.open_matplotlib(gw)
        app.processEvents()
        assert win.parent() is gw

        canvas = win.findChild(FigureCanvasQTAgg)
        assert canvas is not None
        assert win.findChild(NavigationToolbar2QT) is not None

        (ax,) = canvas.figure.axes
        assert ax.get_xscale() == "log" and ax.get_yscale() == "log"
        assert ax.get_xlabel() == "Q [1/Å]"
        assert ax.get_ylabel() == "Intensity [1/cm]"
        assert ax.get_title() == "Figure contents"
        assert [t.get_text() for t in ax.get_legend().get_texts()] == ["first", "second"]
        assert any(gl.get_visible() for gl in ax.xaxis.get_gridlines())
        lines = ax.get_lines()
        assert len(lines) == 2
        np.testing.assert_allclose(lines[1].get_ydata(), 2.0 / q**2)
        win.close()
    finally:
        gw.close()


def test_gui_never_switches_backend_or_uses_pyplot():
    """No ``matplotlib.use(...)`` call and no pyplot import anywhere in pyirena.gui."""
    offenders = []
    for path in GUI.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr == "use" and getattr(node.func.value, "id", "") == "matplotlib":
                    offenders.append(f"{path.name}:{node.lineno} matplotlib.use")
            if isinstance(node, ast.Import | ast.ImportFrom):
                names = [a.name for a in node.names]
                mod = getattr(node, "module", None) or ""
                if "matplotlib.pyplot" in names or mod == "matplotlib.pyplot" or (
                        mod == "matplotlib" and "pyplot" in names):
                    offenders.append(f"{path.name}:{node.lineno} pyplot")
    assert not offenders, offenders
