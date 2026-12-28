"""The api's image functions must not touch the caller's matplotlib session.

They called ``matplotlib.use("Agg", force=True)``, which switches the backend
of the whole process: in a notebook, Spyder or a script, the user's own plots
stopped showing (``plt.show()`` became a no-op) after one pyIrena image call.
They now draw on plain ``matplotlib.figure.Figure`` objects, as ``plot_saxs``
does; the PNGs are byte-identical to the old ones.
"""
from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("matplotlib")

API = Path(__file__).resolve().parents[2] / "pyirena" / "api"

_SCRIPT = r'''
import sys
import numpy as np
import matplotlib
matplotlib.use("svg")                      # stands in for inline / Qt / widget
import matplotlib.pyplot as plt
plt.figure(); plt.plot([1, 2, 3])          # the user's own open figure

import pyirena.api.control as ctrl
from pyirena.api import plot_iq
from pyirena.api.control.session import create_session

q = np.logspace(-3, np.log10(0.3), 80)
I = 100 * np.exp(-q**2 * 40**2 / 3) + 0.01
s = create_session("/tmp/keep_backend.h5", q, I, 0.02 * I, label="g")
ctrl.select_simple_model(s.session_id, "Guinier")
ctrl.run_simple_fit(s.session_id)
assert "image_base64" in ctrl.get_simple_fit_image(s.session_id)
plot_iq([sys.argv[1]], output_path=sys.argv[2], return_base64=False)

assert matplotlib.get_backend() == "svg", matplotlib.get_backend()
assert plt.get_fignums() == [1], plt.get_fignums()   # nothing closed, nothing leaked
print("OK")
'''


def test_image_calls_leave_backend_and_figures_alone(synth_nxcansas_file, tmp_path):
    out = subprocess.run(
        [sys.executable, "-c", _SCRIPT, str(synth_nxcansas_file), str(tmp_path / "iq.png")],
        capture_output=True, text=True, timeout=300,
        env={"PYIRENA_PLOT_CACHE": str(tmp_path / "cache"), "MPLBACKEND": "",
             **{k: v for k, v in __import__("os").environ.items()
                if k not in ("MPLBACKEND",)}})
    assert out.returncode == 0 and "OK" in out.stdout, out.stderr[-2000:]


def test_api_never_switches_backend_or_uses_pyplot():
    """No ``matplotlib.use(...)`` call and no pyplot import anywhere in pyirena.api."""
    offenders = []
    for path in API.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            bad = (
                (isinstance(node, ast.Import)
                 and any(a.name == "matplotlib.pyplot" for a in node.names))
                or (isinstance(node, ast.ImportFrom) and node.module == "matplotlib"
                    and any(a.name == "pyplot" for a in node.names))
                or (isinstance(node, ast.ImportFrom) and node.module == "matplotlib.pyplot")
                or (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "use"
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id == "matplotlib")
            )
            if bad:
                offenders.append(f"{path.relative_to(API.parent)}:{node.lineno}")
    assert not offenders, offenders
