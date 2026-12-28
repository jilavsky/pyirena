"""Year-end review section F, "Other items": structure clean-ups.

Maths moved out of panels into core, core modules no longer importing
another tool's private names, the Matilda leftovers gone from ``io/hdf5.py``,
and GUI source rules (no ``processEvents()`` in the panels that used it, no
``traceback.print_exc()`` in the GUI).
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
import pytest

GUI = Path(__file__).resolve().parents[1] / "pyirena" / "gui"


# ── Fractals maths now in core ───────────────────────────────────────────────

def test_derive_fractal_targets_igor_formulas():
    from pyirena.core.fractals import derive_fractal_targets

    G1, G2, B2, P2, rg1, rg2 = 10.0, 5000.0, 2e-4, 2.2, 20.0, 400.0
    levels = [dict(G=G1, Rg=rg1, B=1e-3, P=4.0, RgCutoff=0.0),
              dict(G=G2, Rg=rg2, B=B2, P=P2, RgCutoff=21.0)]
    t = derive_fractal_targets(levels)
    dmin = B2 * rg2 ** P2 / (math.gamma(P2 / 2) * G2)
    assert t["level_low"] == 1 and t["level_high"] == 2
    assert t["df"] == P2
    assert t["z_target"] == pytest.approx(G2 / G1 + 1)
    assert t["dmin_target"] == pytest.approx(dmin)
    assert t["c_target"] == pytest.approx(P2 / dmin)
    # No pair whose cutoff matches the lower Rg → nothing derived.
    levels[1]["RgCutoff"] = 60.0
    assert derive_fractal_targets(levels) == {}


def test_invariant_rescale_matches_data_integral():
    from pyirena.core.fractals import invariant_rescale

    q = np.geomspace(1e-3, 0.5, 300)
    data = 3.0 * q ** -3
    model = 1.0 * q ** -3
    scaled = invariant_rescale(q, model, q, data, rg_primary=10.0, rg_aggregate=200.0)
    assert np.allclose(scaled, data)
    # No usable Rg pair: falls back to the overlap, same answer here.
    assert np.allclose(invariant_rescale(q, model, q, data), data)


def test_fractals_panel_delegates_to_core():
    from pyirena.core.fractals import derive_fractal_targets
    try:
        from pyirena.gui.fractals_panel import FractalsPanel
    except ImportError:     # no Qt / pyqtgraph (the CI core job)
        pytest.skip("GUI extras not installed (pyirena[gui])")

    levels = [dict(G=10, Rg=20, B=1e-3, P=4, RgCutoff=0),
              dict(G=5000, Rg=400, B=2e-4, P=2.2, RgCutoff=21)]
    assert FractalsPanel._derive_targets_from_levels(levels) == derive_fractal_targets(levels)


# ── WAXS model evaluation now in core ────────────────────────────────────────

def _waxs_setup():
    from pyirena.core.waxs_peakfit import default_bg_params, default_peak_params

    q = np.linspace(0.5, 3.0, 400)
    peaks = [default_peak_params("Gauss", Q0=1.2, A=50.0, FWHM=0.05),
             default_peak_params("Lorentz", Q0=2.1, A=20.0, FWHM=0.08)]
    return q, default_bg_params, peaks


def test_eval_model_components_agrees_with_eval_model():
    from pyirena.core.waxs_peakfit import eval_model, eval_model_components

    q, default_bg_params, peaks = _waxs_setup()
    bg = default_bg_params("Linear")
    total, bg_curve, curves = eval_model_components(q, "Linear", bg, peaks)
    assert np.allclose(total, eval_model(q, "Linear", bg, peaks))
    assert np.allclose(total, bg_curve + curves[0] + curves[1])
    assert len(curves) == 2


def test_eval_model_components_adaptive_background_uses_fit_window():
    from pyirena.core.waxs_peakfit import (
        BG_ADAPTIVE,
        compute_adaptive_background,
        eval_model_components,
    )

    q, default_bg_params, peaks = _waxs_setup()
    shape = sorted(BG_ADAPTIVE)[0]
    bg = default_bg_params(shape)
    I = 5.0 + 0.3 * q + np.exp(-((q - 1.2) / 0.03) ** 2) * 50
    assert eval_model_components(q, shape, bg, peaks) == (None, None, [])

    _, whole, _ = eval_model_components(q, shape, bg, peaks, I=I)
    assert np.allclose(whole, compute_adaptive_background(q, I, shape, bg))
    _, windowed, _ = eval_model_components(q, shape, bg, peaks, I=I, fit_range=(1.0, 2.0))
    inside = (q >= 1.0) & (q <= 2.0)
    assert np.allclose(windowed[inside],
                       compute_adaptive_background(q[inside], I[inside], shape, bg))
    assert np.allclose(windowed[~inside], whole[~inside])


# ── Core layering ────────────────────────────────────────────────────────────

def test_shared_core_pieces_and_old_names():
    from pyirena.core import backgrounds, saxs_morph, simple_fits
    from pyirena.core.carbon_fit import CarbonMaterial
    from pyirena.core.fractals import GrowthConfig
    from pyirena.core.modeling import SizeDistPopulation, _SerialisableDataclass
    from pyirena.core.serialisable import SerialisableDataclass

    assert _SerialisableDataclass is SerialisableDataclass
    for cls in (CarbonMaterial, GrowthConfig, SizeDistPopulation):
        assert issubclass(cls, SerialisableDataclass)
    assert saxs_morph.fit_flat_bg is backgrounds.fit_flat_bg
    assert saxs_morph.fit_power_law_bg is backgrounds.fit_power_law_bg
    assert simple_fits._teubner_strey is simple_fits.teubner_strey


def test_core_modules_import_no_private_names_from_other_tools():
    core = Path(__file__).resolve().parents[1] / "pyirena" / "core"
    for name in ("carbon_fit.py", "fractals.py", "simple_fits.py"):
        text = (core / name).read_text(encoding="utf-8")
        tool_import = re.compile(
            r"from pyirena\.core\.(modeling|simple_fits|saxs_morph|carbon_fit|fractals)"
            r" import (\([^)]*\)|[^\n]*)")
        for m in tool_import.finditer(text):
            privates = [n for n in re.findall(r"\b\w+\b", m.group(2)) if n.startswith("_")]
            assert not privates, (name, privates)
        assert "from pyirena.core.saxs_morph import" not in text, name


# ── io / plotting housekeeping ───────────────────────────────────────────────

def test_matilda_leftovers_removed_from_hdf5():
    from pyirena.io import hdf5

    for gone in ("saveNXcanSAS", "readMyNXcanSAS", "save_dict_to_hdf5",
                 "load_dict_from_hdf5", "filter_nested_dict"):
        assert not hasattr(hdf5, gone), gone
    assert "matilda" not in (hdf5.__doc__ or "").splitlines()[0].lower()


def test_unified_helpers_moved_and_reexported():
    from pyirena.core import unified_utils
    from pyirena.io import unified_text_export
    from pyirena.plotting import unified_plots

    assert unified_plots.estimate_initial_parameters is unified_utils.estimate_initial_parameters
    assert unified_plots.export_fit_results is unified_text_export.export_fit_results


def test_files_with_extensions_skips_folders_and_other_suffixes(tmp_path):
    from pyirena.core.file_types import files_with_extensions

    (tmp_path / "a.h5").write_bytes(b"")
    (tmp_path / "b.txt").write_text("x", encoding="utf-8")
    (tmp_path / "dir.h5").mkdir()
    assert files_with_extensions(str(tmp_path), (".h5",)) == ["a.h5"]


# ── GUI source rules ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("rel", ["data_merge_panel.py", "contrast_panel.py",
                                 "data_selector/panel.py"])
def test_no_process_events_in_panels(rel):
    text = (GUI / rel).read_text(encoding="utf-8")
    assert "QApplication.processEvents(" not in text


def test_gui_tracebacks_go_to_the_log():
    offenders = [p.name for p in GUI.rglob("*.py")
                 if "traceback.print_exc()" in p.read_text(encoding="utf-8")]
    assert offenders == []
