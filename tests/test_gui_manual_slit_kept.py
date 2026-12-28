"""A slit length the user entered survives loading files without slit info.

Review finding 31: ticking slit smearing and typing a length for a text file
was reset to pinhole on the next load, so a Series run fitted every file after
the first without smearing. Sizes, Simple Fits and Modeling also never read
back the slit keys they save.
"""
from __future__ import annotations

import os

import numpy as np
import pytest

try:
    from pyirena.gui._qt import QApplication
except ImportError:                                   # pragma: no cover
    pytest.skip("Qt not available", allow_module_level=True)

from pyirena.io._nxcansas_common import append_dql
from pyirena.io.nxcansas_unified import create_nxcansas_file

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _text(tmp_path, name):
    q = np.geomspace(1e-3, 0.3, 80)
    I = 1e3 * np.exp(-(q * 60) ** 2 / 3) + 0.05
    path = tmp_path / name
    np.savetxt(path, np.column_stack([q, I, 0.03 * I]))
    return str(path)


def _h5(tmp_path, name, slit=0.0):
    q = np.geomspace(1e-3, 0.3, 80)
    I = 1e3 * np.exp(-(q * 60) ** 2 / 3) + 0.05
    path = tmp_path / name
    create_nxcansas_file(path, q, I, error=0.03 * I, sample_name=name[:-3])
    if slit:
        append_dql(path, slit)
    return str(path)


def _panels():
    from pyirena.gui.modeling_panel import ModelingPanel
    from pyirena.gui.simple_fits_panel import SimpleFitsPanel
    from pyirena.gui.sizes_panel import SizesFitPanel
    from pyirena.gui.unified_fit import UnifiedFitPanel
    return [UnifiedFitPanel, SizesFitPanel, SimpleFitsPanel, ModelingPanel]


@pytest.mark.parametrize("idx", range(4))
def test_manual_slit_kept_for_files_without_slit_info(app, tmp_path, idx):
    cls = _panels()[idx]
    p = cls()
    try:
        assert p.series_load(_text(tmp_path, "a.dat"))
        p.slit_smear_check.setChecked(True)
        p.slit_length_edit.setText("0.03")
        p._on_slit_length_edited()
        assert p.slit_active() and p.current_slit_length() == pytest.approx(0.03)

        assert p.series_load(_text(tmp_path, "b.dat"))
        assert p.slit_active(), f"{cls.__name__}: manual slit length dropped on load"
        assert p.current_slit_length() == pytest.approx(0.03)
        assert "kept" in p.slit_status_label.text()

        # A file that carries its own slit length wins.
        assert p.series_load(_h5(tmp_path, "c.h5", slit=0.02))
        assert p.current_slit_length() == pytest.approx(0.02)

        # Unticking ends it: the next file without info loads as pinhole.
        p.slit_smear_check.setChecked(False)
        assert p.series_load(_text(tmp_path, "d.dat"))
        assert not p.slit_active()
    finally:
        p.close()


@pytest.mark.parametrize("idx", range(4))
def test_saved_slit_keys_are_read_back(app, tmp_path, idx):
    cls = _panels()[idx]
    p = cls()
    try:
        state = p.series_snapshot()
        state.update({"use_slit_smearing": True, "slit_length": 0.025})
        p.series_restore(state)
        assert p.slit_smear_check.isChecked()
        assert p.current_slit_length() == pytest.approx(0.025)
        assert p.series_load(_text(tmp_path, "e.dat"))
        assert p.slit_active() and p.current_slit_length() == pytest.approx(0.025)
    finally:
        p.close()
