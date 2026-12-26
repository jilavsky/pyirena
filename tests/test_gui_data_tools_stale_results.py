"""Data Merge, Data Manipulation and SAXS Morph never save a stale result.

Review findings 29, 30 and 34 (planning/2026-year-end-code-review.md):

* #29 — loading or selecting another file left the previous result in place,
  and Save wrote it under the new file's name.
* #30 — the Subtract/Divide previews called the core without the slit flags,
  so a smeared result was saved as pinhole and a mixed pair was not refused.
* #34 — batch merge saved merges whose optimisation failed, paired files by a
  weak text key, and truncated unequal hand selections silently.
"""
from __future__ import annotations

import os

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

try:
    from pyirena.gui._qt import QApplication, QMessageBox
except ImportError:                                  # pragma: no cover
    pytest.skip("Qt not available", allow_module_level=True)

from pyirena.core.data_merge import DataMerge, pairing_key
from pyirena.io._nxcansas_common import append_dql
from pyirena.io.hdf5 import readGenericNXcanSAS
from pyirena.io.nxcansas_unified import create_nxcansas_file


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _quiet_boxes(monkeypatch):
    for name in ("warning", "critical", "information"):
        monkeypatch.setattr(QMessageBox, name, staticmethod(lambda *a, **k: None))


def _item(file_list, name):
    for i in range(file_list.count()):
        if file_list.item(i).text() == name:
            return file_list.item(i)
    raise AssertionError(f"{name} not in list")


Q = np.geomspace(1e-3, 0.2, 100)


def _f(a):
    return a * np.exp(-(40 * Q) ** 2 / 3) + 0.1


def _mk(folder, name, I, slit=0.0, q=Q):
    create_nxcansas_file(folder / name, q, I, error=0.05 * I, sample_name=name[:-3])
    if slit:
        append_dql(folder / name, slit)


# ── Data Manipulation ────────────────────────────────────────────────────────

@pytest.fixture
def manip(app, tmp_path):
    from pyirena.gui import data_manipulation_panel as M

    _mk(tmp_path, "A_0001.h5", _f(10))
    _mk(tmp_path, "B_0002.h5", _f(1000))
    _mk(tmp_path, "smr_sample.h5", _f(10), slit=0.02)
    _mk(tmp_path, "smr_buffer.h5", np.full_like(Q, 0.05), slit=0.02)
    _mk(tmp_path, "pin_buffer.h5", np.full_like(Q, 0.05))
    (tmp_path / "out").mkdir()
    p = M.DataManipulationPanel()
    p._fb.set_folder(str(tmp_path))
    p._out_folder = str(tmp_path / "out")
    yield p, M, tmp_path
    p.close()


def _select(p, name):
    fl = p._fb.file_list
    fl.clearSelection()
    _item(fl, name).setSelected(True)


def test_selecting_another_file_drops_the_preview(manip):
    p, M, d = manip
    p._tabs.setCurrentIndex(M._TAB_SCALE)
    p._scale_I_edit.setText("2")
    _select(p, "A_0001.h5")
    p._preview_scale()
    assert p._last_result is not None and p._save_btn.isEnabled()
    _select(p, "B_0002.h5")
    assert p._last_result is None
    assert not p._save_btn.isEnabled()
    p._apply_and_save()
    assert not (d / "out" / "B_0002_scaled.h5").exists()


def test_save_uses_the_file_the_result_came_from(manip):
    p, M, d = manip
    p._tabs.setCurrentIndex(M._TAB_SCALE)
    p._scale_I_edit.setText("2")
    _select(p, "A_0001.h5")
    p._preview_scale()
    p._apply_and_save()
    back = readGenericNXcanSAS(str(d / "out"), "A_0001_scaled.h5")
    np.testing.assert_allclose(back["Intensity"], 2 * _f(10), rtol=1e-6)


def test_subtract_preview_keeps_slit_marker(manip):
    p, M, d = manip
    p._tabs.setCurrentIndex(M._TAB_SUBTRACT)
    p._sub_auto_chk.setChecked(False)
    p._sub_scale_edit.setText("1")
    _select(p, "smr_sample.h5")
    p._set_buffer("smr_buffer.h5")
    p._preview_subtract()
    assert p._last_result is not None
    p._apply_and_save()
    out = [x for x in os.listdir(d / "out") if x.startswith("smr_sample")][0]
    back = readGenericNXcanSAS(str(d / "out"), out)
    assert back["slit_length"] == pytest.approx(0.02)


def test_subtract_preview_refuses_mixed_geometry(manip):
    p, M, d = manip
    p._tabs.setCurrentIndex(M._TAB_SUBTRACT)
    p._sub_auto_chk.setChecked(False)
    _select(p, "smr_sample.h5")
    p._set_buffer("pin_buffer.h5")
    p._preview_subtract()
    assert p._last_result is None
    assert not p._save_btn.isEnabled()
    assert "slit" in p._status.text().lower()


def test_divide_preview_refuses_mixed_geometry(manip):
    p, M, d = manip
    p._tabs.setCurrentIndex(M._TAB_DIVIDE)
    _select(p, "smr_sample.h5")
    p._set_denominator("pin_buffer.h5")
    p._preview_divide()
    assert p._last_result is None
    assert "slit" in p._status.text().lower()


# ── Data Merge ───────────────────────────────────────────────────────────────

Q1 = np.geomspace(1e-3, 0.05, 80)
Q2 = np.geomspace(0.01, 0.5, 80)


def _fm(q, a):
    return a * np.exp(-(40 * q) ** 2 / 3) + a * 1e-6 * q ** -2 + 0.1


@pytest.fixture
def merge(app, tmp_path):
    from pyirena.gui.data_merge_panel import DataMergePanel

    for sub in ("u", "s", "out"):
        (tmp_path / sub).mkdir()
    for name, a in (("A_0001.h5", 10), ("B_0002.h5", 1000)):
        _mk(tmp_path / "u", name, _fm(Q1, a), q=Q1)
        _mk(tmp_path / "s", name, 2 * _fm(Q2, a), q=Q2)
    p = DataMergePanel()
    p._ds1.set_folder(str(tmp_path / "u"))
    p._ds2.set_folder(str(tmp_path / "s"))
    p._out_folder = str(tmp_path / "out")
    yield p, tmp_path
    p.close()


def _load_pair(p, name):
    p._on_ds1_double_clicked(_item(p._ds1.file_list, name))
    p._on_ds2_double_clicked(_item(p._ds2.file_list, name))


def test_loading_another_pair_drops_the_merged_curve(merge):
    p, d = merge
    _load_pair(p, "A_0001.h5")
    p._optimize_merge()
    assert p._last_q_merged is not None and p._save_btn.isEnabled()
    _load_pair(p, "B_0002.h5")
    assert p._last_q_merged is None
    assert not p._save_btn.isEnabled()
    p._save_merged()
    assert not (d / "out" / "B_0002_merged.h5").exists()


def _select_all(selector):
    selector.file_list.selectAll()


def test_batch_does_not_save_a_failed_optimisation(merge, monkeypatch):
    p, d = merge
    _load_pair(p, "A_0001.h5")
    monkeypatch.setattr(p, "_confirm_pairs", lambda pairs: True)
    real = p._engine.optimize

    def failing(*a, **k):
        r = real(*a, **k)
        r.success = False
        r.message = "forced failure"
        return r

    monkeypatch.setattr(p._engine, "optimize", failing)
    _select_all(p._ds1)
    _select_all(p._ds2)
    p._batch_merge()
    assert os.listdir(d / "out") == []
    assert "0 merged OK, 2 skipped/failed" in p._status.text()


def test_batch_refuses_unequal_hand_selections(merge, monkeypatch):
    p, d = merge
    _load_pair(p, "A_0001.h5")
    asked = []
    monkeypatch.setattr(p, "_confirm_pairs", lambda pairs: asked.append(pairs) or True)
    _select_all(p._ds1)
    p._ds2.file_list.clearSelection()
    _item(p._ds2.file_list, "A_0001.h5").setSelected(True)
    p._batch_merge()
    assert asked == []
    assert os.listdir(d / "out") == []


def test_batch_shows_pairs_and_can_be_cancelled(merge, monkeypatch):
    p, d = merge
    _load_pair(p, "A_0001.h5")
    asked = []
    monkeypatch.setattr(p, "_confirm_pairs", lambda pairs: asked.append(pairs) or False)
    _select_all(p._ds1)
    _select_all(p._ds2)
    p._batch_merge()
    assert asked == [[("A_0001.h5", "A_0001.h5"), ("B_0002.h5", "B_0002.h5")]]
    assert os.listdir(d / "out") == []


@pytest.mark.parametrize("stem, key", [
    ("S1_0001", ("S1", 1)),
    ("S1_001", ("S1", 1)),
    ("Al_alloyA_0007", ("Al_alloyA", 7)),
    ("S1_0001_v2", ("S1_v2", 1)),
    ("BoehNaNO2_10m_34_84min_0923", ("BoehNaNO2_10m_34_84min", 923)),
    ("plain", ("plain", None)),
    ("sampleA_usaxs_007", ("sampleA", 7)),
    ("sampleA_SAXS_007", ("sampleA", 7)),
])
def test_pairing_key(stem, key):
    assert pairing_key(stem) == key


def test_match_files_pairs_by_full_name_and_integer_number():
    pairs = DataMerge().match_files(
        ["S1_0001.h5", "Al_alloyA_0007.h5", "x_0003_v2.h5", "x_0003.h5"],
        ["S1_001.h5", "Al_alloyB_0007.h5", "x_3_v2.h5", "x_0004.h5"])
    assert ("S1_0001.h5", "S1_001.h5") in pairs
    assert ("x_0003_v2.h5", "x_3_v2.h5") in pairs
    assert all("alloy" not in a for a, _ in pairs)
    assert ("x_0003.h5", "x_0004.h5") not in pairs


# ── SAXS Morph ───────────────────────────────────────────────────────────────

def test_saxs_morph_new_data_drops_result_and_late_calculation(app):
    """The panel cannot be built headless (its VTK view aborts offscreen), so
    the methods run on a stand-in carrying the attributes they use."""
    from unittest.mock import MagicMock

    from pyirena.gui.saxs_morph_panel import SaxsMorphPanel
    from pyirena.state.state_manager import StateManager

    import threading

    from pyirena.gui.fit_worker import FitJobRunner

    stub = MagicMock()
    stub._state = StateManager()
    stub._data_generation = 0
    stub._last_result = None
    stub._pending_q_range = None
    stub._jobs = FitJobRunner(None)      # Calculate 3D runs through the shared runner
    stub._invalidate_result = lambda: SaxsMorphPanel._invalidate_result(stub)
    q = np.geomspace(1e-3, 0.3, 120)
    I = 1e-3 * q ** -4 + 0.1

    SaxsMorphPanel.set_data(stub, q, I, 0.05 * I, "A.h5")
    stub._last_result = "result for A"
    gate = threading.Event()
    done, stale = [], []
    stub._jobs.start(lambda p, c: (gate.wait(10), "A's voxelgram")[1], done.append,
                     on_stale=lambda: stale.append(True))   # a calculation started on A
    stub.btn_save.setEnabled.reset_mock()

    SaxsMorphPanel.set_data(stub, q, 2 * I, 0.1 * I, "B.h5")
    assert stub._last_result is None
    stub.btn_save.setEnabled.assert_called_with(False)

    gate.set()                                   # A's calculation lands late
    assert stub._jobs.wait(10)
    assert done == [] and stale == [True]
    assert stub._last_result is None
