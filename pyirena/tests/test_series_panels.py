"""Series drawer on the real fitting panels (offscreen).

The walker calls each panel's own Fit and Store in File, so it must add **no
new numbers**: a file stepped through by the Series drawer must store exactly
what clicking *Open…*, *Fit* and *Store in File* by hand stores, from the same
starting state. That is the main guard of ``planning/series-walker/README.md``
§5. Also checked here:

* **pairing**: every file's stored result belongs to that file;
* **starting setup**: with the reset option, a file's result does not depend
  on where it sits in the walk (forward and backward walks agree);
* **load only** writes nothing.
"""

from __future__ import annotations

import shutil
import time
from pathlib import Path

import numpy as np
import pytest


def _require_qt() -> None:
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6/PyQt6) not available", allow_module_level=True)


_require_qt()
pytest.importorskip("pyqtgraph")

from pyirena.gui._qt import QApplication  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
VD = ROOT / "validationData"

_APP = None


@pytest.fixture(scope="module")
def qapp():
    global _APP
    _APP = QApplication.instance() or QApplication([])
    yield _APP


# ── per-tool set-up ──────────────────────────────────────────────────────────
#
# Each tool starts from a realistic setup (a stored fit's embedded settings, or
# a JSON config) applied with the panel's own restore path, on the first file
# of a short series. "sources" are copied to s_01.h5, s_02.h5, … for each run.

SCRIPTING = ROOT / "testData" / "Scripting"


def _setup_from_file(src: Path, group: str, tool: str) -> dict:
    from pyirena.io.setup_config import read_setup_config

    return read_setup_config(src, group, expected_tool=tool)


def _setup_from_json(src: Path, section: str) -> dict:
    import json

    return json.loads(src.read_text(encoding="utf-8"))[section]


def _panel(module: str, cls: str, setup=None, first: Path | None = None):
    """Build a panel; load *first* (for the Q range) and apply *setup*."""
    import importlib

    def make():
        panel = getattr(importlib.import_module(f"pyirena.gui.{module}"), cls)()
        if first is not None:
            assert panel.data_loader.load_path(str(first))
        if setup is not None:
            panel.series_restore(setup())
        return panel

    return make


def _unified_make():
    from pyirena.gui.unified_fit import UnifiedFitPanel

    panel = UnifiedFitPanel()
    panel.num_levels_spin.setValue(1)
    panel.level_widgets[0].set_parameters({"G": 8.0, "Rg": 120.0, "B": 1.88e-7, "P": 4.0})
    panel.level_widgets[0].fix_limits()
    return panel


_SIZES = SCRIPTING / "SizeDis_PP15.h5"
_MODELING = SCRIPTING / "Modeling_PP15.h5"
_SIMPLE = SCRIPTING / "SimpleFits_Porod.h5"
_CARBON = [SCRIPTING / f"Carbon_CE_{t}.h5" for t in (950, 1400, 1700)]
_WAXS = SCRIPTING / "WAXS_Al_7075.hdf"

TOOLS = {
    "unified": dict(
        make=_unified_make,
        group="entry/unified_fit_results",
        sources=[VD / "unified" / "unified_two_level.h5",
                 VD / "unified" / "unified_one_level.h5",
                 VD / "unified" / "unified_two_level.h5"],
        pairing=("intensity_data", "Intensity"),
    ),
    "sizes": dict(
        make=_panel("sizes_panel", "SizesFitPanel",
                    lambda: _setup_from_file(_SIZES, "entry/sizes_results", "sizes"), _SIZES),
        group="entry/sizes_results",
        sources=[_SIZES, VD / "sizes" / "sizes_sphere_lognormal.h5", _SIZES],
        pairing=("intensity_data", "Intensity"),
    ),
    "modeling": dict(
        make=_panel("modeling_panel", "ModelingPanel",
                    lambda: _setup_from_file(_MODELING, "entry/modeling_results", "modeling"),
                    _MODELING),
        group="entry/modeling_results",
        sources=[_MODELING, _MODELING],
        pairing=("model_q", "Q"),
    ),
    "simple_fits": dict(
        make=_panel("simple_fits_panel", "SimpleFitsPanel",
                    lambda: _setup_from_file(_SIMPLE, "entry/simple_fit_results", "simple_fits"),
                    _SIMPLE),
        group="entry/simple_fit_results",
        sources=[_SIMPLE, VD / "simple_fits" / "simple_porod.h5", _SIMPLE],
        pairing=("intensity_data", "Intensity"),
    ),
    "carbon_fit": dict(
        make=_panel("carbon_fit_panel", "CarbonFitPanel",
                    lambda: _setup_from_file(_CARBON[1], "entry/carbon_fit_results",
                                             "carbon_fit"),
                    _CARBON[1]),
        group="entry/carbon_fit_results",
        sources=_CARBON,
        pairing=("intensity_data", "Intensity"),
    ),
    "waxs_peakfit": dict(
        make=_panel("waxs_peakfit_panel", "WAXSPeakFitPanel",
                    lambda: _setup_from_json(SCRIPTING / "WAXS", "waxs_peakfit"), _WAXS),
        group="entry/waxs_peakfit_results",
        sources=[_WAXS, _WAXS],
        pairing=("intensity_data", "Intensity"),
        # These files hold stored peaks. A series keeps the current setup
        # (decision Q5); a plain Open… asks, and conftest answers "Keep".
        # "By hand" loads the way the drawer does, so it never depends on that.
        by_hand_load="series",
    ),
}


# ── helpers ──────────────────────────────────────────────────────────────────


@pytest.fixture
def make_panel(tmp_path, monkeypatch):
    """Build a tool panel from a fresh, empty settings folder every time.

    A panel saves its settings when it closes and the next one loads them, so
    without this the second panel of a test would start from the first one's
    fitted values and cursors, and "walked == by hand" would compare two
    different starting points.
    """
    from pyirena.state.state_manager import STATE_DIR_ENV_VAR

    counter = {"n": 0}

    def make(spec):
        counter["n"] += 1
        state_dir = tmp_path / f"state_{counter['n']}"
        state_dir.mkdir()
        monkeypatch.setenv(STATE_DIR_ENV_VAR, str(state_dir))
        return spec["make"]()

    return make


def _series_files(sources, folder: Path):
    """Copy *sources* into *folder* as s_01.h5, s_02.h5, … (Order-number sort)."""
    folder.mkdir(parents=True, exist_ok=True)
    out = []
    for i, src in enumerate(sources, start=1):
        dst = folder / f"s_{i:02d}.h5"
        shutil.copy(src, dst)
        out.append(dst)
    return out


def _wait(predicate, timeout=180.0):
    deadline = time.monotonic() + timeout
    while not predicate():
        QApplication.processEvents()
        time.sleep(0.005)
        assert time.monotonic() < deadline, "timed out"


_SKIP_ATTRS = ("time", "date", "_pyirena_config", "file_name")


def _dump_group(path: Path, group: str) -> dict:
    """Every dataset and attribute under *group*, minus timestamps."""
    from pyirena.io.h5open import open_h5

    out = {}
    with open_h5(path, "r") as f:
        if group not in f:
            return {}

        def visit(name, obj):
            if hasattr(obj, "shape"):
                out[f"{name}"] = obj[()]
            for k, v in obj.attrs.items():
                if not any(s in k.lower() for s in _SKIP_ATTRS):
                    out[f"{name}@{k}"] = v

        g = f[group]
        for k, v in g.attrs.items():
            if not any(s in k.lower() for s in _SKIP_ATTRS):
                out[f"@{k}"] = v
        g.visititems(visit)
    return out


def _same(a: dict, b: dict) -> list:
    """Keys whose values differ (NaN == NaN)."""
    diff = []
    for k in sorted(set(a) | set(b)):
        if k not in a or k not in b:
            diff.append(k)
            continue
        va, vb = a[k], b[k]
        try:
            ok = np.array_equal(np.asarray(va), np.asarray(vb), equal_nan=True)
        except TypeError:
            ok = np.array_equal(np.asarray(va), np.asarray(vb))
        if not ok:
            diff.append(k)
    return diff


def _walk(panel, folder: Path, names, action: str, reset: bool = False):
    """Drive the drawer like a user: pick folder and action, select, Run."""
    drawer = panel._series_drawer
    panel._series_toggle.setChecked(True)
    drawer.set_folder(str(folder))
    drawer._action_buttons[action].setChecked(True)
    if reset:
        # As a user would: set up on a loaded file, then choose the option.
        assert panel.data_loader.load_path(str(folder / sorted(names)[0]))
        drawer.start_setup_rb.setChecked(True)      # remembers the current setup
        assert drawer._start_state is not None
    else:
        drawer.start_previous_rb.setChecked(True)
    drawer.delay_spin.setValue(0.0)
    drawer.continue_check.setChecked(False)
    drawer.file_list.clearSelection()
    for i in range(drawer.file_list.count()):
        item = drawer.file_list.item(i)
        item.setSelected(item.data(0x0100) in names)   # Qt.UserRole
    finished = []
    drawer._walker.run_finished.connect(lambda *a: finished.append(a))
    drawer.run_btn.click()
    _wait(lambda: bool(finished))
    return finished[0], drawer


def _by_hand(panel, paths, store: bool = True, load: str = "open"):
    """What a user does without the drawer: Open…, Fit, Store, for each file."""
    for p in paths:
        if load == "series":
            assert panel.series_load(str(p))
        else:
            assert panel.data_loader.load_path(str(p))
        getattr(panel, panel._series_fit_method)()
        _wait(lambda: not panel.series_fit_busy())
        assert getattr(panel, panel._series_result_attr) is not None, f"fit of {p.name} failed"
        if store:
            assert getattr(panel, panel._series_store_method)() is True


# ── tests ────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_series_stores_what_fitting_by_hand_stores(qapp, tmp_path, make_panel, tool):
    spec = TOOLS[tool]
    if not all(s.is_file() for s in spec["sources"]):
        pytest.skip("validationData not present")
    walked = _series_files(spec["sources"], tmp_path / "walked")
    manual = _series_files(spec["sources"], tmp_path / "manual")

    panel = make_panel(spec)
    try:
        (n_ok, n_failed, stopped), drawer = _walk(
            panel, walked[0].parent, [p.name for p in walked], "fit_store")
        assert (n_ok, n_failed, stopped) == (len(walked), 0, False), drawer.status_label.text()
    finally:
        panel.close()

    panel = make_panel(spec)
    try:
        _by_hand(panel, manual, load=spec.get("by_hand_load", "open"))
    finally:
        panel.close()

    for w, m in zip(walked, manual, strict=True):
        a, b = _dump_group(w, spec["group"]), _dump_group(m, spec["group"])
        assert a, f"{w.name}: nothing stored"
        assert not _same(a, b), f"{w.name}: walked != by hand in {_same(a, b)[:8]}"


@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_each_file_stores_its_own_data(qapp, tmp_path, make_panel, tool):
    """Pairing: the data saved with each result are that file's own data."""
    from pyirena.io.hdf5 import readGenericNXcanSAS

    spec = TOOLS[tool]
    if not all(s.is_file() for s in spec["sources"]):
        pytest.skip("validationData not present")
    files = _series_files(spec["sources"], tmp_path / "pairing")
    panel = make_panel(spec)
    try:
        (n_ok, _, _), _ = _walk(panel, files[0].parent, [p.name for p in files], "fit_store")
        assert n_ok == len(files)
    finally:
        panel.close()
    stored_key, own_key = spec["pairing"]
    for p in files:
        own = np.asarray(readGenericNXcanSAS(str(p.parent), p.name)[own_key], dtype=float)
        stored = np.asarray(_dump_group(p, spec["group"])[stored_key], dtype=float)
        # The stored values (the fitted Q range, for some tools) are this file's.
        assert stored.size and np.isin(stored, own).all(), p.name


@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_starting_setup_makes_results_order_independent(qapp, tmp_path, make_panel, tool):
    spec = TOOLS[tool]
    if not all(s.is_file() for s in spec["sources"]):
        pytest.skip("validationData not present")
    fwd = _series_files(spec["sources"], tmp_path / "fwd")
    back = _series_files(spec["sources"], tmp_path / "back")

    panel = make_panel(spec)
    try:
        (n_ok, _, _), _ = _walk(panel, fwd[0].parent, [p.name for p in fwd], "fit_store",
                                reset=True)
        assert n_ok == len(fwd)
    finally:
        panel.close()

    # Backwards: Order number ↓ lists the files last-first.
    panel = make_panel(spec)
    try:
        drawer = panel._series_drawer
        drawer.sort_combo.setCurrentIndex(7)
        (n_ok, _, _), _ = _walk(panel, back[0].parent, [p.name for p in back], "fit_store",
                                reset=True)
        assert n_ok == len(back)
    finally:
        panel.close()

    for f, b in zip(fwd, back, strict=True):
        a, c = _dump_group(f, spec["group"]), _dump_group(b, spec["group"])
        assert not _same(a, c), f"{f.name}: forward != backward in {_same(a, c)[:8]}"


@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_starting_setup_needs_loaded_data(qapp, make_panel, tool):
    made = make_panel(TOOLS[tool])          # some set-ups load a file; want none
    panel = type(made)()
    made.close()
    try:
        drawer = panel._series_drawer
        drawer.start_setup_rb.setChecked(True)
        assert drawer._start_state is None
        assert drawer.start_previous_rb.isChecked()
        assert "Load a file" in drawer.status_label.text()
    finally:
        panel.close()


@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_load_only_writes_nothing(qapp, tmp_path, make_panel, tool):
    spec = TOOLS[tool]
    if not all(s.is_file() for s in spec["sources"]):
        pytest.skip("validationData not present")
    files = _series_files(spec["sources"], tmp_path / "load")
    before = [p.stat().st_mtime_ns for p in files]
    panel = make_panel(spec)
    try:
        (n_ok, _, _), _ = _walk(panel, files[0].parent, [p.name for p in files], "load")
        assert n_ok == len(files)
        # The last file is the one left in the panel.
        assert panel.data_loader._edit.text() == files[-1].name
    finally:
        panel.close()
    assert [p.stat().st_mtime_ns for p in files] == before


def test_waxs_series_keeps_current_peaks_and_q_range(qapp, tmp_path, make_panel):
    """Decision Q5: a file's stored peaks and Q range do not replace the setup."""
    spec = TOOLS["waxs_peakfit"]
    if not _WAXS.is_file():
        pytest.skip("testData not present")
    files = _series_files([_WAXS], tmp_path / "waxs")       # holds stored peaks
    panel = make_panel(spec)
    try:
        panel._graph.set_q_range(2.6, 2.9)
        rows = panel._get_peaks()
        rows[0]["A"]["value"] = 123.0                       # not what the file stores
        panel._apply_state({"peaks": rows})
        before = panel._get_peaks()
        (n_ok, _, _), _ = _walk(panel, files[0].parent, [files[0].name], "load")
        assert n_ok == 1
        assert panel._get_peaks() == before
        assert panel._graph.get_q_range() == pytest.approx((2.6, 2.9))
    finally:
        panel.close()


def test_data_selector_hand_off_selects_and_sorts(qapp, tmp_path, make_panel):
    """set_series_files: the Data Selector's selection, in its sort order."""
    folder = tmp_path / "handoff"
    folder.mkdir()
    for name in ("b_03.h5", "a_01.h5", "c_02.h5", "notes_04.dat"):
        (folder / name).write_bytes(b"")
    panel = make_panel(TOOLS["unified"])
    try:
        panel.set_series_files(str(folder), ["c_02.h5", "notes_04.dat"], sort_index=6)
        d = panel._series_drawer
        listed = [d.file_list.item(i).data(0x0100) for i in range(d.file_list.count())]
        assert listed == ["a_01.h5", "c_02.h5", "b_03.h5", "notes_04.dat"]   # Order ↑
        chosen = [it.data(0x0100) for it in d.file_list.selectedItems()]
        assert sorted(chosen) == ["c_02.h5", "notes_04.dat"]
        assert d.sort_combo.currentIndex() == 6
    finally:
        panel.close()


def test_drawer_toggle_returns_the_window_to_its_width(qapp, make_panel):
    """Open then close: the window ends exactly as wide as it started, whether
    or not the screen had room to widen it for the drawer."""
    panel = make_panel(TOOLS["unified"])
    try:
        panel.show()
        QApplication.processEvents()
        start = panel.width()
        panel._series_toggle.setChecked(True)
        QApplication.processEvents()
        assert not panel._series_drawer.isHidden()
        assert panel.width() >= start
        panel._series_toggle.setChecked(False)
        QApplication.processEvents()
        assert panel._series_drawer.isHidden()
        assert panel.width() == start
    finally:
        panel.close()


def test_hand_off_of_several_files_opens_the_drawer(qapp, tmp_path, make_panel):
    """A selection sent to a closed drawer would be invisible: open it for
    more than one file; leave it as it was for a single file."""
    folder = tmp_path / "open"
    folder.mkdir()
    for name in ("s_01.h5", "s_02.h5", "s_03.h5"):
        (folder / name).write_bytes(b"")
    panel = make_panel(TOOLS["unified"])
    try:
        assert not panel._series_toggle.isChecked()
        panel.set_series_files(str(folder), ["s_02.h5"], sort_index=6)
        assert not panel._series_toggle.isChecked()
        assert panel._series_drawer.isHidden()
        panel.set_series_files(str(folder), ["s_01.h5", "s_03.h5"], sort_index=6)
        assert panel._series_toggle.isChecked()
        assert not panel._series_drawer.isHidden()
    finally:
        panel.close()
