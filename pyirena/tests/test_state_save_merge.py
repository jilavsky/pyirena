"""Review #39: one tool's save must not revert another tool's settings.

Every panel owns a :class:`StateManager`. ``save`` used to write the whole
dictionary, so whichever panel saved last put its start-up copy of every other
section back on disk — closing a fitting panel reverted the text-import Q unit
just chosen in the Data Selector (a factor of 10 in Q for the next text file).
The write was also not atomic, and an unreadable file was replaced by defaults.
Plus #45: per-user files that ignored ``$PYIRENA_STATE_DIR``.
"""

from __future__ import annotations

import json

import numpy as np

from pyirena.state.state_manager import StateManager


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def test_save_keeps_another_managers_newer_setting(tmp_path):
    f = tmp_path / "state.json"
    StateManager(f).save()

    fitting_panel = StateManager(f)        # opened first, holds old copy
    selector = StateManager(f)
    selector.set("data_selector", "q_unit", "1/nm")
    selector.save()

    fitting_panel.set("sizes", "n_bins", 77)
    fitting_panel.save()                   # closing the fitting panel

    disk = _read(f)
    assert disk["data_selector"]["q_unit"] == "1/nm"
    assert disk["sizes"]["n_bins"] == 77
    # The saving manager now also sees the newer value.
    assert fitting_panel.get("data_selector", "q_unit") == "1/nm"


def test_two_managers_changing_different_keys_of_one_section(tmp_path):
    f = tmp_path / "state.json"
    StateManager(f).save()
    a, b = StateManager(f), StateManager(f)
    a.set("data_selector", "q_unit", "1/nm")
    b.set("data_selector", "error_fraction", 0.02)
    a.save()
    b.save()
    disk = _read(f)["data_selector"]
    assert disk["q_unit"] == "1/nm"
    assert disk["error_fraction"] == 0.02


def test_own_change_wins_and_removed_key_is_removed(tmp_path):
    f = tmp_path / "state.json"
    sm = StateManager(f)
    sm.set("sizes", "custom_key", 1)
    sm.save()

    other = StateManager(f)
    sm.set("sizes", "n_bins", 33)
    sm.save()
    other.set("sizes", "n_bins", 44)       # later edit of the same key wins
    del other.state["sizes"]["custom_key"]
    other.save()
    disk = _read(f)["sizes"]
    assert disk["n_bins"] == 44
    assert "custom_key" not in disk


def test_section_reference_held_by_panel_stays_live(tmp_path):
    f = tmp_path / "state.json"
    sm = StateManager(f)
    section = sm.get("sizes")
    StateManager(f).save()
    sm.save()
    section["n_bins"] = 55                 # panel mutates the dict it holds
    sm.save()
    assert _read(f)["sizes"]["n_bins"] == 55


def test_numpy_values_save_and_failure_leaves_file_intact(tmp_path):
    f = tmp_path / "state.json"
    sm = StateManager(f)
    sm.set("sizes", "n_bins", np.int64(64))
    sm.set("sizes", "contrast", np.float32(2.5))
    assert sm.save()
    assert _read(f)["sizes"]["n_bins"] == 64

    before = f.read_text(encoding="utf-8")
    sm.set("sizes", "bad", object())       # not serialisable
    assert sm.save() is False
    assert f.read_text(encoding="utf-8") == before
    assert not list(tmp_path.glob("*.tmp"))


def test_damaged_file_is_kept_not_overwritten(tmp_path):
    f = tmp_path / "state.json"
    damaged = '{"data_selector": {"q_unit": "1/nm", '
    f.write_text(damaged, encoding="utf-8")

    sm = StateManager(f)
    assert sm.damaged_file is not None
    assert sm.damaged_file.read_text(encoding="utf-8") == damaged
    assert sm.get("data_selector", "q_unit") == "1/A"   # defaults in use
    sm.save()
    assert sm.damaged_file.read_text(encoding="utf-8") == damaged
    assert _read(f)["data_selector"]["q_unit"] == "1/A"


def test_migrations_still_reach_disk(tmp_path):
    f = tmp_path / "state.json"
    f.write_text(json.dumps({"saxs_morph": {"voxel_size_fit": 3}}), encoding="utf-8")
    StateManager(f).save()
    assert "voxel_size_fit" not in _read(f)["saxs_morph"]


def test_per_user_files_follow_state_dir(tmp_path, monkeypatch):
    from pyirena.io import contrast_io
    from pyirena.logging_setup import get_log_dir
    from pyirena.state.state_manager import STATE_DIR_ENV_VAR

    monkeypatch.setenv(STATE_DIR_ENV_VAR, str(tmp_path))
    assert contrast_io.default_library_path() == tmp_path / "contrast_compounds.h5"
    assert contrast_io.DEFAULT_LIBRARY_PATH == tmp_path / "contrast_compounds.h5"
    assert get_log_dir() == tmp_path / "logs"
