"""Paths on a drive that cannot resolve them must still work.

The beamline's Z: drive is a FUSE mount (SSHFS through WinFsp) whose driver
does not implement GetFinalPathNameByHandleW. Path.resolve() and
os.path.realpath() raise WinError 1005 for every path on it, while stat,
listdir, open and h5py work. The MCP tools (list_files, summarize_folder,
inspect_file, read_metadata) failed there before pyirena.io.paths existed.

These tests simulate the drive by making Path.resolve and os.path.realpath
raise, then run the public entry points that used to call them.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from pyirena.io.paths import resolve_path

SCRIPTING = Path(__file__).resolve().parents[2] / "testData" / "Scripting"
SAMPLE = SCRIPTING / "SizeDis_PP15.h5"


@pytest.fixture
def fuse_drive(monkeypatch, tmp_path):
    """Make path resolution fail the way it does on the FUSE drive.

    Depends on tmp_path so pytest creates (and resolves) it first.
    """

    def _fail(*_args, **_kwargs):
        raise OSError(22, "The volume does not contain a recognized file system")

    monkeypatch.setattr(Path, "resolve", _fail)
    monkeypatch.setattr(os.path, "realpath", _fail)


@pytest.fixture
def data_folder(tmp_path):
    if not SAMPLE.is_file():
        pytest.skip("testData/Scripting/SizeDis_PP15.h5 not available")
    shutil.copy(SAMPLE, tmp_path / SAMPLE.name)
    return tmp_path


def test_resolve_path_resolves_when_possible(tmp_path):
    assert resolve_path(tmp_path / "a" / ".." / "b") == (tmp_path / "b").resolve()


def test_resolve_path_falls_back_to_abspath(fuse_drive, tmp_path):
    out = resolve_path(tmp_path / "a" / ".." / "b")
    assert out == Path(os.path.abspath(tmp_path / "b"))
    assert out.is_absolute()


def test_mcp_discovery_tools_on_fuse_drive(fuse_drive, data_folder):
    from pyirena.api.data import read_metadata
    from pyirena.api.discovery import inspect_file, list_files, summarize_folder

    files = list_files(str(data_folder))
    assert [f["name"] for f in files] == [SAMPLE.name]
    assert summarize_folder(str(data_folder))["n_files"] == 1
    target = str(data_folder / SAMPLE.name)
    assert inspect_file(target)["name"] == SAMPLE.name
    assert read_metadata(target)["found"] is True


def test_data_root_confinement_on_fuse_drive(fuse_drive, data_folder, monkeypatch):
    from pyirena.api._paths import PathSecurityError, resolve_safe

    monkeypatch.setenv("PYIRENA_DATA_ROOT", str(data_folder))
    assert resolve_safe(SAMPLE.name).name == SAMPLE.name
    with pytest.raises(PathSecurityError):
        resolve_safe(str(data_folder / ".." / "elsewhere"), must_exist=False)


def test_scattering_discovery_on_fuse_drive(fuse_drive, data_folder):
    from pyirena.io.scattering import discover_scattering, load_scattering

    locations = discover_scattering(data_folder / SAMPLE.name)
    assert locations
    assert load_scattering(locations[0]).q.size > 0


def test_file_drop_on_fuse_drive(data_folder, monkeypatch):
    # Import first: PySide6 resolves its own install folder at import time.
    file_drop = pytest.importorskip("pyirena.gui.file_drop")

    def _fail(*_args, **_kwargs):
        raise OSError(22, "The volume does not contain a recognized file system")

    monkeypatch.setattr(Path, "resolve", _fail)
    dropped = file_drop.collect_dropped_paths([str(data_folder)], [".h5"])
    assert [os.path.basename(p) for p in dropped] == [SAMPLE.name]
