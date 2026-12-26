"""Data Explorer lists folders off the GUI thread (larger refactors, 26-12-2026).

On the beamline's SSHFS drive the recursive "does this subfolder hold HDF5
files?" check froze the window. It now runs in ``folder_scan.FolderScanJob``.
"""

from __future__ import annotations

import os
import time

import h5py
import pytest


def _require_qt():
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6) not available", allow_module_level=True)


_require_qt()

from pyirena.gui._qt import QApplication  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _tree(tmp_path):
    root = tmp_path / "run"
    (root / "deep" / "a" / "b").mkdir(parents=True)
    (root / "empty" / "x").mkdir(parents=True)
    (root / ".hidden").mkdir()
    for p in (root / "s_02.h5", root / "s_01.h5", root / "deep" / "a" / "b" / "far.h5",
              root / ".hidden" / "h.h5"):
        h5py.File(p, "w").close()
    (root / "notes.txt").write_text("x")
    return root


def _rows(parent):
    return [parent.child(i).text(0) for i in range(parent.childCount())]


def test_scan_lists_files_and_only_folders_with_hdf5(app, tmp_path):
    from pyirena.gui.hdf5viewer.file_tree import FileTreeWidget

    root = _tree(tmp_path)
    t = FileTreeWidget()
    try:
        t.set_folder(str(root))
        assert t.wait_for_scan(10)
        top = t._tree.invisibleRootItem()
        assert _rows(top) == ["deep", "s_01.h5", "s_02.h5"]   # folders first; no empty/.hidden
        deep = top.child(0)
        deep.setExpanded(True)
        assert t.wait_for_scan(10)
        assert _rows(deep) == ["a"]
    finally:
        t.deleteLater()


def test_set_folder_does_not_wait_for_a_slow_drive(app, tmp_path, monkeypatch):
    from pyirena.gui.hdf5viewer import folder_scan
    from pyirena.gui.hdf5viewer.file_tree import FileTreeWidget

    root = _tree(tmp_path)
    real = folder_scan.dir_has_hdf5

    def slow(path, cancelled=None):
        time.sleep(0.5)                       # one network round trip per folder
        return real(path, cancelled)

    monkeypatch.setattr(folder_scan, "dir_has_hdf5", slow)
    t = FileTreeWidget()
    try:
        start = time.monotonic()
        t.set_folder(str(root))
        assert time.monotonic() - start < 0.3      # the GUI thread is free at once
        assert t.scanning()
        assert t.wait_for_scan(10)
        assert "deep" in _rows(t._tree.invisibleRootItem())
    finally:
        t.deleteLater()


def test_a_new_folder_drops_the_old_scan(app, tmp_path):
    from pyirena.gui.hdf5viewer.file_tree import FileTreeWidget

    root = _tree(tmp_path)
    other = tmp_path / "other"
    other.mkdir()
    h5py.File(other / "only.h5", "w").close()
    t = FileTreeWidget()
    try:
        t.set_folder(str(root))
        t.set_folder(str(other))               # before the first scan reports
        assert t.wait_for_scan(10)
        QApplication.processEvents()
        assert _rows(t._tree.invisibleRootItem()) == ["only.h5"]
    finally:
        t.deleteLater()


def test_sorting_reorders_without_rescanning(app, tmp_path, monkeypatch):
    from pyirena.gui.hdf5viewer import file_tree

    root = _tree(tmp_path)
    t = file_tree.FileTreeWidget()
    try:
        t.set_folder(str(root))
        assert t.wait_for_scan(10)
        started = []
        monkeypatch.setattr(file_tree, "start_job", lambda job: started.append(job))
        t.set_sort_index(1)                    # a different sort mode
        t.set_sort_index(0)
        assert started == []                   # no new scan
        assert sorted(_rows(t._tree.invisibleRootItem())[1:]) == ["s_01.h5", "s_02.h5"]
    finally:
        t.deleteLater()


def test_dir_has_hdf5_stops_when_cancelled(tmp_path):
    from pyirena.gui.hdf5viewer.folder_scan import dir_has_hdf5

    root = _tree(tmp_path)
    assert dir_has_hdf5(os.path.join(root, "deep"))
    assert not dir_has_hdf5(os.path.join(root, "empty"))
    assert not dir_has_hdf5(os.path.join(root, "deep"), cancelled=lambda: True)
