"""Background folder scanning for the Data Explorer file tree.

Listing a folder and checking each subfolder for HDF5 files (recursively)
used to run on the GUI thread. On the beamline's SSHFS drive every directory
read is a network round trip, so opening a folder with a deep tree froze the
window for seconds to minutes (year-end review, larger refactors; decided
26-12-2026). The scan now runs in a :class:`FolderScanJob`:

1. ``files_listed`` — the folder's own HDF5 files, as soon as its one
   directory listing is back, so the files appear first;
2. ``subdir_found`` — each subfolder that holds HDF5 files somewhere below,
   as its check finishes (a subfolder without any never appears);
3. ``finished_scan`` — the scan is complete (or was cancelled).

Every signal carries the generation the widget gave the job, so results of a
scan the widget has since replaced (new folder, refresh) are dropped. A job
can be cancelled between directory reads. Jobs are kept alive by this module,
not by the widget, so closing the Data Explorer mid-scan never destroys a
running QThread (which aborts the process); they are cancelled and, at
application exit, waited for briefly.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Callable, Optional

from pyirena.gui._qt import QApplication, QThread, Signal

log = logging.getLogger(__name__)

#: Extensions treated as HDF5 files.
HDF5_EXTENSIONS = {".h5", ".hdf5", ".hdf", ".nxs", ".h5xp"}

#: Jobs that are running; kept here so a closing widget cannot destroy one.
_RUNNING: set = set()
_QUIT_HOOKED = False


def is_hdf5_name(name: str) -> bool:
    return Path(name).suffix.lower() in HDF5_EXTENSIONS


def dir_has_hdf5(path: str, cancelled: Optional[Callable[[], bool]] = None) -> bool:
    """True when *path* or any folder below it holds an HDF5 file.

    Depth first, stopping at the first file found; hidden folders are
    skipped. *cancelled* is polled before every directory read.
    """
    if cancelled is not None and cancelled():
        return False
    try:
        with os.scandir(path) as it:
            entries = list(it)
    except OSError:                       # permission, vanished, network error
        log.debug("cannot list %s", path, exc_info=True)
        return False
    subdirs = []
    for entry in entries:
        try:
            if entry.is_file() and is_hdf5_name(entry.name):
                return True
            if entry.is_dir() and not entry.name.startswith("."):
                subdirs.append(entry.path)
        except OSError:
            continue
    return any(dir_has_hdf5(d, cancelled) for d in subdirs)


def list_folder(path: str) -> tuple[list[str], list[str]]:
    """``(hdf5_file_names, subfolder_names)`` of one folder (one listing)."""
    files, subdirs = [], []
    with os.scandir(path) as it:
        for entry in it:
            try:
                if entry.is_file():
                    if is_hdf5_name(entry.name):
                        files.append(entry.name)
                elif entry.is_dir() and not entry.name.startswith("."):
                    subdirs.append(entry.name)
            except OSError:
                continue
    return files, subdirs


class FolderScanJob(QThread):
    """Scan one folder off the GUI thread; see the module docstring."""

    files_listed = Signal(int, str, list)      # generation, folder, HDF5 file names
    subdir_found = Signal(int, str, str)       # generation, folder, subfolder name
    finished_scan = Signal(int, str, str)      # generation, folder, error ("" = none)

    def __init__(self, folder: str, generation: int):
        super().__init__(None)                 # no parent: see _RUNNING
        self.folder = folder
        self.generation = generation
        self._cancel = False

    def cancel(self) -> None:
        self._cancel = True

    def cancelled(self) -> bool:
        return self._cancel

    def run(self) -> None:  # noqa: D401 - QThread API
        error = ""
        try:
            files, subdirs = list_folder(self.folder)
            if self._cancel:
                return
            self.files_listed.emit(self.generation, self.folder, files)
            for name in sorted(subdirs, key=str.lower):
                if self._cancel:
                    return
                if dir_has_hdf5(os.path.join(self.folder, name), self.cancelled):
                    self.subdir_found.emit(self.generation, self.folder, name)
        except OSError as exc:
            error = f"{type(exc).__name__}: {exc}"
            log.info("cannot list %s: %s", self.folder, error)
        finally:
            self.finished_scan.emit(self.generation, self.folder, error)


def start_job(job: FolderScanJob) -> None:
    """Start *job* and keep it alive until it ends, whatever happens to its widget."""
    global _QUIT_HOOKED
    _RUNNING.add(job)
    job.finished.connect(lambda j=job: _RUNNING.discard(j))
    if not _QUIT_HOOKED:
        app = QApplication.instance()
        if app is not None:
            app.aboutToQuit.connect(_stop_all)
            _QUIT_HOOKED = True
    job.start()


def _stop_all(timeout_ms: int = 3000) -> None:
    """Cancel every running scan and wait for it (application exit)."""
    for job in list(_RUNNING):
        job.cancel()
    for job in list(_RUNNING):
        try:
            job.wait(timeout_ms)
        except RuntimeError:
            pass
