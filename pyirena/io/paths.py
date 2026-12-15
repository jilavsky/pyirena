"""Path resolution that survives file systems which cannot report a final path.

At the APS beamline the data drive (``Z:``) is a FUSE mount (SSHFS through
WinFsp). Windows reports it as a local fixed disk, but the driver does not
implement ``GetFinalPathNameByHandleW``: every call fails with
``WinError 1005`` ("The volume does not contain a recognized file system").
Python uses that API in ``Path.resolve()`` and ``os.path.realpath()``, and
3.10+ re-raises error 1005 even in non-strict mode, so both fail for every
path on the drive, including ``Z:\\`` itself. ``stat``, ``listdir``, ``open``
and h5py all work there.

Use :func:`resolve_path` instead of ``Path.resolve()`` for any user data path.
It returns the fully resolved path where the file system supports that, and
otherwise the normalised absolute path (``os.path.abspath``: ``..`` collapsed,
symlinks not followed). The same drive also breaks HDF5 file identity; see
:mod:`pyirena.io.h5open`.
"""

from __future__ import annotations

import os
from pathlib import Path


def resolve_path(path: str | os.PathLike) -> Path:
    """Return *path* as an absolute Path, resolving symlinks when possible.

    Args:
        path: File or folder path. ``~`` is not expanded; call
            ``expanduser()`` first if the path may contain it.

    Returns:
        ``Path(path).resolve()`` when the file system supports it, else
        ``Path(os.path.abspath(path))``.
    """
    p = Path(path)
    try:
        return p.resolve()
    except OSError:
        return Path(os.path.abspath(p))
