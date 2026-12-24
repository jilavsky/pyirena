"""Replace an HDF5 result group so a failed write never loses the previous one.

Every pyIrena result writer used to delete its group (``entry/unified_fit_results``
and friends) and then fill a new one. Anything that went wrong in between — a
bad value, an exception in a conversion, a full disk — left the file with an
empty or half-written group and the previously accepted result gone.

:func:`replacing_group` builds the new group under a temporary name next to
the old one and swaps it in only when the body finished without an exception::

    with open_h5(path, "a") as f:
        with replacing_group(f, "entry/sizes_results") as grp:
            grp.attrs[...] = ...
            grp.create_dataset(...)

The swap is two link renames (old -> ``<name>__pyirena_old``, new -> name)
followed by deleting the old group. If a process dies between the two renames,
the next call to :func:`replacing_group` or :func:`recover_interrupted_swap`
for that path completes it: when both the finished new group and the old one
are present the new one is promoted (its body had completed, otherwise the
swap would not have started); when only the old one is present it is put back.

Inside the body, refer to the group only through the yielded handle — the
final name does not exist (or still holds the old result) until the swap.
"""
from __future__ import annotations

import posixpath
from contextlib import contextmanager
from typing import Iterator

import h5py

NEW_SUFFIX = "__pyirena_new"
OLD_SUFFIX = "__pyirena_old"


def recover_interrupted_swap(f: h5py.File, path: str) -> None:
    """Finish or roll back a swap of *path* that was interrupted.

    Safe to call at any time on a file open for writing; does nothing when no
    leftover temporary group exists.
    """
    new, old = path + NEW_SUFFIX, path + OLD_SUFFIX
    if path not in f:
        if new in f and old in f:
            # Interrupted between the two renames: the new group is complete.
            f.move(new, path)
        elif old in f:
            f.move(old, path)
    if old in f:
        del f[old]
    if new in f:
        # A body that raised (or a process killed mid-body) leaves an
        # incomplete new group behind; the accepted result is still at *path*.
        del f[new]


@contextmanager
def replacing_group(f: h5py.File, path: str) -> Iterator[h5py.Group]:
    """Yield a fresh group that replaces *path* only if the body succeeds.

    Args:
        f: HDF5 file open for writing (opened with ``open_h5``).
        path: Absolute path of the result group, e.g. ``"entry/sizes_results"``.
            Parent groups are created when missing.

    Yields:
        The new, empty group (under a temporary name until the body returns).

    On an exception in the body the temporary group is deleted, the exception
    propagates, and whatever was stored at *path* before is left untouched.
    """
    path = path.strip("/")
    recover_interrupted_swap(f, path)
    parent = posixpath.dirname(path)
    if parent:
        f.require_group(parent)
    new, old = path + NEW_SUFFIX, path + OLD_SUFFIX
    grp = f.create_group(new)
    try:
        yield grp
    except BaseException:
        if new in f:
            del f[new]
        raise
    if path in f:
        f.move(path, old)
    f.move(new, path)
    if old in f:
        del f[old]
