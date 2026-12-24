"""Shared save-target resolution for the control API's ``save_*`` tools.

All six fitting tools answer the same three questions before writing results:
is the target inside ``PYIRENA_DATA_ROOT``, does a file exist there to write
into, and — when saving somewhere new — how is that file seeded so it reopens
as a complete NXcanSAS file rather than a results-only stub. They used to
answer them with six copies of the same block; this module is the single copy.

The third question grew a second answer when sessions stopped always having a
file behind them. A session created by ``open_dataset_from_data`` (the remote
ZMQ service, or any script that has arrays rather than a path) has
``file_path is None``: there is nothing to copy from, so the reduced data is
written out from the session's own arrays instead. Saving such a session
without an ``output_path`` has no sensible target at all, and is refused with
``NO_SOURCE_FILE``.

An ``output_path`` that names a *different, existing* file is accepted only
when that file holds the same reduced curve the session fitted (Q, I, dI,
slit length, and dQ when the session has one, read the way the session's
data were read). That allows accumulating several analyses of one curve in
one file, and refuses with ``TARGET_DATA_MISMATCH`` to attach a fit of
sample A to sample B's file (2026 year-end review #4). A refused save
leaves the target untouched.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Tuple

import numpy as np

from pyirena.api._paths import PathSecurityError, resolve_safe
from pyirena.api.control.errors import make_error
from pyirena.api.control.session import Session


def resolve_save_target(
    session: Session, output_path: Optional[str]
) -> Tuple[Optional[Path], Optional[dict]]:
    """Resolve where a ``save_*`` tool should write, creating the file if needed.

    Parameters
    ----------
    session : Session
        The session being saved. ``session.file_path`` may be None.
    output_path : str or None
        Explicit target. None means "write back into the session's own file".

    Returns
    -------
    (target, error)
        Exactly one is not None. ``target`` is a path that exists and holds a
        complete NXcanSAS file, ready for ``save_<tool>_results`` to add a
        results group to. ``error`` is a control-API error dict.
    """
    if session.file_path is None and not output_path:
        return None, make_error(
            "This session was created from data, not from a file, so there is "
            "nothing to save back into.",
            suggestion="Pass output_path to write a new NXcanSAS file.",
            code="NO_SOURCE_FILE",
        )

    # Confine the write target to PYIRENA_DATA_ROOT (when set) for both an
    # explicit output_path and the default in-place save.
    try:
        src = resolve_safe(session.file_path, must_exist=False) if session.file_path else None
        target = resolve_safe(output_path, must_exist=False) if output_path else src
    except PathSecurityError as exc:
        return None, make_error(
            str(exc),
            suggestion="Save to a path inside PYIRENA_DATA_ROOT.",
            code="PATH_NOT_ALLOWED",
        )

    # An existing file other than the session's own must hold the same curve,
    # or the results would be stored beside someone else's data.
    if target != src and target.exists():
        mismatch = _curve_mismatch(session, target)
        if mismatch is not None:
            return None, make_error(
                f"'{target.name}' already exists and holds different data from "
                f"this session ({mismatch}). Saving there would attach this fit "
                "to another measurement; nothing was written.",
                suggestion=("Choose a new output_path, or save into the file this "
                            "session's data came from."),
                code="TARGET_DATA_MISMATCH",
            )

    # Saving to a *new* location must yield a complete, re-openable NXcanSAS
    # file — not a results-only stub. With a source file, seed it from there
    # (reduced data + metadata, stale results stripped); the original is never
    # modified. Without one, write the session's arrays out as a fresh file.
    if target != src and not target.exists():
        try:
            if src is not None:
                from pyirena.io._nxcansas_common import copy_and_strip_results
                copy_and_strip_results(src, target)
            else:
                from pyirena.io.nxcansas_unified import create_nxcansas_file
                target.parent.mkdir(parents=True, exist_ok=True)
                create_nxcansas_file(
                    filepath=target,
                    q=session.q,
                    intensity=session.intensity,
                    error=session.error,
                    dq=session.dq,
                    sample_name=session.label or target.stem,
                )
                # Slit-smeared arrays: the scalar dQl is what makes a reader
                # (and a fresh model built from this file) smear again. The
                # results group alone records it only for display.
                if session.is_slit_smeared and session.slit_length > 0:
                    from pyirena.io._nxcansas_common import append_dql
                    append_dql(target, float(session.slit_length))
        except Exception as exc:
            return None, make_error(
                f"Could not create output file '{target}': {exc}",
                suggestion="Check the source file exists and the target is writable.",
                code="SAVE_ERROR",
            )

    return target, None


def _same(a, b) -> bool:
    """Arrays equal to round-off (both None counts as equal)."""
    if a is None or b is None:
        return a is None and b is None
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    return a.shape == b.shape and bool(np.allclose(a, b, rtol=1e-9, atol=0.0,
                                                    equal_nan=True))


def _curve_mismatch(session: Session, target: Path) -> Optional[str]:
    """Why *target*'s curve is not the session's, or None when it is the same.

    The target is read as ``open_dataset`` reads a file, with the slit-smeared
    twin preferred when the session holds slit-smeared data, so the compared
    curve is the entry a later ``open_dataset`` of the target would return.
    """
    from pyirena.io.hdf5 import readGenericNXcanSAS
    try:
        data = readGenericNXcanSAS(str(target.parent), target.name,
                                   prefer_slit_smeared=bool(session.is_slit_smeared))
    except Exception as exc:
        return f"its data could not be read: {exc}"
    if data is None or data.get('Q') is None or data.get('Intensity') is None:
        return "it holds no readable SAS curve"
    if not _same(session.q, data['Q']):
        return "different Q values"
    if not _same(session.intensity, data['Intensity']):
        return "different intensities"
    if not _same(session.error, data.get('Error')):
        return "different uncertainties"
    sl_s = float(session.slit_length or 0.0) if session.is_slit_smeared else 0.0
    sl_t = float(data.get('slit_length') or 0.0)
    if not np.isclose(sl_s, sl_t, rtol=1e-9, atol=0.0):
        return f"slit length {sl_s:g} vs {sl_t:g} 1/A"
    if session.dq is not None and not _same(session.dq, data.get('dQ')):
        return "different Q resolution"
    return None
