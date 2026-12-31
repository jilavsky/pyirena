"""
pyirena.io.result_kind — whether a stored result was fitted or only calculated.

A result group written by Modeling or Unified Fit normally holds a fit. On a
model-data template (:mod:`pyirena.io.model_data`), or when the user stores
the current parameters without fitting, it holds a model *calculated* from the
parameters as typed: nothing was optimised, so χ² is NaN and the residuals are
against whatever the data were (the I = 1 placeholder for templates).

The group's ``result_kind`` attribute says which. Files written before this
attribute existed hold fits, so readers default to :data:`RESULT_KIND_FITTED`.
Matilda's scattering simulator reads only Q and the model intensity, so it
works with either kind.
"""
from __future__ import annotations

import os
from collections.abc import Mapping

__all__ = [
    "RESULT_KIND_ATTR",
    "RESULT_KIND_CALCULATED",
    "RESULT_KIND_FITTED",
    "read_result_kind",
    "stored_result_kind",
]

#: Attribute on a result group (``entry/modeling_results``, ...).
RESULT_KIND_ATTR = "result_kind"
#: The parameters were optimised against the data.
RESULT_KIND_FITTED = "fitted"
#: The model was calculated from the parameters as entered; no fit ran.
RESULT_KIND_CALCULATED = "calculated"


def read_result_kind(attrs: Mapping) -> str:
    """The ``result_kind`` stored in *attrs*; ``"fitted"`` for older files."""
    raw = attrs.get(RESULT_KIND_ATTR, RESULT_KIND_FITTED)
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8", "replace")
    kind = str(raw)
    return kind if kind in (RESULT_KIND_FITTED, RESULT_KIND_CALCULATED) else RESULT_KIND_FITTED


def stored_result_kind(path: str | os.PathLike | None, group: str) -> str | None:
    """Kind of the result already stored in ``entry/<group>`` of *path*.

    Returns ``"fitted"`` or ``"calculated"``, or None when the file or the
    group does not exist or cannot be read. The GUIs use it to warn before a
    calculated model replaces a stored fit.
    """
    if path is None or not os.path.isfile(path):
        return None
    from pyirena.io.h5open import open_h5
    try:
        with open_h5(path, "r") as f:
            full = f"entry/{group}"
            if full not in f:
                return None
            return read_result_kind(f[full].attrs)
    except (OSError, ValueError):
        return None
