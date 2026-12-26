"""The Data Selector's results table: one column definition per tool.

Each tool's loader module (``io/nxcansas_<tool>.py``) defines
``results_table(results) -> (headers, rows)``: its columns for a list of
loaded results, one per file (None for a file without that tool's result).
This module only lists the tools and puts their column groups side by side,
so adding a column, or a tool, is a change in one place. It replaced
~480 lines of hand-kept column lists in the Data Selector, whose empty-row
padding (``[None] * 22``, ``4 + max_levels * 16``) had to match the headers
by hand (larger refactors, 26-12-2026).
"""

from __future__ import annotations

import importlib
import logging
import math
import os
from pathlib import Path
from typing import Iterable, Optional

log = logging.getLogger(__name__)

#: (tool key, loader module, loader function), in table order. Carbon is
#: last so the columns of the older tools keep their positions.
TABLE_TOOLS: tuple = (
    ("unified_fit", "pyirena.io.nxcansas_unified", "load_unified_fit_results"),
    ("sizes", "pyirena.io.nxcansas_sizes", "load_sizes_results"),
    ("simple_fits", "pyirena.io.nxcansas_simple_fits", "load_simple_fit_results"),
    ("waxs_peakfit", "pyirena.io.nxcansas_waxs_peakfit", "load_waxs_peakfit_results"),
    ("modeling", "pyirena.io.nxcansas_modeling", "load_modeling_results"),
    ("saxs_morph", "pyirena.io.nxcansas_saxs_morph", "load_saxs_morph_results"),
    ("carbon_fit", "pyirena.io.nxcansas_carbon_fit", "load_carbon_fit_results"),
)

#: Files whose results are read; others get empty cells.
_HDF5_EXTENSIONS = (".h5", ".hdf5", ".hdf")


def format_cell(value):
    """A table / CSV cell: floats to 6 significant digits, NaN and inf empty."""
    if value is None:
        return None
    if hasattr(value, "item") and not isinstance(value, (str, bytes)):
        try:
            value = value.item()           # numpy scalar → Python
        except (TypeError, ValueError):
            pass
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return float(f"{value:.6g}")
    return value


def _load(module_name: str, loader_name: str, path: str) -> Optional[dict]:
    try:
        loader = getattr(importlib.import_module(module_name), loader_name)
        return loader(Path(path))
    except Exception:                      # no such group, unreadable file
        log.debug("no %s result in %s", module_name, path, exc_info=True)
        return None


def tabulate(paths: Iterable[str], tools: Iterable[str]) -> tuple:
    """``(headers, rows)`` of the results table for *paths* and *tools*.

    Args:
        paths: Data files, one row each, in this order.
        tools: Tool keys of :data:`TABLE_TOOLS` to include; the table keeps
            the registry's order whatever order they are given in.

    Returns:
        ``headers`` starting with ``'filename'``, and one row per path with
        :func:`format_cell` applied.
    """
    paths = list(paths)
    wanted = set(tools)
    headers = ["filename"]
    rows = [[os.path.basename(p)] for p in paths]
    for key, module_name, loader_name in TABLE_TOOLS:
        if key not in wanted:
            continue
        results = [_load(module_name, loader_name, p)
                   if os.path.splitext(p)[1].lower() in _HDF5_EXTENSIONS else None
                   for p in paths]
        table_fn = getattr(importlib.import_module(module_name), "results_table")
        tool_headers, tool_rows = table_fn(results)
        headers += tool_headers
        for row, cells in zip(rows, tool_rows, strict=True):
            row += [format_cell(c) for c in cells]
    return headers, rows
