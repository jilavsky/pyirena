"""Write model-data templates as NXcanSAS files (Irena "model input").

A template is an ordinary NXcanSAS file whose intensity is the 1 cm⁻¹
placeholder from :class:`pyirena.core.model_data.ModelDataSpec`. Any pyIrena
tool opens it like measured data, calculates a model on its Q grid and saves
the result into it. A slit-smeared template carries ``dQl``, so the tools
slit-smear their models automatically.

Templates are marked with the root attribute ``pyirena_model_data`` (the
spec as JSON), so they can always be told apart from measurements:
:func:`is_model_data_file`. ``overwrite=True`` only ever replaces a file that
carries that mark — never a measured dataset.

This module is the one implementation of the file names and the writing; the
Data Selector dialog and :func:`pyirena.api.data_ops.create_model_data` both
call :func:`create_model_data_files`.
"""

from __future__ import annotations

import dataclasses
import json
import os
import re
from pathlib import Path

from pyirena.core.model_data import (
    GEOMETRIES,
    MODEL_DATA_ERROR_FRACTION,
    ModelDataSpec,
)
from pyirena.io.h5open import open_h5

__all__ = [
    "MODEL_DATA_ATTR",
    "MAX_MODEL_DATA_FILES",
    "create_model_data_files",
    "is_model_data_file",
    "plan_model_data_files",
    "read_model_data_spec",
    "write_model_data_file",
]

#: Root attribute marking a model-data template; its value is the spec as JSON.
MODEL_DATA_ATTR = "pyirena_model_data"

#: Most files one request may create (catches a typo, not a real limit).
MAX_MODEL_DATA_FILES = 100

_EXTENSION = ".h5"
_SAFE_NAME = re.compile(r"[^A-Za-z0-9._+-]+")


def _clean_base_name(base_name: str) -> str:
    """File-name stem from what the user typed: no folder, no extension, safe characters."""
    name = str(base_name or "").strip()
    if any(sep in name for sep in ("/", "\\")):
        raise ValueError(f"File name must not contain a folder (got '{base_name}').")
    if name.lower().endswith((".h5", ".hdf5", ".hdf", ".nxs")):
        name = name.rsplit(".", 1)[0]
    name = _SAFE_NAME.sub("_", name).strip("._")
    if not name:
        raise ValueError("File name is empty; type a name such as 'model_Au50nm'.")
    return name


def plan_model_data_files(
    folder: str | os.PathLike,
    base_name: str,
    spec: ModelDataSpec,
    geometry: str = "pinhole",
    n_files: int = 1,
) -> list[tuple[Path, ModelDataSpec]]:
    """The files a request would create, as ``(path, spec)`` pairs, without writing.

    Names: ``<base>.h5`` for one file, ``<base>_01.h5`` … for several. With
    ``geometry="both"`` each name gets a pinhole and a slit-smeared file,
    ``<…>_pinhole.h5`` and ``<…>_slit.h5``.

    Args:
        folder: Where the files go.
        base_name: File-name stem; an ``.h5`` extension is dropped and unsafe
            characters become ``_``.
        spec: Q grid. Its ``slit_length`` is used for slit-smeared files and
            ignored for pinhole ones.
        geometry: ``"pinhole"``, ``"slit"`` or ``"both"``.
        n_files: How many copies (one per system you want to model).

    Raises:
        ValueError: bad geometry, count, name or spec — the message says which.
    """
    if geometry not in GEOMETRIES:
        raise ValueError(
            f"geometry must be one of {', '.join(GEOMETRIES)} (got '{geometry}')."
        )
    if not 1 <= int(n_files) <= MAX_MODEL_DATA_FILES:
        raise ValueError(
            f"Number of files must be between 1 and {MAX_MODEL_DATA_FILES} (got {n_files})."
        )
    if geometry in ("slit", "both") and not spec.slit_length > 0:
        raise ValueError(
            "Slit-smeared model data need a slit length greater than 0 1/Å."
        )

    # Validate the spec as given; from_dict would quietly replace bad values
    # with defaults, and a request must fail rather than change.
    spec.validate()
    pinhole = dataclasses.replace(spec, slit_length=0.0)
    slit = dataclasses.replace(spec)

    stem = _clean_base_name(base_name)
    folder = Path(folder)
    stems = [stem] if int(n_files) == 1 else [
        f"{stem}_{i:0{max(2, len(str(n_files)))}d}" for i in range(1, int(n_files) + 1)
    ]
    plan: list[tuple[Path, ModelDataSpec]] = []
    for s in stems:
        if geometry == "pinhole":
            plan.append((folder / f"{s}{_EXTENSION}", pinhole))
        elif geometry == "slit":
            plan.append((folder / f"{s}{_EXTENSION}", slit))
        else:
            plan.append((folder / f"{s}_pinhole{_EXTENSION}", pinhole))
            plan.append((folder / f"{s}_slit{_EXTENSION}", slit))
    return plan


def read_model_data_spec(path: str | os.PathLike) -> ModelDataSpec | None:
    """The spec stored in a template, or None if *path* is not a model-data file."""
    try:
        with open_h5(Path(path), "r") as f:
            raw = f.attrs.get(MODEL_DATA_ATTR)
    except (OSError, ValueError):
        return None
    if raw is None:
        return None
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8", "replace")
    try:
        return ModelDataSpec.from_dict(json.loads(str(raw)))
    except (TypeError, ValueError):
        return None


def is_model_data_file(path: str | os.PathLike) -> bool:
    """True if *path* is a model-data template written by pyIrena."""
    return read_model_data_spec(path) is not None


def write_model_data_file(
    path: str | os.PathLike,
    spec: ModelDataSpec,
    overwrite: bool = False,
) -> Path:
    """Write one template to *path* and return the path.

    The file is written under a temporary name and moved into place only
    when complete, so a failure never leaves a half-written template.

    Raises:
        ValueError: the spec is unusable.
        FileExistsError: *path* exists and either ``overwrite`` is False or
            the existing file is not a model-data template.
    """
    from pyirena.io._nxcansas_common import append_dql
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    spec.validate()
    path = Path(path)
    _refuse_existing(path, overwrite)

    sample_name = path.stem
    note = (f"MODEL DATA, not a measurement: {spec.describe()}. "
            f"I = 1 1/cm placeholder; σ = {MODEL_DATA_ERROR_FRACTION:g} × I. "
            "Created by pyIrena to calculate models on.")
    tmp_path = path.with_name(f".{path.name}.writing.tmp")
    try:
        create_nxcansas_file(
            filepath=tmp_path,
            q=spec.q_grid(),
            intensity=spec.intensity(),
            error=spec.uncertainty(),
            sample_name=sample_name,
            metadata={
                "title": f"MODEL DATA – {sample_name}",
                "run": "model_data",
                "sample.name": sample_name,
                "model_data_note": note,
            },
            # Tell the readers where σ came from, so they do not try to
            # estimate it from a flat line.
            error_attrs={
                "uncertainty_source": "fraction",
                "uncertainty_method": "fraction",
                "uncertainty_fraction": float(MODEL_DATA_ERROR_FRACTION),
                "uncertainty_note": "Model-data placeholder, not measured.",
            },
        )
        with open_h5(tmp_path, "a") as f:
            f.attrs["file_name"] = path.name
            f.attrs[MODEL_DATA_ATTR] = json.dumps(spec.to_dict())
        append_dql(tmp_path, spec.slit_length)   # no-op for pinhole
        os.replace(tmp_path, path)
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass
    return path


def _refuse_existing(path: Path, overwrite: bool) -> None:
    if not path.exists():
        return
    if not overwrite:
        raise FileExistsError(f"'{path.name}' already exists in '{path.parent}'.")
    if not is_model_data_file(path):
        raise FileExistsError(
            f"'{path.name}' in '{path.parent}' is not a pyIrena model-data file; "
            "it is never overwritten. Choose another name."
        )


def create_model_data_files(
    folder: str | os.PathLike,
    base_name: str,
    spec: ModelDataSpec,
    geometry: str = "pinhole",
    n_files: int = 1,
    overwrite: bool = False,
) -> list[Path]:
    """Create one or more model-data templates and return their paths.

    See :func:`plan_model_data_files` for the names. Every target is checked
    before anything is written, so a refused request writes nothing. The
    folder is created if needed.

    Raises:
        ValueError: bad geometry, count, name or spec.
        FileExistsError: a target exists and is not replaceable (see
            :func:`write_model_data_file`).
    """
    plan = plan_model_data_files(folder, base_name, spec, geometry, n_files)
    for path, _spec in plan:
        _refuse_existing(path, overwrite)
    Path(folder).mkdir(parents=True, exist_ok=True)
    return [write_model_data_file(path, s, overwrite=overwrite) for path, s in plan]
