"""
pyirena/io/h5xp_extractor.py — Extract pyirena results from NXcanSAS HDF5
files and write them into an Igor Pro h5xp packed experiment.

This is the bridge between the pyirena HDF5 world and Igor Pro.  It reads
I(Q) data and every recognised result group present in a source file, then
calls :mod:`pyirena.io.h5xp_writer` to populate the h5xp.

Typical usage
-------------
Single file::

    from pyirena.io.h5xp_writer import create_h5xp, open_h5xp
    from pyirena.io.h5xp_extractor import extract_file_to_h5xp

    with create_h5xp("results.h5xp") as f:
        info = extract_file_to_h5xp("sample1.h5", f)
        print(info)

Batch (multiple files → one h5xp, also builds Results table)::

    from pyirena.io.h5xp_extractor import batch_extract_to_h5xp

    batch_extract_to_h5xp(["s1.h5", "s2.h5"], "batch.h5xp",
                           tools=["unified_fit", "size_distribution"])

Folder name in Igor
-------------------
Each source file becomes one subfolder inside ``Packed Data/SAXS/`` (or
``WAXS/``).  The folder name defaults to the file stem (no extension), but
can be overridden.  Igor names must not contain colons, semicolons or
quotes; those (and path separators) are replaced with ``_``.  In a batch,
two files with the same stem (from different folders) get ``_2``, ``_3`` …
appended in input order; Igor names are case-insensitive, so ``A`` and
``a`` count as the same name.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from pyirena.io._nxcansas_common import read_number_dist
from pyirena.io.h5open import open_h5
from pyirena.io.h5xp_writer import (
    create_h5xp,
    igor_notebook_name,
    open_h5xp,
    write_iq_data,
    write_notebook,
    write_result_wave,
    write_results_table,
)
from pyirena.io.igor_names import SIMPLE_FIT_MODEL_WAVE
from pyirena.io.schema import TOOL_REGISTRY

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Filename metadata parser
# ---------------------------------------------------------------------------

# Recognised patterns (all case-insensitive, value must be preceded by "_"):
#   temperature : _20degC   _20C      (°C; negative values allowed: _-10degC)
#   time        : _34min    _3456sec  (minutes / seconds; stored separately)
#   pressure    : _34psi              (PSI)
#
# Pattern rule: the numeric token ends at a letter, and the unit keyword must
# be followed by "_", ".", or end-of-string so we don't match sub-strings
# (e.g. "_3cm" must not match as Celsius).

_RE_DEGC  = re.compile(r'_(-?\d+(?:\.\d+)?)degC(?=_|\.|$)',      re.IGNORECASE)
_RE_C     = re.compile(r'_(-?\d+(?:\.\d+)?)C(?=_|\.|$)',         re.IGNORECASE)
_RE_MIN   = re.compile(r'_(\d+(?:\.\d+)?)min(?=_|\.|$)',         re.IGNORECASE)
_RE_SEC   = re.compile(r'_(\d+(?:\.\d+)?)sec(?=_|\.|$)',         re.IGNORECASE)
_RE_PSI   = re.compile(r'_(\d+(?:\.\d+)?)psi(?=_|\.|$)',         re.IGNORECASE)


def _parse_filename_metadata(stem: str) -> dict[str, float]:
    """Extract encoded metadata from a filename stem.

    Returns a dict with zero or more of these float keys:

    * ``Temperature_C``  — heater temperature in °C
    * ``Time_min``       — elapsed time in minutes
    * ``Time_sec``       — elapsed time in seconds (kept separately so users
                           can choose their preferred x-axis unit)
    * ``Pressure_psi``   — pressure in PSI

    Missing quantities are absent from the returned dict (not NaN), so callers
    can decide whether to write those waves at all.
    """
    result: dict[str, float] = {}

    # Temperature — try degC first, then bare C (stricter word-boundary)
    m = _RE_DEGC.search(stem)
    if m:
        result["Temperature_C"] = float(m.group(1))
    else:
        m = _RE_C.search(stem)
        if m:
            result["Temperature_C"] = float(m.group(1))

    # Time in minutes
    m = _RE_MIN.search(stem)
    if m:
        result["Time_min"] = float(m.group(1))

    # Time in seconds (stored as seconds; also compute minutes for convenience)
    m = _RE_SEC.search(stem)
    if m:
        result["Time_sec"] = float(m.group(1))
        # Only fill Time_min from seconds if no explicit _Xmin token found
        if "Time_min" not in result:
            result["Time_min"] = round(float(m.group(1)) / 60.0, 6)

    # Pressure in PSI
    m = _RE_PSI.search(stem)
    if m:
        result["Pressure_psi"] = float(m.group(1))

    return result


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Suffix convention for Results-table waves that come from numbered sub-groups.
# These must produce unique, Igor-legal wave names.
_SUBGROUP_SUFFIX: dict[str, str] = {
    "unified_fit":  "L",   # Rg_L1, G_L1, B_L1, P_L1, …
    "waxs_peakfit": "P",   # peak_Q0_P1, peak_A_P1, …
    "modeling":     "",    # pop_Rg_1, pop_G_1, …
    "fractals":     "",    # agg_Z_1, agg_df_1, …
}


def _subgroup_result_key(tool_key: str, sc_key: str, n: int) -> str:
    """Build the Results-table wave name for a per-subgroup scalar."""
    suffix = _SUBGROUP_SUFFIX.get(tool_key, "")
    if suffix:
        return f"{sc_key}_{suffix}{n}"   # e.g. Rg_L1, peak_Q0_P1
    return f"{sc_key}_{n}"              # e.g. pop_Rg_1, agg_Z_1


def _safe_str(val: Any) -> str:
    """Decode bytes or numpy string scalar to plain str."""
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace")
    if isinstance(val, np.ndarray):
        val = val.flat[0]
        if isinstance(val, (bytes, np.bytes_)):
            return val.decode("utf-8", errors="replace")
    return str(val)


def _scalar(grp: h5py.Group, path: str, default: float = float("nan")) -> float:
    """Read a scalar from *grp*: tries dataset first, then group attribute.

    *path* is treated as a simple name (no slash) for the attribute lookup;
    nested paths (e.g. ``"params/Rg"``) only match datasets.
    """
    # Try as a dataset (new format)
    try:
        return float(grp[path][()])
    except (KeyError, TypeError, ValueError):
        pass
    # Fall back to a group attribute (old format, e.g. background/chi_squared on group)
    if "/" not in path:
        try:
            return float(grp.attrs[path])
        except (KeyError, TypeError, ValueError):
            pass
    return default


def _array(grp: h5py.Group, path: str) -> np.ndarray | None:
    """Read an array dataset; return None if absent."""
    if path in grp:
        return np.asarray(grp[path][:], dtype=np.float64)
    return None


# Characters Igor does not allow in liberal object names, plus path separators.
_IGOR_ILLEGAL_NAME_CHARS = re.compile(r'[:;"\'/\\\x00-\x1f]')


def _igor_folder_name(stem: str) -> str:
    """Make a stem safe for use as an Igor data-folder name."""
    return _IGOR_ILLEGAL_NAME_CHARS.sub("_", stem) or "_"


def _unique_folder_names(stems: list[str]) -> list[str]:
    """Igor-safe folder names for *stems*, made unique in input order.

    The first file keeps its name; a later file whose name matches an earlier
    one (case-insensitively, as Igor compares names) gets ``_2``, ``_3`` …
    """
    used: set[str] = set()
    names: list[str] = []
    for stem in stems:
        base = _igor_folder_name(stem)
        name, k = base, 2
        while name.lower() in used:
            name = f"{base}_{k}"
            k += 1
        used.add(name.lower())
        names.append(name)
    return names


def _numbered_subgroups(grp: h5py.Group, prefix: str) -> list[tuple[int, str]]:
    """Every ``<prefix><number>`` child group of *grp*, sorted by number.

    Gaps are allowed: a Modeling file that stores only ``pop_02`` returns
    ``[(2, "pop_02")]``.  Counting up from 1 and stopping at the first missing
    number would export nothing for such a file.
    """
    pattern = re.compile(re.escape(prefix) + r"(\d+)$")
    found = []
    for name, item in grp.items():
        m = pattern.match(name)
        if m and isinstance(item, h5py.Group):
            found.append((int(m.group(1)), name))
    return sorted(found)


# ---------------------------------------------------------------------------
# NXcanSAS I(Q) reader
# ---------------------------------------------------------------------------

def _read_iq(source: h5py.File) -> dict[str, np.ndarray | None]:
    """Read the file's primary I(Q) curve with the main reader's rule.

    The curve is the one every pyIrena tool loads: the NXcanSAS ``@default``
    dataset, slit-smeared ``_SMR`` copies skipped
    (:func:`pyirena.io.hdf5.primary_sasdata_path`), read by
    :func:`pyirena.io.hdf5._read_one_sasdata` so ``signal``/``I_axes``/
    ``uncertainties`` pointers and Q units are honoured.  Q is in 1/Å.

    Returns a dict with keys: Q, I, error (may be None), dq (may be None).
    Raises ValueError if the file has no SAS data group.
    """
    from pyirena.io.hdf5 import _read_one_sasdata, primary_sasdata_path

    data_path = primary_sasdata_path(source)
    if data_path is None:
        raise ValueError("No SASdata group found in file")
    data = _read_one_sasdata(source, data_path)

    def _arr(v):
        return None if v is None else np.asarray(v, dtype=np.float64)

    return {"Q": _arr(data["Q"]), "I": _arr(data["Intensity"]),
            "error": _arr(data["Error"]), "dq": _arr(data["dQ"])}


# ---------------------------------------------------------------------------
# Metadata reader
# ---------------------------------------------------------------------------

_HPLANCK_EV_ANG = 12398.4   # h·c in eV·Å  (so E[keV] = 12.3984 / λ[Å])


def _read_group_scalars(grp: h5py.Group, prefix: str, out: dict[str, Any],
                        max_depth: int = 2) -> None:
    """Recursively collect all scalar datasets from *grp* into *out*.

    Keys are built as ``prefix + dataset_name`` (groups deepen the prefix with
    ``prefix + group_name + "_"``).  Only scalars (shape == () or (1,)) and
    short strings are collected; longer arrays are skipped.
    """
    for name, item in grp.items():
        key = prefix + name
        if isinstance(item, h5py.Dataset):
            if item.shape == () or item.shape == (1,):
                v = item[()]
                if isinstance(v, np.ndarray):
                    v = v.flat[0]
                if isinstance(v, (bytes, np.bytes_)):
                    s = v.decode("utf-8", errors="replace").strip()
                    if s:
                        out[key] = s
                elif isinstance(v, (int, float, np.integer, np.floating)):
                    out[key] = float(v)
                elif isinstance(v, str) and v.strip():
                    out[key] = v.strip()
        elif isinstance(item, h5py.Group) and max_depth > 0:
            _read_group_scalars(item, key + "_", out, max_depth - 1)


def _read_metadata(source: h5py.File, folder_name: str) -> dict[str, Any]:
    """Collect comprehensive wave-note metadata from a NXcanSAS entry group.

    Reads all scalar datasets from entry-level, sample/, instrument/ (depth 2)
    and computes X-ray energy from wavelength when available.
    """
    meta: dict[str, Any] = {"IgorFolder": folder_name}
    entry = source.get("entry")
    if entry is None:
        return meta

    # ── Top-level entry scalars ──────────────────────────────────────────────
    for key, path in [
        ("Title",       "title"),
        ("StartTime",   "start_time"),
        ("EndTime",     "end_time"),
        ("Definition",  "definition"),
        ("RunCycle",    "run_cycle"),
    ]:
        ds = entry.get(path)
        if ds is not None and ds.shape in ((), (1,)):
            v = ds[()]
            s = _safe_str(v).strip()
            if s:
                meta[key] = s

    # ── Sample group ─────────────────────────────────────────────────────────
    sample = entry.get("sample")
    if sample is not None:
        _read_group_scalars(sample, "sample_", meta, max_depth=1)
        # Friendly aliases so the most-used fields have clean names too
        for alias, raw_key in [
            ("SampleName",        "sample_name"),
            ("SampleDescription", "sample_description"),
        ]:
            if raw_key in meta and alias not in meta:
                meta[alias] = meta[raw_key]

    # ── Instrument group (depth 2: sub-groups are source/beam/detector/…) ───
    instrument = entry.get("instrument")
    if instrument is not None:
        _read_group_scalars(instrument, "instrument_", meta, max_depth=2)

    # ── Wavelength / energy ──────────────────────────────────────────────────
    # Check common NXcanSAS wavelength paths; compute energy in keV.
    wl: float | None = None
    for wl_path in (
        "instrument/beam/incident_wavelength",
        "instrument/monochromator/wavelength",
        "instrument/source/wavelength",
    ):
        ds = entry.get(wl_path)
        if ds is not None and ds.shape in ((), (1,)):
            v = ds[()]
            if isinstance(v, np.ndarray):
                v = float(v.flat[0])
            if isinstance(v, (int, float, np.integer, np.floating)) and float(v) > 0:
                wl = float(v)
                break
    if wl is not None:
        meta["Wavelength_A"]  = round(wl, 6)
        meta["Energy_keV"]    = round(_HPLANCK_EV_ANG / wl / 1000.0, 4)

    return meta


# ---------------------------------------------------------------------------
# Per-tool extraction functions
# ---------------------------------------------------------------------------

def _extract_unified_fit(grp: h5py.Group, h5xp: h5py.File,
                          folder: str, category: str) -> bool:
    """Write UnifiedFitIntensity wave from unified_fit_results group."""
    q_model = _array(grp, "Q")
    I_model = _array(grp, "intensity_model")
    if q_model is None or I_model is None:
        return False

    # Collect scalars for wave note
    params: dict[str, Any] = {
        "chi_squared": _scalar(grp, "chi_squared"),
        "background":  _scalar(grp, "background"),
    }
    # Per-level parameters (new format: scalar datasets; old format: group attrs)
    for n, sg_name in _numbered_subgroups(grp, "level_"):
        lg = grp[sg_name]
        for pname in ("Rg", "G", "B", "P", "ETA", "PACK", "RgCutoff",
                      "Sv", "Invariant"):
            v = _scalar(lg, pname)   # _scalar already tries attrs as fallback
            if np.isnan(v) and pname == "RgCutoff":
                v = _scalar(lg, "RgCO")  # api save_fit before 2026-11-16
            if not np.isnan(v):
                params[f"{pname}_L{n}"] = v

    write_result_wave(h5xp, folder, "UnifiedFitIntensity",
                      q_model, I_model, params, category)
    return True


def _per_diameter(r_grid: np.ndarray, y: np.ndarray,
                  is_density: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Radius-based distribution → the diameter-based one Igor's wave names hold.

    pyIrena stores distributions against radius (per Å of radius). Igor's
    ``SizesDistDiameter`` / ``ModelingDia_Pop{n}`` hold D = 2r, and its
    distributions are per Å of diameter (Irena divides by the bin width in
    diameter), so ∫ y dD is still the volume fraction. With dD = 2 dr a
    density halves. Cumulative values (``is_density=False``) do not change.
    """
    x = 2.0 * np.asarray(r_grid, dtype=float)
    y = np.asarray(y, dtype=float)
    return x, (0.5 * y if is_density else y)


def _extract_size_distribution(grp: h5py.Group, h5xp: h5py.File,
                                 folder: str, category: str) -> bool:
    """Write SizesFitIntensity, SizesVolumeDistribution, SizesNumberDistribution."""
    wrote_any = False

    params: dict[str, Any] = {
        "chi_squared":     _scalar(grp, "chi_squared"),
        "volume_fraction": _scalar(grp, "volume_fraction"),
        "Rg":              _scalar(grp, "rg"),
        # Igor Irena's own "Rg" is this volume-weighted RMS radius.
        "RmsRadiusVol":    _scalar(grp, "r_rms_volume"),
        "q_power":         _scalar(grp, "q_power"),
    }
    if "rg_definition" not in grp.attrs:
        # File before 1.5.0: its 'rg' is the volume-weighted RMS radius.
        params["RmsRadiusVol"] = params["Rg"]
        params["Rg"] = float("nan")
    sp_surf = _scalar(grp, "specific_surface")
    if not np.isnan(sp_surf):
        params["specific_surface_invA"] = sp_surf

    q_model = _array(grp, "Q")
    I_model = _array(grp, "intensity_model")
    if q_model is not None and I_model is not None:
        write_result_wave(h5xp, folder, "SizesFitIntensity",
                          q_model, I_model, params, category)
        wrote_any = True

    r_grid = _array(grp, "r_grid")
    if r_grid is not None:
        for ds_name, igor_name in [
            ("distribution",   "SizesVolumeDistribution"),
            ("number_dist",    "SizesNumberDistribution"),
            ("cumul_vol_dist", "CumulativeSizeDist"),
        ]:
            y = (read_number_dist(grp, ds_name) if ds_name == "number_dist"
                 else _array(grp, ds_name))
            if y is not None:
                # Igor's waves are per diameter (review 52: radius was
                # written under SizesDistDiameter, so sizes were off by 2).
                x_d, y_d = _per_diameter(r_grid, y,
                                         is_density=(ds_name != "cumul_vol_dist"))
                write_result_wave(h5xp, folder, igor_name,
                                  x_d, y_d, params, category)
                wrote_any = True

    return wrote_any


def _waxs_recompute_peak_area(pk_grp, with_std: bool):
    """Fallback peak-area computation for HDF5 files written before the
    ``area`` / ``area_std`` datasets were added to ``peak_NN/``.

    Mirrors the same logic in ``pyirena.gui.hdf5viewer.pyirena_readers`` so
    the Igor Results table and the HDF5 Viewer's Collect Values stay in
    lock-step on old files.  Returns float or None.
    """
    try:
        from pyirena.core.waxs_peakfit import peak_area, peak_area_std
        shape = str(pk_grp.attrs.get("shape", "Gauss"))
        if isinstance(shape, bytes):
            shape = shape.decode("utf-8", errors="ignore")
        params: dict = {}
        if "params" in pk_grp:
            for pn in ("A", "Q0", "FWHM", "FWHM_L", "eta"):
                if pn in pk_grp["params"]:
                    params[pn] = float(pk_grp["params"][pn][()])
        params_std: dict = {}
        if "params_std" in pk_grp:
            for pn, ds in pk_grp["params_std"].items():
                try:
                    params_std[pn] = float(ds[()])
                except Exception:
                    log.debug("Could not read params_std[%s]", pn, exc_info=True)
        if with_std:
            return float(peak_area_std(shape, params, params_std))
        return float(peak_area(shape, params))
    except Exception:
        return None


def _extract_waxs_peakfit(grp: h5py.Group, h5xp: h5py.File,
                           folder: str, category: str) -> bool:
    """Write SADModelIntensity and per-peak SADModelIntPeak{n} waves."""
    wrote_any = False

    params_global: dict[str, Any] = {
        "chi_squared":         _scalar(grp, "chi_squared"),
        "reduced_chi_squared": _scalar(grp, "reduced_chi_squared"),
    }

    q_fit = _array(grp, "Q")
    I_fit = _array(grp, "I_fit")
    if q_fit is not None and I_fit is not None:
        write_result_wave(h5xp, folder, "SADModelIntensity",
                          q_fit, I_fit, params_global, category)
        wrote_any = True

    # Per-peak waves
    for n, sg_name in _numbered_subgroups(grp, "peak_"):
        pk = grp[sg_name]
        q_pk = _array(pk, "Q_peak")
        I_pk = _array(pk, "I_peak")
        if q_pk is not None and I_pk is not None:
            pk_params: dict[str, Any] = dict(params_global)
            pk_params["peak_n"] = n
            # Peak fit parameters
            if "params" in pk:
                for pname in ("Q0", "A", "FWHM", "FWHM_L", "eta"):
                    v = _scalar(pk["params"], pname)
                    if not np.isnan(v):
                        pk_params[pname] = v
            # Derived: integral under the peak profile.  Stored directly on
            # the peak group (not inside params/).  Falls back to recompute
            # from params for older HDF5 files that predate the dataset.
            area_v = _scalar(pk, "area")
            if np.isnan(area_v):
                area_v = _waxs_recompute_peak_area(pk, with_std=False)
            if area_v is not None and np.isfinite(area_v):
                pk_params["Area"] = float(area_v)
            area_s = _scalar(pk, "area_std")
            if np.isnan(area_s):
                area_s = _waxs_recompute_peak_area(pk, with_std=True)
            if area_s is not None and np.isfinite(area_s):
                pk_params["Area_err"] = float(area_s)
            write_result_wave(h5xp, folder, f"SADModelIntPeak{n}",
                              q_pk, I_pk, pk_params, category)
            wrote_any = True

    return wrote_any


def _extract_simple_fits(grp: h5py.Group, h5xp: h5py.File,
                          folder: str, category: str) -> bool:
    """Write model wave with model-dependent Igor name."""
    q_model = _array(grp, "Q")
    I_model = _array(grp, "I_model")
    if q_model is None or I_model is None:
        return False

    model_name = _safe_str(grp.attrs.get("model", b""))
    igor_name  = SIMPLE_FIT_MODEL_WAVE.get(model_name, "SimFitUnknownI")

    params: dict[str, Any] = {
        "model":               model_name,
        "chi_squared":         _scalar(grp, "chi_squared"),
        "reduced_chi_squared": _scalar(grp, "reduced_chi_squared"),
    }
    if "params" in grp:
        for name, ds in grp["params"].items():
            if isinstance(ds, h5py.Dataset) and ds.shape == ():
                params[name] = float(ds[()])
    # Derived quantities (Invariant, VolumeFraction, QmaxUsed, Thickness, …)
    if "derived" in grp:
        for name, ds in grp["derived"].items():
            if isinstance(ds, h5py.Dataset) and ds.shape == ():
                params[name] = float(ds[()])

    write_result_wave(h5xp, folder, igor_name, q_model, I_model, params, category)

    # Invariant running integral (calculation models) as its own wave pair
    q_int = _array(grp, "Q_integral")
    run_int = _array(grp, "running_integral")
    if q_int is not None and run_int is not None:
        write_result_wave(h5xp, folder, "SimFitInvariantIntegral",
                          q_int, run_int, params, category)

    return True


def _extract_carbon_fit(grp: h5py.Group, h5xp: h5py.File,
                        folder: str, category: str) -> bool:
    """Write the total Carbon model curve plus its three components.

    All four share one wave note carrying every fitted parameter *and* every
    derived quantity — in Igor the wave note is where a user reads the numbers
    off a curve, and for this tool the numbers that matter (surface areas,
    pore widths, stack height) are derived rather than fitted.  Igor wave names
    cannot contain a dot, so the model's dotted parameter keys become
    underscores, exactly as they are stored in HDF5.
    """
    q = _array(grp, "Q")
    I_model = _array(grp, "I_model")
    if q is None or I_model is None:
        return False

    params: dict[str, Any] = {
        "saxs_mode":           _safe_str(grp.attrs.get("saxs_mode", b"")),
        "waxs_envelope":       _safe_str(grp.attrs.get("waxs_envelope", b"")),
        "formula":             _safe_str(grp.attrs.get("formula", b"")),
        "chi_squared":         _scalar(grp, "chi_squared"),
        "reduced_chi_squared": _scalar(grp, "reduced_chi_squared"),
    }
    for sub in ("params", "derived"):
        if sub not in grp:
            continue
        for name, ds in grp[sub].items():
            if isinstance(ds, h5py.Dataset) and ds.shape == ():
                params[str(name)] = float(ds[()])

    wrote_any = False
    for dataset, igor_name in (("I_model", "CarbonModelI"),
                               ("I_porod", "CarbonPorodI"),
                               ("I_mp", "CarbonMicroporeI"),
                               ("I_waxs", "CarbonWAXSI")):
        y = _array(grp, dataset)
        if y is None:
            continue
        write_result_wave(h5xp, folder, igor_name, q, y, params, category)
        wrote_any = True
    return wrote_any


def _extract_modeling(grp: h5py.Group, h5xp: h5py.File,
                       folder: str, category: str) -> bool:
    """Write ModelingIntensity and per-population distribution waves."""
    wrote_any = False

    params_global: dict[str, Any] = {
        "chi_squared":         _scalar(grp, "chi_squared"),
        "reduced_chi_squared": _scalar(grp, "reduced_chi_squared"),
        "background":          _scalar(grp, "background"),
    }

    q_model = _array(grp, "model_q")
    I_model = _array(grp, "model_I")
    if q_model is not None and I_model is not None:
        write_result_wave(h5xp, folder, "ModelingIntensity",
                          q_model, I_model, params_global, category)
        wrote_any = True

    # Per-population distributions (size_dist populations only)
    for n, sg_name in _numbered_subgroups(grp, "pop_"):
        pg = grp[sg_name]
        pop_type = _safe_str(pg.attrs.get("pop_type", b""))
        if pop_type == "size_dist":
            r_grid = _array(pg, "radius_grid")
            if r_grid is not None:
                for ds_name, igor_name in [
                    ("volume_dist", f"ModelingVolDist_Pop{n}"),
                    ("number_dist", f"ModelingNumDist_Pop{n}"),
                ]:
                    y = (read_number_dist(pg, ds_name) if ds_name == "number_dist"
                         else _array(pg, ds_name))
                    if y is not None:
                        pp: dict[str, Any] = dict(params_global)
                        pp["pop_n"] = n
                        pp["pop_type"] = pop_type
                        # ModelingDia_Pop{n} holds diameters in Igor (review 52).
                        x_d, y_d = _per_diameter(r_grid, y)
                        write_result_wave(h5xp, folder, igor_name,
                                          x_d, y_d, pp, category)
                        wrote_any = True

    return wrote_any


def _extract_saxs_morph(grp: h5py.Group, h5xp: h5py.File,
                         folder: str, category: str) -> bool:
    """Write SAXS Morph model and correlation waves (pyirena-only names)."""
    wrote_any = False

    params: dict[str, Any] = {
        "chi_squared":     _scalar(grp, "chi_squared"),
        "volume_fraction": _scalar(grp, "volume_fraction"),
        "contrast":        _scalar(grp, "contrast"),
        "rg_A":            _scalar(grp, "rg_A"),
        "background":      _scalar(grp, "background"),
        "power_law_B":     _scalar(grp, "power_law_B"),
        "power_law_P":     _scalar(grp, "power_law_P"),
    }

    for x_ds, y_ds, igor_name in [
        ("model_q",    "model_I",    "SAXSMorphModelI"),
        ("data_q",     "data_I",     "SAXSMorphDataI"),
        ("r_grid",     "gamma_r",    "SAXSMorphGammaR"),
        ("spectral_k", "spectral_F", "SAXSMorphSpectralF"),
    ]:
        x = _array(grp, x_ds)
        y = _array(grp, y_ds)
        if x is not None and y is not None:
            write_result_wave(h5xp, folder, igor_name, x, y, params, category)
            wrote_any = True

    return wrote_any


def _extract_fractals(grp: h5py.Group, h5xp: h5py.File,
                       folder: str, category: str) -> bool:
    """Write FractFitIntensity and per-aggregate waves."""
    wrote_any = False

    # Total intensity
    q_int = _array(grp, "intensity/Q")
    I_uni = _array(grp, "intensity/I_unified")
    if q_int is not None and I_uni is not None:
        write_result_wave(h5xp, folder, "FractFitIntensity",
                          q_int, I_uni, {}, category)
        wrote_any = True

    # Per-aggregate components
    for n, sg_name in _numbered_subgroups(grp, "aggregate_"):
        ag = grp[sg_name]
        q_ag = _array(ag, "intensity/Q")
        params: dict[str, Any] = {"aggregate_n": n}
        if "parameters" in ag:
            for pname in ("Z", "df", "dmin", "c", "RgAggregate", "RgPrimary"):
                v = _scalar(ag["parameters"], pname)
                if not np.isnan(v):
                    params[pname] = v
        for ds_name, igor_name in [
            ("intensity/mass_fractal",    f"Mass{n}FractFitInt"),
            ("intensity/surface_fractal", f"Surf{n}FractFitInt"),
        ]:
            y = _array(ag, ds_name)
            if q_ag is not None and y is not None:
                write_result_wave(h5xp, folder, igor_name,
                                  q_ag, y, params, category)
                wrote_any = True

    return wrote_any


# ---------------------------------------------------------------------------
# Tool dispatch table
# ---------------------------------------------------------------------------

_TOOL_EXTRACTORS = {
    "unified_fit":      _extract_unified_fit,
    "size_distribution": _extract_size_distribution,
    "waxs_peakfit":     _extract_waxs_peakfit,
    "simple_fits":      _extract_simple_fits,
    "carbon_fit":       _extract_carbon_fit,
    "modeling":         _extract_modeling,
    "saxs_morph":       _extract_saxs_morph,
    "fractals":         _extract_fractals,
    # data_merge / data_manipulation have no plottable arrays → skip
}


# ---------------------------------------------------------------------------
# Public API — single file
# ---------------------------------------------------------------------------

def extract_file_to_h5xp(
    source_path: str | Path,
    h5xp_file: h5py.File,
    folder_name: str | None = None,
    tools: list[str] | None = None,
    category: str | None = None,
) -> dict[str, Any]:
    """Extract I(Q) data and results from one pyirena HDF5 file into *h5xp_file*.

    Parameters
    ----------
    source_path:
        Path to the NXcanSAS / pyirena HDF5 file to read.
    h5xp_file:
        Open h5py.File for the destination h5xp (from
        :func:`~pyirena.io.h5xp_writer.create_h5xp` or
        :func:`~pyirena.io.h5xp_writer.open_h5xp`).
    folder_name:
        Igor data-folder name for this file.  Defaults to the file stem
        (no extension).  Colons are replaced with underscores.
    tools:
        List of tool keys to export (e.g. ``["unified_fit"]``).  ``None``
        exports every result group that is present in the file.  Use
        ``pyirena.io.schema.TOOL_REGISTRY`` for the full list of keys.
    category:
        ``"SAXS"`` or ``"WAXS"``.  If ``None`` (default), auto-detected:
        ``"WAXS"`` when a ``waxs_peakfit_results`` group is present,
        otherwise ``"SAXS"``.

    Returns
    -------
    dict
        Summary with keys:

        * ``folder`` — Igor folder path written (e.g. ``"Packed Data/SAXS/sample1"``)
        * ``iq_written`` — True if I(Q) waves were written
        * ``tools_written`` — list of tool keys that were successfully exported
        * ``tools_skipped`` — list of tool keys that were present but had no data
        * ``tools_absent``  — list of tool keys requested but not in the file
    """
    src = Path(source_path)
    if folder_name is None:
        folder_name = _igor_folder_name(src.stem)

    result: dict[str, Any] = {
        "folder":        "",
        "iq_written":    False,
        "tools_written": [],
        "tools_skipped": [],
        "tools_absent":  [],
    }

    with open_h5(src, "r") as f:
        # Auto-detect SAXS vs WAXS
        if category is None:
            category = "WAXS" if "entry/waxs_peakfit_results" in f else "SAXS"

        # Read metadata for wave note
        meta = _read_metadata(f, folder_name)

        # Read and write I(Q) data
        try:
            iq = _read_iq(f)
            write_iq_data(
                h5xp_file, folder_name,
                iq["Q"], iq["I"],
                error=iq["error"], dq=iq["dq"],
                wave_note=meta, category=category,
            )
            result["iq_written"] = True
        except (ValueError, KeyError) as exc:
            result["iq_error"] = str(exc)

        result["folder"] = f"Packed Data/{category}/{folder_name}"

        # Determine which tools to try
        tool_keys = tools if tools is not None else list(_TOOL_EXTRACTORS.keys())

        for key in tool_keys:
            if key not in _TOOL_EXTRACTORS:
                continue
            schema = TOOL_REGISTRY.get(key)
            if schema is None:
                continue
            group_path = schema["group"]
            if group_path not in f:
                result["tools_absent"].append(key)
                continue
            grp = f[group_path]
            ok = _TOOL_EXTRACTORS[key](grp, h5xp_file, folder_name, category)
            if ok:
                result["tools_written"].append(key)
            else:
                result["tools_skipped"].append(key)

    return result


# ---------------------------------------------------------------------------
# Public API — batch
# ---------------------------------------------------------------------------

def batch_extract_to_h5xp(
    source_paths: list[str | Path],
    h5xp_path: str | Path,
    tools: list[str] | None = None,
    category: str | None = None,
    overwrite: bool = False,
    build_results_table: bool = True,
) -> list[dict[str, Any]]:
    """Extract multiple pyirena files into one h5xp, optionally building a Results table.

    Parameters
    ----------
    source_paths:
        Ordered list of pyirena HDF5 file paths.
    h5xp_path:
        Destination h5xp path.  Created if it does not exist; appended to if
        it does (unless *overwrite* is True).
    tools:
        Tool keys to export from each file.  None = all present tools.
    category:
        Override SAXS/WAXS for all files.  None = auto-detect per file.
    overwrite:
        If True, overwrite an existing h5xp.  Default False (append).
    build_results_table:
        If True (default), after all files are processed, write a Results
        table for each scalar that was successfully collected.

    Returns
    -------
    list[dict]
        One summary dict per source file (from :func:`extract_file_to_h5xp`).
    """
    h5xp_p = Path(h5xp_path)
    open_fn = (lambda p: create_h5xp(p, overwrite=True)) if (overwrite or not h5xp_p.exists()) \
              else open_h5xp

    summaries: list[dict[str, Any]] = []
    source_paths = [Path(s) for s in source_paths]
    # One Igor folder per file; files that share a stem get _2, _3 … so they
    # do not overwrite each other.  SampleNames lists the same names.
    sample_names = _unique_folder_names([s.stem for s in source_paths])
    # One row per file: {tool_key: {param_key: value}}.  The Results table is
    # built from these rows afterwards, so every wave has one entry per file,
    # in file order, whatever results each file happens to hold.
    rows: list[dict[str, dict[str, float]]] = []
    # Column order per tool: first appearance across files.
    columns: dict[str, dict[str, None]] = {}

    ctx = open_fn(h5xp_p) if not overwrite and h5xp_p.exists() else create_h5xp(h5xp_p, overwrite=overwrite)
    with ctx as h5xp:
        for src, folder_name in zip(source_paths, sample_names, strict=True):
            info = extract_file_to_h5xp(src, h5xp, folder_name=folder_name,
                                        tools=tools, category=category)
            summaries.append(info)

            row: dict[str, dict[str, float]] = {}
            rows.append(row)
            if not build_results_table:
                continue

            # Collect scalars from each tool group for the Results table
            with open_h5(src, "r") as f:
                for key in (tools or list(TOOL_REGISTRY.keys())):
                    schema = TOOL_REGISTRY.get(key)
                    if schema is None:
                        continue
                    grp_path = schema["group"]
                    if grp_path not in f:
                        continue
                    grp = f[grp_path]
                    tool_row = row.setdefault(key, {})
                    tool_cols = columns.setdefault(key, {})

                    for sc in schema["scalars"]:
                        if not sc["per_subgroup"]:
                            # Flat scalar: one value per file
                            tool_row[sc["key"]] = _scalar(grp, sc["path"])
                            tool_cols.setdefault(sc["key"], None)
                            continue
                        # Per-subgroup: every sub-group actually present
                        sub_info = schema.get("sub_groups")
                        if sub_info is None:
                            continue
                        for n, sg_name in _numbered_subgroups(grp, sub_info["prefix"]):
                            sg = grp[sg_name]
                            # sc["path"] template uses "{n}"; strip the
                            # "prefix_{n}/" part, which is the subgroup itself
                            sc_path = sc["path"].replace("{n}", str(n))
                            sc_path_rel = sc_path.split("/", 1)[1] if "/" in sc_path else sc_path
                            val = _scalar(sg, sc_path_rel)
                            for alt in sc.get("alt_paths", ()):
                                if not np.isnan(val):
                                    break
                                alt = alt.replace("{n}", str(n))
                                val = _scalar(sg, alt.split("/", 1)[1] if "/" in alt else alt)
                            result_key = _subgroup_result_key(key, sc["key"], n)
                            tool_row[result_key] = val
                            tool_cols.setdefault(result_key, None)

        if build_results_table:
            tool_label_map = {k: v["label"] for k, v in TOOL_REGISTRY.items()}
            # Filename-encoded metadata (temperature / time / pressure), from
            # the original file stems.  Written into every tool's table so
            # Igor users can plot e.g. Rg vs Temperature_C in one folder.
            # Only quantities found in at least one name are written.
            _META_SPEC: list[tuple[str, str]] = [
                ("Temperature_C", "degC"),
                ("Time_min",      "min"),
                ("Time_sec",      "sec"),
                ("Pressure_psi",  "psi"),
            ]
            parsed = [_parse_filename_metadata(s.stem) for s in source_paths]
            for tool_key, tool_cols in columns.items():
                technique = tool_label_map.get(tool_key, tool_key)
                schema_scalars = TOOL_REGISTRY[tool_key]["scalars"]
                for param_key in tool_cols:
                    # NaN for files without this tool or this sub-group
                    values = [r.get(tool_key, {}).get(param_key, float("nan"))
                              for r in rows]
                    sc_spec = next(
                        (s for s in schema_scalars if s["key"] == param_key),
                        None,
                    )
                    units = sc_spec["units"] if sc_spec else ""
                    write_results_table(h5xp, technique, param_key,
                                        values, sample_names, units)
                for meta_key, units in _META_SPEC:
                    vals = [m.get(meta_key, float("nan")) for m in parsed]
                    if any(not np.isnan(v) for v in vals):
                        write_results_table(h5xp, technique, meta_key,
                                            vals, sample_names, units)

        # ── Processing notes notebook ─────────────────────────────────────
        nb_content = _build_processing_notes(
            list(source_paths), h5xp_p, summaries,
            tools or list(_TOOL_EXTRACTORS.keys()),
        )
        write_notebook(
            h5xp, nb_content,
            window_name=igor_notebook_name("pyIrena_ExportNotes"),
            window_title="pyIrena Export Notes",
        )

    return summaries


def _build_processing_notes(
    source_paths: list,
    h5xp_path: Path,
    summaries: list[dict[str, Any]],
    tools: list[str],
) -> str:
    """Return the text content for the Processing Notes notebook."""
    from datetime import datetime

    lines: list[str] = [
        "pyIrena Export Notes",
        "=" * 40,
        f"Generated : {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        f"Output    : {h5xp_path.name}",
        "",
        f"Files processed: {len(source_paths)}",
        "-" * 40,
    ]

    for i, (src, info) in enumerate(zip(source_paths, summaries), 1):
        src = Path(src)
        iq   = "IQ ok" if info.get("iq_written") else "IQ MISSING"
        ok   = info.get("tools_written", [])
        skip = info.get("tools_skipped", [])
        lines.append(f"[{i:3d}] {src.name}")
        folder = str(info.get("folder", "")).rsplit("/", 1)[-1]
        if folder and folder != src.stem:
            lines.append(f"       Igor folder: {folder}")
        lines.append(f"       {iq}" + (f"  |  tools: {', '.join(ok)}" if ok else ""))
        if skip:
            lines.append(f"       skipped (no data): {', '.join(skip)}")
        # Filename-encoded metadata
        meta = _parse_filename_metadata(src.stem)
        if meta:
            meta_str = "  ".join(
                f"{k.replace('_', ' ')} = {v}"
                for k, v in sorted(meta.items())
            )
            lines.append(f"       {meta_str}")

    lines += [
        "",
        "-" * 40,
        f"Tools requested: {', '.join(tools)}",
    ]
    return "\n".join(lines)
