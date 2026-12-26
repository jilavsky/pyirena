"""
ASCII export for SAS data files.

Exports HDF5 (NXcanSAS) datasets and any pyirena fit-result groups they
contain to plain-text .dat files, suitable for legacy data-analysis tools
(old Igor Pro, Fortran codes, gnuplot, …).

Output convention
-----------------
- Default delimiter: single space (LoadWave/J-friendly in Igor Pro;
  also accepted by awk, np.loadtxt, gnuplot).  Comma optional.
- Default precision: 7 significant figures (single-precision-safe;
  old Fortran code parsed double-precision exponent strings poorly).
  12 sig figs available for tools that need full double-precision.
- Header lines start with '# ', followed by 'key = value [unit]'.
  Capped at 25 lines.  Last header line is always '# Columns = ...'.
- The primary curve is read by the main reader (``pyirena.io.hdf5``),
  with the same choice of curve every tool makes: the NXcanSAS
  ``@default`` dataset, desmeared before slit-smeared.  Q is in 1/A.
  If only the slit-smeared variant (group name ending in _SMR) is
  present, the file is skipped silently — old tools cannot interpret
  the resolution columns correctly.
- Beside a model curve, the data columns are the data the fit used:
  stored with the fit when available, else the slit-smeared curve for a
  slit-smeared fit and the desmeared curve otherwise.  The header names
  the curve, the slit length and whether it was interpolated.
- Negative or NaN values are rendered as the literal token `nan`
  (space delimiter) or as an empty field (comma delimiter).
- All ASCII-only header text — Unicode characters in source data
  (Å, χ², ±, °, accents) are rewritten to ASCII (A, chi^2, +/-, deg, u).
- Each file is written to a temporary name and renamed, so a failure
  leaves no partial file.

Public entry point
------------------
``export_dataset_to_ascii(h5_path, out_dir, **opts)`` returns a manifest
dict listing the files written and any skipped suffixes.  Designed for
use by the Data Selector GUI; safe to call programmatically.
"""

from __future__ import annotations

import os
import tempfile
import unicodedata
from datetime import datetime
from pathlib import Path
from typing import Optional

import h5py
import numpy as np

from pyirena.io.h5open import open_h5

# Tools whose result groups can be exported as a 4-column model file.
# Tuple = (group path, loader function name, header function, curves function)
# Loaders are imported lazily so that a missing optional dependency in one
# tool does not break the whole module.
_MODEL_SUFFIX_GROUPS = {
    "unif": "entry/unified_fit_results",
    "simp": "entry/simple_fit_results",
    "mod":  "entry/modeling_results",
    "sd":   "entry/sizes_results",
    "waxs": "entry/waxs_peakfit_results",
}

_MAX_HEADER_LINES = 25


class _SilentSkip(Exception):
    """
    Raised when a file should be skipped without being reported as an error.

    Used for the USAXS edge-case where only the slit-smeared variant is
    present in the file (no desmeared sasdata).  This indicates a problem
    with the data file itself, not with the export — the file is left
    untouched and not counted in the GUI status.
    """


# ──────────────────────────────────────────────────────────────────────────────
# Formatting helpers
# ──────────────────────────────────────────────────────────────────────────────

def _ascii_safe(s) -> str:
    """Replace non-ASCII characters that frequently appear in pyirena strings."""
    if s is None:
        return ""
    if isinstance(s, bytes):
        try:
            s = s.decode("utf-8")
        except Exception:
            s = s.decode("ascii", errors="replace")
    text = str(s)
    text = (text
            .replace("Å^-1", "1/A")
            .replace("Å⁻¹", "1/A")
            .replace("Å", "A")
            .replace("χ²", "chi^2")
            .replace("χ2", "chi^2")
            .replace("±", "+/-")
            .replace("²", "^2")
            .replace("³", "^3")
            .replace("⁻¹", "^-1")
            .replace("μ", "u")
            .replace("°", "deg"))
    # Anything else that is not ASCII (accents in sample names, …): drop the
    # accent where Unicode can (ü -> u), else replace with '?'.  The header
    # stays plain ASCII for legacy readers and never fails to encode.
    if not text.isascii():
        text = unicodedata.normalize("NFKD", text)
        text = "".join(ch for ch in text if not unicodedata.combining(ch))
        text = text.encode("ascii", errors="replace").decode("ascii")
    return text


def _format_value(v, precision: int, delimiter: str) -> str:
    """Format a single numeric value for column output."""
    if v is None:
        return "" if delimiter == "," else "nan"
    try:
        f = float(v)
    except (TypeError, ValueError):
        return _ascii_safe(v)
    if np.isnan(f) or np.isinf(f):
        return "" if delimiter == "," else "nan"
    return f"{f:.{precision}g}"


def _format_scalar_for_header(v, precision: int = 7) -> str:
    """Format a scalar for the metadata header (always lowercase 'g').

    Default precision matches the user's default column precision so that
    values shown in the header resolve to the same accuracy.
    """
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    try:
        f = float(v)
        if np.isnan(f) or np.isinf(f):
            return ""
        return f"{f:.{precision}g}"
    except (TypeError, ValueError):
        return _ascii_safe(v)


# ──────────────────────────────────────────────────────────────────────────────
# Primary data loading (USAXS desmeared / SAXS / WAXS)
# ──────────────────────────────────────────────────────────────────────────────

def _attr_value(group, key, default=None):
    """Read attribute, decoding bytes if necessary."""
    if key not in group.attrs:
        return default
    v = group.attrs[key]
    if isinstance(v, bytes):
        return v.decode("utf-8", errors="replace")
    return v


def _dataset_value(h5file, path):
    """Read dataset value at path or return None.  Decodes bytes."""
    if path not in h5file:
        return None
    obj = h5file[path]
    if not isinstance(obj, h5py.Dataset):
        return None
    v = obj[()]
    if isinstance(v, bytes):
        return v.decode("utf-8", errors="replace")
    if hasattr(v, "size") and v.size == 1 and not isinstance(v, str):
        try:
            scalar = v.item()
            if isinstance(scalar, bytes):
                return scalar.decode("utf-8", errors="replace")
            return scalar
        except Exception:
            return v
    return v


def _curve_from_reader(data: dict) -> dict:
    """Convert the main reader's ``Data`` dict into this module's curve dict.

    The curve itself always comes from :func:`pyirena.io.hdf5._read_one_sasdata`
    — the reader every tool uses — so the ``signal``/``I_axes``/
    ``uncertainties`` pointers, the ``Idev`` fallback, bytes-typed attributes
    and Q units are handled exactly as when the file is loaded for fitting.
    Q, dQ and the slit length are in 1/Å.
    """
    def _arr(v):
        return None if v is None else np.asarray(v, dtype=float)

    def _txt(v):
        if isinstance(v, bytes):
            return v.decode("utf-8", errors="replace")
        if isinstance(v, np.ndarray) and v.size == 1:
            return _txt(v.flat[0])
        return v

    slit = float(data.get("slit_length") or 0.0)
    return {
        "Q": _arr(data.get("Q")),
        "I": _arr(data.get("Intensity")),
        "Idev": _arr(data.get("Error")),
        "Qdev": _arr(data.get("dQ")),
        "units_I": _txt(data.get("units")),
        "units_Q": _txt((data.get("Q_attributes") or {}).get("units")),
        "Kfactor": _txt(data.get("Kfactor")),
        "OmegaFactor": _txt(data.get("OmegaFactor")),
        "blankname": _txt(data.get("blankname")),
        "thickness": _txt(data.get("thickness")),
        "label": _txt(data.get("label")),
        "slit_length": slit if slit > 0 else None,
        "source_group": data.get("data_path") or "",
    }


def _read_metadata(f, entry_path: str) -> dict:
    """
    Read sample / instrument / metadata into a flat dict for the header.

    Tolerant of missing groups — pyirena-created files often have only
    sasdata, no instrument/sample sub-trees.
    """
    md: dict = {}

    # Sample
    if "entry/sample" in f and isinstance(f["entry/sample"], h5py.Group):
        md["sample_name"] = _dataset_value(f, "entry/sample/name")
        md["sample_title"] = _dataset_value(f, "entry/sample/title")
        md["sample_thickness"] = _dataset_value(f, "entry/sample/thickness")
    # Sub-entry title (per-sample)
    if entry_path:
        md["sample_title"] = (md.get("sample_title")
                              or _dataset_value(f, f"{entry_path}/title"))

    # Instrument
    md["instrument_name"] = _dataset_value(f, "entry/instrument/name")
    md["wavelength_A"]  = _dataset_value(f, "entry/instrument/monochromator/wavelength")
    md["energy_keV"]    = _dataset_value(f, "entry/instrument/monochromator/energy")
    if md["wavelength_A"] is None:
        md["wavelength_A"] = _dataset_value(f, "entry/instrument/wavelength")
    if md["energy_keV"] is None:
        md["energy_keV"] = _dataset_value(f, "entry/instrument/energy")

    # USAXS metadata
    if md["energy_keV"] is None:
        md["energy_keV"] = _dataset_value(f, "entry/metadata/DCM_energy")

    # Root file attrs
    md["instrument_root"] = _attr_value(f, "instrument", default=None)
    md["file_time"]       = _attr_value(f, "file_time", default=None)

    return md


def _load_primary_data(h5_path: Path) -> dict:
    """
    Open *h5_path*, read its primary curve, return a dict with Q, I, Idev
    plus header metadata.  Raises on hard failure.

    The curve is chosen by the same rule every pyIrena tool uses
    (:func:`pyirena.io.hdf5.primary_sasdata_path`): the NXcanSAS ``@default``
    dataset, slit-smeared ``_SMR`` copies skipped.  Files with no NXcanSAS
    group are read by :func:`pyirena.io.hdf5.readSimpleHDF5`.

    When the file also holds a slit-smeared copy, it is returned under
    ``"smeared"`` so a model fitted to smeared data can be exported beside
    the data it was fitted to.
    """
    from pyirena.io.hdf5 import (
        _is_smr,
        _read_one_sasdata,
        primary_sasdata_path,
        readSimpleHDF5,
    )

    h5_path = Path(h5_path)
    with open_h5(h5_path, "r") as f:
        data_path = primary_sasdata_path(f)
        if data_path is not None:
            if _is_smr({"path": data_path}):
                # USAXS file with only slit-smeared data — reduction never
                # produced a desmeared variant; treat as a data problem and
                # skip the file silently rather than reporting an error.
                raise _SilentSkip("only slit-smeared (_SMR) data present")
            curve = _curve_from_reader(_read_one_sasdata(f, data_path))
            entry_path = data_path.rsplit("/", 1)[0] if "/" in data_path else ""
            md = _read_metadata(f, entry_path)
            smeared = None
            if curve["slit_length"] is None:
                smr_path = primary_sasdata_path(f, prefer_slit_smeared=True)
                if smr_path is not None and smr_path != data_path:
                    smeared = _curve_from_reader(_read_one_sasdata(f, smr_path))
                    if smeared["slit_length"] is None:
                        smeared = None
            return {**curve, **md, "smeared": smeared}
        instrument_root = _attr_value(f, "instrument", default=None)
        file_time = _attr_value(f, "file_time", default=None)

    # Fallback: simple HDF5 layouts (entry1/data1/Q,I,Idev etc.)
    data = readSimpleHDF5(str(h5_path.parent), h5_path.name)
    if data is None:
        raise ValueError("No NXcanSAS entry found")
    curve = _curve_from_reader(data)
    curve["source_group"] = "/"
    return {
        **curve,
        "sample_name": None, "sample_title": None,
        "sample_thickness": None, "instrument_name": None,
        "instrument_root": instrument_root,
        "wavelength_A": None, "energy_keV": None,
        "file_time": file_time,
        "smeared": None,
    }


# ──────────────────────────────────────────────────────────────────────────────
# Header formatting
# ──────────────────────────────────────────────────────────────────────────────

def _format_data_header(
    h5_path: Path,
    primary: dict,
    extra_lines: Optional[list] = None,
    columns_label: str = "Q  I  dI",
    notes: Optional[str] = None,
) -> list:
    """Build the metadata header for {stem}.dat or {stem}_*.dat files."""
    extra_lines = extra_lines or []
    lines = ["# pyirena ASCII export"]
    lines.append(f"# Source file = {_ascii_safe(h5_path.name)}")
    lines.append(f"# Source group = {_ascii_safe(primary.get('source_group', ''))}")
    lines.append(f"# Export time = {datetime.now().isoformat(timespec='seconds')}")

    sample_name = primary.get("sample_name") or ""
    if sample_name:
        lines.append(f"# Sample name = {_ascii_safe(sample_name)}")
    sample_title = primary.get("sample_title") or ""
    if sample_title and sample_title != sample_name:
        lines.append(f"# Sample title = {_ascii_safe(sample_title)}")

    thickness = primary.get("sample_thickness") or primary.get("thickness")
    if thickness is not None:
        lines.append(f"# Thickness mm = {_format_scalar_for_header(thickness)}")
    blankname = primary.get("blankname")
    if blankname:
        lines.append(f"# Blank name = {_ascii_safe(blankname)}")

    instr = primary.get("instrument_name") or primary.get("instrument_root") or "unknown"
    lines.append(f"# Instrument = {_ascii_safe(instr)}")

    if primary.get("energy_keV") is not None:
        lines.append(f"# Energy keV = {_format_scalar_for_header(primary['energy_keV'])}")
    if primary.get("wavelength_A") is not None:
        lines.append(f"# Wavelength A = {_format_scalar_for_header(primary['wavelength_A'])}")
    if primary.get("Kfactor") is not None:
        lines.append(f"# Kfactor = {_format_scalar_for_header(primary['Kfactor'])}")
    if primary.get("OmegaFactor") is not None:
        lines.append(f"# OmegaFactor = {_format_scalar_for_header(primary['OmegaFactor'])}")

    Q = primary.get("Q")
    if Q is not None and len(Q):
        lines.append(f"# Q points = {len(Q)}")
        q_pos = Q[Q > 0]
        q_min = float(q_pos.min()) if q_pos.size else float(Q.min())
        q_max = float(Q.max())
        lines.append(
            f"# Q range 1/A = {_format_scalar_for_header(q_min)} to "
            f"{_format_scalar_for_header(q_max)}"
        )

    if primary.get("slit_length") is not None:
        lines.append(
            f"# slit_length 1/A = {_format_scalar_for_header(primary['slit_length'])}"
            "  (slit-smeared data)"
        )

    units_I = primary.get("units_I") or "1/cm"
    units_Q = primary.get("units_Q") or "1/A"
    lines.append(f"# Units I = {_ascii_safe(units_I)}   Units Q = {_ascii_safe(units_Q)}   "
                 f"Units dI = {_ascii_safe(units_I)}")

    if notes:
        lines.append(f"# Notes = {_ascii_safe(notes)}")

    # Append any model-specific lines (truncate if needed)
    for line in extra_lines:
        if not line.startswith("#"):
            line = "# " + line
        lines.append(_ascii_safe(line))

    # Cap at _MAX_HEADER_LINES - 1 (reserve last for Columns =)
    if len(lines) > _MAX_HEADER_LINES - 1:
        lines = lines[:_MAX_HEADER_LINES - 2]
        lines.append("# (additional fields truncated; see HDF5 file for full metadata)")

    lines.append(f"# Columns = {columns_label}")
    return lines


# ──────────────────────────────────────────────────────────────────────────────
# Model header builders — one per tool acronym
# ──────────────────────────────────────────────────────────────────────────────

def _hdr_unif(uf: dict) -> list:
    """Header lines for Unified Fit results."""
    lines = ["# Model = Unified Fit"]
    n_levels = int(uf.get("num_levels", len(uf.get("levels", []))))
    bg = uf.get("background", None)
    chi2 = uf.get("chi_squared", None)
    parts = [f"Levels = {n_levels}"]
    if bg is not None:
        bg_err = uf.get("background_err")
        bg_txt = f"Background 1/cm = {_format_scalar_for_header(bg)}"
        if bg_err is not None and float(bg_err) > 0:
            bg_txt += f" +/- {_format_scalar_for_header(bg_err)}"
        parts.append(bg_txt)
    if chi2 is not None:
        parts.append(f"chi^2 = {_format_scalar_for_header(chi2)}")
    lines.append("# " + "   ".join(parts))

    levels = uf.get("levels", []) or []
    for i, lev in enumerate(levels, start=1):
        parts = []
        for key in ("G", "Rg", "B", "P", "ETA", "PACK", "RgCutoff"):
            if key in lev:
                err = lev.get(f"{key}_err")
                if err is not None and float(err) > 0:
                    parts.append(f"{key} = {_format_scalar_for_header(lev[key])} +/- "
                                 f"{_format_scalar_for_header(err)}")
                else:
                    parts.append(f"{key} = {_format_scalar_for_header(lev[key])}")
        if "correlated" in lev:
            parts.append(f"correlated = {lev['correlated']}")
        lines.append(f"# L{i}: " + "   ".join(parts))
    return lines


def _hdr_simp(sf: dict) -> list:
    """Header lines for Simple Fits results."""
    lines = ["# Model = Simple Fit (" + _ascii_safe(sf.get("model", "")) + ")"]
    chi2 = sf.get("chi_squared")
    rchi2 = sf.get("reduced_chi_squared")
    parts = []
    if chi2 is not None:
        parts.append(f"chi^2 = {_format_scalar_for_header(chi2)}")
    if rchi2 is not None:
        parts.append(f"reduced chi^2 = {_format_scalar_for_header(rchi2)}")
    if sf.get("dof") is not None:
        parts.append(f"dof = {int(sf['dof'])}")
    if parts:
        lines.append("# " + "   ".join(parts))

    params = sf.get("params", {}) or {}
    stds = sf.get("params_std", {}) or {}
    for name, val in params.items():
        err = stds.get(name)
        if err is not None and np.isfinite(err) and err > 0:
            lines.append(f"# {name} = {_format_scalar_for_header(val)} +/- "
                         f"{_format_scalar_for_header(err)}")
        else:
            lines.append(f"# {name} = {_format_scalar_for_header(val)}")

    derived = sf.get("derived", {}) or {}
    for name, val in derived.items():
        lines.append(f"# derived_{name} = {_format_scalar_for_header(val)}")
    return lines


def _hdr_mod(mod: dict) -> list:
    """Header lines for Modeling results."""
    lines = ["# Model = Modeling (parametric forward)"]
    parts = []
    if mod.get("chi_squared") is not None:
        parts.append(f"chi^2 = {_format_scalar_for_header(mod['chi_squared'])}")
    if mod.get("reduced_chi_squared") is not None:
        parts.append(f"reduced chi^2 = {_format_scalar_for_header(mod['reduced_chi_squared'])}")
    if mod.get("background") is not None:
        parts.append(f"background = {_format_scalar_for_header(mod['background'])}")
    if parts:
        lines.append("# " + "   ".join(parts))

    pops = mod.get("populations", []) or []
    lines.append(f"# Populations = {len(pops)}")
    for k, p in enumerate(pops, start=1):
        ptype = p.get("pop_type", "size_dist")
        label = _ascii_safe(p.get("label", ""))
        if ptype == "unified_level":
            extras = []
            for key in ("G", "Rg", "B", "P"):
                if p.get(key) is not None:
                    extras.append(f"{key}={_format_scalar_for_header(p[key])}")
            lines.append(f"# P{k} [unified_level] {label}: " + " ".join(extras))
        elif ptype == "diffraction_peak":
            lines.append(
                f"# P{k} [{_ascii_safe(p.get('peak_type', 'gaussian'))}] {label}: "
                f"Q0={_format_scalar_for_header(p.get('position'))} "
                f"A={_format_scalar_for_header(p.get('amplitude'))} "
                f"FWHM={_format_scalar_for_header(p.get('width'))}"
            )
        else:
            ff = _ascii_safe(p.get("form_factor", ""))
            sf = _ascii_safe(p.get("structure_factor", ""))
            dt = _ascii_safe(p.get("dist_type", ""))
            scale = p.get("scale")
            contrast = p.get("contrast")
            extras = [f"dist={dt}", f"ff={ff}", f"sf={sf}"]
            if scale is not None:
                extras.append(f"scale={_format_scalar_for_header(scale)}")
            if contrast is not None:
                extras.append(f"contrast={_format_scalar_for_header(contrast)}")
            lines.append(f"# P{k} [size_dist] {label}: " + " ".join(extras))
    return lines


def _hdr_sd(sz: dict) -> list:
    """Header lines for Size Distribution results."""
    lines = ["# Model = Size Distribution"]
    parts = []
    if sz.get("method") is not None:
        parts.append(f"method = {_ascii_safe(sz['method'])}")
    if sz.get("shape") is not None:
        parts.append(f"shape = {_ascii_safe(sz['shape'])}")
    if sz.get("contrast") is not None:
        parts.append(f"contrast = {_format_scalar_for_header(sz['contrast'])}")
    if parts:
        lines.append("# " + "   ".join(parts))

    fit_parts = []
    if sz.get("chi_squared") is not None:
        fit_parts.append(f"chi^2 = {_format_scalar_for_header(sz['chi_squared'])}")
    if sz.get("volume_fraction") is not None:
        fit_parts.append(f"volume fraction = {_format_scalar_for_header(sz['volume_fraction'])}")
    if sz.get("rg") is not None:
        fit_parts.append(f"Rg A = {_format_scalar_for_header(sz['rg'])}")
    if sz.get("r_rms_volume") is not None:
        fit_parts.append(
            f"RMS radius (vol.) A = {_format_scalar_for_header(sz['r_rms_volume'])}")
    if sz.get("n_iterations") is not None:
        fit_parts.append(f"iterations = {int(sz['n_iterations'])}")
    if fit_parts:
        lines.append("# " + "   ".join(fit_parts))

    grid_parts = []
    if sz.get("r_min") is not None and sz.get("r_max") is not None:
        grid_parts.append(
            f"r range A = {_format_scalar_for_header(sz['r_min'])} to "
            f"{_format_scalar_for_header(sz['r_max'])}"
        )
    if sz.get("n_bins") is not None:
        grid_parts.append(f"bins = {int(sz['n_bins'])}")
    if sz.get("background") is not None:
        grid_parts.append(f"background = {_format_scalar_for_header(sz['background'])}")
    if grid_parts:
        lines.append("# " + "   ".join(grid_parts))

    lines.append("# Note: distribution P(r) and N(r) are stored in the HDF5 file only")
    return lines


def _hdr_waxs(wp: dict) -> list:
    """Header lines for WAXS Peak Fit results."""
    lines = ["# Model = WAXS Peak Fit"]
    bg_shape = _ascii_safe(wp.get("bg_shape", ""))
    n_peaks = int(wp.get("n_peaks", 0))
    parts = [f"peaks = {n_peaks}", f"bg_shape = {bg_shape}"]
    if wp.get("chi_squared") is not None:
        parts.append(f"chi^2 = {_format_scalar_for_header(wp['chi_squared'])}")
    lines.append("# " + "   ".join(parts))

    # Background coefficients
    bg = wp.get("bg_params", {}) or {}
    bg_std = wp.get("bg_params_std", {}) or {}
    if bg:
        bg_strs = []
        for name, info in bg.items():
            val = info.get("value") if isinstance(info, dict) else info
            err = bg_std.get(name)
            if err is not None and np.isfinite(err) and err > 0:
                bg_strs.append(f"{name}={_format_scalar_for_header(val)}+/-"
                               f"{_format_scalar_for_header(err)}")
            else:
                bg_strs.append(f"{name}={_format_scalar_for_header(val)}")
        lines.append("# Background: " + " ".join(bg_strs))

    # Per-peak parameters (one line each).  Trailing Area=… is the closed-form
    # integral under the peak profile; +/- value is the linearised 1-σ
    # uncertainty propagated from the fitted A/FWHM[/eta/Q0] uncertainties.
    peaks = wp.get("peaks", []) or []
    peaks_std = wp.get("peaks_std", []) or [{} for _ in peaks]
    for i, peak in enumerate(peaks, start=1):
        shape = _ascii_safe(peak.get("shape", "Gauss"))
        pstd = peaks_std[i - 1] if i - 1 < len(peaks_std) else {}
        params_strs = []
        for pn in ("Q0", "A", "FWHM", "FWHM_L", "eta"):
            if pn in peak:
                pd = peak[pn]
                val = pd.get("value") if isinstance(pd, dict) else pd
                err = pstd.get(pn)
                if err is not None and np.isfinite(err) and err > 0:
                    params_strs.append(f"{pn}={_format_scalar_for_header(val)}+/-"
                                       f"{_format_scalar_for_header(err)}")
                else:
                    params_strs.append(f"{pn}={_format_scalar_for_header(val)}")
        # Area (derived).  Prefer stored scalar; recompute for older HDF5 files
        # that predate the area dataset so the ASCII output always includes it.
        area_v = peak.get("area")
        area_s = peak.get("area_std")
        if area_v is None:
            from pyirena.core.waxs_peakfit import peak_area, peak_area_std
            area_v = peak_area(peak.get("shape", "Gauss"), peak)
            area_s = peak_area_std(peak.get("shape", "Gauss"), peak, pstd)
        if area_v is not None and np.isfinite(area_v):
            if area_s is not None and np.isfinite(area_s) and area_s > 0:
                params_strs.append(f"Area={_format_scalar_for_header(area_v)}+/-"
                                   f"{_format_scalar_for_header(area_s)}")
            else:
                params_strs.append(f"Area={_format_scalar_for_header(area_v)}")
        lines.append(f"# Peak {i} [{shape}]: " + " ".join(params_strs))
    return lines


# ──────────────────────────────────────────────────────────────────────────────
# Per-tool file builders
#
# Each `_build_files_<suffix>(loaded, primary)` returns a list of file specs:
#     [(suffix_str, header_extra_lines, columns_label, [col_array, …]), …]
# Most tools produce a single file; Size Distribution produces two (_sdQI +
# _sdSD), and Modeling produces _modQI plus per-population _modPN files.
# ──────────────────────────────────────────────────────────────────────────────

def _fit_slit_length(res: dict) -> float:
    """Slit length the fit used (1/Å), 0.0 for a pinhole fit."""
    if not res.get("data_is_slit_smeared"):
        return 0.0
    try:
        slit = float(res.get("slit_length") or 0.0)
    except (TypeError, ValueError):
        return 0.0
    return slit if slit > 0 else 0.0


def _same_q(q_target, q_src) -> bool:
    """True when every model Q is (to 1e-9 relative) one of the data Q."""
    qt = np.asarray(q_target, dtype=float)
    qs = np.sort(np.asarray(q_src, dtype=float))
    if qt.size == 0 or qs.size == 0:
        return False
    i = np.clip(np.searchsorted(qs, qt), 0, qs.size - 1)
    j = np.clip(i - 1, 0, qs.size - 1)
    near = np.minimum(np.abs(qs[i] - qt), np.abs(qs[j] - qt))
    return bool(np.all(near <= 1e-9 * np.abs(qt)))


def _qidi(res: dict, Q, I_model, I_data, dI, primary):
    """Pick the data columns that sit beside a model curve.

    Data stored with the fit (``I_data``/``dI``) are the data the fit used and
    are written as they are.  Otherwise the data come from the file — the
    slit-smeared curve when the fit was slit smeared, the primary (desmeared)
    curve when it was not — resampled onto the model Q.  A smeared fit whose
    file has no smeared curve gets empty data columns rather than the
    desmeared data, which would not be what was fitted.

    Returns ``(Q, I_model, I_data, dI, header_lines)``; the header lines say
    which data are in the columns, the slit length, and whether they were
    interpolated.
    """
    lines: list[str] = []
    slit = _fit_slit_length(res)
    if slit > 0:
        lines.append(f"# Model = slit smeared   slit_length 1/A = "
                     f"{_format_scalar_for_header(slit)}")

    source = primary
    if slit > 0 and not primary.get("slit_length"):
        source = primary.get("smeared")

    def _describe(src):
        group = _ascii_safe(src.get("source_group", "")) or "file data"
        kind = "slit-smeared" if src.get("slit_length") else "desmeared/pinhole"
        how = ("at the model Q" if _same_q(Q, src["Q"])
               else "interpolated log-log onto the model Q")
        return f"{group} ({kind}), {how}"

    if I_data is not None:
        lines.append("# I_data, dI = data stored with the fit"
                     + ("  (slit smeared)" if slit > 0 else ""))
        if dI is None and source is not None and Q is not None:
            dI = _resample_dI(source, Q)
            if dI is not None:
                lines.append(f"# dI from {_describe(source)}")
    elif Q is not None:
        if source is None:
            lines.append("# I_data, dI left empty: the fit used slit-smeared data and "
                         "this file has no slit-smeared curve")
        else:
            I_data = _resample_I(source, Q)
            if dI is None:
                dI = _resample_dI(source, Q)
            lines.append(f"# I_data, dI = {_describe(source)}")

    if Q is not None:
        if I_data is None:
            I_data = np.full_like(np.asarray(Q, dtype=float), np.nan)
        if dI is None:
            dI = np.full_like(np.asarray(Q, dtype=float), np.nan)
    return Q, I_model, I_data, dI, lines


def _build_files_unif(uf: dict, primary: dict) -> list:
    Q, I_model, I_data, dI, data_lines = _qidi(
        uf, uf.get("Q"), uf.get("intensity_model"),
        uf.get("intensity_data"), uf.get("intensity_error"), primary,
    )
    if Q is None or I_model is None:
        return []
    return [("unif", data_lines + _hdr_unif(uf), "Q  I_model  I_data  dI",
             [Q, I_model, I_data, dI])]


def _build_files_simp(sf: dict, primary: dict) -> list:
    Q, I_model, I_data, dI, data_lines = _qidi(
        sf, sf.get("Q"), sf.get("I_model"),
        sf.get("intensity_data"), sf.get("intensity_error"), primary,
    )
    if Q is None or I_model is None:
        return []
    return [("simp", data_lines + _hdr_simp(sf), "Q  I_model  I_data  dI",
             [Q, I_model, I_data, dI])]


def _build_files_waxs(wp: dict, primary: dict) -> list:
    Q, I_model, I_data, dI, data_lines = _qidi(
        wp, wp.get("Q"), wp.get("I_fit"),
        wp.get("intensity_data"), wp.get("intensity_error"), primary,
    )
    if Q is None or I_model is None:
        return []
    return [("waxs", data_lines + _hdr_waxs(wp), "Q  I_model  I_data  dI",
             [Q, I_model, I_data, dI])]


def _build_files_sd(sz: dict, primary: dict) -> list:
    """
    Size Distribution emits two files:
      _sdQI : Q, I_model, I_data, dI  (same structure as other model files)
      _sdSD : r, volume_dist, number_dist [, volume_dist_std]
    Two separate files (rather than two blocks in one) because some legacy
    tools fail when a column block changes shape mid-file.
    """
    files = []

    Q, I_model, I_data, dI, data_lines = _qidi(
        sz, sz.get("Q"), sz.get("intensity_model"),
        sz.get("intensity_data"), sz.get("intensity_error"), primary,
    )
    if Q is not None and I_model is not None:
        files.append(("sdQI", data_lines + _hdr_sd(sz), "Q  I_model  I_data  dI",
                      [Q, I_model, I_data, dI]))

    r  = sz.get("r_grid")
    vd = sz.get("distribution")
    nd = sz.get("number_dist")
    std = sz.get("distribution_std")
    if r is not None and vd is not None:
        if nd is None:
            nd = np.full_like(r, np.nan)
        cols_label = "r  volume_dist  number_dist"
        cols = [r, vd, nd]
        if std is not None:
            cols_label += "  volume_dist_std"
            cols.append(std)
        # Tag the SD file so the model header notes what's inside
        sd_hdr = _hdr_sd(sz) + ["# File contents = particle size distribution"]
        files.append(("sdSD", sd_hdr, cols_label, cols))

    return files


def _build_files_mod(mod: dict, primary: dict) -> list:
    """
    Modeling emits:
      _modQI                : total Q, I_model, I_data, dI
      _modP1, _modP2, …     : per population, only for size_dist and
                              diffraction_peak types (unified_level skipped
                              — it has no distribution / peak profile to plot)
        size_dist:        r, volume_dist, number_dist
        diffraction_peak: Q, I_peak (population's I(Q) on shared model_q)
    """
    files = []

    Q = mod.get("model_q")
    I_model_total = mod.get("model_I")
    if Q is not None and I_model_total is not None:
        Q1, Im, Id, dI1, data_lines = _qidi(mod, Q, I_model_total, None, None, primary)
        files.append(("modQI", data_lines + _hdr_mod(mod), "Q  I_model  I_data  dI",
                      [Q1, Im, Id, dI1]))

    pops = mod.get("populations", []) or []
    for k, pop in enumerate(pops, start=1):
        ptype = pop.get("pop_type", "size_dist")
        if not pop.get("enabled", True):
            continue

        if ptype == "size_dist":
            r  = pop.get("radius_grid")
            vd = pop.get("volume_dist")
            nd = pop.get("number_dist")
            if r is None or vd is None:
                continue
            if nd is None:
                nd = np.full_like(r, np.nan)
            extra = _hdr_mod_pop(mod, pop, k)
            files.append((f"modP{k}", extra,
                          "r  volume_dist  number_dist",
                          [r, vd, nd]))

        elif ptype == "diffraction_peak":
            pop_I = pop.get("model_I")
            if Q is None or pop_I is None:
                continue
            extra = _hdr_mod_pop(mod, pop, k)
            files.append((f"modP{k}", extra,
                          "Q  I_peak",
                          [Q, pop_I]))
        # unified_level: skip silently — no distribution / peak to plot

    return files


def _hdr_mod_pop(mod: dict, pop: dict, k: int) -> list:
    """Header lines for a per-population modeling _modPN file."""
    ptype = pop.get("pop_type", "size_dist")
    label = _ascii_safe(pop.get("label", ""))
    lines = [f"# Modeling Population {k} [{ptype}]"]
    if label:
        lines.append(f"# Label = {label}")

    # Global modeling fit quality (so the file is interpretable standalone)
    if mod.get("chi_squared") is not None:
        parts = [f"chi^2 = {_format_scalar_for_header(mod['chi_squared'])}"]
        if mod.get("background") is not None:
            parts.append(f"background = {_format_scalar_for_header(mod['background'])}")
        lines.append("# " + "   ".join(parts))

    if ptype == "size_dist":
        ff = _ascii_safe(pop.get("form_factor", ""))
        sf = _ascii_safe(pop.get("structure_factor", ""))
        dt = _ascii_safe(pop.get("dist_type", ""))
        lines.append(f"# distribution = {dt}   form factor = {ff}   "
                     f"structure factor = {sf}")
        scale = pop.get("scale")
        contrast = pop.get("contrast")
        if scale is not None or contrast is not None:
            parts = []
            if scale is not None:
                parts.append(f"scale = {_format_scalar_for_header(scale)}")
            if contrast is not None:
                parts.append(f"contrast = {_format_scalar_for_header(contrast)}")
            lines.append("# " + "   ".join(parts))
        dp = pop.get("dist_params", {}) or {}
        if dp:
            parts = [f"{n}={_format_scalar_for_header(v)}" for n, v in dp.items()]
            lines.append("# Dist params: " + "   ".join(parts))
        ffp = pop.get("ff_params", {}) or {}
        if ffp:
            parts = [f"{n}={_format_scalar_for_header(v)}" for n, v in ffp.items()]
            lines.append("# FF params: " + "   ".join(parts))
        sfp = pop.get("sf_params", {}) or {}
        if sfp:
            parts = [f"{n}={_format_scalar_for_header(v)}" for n, v in sfp.items()]
            lines.append("# SF params: " + "   ".join(parts))
        derived = pop.get("derived", {}) or {}
        if derived:
            parts = [f"{n}={_format_scalar_for_header(v)}" for n, v in derived.items()]
            lines.append("# Derived: " + "   ".join(parts))

    elif ptype == "diffraction_peak":
        peak_type = _ascii_safe(pop.get("peak_type", "gaussian"))
        lines.append(f"# Peak type = {peak_type}")
        for key in ("position", "amplitude", "width", "eta_voigt"):
            if pop.get(key) is not None:
                lines.append(f"# {key} = {_format_scalar_for_header(pop[key])}")

    return lines


def _resample_I(primary: dict, Q_target):
    """Log-log linear interpolation of primary I onto Q_target."""
    if Q_target is None:
        return None
    Q_src = primary.get("Q")
    I_src = primary.get("I")
    if Q_src is None or I_src is None:
        return None
    return _interp_loglog(Q_target, Q_src, I_src)


def _resample_dI(primary: dict, Q_target):
    """Log-log linear interpolation of primary dI onto Q_target."""
    if Q_target is None:
        return None
    Q_src = primary.get("Q")
    dI_src = primary.get("Idev")
    if Q_src is None or dI_src is None:
        return None
    return _interp_loglog(Q_target, Q_src, dI_src)


def _interp_loglog(q_new, q_src, y_src):
    """Linear interpolation in log10 space; out-of-range returns NaN."""
    q_new = np.asarray(q_new, dtype=float)
    q_src = np.asarray(q_src, dtype=float)
    y_src = np.asarray(y_src, dtype=float)
    mask = (q_src > 0) & (y_src > 0) & np.isfinite(q_src) & np.isfinite(y_src)
    if mask.sum() < 2:
        return np.full_like(q_new, np.nan)
    lq_src = np.log10(q_src[mask])
    ly_src = np.log10(y_src[mask])
    out = np.full_like(q_new, np.nan, dtype=float)
    pos = q_new > 0
    if not np.any(pos):
        return out
    lq_new = np.log10(q_new[pos])
    ly_new = np.interp(lq_new, lq_src, ly_src, left=np.nan, right=np.nan)
    out[pos] = 10.0 ** ly_new
    return out


# ──────────────────────────────────────────────────────────────────────────────
# Lazy loader dispatch
# ──────────────────────────────────────────────────────────────────────────────

def _load_model(suffix: str, h5_path: Path):
    """
    Load a result group, returning the loader's dict or None if missing.

    Loader functions are imported lazily and may raise either KeyError /
    ValueError (group missing) or other exceptions (e.g. UnicodeEncodeError
    from a print() call inside the loader on Windows cp1252 consoles).  We
    catch broadly so a transient loader bug never aborts the export.

    Returns None for any failure — the caller distinguishes "no result"
    from "format error" by re-checking the HDF5 group existence directly
    when needed; for our purposes both are equivalent (skip silently).
    """
    try:
        if suffix == "unif":
            from pyirena.io.nxcansas_unified import load_unified_fit_results
            return load_unified_fit_results(h5_path)
        if suffix == "simp":
            from pyirena.io.nxcansas_simple_fits import load_simple_fit_results
            return load_simple_fit_results(h5_path)
        if suffix == "mod":
            from pyirena.io.nxcansas_modeling import load_modeling_results
            return load_modeling_results(h5_path)
        if suffix == "sd":
            from pyirena.io.nxcansas_sizes import load_sizes_results
            return load_sizes_results(h5_path)
        if suffix == "waxs":
            from pyirena.io.nxcansas_waxs_peakfit import load_waxs_peakfit_results
            return load_waxs_peakfit_results(h5_path)
    except Exception:
        return None
    return None


_BUILD_DISPATCH = {
    "unif": _build_files_unif,
    "simp": _build_files_simp,
    "mod":  _build_files_mod,
    "sd":   _build_files_sd,
    "waxs": _build_files_waxs,
}


# ──────────────────────────────────────────────────────────────────────────────
# File writing
# ──────────────────────────────────────────────────────────────────────────────

def _write_dat(path: Path, columns: list, header_lines: list,
               delimiter: str, precision: int) -> None:
    """Write a .dat file with given header (already prefixed with '# ') and columns.

    Written to a temporary file in the same folder and renamed into place, so
    a failure part-way leaves no half-written file (and an existing file of
    the same name untouched).
    """
    n_rows = len(columns[0])
    n_cols = len(columns)
    sep = delimiter
    path = Path(path)
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="ascii", errors="replace", newline="\n") as fh:
            for line in header_lines:
                fh.write(_ascii_safe(line) + "\n")
            for r in range(n_rows):
                row_strs = [_format_value(columns[c][r], precision, delimiter)
                            for c in range(n_cols)]
                fh.write(sep.join(row_strs) + "\n")
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


# ──────────────────────────────────────────────────────────────────────────────
# Public API
# ──────────────────────────────────────────────────────────────────────────────

def export_dataset_to_ascii(
    h5_path,
    out_dir,
    *,
    delimiter: str = " ",
    precision: int = 7,
    include_header: bool = True,
    include_data: bool = True,
    include_models: bool = True,
    model_flags: Optional[dict] = None,
    error_fraction: float = 0.05,
) -> dict:
    """
    Export one HDF5 NXcanSAS file to ASCII.

    Parameters
    ----------
    h5_path : Path or str
        Source HDF5 file.
    out_dir : Path or str
        Output directory; created if missing.
    delimiter : {' ', ','}
        Column separator.  Default single space.
    precision : int
        Significant figures for numeric columns and parameters in the header.
        Default 7 (single-precision-safe).
    include_header : bool
        When False, the .dat files contain only data lines (no '#' header).
    include_data : bool
        When False, the primary {stem}.dat file is NOT written.  Useful when
        the user only wants model curves.  Primary data is still loaded
        internally (needed to resample I_data / dI for model files).
    include_models : bool
        When False, no model .dat files are written even if model_flags asks
        for them.
    model_flags : dict or None
        Map of suffix → bool.  Suffixes: 'unif', 'simp', 'mod', 'sd', 'waxs'.
        When None, all five are False (only primary data is exported).
    error_fraction : float
        When the source HDF5 has no Idev dataset, dI is generated as
        intensity * error_fraction.

    Returns
    -------
    dict
        Manifest with keys:
          - 'data'              : Path to primary .dat or None (skipped/disabled)
          - 'models'            : list of Paths to model .dat files written
          - 'skipped'           : list of (suffix, reason) for loader errors
          - 'silently_skipped'  : True if the whole file was skipped silently
                                  (e.g. USAXS with only _SMR data)
    """
    h5_path = Path(h5_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if model_flags is None:
        model_flags = {}

    manifest = {
        "data": None, "models": [], "skipped": [],
        "silently_skipped": False,
    }

    # 1. Primary data — always loaded (needed for I_data / dI resampling),
    #    but only written when include_data is True.
    try:
        primary = _load_primary_data(h5_path)
    except _SilentSkip:
        manifest["silently_skipped"] = True
        return manifest

    Q  = primary["Q"]
    I  = primary["I"]
    dI = primary.get("Idev")
    notes = None
    if dI is None:
        dI = I * float(error_fraction)
        notes = (f"dI generated as I * {error_fraction:.4f} "
                 f"(no measurement uncertainty in source)")

    stem = h5_path.stem

    if include_data:
        data_path = out_dir / f"{stem}.dat"
        if include_header:
            header = _format_data_header(h5_path, primary,
                                         extra_lines=None,
                                         columns_label="Q  I  dI",
                                         notes=notes)
        else:
            header = []
        _write_dat(data_path, [Q, I, dI], header, delimiter, precision)
        manifest["data"] = data_path

    # 2. Model results — each tool may emit one or more files.
    if include_models:
        # Pre-check which result groups exist so loader errors can be
        # distinguished from "no result group" (the expected silent skip).
        with open_h5(h5_path, "r") as f:
            present = {
                suffix: (path in f)
                for suffix, path in _MODEL_SUFFIX_GROUPS.items()
            }
        for suffix in ("unif", "simp", "mod", "sd", "waxs"):
            if not model_flags.get(suffix, False):
                continue
            if not present.get(suffix, False):
                continue   # group missing — silent skip (expected)

            loaded = _load_model(suffix, h5_path)
            if loaded is None:
                manifest["skipped"].append((suffix, "loader error"))
                continue
            try:
                file_specs = _BUILD_DISPATCH[suffix](loaded, primary)
            except Exception as e:
                manifest["skipped"].append((suffix, f"format error: {e}"))
                continue
            if not file_specs:
                manifest["skipped"].append((suffix, "no exportable arrays"))
                continue

            for fs_suffix, hdr_extra, cols_label, columns in file_specs:
                if include_header:
                    hdr_lines = _format_data_header(
                        h5_path, primary,
                        extra_lines=hdr_extra,
                        columns_label=cols_label,
                        notes=notes,
                    )
                else:
                    hdr_lines = []
                mp = out_dir / f"{stem}_{fs_suffix}.dat"
                _write_dat(mp, columns, hdr_lines, delimiter, precision)
                manifest["models"].append(mp)

    return manifest
