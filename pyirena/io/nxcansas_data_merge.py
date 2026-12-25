"""
nxcansas_data_merge.py — HDF5 / NXcanSAS I/O for the Data Merge tool.

Handles:
- Copying an input NXcanSAS file and replacing its Q/I/Idev/Qdev arrays with
  the merged data while stripping any existing pyirena result groups.
- Creating a fresh NXcanSAS file when the DS1 input is not already NXcanSAS.
- Carrying DS2's metadata/instrument/sample groups across under a technique
  suffix, so a merged curve still records what produced its high-Q half.
- Appending a provenance NXprocess group recording the merge parameters.
"""
from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path
from typing import Optional

import numpy as np

from pyirena.io._group_swap import replacing_group
from pyirena.io._nxcansas_common import (
    append_dq as _append_dq,
)
from pyirena.io._nxcansas_common import (
    append_dql as _append_dql,
)
from pyirena.io._nxcansas_common import (
    copy_and_strip_results as _copy_and_strip_results,
)
from pyirena.io._nxcansas_common import (
    copy_metadata_groups as _copy_metadata_groups,
)
from pyirena.io._nxcansas_common import (
    detect_technique as _detect_technique,
)
from pyirena.io._nxcansas_common import (
    drop_smr_entries as _drop_smr_entries,
)
from pyirena.io._nxcansas_common import (
    replace_nxcansas_data,
)
from pyirena.io._nxcansas_common import (
    strip_nonpositive_intensities as _strip_nonpositive_intensities,
)
from pyirena.io.h5open import open_h5
from pyirena.io.nxcansas_unified import create_nxcansas_file

log = logging.getLogger(__name__)



def merged_output_path(
    output_folder: Path,
    ds1_path: Path,
    ds1_is_nxcansas: bool,
    ds1_label: Optional[Path] = None,
    output_stem_suffix: str = '_merged',
) -> Path:
    """The file :func:`save_merged_data` writes, without writing it.

    ``<DS1 label stem><suffix><ext>`` in *output_folder*; DS1's extension for
    an NXcanSAS DS1, ``.h5`` otherwise.
    """
    label1 = Path(ds1_label) if ds1_label is not None else Path(ds1_path)
    ext = Path(ds1_path).suffix if ds1_is_nxcansas else '.h5'
    return Path(output_folder) / f"{label1.stem}{output_stem_suffix}{ext}"


def save_merged_data(
    output_folder: Path,
    ds1_path: Path,
    ds1_is_nxcansas: bool,
    q: np.ndarray,
    I: np.ndarray,
    dI: np.ndarray,
    dQ: Optional[np.ndarray],
    merge_result_dict: dict,
    ds2_path: Optional[Path] = None,
    output_stem_suffix: str = '_merged',
    ds1_label: Optional[Path] = None,
    ds2_label: Optional[Path] = None,
) -> Path:
    """Save merged SAS data to a NXcanSAS HDF5 file.

    Strategy
    --------
    - If *ds1_is_nxcansas*: copy DS1 → output dir (stripping pyirena results),
      then replace the Q/I/Idev/Qdev arrays in the existing sasdata group.
      DS1's own metadata comes across with the copy, under its plain names.
    - Otherwise: create a fresh NXcanSAS file via ``create_nxcansas_file()``,
      then carry DS1's metadata across explicitly if DS1 is HDF5 at all — a
      fresh file starts with none.

    In both cases DS2's ``metadata`` / ``instrument`` / ``sample`` groups are
    copied in under a technique suffix (``metadata_saxs``, ``instrument_waxs``,
    …), because DS2 otherwise contributes only numbers and everything recorded
    about the high-Q measurement is lost.  Merging USAXS + SAXS and then
    merging that with WAXS leaves ``metadata`` (USAXS), ``metadata_saxs`` and
    ``metadata_waxs`` side by side — the second merge carries the first's
    suffixed groups along with the rest of DS1.  Raw 2-D detector images are
    not copied; see ``_nxcansas_common.BULK_DATASET_BYTES``.  GitHub issue #21.

    A ``data_merge_results`` NXprocess group is appended with all merge
    parameters for provenance.

    Parameters
    ----------
    output_folder : Path
        Directory where the output file will be written.  Must already exist.
    ds1_path : Path
        Full path to the DS1 input file.
    ds1_is_nxcansas : bool
        True if DS1 was read as a proper NXcanSAS HDF5 file.
    q, I, dI : ndarray
        Merged Q, intensity, and uncertainty arrays.
    dQ : ndarray or None
        Merged Q-resolution array, or None.
    merge_result_dict : dict
        Keys: scale, q_shift, background, chi_squared, q_overlap_min,
        q_overlap_max, scale_dataset, fit_scale, fit_qshift, fit_background,
        split_at_left_cursor.  Values are scalars or booleans.
    ds2_path : Path or None
        Full path to DS2 input file (for provenance only).
    output_stem_suffix : str
        Appended to DS1 stem for the output filename.
    ds1_label, ds2_label : Path or None
        The files the user named, when *ds1_path* / *ds2_path* are the HDF5
        siblings they were converted to (text input). They name the output
        and are recorded in the provenance; the paths are what get read.

    On any failure after the output file is started it is deleted.

    Returns
    -------
    Path
        Full path of the written output file.
    """
    output_folder = Path(output_folder)
    ds1_path = Path(ds1_path)

    # Strip points with non-positive / non-finite Q or I before writing.
    # See _strip_nonpositive_intensities() for the rationale.
    q, I, dI, dQ, n_stripped = _strip_nonpositive_intensities(q, I, dI, dQ)
    if n_stripped:
        log.info(f"[data_merge] Stripped {n_stripped} non-positive/non-finite "
                 f"point(s) before saving merged data.")
    if len(q) < 2:
        raise ValueError(
            f"After stripping non-positive intensities only {len(q)} point(s) "
            f"remain — refusing to save an empty/degenerate merged dataset."
        )

    # Determine output filename
    label1 = Path(ds1_label) if ds1_label is not None else ds1_path
    label2 = Path(ds2_label) if ds2_label is not None else ds2_path
    stem = label1.stem
    out_path = merged_output_path(output_folder, ds1_path, ds1_is_nxcansas,
                                  ds1_label=ds1_label,
                                  output_stem_suffix=output_stem_suffix)

    output_folder.mkdir(parents=True, exist_ok=True)

    try:
        if ds1_is_nxcansas:
            # Copy DS1 file, strip results, replace data arrays
            _copy_and_strip_results(ds1_path, out_path)
            replace_nxcansas_data(out_path, q, I, dI, dQ, context="merged data")
            # The copied file may contain a stale slit-smeared (_SMR) twin of DS1
            # that no longer matches the merged default entry — drop it so a later
            # prefer_slit_smeared load can't silently return the wrong curve.
            n_smr = _drop_smr_entries(out_path)
            if n_smr:
                log.info(f"[data_merge] Removed {n_smr} stale _SMR entry(ies) "
                         f"from the merged output.")
        else:
            # Create fresh NXcanSAS file
            sample_name = stem
            create_nxcansas_file(out_path, q, I, error=dI, sample_name=sample_name)
            # Add dQ if available
            if dQ is not None:
                _append_dq(out_path, dQ, sample_name)

        # Carry the source metadata across (issue #21).  DS1's groups arrive with
        # the file copy on the NXcanSAS path; on the fresh-file path there is
        # nothing yet, so copy them under their plain names.  DS2's always need an
        # explicit copy, under a suffix, so they cannot collide with DS1's.
        if not ds1_is_nxcansas:
            res1 = _copy_metadata_groups(ds1_path, out_path, suffix=None)
            if res1['copied']:
                log.info(f"[data_merge] Carried DS1 metadata into the fresh output: "
                         f"{', '.join(res1['copied'])}")

        if ds2_path is not None:
            tech = _detect_technique(ds2_path)
            suffix = tech if tech != 'unknown' else 'ds2'
            res2 = _copy_metadata_groups(ds2_path, out_path, suffix=suffix)
            if res2['copied']:
                log.info(f"[data_merge] Carried DS2 ({tech}) metadata into the output: "
                         f"{', '.join(res2['copied'])}")
            if res2['skipped']:
                log.info(f"[data_merge] Skipped {len(res2['skipped'])} bulk dataset(s) "
                         f"from DS2 (raw detector images are not carried into a "
                         f"merged 1-D file).")

        # When the merged curve is slit smeared, mark the output so downstream
        # tools auto-detect it (writes scalar dQl + Q@resolutions).
        sl_merged = float(merge_result_dict.get('slit_length_merged', 0.0) or 0.0)
        if sl_merged > 0:
            _append_dql(out_path, sl_merged)

        # Append provenance group
        _append_merge_provenance(out_path, merge_result_dict, label1, label2)
    except BaseException:
        # Never leave a plausible-looking output behind a failure.
        out_path.unlink(missing_ok=True)
        raise
    return out_path


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------




def _append_merge_provenance(
    filepath: Path,
    merge_result_dict: dict,
    ds1_path: Path,
    ds2_path: Optional[Path],
) -> None:
    """Append ``entry/data_merge_results`` NXprocess group with merge parameters."""
    with open_h5(filepath, 'a') as f:
        with replacing_group(f, 'entry/data_merge_results') as grp:
            grp.attrs['NX_class'] = 'NXprocess'
            grp.attrs['program'] = 'pyirena'
            grp.attrs['version'] = '1.0'
            grp.attrs['timestamp'] = datetime.now().isoformat()

            # Store source filenames as string datasets (visible in HDF5 viewer)
            # and as group attributes (for quick programmatic access).
            ds1_str = str(ds1_path)
            ds2_str = str(ds2_path) if ds2_path else ''
            grp.create_dataset('ds1_file', data=ds1_str)
            grp.create_dataset('ds2_file', data=ds2_str)
            grp.attrs['ds1_path'] = ds1_str   # keep attr for backwards compatibility
            grp.attrs['ds2_path'] = ds2_str

            # Store merge parameters as scalar datasets (visible in HDF5 viewer)
            for key, value in merge_result_dict.items():
                if isinstance(value, bool):
                    grp.create_dataset(key, data=int(value))
                elif value is None:
                    grp.create_dataset(key, data=float('nan'))
                else:
                    grp.create_dataset(key, data=value)
