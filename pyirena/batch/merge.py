"""
pyirena.batch.merge — Headless data merging (merge_data).

Split from the original monolithic pyirena/batch.py (no behavior change).
"""

from __future__ import annotations

import json
import logging
import traceback
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Optional, Union

import numpy as np

from pyirena.logging_setup import ensure_console_output as _ensure_console

if TYPE_CHECKING:
    pass

log = logging.getLogger(__name__)

from pyirena.batch._common import _error_or_generated, _load_data, batch_failure

# ---------------------------------------------------------------------------
# Data Merge
# ---------------------------------------------------------------------------

def merge_data(
    file1: Union[str, Path],
    file2: Union[str, Path],
    config_file: Optional[Union[str, Path]] = None,
    save_to_nexus: bool = True,
    output_folder: Optional[Union[str, Path]] = None,
    verbose: bool = True,
) -> Dict:
    """Headless merge: load two SAS files, optimise merge parameters, save result.

    Parameters
    ----------
    file1 : str or Path
        DS1 file (lower Q, assumed absolute intensity scale).  Accepts .h5,
        .hdf5, .hdf (NXcanSAS or generic HDF5) or .dat/.txt (text).
    file2 : str or Path
        DS2 file (higher Q).  Same supported formats as file1.
    config_file : str or Path or None
        JSON file with merge parameters.  Expected keys (all optional):
        ``q_overlap_min``, ``q_overlap_max``, ``scale_dataset`` (1 or 2),
        ``fit_scale`` (bool), ``fixed_scale_value`` (float),
        ``qshift_dataset`` (0/1/2), ``fit_qshift`` (bool),
        ``fixed_qshift_value`` (float), ``fit_background`` (bool),
        ``fixed_background_value`` (float), ``split_at_left_cursor`` (bool).
        Missing keys fall back to defaults (scale DS2, no Q-shift, background
        always fitted, include overlap in output). At least one of
        ``fit_scale`` / ``fit_background`` must stay True.
    save_to_nexus : bool
        If True, write merged data to a NXcanSAS file.
    output_folder : str or Path or None
        Directory for the output file.  If None, a folder named
        ``{folder1_name}_merged`` is created next to DS1's parent folder.
    verbose : bool
        Print progress to stdout.

    Returns
    -------
    dict
        ``{'q', 'I', 'dI', 'dQ', 'scale', 'q_shift', 'background',
        'chi_squared', 'success', 'message', 'output_path', 'output_file'}``.
        Never None: a failure that leaves no result (unreadable config or data, an exception) returns ``{'success': False, 'message', 'stage', 'output_file': None}`` (``batch._common.batch_failure``; None before 1.5.0).
    """
    _ensure_console()
    from pyirena.core.data_merge import DataMerge, MergeConfig

    file1 = Path(file1)
    file2 = Path(file2)

    # ── Load data ────────────────────────────────────────────────────────────
    data1 = _load_data(file1)
    data2 = _load_data(file2)
    if data1 is None or data2 is None:
        return batch_failure(f"Could not load {file1.name if data1 is None else file2.name}.", 'load')

    q1 = data1['Q'];  I1 = data1['Intensity']
    dI1, gen1 = _error_or_generated(data1)
    q2 = data2['Q'];  I2 = data2['Intensity']
    dI2, gen2 = _error_or_generated(data2)
    generated = gen1 if gen1 is not None else gen2
    dQ1 = data1.get('dQ')
    dQ2 = data2.get('dQ')

    # ── Validate data quality ─────────────────────────────────────────────────
    for label, q, I in (('DS1', q1, I1), ('DS2', q2, I2)):
        valid = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
        if not np.any(valid):
            log.error(f"[merge_data] {label} has no valid (finite, positive) data points — skipping.")
            return batch_failure(f"{label} has no valid (finite, positive) data points.", 'input')
        if int(np.sum(valid)) < 3:
            log.error(f"[merge_data] {label} has fewer than 3 valid data points — skipping.")
            return batch_failure(f"{label} has fewer than 3 valid data points.", 'input')
    if float(q1.max()) <= float(q2.min()):
        log.error(f"[merge_data] No Q overlap: DS1 ends at {q1.max():.4g}, "
              f"DS2 starts at {q2.min():.4g} — skipping.")
        return batch_failure(f"No Q overlap: DS1 ends at {q1.max():.4g}, DS2 starts at {q2.min():.4g}.", 'input')

    # ── Build MergeConfig ─────────────────────────────────────────────────────
    cfg_dict: Dict = {}
    if config_file is not None:
        config_file = Path(config_file)
        if not config_file.exists():
            if verbose:
                log.error(f"[merge_data] Config file not found: {config_file}")
        else:
            try:
                with open(config_file, encoding='utf-8') as fh:
                    cfg_dict = json.load(fh)
            except Exception as exc:
                if verbose:
                    log.error(f"[merge_data] Cannot read config file: {exc}")

    # Determine Q overlap range
    q_overlap_min = cfg_dict.get('q_overlap_min')
    q_overlap_max = cfg_dict.get('q_overlap_max')
    if q_overlap_min is None or q_overlap_max is None:
        # Auto-detect: 10th–90th percentile of the Q intersection
        q_max1 = float(q1.max());  q_min2 = float(q2.min())
        if q_max1 <= q_min2:
            if verbose:
                log.info(f"[merge_data] No Q overlap detected between DS1 "
                      f"(max {q_max1:.4g}) and DS2 (min {q_min2:.4g}).")
            return batch_failure(f"No Q overlap detected between DS1 (max {q_max1:.4g}) and DS2 (min {q_min2:.4g}).", 'input')
        q_ov_lo = max(float(q1.min()), float(q2.min()))
        q_ov_hi = min(float(q1.max()), float(q2.max()))
        q_overlap_min = q_ov_lo + 0.1 * (q_ov_hi - q_ov_lo)
        q_overlap_max = q_ov_hi - 0.1 * (q_ov_hi - q_ov_lo)
        if verbose:
            log.info(f"[merge_data] Auto overlap range: "
                  f"[{q_overlap_min:.4g}, {q_overlap_max:.4g}] Å⁻¹")

    # Slit-smearing provenance of the two inputs (from the NXcanSAS dQl).
    # A config override is allowed but the file-derived value is trusted.
    sl1 = float(cfg_dict.get('slit_length_ds1', data1.get('slit_length', 0.0)) or 0.0)
    sl2 = float(cfg_dict.get('slit_length_ds2', data2.get('slit_length', 0.0)) or 0.0)

    config = MergeConfig(
        q_overlap_min=float(q_overlap_min),
        q_overlap_max=float(q_overlap_max),
        fit_scale=bool(cfg_dict.get('fit_scale', True)),
        scale_dataset=int(cfg_dict.get('scale_dataset', 2)),
        fixed_scale_value=float(cfg_dict.get('fixed_scale_value', 1.0)),
        fit_qshift=bool(cfg_dict.get('fit_qshift', False)),
        fixed_qshift_value=float(cfg_dict.get('fixed_qshift_value', 0.0)),
        qshift_dataset=int(cfg_dict.get('qshift_dataset', 0)),
        fit_background=bool(cfg_dict.get('fit_background', True)),
        fixed_background_value=float(cfg_dict.get('fixed_background_value', 0.0)),
        split_at_left_cursor=bool(cfg_dict.get('split_at_left_cursor', False)),
        slit_length_ds1=sl1,
        slit_length_ds2=sl2,
    )
    if not config.fit_scale and not config.fit_background:
        log.error(f"[merge_data] Nothing to optimise for '{file1.name}' + "
                  f"'{file2.name}': fit_scale and fit_background are both "
                  "False — skipping.")
        return batch_failure("Nothing to optimise: fit_scale and fit_background are both False.", 'config')

    # ── Optimise ──────────────────────────────────────────────────────────────
    engine = DataMerge()
    if verbose:
        log.info("[merge_data] Optimising merge …")
    try:
        result = engine.optimize(q1, I1, dI1, q2, I2, dI2, config)
    except Exception as exc:
        log.error(f"[merge_data] Merge optimisation failed for "
              f"'{file1.name}' + '{file2.name}':\n{traceback.format_exc()}")
        return batch_failure(f"Merge optimisation failed: {exc}", 'fit')
    if verbose:
        status = "OK" if result.success else "FAILED"
        log.info(f"[merge_data] {status}  scale={result.scale:.4g}  "
              f"bg={result.background:.4g}  χ²={result.chi_squared:.4g}  "
              f"n_pts={result.n_overlap_points}  msg={result.message}")

    # ── Merge arrays ──────────────────────────────────────────────────────────
    try:
        q_m, I_m, dI_m, dQ_m = engine.merge(
            q1, I1, dI1, dQ1, q2, I2, dI2, dQ2, result, config
        )
    except Exception as exc:
        log.error(f"[merge_data] Merge array assembly failed for "
              f"'{file1.name}' + '{file2.name}':\n{traceback.format_exc()}")
        return batch_failure(f"Merge array assembly failed: {exc}", 'result')

    # ── Save ──────────────────────────────────────────────────────────────────
    out_path: Optional[Path] = None
    if save_to_nexus:
        from pyirena.io.nxcansas_data_merge import save_merged_data

        if output_folder is None:
            parent = file1.parent.parent if file1.parent.parent != file1.parent else file1.parent
            output_folder = parent / f"{file1.parent.name}_merged"

        merge_result_dict = {
            'scale': result.scale,
            'q_shift': result.q_shift,
            'background': result.background,
            'chi_squared': result.chi_squared,
            'n_overlap_points': result.n_overlap_points,
            'q_overlap_min': config.q_overlap_min,
            'q_overlap_max': config.q_overlap_max,
            'scale_dataset': config.scale_dataset,
            'fit_scale': config.fit_scale,
            'qshift_dataset': config.qshift_dataset,
            'fit_qshift': config.fit_qshift,
            'fit_background': config.fit_background,
            'split_at_left_cursor': config.split_at_left_cursor,
            'slit_length_ds1': config.slit_length_ds1,
            'slit_length_ds2': config.slit_length_ds2,
            'slit_length_merged': result.slit_length_merged,
            'is_slit_smeared_merged': result.is_slit_smeared_merged,
        }
        if result.slit_warning and verbose:
            log.warning(f"[merge_data] {result.slit_warning}")
        if generated is not None:
            merge_result_dict.update(generated)
        try:
            out_path = save_merged_data(
                output_folder=Path(output_folder),
                # The HDF5 files actually read; the user's names for labels.
                ds1_path=Path(data1['filepath']),
                ds1_is_nxcansas=data1.get('is_nxcansas', False),
                q=q_m, I=I_m, dI=dI_m, dQ=dQ_m,
                merge_result_dict=merge_result_dict,
                ds2_path=Path(data2['filepath']),
                ds1_label=file1,
                ds2_label=file2,
            )
            if verbose:
                log.info(f"[merge_data] Saved → {out_path}")
        except Exception as exc:
            if verbose:
                log.error(f"[merge_data] Save error: {exc}")

    return {
        'q': q_m, 'I': I_m, 'dI': dI_m, 'dQ': dQ_m,
        'scale': result.scale,
        'q_shift': result.q_shift,
        'background': result.background,
        'chi_squared': result.chi_squared,
        'success': result.success,
        'slit_length_merged': result.slit_length_merged,
        'is_slit_smeared_merged': result.is_slit_smeared_merged,
        'output_path': str(out_path) if out_path else None,
        # The same path under the key every batch function uses (1.5.0).
        'output_file': str(out_path) if out_path else None,
        'message': 'merged' if result.success else 'merge optimisation did not succeed',
    }
