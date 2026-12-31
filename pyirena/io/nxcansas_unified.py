"""
NXcanSAS I/O for Unified Fit results.

This module handles saving and loading Unified Fit results to/from NXcanSAS HDF5 files.
It creates proper NeXus structure following NXcanSAS standard and stores Unified Fit
model parameters, calculated intensities, and residuals.
"""

import logging
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

import h5py
import numpy as np

from pyirena.io._group_swap import replacing_group
from pyirena.io.h5open import open_h5
from pyirena.io.result_kind import (
    RESULT_KIND_ATTR,
    RESULT_KIND_CALCULATED,
    RESULT_KIND_FITTED,
    read_result_kind,
)

log = logging.getLogger(__name__)


def create_nxcansas_file(filepath: Path, q: np.ndarray, intensity: np.ndarray,
                         error: Optional[np.ndarray] = None,
                         sample_name: str = "data",
                         dq: Optional[np.ndarray] = None,
                         metadata: Optional[Dict] = None,
                         error_attrs: Optional[Dict] = None) -> None:
    """
    Create a new NXcanSAS HDF5 file with experimental data.

    Args:
        filepath: Path to output HDF5 file
        q: Q vector (1/Angstrom)
        intensity: Intensity data (1/cm)
        error: Error/uncertainty data (1/cm)
        sample_name: Name for the data entry
        dq: Optional Q resolution / Q uncertainty (1/Angstrom). Written as the
            `Qdev` dataset per the NXcanSAS standard.
        metadata: Optional dict of provenance / instrument / sample metadata.
            Recognised keys (all optional):
              - ``title`` → ``entry/title``
              - ``start_time`` / ``end_time`` → ``entry/start_time`` etc.
              - ``run`` → overrides the default ``"pyirena_run"`` run string
              - ``sample.<key>`` → datasets under ``entry/sample/<key>``
                (e.g. ``sample.name``, ``sample.thickness``, ``sample.temperature``)
              - ``instrument.<key>`` → datasets under ``entry/instrument/<key>``
                (e.g. ``instrument.name``, ``instrument.wavelength``)
              - ``source.<sub>`` → entry/raw_note/<sub>  (free-text provenance)

            Numeric values become float64 datasets; strings become UTF-8
            text datasets. Unknown top-level keys go into ``entry/notes/``
            as text datasets so nothing is lost in translation.
        error_attrs: Optional extra attributes for the ``Idev`` dataset — how
            the uncertainties were obtained when the source had none
            (:meth:`pyirena.core.uncertainty_estimate.UncertaintyEstimate.attrs`).
    """
    timestamp = datetime.now().isoformat()
    metadata = metadata or {}

    # 'Qdev' is a PER-POINT resolution parallel to Q. Writing anything else
    # there — most often a scalar slit length that a caller picked up from a
    # slit-smeared file — silently corrupts the resolution metadata, and the
    # bad value then reads back as a scalar forever. Drop it instead; a slit
    # length belongs in 'dQl' and is written separately by append_dql().
    if dq is not None:
        _dq = np.asarray(dq)
        if _dq.ndim != 1 or _dq.size != np.asarray(q).size:
            log.warning(
                "Ignoring non-conforming dq for %s: expected a 1-D array of "
                "length %d, got shape %s. If this is a slit length, pass it "
                "through append_dql()/slit_length instead of dq.",
                filepath.name, int(np.asarray(q).size), _dq.shape,
            )
            dq = None

    with open_h5(filepath, "w") as f:
        # Root attributes
        f.attrs['default'] = 'entry'
        f.attrs['file_name'] = filepath.name
        f.attrs['file_time'] = timestamp
        f.attrs['creator'] = 'pyirena'
        f.attrs['NeXus_version'] = '4.3.0'
        f.attrs['HDF5_version'] = h5py.version.hdf5_version
        f.attrs['h5py_version'] = h5py.version.version

        # Create entry group
        nxentry = f.create_group('entry')
        nxentry.attrs['NX_class'] = 'NXentry'
        nxentry.attrs['canSAS_class'] = 'SASentry'
        nxentry.attrs['default'] = sample_name
        nxentry.create_dataset('definition', data='NXsas')

        # Entry-level scalar metadata (title / times / run)
        title_val = metadata.get('title', sample_name)
        run_val = metadata.get('run', 'pyirena_run')

        # Create subentry for data
        data_path = f"entry/{sample_name}"
        nxdata_entry = f.create_group(data_path)
        nxdata_entry.attrs['NX_class'] = 'NXsubentry'
        nxdata_entry.attrs['canSAS_class'] = 'SASentry'
        nxdata_entry.attrs['default'] = 'sasdata'
        nxdata_entry.attrs['title'] = str(title_val)
        nxdata_entry.create_dataset('definition', data='NXcanSAS')
        nxdata_entry.create_dataset('title', data=str(title_val))
        nxdata_entry.create_dataset('run', data=str(run_val))

        # Optional entry-level timestamps
        for k in ('start_time', 'end_time'):
            if k in metadata and metadata[k] is not None:
                nxentry.create_dataset(k, data=str(metadata[k]))

        # ── sample / instrument groups ─────────────────────────────────────
        sample_meta = {k[len('sample.'):]: v for k, v in metadata.items()
                       if k.startswith('sample.')}
        if sample_meta:
            sample_grp = nxentry.create_group('sample')
            sample_grp.attrs['NX_class'] = 'NXsample'
            sample_grp.attrs['canSAS_class'] = 'SASsample'
            _write_meta_items(sample_grp, sample_meta)

        instr_meta = {k[len('instrument.'):]: v for k, v in metadata.items()
                      if k.startswith('instrument.')}
        if instr_meta:
            instr_grp = nxentry.create_group('instrument')
            instr_grp.attrs['NX_class'] = 'NXinstrument'
            instr_grp.attrs['canSAS_class'] = 'SASinstrument'
            _write_meta_items(instr_grp, instr_meta)
            # Hoist wavelength into a beam sub-group so canSAS readers can
            # find it at the expected NXcanSAS path.
            wl = instr_meta.get('wavelength', instr_meta.get('incident_wavelength'))
            if wl is not None:
                try:
                    wl_f = float(wl)
                    beam = instr_grp.create_group('beam')
                    beam.attrs['NX_class'] = 'NXbeam'
                    ds_wl = beam.create_dataset('incident_wavelength', data=wl_f)
                    ds_wl.attrs['units'] = 'angstrom'
                except (TypeError, ValueError):
                    pass

        # ── catch-all: anything not recognised goes into entry/notes ──────
        leftover = {k: v for k, v in metadata.items()
                    if not k.startswith(('sample.', 'instrument.'))
                    and k not in ('title', 'start_time', 'end_time', 'run')}
        if leftover:
            notes_grp = nxentry.create_group('notes')
            notes_grp.attrs['NX_class'] = 'NXnote'
            _write_meta_items(notes_grp, leftover)

        # Create sasdata group
        sasdata = nxdata_entry.create_group('sasdata')
        sasdata.attrs['NX_class'] = 'NXdata'
        sasdata.attrs['canSAS_class'] = 'SASdata'
        sasdata.attrs['signal'] = 'I'
        sasdata.attrs['I_axes'] = 'Q'

        # Store intensity data
        ds_i = sasdata.create_dataset('I', data=intensity)
        ds_i.attrs['units'] = '1/cm'
        ds_i.attrs['long_name'] = 'Intensity'
        if error is not None:
            ds_i.attrs['uncertainties'] = 'Idev'

        # Store Q data
        ds_q = sasdata.create_dataset('Q', data=q)
        ds_q.attrs['units'] = '1/angstrom'
        ds_q.attrs['long_name'] = 'Q'
        if dq is not None:
            ds_q.attrs['resolutions'] = 'Qdev'

        # Store error data if provided
        if error is not None:
            ds_err = sasdata.create_dataset('Idev', data=error)
            ds_err.attrs['units'] = '1/cm'
            ds_err.attrs['long_name'] = 'Uncertainties'
            for key, value in (error_attrs or {}).items():
                ds_err.attrs[key] = value

        # Store Q resolution if provided
        if dq is not None:
            ds_dq = sasdata.create_dataset('Qdev', data=dq)
            ds_dq.attrs['units'] = '1/angstrom'
            ds_dq.attrs['long_name'] = 'Q resolution'


def _write_meta_items(group: 'h5py.Group', items: Dict) -> None:
    """Write a flat dict of metadata into an HDF5 group.

    Numeric values become scalar float64 datasets; everything else is stored
    as a UTF-8 text dataset. Keys that contain dots are flattened with `_`
    so they map to legal HDF5 dataset names.
    """
    for key, val in items.items():
        if val is None:
            continue
        safe_key = key.replace('.', '_').replace('/', '_')
        if isinstance(val, (bool, np.bool_)):
            group.create_dataset(safe_key, data=int(val))
        elif isinstance(val, (int, np.integer)):
            group.create_dataset(safe_key, data=int(val))
        elif isinstance(val, (float, np.floating)):
            group.create_dataset(safe_key, data=float(val))
        else:
            group.create_dataset(safe_key, data=str(val))


def unified_level_result_fields(level) -> Dict:
    """The frozen result fields of one fitted level, as every writer stores them.

    Names are the saved-result names users and tables know (``RgCutoff``,
    not the model's ``RgCO``; ``correlated``, which a results-only reader
    cannot infer from ETA/PACK being nonzero). ``Invariant`` and ``Sv`` come
    from :func:`pyirena.core.unified.compute_invariant_sv` and are omitted
    when not computable. Shared by the control API and batch so the two
    cannot drift.
    """
    from pyirena.core.unified import compute_invariant_sv
    fields = {
        'G': float(level.G), 'Rg': float(level.Rg),
        'B': float(level.B), 'P': float(level.P),
        'RgCutoff': float(level.RgCO),
        'ETA': float(level.ETA), 'PACK': float(level.PACK),
        'correlated': bool(level.correlations),
    }
    invariant, sv = compute_invariant_sv(
        level.G, level.Rg, level.B, level.P, level.RgCO,
        level.ETA, level.PACK, level.correlations)
    if invariant is not None:
        fields['Invariant'] = invariant
    if sv is not None:
        fields['Sv'] = sv
    return fields


def save_unified_fit_results(filepath: Path,
                             q: np.ndarray,
                             intensity_data: np.ndarray,
                             intensity_model: np.ndarray,
                             residuals: np.ndarray,
                             levels: List[Dict],
                             background: float,
                             chi_squared: float,
                             num_levels: int,
                             error: Optional[np.ndarray] = None,
                             uncertainties: Optional[Dict] = None,
                             setup_state: Optional[Dict] = None,
                             fit_quality: Optional[Dict] = None,
                             slit_length: float = 0.0,
                             intensity_model_ideal: Optional[np.ndarray] = None,
                             fit_q_range: Optional[tuple] = None,
                             result_kind: str = RESULT_KIND_FITTED) -> None:
    """
    Save Unified Fit results to NXcanSAS HDF5 file.

    Creates or appends to NXcanSAS file with Unified Fit results including
    model parameters, calculated intensity, and residuals.

    Args:
        filepath: Path to HDF5 file (will be created if doesn't exist)
        q: Q vector (1/Angstrom)
        intensity_data: Experimental intensity (1/cm)
        intensity_model: Calculated model intensity (1/cm)
        residuals: Fit residuals with the fit's weighting — ``(I - model)/σ``
            when *error* is given, else the unscaled ``I - model`` (unit
            weights). ``pyirena.core.fit_data.fit_residuals`` builds them.
        levels: List of level dictionaries with parameters (G, Rg, B, P, etc.)
        background: Background value
        chi_squared: Chi-squared value from fit
        num_levels: Number of levels used
        error: Error/uncertainty data (1/cm), optional
        uncertainties: Monte Carlo parameter uncertainties (std devs), optional.
            Structure: {'levels': [{'G': float, 'Rg': float, ...}, ...],
                        'background': float}
            Non-zero values are stored as  <param>_err  attributes on each level
            group and as  background_err  on the unified_fit_results group.
        setup_state: Optional full GUI state dict (as produced by
            ``UnifiedFitPanel.get_current_state()``).  Embedded as the
            ``_pyirena_config`` JSON attribute on ``unified_fit_results`` so the
            GUI can restore every control (fit flags, bounds, link options,
            cursors, …) after an AI-driven run.
        slit_length: Slit (half-)length in 1/Å used for smearing.  When > 0 the
            fit was slit smeared: ``intensity_model`` is the SMEARED model (it
            matches the data) and ``intensity_model_ideal`` should carry the
            pinhole model.  Stored as the ``slit_length`` /
            ``data_is_slit_smeared`` attributes so downstream readers can offer
            a smeared/ideal toggle.  ``0.0`` (default) => pinhole fit.
        fit_quality: Metrics from ``UnifiedFitModel.fit_quality()``, scored on
            the fitted points with the optimiser's parameter count. Callers
            should always pass it: the writer cannot tell fitted parameters
            from fixed ones, nor the fit range from the stored arrays, so
            without it no ``fit_quality`` group is written.
        fit_q_range: ``(q_min, q_max)`` of the points the fit used, stored as
            ``fit_q_min`` / ``fit_q_max`` attributes; the stored arrays may
            cover the whole measured range.
        intensity_model_ideal: Pinhole (ideal) model on the same Q grid, written
            as ``intensity_model_ideal`` only when ``slit_length > 0``.
        result_kind: ``"fitted"`` (default) or ``"calculated"`` — a model
            computed from the parameters without a fit (model-data templates,
            or Store without fitting).  Stored as the ``result_kind``
            attribute.  For a calculated model ``chi_squared`` is written as
            NaN, and *uncertainties*, *fit_quality*, *fit_q_range* and any
            ``<param>_err`` keys in *levels* are not written: they belong to
            a fit, whatever was passed.
    """
    if result_kind not in (RESULT_KIND_FITTED, RESULT_KIND_CALCULATED):
        raise ValueError(f"result_kind must be 'fitted' or 'calculated', got {result_kind!r}")
    if result_kind == RESULT_KIND_CALCULATED:
        # Fit-only items never go with a calculated model.
        chi_squared = np.nan
        uncertainties = fit_quality = fit_q_range = None
        levels = [{k: v for k, v in d.items() if not k.endswith('_err')} for d in levels]
    timestamp = datetime.now().isoformat()

    # Open or create file
    with open_h5(filepath, "a") as f:
        # Ensure entry exists
        if 'entry' not in f:
            # Create basic NXcanSAS structure
            f.attrs['default'] = 'entry'
            f.attrs['file_name'] = filepath.name
            f.attrs['file_time'] = timestamp
            f.attrs['creator'] = 'pyirena'
            f.attrs['NeXus_version'] = '4.3.0'
            f.attrs['HDF5_version'] = h5py.version.hdf5_version
            f.attrs['h5py_version'] = h5py.version.version

            nxentry = f.create_group('entry')
            nxentry.attrs['NX_class'] = 'NXentry'
            nxentry.attrs['canSAS_class'] = 'SASentry'
            nxentry.create_dataset('definition', data='NXsas')

        nxentry = f['entry']

        # Create or replace Unified Fit results group
        unified_path = 'entry/unified_fit_results'
        with replacing_group(f, unified_path) as unified_group:
            unified_group.attrs['NX_class'] = 'NXprocess'
            unified_group.attrs['analysis_type'] = 'Unified Fit'
            unified_group.attrs['program'] = 'pyirena'
            unified_group.attrs['timestamp'] = timestamp
            unified_group.attrs['num_levels'] = np.int32(num_levels)
            # Fitted, or only calculated from the parameters (no χ² then).
            unified_group.attrs[RESULT_KIND_ATTR] = result_kind
            # Slit-smearing provenance: when slit_length > 0 the stored
            # intensity_model is the SMEARED curve (it matches the data), and
            # intensity_model_ideal (below) holds the pinhole model.  These attrs
            # are the discriminator legacy readers lack.
            unified_group.attrs['slit_length'] = np.float64(slit_length)
            unified_group.attrs['data_is_slit_smeared'] = np.int32(1 if slit_length > 0 else 0)
            # Store fit results as scalar datasets (browseable/collectable in HDF5 viewer)
            unified_group.create_dataset('background', data=float(background))
            unified_group.create_dataset('chi_squared', data=float(chi_squared))
            if uncertainties is not None:
                bg_err = uncertainties.get('background', 0.0)
                if bg_err > 0.0:
                    unified_group.create_dataset('background_err', data=float(bg_err))

            # Store Q vector
            ds_q = unified_group.create_dataset('Q', data=q)
            ds_q.attrs['units'] = '1/angstrom'
            ds_q.attrs['long_name'] = 'Q vector'

            # Store experimental data
            ds_data = unified_group.create_dataset('intensity_data', data=intensity_data)
            ds_data.attrs['units'] = '1/cm'
            ds_data.attrs['long_name'] = 'Experimental intensity'

            if error is not None:
                ds_err = unified_group.create_dataset('intensity_error', data=error)
                ds_err.attrs['units'] = '1/cm'
                ds_err.attrs['long_name'] = 'Experimental uncertainty'

            # Store model intensity (SMEARED when the fit used slit smearing, so it
            # matches the data it was fitted to; name kept for back-compat).
            ds_model = unified_group.create_dataset('intensity_model', data=intensity_model)
            ds_model.attrs['units'] = '1/cm'
            ds_model.attrs['long_name'] = (
                'Unified Fit model intensity (slit smeared)' if slit_length > 0
                else 'Unified Fit model intensity'
            )

            # Store the ideal (pinhole) model alongside so downstream consumers can
            # offer a smeared/ideal toggle.  Only written for slit-smeared fits.
            if slit_length > 0 and intensity_model_ideal is not None:
                ds_ideal = unified_group.create_dataset(
                    'intensity_model_ideal', data=intensity_model_ideal)
                ds_ideal.attrs['units'] = '1/cm'
                ds_ideal.attrs['long_name'] = 'Unified Fit model intensity (ideal/pinhole)'

            # Store residuals
            ds_resid = unified_group.create_dataset('residuals', data=residuals)
            ds_resid.attrs['long_name'] = (
                'Fit residuals (I - model)/sigma' if error is not None
                else 'Fit residuals I - model (no uncertainties, unit weights)')
            if fit_q_range is not None:
                unified_group.attrs['fit_q_min'] = float(fit_q_range[0])
                unified_group.attrs['fit_q_max'] = float(fit_q_range[1])

            # Store level parameters (and MC uncertainties if available)
            for i, level_params in enumerate(levels):
                level_num = i + 1
                level_group = unified_group.create_group(f'level_{level_num}')
                level_group.attrs['level_number'] = np.int32(level_num)

                for param_name, param_value in level_params.items():
                    if isinstance(param_value, (bool, np.bool_)):
                        # Flags (e.g. 'correlated') as attributes: a results-only
                        # reader cannot infer them from the numbers. They used
                        # to be dropped silently.
                        level_group.attrs[param_name] = bool(param_value)
                    elif isinstance(param_value, (int, float, np.integer, np.floating)):
                        # Numeric params as scalar datasets (browseable/collectable).
                        # numpy scalars (np.float32, np.int32, ...) count too;
                        # they used to be dropped silently.
                        level_group.create_dataset(param_name, data=float(param_value))
                    elif isinstance(param_value, str):
                        # String params stay as attributes
                        level_group.attrs[param_name] = param_value

                # Store MC uncertainties as <param>_err scalar datasets (non-zero only)
                if uncertainties is not None and i < len(uncertainties.get('levels', [])):
                    ud = uncertainties['levels'][i]
                    for param_key in ('G', 'Rg', 'B', 'P', 'ETA', 'PACK'):
                        err_val = ud.get(param_key, 0.0)
                        if err_val > 0.0:
                            # The GUI's level dicts already carry <param>_err keys
                            # (shared with the report builder), so the loop above
                            # may have written this name.  ``uncertainties`` is
                            # authoritative: replace rather than collide.
                            err_name = f'{param_key}_err'
                            if err_name in level_group:
                                del level_group[err_name]
                            level_group.create_dataset(err_name, data=float(err_val))

            # Robust fit-quality metrics under fit_quality/, as the caller scored
            # them on the fitted points (UnifiedFitModel.fit_quality()). This
            # writer used to recompute them from all stored points, counting
            # every numeric level entry as a free parameter, so the saved
            # reduced χ² differed from the live fit.
            if fit_quality is not None:
                from pyirena.io.nxcansas_fit_quality import write_fit_quality
                write_fit_quality(unified_group, fit_quality)

            # Embed the full GUI setup so the panel can round-trip from this file.
            if setup_state is not None:
                from pyirena.io.setup_config import write_setup_config
                write_setup_config(unified_group, "unified_fit", setup_state)

            log.info(f"Saved Unified Fit results to {filepath}")


def load_unified_fit_results(filepath: Path) -> Dict:
    """
    Load Unified Fit results from NXcanSAS HDF5 file.

    Args:
        filepath: Path to HDF5 file containing Unified Fit results

    Returns:
        Dictionary containing:
            - Q: Q vector
            - intensity_data: Experimental intensity
            - intensity_model: Model intensity
            - residuals: Fit residuals
            - intensity_error: Experimental uncertainty (if available)
            - num_levels: Number of levels
            - background: Background value
            - chi_squared: Chi-squared value
            - background_err: Monte Carlo uncertainty of the background, or
              None when no Monte Carlo run was saved
            - levels: List of dictionaries with level parameters
            - timestamp: When fit was saved
            - result_kind: 'fitted', or 'calculated' for a model stored
              without a fit (chi_squared NaN); 'fitted' for older files
    """
    results = {}

    with open_h5(filepath, "r") as f:
        if 'entry/unified_fit_results' not in f:
            raise ValueError(f"No Unified Fit results found in {filepath}")

        unified = f['entry/unified_fit_results']

        # Load global attributes
        results['num_levels'] = unified.attrs['num_levels']
        results['timestamp'] = unified.attrs['timestamp']
        results['program'] = unified.attrs.get('program', 'unknown')
        # 'calculated' = model stored without a fit (χ² NaN); older files: 'fitted'.
        results['result_kind'] = read_result_kind(unified.attrs)
        # background and chi_squared: try dataset (new format) then attr (old format)
        results['background'] = (
            float(unified['background'][()]) if 'background' in unified
            else unified.attrs.get('background', 0.0)
        )
        results['chi_squared'] = (
            float(unified['chi_squared'][()]) if 'chi_squared' in unified
            else unified.attrs.get('chi_squared', np.nan)
        )
        # Monte Carlo uncertainty of the background, written only when MC ran
        # and gave a positive value (None otherwise, and for older files).
        results['background_err'] = (
            float(unified['background_err'][()]) if 'background_err' in unified
            else None
        )

        # Load arrays
        results['Q'] = unified['Q'][:]
        results['intensity_data'] = unified['intensity_data'][:]
        results['intensity_model'] = unified['intensity_model'][:]
        results['residuals'] = unified['residuals'][:]

        if 'intensity_error' in unified:
            results['intensity_error'] = unified['intensity_error'][:]
        else:
            results['intensity_error'] = None

        # Slit-smearing provenance (absent => legacy pinhole file).
        results['slit_length'] = float(unified.attrs.get('slit_length', 0.0))
        results['data_is_slit_smeared'] = bool(
            unified.attrs.get('data_is_slit_smeared', 0))
        results['intensity_model_ideal'] = (
            unified['intensity_model_ideal'][:]
            if 'intensity_model_ideal' in unified else None
        )

        # Robust fit-quality metrics (None for files written before this feature)
        from pyirena.io.nxcansas_fit_quality import read_fit_quality
        results['fit_quality'] = read_fit_quality(unified)

        # Load level parameters
        results['levels'] = []
        for i in range(results['num_levels']):
            level_num = i + 1
            level_path = f'level_{level_num}'

            if level_path in unified:
                level_group = unified[level_path]
                level_params = {}

                # New format: numeric params stored as scalar datasets
                for key, item in level_group.items():
                    if isinstance(item, h5py.Dataset) and item.shape == ():
                        try:
                            level_params[key] = float(item[()])
                        except (TypeError, ValueError):
                            level_params[key] = item[()]

                # Backward compat: also read attrs not yet covered as datasets
                for key in level_group.attrs.keys():
                    if key not in level_params:
                        level_params[key] = level_group.attrs[key]

                # The results name is RgCutoff; files saved by
                # pyirena.api.control.save_fit before 2026-11-16 wrote RgCO.
                if 'RgCutoff' not in level_params and 'RgCO' in level_params:
                    level_params['RgCutoff'] = level_params.pop('RgCO')
                if 'correlated' in level_params:
                    level_params['correlated'] = bool(level_params['correlated'])

                results['levels'].append(level_params)

    log.info(f"Loaded Unified Fit results from {filepath}")
    log.debug(f"  - {results['num_levels']} levels, "
              f"chi2 = {results['chi_squared']:.4f}, "
              f"timestamp {results['timestamp']}")

    return results


def get_output_filepath(input_path: Path, is_nxcansas: bool = False) -> Path:
    """
    Determine output filepath for storing results.

    If input is already NXcanSAS, use it. Otherwise, create new file
    with "_NX.h5" suffix.

    Args:
        input_path: Original input file path
        is_nxcansas: Whether input is already NXcanSAS format

    Returns:
        Path to use for output file

    Examples:
        mydata.dat (not NXcanSAS) -> mydata_NX.h5
        mydata.txt (not NXcanSAS) -> mydata_NX.h5
        mydata.h5 (not NXcanSAS) -> mydata_NX.h5
        mydata.h5 (is NXcanSAS) -> mydata.h5 (same file)
    """
    if is_nxcansas:
        # Already NXcanSAS - use same file
        return input_path
    else:
        # Create new file with _NX.h5 extension
        # For .dat, .txt, or non-NXcanSAS .h5 files
        stem = input_path.stem
        new_name = f"{stem}_NX.h5"
        return input_path.parent / new_name


def print_unified_fit_results(results: Dict) -> None:
    """
    Pretty print Unified Fit results to console.

    Args:
        results: Dictionary from load_unified_fit_results()
    """
    print("\n" + "="*70)
    print("UNIFIED FIT RESULTS")
    print("="*70)
    print(f"Program: {results['program']}")
    print(f"Timestamp: {results['timestamp']}")
    print(f"Number of levels: {results['num_levels']}")
    print(f"Background: {results['background']:.3e} (1/cm)")
    print(f"Chi-squared: {results['chi_squared']:.4f}")
    print(f"Data points: {len(results['Q'])}")
    print()

    for i, level in enumerate(results['levels']):
        level_num = i + 1
        print(f"Level {level_num}:")
        print(f"  G  = {level.get('G', 0):.3e}")
        print(f"  Rg = {level.get('Rg', 0):.3e} Å")
        print(f"  B  = {level.get('B', 0):.3e}")
        print(f"  P  = {level.get('P', 0):.3f}")

        if level.get('RgCutoff', 0) > 0.01:
            print(f"  RgCutoff = {level['RgCutoff']:.3e} Å")

        if level.get('correlated', False):
            print(f"  ETA  = {level.get('ETA', 0):.1f} Å")
            print(f"  PACK = {level.get('PACK', 0):.2f}")

        if 'Sv' in level and level['Sv'] != 'N/A':
            print(f"  Sv = {level['Sv']:.3e} m²/cm³")

        if 'Invariant' in level and level['Invariant'] != 'N/A':
            print(f"  Invariant = {level['Invariant']:.3e} cm⁻⁴")

        print()

    print("="*70)


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 2:
        print("Usage: python -m pyirena.io.nxcansas_unified <filepath>")
        print("       Loads and displays Unified Fit results from HDF5 file")
        sys.exit(1)

    filepath = Path(sys.argv[1])

    if not filepath.exists():
        print(f"Error: File not found: {filepath}")
        sys.exit(1)

    try:
        results = load_unified_fit_results(filepath)
        print_unified_fit_results(results)
    except Exception as e:
        print(f"Error loading file: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


# ---------------------------------------------------------------------------
# Data Selector results table (io/results_table.py calls this)
# ---------------------------------------------------------------------------

_TABLE_LEVEL_PARAMS = ('G', 'G_err', 'Rg', 'Rg_err', 'B', 'B_err', 'P', 'P_err',
                       'RgCutoff', 'ETA', 'ETA_err', 'PACK', 'PACK_err', 'correlated',
                       'Sv', 'Invariant')


def results_table(results: list) -> tuple:
    """Unified Fit columns of the Data Selector's results table.

    Args:
        results: :func:`load_unified_fit_results` dicts, one per file (None
            for a file without a Unified result).

    Returns:
        ``(headers, rows)``; one row per entry of *results*, empty cells None.
    """
    n_levels = max([len((r or {}).get('levels', [])) for r in results] + [0])
    headers = ['UF_chi2', 'UF_background', 'UF_background_err', 'UF_num_levels']
    headers += [f'L{lvl}_{p}' for lvl in range(1, n_levels + 1) for p in _TABLE_LEVEL_PARAMS]
    headers += ['UF_result_kind']      # last, so the other columns keep their place
    rows = []
    for r in results:
        if r is None:
            rows.append([None] * len(headers))
            continue
        row = [r.get('chi_squared'), r.get('background'), r.get('background_err'),
               r.get('num_levels')]
        levels = r.get('levels', [])
        for i in range(n_levels):
            lv = levels[i] if i < len(levels) else {}
            row += [lv.get(p) for p in _TABLE_LEVEL_PARAMS]
        row.append(r.get('result_kind', 'fitted'))
        rows.append(row)
    return headers, rows
