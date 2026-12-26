"""
NXcanSAS I/O for Sizes (size distribution) results.

Saves and loads size distribution fitting results in the same NXcanSAS HDF5
file that already contains experimental SAS data, mirroring the pattern used
by nxcansas_unified.py.  Results are stored under:

    entry/sizes_results   (NXprocess group)

Datasets stored
---------------
Q                  — Q vector [Å^-1]
intensity_data     — measured intensity [cm^-1]
intensity_error    — measurement uncertainty [cm^-1]  (if available)
intensity_model    — fitted model intensity [cm^-1]
residuals          — normalised residuals (I_data - I_model) / error
r_grid             — radius bin centres [Å]
distribution       — volume size distribution P(r) [volume fraction / Å]
number_dist        — number size distribution N(r) [1 / (cm³·Å)]
surface_dist       — surface-area size distribution S(r) = sv(r)·P(r) [1 / Å²]
cumul_vol_dist     — cumulative volume distribution (running integral from r_min)
cumul_num_dist     — cumulative number distribution (running integral from r_min) [1/cm³]
cumul_surf_dist    — cumulative surface-area distribution (running integral from r_min);
                     final value = total specific surface area [Å⁻¹]
distribution_std   — per-bin std of P(r) across Monte Carlo repetitions (if available)

Group attributes (fit results)
-------------------------------
chi_squared, volume_fraction, rg, n_iterations, q_power

Group attributes (model / grid setup)
--------------------------------------
shape, contrast, aspect_ratio,
r_min, r_max, n_bins, log_spacing,
background, power_law_B, power_law_P,
method, error_scale, fractional_error, fractional_error_value,
maxent_sky_background, maxent_stability, maxent_max_iter,
regularization_evalue, regularization_min_ratio,
tnnls_approach_param, tnnls_max_iter,
montecarlo_n_repetitions, montecarlo_convergence, montecarlo_max_iter,
power_law_q_min, power_law_q_max,
background_q_min, background_q_max,
cursor_q_min, cursor_q_max,
timestamp, program
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import Optional

import h5py
import numpy as np

from pyirena.io._group_swap import replacing_group
from pyirena.io._nxcansas_common import (
    CUMUL_NUMBER_DIST_UNITS,
    NUMBER_DIST_UNITS,
    read_number_dist,
)
from pyirena.io.h5open import open_h5

_GROUP = 'entry/sizes_results'

#: Value of the ``rg_definition`` attribute written since 1.5.0: ``rg`` is the
#: Guinier radius of gyration (``form_factors.ensemble_rg``).
RG_DEFINITION = 'guinier'

#: Monte-Carlo σ of the scalar results, stored as scalar datasets, with units.
MC_SCALAR_KEYS = (('rg_std', 'angstrom'), ('volume_fraction_std', ''),
                  ('peak_r_std', 'angstrom'))
_PROGRAM = 'pyirena.core.sizes'


def save_sizes_results(
    filepath: Path,
    q: np.ndarray,
    intensity_data: np.ndarray,
    intensity_model: np.ndarray,
    residuals: np.ndarray,
    r_grid: np.ndarray,
    distribution: np.ndarray,
    params: dict,
    intensity_error: Optional[np.ndarray] = None,
    distribution_std: Optional[np.ndarray] = None,
    setup_state: Optional[dict] = None,
    fit_quality: Optional[dict] = None,
    intensity_model_ideal: Optional[np.ndarray] = None,
    mc_uncertainty: Optional[dict] = None,
) -> None:
    """
    Save size distribution fitting results to an NXcanSAS HDF5 file.

    The file must already exist (created by ``create_nxcansas_file`` or the
    data selector workflow).  If a ``sizes_results`` group already exists it
    is deleted and recreated.

    Args:
        filepath:        Path to the existing NXcanSAS HDF5 file.
        q:               Q vector [Å^-1].
        intensity_data:  Measured intensity [cm^-1].
        intensity_model: Fitted model intensity [cm^-1].
        residuals:       Normalised residuals (I_data - I_model) / error.
        r_grid:          Radius bin centres [Å].
        distribution:    Size distribution P(r) [volume fraction / Å].
        params:          Dict of scalar metadata to store as group attributes.
                         All keys are optional.  Fit results:
                           ``chi_squared``, ``volume_fraction``, ``rg``,
                           ``n_iterations``, ``q_power``.
                         Model / grid setup:
                           ``shape``, ``contrast``, ``aspect_ratio``,
                           ``r_min``, ``r_max``, ``n_bins``, ``log_spacing``,
                           ``background``, ``power_law_B``, ``power_law_P``,
                           ``method``, ``error_scale``, ``uncertainty_mode``,
                           ``uncertainty_source``, ``uncertainty_note``,
                           ``maxent_sky_background``, ``maxent_stability``,
                           ``maxent_max_iter``, ``regularization_evalue``,
                           ``regularization_min_ratio``,
                           ``tnnls_approach_param``, ``tnnls_max_iter``,
                           ``montecarlo_n_repetitions``,
                           ``montecarlo_convergence``, ``montecarlo_max_iter``,
                           ``power_law_q_min``, ``power_law_q_max``,
                           ``background_q_min``, ``background_q_max``,
                           ``cursor_q_min``, ``cursor_q_max``.
        intensity_error:  Measurement uncertainty [cm^-1]; stored if provided.
        distribution_std: Per-bin std of P(r) across Monte Carlo repetitions;
                          stored if provided (Monte Carlo method only).
        mc_uncertainty:   Optional Monte-Carlo uncertainty summary — a
                          ``SizesDistribution.calculate_uncertainty_mc``
                          result.  When it is available, ``rg_std`` [Å],
                          ``volume_fraction_std`` and ``peak_r_std`` [Å] are
                          stored as scalar datasets (collectable / tabulated
                          like ``rg``), and ``mc_n_runs``, ``mc_n_ok``,
                          ``mc_sigma_source`` as attributes.  Files without
                          them read back as None.
        setup_state:      Optional full GUI state dict (the ``sizes`` section
                          from StateManager).  Embedded as the
                          ``_pyirena_config`` JSON attribute on
                          ``sizes_results`` so the GUI can restore every
                          control after an AI-driven run.
    """
    filepath = Path(filepath)
    timestamp = datetime.now().isoformat()

    mode = 'a' if filepath.exists() else 'w'
    with open_h5(filepath, mode) as f:
        with replacing_group(f, _GROUP) as grp:
            grp.attrs['NX_class'] = 'NXprocess'
            grp.attrs['program']   = _PROGRAM
            grp.attrs['timestamp'] = timestamp

            # Key fit results stored as scalar datasets (browseable/collectable in HDF5 viewer)
            _dataset_keys = ('chi_squared', 'volume_fraction', 'rg', 'r_rms_volume',
                             'n_iterations', 'q_power')
            for k in _dataset_keys:
                if k in params and params[k] is not None:
                    try:
                        grp.create_dataset(k, data=float(params[k]))
                    except (TypeError, ValueError):
                        grp.attrs[k] = params[k]
            # What 'rg' means (1.5.0): the Guinier radius of gyration. Files
            # without this attribute hold the volume-weighted RMS radius
            # there; load_sizes_results converts them (year-end review 52).
            grp.attrs['rg_definition'] = RG_DEFINITION

            # Monte-Carlo uncertainties of the scalar results (absent in older files)
            mc = mc_uncertainty or {}
            if mc.get('available'):
                for k, unit in MC_SCALAR_KEYS:
                    v = mc.get(k)
                    if v is not None and np.isfinite(v):
                        grp.create_dataset(k, data=float(v))
                        if unit:
                            grp[k].attrs['units'] = unit
                for k, attr in (('n_runs', 'mc_n_runs'), ('n_ok', 'mc_n_ok'),
                                ('sigma_source', 'mc_sigma_source')):
                    if mc.get(k) is not None:
                        grp.attrs[attr] = mc[k]

            # Model / grid setup stored as attributes (too many to be individual datasets)
            _attr_keys = (
                'shape', 'contrast', 'aspect_ratio',
                'r_min', 'r_max', 'n_bins', 'log_spacing',
                'background', 'power_law_B', 'power_law_P',
                'method', 'error_scale', 'fractional_error', 'fractional_error_value',
                # Which σ the fit used (1.5.0): mode 'data'|'estimate'|'fraction';
                # source 'data'|'estimated'|'fraction'; note says how.
                'uncertainty_mode', 'uncertainty_source', 'uncertainty_note',
                'maxent_sky_background', 'maxent_stability', 'maxent_max_iter',
                'regularization_evalue', 'regularization_min_ratio',
                'tnnls_approach_param', 'tnnls_max_iter',
                'montecarlo_n_repetitions',
                'montecarlo_convergence', 'montecarlo_max_iter',
                'power_law_q_min', 'power_law_q_max',
                'background_q_min', 'background_q_max',
                'cursor_q_min', 'cursor_q_max',
                # Slit-smearing provenance.
                'slit_length', 'data_is_slit_smeared',
            )
            for k in _attr_keys:
                if k in params and params[k] is not None:
                    grp.attrs[k] = params[k]

            # Store arrays
            grp.create_dataset('Q',                 data=q.astype('f8'),              compression='gzip')
            grp.create_dataset('intensity_data',    data=intensity_data.astype('f8'), compression='gzip')
            grp.create_dataset('intensity_model',   data=intensity_model.astype('f8'), compression='gzip')
            # Ideal (pinhole) model alongside the smeared one, for slit-smeared fits.
            if intensity_model_ideal is not None:
                grp.create_dataset('intensity_model_ideal',
                                   data=np.asarray(intensity_model_ideal, dtype='f8'),
                                   compression='gzip')
            grp.create_dataset('residuals',         data=residuals.astype('f8'),      compression='gzip')
            grp.create_dataset('r_grid',            data=r_grid.astype('f8'),         compression='gzip')
            grp.create_dataset('distribution',      data=distribution.astype('f8'),   compression='gzip')

            if intensity_error is not None:
                grp.create_dataset('intensity_error', data=intensity_error.astype('f8'), compression='gzip')
                # Where the σ came from, on the dataset itself (1.5.0).
                for k in ('uncertainty_source', 'uncertainty_note'):
                    if params.get(k):
                        grp['intensity_error'].attrs[k] = params[k]

            if distribution_std is not None:
                grp.create_dataset('distribution_std', data=distribution_std.astype('f8'), compression='gzip')
                grp['distribution_std'].attrs['units'] = 'volume_fraction/angstrom'

            # ── Derived distributions ────────────────────────────────────────────
            # Number distribution N(r) = P(r) / V(r), shape-aware via the particle
            # volume (sphere: (4/3)πr³; spheroid: ×AR).
            from pyirena.core.sizes import number_distribution
            _shape = params.get('shape', 'sphere')
            _ar = params.get('aspect_ratio', 1.0)
            num_dist, cumul_num = number_distribution(distribution, r_grid, _shape, _ar)

            # Cumulative volume distribution: running sum of the per-bin volume
            # fractions (core.sizes.bin_integrals); its last value is the
            # reported total volume fraction.
            from pyirena.core.sizes import bin_integrals
            cumul_vol = np.cumsum(bin_integrals(distribution, r_grid))

            grp.create_dataset('number_dist',    data=num_dist.astype('f8'),   compression='gzip')
            grp.create_dataset('cumul_vol_dist', data=cumul_vol.astype('f8'),  compression='gzip')
            grp.create_dataset('cumul_num_dist', data=cumul_num.astype('f8'),  compression='gzip')

            # Surface-area distribution S(r) = sv(r)·P(r), shape-aware via the
            # particle surface-to-volume ratio (sphere: 3/r; spheroid: C(AR)/r).
            # The cumulative surface's final value is the total specific surface
            # area (surface per unit sample volume, [Å⁻¹]).
            from pyirena.core.sizes import surface_distribution
            surf_dist, cumul_surf, specific_surface = surface_distribution(
                distribution, r_grid, shape=_shape, aspect_ratio=_ar,
            )
            grp.create_dataset('surface_dist',    data=surf_dist.astype('f8'),  compression='gzip')
            grp.create_dataset('cumul_surf_dist', data=cumul_surf.astype('f8'), compression='gzip')
            grp.create_dataset('specific_surface', data=float(specific_surface))

            # Units annotations
            grp['Q'].attrs['units']              = '1/angstrom'
            grp['intensity_data'].attrs['units'] = '1/cm'
            grp['intensity_model'].attrs['units'] = '1/cm'
            grp['r_grid'].attrs['units']         = 'angstrom'
            grp['distribution'].attrs['units']   = 'volume_fraction/angstrom'
            grp['number_dist'].attrs['units']    = NUMBER_DIST_UNITS
            grp['cumul_vol_dist'].attrs['units'] = 'volume_fraction'
            grp['cumul_num_dist'].attrs['units'] = CUMUL_NUMBER_DIST_UNITS
            grp['surface_dist'].attrs['units']    = '1/angstrom^2'   # Å² surface / Å³ sample / Å
            grp['cumul_surf_dist'].attrs['units'] = '1/angstrom'
            grp['specific_surface'].attrs['units'] = '1/angstrom'

            # Robust fit-quality metrics under fit_quality/.  Supplied by the caller
            # (sizes uses a background-subtracted basis the writer cannot reconstruct
            # on its own).
            from pyirena.io.nxcansas_fit_quality import write_fit_quality
            write_fit_quality(grp, fit_quality)

            # Embed the full GUI setup so the panel can round-trip from this file.
            if setup_state is not None:
                from pyirena.io.setup_config import write_setup_config
                write_setup_config(grp, "sizes", setup_state)


def load_sizes_results(filepath: Path) -> dict:
    """
    Load size distribution results from an NXcanSAS HDF5 file.

    Args:
        filepath: Path to the NXcanSAS HDF5 file.

    Returns:
        dict with keys:
            ``Q``, ``intensity_data``, ``intensity_model``, ``residuals``,
            ``r_grid``, ``distribution``, ``number_dist``,
            ``cumul_vol_dist``, ``cumul_num_dist``,
            ``intensity_error`` (may be None),
            and all scalar metadata stored as group attributes
            (fit results: ``chi_squared``, ``volume_fraction``, ``rg``
             (Guinier radius of gyration; converted on load for files
             before 1.5.0), ``r_rms_volume`` (volume-weighted RMS radius,
             Igor Irena's "Rg"), ``n_iterations``, ``q_power``; model setup: ``shape``,
             ``contrast``, ``aspect_ratio``, ``r_min``, ``r_max``,
             ``n_bins``, ``log_spacing``, ``background``, ``power_law_B``,
             ``power_law_P``, ``method``, ``error_scale``,
             ``maxent_sky_background``, ``maxent_stability``,
             ``maxent_max_iter``, ``regularization_evalue``,
             ``regularization_min_ratio``, ``tnnls_approach_param``,
             ``tnnls_max_iter``, ``power_law_q_min``, ``power_law_q_max``,
             ``background_q_min``, ``background_q_max``,
             ``cursor_q_min``, ``cursor_q_max``,
             ``timestamp``, ``program``).

    Raises:
        KeyError:  if the file does not contain a ``sizes_results`` group.
        OSError:   if the file cannot be opened.
    """
    filepath = Path(filepath)
    with open_h5(filepath, 'r') as f:
        if _GROUP not in f:
            raise KeyError(
                f"No sizes_results group found in {filepath.name}. "
                "Run the Sizes fitting tool first."
            )
        grp = f[_GROUP]

        result: dict = {}

        # Arrays
        result['Q']              = grp['Q'][:]
        result['intensity_data'] = grp['intensity_data'][:]
        result['intensity_model'] = grp['intensity_model'][:]
        result['intensity_model_ideal'] = (
            grp['intensity_model_ideal'][:] if 'intensity_model_ideal' in grp else None)
        result['residuals']      = grp['residuals'][:]
        result['r_grid']         = grp['r_grid'][:]
        result['distribution']   = grp['distribution'][:]
        # Slit-smearing provenance (absent => legacy pinhole file).
        result['slit_length'] = float(grp.attrs.get('slit_length', 0.0))
        result['data_is_slit_smeared'] = bool(grp.attrs.get('data_is_slit_smeared', 0))

        if 'intensity_error' in grp:
            result['intensity_error'] = grp['intensity_error'][:]
        else:
            result['intensity_error'] = None

        if 'distribution_std' in grp:
            result['distribution_std'] = grp['distribution_std'][:]
        else:
            result['distribution_std'] = None

        for key in ('cumul_vol_dist', 'surface_dist', 'cumul_surf_dist'):
            result[key] = grp[key][:] if key in grp else None
        for key in ('number_dist', 'cumul_num_dist'):
            result[key] = read_number_dist(grp, key)

        # Robust fit-quality metrics (None for files written before this feature)
        from pyirena.io.nxcansas_fit_quality import read_fit_quality
        result['fit_quality'] = read_fit_quality(grp)

        # Scalar metadata: fit results may be datasets (new format) or attrs (old format)
        _dataset_keys = ('chi_squared', 'volume_fraction', 'rg', 'n_iterations',
                         'q_power', 'specific_surface')
        for k in _dataset_keys:
            if k in grp and isinstance(grp[k], h5py.Dataset):
                try:
                    result[k] = float(grp[k][()])
                except Exception:
                    result[k] = grp.attrs.get(k)
            else:
                result[k] = grp.attrs.get(k)

        # Remaining metadata from attributes only
        for k in (
            # Model / grid setup
            'shape', 'contrast', 'aspect_ratio',
            'r_min', 'r_max', 'n_bins', 'log_spacing',
            'background', 'power_law_B', 'power_law_P',
            'method', 'error_scale', 'fractional_error', 'fractional_error_value',
            'uncertainty_mode', 'uncertainty_source', 'uncertainty_note',
            # Method-specific parameters
            'maxent_sky_background', 'maxent_stability', 'maxent_max_iter',
            'regularization_evalue', 'regularization_min_ratio',
            'tnnls_approach_param', 'tnnls_max_iter',
            'montecarlo_n_repetitions',
            'montecarlo_convergence', 'montecarlo_max_iter',
            # Q ranges used during fitting
            'power_law_q_min', 'power_law_q_max',
            'background_q_min', 'background_q_max',
            'cursor_q_min', 'cursor_q_max',
            # Administrative
            'timestamp', 'program',
        ):
            result[k] = grp.attrs.get(k)

        # Backward compatibility: old files stored 'mcsas_*' attribute names
        # and method='mcsas'.  Map them to the new 'montecarlo_*' names.
        for old_k, new_k in (
            ('mcsas_n_repetitions', 'montecarlo_n_repetitions'),
            ('mcsas_convergence',   'montecarlo_convergence'),
            ('mcsas_max_iter',      'montecarlo_max_iter'),
        ):
            if result.get(new_k) is None and grp.attrs.get(old_k) is not None:
                result[new_k] = grp.attrs.get(old_k)
        if result.get('method') == 'mcsas':
            result['method'] = 'montecarlo'

        # Monte-Carlo σ of the scalar results (None in files without them)
        for k, _unit in MC_SCALAR_KEYS:
            result[k] = float(grp[k][()]) if k in grp else None
        for attr in ('mc_n_runs', 'mc_n_ok'):
            v = grp.attrs.get(attr)
            result[attr] = int(v) if v is not None else None
        v = grp.attrs.get('mc_sigma_source')
        result['mc_sigma_source'] = (v.decode() if isinstance(v, bytes) else v)

        if 'r_rms_volume' in grp:
            result['r_rms_volume'] = float(grp['r_rms_volume'][()])
        else:
            result['r_rms_volume'] = None
        rg_def = grp.attrs.get('rg_definition')
        if isinstance(rg_def, bytes):
            rg_def = rg_def.decode()
        if rg_def is None and result.get('rg') is not None:
            _convert_legacy_rg(result)

    return result


def is_legacy_rg_group(grp) -> bool:
    """True for a ``sizes_results`` group written before 1.5.0 (old ``rg``)."""
    return 'rg_definition' not in grp.attrs and ('rg' in grp or 'rg' in grp.attrs)


def read_sizes_scalar(grp, key: str):
    """One scalar of a ``sizes_results`` group, with today's meaning of Rg.

    For the keys ``rg``, ``r_rms_volume`` and ``rg_std`` of a group written
    before 1.5.0 it applies the same conversion as :func:`load_sizes_results`
    (see :func:`_convert_legacy_rg`); every other key, and every key of a new
    group, is read as stored (dataset first, then attribute). Readers that
    pick single values (HDF5 viewer Collect Values, ``api.aggregate``) use
    this so they agree with the full loader.

    Returns:
        float, or None when absent or not convertible.
    """
    def raw(k):
        try:
            if k in grp and isinstance(grp[k], h5py.Dataset):
                return float(grp[k][()])
            v = grp.attrs.get(k)
            return float(v) if v is not None else None
        except (TypeError, ValueError):
            return None

    if key not in ('rg', 'r_rms_volume', 'rg_std') or not is_legacy_rg_group(grp):
        return raw(key)
    result = {
        'rg': raw('rg'),
        'r_rms_volume': raw('r_rms_volume'),
        'shape': grp.attrs.get('shape'),
        'aspect_ratio': grp.attrs.get('aspect_ratio'),
        'r_grid': grp['r_grid'][()] if 'r_grid' in grp else None,
        'distribution': grp['distribution'][()] if 'distribution' in grp else None,
    }
    _convert_legacy_rg(result)
    return result.get(key)


def _convert_legacy_rg(result: dict) -> None:
    """Give a file written before 1.5.0 the current meaning of ``rg``.

    Those files stored the volume-weighted RMS radius as ``rg``. It moves to
    ``r_rms_volume``, and ``rg`` is recomputed from the stored distribution
    as the Guinier radius of gyration, so tables mixing old and new files
    compare like with like. When the shape cannot be rebuilt, ``rg`` is None.
    The Monte-Carlo ``rg_std`` of such a file belonged to the old quantity
    and is dropped.
    """
    from pyirena.core.form_factors import ensemble_rg

    if result.get('r_rms_volume') is None:
        result['r_rms_volume'] = result['rg']
    result['rg_std'] = None
    shape = result.get('shape')
    if isinstance(shape, bytes):
        shape = shape.decode()
    shape = shape or 'sphere'
    r, P = result.get('r_grid'), result.get('distribution')
    new_rg = None
    if r is not None and P is not None and shape in ('sphere', 'spheroid'):
        params = {}
        if shape == 'spheroid':
            ar = result.get('aspect_ratio')
            params['aspect_ratio'] = float(ar) if ar is not None else 1.0
        try:
            new_rg = ensemble_rg(shape, r, P, **params)
        except Exception:
            new_rg = None
    result['rg'] = new_rg


def print_sizes_results(results: dict) -> None:
    """Pretty-print size distribution results to the console."""
    print("=" * 60)
    print("  Size Distribution Fitting Results")
    print("=" * 60)
    print(f"  Shape:           {results.get('shape', 'N/A')}")
    print(f"  Method:          {results.get('method', 'N/A')}")
    def num(key, spec):
        # A missing or non-numeric value prints as N/A; formatting the
        # 'N/A' default with a float spec used to raise ValueError.
        v = results.get(key)
        try:
            return format(float(v), spec)
        except (TypeError, ValueError):
            return 'N/A'

    print(f"  Contrast (Δρ)²:  {num('contrast', '.4g')} ×10²⁰ cm⁻⁴")
    print(f"  Chi-squared:     {num('chi_squared', '.4f')}")
    print(f"  Volume fraction: {num('volume_fraction', '.4g')}")
    print(f"  Rg (Guinier):    {num('rg', '.2f')} Å")
    print(f"  RMS radius (vol):{num('r_rms_volume', '.2f')} Å")
    if results.get('rg_std') is not None:
        print(f"  MC σ:            Rg ± {results['rg_std']:.2g} Å, "
              f"Vf ± {results.get('volume_fraction_std') or 0:.2g}, "
              f"peak r ± {results.get('peak_r_std') or 0:.2g} Å")
    print(f"  Iterations:      {results.get('n_iterations', 'N/A')}")
    r = results.get('r_grid')
    if r is not None and len(r):
        print(f"  R range:         {r.min():.1f} – {r.max():.1f} Å")
    print(f"  Timestamp:       {results.get('timestamp', 'N/A')}")
    print("=" * 60)


# ---------------------------------------------------------------------------
# Data Selector results table (io/results_table.py calls this)
# ---------------------------------------------------------------------------

#: (column header, key in the loaded dict), in table order.
_TABLE_COLUMNS = (
    ('SD_method', 'method'), ('SD_shape', 'shape'), ('SD_chi2', 'chi_squared'),
    ('SD_volume_fraction', 'volume_fraction'), ('SD_volume_fraction_std', 'volume_fraction_std'),
    ('SD_rg', 'rg'), ('SD_rg_std', 'rg_std'), ('SD_peak_r_std', 'peak_r_std'),
    ('SD_n_iterations', 'n_iterations'), ('SD_q_power', 'q_power'),
    ('SD_contrast', 'contrast'), ('SD_aspect_ratio', 'aspect_ratio'),
    ('SD_background', 'background'), ('SD_error_scale', 'error_scale'),
    ('SD_power_law_B', 'power_law_B'), ('SD_power_law_P', 'power_law_P'),
    ('SD_r_min', 'r_min'), ('SD_r_max', 'r_max'), ('SD_n_bins', 'n_bins'),
    ('SD_log_spacing', 'log_spacing'),
    ('SD_cursor_q_min', 'cursor_q_min'), ('SD_cursor_q_max', 'cursor_q_max'),
    # Added in 1.5.0, after the existing columns so their positions are kept.
    ('SD_r_rms_volume', 'r_rms_volume'),
)


def results_table(results: list) -> tuple:
    """Size Distribution columns of the Data Selector's results table.

    Args:
        results: :func:`load_sizes_results` dicts, one per file (None for a
            file without a Sizes result).

    Returns:
        ``(headers, rows)``; one row per entry of *results*, empty cells None.
    """
    headers = [h for h, _ in _TABLE_COLUMNS]
    rows = [[None] * len(headers) if r is None else [r.get(k) for _, k in _TABLE_COLUMNS]
            for r in results]
    return headers, rows
