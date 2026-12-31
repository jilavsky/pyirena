"""
NXcanSAS I/O for Modeling tool results.

Saves and loads ModelingResult objects to/from an HDF5 file group
``entry/modeling_results``.  The structure stores:

  - Global scalars (chi², background, q_min/max, timestamp, …)
  - Per-population sub-groups (pop_01/ … pop_10/) with all parameters,
    radius grids, volume/number distributions, and derived quantities.
  - Model arrays: model_q, model_I, plus per-population I(Q) curves.

Functions
---------
save_modeling_results(filepath, result)  → None
load_modeling_results(filepath)          → dict
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Optional

import h5py
import numpy as np

from pyirena.core.modeling import (
    ModelingResult,
)
from pyirena.io._group_swap import replacing_group
from pyirena.io._nxcansas_common import NUMBER_DIST_UNITS, read_number_dist
from pyirena.io.h5open import open_h5
from pyirena.io.result_kind import (
    RESULT_KIND_ATTR,
    RESULT_KIND_CALCULATED,
    RESULT_KIND_FITTED,
    read_result_kind,
)

log = logging.getLogger(__name__)

#: Scalar parameters stored for each non-size-distribution population type,
#: in file order. The loader and the Data Selector's Tabulate Results read
#: this one list, so a parameter added to a type cannot be dropped by one of
#: them (Tabulate had no columns at all for the last three types).
POPULATION_RESULT_PARAMS = {
    'unified_level':    ['G', 'Rg', 'B', 'P', 'RgCO', 'ETA', 'PACK'],
    'diffraction_peak': ['position', 'amplitude', 'width', 'eta_voigt'],
    'guinier_porod':    ['G', 'Rg1', 's1', 'P', 'Rg2', 's2', 'RgCO', 'ETA', 'PACK'],
    'mass_fractal':     ['Phi', 'Radius', 'Beta', 'Dv', 'Ksi', 'Eta', 'Contrast'],
    'surface_fractal':  ['Surface', 'Ds', 'Ksi', 'Contrast', 'Qc', 'QcWidth'],
}


# ──────────────────────────────────────────────────────────────────────────────
# Save
# ──────────────────────────────────────────────────────────────────────────────

def save_modeling_results(
    filepath: Path,
    result: ModelingResult,
    group_name: str = 'modeling_results',
    setup_state: Optional[dict] = None,
    fit_quality: Optional[dict] = None,
    result_kind: str = RESULT_KIND_FITTED,
) -> None:
    """Save Modeling fit results to an HDF5 file.

    If the file does not exist it is created with a minimal NXcanSAS shell.
    If a previous ``modeling_results`` group exists it is deleted and replaced.

    Args:
        filepath:    Path to HDF5 file (created if absent, opened 'a' if present).
        result:      ModelingResult from ModelingEngine.fit().
        group_name:  HDF5 group name relative to 'entry/' (default 'modeling_results').
        setup_state: Optional full GUI state dict (the ``modeling`` section
                     from StateManager).  Embedded as the ``_pyirena_config``
                     JSON attribute on the results group so the GUI can
                     restore every population/control after an AI-driven run.
        fit_quality: Robust fit-quality metrics (written under ``fit_quality/``).
        result_kind: ``"fitted"`` (default) or ``"calculated"`` — a model
                     computed from the parameters without a fit (model-data
                     templates, or Store without fitting).  Stored as the
                     ``result_kind`` attribute.  For a calculated model χ²
                     and reduced χ² are written as NaN, and Monte-Carlo σ
                     (``result.params_std``) and *fit_quality* are not
                     written: they belong to a fit, whatever was passed.
    """
    if result_kind not in (RESULT_KIND_FITTED, RESULT_KIND_CALCULATED):
        raise ValueError(f"result_kind must be 'fitted' or 'calculated', got {result_kind!r}")
    calculated = result_kind == RESULT_KIND_CALCULATED
    # Fit-only items never go with a calculated model.
    stds = {} if calculated else (result.params_std or {})
    if calculated:
        fit_quality = None
    filepath = Path(filepath)
    timestamp = result.timestamp

    with open_h5(filepath, 'a') as f:
        # ── Ensure top-level entry exists ─────────────────────────────────
        if 'entry' not in f:
            f.attrs.update({
                'default': 'entry',
                'file_name': filepath.name,
                'file_time': timestamp,
                'creator': 'pyirena',
                'NeXus_version': '4.3.0',
            })
            nxe = f.create_group('entry')
            nxe.attrs['NX_class'] = 'NXentry'
            nxe.attrs['canSAS_class'] = 'SASentry'
            nxe.create_dataset('definition', data='NXsas')

        full_path = f'entry/{group_name}'
        with replacing_group(f, full_path) as grp:
            grp.attrs['NX_class'] = 'NXprocess'
            grp.attrs['analysis_type'] = 'Modeling'
            grp.attrs['program'] = 'pyirena'
            grp.attrs['timestamp'] = timestamp
            # Meaning of the derived size-distribution quantities (1.5.0):
            # Rg is the Guinier radius of gyration and volume_fraction equals
            # the scale. Files without it are converted on load.
            grp.attrs['derived_definition'] = DERIVED_DEFINITION
            # Fitted, or only calculated from the parameters (no χ² then).
            grp.attrs[RESULT_KIND_ATTR] = result_kind

            # ── Global scalars ────────────────────────────────────────────────
            grp.create_dataset('chi_squared',
                               data=np.nan if calculated else float(result.chi_squared))
            grp.create_dataset('reduced_chi_squared',
                               data=np.nan if calculated else float(result.reduced_chi_squared))
            grp.create_dataset('dof', data=int(result.dof))
            grp.create_dataset('background', data=float(result.config.background))
            grp.create_dataset('q_min', data=float(result.config.q_min))
            grp.create_dataset('q_max', data=float(result.config.q_max))
            # Slit-smearing provenance (model_I is the SMEARED curve when active).
            grp.attrs['slit_length'] = float(getattr(result.config, 'slit_length', 0.0) or 0.0)
            grp.attrs['data_is_slit_smeared'] = bool(
                getattr(result.config, 'use_slit_smearing', False)
                and getattr(result.config, 'slit_length', 0.0) > 0)

            # ── Model arrays ──────────────────────────────────────────────────
            ds_q = grp.create_dataset('model_q', data=result.model_q)
            ds_q.attrs['units'] = '1/angstrom'
            ds_I = grp.create_dataset('model_I', data=result.model_I)
            ds_I.attrs['units'] = '1/cm'
            ds_I.attrs['long_name'] = ('Total model intensity (slit smeared)'
                                       if getattr(result, 'model_I_ideal', None) is not None
                                       else 'Total model intensity')
            # Ideal (pinhole) total — only present when slit smearing was used, so
            # downstream plots/readers can offer a smeared/ideal toggle (parity with
            # Unified/Sizes/Simple).
            if getattr(result, 'model_I_ideal', None) is not None:
                ds_Ii = grp.create_dataset('model_I_ideal', data=result.model_I_ideal)
                ds_Ii.attrs['units'] = '1/cm'
                ds_Ii.attrs['long_name'] = 'Total model intensity (ideal / pinhole)'
            # Normalised residuals on model_q (parity with Unified/Sizes/Simple).
            if getattr(result, 'residuals', None) is not None:
                ds_r = grp.create_dataset('residuals', data=np.asarray(result.residuals, dtype='f8'))
                ds_r.attrs['units'] = 'dimensionless'
                ds_r.attrs['long_name'] = 'Normalised residuals (I_data - I_model) / sigma'

            # ── Per-population groups ─────────────────────────────────────────
            cfg = result.config
            for k, pi in enumerate(result.pop_indices):
                pop = cfg.populations[pi]
                pop_type = getattr(pop, 'pop_type', 'size_dist')
                pname = f'pop_{pi+1:02d}'
                pg = grp.create_group(pname)
                pg.attrs['population_index'] = pi + 1
                pg.attrs['enabled'] = True
                pg.attrs['pop_type'] = pop_type
                pg.attrs['label'] = getattr(pop, 'label', '')

                if pop_type == 'unified_level':
                    # Unified Fit Level parameters
                    for pn in ['G', 'Rg', 'B', 'P', 'RgCO']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])
                    pg.create_dataset('correlations', data=bool(pop.correlations))
                    for pn in ['ETA', 'PACK']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])

                elif pop_type == 'diffraction_peak':
                    # Diffraction Peak parameters
                    pg.attrs['peak_type'] = pop.peak_type
                    for pn in ['position', 'amplitude', 'width', 'eta_voigt']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])

                elif pop_type == 'guinier_porod':
                    # Guinier-Porod Level parameters
                    for pn in ['G', 'Rg1', 's1', 'P', 'Rg2', 's2', 'RgCO']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])
                    pg.create_dataset('correlations', data=bool(pop.correlations))
                    for pn in ['ETA', 'PACK']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])

                elif pop_type == 'mass_fractal':
                    # Mass Fractal parameters
                    for pn in ['Phi', 'Radius', 'Beta', 'Dv', 'Ksi', 'Eta', 'Contrast']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])

                elif pop_type == 'surface_fractal':
                    # Surface Fractal parameters
                    for pn in ['Surface', 'Ds', 'Ksi', 'Contrast']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])
                    pg.create_dataset('use_porod_transition', data=bool(pop.use_porod_transition))
                    for pn in ['Qc', 'QcWidth']:
                        pg.create_dataset(pn, data=float(getattr(pop, pn)))
                        pg[pn].attrs['fit'] = bool(getattr(pop, f'fit_{pn}'))
                        lim = getattr(pop, f'{pn}_limits')
                        pg[pn].attrs['limit_lo'] = float(lim[0])
                        pg[pn].attrs['limit_hi'] = float(lim[1])

                else:
                    # Size Distribution parameters
                    pg.attrs['dist_type'] = pop.dist_type
                    pg.attrs['form_factor'] = pop.form_factor
                    pg.attrs['structure_factor'] = pop.structure_factor

                    dg = pg.create_group('dist_params')
                    for pn, pv in pop.dist_params.items():
                        dg.create_dataset(pn, data=float(pv))
                        dg[pn].attrs['fit'] = bool(pop.dist_params_fit.get(pn, False))
                        lim = pop.dist_params_limits.get(pn, (0.0, 1e10))
                        dg[pn].attrs['limit_lo'] = float(lim[0])
                        dg[pn].attrs['limit_hi'] = float(lim[1])

                    fg = pg.create_group('ff_params')
                    for pn, pv in pop.ff_params.items():
                        fg.create_dataset(pn, data=float(pv))
                        fg[pn].attrs['fit'] = bool(pop.ff_params_fit.get(pn, False))

                    sg = pg.create_group('sf_params')
                    for pn, pv in pop.sf_params.items():
                        sg.create_dataset(pn, data=float(pv))
                        sg[pn].attrs['fit'] = bool(pop.sf_params_fit.get(pn, False))

                    pg.create_dataset('scale', data=float(pop.scale))
                    pg['scale'].attrs['fit'] = bool(pop.fit_scale)
                    pg.create_dataset('contrast', data=float(pop.contrast))
                    pg['contrast'].attrs['fit'] = bool(pop.fit_contrast)
                    pg.create_dataset('use_number_dist', data=bool(pop.use_number_dist))
                    pg.create_dataset('n_bins', data=int(pop.n_bins))
                    pg.create_dataset('tail_precision',
                                      data=float(getattr(pop, 'tail_precision', 0.01)))

                    # Radius grid and distributions (None for non-size-dist pops)
                    if result.radius_grids[k] is not None:
                        pg.create_dataset('radius_grid', data=result.radius_grids[k])
                        pg['radius_grid'].attrs['units'] = 'angstrom'
                        pg.create_dataset('volume_dist', data=result.volume_dists[k])
                        pg['volume_dist'].attrs['units'] = 'volume_fraction/angstrom'
                        pg.create_dataset('number_dist', data=result.number_dists[k])
                        pg['number_dist'].attrs['units'] = NUMBER_DIST_UNITS

                # MC uncertainties (if present) — common to all types
                for label, stdval in stds.items():
                    if label.startswith(f'pop{pi+1}_'):
                        pg.create_dataset(label + '_err', data=float(stdval))

                # Model I(Q) for this population — common to all types
                ds_pI = pg.create_dataset('model_I', data=result.pop_model_I[k])
                ds_pI.attrs['units'] = '1/cm'

                # Derived quantities — common to all types
                if k < len(result.derived):
                    dv = result.derived[k]
                    dervg = pg.create_group('derived')
                    for dn, dval in dv.items():
                        dervg.create_dataset(dn, data=float(dval))

            # ── MC uncertainties for background ───────────────────────────────
            bg_err = stds.get('background', 0.0)
            if bg_err > 0.0:
                grp.create_dataset('background_err', data=float(bg_err))

            # Robust fit-quality metrics under fit_quality/.  Supplied by the caller
            # (the ModelingResult does not carry the measured data arrays).
            from pyirena.io.nxcansas_fit_quality import write_fit_quality
            write_fit_quality(grp, fit_quality)

            # Embed the full GUI setup so the panel can round-trip from this file.
            if setup_state is not None:
                from pyirena.io.setup_config import write_setup_config
                write_setup_config(grp, "modeling", setup_state)

    log.info(f"Saved Modeling results to {filepath}")


# ──────────────────────────────────────────────────────────────────────────────
# Load
# ──────────────────────────────────────────────────────────────────────────────

# A saved Monte Carlo uncertainty: pop<N>_<group>_<name>_err, as written by
# save_modeling_results from ModelingResult.params_std
# (pyirena.core.modeling._key_label).
_MC_ERR_NAME = re.compile(
    r'^pop\d+_(?P<group>dist|ff|sfp|contrast|scale|uf|gp|mf|sf|peak)_(?P<name>.+)_err$')


def _mc_param_key(group: str, name: str) -> str:
    """Key of an MC uncertainty in a loaded population's ``uncertainties``.

    Named as the value is named in the loaded population dict: size-distribution
    parameters as ``dist_<name>``, ``ff_<name>``, ``sf_<name>`` (the Tabulate
    column names), ``scale`` and ``contrast``; every other population type by
    its bare parameter name (``G``, ``Rg``, ``position``, ...).
    """
    if group in ('dist', 'ff'):
        return f'{group}_{name}'
    if group == 'sfp':
        return f'sf_{name}'
    return name

#: ``derived_definition`` attribute written since 1.5.0 (year-end review 52).
DERIVED_DEFINITION = 'rg_guinier;volume_fraction_is_scale'


def _convert_legacy_derived(pop_dict: dict) -> None:
    """Give a size-distribution population from a file before 1.5.0 today's meaning.

    Those files stored as ``Rg`` the volume-weighted mean of the per-particle
    Rg² (now ``Rg_volume``) and as ``volume_fraction`` the root of
    scale = φ(1−φ) (now the scale itself). ``Rg`` is recomputed from the
    stored distribution as the Guinier radius of gyration, or None when that
    is not possible.
    """
    from pyirena.core.form_factors import ensemble_rg

    derived = pop_dict.setdefault('derived', {})
    if 'Rg' in derived and 'Rg_volume' not in derived:
        derived['Rg_volume'] = derived['Rg']
    if pop_dict.get('scale') is not None and 'volume_fraction' in derived:
        derived['volume_fraction'] = float(pop_dict['scale'])
    r, P = pop_dict.get('radius_grid'), pop_dict.get('volume_dist')
    new_rg = None
    if r is not None and P is not None:
        try:
            new_rg = ensemble_rg(pop_dict.get('form_factor', 'sphere'), r, P,
                                 **(pop_dict.get('ff_params') or {}))
        except Exception:
            new_rg = None
    if 'Rg' in derived:
        if new_rg is None:
            derived.pop('Rg')
        else:
            derived['Rg'] = new_rg


def load_modeling_results(
    filepath: Path,
    group_name: str = 'modeling_results',
) -> Optional[dict]:
    """Load Modeling results from an HDF5 file.

    Returns a dict with the same structure as saved by save_modeling_results(),
    or None if no modeling results group is found.

    Returned dict keys (partial):
        chi_squared, reduced_chi_squared, dof, background, q_min, q_max,
        timestamp, result_kind ('fitted', or 'calculated' for a model stored
        without a fit — χ² NaN; 'fitted' for older files), model_q, model_I, model_I_ideal, residuals (None in files
        written before residuals were stored),
        populations: list of per-population dicts with sub-keys:
            dist_type, dist_params, form_factor, ff_params, structure_factor,
            sf_params, scale, contrast, use_number_dist, n_bins, tail_precision,
            model_I, radius_grid, volume_dist, number_dist, derived,
            uncertainties (Monte Carlo σ keyed as in :func:`_mc_param_key`,
            empty when no Monte Carlo run was saved).
        params_std: flat Monte Carlo σ dict with the labels of
            ``ModelingResult.params_std``; background_err (None if absent).
    """
    filepath = Path(filepath)
    if not filepath.exists():
        return None

    with open_h5(filepath, 'r') as f:
        full_path = f'entry/{group_name}'
        if full_path not in f:
            return None

        grp = f[full_path]
        legacy_derived = grp.attrs.get('derived_definition') is None

        def _scalar(name, default=None):
            if name in grp:
                v = grp[name][()]
                return float(v) if np.isscalar(v) else v
            return default

        result = {
            'chi_squared':         _scalar('chi_squared'),
            'reduced_chi_squared': _scalar('reduced_chi_squared'),
            'dof':                 int(_scalar('dof', 0)),
            'background':          _scalar('background', 0.0),
            'q_min':               _scalar('q_min'),
            'q_max':               _scalar('q_max'),
            'timestamp':           grp.attrs.get('timestamp', ''),
            'result_kind':         read_result_kind(grp.attrs),
            'model_q':             grp['model_q'][()] if 'model_q' in grp else None,
            'model_I':             grp['model_I'][()] if 'model_I' in grp else None,
            'model_I_ideal':       grp['model_I_ideal'][()] if 'model_I_ideal' in grp else None,
            'residuals':           grp['residuals'][()] if 'residuals' in grp else None,
            'populations':         [],
        }

        # Monte Carlo uncertainties: written as <label>_err datasets, with the
        # labels of ModelingResult.params_std ('background',
        # 'pop<N>_<group>_<name>').  Read back into the same flat dict, so a
        # reloaded result carries what the live one did.  Empty (and
        # background_err None) when no Monte Carlo run was saved.
        result['params_std'] = {}
        result['background_err'] = _scalar('background_err')
        if result['background_err'] is not None:
            result['params_std']['background'] = result['background_err']

        # Robust fit-quality metrics (None for files written before this feature)
        from pyirena.io.nxcansas_fit_quality import read_fit_quality
        result['fit_quality'] = read_fit_quality(grp)

        # Slit-smearing provenance (absent in legacy files → pinhole defaults)
        result['slit_length'] = float(grp.attrs.get('slit_length', 0.0))
        result['data_is_slit_smeared'] = bool(grp.attrs.get('data_is_slit_smeared', False))

        # ── Per-population groups ──────────────────────────────────────────
        for key in sorted(grp.keys()):
            if not key.startswith('pop_'):
                continue
            pg = grp[key]

            def _arr(subgrp, name):
                return subgrp[name][()] if name in subgrp else None

            def _load_param_group(subgrp):
                d = {}
                if subgrp is None:
                    return d
                for pn in subgrp:
                    d[pn] = float(subgrp[pn][()])
                return d

            pop_type = pg.attrs.get('pop_type', 'size_dist')
            pop_dict = {
                'population_index': int(pg.attrs.get('population_index', 0)),
                'enabled':          bool(pg.attrs.get('enabled', True)),
                'pop_type':         pop_type,
                'label':            pg.attrs.get('label', ''),
                'model_I':          _arr(pg, 'model_I'),
                'derived':          {},
            }

            if pop_type == 'unified_level':
                for pn in POPULATION_RESULT_PARAMS['unified_level']:
                    pop_dict[pn] = float(pg[pn][()]) if pn in pg else None
                pop_dict['correlations'] = bool(pg['correlations'][()]) if 'correlations' in pg else False

            elif pop_type == 'diffraction_peak':
                pop_dict['peak_type'] = pg.attrs.get('peak_type', 'gaussian')
                for pn in POPULATION_RESULT_PARAMS['diffraction_peak']:
                    pop_dict[pn] = float(pg[pn][()]) if pn in pg else None

            elif pop_type == 'guinier_porod':
                for pn in POPULATION_RESULT_PARAMS['guinier_porod']:
                    pop_dict[pn] = float(pg[pn][()]) if pn in pg else None
                pop_dict['correlations'] = bool(pg['correlations'][()]) if 'correlations' in pg else False

            elif pop_type == 'mass_fractal':
                for pn in POPULATION_RESULT_PARAMS['mass_fractal']:
                    pop_dict[pn] = float(pg[pn][()]) if pn in pg else None

            elif pop_type == 'surface_fractal':
                for pn in POPULATION_RESULT_PARAMS['surface_fractal']:
                    pop_dict[pn] = float(pg[pn][()]) if pn in pg else None
                pop_dict['use_porod_transition'] = bool(pg['use_porod_transition'][()]) if 'use_porod_transition' in pg else False

            else:
                # size_dist
                pop_dict.update({
                    'dist_type':        pg.attrs.get('dist_type', 'lognormal'),
                    'form_factor':      pg.attrs.get('form_factor', 'sphere'),
                    'structure_factor': pg.attrs.get('structure_factor', 'none'),
                    'dist_params':      _load_param_group(pg.get('dist_params')),
                    'ff_params':        _load_param_group(pg.get('ff_params')),
                    'sf_params':        _load_param_group(pg.get('sf_params')),
                    'scale':            float(pg['scale'][()]) if 'scale' in pg else 0.001,
                    'contrast':         float(pg['contrast'][()]) if 'contrast' in pg else 1.0,
                    'use_number_dist':  bool(pg['use_number_dist'][()]) if 'use_number_dist' in pg else False,
                    'n_bins':           int(pg['n_bins'][()]) if 'n_bins' in pg else 200,
                    # Files before 1.5.0 always used 0.01.
                    'tail_precision':   (float(pg['tail_precision'][()])
                                         if 'tail_precision' in pg else 0.01),
                    'radius_grid':      _arr(pg, 'radius_grid'),
                    'volume_dist':      _arr(pg, 'volume_dist'),
                    'number_dist':      read_number_dist(pg, 'number_dist'),
                })

            dervg = pg.get('derived')
            if dervg is not None:
                for dn in dervg:
                    pop_dict['derived'][dn] = float(dervg[dn][()])
            if legacy_derived and pop_dict.get('pop_type', 'size_dist') == 'size_dist':
                _convert_legacy_derived(pop_dict)

            # Monte Carlo uncertainties of this population (see above).
            pop_dict['uncertainties'] = {}
            for name in pg:
                m = _MC_ERR_NAME.match(name)
                if m is None or not isinstance(pg[name], h5py.Dataset):
                    continue
                std = float(pg[name][()])
                result['params_std'][name[:-len('_err')]] = std
                pop_dict['uncertainties'][_mc_param_key(m['group'], m['name'])] = std

            result['populations'].append(pop_dict)

    return result


# ---------------------------------------------------------------------------
# Data Selector results table (io/results_table.py calls this)
# ---------------------------------------------------------------------------

#: Column prefixes for the population types whose parameter names recur.
TABLE_POP_COL_PREFIX = {'guinier_porod': 'gp_', 'mass_fractal': 'mf_', 'surface_fractal': 'sf2_'}
TABLE_PREFIXED_POP_TYPES = ('guinier_porod', 'mass_fractal', 'surface_fractal')


def enabled_populations(result: dict) -> list:
    """Populations stored in a Modeling result (only active ones are saved)."""
    return [p for p in (result or {}).get('populations', []) if p.get('enabled', True)]


def population_index(pop: dict, position: int) -> int:
    """The population's own 1-based index (``population_index``).

    Files store only active populations, each with its true index; a fit with
    populations 1 and 3 puts population 3 under the P3 columns. Falls back to
    the 1-based position for a file without the attribute.
    """
    try:
        idx = int(pop.get('population_index') or 0)
    except (TypeError, ValueError):
        idx = 0
    return idx if idx > 0 else position + 1


def results_table(results: list) -> tuple:
    """Modeling columns of the Data Selector's results table.

    Column groups are numbered by the population's own index (as the Data
    Explorer selects them), so the width is the highest index present.
    Distribution, form-factor and structure-factor parameter columns are the
    union of the keys present, so a new form or structure factor appears
    without a hand-kept list.

    Args:
        results: :func:`load_modeling_results` dicts, one per file (None for
            a file without a Modeling result).

    Returns:
        ``(headers, rows)``; one row per entry of *results*, empty cells None.
    """
    n_pops = 0
    dist_k, ff_k, sf_k = set(), set(), set()
    for r in results:
        pops = enabled_populations(r)
        n_pops = max([n_pops] + [population_index(p, j) for j, p in enumerate(pops)])
        for p in pops:
            if p.get('pop_type', 'size_dist') != 'size_dist':
                continue
            dist_k.update((p.get('dist_params') or {}).keys())
            ff_k.update((p.get('ff_params') or {}).keys())
            sf_k.update((p.get('sf_params') or {}).keys())
    dist_k, ff_k, sf_k = sorted(dist_k), sorted(ff_k), sorted(sf_k)
    P = POPULATION_RESULT_PARAMS
    pop_cols = (
        ['type', 'label', 'dist_type', 'scale', 'contrast', 'form_factor']
        + [f'dist_{k}' for k in dist_k] + [f'ff_{k}' for k in ff_k]
        + ['structure_factor'] + [f'sf_{k}' for k in sf_k]
        + ['vol_fraction', 'mean_r', 'r_total_mean']
        + list(P['unified_level'])                       # bare names, as before
        + ['peak_type'] + list(P['diffraction_peak'])
        + [f'{TABLE_POP_COL_PREFIX[t]}{n}' for t in TABLE_PREFIXED_POP_TYPES for n in P[t]]
    )
    headers = ['MOD_chi2', 'MOD_background', 'MOD_q_min', 'MOD_q_max', 'MOD_n_pops']
    headers += [f'MOD_P{k}_{c}' for k in range(1, n_pops + 1) for c in pop_cols]
    headers += ['MOD_result_kind']     # last, so the other columns keep their place
    rows = []
    for r in results:
        if r is None:
            rows.append([None] * len(headers))
            continue
        pops = enabled_populations(r)
        by_index = {population_index(p, j): p for j, p in enumerate(pops)}
        row = [r.get('chi_squared'), r.get('background'), r.get('q_min'), r.get('q_max'),
               len(pops)]
        for k in range(1, n_pops + 1):
            pop = by_index.get(k)
            if pop is None:
                row += [None] * len(pop_cols)
                continue
            pt = pop.get('pop_type', 'size_dist')
            derived = pop.get('derived', {})
            dp = pop.get('dist_params', {}) or {}
            ffp = pop.get('ff_params', {}) or {}
            sfp = pop.get('sf_params', {}) or {}
            row += [pt, pop.get('label', ''), pop.get('dist_type'), pop.get('scale'),
                    pop.get('contrast'), pop.get('form_factor')]
            row += [dp.get(k2) for k2 in dist_k] + [ffp.get(k2) for k2 in ff_k]
            row += [pop.get('structure_factor')] + [sfp.get(k2) for k2 in sf_k]
            row += [derived.get('volume_fraction'), derived.get('vol_mean_r'),
                    derived.get('r_total_mean')]
            row += [pop.get(n) if pt == 'unified_level' else None for n in P['unified_level']]
            row += [pop.get('peak_type')] + [pop.get(n) for n in P['diffraction_peak']]
            for t in TABLE_PREFIXED_POP_TYPES:
                row += [pop.get(n) if pt == t else None for n in P[t]]
        row.append(r.get('result_kind', 'fitted'))
        rows.append(row)
    return headers, rows
