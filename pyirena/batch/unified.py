"""
pyirena.batch.unified — Headless Unified Fit (fit_unified) and its helpers.

Split from the original monolithic pyirena/batch.py (no behavior change).
"""

from __future__ import annotations

import logging
import traceback
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Optional, Union

import numpy as np

from pyirena.core.unified import UnifiedFitModel
from pyirena.logging_setup import ensure_console_output as _ensure_console

if TYPE_CHECKING:
    pass

log = logging.getLogger(__name__)

from pyirena.batch._common import _load_config, _load_data, batch_failure

# The config-to-model translation moved to pyirena/core/tool_config.py when a
# third caller appeared (api.control.analyze, and the ZMQ service behind it).
# Keeping a copy here is exactly how the batch path and the GUI drifted apart
# before. These names stay as aliases: they are imported by the test suite and
# re-exported from pyirena.batch.
from pyirena.core.tool_config import (  # noqa: E402,F401
    flatten_level_config as _flatten_level_config,
)
from pyirena.core.tool_config import (  # noqa: F401 - re-exported by pyirena.batch
    unified_model_from_config as _state_to_model,
)


def _compute_invariant_sv(G, Rg, B, P, RgCO, ETA, PACK, correlated):
    """
    Compute the scattering invariant and Sv for one Unified Fit level.

    Thin wrapper around :func:`pyirena.core.unified.compute_invariant_sv`,
    the single (Igor-faithful) implementation shared with the GUI, so the
    batch path produces the same values as the GUI.

    Returns (invariant_cm4, sv) where either value is None when not computable.
    Sv is only meaningful when P is in the Porod regime (3.95 – 4.05).
    """
    from pyirena.core.unified import compute_invariant_sv
    return compute_invariant_sv(G, Rg, B, P, RgCO, ETA, PACK, correlated)


def _mc_uncertainty_unified(
    model: UnifiedFitModel,
    q_fit: np.ndarray,
    intensity_fit: np.ndarray,
    error_fit: Optional[np.ndarray],
    n_runs: int = 10,
    seed=None,
) -> Dict:
    """MC uncertainties for a fitted Unified model — a thin wrapper over
    :meth:`UnifiedFitModel.calculate_uncertainty_mc`, kept so existing
    callers keep their import.

    Returns the core result dict (``available``, ``reason``, ``n_ok``,
    ``n_runs`` and, when available, ``uncertainties`` in the format
    ``save_unified_fit_results`` expects).  Data without measured
    uncertainties are perturbed with I × the Data Selector's "Generated
    uncertainty fraction" — the user's σ — as in the GUI (issue #38).
    """
    from pyirena.state.state_manager import generated_noise_sigma
    return model.calculate_uncertainty_mc(
        q_fit, intensity_fit, error_fit, n_runs=n_runs, seed=seed,
        noise_sigma=generated_noise_sigma(intensity_fit, error_fit))


def _build_setup_state(unified_state: Dict, model: UnifiedFitModel,
                       fit_q_min: Optional[float] = None,
                       fit_q_max: Optional[float] = None) -> Dict:
    """The setup to embed with a batch fit: the fitted model, canonical.

    Built by :func:`pyirena.core.unified.unified_setup_state`, the builder the
    control API uses too: fitted values with the flags, bounds and links they
    were fitted with, the fit range, and the ``no_limits`` option the fit ran
    with. It used to patch the fitted values into the incoming config in
    whichever dialect it arrived in, which carried over stale fields and
    could not record what the fit actually did. GUI-only switches in the
    incoming state are kept.
    """
    from pyirena.core.unified import unified_setup_state
    return unified_setup_state(
        model, fit_q_min, fit_q_max,
        no_limits=bool(unified_state.get('no_limits', False)),
        panel_options=unified_state)


def _save_to_nexus(data: Dict, model: UnifiedFitModel,
                   fit_result: Dict, num_levels: int,
                   uncertainties: Optional[Dict] = None,
                   setup_state: Optional[Dict] = None) -> Optional[Path]:
    """Save fit results to NXcanSAS HDF5 file.  Returns output path, or None on error."""
    from pyirena.io.nxcansas_unified import (
        create_nxcansas_file,
        get_output_filepath,
        save_unified_fit_results,
    )

    source_path = Path(data['filepath'])
    is_nxcansas = data.get('is_nxcansas', False)
    output_path = get_output_filepath(source_path, is_nxcansas)

    # The frozen result fields, the same mapping the control API uses.
    from pyirena.io.nxcansas_unified import unified_level_result_fields
    levels = [unified_level_result_fields(lv) for lv in fit_result['levels']]

    # When slit smearing is active, the curve that matches the data (and is
    # stored as intensity_model) is the SMEARED model; the ideal (pinhole) model
    # is saved alongside as intensity_model_ideal.
    slit_length = float(model.slit_length) if model.use_slit_smearing else 0.0
    intensity_model_ideal = None
    if slit_length > 0:
        intensity_model = model.calculate_intensity_smeared(data['Q'])
        intensity_model_ideal = model.calculate_intensity(data['Q'])
    else:
        intensity_model = model.calculate_intensity(data['Q'])
    # Same weighting as the fit (σ ≤ 0 repaired; estimated without errors).
    from pyirena.core.fit_data import fit_residuals
    from pyirena.state.state_manager import text_import_settings
    residuals = fit_residuals(data['Intensity'], intensity_model, data.get('Error'),
                              text_import_settings()["error_fraction"], q=data['Q'])

    # Create base NXcanSAS file first if needed
    if not is_nxcansas and not output_path.exists():
        label = data.get('label', 'data')
        create_nxcansas_file(
            output_path, data['Q'], data['Intensity'],
            data.get('Error'), sample_name=Path(label).stem
        )

    save_unified_fit_results(
        filepath=output_path,
        q=data['Q'],
        intensity_data=data['Intensity'],
        intensity_model=intensity_model,
        residuals=residuals,
        levels=levels,
        background=fit_result['background'],
        chi_squared=fit_result.get('chi_squared', 0.0),
        num_levels=num_levels,
        error=data.get('Error'),
        uncertainties=uncertainties,
        setup_state=setup_state,
        slit_length=slit_length,
        intensity_model_ideal=intensity_model_ideal,
        # Scored on the fitted points with the optimiser's parameter count.
        fit_quality=model.fit_quality(),
        fit_q_range=(float(np.min(model.q_data)), float(np.max(model.q_data))),
    )

    return output_path


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def fit_unified(
    data_file: Union[str, Path],
    config_file: Union[str, Path],
    save_to_nexus: bool = True,
    with_uncertainty: bool = False,
    n_mc_runs: int = 10,
) -> Dict:
    """Fit Unified Fit model to a data file using parameters from a pyIrena config file.

    Parameters
    ----------
    data_file : str or Path
        Path to SAS data file (.h5/.hdf5 NXcanSAS, or .dat/.txt text).
    config_file : str or Path
        Path to a pyIrena JSON configuration file (created by Export Parameters
        in the GUI, or written manually).
    save_to_nexus : bool, optional
        If True (default), save fit results to an NXcanSAS HDF5 file alongside
        the input data (same file for NXcanSAS input, or ``<name>_NX.h5`` for
        text input).
    with_uncertainty : bool, optional
        If True, run *n_mc_runs* Gaussian-noise-perturbed refits after the main
        fit and store per-parameter 1σ uncertainties (``G_err``, ``Rg_err``,
        ``B_err``, ``P_err``, ``ETA_err``, ``PACK_err``, ``background_err``)
        in the NXcanSAS HDF5 file.  Default False.
    n_mc_runs : int, optional
        Number of Monte Carlo perturbation runs when *with_uncertainty* is True.
        Default 10.

    Returns
    -------
    dict
        On success, a dictionary with::

            ``'success'``        bool — True if the fit finished with finite
                                 parameters (an accepted result). Whether the
                                 optimiser converged or stopped at its budget is
                                 ``fit_result['converged']`` / ``['message']``.
            ``'model'``          UnifiedFitModel — the fitted model object.
            ``'parameters'``     dict — structured fit summary (levels, chi_squared, …).
            ``'uncertainties'``  dict or None — MC parameter uncertainties (None when
                                 ``with_uncertainty=False`` or fewer than 2 runs succeeded).
            ``'data'``           dict — Q, Intensity, Error, intensity_model, residuals.
            ``'output_file'``    Path or None — NXcanSAS output path (if save_to_nexus).
            ``'input_file'``     Path
            ``'config_file'``    Path
            ``'message'``        str — human-readable summary.

        Never None: a failure that leaves no result (unreadable config or data, an exception) returns ``{'success': False, 'message', 'stage', 'output_file': None}`` (``batch._common.batch_failure``; None before 1.5.0).
        A failed fit (optimizer did not converge) still returns a dict with
        ``'success': False`` so the caller can inspect the partial result;
        nothing is written to the file then, so a previously stored result
        is kept.

    Examples
    --------
    >>> result = fit_unified("sample.h5", "pyirena_config.json")
    >>> if result and result['success']:
    ...     print(result['parameters']['chi_squared'])

    >>> # With MC uncertainty analysis:
    >>> result = fit_unified("sample.h5", "pyirena_config.json",
    ...                      with_uncertainty=True, n_mc_runs=20)
    >>> if result and result['uncertainties']:
    ...     print(result['uncertainties']['levels'][0]['Rg'])
    """
    _ensure_console()
    data_file = Path(data_file)
    config_file = Path(config_file)

    # --- Load config ---
    # unwrap_config is the one envelope reader (AGENTS.md invariant 6): it
    # accepts every wrapper pyIrena writes, which this function used to
    # bypass by reading config['unified_fit'] directly.
    from pyirena.core.tool_config import ConfigError, build_setup, unwrap_config
    try:
        config = _load_config(config_file)
        if config is None:
            return batch_failure(f"Could not read the config file {config_file!r}.", 'config')
        _, unified_state, _ = unwrap_config(config, 'unified_fit', allow_bare=False)
    except ConfigError as exc:
        log.info(f"[pyirena.batch] Config file '{config_file}': {exc}")
        return batch_failure(f"Config file {config_file!r}: {exc}", 'config')
    except Exception as exc:
        log.error(f"[pyirena.batch] Unexpected error reading config:\n{traceback.format_exc()}")
        return batch_failure(f"Unexpected error reading the config: {exc}", 'config')

    # --- Load data ---
    # "load_slit_smeared": true loads the file's slit-smeared (_SMR) dataset;
    # model smearing then follows the data (apply_data_slit_settings).
    load_slit_smeared = bool(unified_state.get('load_slit_smeared', False))
    try:
        data = _load_data(data_file, load_slit_smeared=load_slit_smeared)
        if data is None:
            return batch_failure(f"Could not load the data file {data_file!r}.", 'load')
    except Exception as exc:
        log.error(f"[pyirena.batch] Unexpected error loading data:\n{traceback.format_exc()}")
        return batch_failure(f"Unexpected error loading the data: {exc}", 'load')

    # --- Build model + run settings (shared with analyze) ---
    try:
        setup = build_setup(
            config, 'unified_fit',
            data_is_slit_smeared=bool(data.get('is_slit_smeared')),
            data_slit_length=float(data.get('slit_length', 0.0) or 0.0))
        model = setup.model
        num_levels = model.num_levels
        for note in setup.warnings:
            log.warning(f"[pyirena.batch] {note}")
        if model.use_slit_smearing:
            log.info(f"[pyirena.batch] Slit smearing enabled (SL={model.slit_length:.4g} 1/A).")
    except Exception as exc:
        log.error(f"[pyirena.batch] Error building model from config:\n{traceback.format_exc()}")
        return batch_failure(f"Could not build the model from the config: {exc}", 'config')

    Q = data['Q']
    Intensity = data['Intensity']
    Error = data.get('Error')

    # --- Fit (+ MC): the shared Unified runner, as the GUI and the API ---
    # Walks limits like the GUI (decision D1, planning/fit-runner/); until
    # 1.2.1 batch used a plain fit, so a fit that reached a bound reported
    # the bound value.
    from pyirena.core.fit_runner import run_unified
    from pyirena.state.state_manager import text_import_settings
    fraction = text_import_settings()["error_fraction"]
    try:
        run = run_unified(
            model, Q, Intensity, Error,
            q_min=setup.fit_q_min, q_max=setup.fit_q_max,
            error_fraction=fraction,
            no_limits=bool(unified_state.get('no_limits', False)),
            n_mc_runs=(n_mc_runs if with_uncertainty else 0),
            mc_noise_fraction=fraction)
        fit_result = run.result
        q_fit = run.data.q
        for note in run.notes:
            log.info(f"[pyirena.batch] {note}")
    except Exception as exc:
        log.error(f"[pyirena.batch] Fitting failed for '{data_file}':\n{traceback.format_exc()}")
        return batch_failure(f"Fit failed for {str(data_file)!r}: {exc}", 'fit')

    uncertainties = None
    if run.mc is not None:
        if run.mc.get('available'):
            uncertainties = run.mc['uncertainties']
            log.info(f"[pyirena.batch] MC uncertainty: {run.mc['n_ok']}/{run.mc['n_runs']} "
                     "refits succeeded.")
        else:
            log.error(f"[pyirena.batch] MC uncertainty not computed: {run.mc['reason']}.")

    # --- Build return structure ---
    try:
        # Smeared model matches the (smeared) data when smearing is on.
        intensity_model = model.calculate_intensity_smeared(Q)
        from pyirena.core.fit_data import fit_residuals
        residuals = fit_residuals(Intensity, intensity_model, Error, fraction, q=Q)

        level_summaries = []
        for i, lv in enumerate(fit_result.get('levels', model.levels)):
            level_summaries.append({
                'level': i + 1,
                'G': lv.G, 'Rg': lv.Rg, 'B': lv.B, 'P': lv.P,
                'RgCutoff': lv.RgCO, 'ETA': lv.ETA, 'PACK': lv.PACK,
                'correlated': lv.correlations,
            })

        parameters = {
            'num_levels': num_levels,
            'background': fit_result.get('background', model.background),
            'chi_squared': fit_result.get('chi_squared', 0.0),
            'reduced_chi_squared': fit_result.get('reduced_chi_squared', 0.0),
            'n_iterations': fit_result.get('n_iterations', 0),
            'levels': level_summaries,
        }

        success = bool(fit_result.get('success', False))
        result = {
            'success': success,
            'tool': 'unified_fit',
            'input_file': data_file,
            'config_file': config_file,
            'output_file': None,
            'model': model,
            'fit_result': fit_result,
            'parameters': parameters,
            'uncertainties': uncertainties,
            'data': {
                'Q': Q,
                'Intensity': Intensity,
                'Error': Error,
                'Q_fit': q_fit,
                'intensity_model': intensity_model,
                'residuals': residuals,
            },
            'message': (
                f"Unified Fit: {num_levels} level(s), "
                f"chi²={parameters['chi_squared']:.4g}, "
                f"success={success}"
            ),
        }
    except Exception as exc:
        log.error(f"[pyirena.batch] Error building result structure:\n{traceback.format_exc()}")
        return batch_failure(f"Could not assemble the result: {exc}", 'result')

    # --- Save to NXcanSAS ---
    # Only an accepted fit is written: a failed one would replace the file's
    # last accepted result. It is still returned for inspection.
    if save_to_nexus and not success:
        log.warning("[pyirena.batch] fit did not succeed; nothing written to the file.")
    elif save_to_nexus:
        try:
            setup_state = _build_setup_state(unified_state, model,
                                             setup.fit_q_min, setup.fit_q_max)
            output_path = _save_to_nexus(
                data, model, fit_result, num_levels,
                uncertainties=uncertainties, setup_state=setup_state,
            )
            result['output_file'] = output_path
        except Exception:
            log.warning(f"[pyirena.batch] Warning: could not save NXcanSAS file:\n"
                  f"{traceback.format_exc()}")
            # Non-fatal: return result without output_file

    log.info(f"[pyirena.batch] {result['message']}")
    return result
