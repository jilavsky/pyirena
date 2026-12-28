"""
pyirena.batch.simple — Headless simple-model fitting (fit_simple, fit_simple_from_config).

Split from the original monolithic pyirena/batch.py (no behavior change).
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Optional, Union

import numpy as np

from pyirena.logging_setup import ensure_console_output as _ensure_console

if TYPE_CHECKING:
    from pyirena.core.simple_fits import SimpleFitModel

log = logging.getLogger(__name__)

from pyirena.batch._common import _load_config, _load_data, _result_file, batch_failure

# ---------------------------------------------------------------------------
# fit_simple — headless Simple Fits API
# ---------------------------------------------------------------------------

def fit_simple(
    data_file: Union[str, Path],
    config: Union[Dict, 'SimpleFitModel'],
    with_uncertainty: bool = False,
    n_mc_runs: int = 50,
    q_min: Optional[float] = None,
    q_max: Optional[float] = None,
    fixed_params: Optional[Dict] = None,
    verbose: bool = True,
    setup_state: Optional[Dict] = None,
    save_to_nexus: bool = True,
    no_limits: bool = False,
    load_slit_smeared: Optional[bool] = None,
) -> Dict:
    """
    Fit a single analytical model to one SAS file and save the result.

    Parameters
    ----------
    data_file : str or Path
        Path to a text (.dat/.txt/.csv) or NXcanSAS HDF5 file.  Text input is
        converted to an NXcanSAS sibling and the result is saved there.
    config : dict or SimpleFitModel
        Model configuration.  If a dict, must have key ``'model'`` (model
        name string) and optionally ``'params'``, ``'limits'``,
        ``'use_complex_bg'``.  Example::

            {'model': 'Guinier', 'params': {'I0': 5.0, 'Rg': 80.0}}

        Alternatively pass a ``SimpleFitModel`` instance directly.
    with_uncertainty : bool
        If True, run a Monte Carlo uncertainty analysis after the initial
        fit.  Perturbs the data ``n_mc_runs`` times by one-sigma Gaussian
        noise and fits each perturbed dataset; the standard deviation of
        the resulting parameter distributions updates ``params_std`` in
        the returned result.
    n_mc_runs : int
        Number of Monte Carlo perturbation runs (used only when
        ``with_uncertainty=True``).
    q_min, q_max : float or None
        Q range [Å⁻¹] to use for fitting.  Data outside this range is
        excluded.  None means use all data.
    verbose : bool
        If True, print progress messages to stdout.
    load_slit_smeared : bool or None
        Load the file's slit-smeared (``_SMR``) dataset — the config key
        ``"load_slit_smeared"``, read the same way by every tool. None means
        "use the config dict's key" (False when absent). Which dataset to
        load is its own setting: a model with slit smearing switched on at a
        typed-in slit length fits whatever curve is loaded.

    Returns
    -------
    dict
        Fit result dict (same structure as ``SimpleFitModel.fit()``), plus
        ``'output_file'`` — the HDF5 file the result was written to, or None
        when nothing was written (``save_to_nexus=False`` or a save error,
        which is logged).  Never None: a failure that leaves no result (unreadable config or data, an exception) returns ``{'success': False, 'message', 'stage', 'output_file': None}`` (``batch._common.batch_failure``; None before 1.5.0).
    """
    _ensure_console()
    from pyirena.core.simple_fits import SimpleFitModel
    from pyirena.io.nxcansas_simple_fits import save_simple_fit_results

    data_file = Path(data_file)

    # ── Build model object ───────────────────────────────────────────────────
    if isinstance(config, SimpleFitModel):
        model = config
        if n_mc_runs != 50:
            model.n_mc_runs = n_mc_runs
    elif isinstance(config, dict):
        model = SimpleFitModel.from_dict(config)
        model.n_mc_runs = n_mc_runs
    else:
        log.info(f"[pyirena.batch.fit_simple] config must be a dict or SimpleFitModel, "
              f"got {type(config).__name__}")
        return batch_failure(f"config must be a dict or SimpleFitModel, got {type(config).__name__}.", 'input')

    # ── Load data ────────────────────────────────────────────────────────────
    # "load_slit_smeared" picks the file's _SMR dataset, exactly as Unified,
    # Sizes and Modeling read it; smearing is then auto-enabled at the
    # file-derived slit length. It used to be read only from a config *dict*,
    # so fit_simple_from_config (which passes a built model) never saw it and
    # fitted the desmeared copy as pinhole.
    if load_slit_smeared is None:
        load_slit_smeared = bool(
            config.get('load_slit_smeared', False) if isinstance(config, dict) else False)
    data = _load_data(data_file, load_slit_smeared=load_slit_smeared)
    if data is None:
        return batch_failure(f"Could not load the data file {data_file!r}.", 'load')

    q = np.asarray(data.get('Q', data.get('q', [])), dtype=float)
    I = np.asarray(data.get('Intensity', data.get('intensity', [])), dtype=float)
    dI = data.get('Error', data.get('error', None))
    dI = np.asarray(dI, dtype=float) if dI is not None else None

    # Auto-enable model smearing when the loaded curve is slit smeared (unless
    # a slit length was already set explicitly on the model/config).
    if data.get('is_slit_smeared') and not (model.use_slit_smearing and model.slit_length > 0):
        model.use_slit_smearing = True
        model.slit_length = float(data.get('slit_length', 0.0) or 0.0)

    # ── Fit (+ MC): the shared Simple Fits runner, as the API ──────────────
    # Replays the Invariant background pre-fit on the full curve, applies the
    # shared point rule (I <= 0 kept, sigma <= 0 repaired — this path used to
    # drop sigma <= 0 points), honours no_limits (it was ignored here), and
    # holds the GUI's "Fit?"-unchecked parameters fixed.
    from pyirena.core.fit_runner import run_simple
    from pyirena.state.state_manager import text_import_settings
    fraction = text_import_settings()["error_fraction"]
    if with_uncertainty and model.is_calculation:
        log.info("[pyirena.batch] MC uncertainty is not applicable to "
                 f"calculation model '{model.model}' — skipped.")
    if verbose:
        log.info(f"[pyirena.batch] Fitting {model.model} to '{data_file.name}' ...")
    run = run_simple(model, q, I, dI, q_min=q_min, q_max=q_max,
                     fixed_params=fixed_params or None, no_limits=bool(no_limits),
                     error_fraction=fraction,
                     n_mc_runs=(n_mc_runs if with_uncertainty else 0),
                     mc_noise_fraction=fraction)
    for note in run.notes:
        if 'failed' in note or 'warning' in note.lower():
            log.warning(f"[pyirena.batch] {note}")
        elif verbose:
            log.info(f"[pyirena.batch] {note}")
    if len(run.data.q) < 2:
        log.info(f"[pyirena.batch.fit_simple] Too few data points after Q masking "
                 f"({len(run.data.q)} points, need ≥ 2).")
        return batch_failure(f"Too few data points after Q masking ({len(run.data.q)}, need at least 2).", 'fit')
    result = run.result

    if not result.get('success'):
        msg = result.get('error', 'Unknown error')
        log.error(f"[pyirena.batch.fit_simple] Fit failed: {msg}")
        result['output_file'] = None
        if save_to_nexus:
            log.warning("[pyirena.batch.fit_simple] fit failed; nothing written.")
        return result

    if verbose:
        rchi2 = result.get('reduced_chi2')
        if rchi2 is not None:
            log.info(f"[pyirena.batch] Fit succeeded.  Reduced χ² = {rchi2:.4g}")
        else:
            derived = result.get('derived', {})
            log.info("[pyirena.batch] Calculation done.  "
                     + '  '.join(f'{k}={v:.4g}' for k, v in derived.items()))

    if run.mc is not None:
        result['mc_n_ok'] = run.mc['n_ok']
        result['mc_n_runs'] = run.mc['n_runs']
        if run.mc['available']:
            result['params_std'] = run.mc['params_std']
            result['n_mc_runs'] = run.mc['n_runs']   # saved with the σ
            if verbose:
                log.info(f"[pyirena.batch] MC uncertainty done "
                         f"({run.mc['n_ok']}/{run.mc['n_runs']} successful runs).")
        else:
            log.error(f"[pyirena.batch] MC uncertainty not computed: {run.mc['reason']}.")

    # ── Save to HDF5 ─────────────────────────────────────────────────────────
    # save_to_nexus=False must actually mean it: this writes into the file it
    # was handed, so a caller that asked not to — a test, a read-only sweep
    # over someone's data — must not find their file modified afterwards.
    # The result goes to the file the data were read from (the NXcanSAS
    # sibling for text input), as Unified, Sizes and Carbon do; testing the
    # caller's extension here skipped .dat/.nxs input while reporting success.
    result['output_file'] = None
    if save_to_nexus:
        out_path = _result_file(data)
        try:
            save_simple_fit_results(
                filepath=out_path,
                result=result,
                model_obj=model,
                intensity_data=run.data.intensity,
                intensity_error=run.data.error,
                setup_state=setup_state,
            )
            result['output_file'] = out_path
            if verbose:
                log.info(f"[pyirena.batch] Results saved to '{out_path.name}'")
        except Exception as exc:
            log.error(f"[pyirena.batch.fit_simple] Could not save results to "
                      f"'{out_path}': {exc}")

    return result


def fit_simple_from_config(
    data_file: Union[str, Path],
    config_file: Union[str, Path],
    save_to_nexus: bool = True,
    with_uncertainty: bool = False,
    n_mc_runs: int = 10,
) -> Dict:
    """Fit a Simple Fits model using parameters from a pyIrena config file.

    Thin wrapper around :func:`fit_simple` that reads the ``simple_fits``
    section from a JSON config file and delegates to :func:`fit_simple`.
    This allows the same ``(data_file, config_file, save_to_nexus)`` calling
    convention used by :func:`fit_unified` and :func:`fit_sizes`.

    Parameters
    ----------
    data_file : str or Path
        Path to SAS data file (NXcanSAS HDF5, or .dat/.txt/.csv text).
    config_file : str or Path
        Path to a pyIrena JSON configuration file containing a
        ``'simple_fits'`` section (created by "Export Parameters" in the
        Simple Fits GUI panel), or any other wrapper the shared reader
        accepts (an ``export_results()`` reply saved as JSON, …).
    save_to_nexus : bool, optional
        If True (default), save fit results into the HDF5 file — the
        NXcanSAS sibling for text input.
    with_uncertainty : bool, optional
        If True, run Monte Carlo uncertainty estimation.  Default False.
    n_mc_runs : int, optional
        Number of MC runs (used only when *with_uncertainty* is True).

    Returns
    -------
    dict
        Fit result dict (same structure as :meth:`SimpleFitModel.fit`) with
        ``'success'`` and ``'message'`` keys guaranteed. Never None: a failure that leaves no result (unreadable config or data, an exception) returns ``{'success': False, 'message', 'stage', 'output_file': None}`` (``batch._common.batch_failure``; None before 1.5.0).
    """
    _ensure_console()
    config_file = Path(config_file)
    config = _load_config(config_file)
    if config is None:
        log.error(f"[pyirena.batch.fit_simple_from_config] Cannot load config: {config_file}")
        return batch_failure(f"Could not read the config file {config_file!r}.", 'config')

    # The one envelope reader and translator (AGENTS.md invariant 6), shared
    # with analyze: GUI param_limits/param_fixed spelling, the envelope's
    # fit_q_range and held parameters, and no_limits (ignored here before).
    from pyirena.core.tool_config import ConfigError, build_setup, unwrap_config
    try:
        _, sf_cfg, _ = unwrap_config(config, 'simple_fits', allow_bare=False)
        setup = build_setup(config, 'simple_fits')
    except ConfigError as exc:
        log.info(f"[pyirena.batch.fit_simple_from_config] {exc}")
        return batch_failure(str(exc), 'config')

    # Pass the built model rather than the dict: fit_simple() would otherwise
    # re-run from_dict() on a section still spelling 'param_limits', losing
    # the user's bounds.
    result = fit_simple(
        data_file=data_file,
        config=setup.model,
        with_uncertainty=with_uncertainty,
        n_mc_runs=n_mc_runs,
        q_min=setup.fit_q_min,
        q_max=setup.fit_q_max,
        fixed_params=setup.fixed_params or None,
        verbose=True,
        setup_state=sf_cfg,
        save_to_nexus=save_to_nexus,
        no_limits=bool(sf_cfg.get('no_limits', False)),
        load_slit_smeared=setup.load_slit_smeared,
    )

    # Normalise error key so BatchWorker can always call result.get('message')
    if not result.get('success'):
        result.setdefault('message', result.get('error', 'fit failed'))

    return result
