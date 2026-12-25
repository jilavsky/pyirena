"""
pyirena.batch.carbon_fit — headless Carbon model fitting.

Runs exactly the same :class:`~pyirena.core.carbon_fit.CarbonFitModel` the GUI
panel drives, from a JSON config section instead of a panel.  Because the whole
model — sections, peak list, links, fit flags and bounds — is one
``to_dict()``, the config section *is* the model and there is no second
translation layer to keep in step.

The ``carbon_fit`` section of a pyIrena config file is therefore whatever
``CarbonFitModel.to_dict()`` produced, optionally wrapped by the panel's own
state (the panel nests it under ``"model"``).  Both shapes load.

Example:
    >>> from pyirena.batch import fit_carbon                     # doctest: +SKIP
    >>> res = fit_carbon("carbon_powder.h5", "pyirena_config.json")
    >>> if res['success']:                                       # doctest: +SKIP
    ...     print(res['derived']['S_part_m2_g'], "m2/g")
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, Optional, Union

import numpy as np

from pyirena.batch._common import _load_config, _load_data, _result_file
from pyirena.logging_setup import ensure_console_output as _ensure_console

log = logging.getLogger(__name__)


def fit_carbon_from_config(
    data_file: Union[str, Path],
    config_file: Union[str, Path],
    save_to_nexus: bool = True,
    with_uncertainty: bool = False,
    n_mc_runs: int = 10,
) -> Optional[Dict]:
    """Fit the Carbon model using the ``carbon_fit`` section of a config file.

    Args:
        data_file: SAS data file — text (.dat/.txt/.csv) or NXcanSAS HDF5.
        config_file: pyIrena JSON config with a ``carbon_fit`` section, written
            by the panel's "Save params to JSON" button or by hand.
        save_to_nexus: Write results into ``entry/carbon_fit_results`` in the
            HDF5 file.
        with_uncertainty: Run the Monte-Carlo uncertainty pass.
        n_mc_runs: Number of Monte-Carlo passes when ``with_uncertainty``.

    Returns:
        Result dict, always with ``success`` and ``message``.  On success it
        also carries ``params``, ``errors``, ``derived``, ``chi_squared``,
        ``reduced_chi_squared``, ``n_points``, ``n_params`` and the arrays
        ``q``, ``I_data``, ``I_model``, ``I_porod``, ``I_mp``, ``I_waxs``,
        and ``output_file`` — the HDF5 file written (the NXcanSAS sibling for
        text input), or None when nothing was written.
    """
    _ensure_console()
    config_file = Path(config_file)
    config = _load_config(config_file)
    if config is None:
        return {'success': False, 'message': f"Cannot load config: {config_file}"}

    # The one envelope reader (AGENTS.md invariant 6).
    from pyirena.core.tool_config import ConfigError, unwrap_config
    try:
        _, section, _ = unwrap_config(config, 'carbon_fit', allow_bare=False)
    except ConfigError as exc:
        msg = f"'{config_file.name}': {exc}"
        log.info("[pyirena.batch.fit_carbon] %s", msg)
        return {'success': False, 'message': msg}

    # Build the setup from the whole wrapper, not the bare section: an
    # export_results() reply states the fitted Q range beside the model, and
    # only the envelope reader sees it.
    from pyirena.core.tool_config import build_setup
    try:
        setup = build_setup(config, 'carbon_fit')
    except ConfigError as exc:
        msg = f"'{config_file.name}': {exc}"
        log.info("[pyirena.batch.fit_carbon] %s", msg)
        return {'success': False, 'message': msg}

    return fit_carbon_model(
        data_file=data_file,
        config=section,
        save_to_nexus=save_to_nexus,
        with_uncertainty=with_uncertainty,
        n_mc_runs=n_mc_runs,
        setup_state=section,
        setup=setup,
    )


#: Short alias, matching ``fit_unified`` / ``fit_sizes`` / ``fit_waxs``.
fit_carbon = fit_carbon_from_config


def fit_carbon_model(
    data_file: Union[str, Path],
    config: Dict,
    save_to_nexus: bool = True,
    with_uncertainty: bool = False,
    n_mc_runs: int = 10,
    verbose: bool = True,
    setup_state: Optional[Dict] = None,
    setup=None,
) -> Dict:
    """Fit one data file with a Carbon model config dict.

    Args:
        data_file: Text or NXcanSAS HDF5 data file.
        config: The model's ``to_dict()``, or a panel state dict containing it
            under ``"model"``.  Missing keys take their defaults, so a config
            written by an older pyIrena still runs.
        save_to_nexus: Save into ``entry/carbon_fit_results``.
        with_uncertainty: Run the Monte-Carlo uncertainty pass, overriding the
            config's own ``n_mc_runs``.
        n_mc_runs: Passes to use when ``with_uncertainty`` is set.
        verbose: Log progress.
        setup_state: State embedded as ``_pyirena_config`` for setup restore;
            defaults to the model's own dict.
        setup: A :class:`~pyirena.core.tool_config.ToolSetup` already built
            from the whole config wrapper (so the envelope's fit Q range is
            kept); built from *config* when None.

    Returns:
        Result dict — see :func:`fit_carbon_from_config`.
    """
    _ensure_console()

    data_file = Path(data_file)
    if verbose:
        log.info("[pyirena.batch.fit_carbon] %s", data_file.name)

    loaded = _read_data(data_file, verbose=verbose)
    if loaded is None:
        return {'success': False,
                'message': f"Could not load data from {data_file.name}"}
    q, I, err, h5_path = loaded

    # The shared translator and the shared Carbon runner, as the API: the
    # config's Q range (panel or model keys, 0 = open), its no_limits (it was
    # ignored here), and MC only when asked for (a stored n_mc_runs used to
    # switch it on by itself).
    from pyirena.core.fit_runner import run_carbon
    from pyirena.core.tool_config import build_setup
    from pyirena.state.state_manager import text_import_settings
    try:
        if setup is None:
            setup = build_setup(config, 'carbon_fit')
        model = setup.model
        fraction = text_import_settings()["error_fraction"]
        run = run_carbon(model, q, I, err,
                         q_min=setup.fit_q_min, q_max=setup.fit_q_max,
                         error_fraction=fraction,
                         n_mc_runs=(int(n_mc_runs) if with_uncertainty else 0),
                         no_limits=bool(config.get('no_limits', False)),
                         mc_noise_fraction=fraction)
        result = run.result
    except Exception as exc:
        log.error("[pyirena.batch.fit_carbon] fit failed: %s", exc)
        return {'success': False, 'message': f"Fit failed: {exc}"}

    saved_to = None
    if save_to_nexus and h5_path is not None and not result.success:
        # Keep the file's last accepted result; the failed attempt is still
        # returned below for inspection.
        log.warning("[pyirena.batch.fit_carbon] fit did not converge (%s); "
                    "nothing written to %s", result.message, h5_path.name)
    elif save_to_nexus and h5_path is not None:
        try:
            from pyirena.io.nxcansas_carbon_fit import save_carbon_fit_results
            save_carbon_fit_results(
                h5_path, result, model,
                setup_state=setup_state if setup_state is not None else model.to_dict())
            saved_to = h5_path
            if verbose:
                log.info("[pyirena.batch.fit_carbon] saved to %s:entry/carbon_fit_results",
                         h5_path.name)
        except Exception as exc:
            log.error("[pyirena.batch.fit_carbon] could not save results: %s", exc)

    out = result.to_dict()
    out['output_file'] = saved_to
    out.update({
        'q': result.q, 'I_data': result.I_data, 'I_model': result.I_model,
        'I_porod': result.I_porod, 'I_mp': result.I_mp, 'I_waxs': result.I_waxs,
        'residuals': result.residuals,
        'model': model.to_dict(),
    })
    return out


def _read_data(data_file: Path, verbose: bool = True):
    """Load (q, I, error, hdf5_path) from a text or NXcanSAS file.

    The shared batch loader (one text-extension list, ``.csv`` included):
    text files go through ``ensure_nxcansas_sibling`` first, so results
    always have somewhere NXcanSAS-shaped to be written back to.  Returns
    ``None`` if the file cannot be read.
    """
    try:
        data = _load_data(data_file)
    except Exception as exc:
        if verbose:
            log.error("[pyirena.batch.fit_carbon] load error: %s", exc)
        return None
    if data is None:
        return None
    h5_file = _result_file(data)

    q = np.asarray(data['Q'], dtype=float)
    I = np.asarray(data['Intensity'], dtype=float)
    err = data.get('Error')
    err = np.asarray(err, dtype=float) if err is not None else None
    return q, I, err, Path(h5_file)
