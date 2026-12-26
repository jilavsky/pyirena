"""
pyirena.batch._common — Shared config/data-loading helpers for the batch API.

Split from the original monolithic pyirena/batch.py (no behavior change).
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Optional, Union

if TYPE_CHECKING:
    pass

log = logging.getLogger(__name__)

#: Stages a batch call can fail in (the ``stage`` key of :func:`batch_failure`).
BATCH_STAGES = ("input", "config", "load", "fit", "save", "result")


def batch_failure(message: str, stage: str, **extra) -> Dict:
    """The one failure result of every public ``pyirena.batch`` function.

    Since 1.5.0 every batch function returns a dict, never ``None``
    (decided 26-12-2026): a script looping over hundreds of files can log
    *why* one failed and go on. Always present: ``success`` (False),
    ``message`` (the reason, also logged), ``stage`` (one of
    :data:`BATCH_STAGES`: where it failed) and ``output_file`` (None).
    *extra* adds tool-specific keys. ``if result and result['success']``
    works as before; ``if result is None`` no longer detects a failure.
    """
    out: Dict = {"success": False, "message": str(message), "stage": stage,
                 "output_file": None}
    out.update(extra)
    return out


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _load_config(config_file: Union[str, Path]) -> Optional[Dict]:
    """Read a pyIrena JSON config file.  Returns None if it cannot be read.

    Only checks that the file holds a JSON object. Deciding whether that
    object is a configuration — and for which tool — is the shared reader's
    job (:func:`pyirena.core.tool_config.unwrap_config`, AGENTS.md invariant
    6), which accepts every wrapper pyIrena writes. A ``_pyirena_config``
    header check used to stand here as a second gatekeeper, and it refused an
    ``export_results()`` reply saved as JSON — the wrapper ``analyze()`` takes.
    """
    config_file = Path(config_file)
    try:
        with open(config_file, 'r', encoding='utf-8') as f:
            config = json.load(f)
    except Exception as e:
        log.error(f"[pyirena.batch] Cannot read config file '{config_file}': {e}")
        return None

    if not isinstance(config, dict):
        log.error(f"[pyirena.batch] '{config_file}' is not a pyIrena configuration file "
                  f"(expected a JSON object, got {type(config).__name__}).")
        return None

    return config


def _load_data(
    data_file: Union[str, Path], load_slit_smeared: bool = False
) -> Optional[Dict]:
    """Load SAS data from a text (.dat/.txt/.csv) or HDF5 file.

    Text files are converted to a cleaned NXcanSAS HDF5 sibling via
    ``ensure_nxcansas_sibling`` before loading, so all callers always
    receive ``is_nxcansas=True`` and a valid HDF5 filepath.  The sibling
    is cached by mtime and reused on subsequent calls.  The Q column is
    converted to 1/Å using the Q-unit assumption configured in the Data
    Selector's Configure dialog (Text File Options → Q unit in text files;
    ``state_manager``'s ``data_selector.q_unit``, default ``'1/A'``).

    Parameters
    ----------
    load_slit_smeared : bool
        When True, load the slit-smeared (``_SMR``) sibling of the file's
        default dataset if one exists (JSON config key ``"load_slit_smeared"``).
        The returned dict carries ``slit_length`` (1/Å) and ``is_slit_smeared``
        so downstream fitting can enable model smearing.

    Returns a dict with keys: Q, Intensity, Error (may be None), plus
    ``slit_length`` and ``is_slit_smeared``.
    """
    from pyirena.io.hdf5 import readGenericNXcanSAS

    data_file = Path(data_file)
    if not data_file.exists():
        log.error(f"[pyirena.batch] Data file not found: '{data_file}'")
        return None

    from pyirena.core.file_types import is_text_data_file

    try:
        if is_text_data_file(data_file):
            from pyirena.io.text_import import ensure_nxcansas_sibling
            from pyirena.state.state_manager import text_import_settings
            h5_file = ensure_nxcansas_sibling(data_file, **text_import_settings())
            data = readGenericNXcanSAS(
                str(h5_file.parent), h5_file.name,
                prefer_slit_smeared=load_slit_smeared,
            )
            actual_file = h5_file
        else:
            data = readGenericNXcanSAS(
                str(data_file.parent), data_file.name,
                prefer_slit_smeared=load_slit_smeared,
            )
            actual_file = data_file
    except Exception as e:
        log.error(f"[pyirena.batch] Error reading '{data_file}': {e}")
        return None

    if data is None:
        log.error(f"[pyirena.batch] Could not read data from '{data_file}'")
        return None

    data['filepath'] = str(actual_file)
    data['is_nxcansas'] = True
    data.setdefault('label', data_file.stem)
    data.setdefault('slit_length', 0.0)
    data.setdefault('is_slit_smeared', False)

    # Enforcement: asking for slit-smeared data but the loaded curve has no
    # slit length is a configuration error — fail loudly rather than silently
    # fitting a pinhole model to (what the user believes is) smeared data.
    if load_slit_smeared and not data.get('is_slit_smeared'):
        log.error(
            f"[pyirena.batch] 'load_slit_smeared' was requested but "
            f"'{data_file.name}' has no slit-smeared dataset (no dQl). "
            "Remove the flag or provide slit-smeared data."
        )
        return None

    return data


def _result_file(data: Dict) -> Path:
    """The HDF5 file results for *data* are written to.

    Always the file the data were read from — the converted NXcanSAS sibling
    for text input — never the path the caller passed. Gating the save on the
    caller's extension is how Simple Fits, WAXS and Modeling reported success
    on a ``.dat`` file and wrote nothing.
    """
    return Path(data['filepath'])


def uncertainty_provenance(data: Dict) -> Optional[Dict]:
    """Metadata recording that *data*'s σ was not measured, or None.

    ``{'uncertainty_note': …}`` for σ estimated from the data (1.5.0),
    ``{'generated_uncertainty_fraction': f}`` for σ = I × f; merged into an
    output file's provenance group by Data Manipulation, averaging and Merge.
    """
    unc = data.get('uncertainty')
    if not unc:
        return None
    if unc.get('source') == 'fraction':
        return {'generated_uncertainty_fraction': float(unc.get('fallback_fraction') or 0.05),
                'uncertainty_note': unc.get('note', '')}
    if unc.get('source') == 'estimated':
        return {'uncertainty_note': unc.get('note', '')}
    return None


def _error_or_generated(data: Dict):
    """The dataset's uncertainty, and a provenance record when it was not measured.

    A valid HDF5 file without ``Idev`` loads with σ estimated from the data
    (the readers do it, 1.5.0) and ``data['uncertainty']`` saying so; data
    that still arrive without any get it estimated here.

    Returns:
        ``(error_array, provenance)`` — *provenance* is None when the data
        carried their own uncertainties, else a dict to merge into the output
        metadata (see :func:`uncertainty_provenance`).
    """
    import numpy as np

    err = data.get('Error')
    if err is not None:
        return np.asarray(err, dtype=float), uncertainty_provenance(data)
    from pyirena.core.uncertainty_estimate import estimate_uncertainty
    from pyirena.state.state_manager import text_import_settings
    frac = float(text_import_settings()['error_fraction'])
    est = estimate_uncertainty(data['Q'], data['Intensity'], fallback_fraction=frac)
    return est.sigma, uncertainty_provenance({'uncertainty': est.info()})
