"""
pyirena.batch.manipulate — Headless data manipulation (manipulate_data, average_data).

Split from the original monolithic pyirena/batch.py (no behavior change).
"""

from __future__ import annotations

import logging
import traceback
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Optional

from pyirena.logging_setup import ensure_console_output as _ensure_console

if TYPE_CHECKING:
    pass

log = logging.getLogger(__name__)

from pyirena.batch._common import _error_or_generated, _load_data, batch_failure

# ===========================================================================
# Data Manipulation (headless)
# ===========================================================================

def manipulate_data(
    data_file,
    operation: str,
    config: Optional[Dict] = None,
    buffer_file=None,
    output_folder=None,
    verbose: bool = True,
) -> Dict:
    """Apply a data manipulation operation to a SAS dataset.

    Parameters
    ----------
    data_file : str or Path
        Path to the input data file.
    operation : str
        One of 'scale', 'trim', 'rebin', 'subtract', 'divide'.
    config : dict, optional
        Operation-specific parameters.  If None, uses defaults.
    buffer_file : str or Path, optional
        Path to the buffer/denominator file (for subtract/divide).
    output_folder : str or Path, optional
        Where to save the result.  If None, uses ``{data_folder}_manip``.
    verbose : bool
        Print progress messages.

    Returns
    -------
    dict
        Result dict with keys: success, operation, output_file, message.
    """
    _ensure_console()
    from pyirena.core.data_manipulation import (
        DataManipulation,
        DivideConfig,
        RebinConfig,
        ScaleConfig,
        SubtractConfig,
        TrimConfig,
    )
    from pyirena.io.nxcansas_data_manipulation import save_manipulated_data

    data_file = Path(data_file)
    data = _load_data(data_file)
    if data is None:
        return batch_failure(f"Could not load the data file {str(data_file)!r}.", 'load')

    q, I = data['Q'], data['Intensity']
    dI, generated = _error_or_generated(data)
    dQ = data.get('dQ')
    cfg = config or {}
    engine = DataManipulation

    try:
        if operation == 'scale':
            result = engine.scale(q, I, dI, dQ, ScaleConfig(**cfg))
        elif operation == 'trim':
            result = engine.trim(q, I, dI, dQ, TrimConfig(**cfg))
        elif operation == 'rebin':
            result = engine.rebin(q, I, dI, dQ, RebinConfig(**cfg))
        elif operation == 'subtract':
            if buffer_file is None:
                log.info("[pyirena.batch] buffer_file required for subtract")
                return batch_failure("buffer_file is required for subtract.", 'input')
            buf = _load_data(Path(buffer_file))
            if buf is None:
                return batch_failure(f"Could not load the buffer file {str(buffer_file)!r}.", 'load')
            buf_err, buf_generated = _error_or_generated(buf)
            generated = generated or buf_generated
            result = engine.subtract(
                q, I, dI, dQ,
                buf['Q'], buf['Intensity'],
                buf_err,
                SubtractConfig(**cfg),
                is_slit_smeared_sample=bool(data.get('is_slit_smeared', False)),
                slit_length_sample=float(data.get('slit_length', 0.0) or 0.0),
                is_slit_smeared_buffer=bool(buf.get('is_slit_smeared', False)),
                slit_length_buffer=float(buf.get('slit_length', 0.0) or 0.0),
            )
        elif operation == 'divide':
            if buffer_file is None:
                log.info("[pyirena.batch] buffer_file (denominator) required for divide")
                return batch_failure("buffer_file (the denominator) is required for divide.", 'input')
            den = _load_data(Path(buffer_file))
            if den is None:
                return batch_failure(f"Could not load the denominator file {str(buffer_file)!r}.", 'load')
            den_err, den_generated = _error_or_generated(den)
            generated = generated or den_generated
            result = engine.divide(
                q, I, dI, dQ,
                den['Q'], den['Intensity'],
                den_err,
                DivideConfig(**cfg),
                is_slit_smeared_num=bool(data.get('is_slit_smeared', False)),
                slit_length_num=float(data.get('slit_length', 0.0) or 0.0),
                is_slit_smeared_den=bool(den.get('is_slit_smeared', False)),
                slit_length_den=float(den.get('slit_length', 0.0) or 0.0),
            )
        else:
            log.info(f"[pyirena.batch] Unknown operation: {operation}")
            return batch_failure(f"Unknown operation {operation!r}.", 'input')
    except Exception as exc:
        log.error(f"[pyirena.batch.manipulate_data] Error:\n{traceback.format_exc()}")
        return batch_failure(f"{operation} failed: {exc}", 'fit')

    # Save
    if output_folder is None:
        output_folder = str(data_file.parent) + '_manip'
    output_folder = Path(output_folder)

    if generated is not None:
        # Record that (part of) the uncertainty was not measured.
        result.metadata.update(generated)
    try:
        out_path = save_manipulated_data(
            output_folder=output_folder,
            # Copy the HDF5 file actually read (a text input's sibling); name
            # the output and record provenance from the file the user gave.
            source_path=Path(data['filepath']),
            source_label=data_file,
            source_is_nxcansas=data.get('is_nxcansas', False),
            q=result.q, I=result.I, dI=result.dI, dQ=result.dQ,
            operation=result.operation,
            provenance=result.metadata,
            slit_length=float(
                result.metadata.get('slit_length',
                                    data.get('slit_length', 0.0)) or 0.0),
        )
    except Exception as exc:
        log.error(f"[pyirena.batch.manipulate_data] Save error:\n{traceback.format_exc()}")
        return batch_failure(f"Could not save the result: {exc}", 'save')

    msg = f"{operation} complete: {len(result.q)} points → {out_path.name}"
    if verbose:
        log.info(f"[pyirena.batch] {msg}")

    return {
        'success': True,
        'operation': operation,
        'output_file': out_path,
        'message': msg,
    }


def average_data(
    data_files,
    output_folder=None,
    verbose: bool = True,
    similarity_check: bool = False,
    similarity_p_min: float = 0.01,
    similarity_method: str = 'cormap',
    similarity_reference: str = 'first',
    similarity_normalize_scale: bool = True,
) -> Dict:
    """Average multiple SAS datasets.

    Parameters
    ----------
    data_files : list of str or Path
        Paths to data files to average.
    output_folder : str or Path, optional
        Where to save.  If None, uses ``{first_file_folder}_manip``.
    verbose : bool
        Print progress.
    similarity_check : bool
        When True, run a similarity analysis before averaging and discard
        outliers (likely radiation-damaged frames).
    similarity_p_min : float
        P-value threshold for rejection (0–1).  Frames with p < threshold are
        discarded.  Typical range: 0.001–0.05.
    similarity_method : str
        Similarity algorithm.  Currently ``'cormap'`` (Franke 2015).
    similarity_reference : str
        ``'first'`` — compare each frame vs. frame 0 (frame 0 always kept);
        ``'majority'`` — compare each frame vs. the median of all frames.
    similarity_normalize_scale : bool
        When True (default), rescale each frame to match the reference before
        comparing.  Removes flux-drift / absorption differences so that only
        shape differences are detected.

    Returns
    -------
    dict
        On success includes ``'rejected'``: list of ``(filename, p_value)``
        pairs for frames that were discarded by the similarity filter.
    """
    _ensure_console()
    from pyirena.core.data_manipulation import DataManipulation
    from pyirena.io.nxcansas_data_manipulation import save_manipulated_data

    files = [Path(f) for f in data_files]
    if not files:
        return batch_failure("No data files given.", 'input')

    datasets = []
    generated = None    # provenance record, if any input lacked measured σ
    loaded_files = []   # Path objects parallel to datasets
    loaded_data = []    # raw dicts parallel to datasets
    for fp in files:
        d = _load_data(fp)
        if d is None:
            continue
        q, I = d['Q'], d['Intensity']
        dI, frac = _error_or_generated(d)
        if frac is not None:
            generated = frac
        dQ = d.get('dQ')
        datasets.append((q, I, dI, dQ))
        loaded_files.append(fp)
        loaded_data.append(d)

    if len(datasets) < 2:
        log.info("[pyirena.batch] Need at least 2 datasets to average")
        return batch_failure("Need at least 2 datasets to average.", 'input')

    # --- Optional similarity filter ---
    rejected_pairs: list[tuple[str, float]] = []
    if similarity_check:
        from pyirena.core.similarity import check_similarity
        filenames = [fp.name for fp in loaded_files]
        sim_results = check_similarity(
            datasets,
            filenames=filenames,
            method=similarity_method,
            reference=similarity_reference,
            p_min=similarity_p_min,
            normalize_scale=similarity_normalize_scale,
        )
        if verbose:
            for r in sim_results:
                tag = "OK    " if r.accepted else "REJECT"
                log.info(f"  [{tag}] {r.filename}  p={r.p_value:.4f}"
                      f"  C={r.longest_run}  N={r.n_points}")
        accepted_idx = [r.idx for r in sim_results if r.accepted]
        rejected_pairs = [(r.filename, r.p_value) for r in sim_results if not r.accepted]
        datasets = [datasets[i] for i in accepted_idx]
        loaded_files = [loaded_files[i] for i in accepted_idx]
        loaded_data = [loaded_data[i] for i in accepted_idx]
        if len(datasets) < 2:
            log.info("[pyirena.batch] Too few datasets remain after similarity filtering.")
            return batch_failure("Too few datasets remain after similarity filtering.", 'fit')

    # Every frame must share the reference's slit geometry; otherwise the
    # output would inherit whichever came first.
    slit = [(bool(d.get('is_slit_smeared', False)), float(d.get('slit_length', 0.0) or 0.0))
            for d in loaded_data]
    try:
        result = DataManipulation.average(datasets, reference_index=0, slit=slit)
    except ValueError as exc:
        log.error(f"[pyirena.batch.average_data] {exc}")
        return batch_failure(str(exc), 'input', operation='avg',
                             n_datasets=len(datasets), rejected=rejected_pairs)

    if output_folder is None:
        output_folder = str(loaded_files[0].parent) + '_manip'
    output_folder = Path(output_folder)

    if generated is not None:
        result.metadata.update(generated)
    try:
        out_path = save_manipulated_data(
            output_folder=output_folder,
            source_path=Path(loaded_data[0]['filepath']),
            source_label=loaded_files[0],
            source_is_nxcansas=loaded_data[0].get('is_nxcansas', False),
            q=result.q, I=result.I, dI=result.dI, dQ=result.dQ,
            operation=result.operation,
            provenance=result.metadata,
            # Without this the averaged file loses its dQl, so a
            # slit-smeared series silently comes back as pinhole and any
            # later desmearing or smeared fitting is wrong.
            slit_length=float(result.metadata.get('slit_length', 0.0)),
        )
    except Exception as exc:
        log.error(f"[pyirena.batch.average_data] Save error:\n{traceback.format_exc()}")
        return batch_failure(f"Could not save the average: {exc}", 'save')

    msg = f"Average of {len(datasets)} datasets → {out_path.name}"
    if verbose:
        log.info(f"[pyirena.batch] {msg}")

    return {
        'success': True,
        'operation': 'avg',
        'output_file': out_path,
        'message': msg,
        'n_datasets': len(datasets),
        'rejected': rejected_pairs,
    }
