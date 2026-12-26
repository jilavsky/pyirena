"""
pyirena.io.text_import — clean and convert ASCII SAS files to NXcanSAS HDF5.

The canonical workflow for text data is:
1. Call ``ensure_nxcansas_sibling(text_path)`` once when a file is first used.
2. All subsequent operations (fitting, plotting, result saving) use the
   returned HDF5 path as if the data had always been in NXcanSAS format.

This confines all text-file awareness to the import step and removes the
ext-branch duplication that would otherwise appear in every consumer.

Cleaning rules (silent, logged, recorded in the HDF5)
------------------------------------------------------
- Points with Q ≤ 0 or non-finite Q are removed (occasional Q=0 rows).
- Points with I ≤ 0 or non-finite I are removed (beamstop zeros behind
  the beam-stop that the instrument should have stripped but often didn't;
  they are invisible on a log-intensity plot yet corrupt numerical fits).
- A file without an uncertainty column gets uncertainties **estimated from
  the data** (point-to-point scatter, :mod:`pyirena.core.uncertainty_estimate`;
  until 1.5.0 they were I × error_fraction). How they were obtained is written
  as attributes on the ``Idev`` dataset (``uncertainty_source``,
  ``uncertainty_note``, …) and in the conversion notes. Fewer than 20 points,
  or correlated noise when the user chooses so, fall back to
  E = I × error_fraction, recorded the same way.
- Surviving points with E ≤ 0 or non-finite E in a file that has an
  uncertainty column get  E = I × error_fraction  (default 5 %).
- dQ is truncated in parallel when present.
- Rows are put in increasing Q (by ``readTextFile``); rows at the same Q are
  kept and counted — the fits merge them with the shared point rule.

The cleaning report (counts per rule) is written into the HDF5 file under
``entry/notes/`` so provenance is never lost.

Naming convention
-----------------
The converted file is placed next to the original text file with the same
stem and a ``.h5`` extension: ``mydata.dat`` → ``mydata.h5`` (also applies
to ``.txt`` and ``.csv`` sources).

Ownership: a converted file carries the name of its source text file in the
``pyirena_converted_from`` root attribute. A file is *owned* by a text file
only when that attribute names it. An existing file that is not owned by the
requested source (a foreign HDF5, or the conversion of ``mydata.txt`` when
``mydata.dat`` is asked for) is never reused, rewritten or truncated; the next
free name is used instead: ``mydata.h5``, ``mydata_NX.h5``,
``mydata_dat_NX.h5``, ``mydata_dat_NX_2.h5``, … A file already owned by the
source at any of these names is found first, so results stored there are
not stranded.

Caching: if the owned sibling is newer than the text file and was converted
with the same ``q_unit``, it is returned as-is without re-reading the source.
Pass ``force=True`` to always regenerate. A rebuild is written to a temporary
file and moved into place only when complete, so a failed conversion leaves
the previous file as it was.

Q units
-------
Text files carry no unit metadata, so pyIrena assumes Q is already in 1/Å
(its native unit) unless told otherwise via the ``q_unit`` parameter (one of
``pyirena.io.hdf5.Q_UNIT_TO_ANGSTROM``'s keys). The assumed unit is recorded
in the converted file's provenance (``source.q_unit_assumed`` metadata and
the ``pyirena_q_unit`` HDF5 attribute), and changing it for a given file
invalidates any previously cached sibling.
"""

from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Tuple

import numpy as np

logger = logging.getLogger(__name__)

# Marker attribute written to HDF5 root to identify files we created.
_PROVENANCE_ATTR = 'pyirena_converted_from'

# Q-unit assumed at conversion time, written alongside the provenance marker
# so a later change to the Q-unit setting invalidates a stale cached sibling
# even though its mtime still looks up to date.
_Q_UNIT_ATTR = 'pyirena_q_unit'
#: Fraction of I used for uncertainties the text file did not have, and how
#: many points needed one. Recorded so a later change of the Data Selector's
#: "Generated uncertainty fraction" can be noticed on a cached sibling.
_ERROR_FRACTION_ATTR = 'pyirena_error_fraction'
_N_SYNTHESIZED_ATTR = 'pyirena_n_errors_synthesized'
#: Where the uncertainties came from: "file" (the text file's column),
#: "estimated" (from the data) or "fraction" (I × error_fraction). Absent in
#: files converted before 1.5.0. The same value, with the details, is on the
#: Idev dataset (``uncertainty_source``, ``uncertainty_note``, …).
_UNCERTAINTY_SOURCE_ATTR = 'pyirena_uncertainty_source'


class ConversionCancelled(RuntimeError):
    """The user chose Cancel when asked whether to rebuild a converted file."""


@dataclass
class SiblingRebuild:
    """What a rebuild of a converted ``.h5`` would replace — for asking the user.

    A converted file is rebuilt when the Q-unit setting changed since it was
    made (``reason="q_unit"``), when the text file is newer
    (``reason="source_newer"``), or on request (``reason="forced"``). Results
    are stored into the converted file, so when it holds any the caller is
    asked; see ``ensure_nxcansas_sibling(confirm_rebuild=…)``.
    """
    sibling: Path
    source: Path
    reason: str
    old_q_unit: str
    new_q_unit: str
    stored_results: list = field(default_factory=list)

    def describe(self) -> str:
        why = {
            "q_unit": (f"it was converted assuming Q in {self.old_q_unit}, and the "
                       f"Q-unit setting is now {self.new_q_unit}"),
            "source_newer": "the text file has changed since it was converted",
            "forced": "a re-conversion was requested",
            "uncertainty": ("it was converted before pyIrena 1.5.0 with uncertainties "
                            "generated as a fraction of I; they are now estimated "
                            "from the data"),
        }.get(self.reason, self.reason)
        return (f"'{self.sibling.name}' needs to be re-converted: {why}. It holds "
                f"stored results ({', '.join(self.stored_results)}), computed on "
                "the old data.")


# ── Public API ────────────────────────────────────────────────────────────────

def resolve_correlated_noise(estimate, intensity, policy: str = "estimate",
                             on_correlated_noise=None, name: str = ""):
    """Apply the correlated-noise decision to an uncertainty estimate.

    When *estimate* is flagged ``correlated`` (σ probably too small, see
    :mod:`pyirena.core.uncertainty_estimate`), *on_correlated_noise* — the
    GUI's question — is called with ``(estimate, name)`` and returns
    ``"estimate"`` or ``"fraction"``. Without a callback *policy* decides:
    the Data Selector setting, where ``"ask"`` counts as ``"estimate"``
    because nobody can be asked. Never blocks; the choice is recorded in the
    returned estimate.

    Args:
        estimate: :class:`~pyirena.core.uncertainty_estimate.UncertaintyEstimate`.
        intensity: The intensities it was made from (for the fraction).
        policy: ``"ask"``, ``"estimate"`` or ``"fraction"``.
        on_correlated_noise: Optional callback, see above.
        name: Data set name for messages.
    """
    if not estimate.correlated or estimate.source != "estimated":
        return estimate
    choice = on_correlated_noise(estimate, name) if on_correlated_noise else policy
    if choice == "fraction":
        return estimate.as_fraction(
            intensity, f"correlated noise detected; uncertainties set to |I| x "
                       f"{estimate.fallback_fraction:g} by choice")
    logger.warning("%s%s", f"{name}: " if name else "", estimate.warnings[0])
    return estimate


def clean_sas_arrays(
    Q: np.ndarray,
    I: np.ndarray,
    E: Optional[np.ndarray],
    dQ: Optional[np.ndarray] = None,
    error_fraction: float = 0.05,
    correlated_noise: str = "estimate",
    on_correlated_noise=None,
    name: str = "",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray], dict]:
    """Remove bad points from SAS arrays and supply missing uncertainties.

    Parameters
    ----------
    Q : array-like   Q vector [Å⁻¹]
    I : array-like   Intensity [cm⁻¹]
    E : array-like or None   Uncertainty [cm⁻¹]; None → estimated from the data
        (:func:`pyirena.core.uncertainty_estimate.estimate_uncertainty`)
    dQ : array-like or None  Q resolution; truncated in parallel with Q/I/E
    error_fraction : float   Fraction of I for individual points whose E is
        ≤ 0 or non-finite, and the fallback when E is None and the curve is
        too short to estimate from (or correlated noise and the user chose it)
    correlated_noise, on_correlated_noise, name :
        The correlated-noise decision, see :func:`resolve_correlated_noise`.

    Returns
    -------
    Q_clean, I_clean, E_clean, dQ_clean : cleaned arrays (E always present)
    report : dict with counts removed/synthesized, for logging and provenance;
        ``report['uncertainty']`` is the
        :class:`~pyirena.core.uncertainty_estimate.UncertaintyEstimate` when
        E was None, else None.
    """
    Q = np.asarray(Q, dtype=float)
    I = np.asarray(I, dtype=float)
    E_in = np.asarray(E, dtype=float) if E is not None else None
    dQ_in = np.asarray(dQ, dtype=float) if dQ is not None else None

    n_original = len(Q)

    # ── Boolean mask: points to keep ──────────────────────────────────────
    keep = np.isfinite(Q) & (Q > 0) & np.isfinite(I) & (I > 0)

    n_q_removed = int(np.sum(~np.isfinite(Q) | (Q <= 0)))
    n_i_removed = int(np.sum(np.isfinite(Q) & (Q > 0) & (~np.isfinite(I) | (I <= 0))))

    Q_c = Q[keep]
    I_c = I[keep]
    dQ_c = dQ_in[keep] if dQ_in is not None and len(dQ_in) == len(Q) else None

    # ── Uncertainties ─────────────────────────────────────────────────────
    estimate = None
    if E_in is not None and len(E_in) == len(Q):
        E_c = E_in[keep]
        # Individual bad (≤0 or non-finite) uncertainties: fraction of I.
        bad_e = ~np.isfinite(E_c) | (E_c <= 0)
        n_e_synthesized = int(np.sum(bad_e))
        E_c[bad_e] = I_c[bad_e] * error_fraction
    else:
        # No uncertainties at all: estimate them from the data (1.5.0).
        from pyirena.core.uncertainty_estimate import estimate_uncertainty
        estimate = resolve_correlated_noise(
            estimate_uncertainty(Q_c, I_c, fallback_fraction=error_fraction),
            I_c, correlated_noise, on_correlated_noise, name)
        E_c = np.array(estimate.sigma, dtype=float)
        n_e_synthesized = len(E_c)

    report = {
        'n_original':      n_original,
        'n_kept':          len(Q_c),
        'n_q_removed':     n_q_removed,
        'n_i_removed':     n_i_removed,
        'n_e_synthesized': n_e_synthesized,
        'error_fraction':  error_fraction,
        'uncertainty':     estimate,
    }

    if n_q_removed or n_i_removed or n_e_synthesized:
        logger.info(
            "clean_sas_arrays: %d/%d points kept; removed %d Q≤0, %d I≤0; %s",
            len(Q_c), n_original, n_q_removed, n_i_removed,
            estimate.note() if estimate is not None else
            f"synthesized {n_e_synthesized} uncertainties (×{error_fraction:.4f})",
        )

    return Q_c, I_c, E_c, dQ_c, report


def converted_sibling_path(text_path: Path) -> Path:
    """Return the preferred HDF5 sibling path for a text SAS file.

    ``mydata.dat`` → ``mydata.h5`` (same directory).

    Does NOT check for existence or collisions — use
    ``ensure_nxcansas_sibling`` for the full conversion workflow.
    """
    return text_path.with_suffix('.h5')


def ensure_nxcansas_sibling(
    text_path: Path,
    error_fraction: float = 0.05,
    q_unit: str = '1/A',
    force: bool = False,
    confirm_rebuild=None,
    correlated_noise: str = "estimate",
    on_correlated_noise=None,
) -> Path:
    """Return an up-to-date NXcanSAS HDF5 sibling for a text SAS file.

    Converts, cleans, and caches.  All downstream tools should call this and
    then treat the returned path as a normal NXcanSAS file.

    Parameters
    ----------
    text_path : Path   Path to the source ``.dat`` / ``.txt`` / ``.csv`` file.
    error_fraction : float
        Fraction of I for individual points with an unusable uncertainty, and
        the fallback when uncertainties cannot be estimated (default 0.05).
        A file with no uncertainty column gets them estimated from the data.
    q_unit : str
        Unit of the Q (and dQ) column in the source file — one of
        ``pyirena.io.hdf5.Q_UNIT_TO_ANGSTROM``'s keys (default ``'1/A'``,
        i.e. already in pyIrena's native unit, no conversion).  A non-default
        unit forces reconversion of a previously cached sibling that was
        made with a different unit — see ``_is_valid_sibling``.
    force : bool
        Re-convert even if an up-to-date sibling already exists.
    confirm_rebuild : callable, optional
        Called with a :class:`SiblingRebuild` when an existing converted file
        that holds stored results would be rebuilt (Q unit changed, text file
        newer, or *force*). Return ``"recreate"`` (the old file is kept as
        ``<stem>_…_backup-<time>.h5.bak`` and a new one written), ``"keep"``
        (use the existing file unchanged) or ``"cancel"`` (raise
        :class:`ConversionCancelled`). The GUI passes a dialog; without one —
        batch, API, plotting — the answer is ``"recreate"``, with a warning
        logged. A file with no stored results is rebuilt without asking.
        Nothing is ever deleted (issue #38). A file converted before 1.5.0
        whose uncertainties were all generated as a fraction of I counts as
        out of date (``reason="uncertainty"``).
    correlated_noise : str
        What to do when the estimated uncertainties look correlated between
        neighbouring points (probably too small): ``"estimate"`` (use them,
        with a warning), ``"fraction"`` (I × *error_fraction*), or ``"ask"``
        (call *on_correlated_noise*; without one, as ``"estimate"``). Batch,
        api and plotting pass the Data Selector setting.
    on_correlated_noise : callable, optional
        ``f(estimate, name) -> "estimate" | "fraction"``; the GUI's question.

    Returns
    -------
    Path   Path to the cleaned NXcanSAS HDF5 file.

    Raises
    ------
    RuntimeError   If the text file cannot be read or converted.
    """
    from pyirena.io.hdf5 import readTextFile
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    text_path = Path(text_path)
    if not text_path.exists():
        raise RuntimeError(f"Text file not found: '{text_path}'")

    # ── Determine output path: owned by this source, or a free name ────────
    out_path = _resolve_output_path(text_path)

    # ── Cache check ───────────────────────────────────────────────────────
    if (not force and _is_valid_sibling(out_path, text_path, q_unit)
            and not _has_fraction_generated_errors(out_path)):
        logger.debug("ensure_nxcansas_sibling: reusing cached '%s'", out_path.name)
        _warn_if_error_fraction_changed(out_path, error_fraction)
        return out_path

    # ── An existing converted file is about to be rewritten ──────────────
    rebuild = _pending_rebuild(out_path, text_path, q_unit, force)
    if (rebuild is not None and rebuild.reason == "source_newer"
            and _is_valid_sibling(out_path, text_path, q_unit)):
        rebuild.reason = "uncertainty"      # only the uncertainties are out of date
    keep_backup = False
    if rebuild is not None and rebuild.stored_results:
        decision = confirm_rebuild(rebuild) if confirm_rebuild is not None else "recreate"
        if decision == "keep":
            logger.warning("Keeping '%s' as it is: %s", out_path.name, rebuild.describe())
            return out_path
        if decision != "recreate":
            raise ConversionCancelled(rebuild.describe())
        keep_backup = True   # the old file is moved aside only once the new one is complete

    # ── Read raw text ─────────────────────────────────────────────────────
    raw = readTextFile(str(text_path.parent), text_path.name,
                       error_fraction=error_fraction, q_unit=q_unit,
                       estimate_missing=False)
    if raw is None:
        raise RuntimeError(f"Could not read text file: '{text_path}'")

    Q_raw = np.asarray(raw['Q'],         dtype=float)
    I_raw = np.asarray(raw['Intensity'], dtype=float)
    # A file without an error column is handed on as "absent", so the
    # cleaner estimates the uncertainties from the cleaned points and records
    # how (readTextFile was told not to estimate them itself).
    E_raw = None if raw.get('error_generated') else raw.get('Error')
    dQ_raw = raw.get('dQ')

    # ── Clean ─────────────────────────────────────────────────────────────
    Q, I, E, dQ, report = clean_sas_arrays(
        Q_raw, I_raw, E_raw, dQ_raw, error_fraction=error_fraction,
        correlated_noise=correlated_noise, on_correlated_noise=on_correlated_noise,
        name=text_path.name,
    )
    estimate = report.get('uncertainty')
    if estimate is not None:
        error_attrs = estimate.attrs()
        uncertainty_line = estimate.note()
        uncertainty_source = estimate.source
    else:
        n_rep = report['n_e_synthesized']
        uncertainty_line = (f"Uncertainties from the third column of {text_path.name}"
                            + (f"; {n_rep} unusable value(s) set to I*{error_fraction:.4f}"
                               if n_rep else ""))
        error_attrs = {"uncertainty_source": "file", "uncertainty_note": uncertainty_line}
        uncertainty_source = "file"

    if len(Q) == 0:
        raise RuntimeError(
            f"No valid data points remain after cleaning '{text_path.name}'. "
            f"Check that the file contains positive Q and positive I values."
        )

    # ── Build provenance metadata ──────────────────────────────────────────
    cleaning_lines = [
        f"Converted from: {text_path.name}",
        f"Q unit assumed: {q_unit}" + (
            "" if q_unit == '1/A' else " (converted to 1/Å)"
        ),
        f"Original points: {report['n_original']}",
        f"Kept: {report['n_kept']}",
        f"Removed (Q<=0 or non-finite Q): {report['n_q_removed']}",
        f"Removed (I<=0 or non-finite I): {report['n_i_removed']}",
        uncertainty_line,
    ]
    # How the text was read (finding 43 of the 2026 review): skipped lines,
    # reordering and repeated Q are recorded, never done silently.
    if raw.get('layout'):
        cleaning_lines.append(f"Columns: {raw['layout']}-separated")
    if raw.get('n_header_lines'):
        cleaning_lines.append(f"Header lines skipped: {raw['n_header_lines']}")
    if raw.get('n_trailer_lines'):
        cleaning_lines.append(f"Trailing text lines skipped: {raw['n_trailer_lines']}")
    if raw.get('was_sorted'):
        cleaning_lines.append("Rows sorted to increasing Q")
    if raw.get('n_duplicate_q'):
        cleaning_lines.append(
            f"Rows repeating a Q value: {raw['n_duplicate_q']} (kept; fits merge them)")
    metadata = {
        'source.converted_from':    text_path.name,
        'source.conversion_notes':  '; '.join(cleaning_lines),
        'source.error_fraction':    str(error_fraction),
        'source.q_unit_assumed':    q_unit,
    }

    # ── Write HDF5 ────────────────────────────────────────────────────────
    # Into a temporary file first: the existing file (ours, possibly holding
    # stored results) is replaced only once the new one is complete.
    from pyirena.io.h5open import open_h5
    tmp_path = out_path.with_name(f".{out_path.name}.converting.tmp")
    try:
        create_nxcansas_file(
            filepath=tmp_path,
            q=Q,
            intensity=I,
            error=E,
            dq=dQ,
            sample_name=text_path.stem,
            metadata=metadata,
            error_attrs=error_attrs,
        )
        # Provenance markers: the ownership check identifies our files by
        # the source name, and a later q_unit change invalidates the cache.
        with open_h5(tmp_path, 'a') as f:
            f.attrs['file_name'] = out_path.name
            f.attrs[_PROVENANCE_ATTR] = text_path.name
            f.attrs[_Q_UNIT_ATTR] = q_unit
            f.attrs[_ERROR_FRACTION_ATTR] = float(error_fraction)
            f.attrs[_N_SYNTHESIZED_ATTR] = int(report['n_e_synthesized'])
            f.attrs[_UNCERTAINTY_SOURCE_ATTR] = uncertainty_source

        # The name may have been taken by someone else meanwhile; never
        # replace a file this source does not own.
        if out_path.exists() and not _is_owned_by(out_path, text_path):
            raise RuntimeError(
                f"'{out_path.name}' appeared during conversion of "
                f"'{text_path.name}' and is not a pyIrena conversion of it; "
                "it was left unchanged. Convert again.")
        if keep_backup and out_path.exists():
            backup = _backup_sibling(out_path, rebuild.old_q_unit)
            logger.warning("%s The old file was kept as '%s'.",
                           rebuild.describe(), backup.name)
        os.replace(tmp_path, out_path)
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                logger.debug("Could not remove %s", tmp_path, exc_info=True)

    logger.info("ensure_nxcansas_sibling: wrote '%s' (%d pts)", out_path.name, len(Q))
    return out_path


# ── Internal helpers ──────────────────────────────────────────────────────────

def _converted_from(path: Path) -> Optional[str]:
    """The source name recorded in *path*'s provenance marker, or None.

    None means the file is missing, unreadable, or not a pyIrena conversion.
    """
    if not path.exists():
        return None
    try:
        from pyirena.io.h5open import open_h5
        with open_h5(path, 'r') as f:
            if _PROVENANCE_ATTR not in f.attrs:
                return None
            marker = f.attrs[_PROVENANCE_ATTR]
    except Exception:
        logger.debug("Could not inspect %s; treating as foreign file", path,
                     exc_info=True)
        return None
    if isinstance(marker, bytes):
        marker = marker.decode('utf-8', errors='replace')
    return str(marker)


def _is_owned_by(path: Path, source: Path) -> bool:
    """True if *path* is a pyIrena conversion of *source* (same directory).

    The marker holds the source file name. The comparison ignores case, since
    names differing only in case are the same file on macOS and Windows.
    """
    marker = _converted_from(path)
    return marker is not None and marker.casefold() == source.name.casefold()


def _is_valid_sibling(sibling: Path, source: Path, q_unit: str = '1/A') -> bool:
    """True if sibling is a conversion of *source*, is newer than it, and was
    converted with the same ``q_unit`` requested now (older siblings without
    a recorded unit are treated as ``'1/A'``, matching pre-feature behavior).
    """
    if not _is_owned_by(sibling, source):
        return False
    try:
        from pyirena.io.h5open import open_h5
        with open_h5(sibling, 'r') as f:
            unit = f.attrs.get(_Q_UNIT_ATTR, '1/A')
            if isinstance(unit, bytes):
                unit = unit.decode('utf-8', errors='replace')
            if str(unit) != q_unit:
                return False
        src_mtime = source.stat().st_mtime
        sib_mtime = sibling.stat().st_mtime
        return sib_mtime >= src_mtime
    except Exception:
        return False


def _stored_results(sibling: Path) -> list:
    """Names of the ``entry/*_results`` groups a converted file holds."""
    try:
        from pyirena.io.h5open import open_h5
        with open_h5(sibling, 'r') as f:
            entry = f.get('entry')
            if entry is None:
                return []
            return sorted(k for k in entry.keys() if k.endswith('_results'))
    except Exception:
        logger.debug("Could not list stored results in %s", sibling, exc_info=True)
        return []


def _pending_rebuild(sibling: Path, source: Path, q_unit: str, force: bool):
    """A :class:`SiblingRebuild` when *sibling* is ours and would be rewritten."""
    if not _is_owned_by(sibling, source):
        return None                             # not ours: never overwritten
    try:
        from pyirena.io.h5open import open_h5
        with open_h5(sibling, 'r') as f:
            old_unit = f.attrs.get(_Q_UNIT_ATTR, '1/A')
            if isinstance(old_unit, bytes):
                old_unit = old_unit.decode('utf-8', errors='replace')
    except Exception:
        logger.debug("Could not inspect %s", sibling, exc_info=True)
        return None
    if force:
        reason = "forced"
    elif str(old_unit) != q_unit:
        reason = "q_unit"
    else:
        reason = "source_newer"
    return SiblingRebuild(sibling=sibling, source=source, reason=reason,
                          old_q_unit=str(old_unit), new_q_unit=q_unit,
                          stored_results=_stored_results(sibling))


def _backup_sibling(sibling: Path, old_q_unit: str) -> Path:
    """Rename *sibling* out of the way; ``.h5.bak`` keeps it out of file lists."""
    from datetime import datetime
    unit = str(old_q_unit).replace('/', '-')
    stamp = datetime.now().strftime('%Y%m%d-%H%M%S')
    backup = sibling.with_name(f"{sibling.stem}_{unit}_backup-{stamp}{sibling.suffix}.bak")
    n = 1
    while backup.exists():
        backup = sibling.with_name(
            f"{sibling.stem}_{unit}_backup-{stamp}-{n}{sibling.suffix}.bak")
        n += 1
    sibling.rename(backup)
    return backup


def _has_fraction_generated_errors(sibling: Path) -> bool:
    """True for a pre-1.5.0 conversion whose whole σ column was I × fraction.

    Such a file is out of date: two-column text now gets uncertainties
    estimated from the data. Files with a recorded uncertainty source, and
    files whose text had an uncertainty column (only individual points
    repaired), are not.
    """
    try:
        from pyirena.io.h5open import open_h5
        with open_h5(sibling, 'r') as f:
            if _UNCERTAINTY_SOURCE_ATTR in f.attrs:
                return False
            n_synth = int(f.attrs.get(_N_SYNTHESIZED_ATTR, 0))
            if n_synth == 0:
                return False
            n_points = 0

            def _visit(name, obj):
                nonlocal n_points
                if name.endswith('sasdata/Q') and hasattr(obj, 'shape') and not n_points:
                    n_points = int(obj.shape[0]) if obj.shape else 0
            f.visititems(_visit)
    except Exception:
        return False
    return n_points > 0 and n_synth >= n_points


def _warn_if_error_fraction_changed(sibling: Path, error_fraction: float) -> None:
    """Log when a cached sibling's generated uncertainties used another fraction.

    The sibling is deliberately *not* rebuilt: results are stored into it
    ("Store in File"), and a rebuild rewrites the file. The user is told
    instead, and can delete the ``.h5`` to regenerate it.
    """
    try:
        from pyirena.io.h5open import open_h5
        with open_h5(sibling, 'r') as f:
            used = f.attrs.get(_ERROR_FRACTION_ATTR)
            n_synth = int(f.attrs.get(_N_SYNTHESIZED_ATTR, 0))
            source = f.attrs.get(_UNCERTAINTY_SOURCE_ATTR, "")
    except Exception:
        return
    if isinstance(source, bytes):
        source = source.decode('utf-8', errors='replace')
    if used is None or n_synth == 0 or source == "estimated":
        return
    if abs(float(used) - float(error_fraction)) > 1e-12:
        logger.warning(
            "'%s' was converted with generated uncertainties E = I x %.4g for %d "
            "point(s); the current setting is %.4g. The cached file is kept "
            "(it may hold stored results) - delete it to regenerate.",
            sibling.name, float(used), n_synth, float(error_fraction))


#: Upper bound on numbered fallback names; past it the conversion refuses.
_MAX_FALLBACK_NAMES = 100


def _candidate_paths(text_path: Path):
    """Names a conversion of *text_path* may take, in order of preference.

    Yields ``(path, numbered)``; numbered names are taken in sequence.
    """
    stem = text_path.stem
    ext = text_path.suffix.lstrip('.') or 'txt'
    yield text_path.with_name(stem + '.h5'), False
    yield text_path.with_name(stem + '_NX.h5'), False
    yield text_path.with_name(f"{stem}_{ext}_NX.h5"), False
    for n in range(2, _MAX_FALLBACK_NAMES):
        yield text_path.with_name(f"{stem}_{ext}_NX_{n}.h5"), True


def _resolve_output_path(text_path: Path) -> Path:
    """Return the HDF5 path for converting *text_path*.

    An existing file owned by *text_path* (its provenance marker names this
    source) is returned first, wherever it sits in the candidate list, so a
    file holding stored results keeps being used. Otherwise the first name
    that does not exist is returned. A file owned by another source or not
    made by pyIrena is never chosen.

    Raises:
        RuntimeError: every candidate name is taken by another file.
    """
    first_free = None
    for path, numbered in _candidate_paths(text_path):
        if not path.exists():
            if first_free is None:
                first_free = path
            if numbered:        # numbered names are taken in sequence: a gap ends them
                break
            continue
        if _is_owned_by(path, text_path):
            return path
    if first_free is None:
        raise RuntimeError(
            f"Cannot convert '{text_path.name}': all {_MAX_FALLBACK_NAMES} candidate "
            "HDF5 names next to it are taken by other files.")
    preferred = text_path.with_name(text_path.stem + '.h5')
    if first_free != preferred:
        owner = _converted_from(preferred)
        why = (f"is the conversion of '{owner}'" if owner is not None
               else "was not created by pyIrena")
        logger.info(
            "[pyirena] Note: '%s' already exists and %s. Using '%s' for the "
            "converted copy of '%s'.", preferred.name, why, first_free.name,
            text_path.name)
    return first_free
