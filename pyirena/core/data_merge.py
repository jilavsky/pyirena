"""
data_merge.py — Core engine for merging two SAS datasets.

No GUI dependencies. Handles optimization (scale, Q-shift, background) in the
overlap region using log-log interpolation, then concatenates the two datasets.
"""
from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

from pyirena.core.data_manipulation import _conforming_dq
from pyirena.core.interpolation import interp_loglog

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class MergeConfig:
    """All optimization configuration for a single merge operation.

    Parameters
    ----------
    q_overlap_min, q_overlap_max : float
        Linear Q bounds (Å⁻¹) of the overlap/optimization region.
        Set by the user via cursors.
    fit_scale : bool
        Whether to optimize a multiplicative scale factor.
    scale_dataset : int
        1 = scale DS1, 2 = scale DS2.  DS1 is assumed absolute-scale, so
        default is 2 (scale DS2 to match DS1).
    fixed_scale_value : float
        Scale factor applied when *fit_scale* is False.  Set by the user;
        allows manual scaling without optimization.  Default 1.0 (no scaling).
    fit_qshift : bool
        Whether to optimize an additive Q shift.
    fixed_qshift_value : float
        Q shift (Å⁻¹) applied when *fit_qshift* is False.  Allows the user to
        apply a known Q offset without running optimization.  Default 0.0.
    qshift_dataset : int
        0 = no shift, 1 = shift DS1, 2 = shift DS2.
    fit_background : bool
        Whether to optimize a constant background subtracted from DS1.
        Default True (matches the historical behavior, where background was
        always fit unconditionally). Some instruments/data do not carry a
        background assumption; set False to skip it.
    fixed_background_value : float
        Background applied when *fit_background* is False.  Default 0.0 (no
        background subtracted).  At least one of *fit_scale* / *fit_background*
        must be True — optimize() has nothing to fit against otherwise.
    method : str
        Key into DataMerge.METHODS.  Currently only 'interpolation'.
    split_at_left_cursor : bool
        If True, final merged array takes DS1 only for Q < q_overlap_min and
        DS2 for Q >= q_overlap_min (hard split at left cursor, no overlap in output).
        If False (default), DS1 is trimmed at the right cursor and DS2 at the left
        cursor; the overlap region [q_overlap_min, q_overlap_max] contains
        interleaved points from both datasets.
    """
    q_overlap_min: float
    q_overlap_max: float
    fit_scale: bool = True
    scale_dataset: int = 2
    fixed_scale_value: float = 1.0
    fit_qshift: bool = False
    fixed_qshift_value: float = 0.0
    qshift_dataset: int = 0
    fit_background: bool = True
    fixed_background_value: float = 0.0
    method: str = 'interpolation'
    split_at_left_cursor: bool = False
    # Slit-smearing provenance of the two inputs (1/Å; 0 = pinhole).  The
    # optimization itself is smearing-blind: the slit length sits at or below
    # the SAXS Qmin, so its effect in the overlap region is negligible.  These
    # fields only drive the provenance of the merged output.
    slit_length_ds1: float = 0.0
    slit_length_ds2: float = 0.0

    def to_dict(self) -> dict:
        """The settings a merge JSON config stores (:data:`MERGE_SETTING_KEYS`).

        The slit lengths are left out: they are each file's own provenance,
        read from its dQl, and would be wrong for the next pair in a batch.
        """
        return {k: getattr(self, k) for k in MERGE_SETTING_KEYS}

    @classmethod
    def from_dict(cls, cfg: dict, **overrides) -> "MergeConfig":
        """A config from a saved settings dict, with a default for every field.

        One reader for the GUI's *Load params*, batch and the API, so a setup
        saved by the GUI replays exactly in batch (until 1.5.0 the export left
        out the fixed scale / Q shift / background and the method, and batch
        used 1.0 / 0 / 0). *overrides* (the overlap bounds, the pair's slit
        lengths) win over *cfg*.
        """
        cfg = dict(cfg or {})
        cfg.update({k: v for k, v in overrides.items() if v is not None})
        d = cls(q_overlap_min=0.0, q_overlap_max=0.0)
        kw = {}
        for name, conv in _MERGE_FIELD_TYPES.items():
            value = cfg.get(name)
            kw[name] = conv(value) if value is not None else getattr(d, name)
        return cls(**kw)


#: Keys of a saved merge settings dict (MergeConfig.to_dict / from_dict).
MERGE_SETTING_KEYS = (
    "q_overlap_min", "q_overlap_max",
    "fit_scale", "scale_dataset", "fixed_scale_value",
    "fit_qshift", "fixed_qshift_value", "qshift_dataset",
    "fit_background", "fixed_background_value",
    "method", "split_at_left_cursor",
)

_MERGE_FIELD_TYPES = {
    "q_overlap_min": float, "q_overlap_max": float,
    "fit_scale": bool, "scale_dataset": int, "fixed_scale_value": float,
    "fit_qshift": bool, "fixed_qshift_value": float, "qshift_dataset": int,
    "fit_background": bool, "fixed_background_value": float,
    "method": str, "split_at_left_cursor": bool,
    "slit_length_ds1": float, "slit_length_ds2": float,
}


def auto_overlap_range(q1, q2, q_min=None, q_max=None):
    """Overlap bounds for a merge: 10–90 % of the Q intersection.

    Each missing bound is filled on its own (a given bound is kept). Returns
    ``(q_min, q_max)``, or None when the two Q ranges do not overlap.
    """
    q1 = np.asarray(q1, dtype=float)
    q2 = np.asarray(q2, dtype=float)
    q1 = q1[np.isfinite(q1)]
    q2 = q2[np.isfinite(q2)]
    lo = max(float(q1.min()), float(q2.min()))
    hi = min(float(q1.max()), float(q2.max()))
    if hi <= lo:
        return None
    span = hi - lo
    q_min = lo + 0.1 * span if q_min is None else float(q_min)
    q_max = hi - 0.1 * span if q_max is None else float(q_max)
    return q_min, q_max


@dataclass
class MergeResult:
    """Output of DataMerge.optimize().

    Parameters
    ----------
    scale : float
        Optimal scale factor applied to the selected dataset (1.0 if fit_scale
        is False).
    q_shift : float
        Optimal additive Q shift in Å⁻¹ (0.0 if fit_qshift is False).
    background : float
        Optimal constant background subtracted from DS1 before comparison
        (fixed_background_value if fit_background is False).
    success : bool
        Whether the optimizer converged.
    chi_squared : float
        Sum of squared weighted residuals at the optimum.
    n_overlap_points : int
        Number of DS2 overlap-region points used in the objective.
    message : str
        Optimizer status message.
    """
    scale: float = 1.0
    q_shift: float = 0.0
    background: float = 0.0
    success: bool = False
    chi_squared: float = float('nan')
    n_overlap_points: int = 0
    message: str = ''
    # Slit-smearing provenance of the merged curve (set by merge()).
    slit_length_merged: float = 0.0
    is_slit_smeared_merged: bool = False
    slit_warning: str = ''


# ---------------------------------------------------------------------------
# Main engine
# ---------------------------------------------------------------------------

#: Half-width (as a factor) of the scale search window around the
#: median-ratio estimate: the scale may lie within 1e-3…1e3 × that ratio.
_SCALE_WINDOW = 1.0e3

_PARAM_NAMES = ("background", "scale", "Q shift")


def _params_on_bounds(values, bounds, fitted, rtol: float = 1e-6) -> list:
    """Names of fitted parameters that ended on (or within *rtol* of) a bound.

    A solution resting on a search bound was set by the bound, not by the
    data; the merge must report that instead of success.
    """
    hit = []
    for name, v, (lo, hi), free in zip(_PARAM_NAMES, values, bounds, fitted):
        if not free:
            continue
        span = max(abs(hi - lo), 1e-300)
        tol = rtol * max(abs(lo), abs(hi), span)
        if v <= lo + tol or v >= hi - tol:
            hit.append(name)
    return hit


def _bound_message(on_bound: list) -> str:
    if not on_bound:
        return ""
    return ("Merge failed: " + ", ".join(on_bound) + " reached its search bound — "
            "the value is set by the bound, not the data. Check the overlap "
            "range and whether the two datasets really overlap.")


#: Filename tokens that name the instrument or reduction step rather than the
#: sample; left out of the pairing key so ``sampleA_usaxs_007`` pairs with
#: ``sampleA_saxs_007`` (compared case-insensitively).
INSTRUMENT_TOKENS = frozenset({'usaxs', 'saxs', 'waxs', 'swaxs', 'maxs', 'smr', 'dsm'})


def pairing_key(stem: str) -> Tuple[str, Optional[int]]:
    """Pairing key of a file stem: ``(name without order number, order number)``.

    See :meth:`DataMerge.match_files` for the rule. The order number is the
    last ``_``/``-``-separated token made only of digits, as an ``int``;
    ``None`` when there is none. Instrument tokens (:data:`INSTRUMENT_TOKENS`)
    are dropped from the name part.
    """
    tokens = [t for t in re.split(r'[_\-]', stem) if t != '']
    number = None
    for i in range(len(tokens) - 1, -1, -1):
        if tokens[i].isdigit():
            number = int(tokens[i])
            tokens = tokens[:i] + tokens[i + 1:]
            break
    name = [t for t in tokens if t.lower() not in INSTRUMENT_TOKENS]
    return '_'.join(name), number


class DataMerge:
    """Core merge engine — no GUI dependencies."""

    #: Registry of available merge methods.  Values are human-readable labels.
    METHODS: dict[str, str] = {
        'interpolation': 'Log-log linear interpolation',
    }

    # ------------------------------------------------------------------ #
    #  Slit-smearing provenance                                           #
    # ------------------------------------------------------------------ #

    @staticmethod
    def merged_slit_length(sl1: float, sl2: float) -> Tuple[float, bool, str]:
        """Decide the merged curve's slit length from the two input lengths.

        Physics (USAXS/Matilda): the low-Q dataset is typically slit smeared
        and the high-Q (SAXS) dataset pinhole.  The slit length sits at or
        below the SAXS Qmin, so its effect in the overlap is negligible — the
        merged curve is treated as slit smeared with the (single) nonzero slit
        length.  If both inputs are smeared with *different* nonzero lengths,
        that is ambiguous: keep the larger and warn.

        Returns ``(slit_length_merged, is_slit_smeared_merged, warning)``.
        """
        sl1 = float(sl1 or 0.0)
        sl2 = float(sl2 or 0.0)
        both = sl1 > 0 and sl2 > 0
        warning = ''
        if both and abs(sl1 - sl2) > 1e-6 * max(sl1, sl2):
            merged = max(sl1, sl2)
            warning = (
                f"Both datasets are slit smeared with different slit lengths "
                f"({sl1:.4g} vs {sl2:.4g} 1/Å); merged output uses the larger "
                f"({merged:.4g}). Verify this is intended.")
        else:
            merged = sl1 if sl1 > 0 else sl2
        return merged, merged > 0, warning

    # ------------------------------------------------------------------ #
    #  Public API                                                          #
    # ------------------------------------------------------------------ #

    def optimize(
        self,
        q1: np.ndarray, I1: np.ndarray, dI1: np.ndarray,
        q2: np.ndarray, I2: np.ndarray, dI2: np.ndarray,
        config: MergeConfig,
    ) -> MergeResult:
        """Find optimal scale, Q-shift, and background in the overlap region.

        All arrays must be in physical (linear) units.  Negative or zero
        values in the overlap region are masked out automatically.

        Parameters
        ----------
        q1, I1, dI1 : arrays
            Dataset 1 (lower-Q, assumed absolute scale).
        q2, I2, dI2 : arrays
            Dataset 2 (higher-Q, to be brought onto DS1 scale).
        config : MergeConfig
            Optimization settings.

        Returns
        -------
        MergeResult
            Populated with the optimizer output.
        """
        if not config.fit_scale and not config.fit_background:
            return MergeResult(success=False, message=(
                "Nothing to optimise: enable fit_scale and/or fit_background "
                "(Q-shift alone has no target to fit against)."
            ))

        # --- initial guess for scale ---
        mask1_init = (
            (q1 >= config.q_overlap_min) & (q1 <= config.q_overlap_max)
            & (I1 > 0) & np.isfinite(I1)
        )
        mask2_init = (
            (q2 >= config.q_overlap_min) & (q2 <= config.q_overlap_max)
            & (I2 > 0) & np.isfinite(I2)
        )
        if mask1_init.sum() < 2 or mask2_init.sum() < 1:
            return MergeResult(
                success=False,
                message=(
                    f"Insufficient overlap-region data: {mask1_init.sum()} DS1 points, "
                    f"{mask2_init.sum()} DS2 points in [{config.q_overlap_min:.4g}, "
                    f"{config.q_overlap_max:.4g}]"
                ),
            )

        # --- initial guess for scale and background ---
        med1 = float(np.median(I1[mask1_init]))
        med2 = float(np.median(I2[mask2_init]))

        # Scale initial guess: simple median ratio.
        # The log-log-interpolation regression used previously was UNRELIABLE
        # when a Q-shift exists: interpolating DS1 at DS2's Q positions without
        # shift correction misaligns diffraction peaks, causing the regression to
        # return the wrong slope (matching the degenerate BG≈I1, scale≈0 solution).
        # The median ratio is not sensitive to peak positions and always gives a
        # reasonable starting point.
        #
        # The scale bounds are centred on that ratio — three decades either
        # side — rather than fixed at 0.001–1000: detector counts against
        # absolute intensity routinely need a factor outside that window, and
        # the old bounds clipped it and still reported success.
        ratio = 1.0
        if config.scale_dataset == 2 and med2 > 0:
            ratio = med1 / med2
        elif config.scale_dataset == 1 and med1 > 0:
            ratio = med2 / med1
        if not (np.isfinite(ratio) and ratio > 0):
            ratio = 1.0
        bounds_scale = (ratio * _SCALE_WINDOW ** -1, ratio * _SCALE_WINDOW)
        scale_init = ratio if config.fit_scale else config.fixed_scale_value

        # Background starts at 0 when fitted — the BG regularisation in
        # _objective_wrapper keeps it small and avoids the scale–BG valley.
        # When not fitted, start (and stay, in the Nelder-Mead path) at the
        # fixed value.
        bg_init = 0.0 if config.fit_background else config.fixed_background_value

        # --- build free-parameter vector and bounds ---
        # Always 3 slots: [background, scale, q_shift]
        # Unused slots are fixed at their initial values via a closure.
        p0 = [bg_init, scale_init, 0.0 if config.fit_qshift else config.fixed_qshift_value]

        # Background bound: allow up to the full max of DS1 in overlap.
        # Using 50% of max (the old value) prevents finding backgrounds that
        # exceed half the DS1 signal — a common situation (e.g. instrument
        # background ≈ 80% of DS1 in the tail).
        max_bg = float(np.max(I1[mask1_init]))

        # For scale_dataset=2, use the analytical WLS path which is far more
        # reliable than Nelder-Mead when DS2 has few overlap points (e.g. 8-10):
        # DS2 is interpolated onto DS1's dense Q grid (50+ points), giving a
        # well-conditioned least-squares system and no need for BG regularisation.
        if config.scale_dataset == 2:
            return self._optimize_analytical_scale_ds2(
                q1, I1, dI1, q2, I2, dI2, config,
                scale_init=scale_init, max_bg=max_bg,
                n_pts_init=int(mask2_init.sum()),
                bounds_scale=bounds_scale,
            )

        bounds = [
            (-max_bg, max_bg),  # background
            bounds_scale,       # scale
            (-0.1, 0.1),        # q_shift
        ]

        # Freeze slots that are not fitted
        fixed_bg = not config.fit_background
        fixed_scale = not config.fit_scale
        fixed_qshift = not config.fit_qshift

        def _objective_wrapper(free_params: np.ndarray) -> float:
            params = [p0[0], p0[1], p0[2]]
            idx = 0
            if not fixed_bg:
                params[0] = free_params[idx]; idx += 1
            if not fixed_scale:
                params[1] = free_params[idx]; idx += 1
            if not fixed_qshift:
                params[2] = free_params[idx]; idx += 1
            # Hard-clip to bounds — Nelder-Mead does not enforce bounds reliably;
            # returning 1e30 for out-of-range values acts as a hard wall.
            if params[0] < bounds[0][0] or params[0] > bounds[0][1]:
                return 1e30
            if params[1] < bounds[1][0] or params[1] > bounds[1][1]:
                return 1e30
            if params[2] < bounds[2][0] or params[2] > bounds[2][1]:
                return 1e30
            chi2 = self._objective(params, q1, I1, dI1, q2, I2, dI2, config)
            # BG regularisation to break the scale–BG valley degeneracy.
            #
            # For scale_dataset=2 the chi-squared is exactly zero along the
            # line (BG = I1_interp − I2*scale), so BOTH (BG≈0, scale≈1) and
            # (BG≈I1, scale≈0) are valid chi-squared minima.  Nelder-Mead finds
            # whichever it hits first, often the wrong one.
            #
            # Adding (BG / med1)² costs ~0 at BG=0 and ~1 chi²-unit at BG=I1_median.
            # This breaks the tie in favour of smaller background without
            # preventing the optimizer from finding genuinely large backgrounds
            # (where the data chi² improvement >> 1 chi²-unit).
            if med1 > 0:
                chi2 += (params[0] / med1) ** 2
            return chi2

        # Build initial guess and bounds for the free subset
        free_p0 = []
        free_bounds = []
        if not fixed_bg:
            free_p0.append(p0[0]); free_bounds.append(bounds[0])
        if not fixed_scale:
            free_p0.append(p0[1]); free_bounds.append(bounds[1])
        if not fixed_qshift:
            free_p0.append(p0[2]); free_bounds.append(bounds[2])

        # free_p0 is never empty: the guard at the top refuses a call with
        # neither scale nor background free.

        opt = minimize(
            _objective_wrapper,
            x0=np.array(free_p0),
            method='Nelder-Mead',
            bounds=free_bounds,
            options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 5000},
        )

        # Reconstruct full params vector from result
        params_final = [p0[0], p0[1], p0[2]]
        idx = 0
        if not fixed_bg:
            params_final[0] = opt.x[idx]; idx += 1
        if not fixed_scale:
            params_final[1] = opt.x[idx]; idx += 1
        if not fixed_qshift:
            params_final[2] = opt.x[idx]; idx += 1

        # Count overlap points in optimised coordinates
        q1_adj, I1_adj, q2_adj, I2_adj = self._apply_params(
            q1, I1, q2, I2,
            background=params_final[0],
            scale=params_final[1],
            q_shift=params_final[2],
            config=config,
        )
        mask2_final = (
            (q2_adj >= config.q_overlap_min) & (q2_adj <= config.q_overlap_max)
            & (I2_adj > 0) & np.isfinite(I2_adj)
        )

        on_bound = _params_on_bounds(
            params_final, bounds, (not fixed_bg, not fixed_scale, not fixed_qshift))
        return MergeResult(
            scale=params_final[1],
            q_shift=params_final[2],
            background=params_final[0],
            success=bool(opt.success or opt.fun < 1e10) and not on_bound,
            chi_squared=float(opt.fun),
            n_overlap_points=int(mask2_final.sum()),
            message=_bound_message(on_bound) or opt.message,
        )

    def merge(
        self,
        q1: np.ndarray, I1: np.ndarray, dI1: np.ndarray,
        dQ1: Optional[np.ndarray],
        q2: np.ndarray, I2: np.ndarray, dI2: np.ndarray,
        dQ2: Optional[np.ndarray],
        result: MergeResult,
        config: MergeConfig,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]:
        """Apply optimised parameters and produce merged (sorted) arrays.

        Returns
        -------
        (q_merged, I_merged, dI_merged, dQ_merged)
            dQ_merged is None if both dQ1 and dQ2 are None.
            All arrays are sorted ascending by Q.
        """
        # Stamp the merged curve's slit-smearing provenance onto the result so
        # callers (GUI/batch/I-O) can write dQl and warn on mismatch.
        sl_merged, is_smeared, sl_warn = self.merged_slit_length(
            config.slit_length_ds1, config.slit_length_ds2)
        result.slit_length_merged = sl_merged
        result.is_slit_smeared_merged = is_smeared
        result.slit_warning = sl_warn

        q1_adj, I1_adj, q2_adj, I2_adj = self._apply_params(
            q1, I1, q2, I2,
            background=result.background,
            scale=result.scale,
            q_shift=result.q_shift,
            config=config,
        )

        # Propagate dI for the scaled dataset (scale always applied, whether
        # fitted or user-specified via fixed_scale_value)
        dI1_adj = dI1.copy()
        dI2_adj = dI2.copy()
        if config.scale_dataset == 1:
            dI1_adj = dI1 * result.scale
        else:
            dI2_adj = dI2 * result.scale

        if config.split_at_left_cursor:
            # Hard split at left cursor: DS1 only below, DS2 from left cursor onward
            mask1 = q1_adj < config.q_overlap_min
            mask2 = q2_adj >= config.q_overlap_min
        else:
            # DS1 trimmed at right cursor, DS2 trimmed at left cursor.
            # The overlap region [left, right] is covered by both (interleaved).
            mask1 = q1_adj <= config.q_overlap_max
            mask2 = q2_adj >= config.q_overlap_min

        q_out = np.concatenate([q1_adj[mask1], q2_adj[mask2]])
        I_out = np.concatenate([I1_adj[mask1], I2_adj[mask2]])
        dI_out = np.concatenate([dI1_adj[mask1], dI2_adj[mask2]])

        # A slit-smeared source can hand us a scalar where a per-point
        # resolution is expected; indexing that raises. See
        # pyirena.core.data_manipulation._conforming_dq.
        dQ1 = _conforming_dq(dQ1, q1)
        dQ2 = _conforming_dq(dQ2, q2)
        if dQ1 is not None or dQ2 is not None:
            dQ1_eff = dQ1 if dQ1 is not None else np.zeros(len(q1))
            dQ2_eff = dQ2 if dQ2 is not None else np.zeros(len(q2))
            dQ_out = np.concatenate([dQ1_eff[mask1], dQ2_eff[mask2]])
        else:
            dQ_out = None

        order = np.argsort(q_out)
        if dQ_out is not None:
            return q_out[order], I_out[order], dI_out[order], dQ_out[order]
        return q_out[order], I_out[order], dI_out[order], None

    def match_files(
        self,
        filenames1: List[str],
        filenames2: List[str],
        strip1: str = "",
        strip2: str = "",
    ) -> List[Tuple[str, str]]:
        """Match files by (stem without its order number, order number as an integer).

        The key rule: the stem (after *strip*) is split at ``_`` and ``-``;
        the **order number** is the last token made only of digits, and it is
        compared as an integer, so ``S1_0001`` pairs with ``S1_001``. The rest
        of the stem — every other token, in order — must be identical, so
        ``Al_alloyA_0007`` does not pair with ``Al_alloyB_0007``, except that
        instrument tokens (``usaxs``, ``saxs``, ``waxs``, …, see
        :data:`INSTRUMENT_TOKENS`) are ignored, so ``sampleA_usaxs_007``
        pairs with ``sampleA_saxs_007``. Other instrument codes glued to the
        name are removed with *strip1*/*strip2*. A token
        that mixes letters and digits (``v2``, ``84min``) is part of the name,
        never the order number: ``S1_0001_v2`` has key ``("S1_v2", 1)``. A
        stem without an all-digit token pairs only with the identical stem.
        (Until 2026-12 the key was the text before the first underscore plus
        the last digit run anywhere, compared as text; review finding 34.)

        Files that share the key are considered a pair. Unmatched files are
        skipped. If multiple files in one folder share the same key, a
        warning is logged and the first is used.

        Some facilities glue an instrument code onto the sample name instead
        of keeping the base name identical across sets, e.g.
        ``SmySample_0001.dat`` (SAXS) vs. ``WmySample_0001.dat`` (WAXS). For
        that case, pass a regex in ``strip1``/``strip2`` that removes the
        instrument-specific part before the key is computed — here
        ``strip1="^S"``, ``strip2="^W"`` turns both stems into
        ``mySample_0001`` so they pair.

        Parameters
        ----------
        filenames1, filenames2 : list of str
            Base filenames (not full paths) from each folder.
        strip1, strip2 : str, optional
            Regex applied once (``re.sub(pattern, '', stem, count=1)``) to
            each dataset's filename stem before the prefix/number key is
            extracted. Empty string (default) leaves the stem unchanged. An
            invalid regex is logged and ignored rather than raised.

        Returns
        -------
        list of (name1, name2) tuples sorted by the common key.
        """
        def _extract_key(fname: str, strip_pattern: str):
            stem = Path(fname).stem
            if strip_pattern:
                try:
                    stem = re.sub(strip_pattern, '', stem, count=1)
                except re.error:
                    log.warning("Invalid strip pattern %r; ignoring.", strip_pattern)
            return pairing_key(stem)

        dict1: dict = {}
        for f in filenames1:
            k = _extract_key(f, strip1)
            if k is None:
                continue
            if k in dict1:
                log.warning("Duplicate key %r in folder1: %r and %r. Using first.",
                            k, dict1[k], f)
            else:
                dict1[k] = f

        dict2: dict = {}
        for f in filenames2:
            k = _extract_key(f, strip2)
            if k is None:
                continue
            if k in dict2:
                log.warning("Duplicate key %r in folder2: %r and %r. Using first.",
                            k, dict2[k], f)
            else:
                dict2[k] = f

        common_keys = sorted(set(dict1.keys()) & set(dict2.keys()),
                             key=lambda k: (k[0], -1 if k[1] is None else k[1]))
        return [(dict1[k], dict2[k]) for k in common_keys]

    # ------------------------------------------------------------------ #
    #  Private helpers                                                     #
    # ------------------------------------------------------------------ #

    def _overlap_data_ds1_grid(
        self,
        q1: np.ndarray, I1: np.ndarray, dI1: np.ndarray,
        q2: np.ndarray, I2: np.ndarray,
        config: MergeConfig,
        q_shift: float = 0.0,
    ) -> Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]]:
        """Interpolate DS2 onto DS1's overlap Q grid for analytical WLS.

        Applies any Q shift, clips DS1 overlap points to DS2's actual Q range to
        avoid extrapolation, and interpolates DS2 onto DS1's Q positions.

        Returns
        -------
        (I1_ov, I2_interp, sigma) or None if fewer than 2 usable points.
        sigma is derived from dI1 with a 5 % relative floor.
        """
        # Apply Q shift to the appropriate dataset
        q1_adj = q1 + q_shift if config.qshift_dataset == 1 else q1.copy()
        q2_adj = q2 + q_shift if config.qshift_dataset == 2 else q2.copy()

        # DS1 overlap mask
        mask1 = (
            (q1_adj >= config.q_overlap_min) & (q1_adj <= config.q_overlap_max)
            & (I1 > 0) & np.isfinite(I1) & np.isfinite(q1_adj)
        )
        if mask1.sum() < 2:
            return None

        # DS2: all positive finite points available for interpolation
        mask2_all = (I2 > 0) & np.isfinite(I2) & np.isfinite(q2_adj)
        if mask2_all.sum() < 1:
            return None

        q2_valid = q2_adj[mask2_all]          # sets the range; see the interpolation below
        q2_min = float(q2_valid.min())
        q2_max = float(q2_valid.max())

        # Clip DS1 overlap points to DS2's actual Q range (no extrapolation)
        mask1_clipped = mask1 & (q1_adj >= q2_min) & (q1_adj <= q2_max)
        if mask1_clipped.sum() < 2:
            return None

        q1_ov  = q1_adj[mask1_clipped]
        I1_ov  = I1[mask1_clipped]
        dI1_ov = dI1[mask1_clipped]

        # Interpolate DS2 onto DS1's Q positions (log-log), from every finite
        # DS2 point: a target next to a measured I <= 0 point gets NaN and is
        # skipped, never bridged (core/interpolation.py; decided 26-12-2026).
        fin2 = np.isfinite(I2) & np.isfinite(q2_adj)
        try:
            I2_interp = interp_loglog(q1_ov, q2_adj[fin2], I2[fin2])
        except Exception:
            return None

        # Discard NaN results (targets next to an I <= 0 point of DS2)
        good = np.isfinite(I2_interp) & (I2_interp > 0)
        if good.sum() < 2:
            return None

        I1_ov     = I1_ov[good]
        dI1_ov    = dI1_ov[good]
        I2_interp = I2_interp[good]

        # Sigma from DS1 uncertainty with a 5 % relative floor
        rel_floor = I1_ov * 0.05
        sigma = np.where((dI1_ov > 0) & np.isfinite(dI1_ov), dI1_ov, rel_floor)
        sigma = np.maximum(sigma, rel_floor)
        sigma = np.where(np.isfinite(sigma) & (sigma > 0), sigma, rel_floor)

        return I1_ov, I2_interp, sigma

    @staticmethod
    def _wls_bg_scale2(
        I1_ov: np.ndarray,
        I2_interp: np.ndarray,
        sigma: np.ndarray,
        bounds_bg: Tuple[float, float],
        bounds_scale: Tuple[float, float],
    ) -> Tuple[Optional[float], Optional[float], float]:
        """Weighted least-squares solution for (BG, scale) when scaling DS2.

        Minimises  Σᵢ [(I1_ov_i − BG − I2_interp_i × scale)² / σᵢ²]
        analytically via the 2×2 normal equations (Cramer's rule).

        Returns
        -------
        (bg, scale, chi2)  or  (None, None, 1e30) when the system is
        degenerate (DS2 nearly constant in the overlap: Var_w(I2) ≈ 0).
        """
        w   = 1.0 / sigma ** 2
        Sw  = float(np.sum(w))
        Sx  = float(np.sum(w * I2_interp))
        Sy  = float(np.sum(w * I1_ov))
        Sxx = float(np.sum(w * I2_interp ** 2))
        Sxy = float(np.sum(w * I1_ov * I2_interp))

        D   = Sw * Sxx - Sx ** 2
        ref = Sw * Sxx if Sw * Sxx > 0 else 1.0
        if abs(D) < 1e-10 * ref:   # Var_w(I2) / mean_w(I2²) < 1e-10
            return None, None, 1e30

        bg    = float(np.clip((Sy * Sxx - Sx * Sxy) / D, bounds_bg[0],    bounds_bg[1]))
        scale = float(np.clip((Sw * Sxy - Sx * Sy)  / D, bounds_scale[0], bounds_scale[1]))

        residuals = (I1_ov - bg - I2_interp * scale) / sigma
        chi2 = float(np.sum(residuals ** 2))
        return bg, scale, chi2

    def _optimize_analytical_scale_ds2(
        self,
        q1: np.ndarray, I1: np.ndarray, dI1: np.ndarray,
        q2: np.ndarray, I2: np.ndarray, dI2: np.ndarray,
        config: MergeConfig,
        scale_init: float,
        max_bg: float,
        n_pts_init: int,
        bounds_scale: Tuple[float, float] = (0.001, 1000.0),
    ) -> MergeResult:
        """Analytical WLS optimizer for scale_dataset=2.

        For fit_qshift=False: pure closed-form solution — no iteration at all.
        For fit_qshift=True:  1-D Nelder-Mead over q_shift only; (BG, scale)
            are solved analytically for each trial q_shift.

        This is far more reliable than 3-D Nelder-Mead when DS2 has few
        overlap points (e.g. 8-10) and DS1 has many (50+): DS2 is interpolated
        onto DS1's dense Q grid, giving 50+ chi-squared terms instead of 8-10,
        and the linear sub-problem (BG, scale) is solved exactly with no
        regularisation penalty needed.
        """
        bounds_bg     = (-max_bg, max_bg)
        bounds_qshift = (-0.1, 0.1)
        all_bounds = (bounds_bg, bounds_scale, bounds_qshift)
        fitted = (config.fit_background, config.fit_scale, config.fit_qshift)

        def _solve_at_qshift(q_shift: float) -> Tuple[float, float, float, int]:
            """Return (bg, scale, chi2, n_pts) for the given q_shift."""
            ov = self._overlap_data_ds1_grid(
                q1, I1, dI1, q2, I2, config, q_shift=q_shift
            )
            if ov is None:
                return 0.0, scale_init, 1e30, 0
            I1_ov, I2_interp, sigma = ov
            n = int(len(I1_ov))

            if config.fit_scale and config.fit_background:
                bg, scale, chi2 = self._wls_bg_scale2(
                    I1_ov, I2_interp, sigma, bounds_bg, bounds_scale
                )
                if bg is None:
                    # Degenerate: DS2 nearly constant — fall back to medians
                    scale = float(np.clip(
                        np.median(I1_ov) / np.median(I2_interp),
                        bounds_scale[0], bounds_scale[1],
                    ))
                    w  = 1.0 / sigma ** 2
                    bg = float(np.clip(
                        np.sum(w * (I1_ov - I2_interp * scale)) / np.sum(w),
                        bounds_bg[0], bounds_bg[1],
                    ))
                    residuals = (I1_ov - bg - I2_interp * scale) / sigma
                    chi2 = float(np.sum(residuals ** 2))
            elif config.fit_scale and not config.fit_background:
                # Background fixed — solve for scale only: weighted least
                # squares of (I1_ov - bg) against I2_interp, zero intercept.
                bg = config.fixed_background_value
                w   = 1.0 / sigma ** 2
                Sxx = float(np.sum(w * I2_interp ** 2))
                Sxy = float(np.sum(w * I2_interp * (I1_ov - bg)))
                ref = Sxx if Sxx > 0 else 1.0
                if abs(Sxx) < 1e-10 * ref:
                    # Degenerate: DS2 nearly constant — fall back to the
                    # median-ratio initial guess.
                    scale = scale_init
                else:
                    scale = float(np.clip(Sxy / Sxx, bounds_scale[0], bounds_scale[1]))
                residuals = (I1_ov - bg - I2_interp * scale) / sigma
                chi2 = float(np.sum(residuals ** 2))
            elif not config.fit_scale and config.fit_background:
                # Scale fixed — solve for BG only (1-variable linear)
                scale = config.fixed_scale_value
                w   = 1.0 / sigma ** 2
                Sw  = float(np.sum(w))
                bg  = float(np.clip(
                    np.sum(w * (I1_ov - I2_interp * scale)) / Sw if Sw > 0 else 0.0,
                    bounds_bg[0], bounds_bg[1],
                ))
                residuals = (I1_ov - bg - I2_interp * scale) / sigma
                chi2 = float(np.sum(residuals ** 2))
            else:
                # Both fixed — nothing to solve (optimize() already guards
                # against this combination; kept for defensive completeness).
                bg = config.fixed_background_value
                scale = config.fixed_scale_value
                residuals = (I1_ov - bg - I2_interp * scale) / sigma
                chi2 = float(np.sum(residuals ** 2))

            return bg, scale, chi2, n

        if not config.fit_qshift:
            # --- pure analytical, no Nelder-Mead ---
            q_shift = config.fixed_qshift_value
            bg, scale, chi2, n_pts = _solve_at_qshift(q_shift)
            on_bound = _params_on_bounds([bg, scale, q_shift], all_bounds, fitted)
            return MergeResult(
                scale=scale, q_shift=q_shift, background=bg,
                success=(chi2 < 1e29) and not on_bound,
                chi_squared=chi2,
                n_overlap_points=n_pts if n_pts > 0 else n_pts_init,
                message=(_bound_message(on_bound)
                         or "Analytical WLS (scale_dataset=2, no Q-shift optimisation)."),
            )

        # --- 1-D Nelder-Mead over q_shift; (BG, scale) solved analytically ---
        _best: dict = {
            'q_shift': config.fixed_qshift_value,
            'bg': 0.0, 'scale': scale_init, 'chi2': 1e30, 'n_pts': n_pts_init,
        }

        def _qshift_obj(params: np.ndarray) -> float:
            qs = float(params[0])
            if qs < bounds_qshift[0] or qs > bounds_qshift[1]:
                return 1e30
            bg, scale, chi2, n = _solve_at_qshift(qs)
            if chi2 < _best['chi2']:
                _best.update({'q_shift': qs, 'bg': bg, 'scale': scale,
                              'chi2': chi2, 'n_pts': n})
            return chi2

        opt = minimize(
            _qshift_obj,
            x0=np.array([config.fixed_qshift_value]),
            method='Nelder-Mead',
            options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 2000},
        )

        # Use the globally best solution seen during optimisation
        # (Nelder-Mead may wander at termination)
        if _best['chi2'] < 1e29:
            bg_f    = _best['bg'];    scale_f  = _best['scale']
            qs_f    = _best['q_shift']; chi2_f = _best['chi2']
            n_pts_f = _best['n_pts']
        else:
            qs_f = float(np.clip(opt.x[0], bounds_qshift[0], bounds_qshift[1]))
            bg_f, scale_f, chi2_f, n_pts_f = _solve_at_qshift(qs_f)

        on_bound = _params_on_bounds([bg_f, scale_f, qs_f], all_bounds, fitted)
        return MergeResult(
            scale=scale_f, q_shift=qs_f, background=bg_f,
            success=bool(opt.success or chi2_f < 1e10) and not on_bound,
            chi_squared=chi2_f,
            n_overlap_points=n_pts_f if n_pts_f > 0 else n_pts_init,
            message=_bound_message(on_bound) or opt.message,
        )

    def _objective(
        self,
        params: list,
        q1: np.ndarray, I1: np.ndarray, dI1: np.ndarray,
        q2: np.ndarray, I2: np.ndarray, dI2: np.ndarray,
        config: MergeConfig,
    ) -> float:
        """Weighted chi-squared in the overlap region.

        params = [background, scale, q_shift]
        """
        background, scale, q_shift = params

        q1_adj, I1_adj, q2_adj, I2_adj = self._apply_params(
            q1, I1, q2, I2, background, scale, q_shift, config
        )

        # DS1 points in the overlap (source for interpolation)
        mask1 = (
            (q1_adj >= config.q_overlap_min) & (q1_adj <= config.q_overlap_max)
            & (I1_adj > 0) & np.isfinite(I1_adj) & np.isfinite(q1_adj)
        )

        if mask1.sum() < 2:
            return 1e30

        # DS2 points in the overlap, clipped to DS1's q range to avoid extrapolation
        q1_ov_min = float(q1_adj[mask1].min())
        q1_ov_max = float(q1_adj[mask1].max())
        mask2 = (
            (q2_adj >= config.q_overlap_min) & (q2_adj <= config.q_overlap_max)
            & (q2_adj >= q1_ov_min) & (q2_adj <= q1_ov_max)
            & (I2_adj > 0) & np.isfinite(I2_adj) & np.isfinite(q2_adj)
        )

        # Never bridge a *measured* I <= 0 point of DS1 (decided 26-12-2026):
        # targets next to one are left out. Judged on the measured I1, not on
        # I1 minus the trial background, so the point set does not depend on
        # the parameters (otherwise a large background could lower χ² by
        # dropping points).
        fin1 = np.isfinite(I1) & np.isfinite(q1_adj)
        blocked = ~np.isfinite(interp_loglog(q2_adj[mask2], q1_adj[fin1], I1[fin1]))
        if np.any(blocked):
            mask2 = mask2.copy()
            mask2[np.flatnonzero(mask2)[blocked]] = False
        if mask2.sum() < 1:
            return 1e30

        try:
            I1_interp = interp_loglog(q2_adj[mask2], q1_adj[mask1], I1_adj[mask1])
        except Exception:
            return 1e30

        # Use DS2 uncertainty for weighting, but enforce a minimum relative weight
        # of 5% of I2_adj.  Without this floor, the objective has a degenerate
        # minimum at (BG ≈ I1, scale ≈ 0): dI2 is fixed (not scaled with I2_adj),
        # so residuals (I1_interp - 0) / dI2 are bounded while scale → lower-limit.
        # The relative floor ensures scale=0 is penalised (weights → 0 → division
        # by zero → inf), steering the optimizer away from the trivial solution.
        dI2_ov = dI2[mask2]
        rel_floor = I2_adj[mask2] * 0.05
        abs_weights = np.where(
            (dI2_ov > 0) & np.isfinite(dI2_ov), dI2_ov, rel_floor
        )
        weights = np.maximum(abs_weights, rel_floor)
        weights = np.where(np.isfinite(weights) & (weights > 0), weights, rel_floor)

        residuals = (I1_interp - I2_adj[mask2]) / weights
        return float(np.sum(residuals ** 2))

    def _apply_params(
        self,
        q1: np.ndarray, I1: np.ndarray,
        q2: np.ndarray, I2: np.ndarray,
        background: float,
        scale: float,
        q_shift: float,
        config: MergeConfig,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return (q1_adj, I1_adj, q2_adj, I2_adj) after all corrections."""
        # Background always subtracted from DS1
        I1_adj = I1 - background

        # Scale always applied to the chosen dataset, whether the scale was
        # fitted (fit_scale=True) or fixed by the user (fit_scale=False).
        # When fit_scale=False the optimizer passes fixed_scale_value as the
        # scale argument, so the result is the same code path.
        if config.scale_dataset == 1:
            I1_adj = I1_adj * scale
        else:
            I2 = I2 * scale

        # Q shift applied to the chosen dataset (whether fitted or user-specified)
        if config.qshift_dataset == 1:
            q1 = q1 + q_shift
        elif config.qshift_dataset == 2:
            q2 = q2 + q_shift

        return q1, I1_adj, q2, I2

