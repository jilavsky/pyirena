"""Data Manipulation engine — headless operations on SAS datasets.

Provides stateless methods for scaling, trimming, rebinning, averaging,
subtracting, and dividing I(Q) datasets.  All methods work on raw numpy
arrays with no GUI dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

# ======================================================================
# Configuration dataclasses
# ======================================================================

@dataclass
class ScaleConfig:
    """Parameters for the Scale + Background operation."""
    scale_I: float = 1.0
    background: float = 0.0              # subtracted *after* scaling
    scale_uncertainty: Optional[float] = None  # None → use scale_I for dI

@dataclass
class TrimConfig:
    """Parameters for Q-range trimming."""
    q_min: float = 0.0
    q_max: float = float('inf')

@dataclass
class RebinConfig:
    """Parameters for rebinning to a new Q grid."""
    mode: str = 'log'                    # 'log' | 'linear' | 'reference'
    n_points: int = 200
    q_min: Optional[float] = None        # None → use data min
    q_max: Optional[float] = None        # None → use data max
    reference_q: Optional[np.ndarray] = None  # for mode='reference'

@dataclass
class SubtractConfig:
    """Parameters for buffer/solvent subtraction."""
    buffer_scale: float = 1.0
    auto_scale: bool = False
    auto_q_min: Optional[float] = None
    auto_q_max: Optional[float] = None

@dataclass
class DivideConfig:
    """Parameters for dataset division (structure factor extraction)."""
    denominator_scale: float = 1.0
    denominator_background: float = 0.0


# ======================================================================
# Result dataclass
# ======================================================================

@dataclass
class ManipResult:
    """Result of a data manipulation operation."""
    q: np.ndarray
    I: np.ndarray
    dI: np.ndarray
    dQ: Optional[np.ndarray] = None
    operation: str = ''
    metadata: dict = field(default_factory=dict)


# ======================================================================
# Engine
# ======================================================================

def _conforming_dq(dQ, q) -> Optional[np.ndarray]:
    """Return *dQ* only if it is a usable per-point resolution for *q*.

    ``dQ`` must be a 1-D array parallel to ``q``. Anything else — most often
    a 0-d scalar — is treated as absent rather than indexed.

    The scalar case is real: NXcanSAS lets slit-smeared data declare
    ``Q@resolutions='dQl'`` with no per-point width at all, and older pyirena
    versions additionally wrote the slit length into a 0-d ``Qdev``. A slit
    length is not a per-point resolution; it travels separately as
    ``slit_length`` / ``is_slit_smeared`` and is re-written by the saver, so
    dropping it here loses nothing.
    """
    if dQ is None:
        return None
    arr = np.asarray(dQ)
    if arr.ndim != 1 or arr.size != np.asarray(q).size:
        return None
    return arr


class DataManipulation:
    """Core data manipulation engine — no GUI dependencies.

    All public methods are static and return a :class:`ManipResult`.
    """

    # ------------------------------------------------------------------
    #  Slit-smearing compatibility (shared by every caller)
    # ------------------------------------------------------------------

    @staticmethod
    def check_slit_compatible(
        is_smeared_a: bool, slit_length_a: float,
        is_smeared_b: bool, slit_length_b: float,
        op: str = 'operation',
    ) -> tuple[bool, str]:
        """Return ``(ok, message)`` for combining two curves in *op*.

        Subtracting/dividing two curves is only valid when both share the same
        slit-smearing status and (if smeared) the same slit length — mixing a
        slit-smeared curve with a pinhole one, or two different slit lengths,
        would silently produce a physically wrong result.  Every caller (GUI
        and batch) routes through this so the rule cannot drift.
        """
        a_sm = bool(is_smeared_a)
        b_sm = bool(is_smeared_b)
        a_sl = float(slit_length_a or 0.0)
        b_sl = float(slit_length_b or 0.0)
        if a_sm != b_sm:
            return False, (
                f"Cannot {op}: one dataset is slit-smeared and the other is not. "
                "Use datasets with matching smearing status.")
        if a_sm and b_sm and abs(a_sl - b_sl) > 1e-6 * max(a_sl, b_sl, 1e-9):
            return False, (
                f"Cannot {op}: datasets have different slit lengths "
                f"({a_sl:.4g} vs {b_sl:.4g} 1/Å).")
        return True, ''

    # ------------------------------------------------------------------
    #  Scale + Background
    # ------------------------------------------------------------------

    @staticmethod
    def scale(
        q: np.ndarray,
        I: np.ndarray,
        dI: np.ndarray,
        dQ: Optional[np.ndarray],
        config: ScaleConfig,
    ) -> ManipResult:
        """Apply ``I_out = scale_I * I - background``.

        Uncertainty is scaled by *scale_uncertainty* (or *scale_I* if not set).
        """
        dQ = _conforming_dq(dQ, q)
        s = config.scale_I
        s_unc = config.scale_uncertainty if config.scale_uncertainty is not None else s
        I_out = s * I - config.background
        dI_out = np.abs(s_unc) * dI
        return ManipResult(
            q=q.copy(),
            I=I_out,
            dI=dI_out,
            dQ=dQ.copy() if dQ is not None else None,
            operation='scaled',
            metadata={
                'scale_I': s,
                'background': config.background,
                'scale_uncertainty': s_unc,
            },
        )

    # ------------------------------------------------------------------
    #  Trim Q range
    # ------------------------------------------------------------------

    @staticmethod
    def trim(
        q: np.ndarray,
        I: np.ndarray,
        dI: np.ndarray,
        dQ: Optional[np.ndarray],
        config: TrimConfig,
    ) -> ManipResult:
        """Keep only points where ``q_min <= Q <= q_max``."""
        dQ = _conforming_dq(dQ, q)
        mask = (q >= config.q_min) & (q <= config.q_max)
        return ManipResult(
            q=q[mask].copy(),
            I=I[mask].copy(),
            dI=dI[mask].copy(),
            dQ=dQ[mask].copy() if dQ is not None else None,
            operation='trimmed',
            metadata={'q_min': config.q_min, 'q_max': config.q_max},
        )

    # ------------------------------------------------------------------
    #  Rebin
    # ------------------------------------------------------------------

    @staticmethod
    def rebin(
        q: np.ndarray,
        I: np.ndarray,
        dI: np.ndarray,
        dQ: Optional[np.ndarray],
        config: RebinConfig,
    ) -> ManipResult:
        """Rebin data onto a new Q grid.

        Modes
        -----
        ``'log'``  : bins centred on ``np.geomspace(q_min, q_max, n_points)``
        ``'linear'``: bins centred on ``np.linspace(q_min, q_max, n_points)``
        ``'reference'``: log-log interpolation onto ``config.reference_q``

        ``'log'`` and ``'linear'`` average the points that fall in each bin,
        as Igor's ``IN2G_RebinLogData`` does (see :meth:`_bin_average`): the
        new point is at the mean Q of its points, with the mean intensity and
        σ = √Σσᵢ² / n. Bins without a data point are left out, so where the
        data are sparser than the requested grid the result has fewer points.
        Until 1.5.0 these modes interpolated log-log at the bin centres,
        which drops the data between them: peaks narrower than a bin lost
        14–100 % of their area and σ stayed at the single-point value
        (year-end review 52, decided 26-12-2026). ``'reference'`` still
        interpolates: it puts data on another curve's grid (for subtraction
        or averaging), not on a coarser one.
        """
        dQ = _conforming_dq(dQ, q)
        if config.mode in ('log', 'linear'):
            q_lo = config.q_min if config.q_min is not None else q.min()
            q_hi = config.q_max if config.q_max is not None else q.max()
            if config.mode == 'log':
                centres = np.geomspace(q_lo, q_hi, config.n_points)
            else:
                centres = np.linspace(q_lo, q_hi, config.n_points)
            q_new, I_new, dI_new, dQ_new = DataManipulation._bin_average(
                q, I, dI, dQ, centres, log=(config.mode == 'log'))
            return ManipResult(
                q=q_new, I=I_new, dI=dI_new, dQ=dQ_new,
                operation='rebinned',
                metadata={
                    'mode': config.mode,
                    'method': 'bin_average',
                    'n_points': config.n_points,
                    'n_points_written': int(q_new.size),
                    'q_min': float(q_new.min()) if q_new.size else None,
                    'q_max': float(q_new.max()) if q_new.size else None,
                },
            )
        if config.mode != 'reference':
            raise ValueError(f"Unknown rebin mode {config.mode!r}; "
                             "use 'log', 'linear' or 'reference'.")
        if config.reference_q is None:
            raise ValueError("reference_q must be provided for mode='reference'")
        q_new = config.reference_q.copy()

        I_new = DataManipulation._interp_loglog(q_new, q, I)
        dI_new = DataManipulation._interp_uncertainty_loglog(q_new, q, I, dI)

        # Interpolate dQ if available
        dQ_new: Optional[np.ndarray] = None
        if dQ is not None:
            dQ_new = np.interp(
                np.log10(q_new), np.log10(q), dQ,
                left=float('nan'), right=float('nan'),
            )

        # Drop NaN points (outside source Q range)
        valid = np.isfinite(I_new) & np.isfinite(dI_new)
        return ManipResult(
            q=q_new[valid],
            I=I_new[valid],
            dI=dI_new[valid],
            dQ=dQ_new[valid] if dQ_new is not None else None,
            operation='rebinned',
            metadata={
                'mode': config.mode,
                'n_points': config.n_points,
                'q_min': float(q_new[valid].min()) if valid.any() else None,
                'q_max': float(q_new[valid].max()) if valid.any() else None,
            },
        )

    @staticmethod
    def _bin_average(q, I, dI, dQ, centres, log: bool = True):
        """Average the data points inside bins centred on *centres*.

        Bin edges lie halfway between neighbouring centres (geometric mean
        for log bins, arithmetic for linear ones); the outer edges lie the
        same half-step beyond the first and last centre. For each bin holding
        at least one finite point:

        * Q  = mean of the points' Q (where the data actually are),
        * I  = mean intensity,
        * σ  = √Σσᵢ² / n, the uncertainty of that mean,
        * dQ = √(mean dQᵢ² + var Qᵢ): the points' resolution widened by the
          spread of Q within the bin (dQ as a standard deviation).

        The averaging is Igor's (``IN2G_RebinLogData``, Indra 2); the bin
        edges are the plain midpoints rather than Igor's shifted grid.

        Returns:
            ``(q, I, dI, dQ)`` for the non-empty bins; ``dQ`` is None when
            the input has none.
        """
        q = np.asarray(q, dtype=float)
        I = np.asarray(I, dtype=float)
        dI = np.asarray(dI, dtype=float)
        c = np.asarray(centres, dtype=float)
        if c.size == 1:
            edges = np.array([-np.inf, np.inf])
        elif log:
            mids = np.sqrt(c[1:] * c[:-1])
            edges = np.concatenate(([c[0] ** 2 / mids[0]], mids, [c[-1] ** 2 / mids[-1]]))
        else:
            mids = 0.5 * (c[1:] + c[:-1])
            edges = np.concatenate(([2 * c[0] - mids[0]], mids, [2 * c[-1] - mids[-1]]))

        good = np.isfinite(q) & np.isfinite(I) & np.isfinite(dI)
        idx = np.searchsorted(edges, q, side='right') - 1
        good &= (idx >= 0) & (idx < c.size)
        idx = idx[good]
        qg, Ig, sg = q[good], I[good], dI[good]
        n_bins = c.size
        count = np.bincount(idx, minlength=n_bins).astype(float)
        keep = count > 0
        n = count[keep]
        q_sum = np.bincount(idx, weights=qg, minlength=n_bins)[keep]
        q_new = q_sum / n
        I_new = np.bincount(idx, weights=Ig, minlength=n_bins)[keep] / n
        dI_new = np.sqrt(np.bincount(idx, weights=sg ** 2, minlength=n_bins)[keep]) / n
        dQ_new = None
        if dQ is not None:
            dQg = np.asarray(dQ, dtype=float)[good]
            ok = np.isfinite(dQg)
            dq2 = np.bincount(idx[ok], weights=dQg[ok] ** 2, minlength=n_bins)[keep]
            n_dq = np.bincount(idx[ok], minlength=n_bins).astype(float)[keep]
            q2 = np.bincount(idx, weights=qg ** 2, minlength=n_bins)[keep] / n
            var_q = np.maximum(q2 - q_new ** 2, 0.0)
            with np.errstate(invalid='ignore', divide='ignore'):
                dQ_new = np.where(n_dq > 0, np.sqrt(dq2 / np.maximum(n_dq, 1) + var_q), np.nan)
        return q_new, I_new, dI_new, dQ_new

    # ------------------------------------------------------------------
    #  Average
    # ------------------------------------------------------------------

    @staticmethod
    def average(
        datasets: list,
        reference_index: int = 0,
        slit: Optional[list] = None,
    ) -> ManipResult:
        """Average multiple datasets on a common Q grid.

        Parameters
        ----------
        datasets : list of (q, I, dI, dQ) tuples
            Each element is ``(np.ndarray, np.ndarray, np.ndarray,
            np.ndarray | None)``.
        reference_index : int
            Index of the dataset whose Q grid is used as the common grid.
        slit : list of (is_slit_smeared, slit_length), optional
            Slit-smearing status of each dataset, parallel to *datasets*.
            When given, every dataset must match the reference (see
            :meth:`check_slit_compatible`) or ``ValueError`` is raised, and
            the result records the common status in ``metadata`` so the
            saver writes the right ``dQl``. Averaging a pinhole curve with a
            smeared one, or two slit lengths, has no physical meaning.

        Returns
        -------
        ManipResult
            Uncertainty is ``max(propagated_error, spread)`` per Q point.
        """
        if not datasets:
            raise ValueError("At least one dataset is required")

        slit_meta: dict = {}
        if slit is not None:
            if len(slit) != len(datasets):
                raise ValueError("slit must have one (is_smeared, slit_length) per dataset")
            ref_sm, ref_sl = slit[reference_index]
            for k, (sm, sl) in enumerate(slit):
                ok, msg = DataManipulation.check_slit_compatible(
                    ref_sm, ref_sl, sm, sl, op='average')
                if not ok:
                    raise ValueError(f"{msg} (dataset {k + 1} vs the reference)")
            slit_meta = {
                'is_slit_smeared': bool(ref_sm),
                'slit_length': float(ref_sl or 0.0) if ref_sm else 0.0,
            }

        n = len(datasets)
        if n == 1:
            q, I, dI, dQ = datasets[0]
            dQ = _conforming_dq(dQ, q)
            return ManipResult(
                q=q.copy(), I=I.copy(), dI=dI.copy(),
                dQ=dQ.copy() if dQ is not None else None,
                operation='avg',
                metadata={'n_datasets': 1, **slit_meta},
            )

        q_ref = datasets[reference_index][0]
        n_pts = len(q_ref)

        # Interpolate all datasets onto reference Q grid
        I_stack = np.empty((n, n_pts))
        dI_stack = np.empty((n, n_pts))
        for i, (qi, Ii, dIi, _) in enumerate(datasets):
            if i == reference_index:
                I_stack[i] = Ii
                dI_stack[i] = dIi
            else:
                I_stack[i] = DataManipulation._interp_loglog(q_ref, qi, Ii)
                dI_stack[i] = DataManipulation._interp_uncertainty_loglog(
                    q_ref, qi, Ii, dIi,
                )

        # Points valid in ALL datasets
        valid_all = np.all(np.isfinite(I_stack), axis=0) & np.all(
            np.isfinite(dI_stack), axis=0
        )

        I_avg = np.nanmean(I_stack[:, valid_all], axis=0)

        # Propagated uncertainty: sqrt(sum(dI^2)) / N
        dI_prop = np.sqrt(np.nansum(dI_stack[:, valid_all] ** 2, axis=0)) / n

        # Spread (sample std dev of values)
        dI_spread = np.nanstd(I_stack[:, valid_all], axis=0, ddof=0)

        # Use whichever is larger
        dI_avg = np.maximum(dI_prop, dI_spread)

        # dQ from reference dataset
        dQ_ref = _conforming_dq(datasets[reference_index][3], q_ref)
        dQ_out = dQ_ref[valid_all].copy() if dQ_ref is not None else None

        return ManipResult(
            q=q_ref[valid_all].copy(),
            I=I_avg,
            dI=dI_avg,
            dQ=dQ_out,
            operation='avg',
            metadata={'n_datasets': n, **slit_meta},
        )

    # ------------------------------------------------------------------
    #  Subtract (sample - buffer)
    # ------------------------------------------------------------------

    @staticmethod
    def subtract(
        q_sample: np.ndarray,
        I_sample: np.ndarray,
        dI_sample: np.ndarray,
        dQ_sample: Optional[np.ndarray],
        q_buffer: np.ndarray,
        I_buffer: np.ndarray,
        dI_buffer: np.ndarray,
        config: SubtractConfig,
        *,
        is_slit_smeared_sample: bool = False,
        slit_length_sample: float = 0.0,
        is_slit_smeared_buffer: bool = False,
        slit_length_buffer: float = 0.0,
    ) -> ManipResult:
        """``I_out = I_sample - buffer_scale * I_buffer``.

        Buffer is interpolated onto the sample's Q grid.
        If *auto_scale* is True, *buffer_scale* is computed from
        :meth:`auto_scale_buffer` over the cursor Q range first.

        Raises ``ValueError`` if the two curves have incompatible slit-smearing
        status (see :meth:`check_slit_compatible`).  The result inherits the
        (matching) slit status via ``metadata['slit_length']`` /
        ``metadata['is_slit_smeared']`` so the saver can mark the output.
        """
        ok, msg = DataManipulation.check_slit_compatible(
            is_slit_smeared_sample, slit_length_sample,
            is_slit_smeared_buffer, slit_length_buffer, op='subtract')
        if not ok:
            raise ValueError(msg)

        scale = config.buffer_scale
        if config.auto_scale and config.auto_q_min is not None and config.auto_q_max is not None:
            scale = DataManipulation.auto_scale_buffer(
                q_sample, I_sample, q_buffer, I_buffer,
                config.auto_q_min, config.auto_q_max,
            )

        # Interpolate buffer onto sample Q grid
        I_buf_interp = DataManipulation._interp_loglog(q_sample, q_buffer, I_buffer)
        dI_buf_interp = DataManipulation._interp_uncertainty_loglog(
            q_sample, q_buffer, I_buffer, dI_buffer,
        )

        # Only keep points where interpolation succeeded
        valid = np.isfinite(I_buf_interp) & np.isfinite(dI_buf_interp)

        q_out = q_sample[valid].copy()
        I_out = I_sample[valid] - scale * I_buf_interp[valid]
        dI_out = np.sqrt(dI_sample[valid] ** 2 + (scale * dI_buf_interp[valid]) ** 2)
        dQ_sample = _conforming_dq(dQ_sample, q_sample)
        dQ_out = dQ_sample[valid].copy() if dQ_sample is not None else None

        return ManipResult(
            q=q_out,
            I=I_out,
            dI=dI_out,
            dQ=dQ_out,
            operation='sub',
            metadata={
                'buffer_scale': float(scale), 'auto_scale': config.auto_scale,
                'is_slit_smeared': bool(is_slit_smeared_sample),
                'slit_length': float(slit_length_sample or 0.0),
            },
        )

    # ------------------------------------------------------------------
    #  Divide (numerator / denominator)
    # ------------------------------------------------------------------

    @staticmethod
    def divide(
        q_num: np.ndarray,
        I_num: np.ndarray,
        dI_num: np.ndarray,
        dQ_num: Optional[np.ndarray],
        q_den: np.ndarray,
        I_den: np.ndarray,
        dI_den: np.ndarray,
        config: DivideConfig,
        *,
        is_slit_smeared_num: bool = False,
        slit_length_num: float = 0.0,
        is_slit_smeared_den: bool = False,
        slit_length_den: float = 0.0,
    ) -> ManipResult:
        r"""Compute ``I_out = I_num / (scale * I_den - background)``.

        Denominator is interpolated onto the numerator's Q grid.

        Raises ``ValueError`` if numerator and denominator have incompatible
        slit-smearing status (see :meth:`check_slit_compatible`).
        """
        ok, msg = DataManipulation.check_slit_compatible(
            is_slit_smeared_num, slit_length_num,
            is_slit_smeared_den, slit_length_den, op='divide')
        if not ok:
            raise ValueError(msg)

        s = config.denominator_scale
        bg = config.denominator_background

        # Interpolate denominator onto numerator Q grid
        I_den_interp = DataManipulation._interp_loglog(q_num, q_den, I_den)
        dI_den_interp = DataManipulation._interp_uncertainty_loglog(
            q_num, q_den, I_den, dI_den,
        )

        valid = np.isfinite(I_den_interp) & np.isfinite(dI_den_interp)
        q_out = q_num[valid].copy()
        I_n = I_num[valid]
        dI_n = dI_num[valid]
        I_d = s * I_den_interp[valid] - bg
        dI_d = s * dI_den_interp[valid]

        # Avoid division by zero
        nonzero = I_d != 0.0
        I_out = np.full_like(I_n, np.nan)
        dI_out = np.full_like(I_n, np.nan)

        I_out[nonzero] = I_n[nonzero] / I_d[nonzero]
        # Independent errors: σ(A/B) = hypot(σA/B, A·σB/B²). Same value as
        # the relative form |A/B|·sqrt((σA/A)² + (σB/B)²) wherever A ≠ 0,
        # but that form zeroed the numerator term at A = 0 and reported no
        # uncertainty there.
        A, B = I_n[nonzero], I_d[nonzero]
        dI_out[nonzero] = np.hypot(dI_n[nonzero] / B, A * dI_d[nonzero] / B ** 2)

        dQ_num = _conforming_dq(dQ_num, q_num)
        dQ_out = dQ_num[valid].copy() if dQ_num is not None else None

        return ManipResult(
            q=q_out,
            I=I_out,
            dI=dI_out,
            dQ=dQ_out,
            operation='div',
            metadata={
                'denominator_scale': s,
                'denominator_background': bg,
                'is_slit_smeared': bool(is_slit_smeared_num),
                'slit_length': float(slit_length_num or 0.0),
            },
        )

    # ------------------------------------------------------------------
    #  Auto-scale buffer
    # ------------------------------------------------------------------

    @staticmethod
    def auto_scale_buffer(
        q_sample: np.ndarray,
        I_sample: np.ndarray,
        q_buffer: np.ndarray,
        I_buffer: np.ndarray,
        q_min: float,
        q_max: float,
    ) -> float:
        """Compute buffer scale factor by matching integral intensity.

        Scale = integral(I_sample) / integral(I_buffer) over [q_min, q_max].
        Both datasets are evaluated on the sample's Q grid points that
        fall within the given range.
        """
        mask_s = (q_sample >= q_min) & (q_sample <= q_max)
        q_region = q_sample[mask_s]
        I_s_region = I_sample[mask_s]

        if len(q_region) < 2:
            return 1.0

        I_b_interp = DataManipulation._interp_loglog(q_region, q_buffer, I_buffer)
        valid = np.isfinite(I_b_interp)
        if valid.sum() < 2:
            return 1.0

        integral_s = np.trapezoid(I_s_region[valid], q_region[valid])
        integral_b = np.trapezoid(I_b_interp[valid], q_region[valid])

        if integral_b == 0.0:
            return 1.0

        return float(integral_s / integral_b)

    # ------------------------------------------------------------------
    #  Interpolation helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _interp_brackets(q_target: np.ndarray, q_known: np.ndarray, I_known: np.ndarray):
        """Shared validity rule for every interpolation in this module.

        Returns ``(order, exact, j, ok)`` for a target grid against a known
        curve (sorted internally by Q):

        * ``exact[k]`` — target *k* coincides with a known Q (relative 1e-12);
          ``j[k]`` is that known point. Its own value is used as measured,
          including a zero or negative intensity: on a shared grid nothing is
          interpolated (averaging two identical curves returns that curve).
        * otherwise ``j[k]`` is the upper bracketing point, and ``ok[k]`` says
          both bracketing points are positive and finite, so log-log
          interpolation between them is defined. A target bracketed by a
          non-positive or non-finite point gets NaN — values are not invented
          across an invalid interval.
        * targets outside the known range are never ``ok`` (no extrapolation).
        """
        q_target = np.asarray(q_target, dtype=float)
        order = np.argsort(q_known, kind="stable")
        qk = np.asarray(q_known, dtype=float)[order]
        Ik = np.asarray(I_known, dtype=float)[order]
        n = qk.size
        j = np.searchsorted(qk, q_target)            # qk[j-1] < q <= qk[j]
        jc = np.clip(j, 0, n - 1)
        tol = 1e-12 * np.maximum(np.abs(q_target), 1e-300)
        exact = (j < n) & (np.abs(qk[jc] - q_target) <= tol)
        jm = np.clip(j - 1, 0, n - 1)
        exact_lo = (~exact) & (j > 0) & (np.abs(qk[jm] - q_target) <= tol)
        j = np.where(exact_lo, jm, jc)
        exact = exact | exact_lo
        good = (qk > 0) & (Ik > 0) & np.isfinite(qk) & np.isfinite(Ik)
        inside = (j > 0) & (j < n) & (q_target > qk[0]) & (q_target < qk[-1])
        jl = np.clip(j - 1, 0, n - 1)
        ok = (~exact) & inside & good[j] & good[jl]
        return order, exact, j, ok

    @staticmethod
    def _interp_loglog(
        q_target: np.ndarray,
        q_known: np.ndarray,
        I_known: np.ndarray,
    ) -> np.ndarray:
        """Intensity at *q_target* from a known curve (see :meth:`_interp_brackets`).

        Coinciding Q values return the measured intensity unchanged; between
        two positive points the value is log-log linear; anything else
        (outside the range, or bracketed by I ≤ 0 or non-finite points) is
        NaN. Returns I in linear units.
        """
        q_target = np.asarray(q_target, dtype=float)
        out = np.full(q_target.shape, np.nan, dtype=float)
        if np.asarray(q_known).size < 2:
            return out
        order, exact, j, ok = DataManipulation._interp_brackets(q_target, q_known, I_known)
        qk = np.asarray(q_known, dtype=float)[order]
        Ik = np.asarray(I_known, dtype=float)[order]
        out[exact] = Ik[j[exact]]
        if np.any(ok):
            jj = j[ok]
            x0, x1 = np.log10(qk[jj - 1]), np.log10(qk[jj])
            y0, y1 = np.log10(Ik[jj - 1]), np.log10(Ik[jj])
            t = (np.log10(q_target[ok]) - x0) / (x1 - x0)
            out[ok] = 10.0 ** (y0 + t * (y1 - y0))
        return out

    @staticmethod
    def _interp_uncertainty_loglog(
        q_target: np.ndarray,
        q_known: np.ndarray,
        I_known: np.ndarray,
        dI_known: np.ndarray,
    ) -> np.ndarray:
        """Propagate uncertainty through log-log interpolation.

        Same validity rule as :meth:`_interp_loglog`. Coinciding Q values keep
        their measured σ. Between two positive points the *relative*
        uncertainty (dI/I) is interpolated linearly in log10(Q) and multiplied
        by the interpolated I, which preserves the signal-to-noise character
        of counting-statistics data.
        """
        q_target = np.asarray(q_target, dtype=float)
        out = np.full(q_target.shape, np.nan, dtype=float)
        if np.asarray(q_known).size < 2:
            return out
        order, exact, j, ok = DataManipulation._interp_brackets(q_target, q_known, I_known)
        qk = np.asarray(q_known, dtype=float)[order]
        Ik = np.asarray(I_known, dtype=float)[order]
        dIk = np.asarray(dI_known, dtype=float)[order]
        out[exact] = np.abs(dIk[j[exact]])
        if np.any(ok):
            jj = j[ok]
            x0, x1 = np.log10(qk[jj - 1]), np.log10(qk[jj])
            r0, r1 = dIk[jj - 1] / Ik[jj - 1], dIk[jj] / Ik[jj]
            t = (np.log10(q_target[ok]) - x0) / (x1 - x0)
            rel = r0 + t * (r1 - r0)
            I_t = DataManipulation._interp_loglog(q_target[ok], q_known, I_known)
            out[ok] = np.abs(rel * I_t)
        return out
