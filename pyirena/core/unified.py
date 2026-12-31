"""
Unified Fit Model for Small-Angle Scattering Data Analysis

This module implements the Unified fit model based on work by Greg Beaucage
for analyzing hierarchical structures using SAXS/SANS/USAXS data.

References:
- http://www.eng.uc.edu/~gbeaucag/PDFPapers/Beaucage2.pdf
- http://www.eng.uc.edu/~gbeaucag/PDFPapers/Beaucage1.pdf
- http://www.eng.uc.edu/~gbeaucag/PDFPapers/ma970373t.pdf

The model combines multiple structural levels, each described by:
    I_i(q) = G_i * exp(-q² R_g,i² / 3) + exp(-q² R_g(i-1)² / 3) * B_i * {[erf(k*q*R_g,i / √6)]³ / q}^P_i

With optional correlations using Born-Green approximation.
"""

import logging
import warnings
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import least_squares
from scipy.special import digamma, erf, gamma

from pyirena.core.smearing import SlitSmearer

log = logging.getLogger(__name__)

#: Version of the Unified Fit *setup state* — the dict the panel collects,
#: the StateManager stores and ``_pyirena_config`` embeds.
#:
#: 1: the panel dialect — each parameter a ``{"value", "fit", "low_limit",
#:    "high_limit"}`` block.
#: 2: the same, plus the slit-smearing keys (2026-07-20).
#: 3: the core dialect — each level ``UnifiedLevel.to_dict()``, background a
#:    bare number beside ``fit_background``.
#:
#: Readers still tell the dialects apart by shape, because versions 1 and 2
#: cannot be distinguished any other way — but everything written from here
#: on says which it is rather than leaving the next reader to sniff, since
#: sniffing is the mechanism that produced ``planning/config-dialects/`` §2.1.
#: No migration function is needed: the reader accepts both, so an old state
#: file loads unchanged and is rewritten in the new dialect when next saved.
UNIFIED_STATE_SCHEMA_VERSION = 3


@dataclass
class UnifiedLevel:
    """
    Parameters for one structural level in the Unified fit model.

    Attributes:
        Rg: Radius of gyration [Angstroms]
        G: Guinier prefactor (low-q amplitude) [cm^-1]
        P: Power law slope [dimensionless]
        B: Power law prefactor (Porod constant) [cm^-1 Angstrom^-P]
        ETA: Correlation distance [Angstroms]
        PACK: Packing factor [dimensionless]
        RgCO: Cutoff radius [Angstroms]
        K: Correction factor (1.0 or 1.06) [dimensionless]
        correlations: Enable correlation function
        mass_fractal: Enable mass fractal mode
        link_RGCO: Link RgCO to previous level's Rg
        link_B: Estimate B from G, Rg, and P

    Fitting control:
        fit_Rg, fit_G, fit_P, fit_B, fit_ETA, fit_PACK, fit_RgCO: Enable fitting for each parameter
        Rg_limits, G_limits, P_limits, B_limits, etc.: (min, max) bounds for fitting
    """
    # Core parameters
    Rg: float = 10.0
    G: float = 1.0
    P: float = 4.0
    B: float = 1e-4
    ETA: float = 10.0
    PACK: float = 0.0
    RgCO: float = 0.0
    K: float = 1.0

    # Boolean flags
    correlations: bool = False
    mass_fractal: bool = False
    link_RGCO: bool = False
    link_B: bool = False

    # Fitting control
    fit_Rg: bool = True
    fit_G: bool = True
    fit_P: bool = False
    fit_B: bool = True
    fit_ETA: bool = False
    fit_PACK: bool = False
    fit_RgCO: bool = False

    # Parameter bounds (min, max)
    Rg_limits: Tuple[float, float] = (0.1, 1e6)
    G_limits: Tuple[float, float] = (1e-10, 1e10)
    P_limits: Tuple[float, float] = (0.0, 6.0)
    B_limits: Tuple[float, float] = (1e-20, 1e10)
    ETA_limits: Tuple[float, float] = (0.1, 1e6)
    PACK_limits: Tuple[float, float] = (0.0, 16.0)
    RgCO_limits: Tuple[float, float] = (0.0, 1e6)

    def auto_calculate_K(self):
        """Automatically set K based on P value (version 2.36 logic)."""
        self.K = 1.0 if self.P > 3 else 1.06

    def auto_calculate_B(self):
        """Calculate B from G, Rg, and P using Hammouda relationship."""
        if self.link_B and self.Rg > 0:
            self.B = self.G * np.exp(-self.P / 2.0) * ((3.0 * self.P / 2.0) ** (self.P / 2.0)) * (1.0 / self.Rg ** self.P)

    def auto_calculate_B_mass_fractal(self):
        """Calculate B for mass fractal mode."""
        if self.mass_fractal and self.Rg > 0:
            self.B = (self.G * self.P / self.Rg ** self.P) * np.exp(np.log(gamma(self.P / 2.0)))

    @property
    def fit_ETA_effective(self) -> bool:
        """Whether ETA is a live fit parameter.

        ETA (and PACK) only enter the model through the correlation term
        (``correlations and PACK > 0``).  With correlations off they have zero
        effect on the intensity, so fitting them makes the least-squares problem
        rank-deficient — the solver thrashes for thousands of no-op evaluations
        (badly amplified when slit smearing makes each eval evaluate the model
        on the extended grid).  Gate ETA/PACK on ``correlations`` so they are
        only ever free when they actually matter.
        """
        return self.fit_ETA and self.correlations

    @property
    def fit_PACK_effective(self) -> bool:
        """Whether PACK is a live fit parameter (see :meth:`fit_ETA_effective`)."""
        return self.fit_PACK and self.correlations

    def check_physical_feasibility(self) -> bool:
        """
        Check if the level parameters represent a physically meaningful set.

        A level is feasible if the Guinier and power-law regions smoothly connect
        at the rollover Q point (defined by Hammouda's theory). The continuity is
        checked by comparing their values at the rollover: a large discontinuity
        indicates unphysical parameter combinations.

        Returns:
            True if physically feasible, False otherwise.
        """
        # Special case: removed level (G=0 and Rg very large)
        if self.G <= 0 and self.Rg > 1e9:
            return True

        # Rollover Q value (Hammouda definition)
        Q_rollover = 2.0 * (1.0 / self.Rg) * np.sqrt(self.P / 2.0)

        # Guinier value at rollover Q
        guinier_value = self.G * np.exp((-Q_rollover**2 * self.Rg**2) / 3.0)

        # Power law value at rollover Q
        power_law_value = self.B / (Q_rollover**self.P)

        # Relative difference (fraction of Guinier value)
        if guinier_value <= 0:
            return False
        difference = (power_law_value - guinier_value) / guinier_value

        # Valid range: parameters must produce smooth connection
        LOW_LIMIT = -0.633
        HIGH_LIMIT = 2.25

        return LOW_LIMIT <= difference <= HIGH_LIMIT

    # ── Serialisation ────────────────────────────────────────────────────
    #
    # One shape for a level's state, owned by the model rather than by whoever
    # happens to be saving it.  Keys are the attribute names, so the mapping
    # needs no lookup table and cannot drift as fields are added.

    #: Fields that make up a level's state.  Results (Sv, Invariant, fitted
    #: uncertainties) are deliberately absent: they are computed *from* a level,
    #: not part of it, and belong to the results dict written by the io layer.
    _VALUE_FIELDS = ('Rg', 'G', 'P', 'B', 'ETA', 'PACK', 'RgCO', 'K')
    _FLAG_FIELDS = ('correlations', 'mass_fractal', 'link_RGCO', 'link_B',
                    'fit_Rg', 'fit_G', 'fit_P', 'fit_B', 'fit_ETA', 'fit_PACK',
                    'fit_RgCO')
    _LIMIT_FIELDS = ('Rg_limits', 'G_limits', 'P_limits', 'B_limits',
                     'ETA_limits', 'PACK_limits', 'RgCO_limits')

    def to_dict(self) -> dict:
        """This level's parameters as a plain, JSON-serialisable dict.

        Bounds become two-element lists rather than tuples so the result
        survives a JSON round trip unchanged (``json`` turns tuples into lists
        on the way out and never turns them back).
        """
        out = {name: float(getattr(self, name)) for name in self._VALUE_FIELDS}
        out.update({name: bool(getattr(self, name)) for name in self._FLAG_FIELDS})
        out.update({name: [float(v) for v in getattr(self, name)]
                    for name in self._LIMIT_FIELDS})
        return out

    @classmethod
    def from_dict(cls, d: dict) -> 'UnifiedLevel':
        """Rebuild a level from :meth:`to_dict`.

        Every field falls back to its dataclass default, so a file written by an
        older pyIrena — which knew nothing of ``fit_RgCO`` or ``mass_fractal`` —
        still loads, with the new fields at their defaults.
        """
        level = cls()
        d = d or {}
        for name in cls._VALUE_FIELDS:
            if d.get(name) is not None:
                setattr(level, name, float(d[name]))
        for name in cls._FLAG_FIELDS:
            if d.get(name) is not None:
                setattr(level, name, bool(d[name]))
        for name in cls._LIMIT_FIELDS:
            pair = d.get(name)
            if pair is not None and len(pair) == 2:
                setattr(level, name, (float(pair[0]), float(pair[1])))
        return level

    @classmethod
    def from_panel_params(cls, params: dict, *,
                          with_limits: bool = True,
                          with_links: bool = True,
                          with_fit_flags: bool = True) -> 'UnifiedLevel':
        """Build a level from the *panel's* key names.

        The GUI, the batch JSON config and the embedded ``_pyirena_config`` all
        speak a second vocabulary — ``RgCutoff`` for ``RgCO``, ``correlated``
        for ``correlations``, ``estimate_B`` for ``link_B``, ``Rg_low``/
        ``Rg_high`` for ``Rg_limits`` — which is baked into files users already
        have and so cannot be renamed.  This is the one place that translates
        it; the conversion used to be written out by hand at eight call sites,
        each with slightly different coverage.

        Args:
            params: Panel-shaped parameter dict (``LevelWidget.get_parameters``).
            with_limits: Take bounds from the dict.  False leaves the wide
                defaults in place, which is what the "no limits" fit mode wants.
            with_links: Honour ``estimate_B`` / ``link_rgco``.  These *change
                the computed intensity* (B is recalculated from G, Rg and P at
                every evaluation), so a caller that only wants to draw the curve
                the user typed passes False.
            with_fit_flags: Take the per-parameter fit check boxes.

        Returns:
            A configured :class:`UnifiedLevel`.
        """
        params = params or {}

        def _f(key, default=0.0):
            try:
                return float(params.get(key, default))
            except (TypeError, ValueError):
                return float(default)

        level = cls(
            Rg=_f('Rg'), G=_f('G'), P=_f('P'), B=_f('B'),
            ETA=_f('ETA'), PACK=_f('PACK'), RgCO=_f('RgCutoff'),
            correlations=bool(params.get('correlated', False)),
        )
        if with_links:
            level.link_B = bool(params.get('estimate_B', False))
            level.link_RGCO = bool(params.get('link_rgco', False))
        if with_fit_flags:
            for attr, key in (('fit_Rg', 'fit_Rg'), ('fit_G', 'fit_G'),
                              ('fit_P', 'fit_P'), ('fit_B', 'fit_B'),
                              ('fit_ETA', 'fit_ETA'), ('fit_PACK', 'fit_PACK')):
                if key in params:
                    setattr(level, attr, bool(params[key]))
        if with_limits:
            for attr, lo, hi in (('Rg_limits', 'Rg_low', 'Rg_high'),
                                 ('G_limits', 'G_low', 'G_high'),
                                 ('P_limits', 'P_low', 'P_high'),
                                 ('B_limits', 'B_low', 'B_high'),
                                 ('ETA_limits', 'ETA_low', 'ETA_high'),
                                 ('PACK_limits', 'PACK_low', 'PACK_high')):
                if lo in params and hi in params:
                    setattr(level, attr, (_f(lo), _f(hi)))
        return level

    #: The six parameters the panel has controls for, and the key names it
    #: uses for their bounds. Shared by both translators so they cannot drift.
    _PANEL_PARAMS = ('G', 'Rg', 'B', 'P', 'ETA', 'PACK')

    #: Core field name -> panel key, for the four that were renamed.
    _PANEL_RENAMES = (('RgCO', 'RgCutoff'), ('correlations', 'correlated'),
                      ('link_B', 'estimate_B'), ('link_RGCO', 'link_rgco'))

    def to_panel_params(self) -> dict:
        """This level in the *panel's* key names — the inverse of
        :meth:`from_panel_params`.

        The panel vocabulary is narrower than the model: it has no control for
        ``K`` (derived from P), ``mass_fractal``, or ``RgCO``'s fit flag and
        bounds, so those four do not appear here and a round trip through the
        panel form drops them. That is a property of the vocabulary, not a
        bug to fix on this side — which is exactly why the panel dialect is
        now read-only and :meth:`to_dict` is what gets written.

        Having the pair in one place is the point: the forward direction was
        written out by hand at eight call sites before
        :meth:`from_panel_params` existed, and the reverse still was, in
        ``api/control/unified_fit.py``.
        """
        params = {name: float(getattr(self, name)) for name in self._PANEL_PARAMS}
        params.update({panel: getattr(self, core)
                       for core, panel in self._PANEL_RENAMES})
        params['RgCutoff'] = float(self.RgCO)
        for name in self._PANEL_PARAMS:
            params[f'fit_{name}'] = bool(getattr(self, f'fit_{name}'))
            lo, hi = getattr(self, f'{name}_limits')
            params[f'{name}_low'] = float(lo)
            params[f'{name}_high'] = float(hi)
        return params

    def slit_smearing_note(self, slit_length: float = 0.0) -> str:
        """Soft warning when this level's feature is washed out by the slit.

        A level of radius of gyration ``Rg`` scatters around ``Q ~ 1/Rg``.  When
        that lies below the slit length (``Rg > π/slit_length``), slit smearing
        strongly damps the feature and the fitted parameters are weakly
        determined.  Returns a human-readable note (empty when not applicable);
        does not change :meth:`check_physical_feasibility` (which judges the
        ideal-space parameters).  E3 in the slit-smearing plan.
        """
        sl = float(slit_length or 0.0)
        if sl <= 0 or self.Rg <= 0 or (self.G <= 0 and self.Rg > 1e9):
            return ''
        rg_limit = np.pi / sl
        if self.Rg > rg_limit:
            return (f"Rg={self.Rg:.4g} Å exceeds π/slit_length≈{rg_limit:.4g} Å "
                    f"— this feature is largely washed out by slit smearing; "
                    f"its parameters are weakly determined.")
        return ''


def panel_auto_limits(name: str, value: float) -> Tuple[float, float]:
    """The Unified panel's auto-derived fit limits for a level parameter.

    This is the single home of the "limits follow the value" policy the GUI
    has always applied (``fix_limits``): a multiplicative window around the
    current value, clamped to each parameter's physically sensible range.
    Used by the panel to refresh the limit fields and by
    :meth:`UnifiedFitModel.fit_with_limit_walking` to walk pinned
    parameters toward a distant optimum.

    The clamp to the sensible range applies only while the value lies inside
    that range. A value already outside it (a fit that ended at P = 0.9, or
    PACK = 14) gets the plain multiplicative window, stretched to reach back
    to the edge of the sensible range. The window therefore always contains
    the value, its low limit is always below its high limit, and the next
    fit can move the value back into the range. Clamping such a value used
    to build a window that excluded it (P = 0.9 gave (1.0, 1.35)) or was
    inverted (P = 0.5 gave (1.0, 0.75)). SciPy rejects both, so the fit
    raised instead of returning.

    Args:
        name:  One of 'G', 'Rg', 'B', 'P', 'ETA', 'PACK'.
        value: Current parameter value (must be > 0 for a useful window).

    Returns:
        (low, high) limits.
    """
    v = float(value)
    # (low factor, high factor, low clamp, high clamp)
    policy = {
        'P':    (0.5, 1.5, 1.0, 5.0),
        'Rg':   (0.2, 5.0, 0.1, None),
        'ETA':  (0.2, 5.0, 0.1, None),
        'PACK': (0.2, 5.0, 0.0, 12.0),
    }
    lo_f, hi_f, lo_clamp, hi_clamp = policy.get(name, (0.2, 5.0, None, None))
    lo, hi = v * lo_f, v * hi_f
    if lo_clamp is not None:
        if v >= lo_clamp:
            lo = max(lo_clamp, lo)
        else:
            # Below the sensible range: keep the value inside the window and
            # let the window reach back up to the range, so a fit that strayed
            # (P → 0 while B was pinned) can return on the next pass.
            hi = max(hi, lo_clamp)
    if hi_clamp is not None:
        if v <= hi_clamp:
            hi = min(hi_clamp, hi)
        else:
            lo = min(lo, hi_clamp)
    return (lo, hi)


class UnifiedFitModel:
    """
    Complete Unified fit model supporting multiple structural levels.
    """

    def __init__(self, num_levels: int = 1):
        """
        Initialize the Unified fit model.

        Args:
            num_levels: Number of structural levels (1-5)
        """
        if not 1 <= num_levels <= 5:
            raise ValueError("Number of levels must be between 1 and 5")

        self.num_levels = num_levels
        self.levels: List[UnifiedLevel] = [UnifiedLevel() for _ in range(num_levels)]
        self.background: float = 0.0
        self.fit_background: bool = True
        self.background_limits: Tuple[float, float] = (0.0, 1e10)

        # Data storage
        self.q_data: Optional[np.ndarray] = None
        self.I_data: Optional[np.ndarray] = None
        self.error_data: Optional[np.ndarray] = None
        self.dq_data: Optional[np.ndarray] = None

        # Slit smearing parameters.  When use_slit_smearing is on and
        # slit_length > 0, the *model* is evaluated on an extended q grid and
        # convolved with the slit before comparison with data (the data are
        # never modified).  _smearer caches the (q, SL) smearing operator across
        # fit iterations; see pyirena.core.smearing.
        self.use_slit_smearing: bool = False
        self.slit_length: float = 0.0
        self._smearer: Optional[SlitSmearer] = None

        # Fit tuning.  When on (default), fit() supplies an analytic Jacobian to
        # least_squares instead of scipy's finite-difference approximation, which
        # removes the N_params+1 model evaluations spent probing each iteration
        # (~83% of evals on a typical fit) and firms up convergence on the stiff
        # B/P-correlated USAXS surface.  Purely an implementation detail: it does
        # not change the fitted result, so it is deliberately NOT serialised.  If
        # _jacobian ever raises, fit() falls back to the finite-difference path
        # for that solve, so a fit can never regress to failure because of it.
        self.use_analytic_jacobian: bool = True

        # Fit results
        self.fit_result = None
        self.fit_intensity: Optional[np.ndarray] = None
        self.chi_squared: Optional[float] = None
        self.reduced_chi_squared: Optional[float] = None
        # Number of parameters the optimiser varied in the last fit (fixed and
        # linked ones excluded); the degrees of freedom use this.
        self.n_fit_params: int = 0

    # ── Serialisation ────────────────────────────────────────────────────

    #: Settings deliberately absent from :meth:`to_dict`, each with the reason.
    #: The completeness contract (``tests/test_config_contract.py``) requires
    #: every scalar setting to be either serialised or named here, so a field
    #: added later cannot go missing quietly the way several already have.
    _NOT_SERIALISED = {
        'use_analytic_jacobian':
            'An implementation detail of how the solver gets its gradient. It '
            'does not change the fitted result, and fit() falls back to finite '
            'differences by itself if the analytic path raises.',
        'n_fit_params':
            'A fit output, like chi_squared: how many parameters the last fit '
            'varied. It is recomputed by every fit, not a setting.',
    }

    def to_dict(self) -> dict:
        """The whole model's parameters as a plain dict — no data, no results.

        Same convention as :meth:`SizesDistribution.to_dict`: what you would
        need to rebuild the model and fit again, not what came out of the last
        fit.  The data arrays, the cached smearer and the fit outputs are
        excluded; they are large, they are not settings, and two of them are
        not serialisable at all.
        """
        return {
            'num_levels':        int(self.num_levels),
            'levels':            [lv.to_dict() for lv in self.levels],
            'background':        float(self.background),
            'fit_background':    bool(self.fit_background),
            'background_limits': [float(v) for v in self.background_limits],
            'use_slit_smearing': bool(self.use_slit_smearing),
            'slit_length':       float(self.slit_length),
        }

    @classmethod
    def from_dict(cls, d: dict) -> 'UnifiedFitModel':
        """Rebuild a model from :meth:`to_dict`.

        Missing keys fall back to the constructor's defaults, so a dict written
        by an older version — or a hand-written one carrying only levels —
        still produces a usable model.  ``num_levels`` follows the levels
        actually present when the two disagree, since a level list is harder to
        get wrong than a count.
        """
        d = d or {}
        level_dicts = d.get('levels') or []
        num_levels = int(d.get('num_levels', len(level_dicts) or 1))
        if level_dicts:
            num_levels = len(level_dicts)
        num_levels = max(1, min(5, num_levels))

        model = cls(num_levels=num_levels)
        if level_dicts:
            model.levels = [UnifiedLevel.from_dict(ld) for ld in level_dicts]

        if d.get('background') is not None:
            model.background = float(d['background'])
        if d.get('fit_background') is not None:
            model.fit_background = bool(d['fit_background'])
        limits = d.get('background_limits')
        if limits is not None and len(limits) == 2:
            model.background_limits = (float(limits[0]), float(limits[1]))
        if d.get('use_slit_smearing') is not None:
            model.use_slit_smearing = bool(d['use_slit_smearing'])
        if d.get('slit_length') is not None:
            model.slit_length = float(d['slit_length'])
        return model

    def sphere_amplitude(self, q: np.ndarray, eta: float) -> np.ndarray:
        """
        Calculate sphere amplitude function for Born-Green correlation.

        f(q, eta) = 3 * [sin(q*eta) - q*eta*cos(q*eta)] / (q*eta)^3

        Args:
            q: Scattering vector [1/Angstrom]
            eta: Correlation distance [Angstroms]

        Returns:
            Sphere amplitude values
        """
        return sphere_amplitude(q, eta)

    def calculate_level_intensity(self, q: np.ndarray, level_idx: int,
                                  prev_Rg: float = 0.0) -> np.ndarray:
        """
        Calculate intensity contribution from one structural level.

        Args:
            q: Scattering vector [1/Angstrom]
            level_idx: Level index (0-based)
            prev_Rg: Rg from previous level (for RgCO linking)

        Returns:
            Intensity from this level [cm^-1]
        """
        level = self.levels[level_idx]

        # Auto-calculate parameters if needed
        level.auto_calculate_K()

        # Handle RgCO linking.  Write the linked value back to the level, as
        # link_B does for B, so the reported/saved RgCO is the one the curve
        # was computed with — not the stale value the config arrived with.
        if level.link_RGCO and level_idx > 0:
            level.RgCO = prev_Rg
        RgCO = level.RgCO

        # Handle mass fractal mode
        if level.mass_fractal:
            level.auto_calculate_B_mass_fractal()
        elif level.link_B:
            level.auto_calculate_B()

        # The level formula itself is the shared module-level function.
        return unified_level_intensity(
            q, level.G, level.Rg, level.B, level.P, RgCO,
            level.ETA, level.PACK, level.correlations, K=level.K)

    def calculate_intensity(self, q: np.ndarray) -> np.ndarray:
        """
        Calculate total intensity from all levels plus background.

        Args:
            q: Scattering vector [1/Angstrom]

        Returns:
            Total intensity [cm^-1]
        """
        intensity = np.zeros_like(q, dtype=float)

        prev_Rg = 0.0
        for i in range(self.num_levels):
            intensity += self.calculate_level_intensity(q, i, prev_Rg)
            prev_Rg = self.levels[i].Rg

        # Add background
        intensity += self.background

        return intensity

    def _get_smearer(self, q: np.ndarray) -> Optional[SlitSmearer]:
        """Return the cached slit smearer for grid ``q``, rebuilding on change.

        Returns ``None`` when smearing is disabled or the slit length is zero,
        so callers fall back to the ideal (pinhole) model.  Within a fit loop
        ``q`` is fixed, so the operator is built once and reused every
        iteration (one sparse matvec per residual call — negligible cost).
        """
        if not self.use_slit_smearing or self.slit_length <= 0:
            return None
        q = np.asarray(q, dtype=float)
        cached = self._smearer
        if (cached is not None
                and cached.slit_length == self.slit_length
                and cached.q.shape == q.shape
                and np.array_equal(cached.q, q)):
            return cached
        self._smearer = SlitSmearer(q, self.slit_length)
        return self._smearer

    def calculate_intensity_smeared(self, q: np.ndarray) -> np.ndarray:
        """Total model intensity with slit smearing applied when active.

        Evaluates the ideal model on an extended q grid and convolves it with
        the slit (Lake infinite-slit-length integral), mirroring Igor's
        ``IR1A_UnifiedCalculateIntensity``.  Falls back to the ideal model
        (:meth:`calculate_intensity`) when smearing is off.  The constant
        background smears to itself, so it needs no special handling.
        """
        smearer = self._get_smearer(q)
        if smearer is None:
            return self.calculate_intensity(q)
        return smearer.smear_model(self.calculate_intensity)

    def _pack_parameters(self) -> np.ndarray:
        """Pack all fittable parameters into a 1D array."""
        params = []

        for level in self.levels:
            if level.fit_Rg:
                params.append(level.Rg)
            if level.fit_G:
                params.append(level.G)
            if level.fit_P:
                params.append(level.P)
            if level.fit_B and not level.link_B and not level.mass_fractal:
                params.append(level.B)
            if level.fit_ETA_effective:
                params.append(level.ETA)
            if level.fit_PACK_effective:
                params.append(level.PACK)
            if level.fit_RgCO and not level.link_RGCO:
                params.append(level.RgCO)

        if self.fit_background:
            params.append(self.background)

        return np.array(params)

    def _unpack_parameters(self, params: np.ndarray):
        """Unpack 1D parameter array back into level objects."""
        idx = 0

        for level in self.levels:
            if level.fit_Rg:
                level.Rg = params[idx]
                idx += 1
            if level.fit_G:
                level.G = params[idx]
                idx += 1
            if level.fit_P:
                level.P = params[idx]
                idx += 1
            if level.fit_B and not level.link_B and not level.mass_fractal:
                level.B = params[idx]
                idx += 1
            if level.fit_ETA_effective:
                level.ETA = params[idx]
                idx += 1
            if level.fit_PACK_effective:
                level.PACK = params[idx]
                idx += 1
            if level.fit_RgCO and not level.link_RGCO:
                level.RgCO = params[idx]
                idx += 1

        if self.fit_background:
            self.background = params[idx]

    @contextmanager
    def default_bounds(self, enabled: bool = True):
        """Temporarily swap the user's bounds for the model's own wide ones.

        This is what "No limits?" has always meant for Unified Fit: not an
        unbounded solve, but a fit released from the limits the user typed,
        back to the dataclass defaults (Rg 0.1–1e6 Å, G 1e-10–1e10, …). The
        panel did it by rebuilding every level with
        ``from_panel_params(..., with_limits=False)``; doing it here instead
        means the GUI, ``pyirena.batch`` and the agent API cannot disagree
        about what the check box does — and the numbers are unchanged,
        because the bounds are the same ones the panel was substituting.

        Simple Fits spells its own ``no_limits`` as ±inf. The intent is the
        same ("ignore the bounds I set") and the implementations differ
        because the tools do; both are documented in ``docs/guides/batch-api.md``.

        A no-op when *enabled* is False, so callers need no branch.
        """
        if not enabled:
            yield
            return
        default = UnifiedLevel()
        saved = [{name: getattr(level, name) for name in UnifiedLevel._LIMIT_FIELDS}
                 for level in self.levels]
        saved_background = self.background_limits
        try:
            for level in self.levels:
                for name in UnifiedLevel._LIMIT_FIELDS:
                    setattr(level, name, getattr(default, name))
            self.background_limits = (0.0, 1e10)
            yield
        finally:
            for level, original in zip(self.levels, saved):
                for name, value in original.items():
                    setattr(level, name, value)
            self.background_limits = saved_background

    def _parameter_names(self) -> List[str]:
        """Names of the packed parameters, in :meth:`_pack_parameters` order."""
        names: List[str] = []
        for i, level in enumerate(self.levels, start=1):
            if level.fit_Rg:
                names.append(f'Level {i} Rg')
            if level.fit_G:
                names.append(f'Level {i} G')
            if level.fit_P:
                names.append(f'Level {i} P')
            if level.fit_B and not level.link_B and not level.mass_fractal:
                names.append(f'Level {i} B')
            if level.fit_ETA_effective:
                names.append(f'Level {i} ETA')
            if level.fit_PACK_effective:
                names.append(f'Level {i} PACK')
            if level.fit_RgCO and not level.link_RGCO:
                names.append(f'Level {i} RgCO')
        if self.fit_background:
            names.append('background')
        return names

    def _start_inside_bounds(self, p0: np.ndarray, lower: np.ndarray,
                             upper: np.ndarray) -> np.ndarray:
        """Check the bounds and move a start value that lies outside them.

        Inverted or empty limits (low >= high) are a setup error and raise a
        ``ValueError`` naming the parameter. A start value outside valid
        limits is clipped onto the nearest limit, with a logged note, rather
        than letting SciPy reject the whole fit.
        """
        p0 = np.asarray(p0, dtype=float)
        if p0.size == 0:
            return p0
        names = self._parameter_names()
        bad = np.flatnonzero(~(lower < upper))
        if bad.size:
            detail = ', '.join(f'{names[k]} ({lower[k]:.4g} .. {upper[k]:.4g})'
                               for k in bad)
            raise ValueError(
                f"Unified fit limits are inverted or empty: {detail}. "
                "The low limit must be below the high limit.")
        clipped = np.clip(p0, lower, upper)
        for k in np.flatnonzero(clipped != p0):
            log.info("Unified fit: start value of %s (%.6g) is outside its "
                     "limits %.6g .. %.6g; starting from %.6g.",
                     names[k], p0[k], lower[k], upper[k], clipped[k])
        if np.any(clipped != p0):
            self._unpack_parameters(clipped)
        return clipped

    def _get_bounds(self) -> Tuple[np.ndarray, np.ndarray]:
        """Get parameter bounds for fitting."""
        lower = []
        upper = []

        for level in self.levels:
            if level.fit_Rg:
                lower.append(level.Rg_limits[0])
                upper.append(level.Rg_limits[1])
            if level.fit_G:
                lower.append(level.G_limits[0])
                upper.append(level.G_limits[1])
            if level.fit_P:
                lower.append(level.P_limits[0])
                upper.append(level.P_limits[1])
            if level.fit_B and not level.link_B and not level.mass_fractal:
                lower.append(level.B_limits[0])
                upper.append(level.B_limits[1])
            if level.fit_ETA_effective:
                lower.append(level.ETA_limits[0])
                upper.append(level.ETA_limits[1])
            if level.fit_PACK_effective:
                lower.append(level.PACK_limits[0])
                upper.append(level.PACK_limits[1])
            if level.fit_RgCO and not level.link_RGCO:
                lower.append(level.RgCO_limits[0])
                upper.append(level.RgCO_limits[1])

        if self.fit_background:
            lower.append(self.background_limits[0])
            upper.append(self.background_limits[1])

        return np.array(lower), np.array(upper)

    def _weights(self) -> np.ndarray:
        """Least-squares weights ``1/error`` (unit weights when no errors).

        Shared by :meth:`_residuals` and :meth:`_jacobian` so the residual and
        its Jacobian are weighted identically — the Jacobian scipy receives must
        be the derivative of exactly the residual scipy receives.
        """
        if self.error_data is not None and np.any(self.error_data > 0):
            return 1.0 / self.error_data
        return np.ones_like(self.I_data)

    def _residuals(self, params: np.ndarray) -> np.ndarray:
        """Calculate weighted residuals for fitting."""
        self._unpack_parameters(params)

        # Slit-smear the model (no-op when smearing is off) so it is compared to
        # the (smeared) data on the same footing.
        model_intensity = self.calculate_intensity_smeared(self.q_data)

        residuals = (self.I_data - model_intensity) * self._weights()

        return residuals

    # ── Analytic Jacobian ─────────────────────────────────────────────────
    #
    # The Unified model is a smooth analytic sum of Guinier and power-law terms,
    # so its derivatives w.r.t. every fitted parameter are available in closed
    # form.  Supplying them to least_squares removes the N_params+1 model
    # evaluations scipy would otherwise spend building a finite-difference
    # Jacobian each iteration.  Every derivative below mirrors
    # calculate_level_intensity term for term — including its numerical clamps —
    # so the Jacobian is exactly the derivative of the residual scipy also sees.

    def _level_derivatives(self, q: np.ndarray, level_idx: int,
                           prev_Rg: float) -> Dict[str, np.ndarray]:
        """Closed-form derivatives of one level's intensity contribution.

        Returns a dict mapping parameter name → ``dI_level/dparam`` (each an
        array over ``q``), where ``I_level`` is this level's contribution to the
        total intensity *including* the Born-Green correlation factor.  The
        ``'prevRg'`` entry is the cross-level derivative w.r.t. the previous
        level's Rg, nonzero only under ``link_RGCO`` for an upper level.

        Mirrors :meth:`calculate_level_intensity` exactly (same K/erf/Q* clamps,
        same derived-B handling) so the derivatives stay consistent with the
        forward model at every point.
        """
        level = self.levels[level_idx]
        level.auto_calculate_K()

        linked_rgco = level.link_RGCO and level_idx > 0
        if linked_rgco:
            level.RgCO = prev_Rg
        RgCO = level.RgCO

        # Match the forward model's derived-B handling (mass_fractal wins).
        if level.mass_fractal:
            level.auto_calculate_B_mass_fractal()
        elif level.link_B:
            level.auto_calculate_B()

        K = level.K
        sqrt_6 = np.sqrt(6.0)
        t = unified_level_terms(q, level.G, level.Rg, level.B, level.P, RgCO, K)
        u, erf_term = t["u"], t["E"]
        not_clamped = t["erf_raw"] > 1e-10        # derivative is 0 where clamped
        guinier, power_law = t["guinier"], t["power_law"]
        bare = guinier + power_law

        # d(erf(u))/du = 2/√π · exp(-u²);  du/dRg = K q / √6
        derf_du = 2.0 / np.sqrt(np.pi) * np.exp(-u ** 2)

        # Base partials of the bare (pre-correlation) intensity, treating B as
        # the independent power-law prefactor.
        dG = np.exp(-q ** 2 * level.Rg ** 2 / 3.0)          # guinier ∝ G
        dRg = guinier * (-2.0 * q ** 2 * level.Rg / 3.0)    # guinier part
        dRg = dRg + np.where(                                # power-law-via-erf
            not_clamped,
            power_law * (3.0 * level.P / erf_term) * derf_du * (K * q / sqrt_6),
            0.0,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            dP = power_law * (3.0 * np.log(erf_term) - np.log(q))
        dB = power_law / level.B if level.B != 0 else np.zeros_like(q)
        dRgCO = power_law * (-2.0 * RgCO * q ** 2 / 3.0)

        # Chain rule for derived B: in link_B / mass_fractal mode B is not a free
        # parameter, so its dependence on G, Rg, P flows into their columns via
        # dpw/dB = power_law/B.  (mass_fractal takes precedence, as in the model.)
        if level.mass_fractal and level.Rg > 0 and level.B != 0:
            # B = G · P · Rg^-P · Γ(P/2)
            dB_dG = level.B / level.G
            dB_dRg = -level.P * level.B / level.Rg
            dB_dP = level.B * (1.0 / level.P - np.log(level.Rg)
                               + 0.5 * digamma(level.P / 2.0))
            dG = dG + dB * dB_dG
            dRg = dRg + dB * dB_dRg
            dP = dP + dB * dB_dP
        elif level.link_B and level.Rg > 0 and level.B != 0:
            # B = G · exp(-P/2) · (3P/2)^(P/2) · Rg^-P
            dB_dG = level.B / level.G
            dB_dRg = -level.P * level.B / level.Rg
            dB_dP = level.B * (0.5 * np.log(1.5 * level.P) - np.log(level.Rg))
            dG = dG + dB * dB_dG
            dRg = dRg + dB * dB_dRg
            dP = dP + dB * dB_dP

        d = {'Rg': dRg, 'G': dG, 'P': dP, 'B': dB, 'RgCO': dRgCO,
             'ETA': np.zeros_like(q), 'PACK': np.zeros_like(q),
             'prevRg': np.zeros_like(q)}

        if linked_rgco:
            # Cutoff uses the previous level's Rg: dI/d(prev Rg) via the cutoff.
            d['prevRg'] = power_law * (-2.0 * prev_Rg * q ** 2 / 3.0)

        # Correlation factor  I = bare / D,  D = 1 + PACK·f(q, ETA).
        if level.correlations and level.PACK > 0:
            f = self.sphere_amplitude(q, level.ETA)
            D = 1.0 + level.PACK * f
            for k in ('Rg', 'G', 'P', 'B', 'RgCO', 'prevRg'):
                d[k] = d[k] / D
            d['PACK'] = -bare * f / D ** 2
            # df/dη = q·f'(x), x = qη, f'(x) = 3[(x²-3)sin x + 3x cos x]/x⁴,
            # with the small-x limit f'(x) → -x/5 (avoids 0/0 cancellation and
            # mirrors sphere_amplitude's qη→0 branch, whose value is constant).
            x = q * level.ETA
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fp = 3.0 * ((x ** 2 - 3.0) * np.sin(x)
                            + 3.0 * x * np.cos(x)) / x ** 4
            fp = np.where(x < 1e-3, -x / 5.0, fp)
            d['ETA'] = -bare * level.PACK * (q * fp) / D ** 2

        return d

    def _model_jacobian(self, q: np.ndarray) -> np.ndarray:
        """Analytic Jacobian of the ideal (pinhole) total intensity.

        Columns are ``∂ calculate_intensity / ∂param`` for each free parameter,
        in the exact order of :meth:`_pack_parameters`.  Shape
        ``(len(q), n_free_params)``.  Slit smearing is applied by the caller
        (:meth:`_jacobian`), since it is a fixed linear operator that commutes
        with differentiation.
        """
        q = np.asarray(q, dtype=float)
        n = len(self._pack_parameters())
        J = np.zeros((len(q), n))

        # Per-level derivatives, threading prev_Rg exactly as calculate_intensity.
        derivs: List[Dict[str, np.ndarray]] = []
        prev_Rg = 0.0
        for i in range(self.num_levels):
            derivs.append(self._level_derivatives(q, i, prev_Rg))
            prev_Rg = self.levels[i].Rg

        # Assemble columns in packing order, recording each level's Rg column so
        # the cross-level link_RGCO term lands on the previous level's Rg.
        rg_col: Dict[int, int] = {}
        col = 0
        for i in range(self.num_levels):
            level = self.levels[i]
            d = derivs[i]
            if level.fit_Rg:
                rg_col[i] = col
                J[:, col] += d['Rg']
                col += 1
            if level.fit_G:
                J[:, col] += d['G']
                col += 1
            if level.fit_P:
                J[:, col] += d['P']
                col += 1
            if level.fit_B and not level.link_B and not level.mass_fractal:
                J[:, col] += d['B']
                col += 1
            if level.fit_ETA_effective:
                J[:, col] += d['ETA']
                col += 1
            if level.fit_PACK_effective:
                J[:, col] += d['PACK']
                col += 1
            if level.fit_RgCO and not level.link_RGCO:
                J[:, col] += d['RgCO']
                col += 1

        for i in range(1, self.num_levels):
            contrib = derivs[i]['prevRg']
            if (i - 1) in rg_col and np.any(contrib):
                J[:, rg_col[i - 1]] += contrib

        if self.fit_background:
            J[:, col] = 1.0
            col += 1

        return J

    def _jacobian(self, params: np.ndarray) -> np.ndarray:
        """Jacobian of the weighted residuals, for :func:`least_squares`.

        Residual ``r = (I_data - I_model)·w`` ⇒ ``dr/dθ = -w · dI_model/dθ``.
        With slit smearing on, the ideal-model Jacobian is evaluated on the
        extended grid and pushed through the same cached sparse operator as the
        forward model (``smear_columns``) — smearing is linear, so it commutes
        with differentiation and the Jacobian stays consistent with the residual.
        """
        self._unpack_parameters(params)
        smearer = self._get_smearer(self.q_data)
        if smearer is None:
            J_model = self._model_jacobian(self.q_data)
        else:
            J_model = smearer.smear_columns(self._model_jacobian(smearer.q_ext))
        return -self._weights()[:, None] * J_model

    def fit(self, q: np.ndarray, intensity: np.ndarray,
            error: Optional[np.ndarray] = None,
            method: str = 'trf',
            max_iterations: int = 500,
            verbose: int = 0,
            no_limits: bool = False) -> Dict:
        """
        Fit the Unified model to experimental data.

        Args:
            q: Scattering vector [1/Angstrom]
            intensity: Measured intensity [cm^-1]
            error: Uncertainty in intensity [cm^-1]
            method: Optimization method ('trf', 'dogbox', 'lm')
            max_iterations: Maximum number of iterations
            verbose: Verbosity level (0, 1, 2)
            no_limits: Fit without the user's bounds — the GUI's "No limits?".
                See :meth:`default_bounds` for exactly what that means here.

        Returns:
            Dictionary with fit results
        """
        self.q_data = np.asarray(q)
        self.I_data = np.asarray(intensity)
        self.error_data = np.asarray(error) if error is not None else None

        # Initial parameters
        p0 = self._pack_parameters()

        # Get bounds
        with self.default_bounds(no_limits):
            lower, upper = self._get_bounds()
        p0 = self._start_inside_bounds(p0, lower, upper)

        # Perform fit
        # x_scale='jac' auto-rescales each parameter by its Jacobian-column
        # norm every iteration. Unified-fit parameters span many decades
        # (G ~ 10³, B ~ 10⁻⁴, Rg ~ 10¹, P ~ 10⁰, background ~ 10⁻²); without
        # this the TRF trust region and xtol test — which act on the raw
        # parameter vector — cannot take a step that is meaningful for both a
        # large and a tiny parameter at once, so the fit terminates far short
        # of the minimum. Auto-scaling gives every parameter a natural unit
        # step (the scipy equivalent of Igor's per-parameter fit-step / epsilon
        # on log-dependent parameters). 'lm' does not support 'jac'-scaling, so
        # only pass it for the bounded methods.
        #
        # Tight ftol/xtol/gtol: with 'jac' scaling the convergence tests run in
        # SCALED space, where scipy's default 1e-8 is far too loose — the xtol
        # test fires on the first small step and the solver returns "converged"
        # while still far from the minimum. This was the cause of the
        # "press Fit 2–3 times to converge" behaviour. 1e-12 defers termination
        # to a genuine minimum.
        # Tolerance kwargs are only meaningful (and 'x_scale' only accepted) for
        # the bounded methods; 'lm' keeps scipy defaults.
        # diff_step=1e-3: finite-difference Jacobian step of 0.1% of each
        # parameter's value — the scipy analogue of Igor's per-parameter
        # epsilon. With the default √eps relative step, TRF's locally exact
        # Jacobian can drive micro-stepping on stiff correlated surfaces
        # (e.g. B and P in the USAXS power-law region, where a small change
        # in P demands an orders-of-magnitude change in B); a 0.1% secant
        # slope probes the surface at the scale of steps actually worth
        # taking and converges in far fewer evaluations (see the same change
        # in core/modeling.py, verified 20–35× faster on Modeling data).
        tol_kwargs: Dict = {}
        if method in ('trf', 'dogbox'):
            # diff_step (0.1%-of-value finite-difference step) only matters on
            # the finite-difference path; when an analytic Jacobian is supplied
            # scipy ignores it, so it is added below only for the FD fallback.
            tol_kwargs = dict(x_scale='jac',
                              ftol=1e-12, xtol=1e-12, gtol=1e-12)

        # x_scale='jac' rescales parameters by their Jacobian-column norms every
        # iteration; it works identically whether the Jacobian is analytic or
        # finite-difference, so the scaling/tolerance behaviour above is
        # unchanged by supplying an analytic Jacobian.
        def _solve(x0):
            """One least_squares solve, analytic Jacobian with FD fallback.

            The analytic Jacobian removes the N_params+1 model evaluations scipy
            spends per iteration approximating it.  If it ever raises, fall back
            to scipy's finite-difference Jacobian for this solve so a fit can
            never fail because of the analytic path.
            """
            if self.use_analytic_jacobian:
                try:
                    return least_squares(
                        self._residuals, x0, jac=self._jacobian,
                        bounds=(lower, upper), method=method,
                        max_nfev=max_iterations, verbose=verbose, **tol_kwargs,
                    )
                except Exception:
                    self._unpack_parameters(np.asarray(x0, dtype=float))
            fd_kwargs = dict(tol_kwargs)
            if method in ('trf', 'dogbox'):
                fd_kwargs['diff_step'] = 1e-3
            return least_squares(
                self._residuals, x0,
                bounds=(lower, upper), method=method,
                max_nfev=max_iterations, verbose=verbose, **fd_kwargs,
            )

        # Internal restart loop: re-seed the solver from its own result until
        # χ² stops improving. This is the automated equivalent of a user
        # pressing "Fit" a few times — a safety net for the rare stiff case
        # where a single least_squares call still terminates one step short,
        # so scripts (which cannot re-press) always get the fully-settled
        # result on the first call. Converges in 1–3 restarts (~50–70 total
        # function evaluations); a fully-converged first call exits after one.
        x_current = np.asarray(p0, dtype=float)
        prev_chi2 = np.inf
        max_restarts = 5
        result = _solve(x_current)
        for _ in range(max_restarts - 1):
            chi2 = float(np.sum(result.fun ** 2))
            # Relative threshold (1e-4·χ²): see the identical guard in
            # core/modeling.py — on a model that cannot reach the data,
            # numerical wiggles of a few counts on a huge χ² passed the old
            # 1e-8·χ² test and every restart ran at full cost.
            if prev_chi2 - chi2 <= 1e-4 * max(chi2, 1.0):
                break
            prev_chi2 = chi2
            result = _solve(result.x)
        self.fit_result = result

        # Unpack final parameters
        self._unpack_parameters(self.fit_result.x)

        # Calculate final fit (smeared to match the data when smearing is on).
        self.fit_intensity = self.calculate_intensity_smeared(self.q_data)

        # Calculate chi-squared
        residuals = self._residuals(self.fit_result.x)
        self.chi_squared = np.sum(residuals ** 2)

        # Degrees of freedom
        n_data = len(self.q_data)
        n_params = len(p0)
        self.n_fit_params = n_params
        dof = n_data - n_params

        self.reduced_chi_squared = self.chi_squared / dof if dof > 0 else np.inf

        # 'success' means the fit ran to completion and returned finite, valid
        # parameters — NOT scipy's internal convergence status. scipy marks a
        # result as success=False when the last restart hit max_nfev or a loose
        # tolerance, even when chi2 is fully converged and the parameters are
        # physically meaningful (e.g. chi2=5000 on noisy/complex data is a
        # valid, usable result that the GUI correctly accepts as "success").
        # Tying success to scipy's flag causes batch scripts to report the same
        # fit as "failed" that the GUI shows as "Fit completed successfully!".
        fit_succeeded = np.isfinite(self.chi_squared) and len(self.levels) > 0
        results = {
            'success': fit_succeeded,
            # The optimiser's own verdict, kept apart from 'success' (an
            # accepted, finite result): False when the last restart stopped
            # at the evaluation budget. 'message' says why it stopped.
            'converged': bool(self.fit_result.success),
            'message': self.fit_result.message,
            'chi_squared': self.chi_squared,
            'reduced_chi_squared': self.reduced_chi_squared,
            'n_iterations': self.fit_result.nfev,
            'n_params': n_params,
            'dof': dof,
            'levels': self.levels,
            'background': self.background,
            'fit_intensity': self.fit_intensity,
            'residuals': self.I_data - self.fit_intensity
        }

        return results

    def fit_quality(self, n_bands: int = 4) -> Optional[Dict]:
        """Fit-quality metrics of the last fit, scored where it was fitted.

        Uses exactly what the optimiser used: the fitted points (the fit Q
        range, invalid points removed), the uncertainties after the shared
        σ ≤ 0 repair (``None`` = unit weights), the smeared model when
        smearing is on, and the number of parameters actually varied. Every
        interface (GUI, batch, API) passes this to the writer, so a saved
        ``fit_quality`` group reports the same χ² and degrees of freedom as
        the live fit.

        Returns:
            The :func:`~pyirena.core.fit_metrics.fit_quality_metrics` dict, or
            ``None`` before any fit.
        """
        if self.fit_intensity is None or self.q_data is None or self.I_data is None:
            return None
        from pyirena.core.fit_metrics import fit_quality_metrics
        return fit_quality_metrics(
            self.q_data, self.I_data, self.fit_intensity, self.error_data,
            n_params=max(1, int(self.n_fit_params)), n_bands=n_bands)

    # ── Limit walking (GUI-style repeated fitting) ────────────────────────

    #: Fitted level parameters that participate in limit walking.
    _WALKABLE = ('G', 'Rg', 'B', 'P', 'ETA', 'PACK')

    def pinned_fitted_parameters(self) -> list:
        """Return ``[(level_idx, name), …]`` for fitted parameters at a limit.

        A parameter counts as pinned when it sits within 0.1 % of either
        bound.  Parameters at a zero bound are skipped — recentring a window
        around zero cannot make progress.  Only free parameters count (see
        :meth:`_is_free_parameter`): a derived B or an inactive ETA/PACK
        sitting at its limit is not something a refit can move.
        """
        pinned = []
        for i, level in enumerate(self.levels[:self.num_levels]):
            for name in self._WALKABLE:
                if not self._is_free_parameter(level, name):
                    continue
                value = float(getattr(level, name))
                lo, hi = getattr(level, f'{name}_limits')
                if value <= 0:
                    continue
                if lo > 0 and value <= lo * 1.001:
                    pinned.append((i, name))
                elif hi > 0 and value >= hi * 0.999:
                    pinned.append((i, name))
        return pinned

    def fit_with_limit_walking(self, q, intensity, error=None,
                               max_walks: int = 4, **fit_kwargs) -> Dict:
        """Fit, and while fitted parameters end pinned at panel-style
        auto-limits, recentre the limits on the fitted values and refit.

        The Unified panel keeps each parameter's limits centred on its value
        (B: value×0.2 … ×5; P: ×0.5 … ×1.5 clamped to [1, 5]; see
        :func:`panel_auto_limits`), refreshing them after every fit.  When
        the optimum lies far outside that window — changing P by ~1 moves
        the matching B by orders of magnitude in the USAXS range — a single
        bounded fit stops with B pinned at a limit, and users historically
        pressed Fit repeatedly, each press walking the window another
        factor of 5.  This method automates exactly that loop, so one call
        reaches the interior optimum.

        Every path uses it for bounded fits — GUI, batch and API alike, via
        :func:`pyirena.core.fit_runner.run_unified` (decision D1,
        ``planning/fit-runner/README.md``): the limits a config carries are
        the panel's auto-window, reset by *Fix limits* after every fit, not a
        deliberate constraint. With ``no_limits`` there is nothing to walk.

        Args:
            q, intensity, error: As for :meth:`fit`.
            max_walks: Maximum number of recentre-and-refit passes.
            **fit_kwargs: Passed through to :meth:`fit`.

        Returns:
            The result dict of the final :meth:`fit` call.
        """
        result = self.fit(q, intensity, error, **fit_kwargs)
        for _ in range(max_walks):
            if not self.pinned_fitted_parameters():
                break
            for level in self.levels[:self.num_levels]:
                for name in self._WALKABLE:
                    if not self._is_free_parameter(level, name):
                        continue
                    value = float(getattr(level, name))
                    if value <= 0:
                        continue
                    setattr(level, f'{name}_limits',
                            panel_auto_limits(name, value))
            result = self.fit(q, intensity, error, **fit_kwargs)
        return result

    @staticmethod
    def _is_free_parameter(level: 'UnifiedLevel', name: str) -> bool:
        """True when *name* is a free fit parameter of *level*.

        Mirrors :meth:`_pack_parameters`: B is derived (not free) under
        ``link_B`` or ``mass_fractal``, and ETA/PACK are live only when
        correlations are on. Limit walking must not rewrite the limits of a
        parameter the optimizer never sees.
        """
        if name == 'ETA':
            return level.fit_ETA_effective
        if name == 'PACK':
            return level.fit_PACK_effective
        if name == 'B' and (level.link_B or level.mass_fractal):
            return False
        return bool(getattr(level, f'fit_{name}', False))

    # ── Monte-Carlo uncertainty ───────────────────────────────────────────

    #: Level parameters whose spread is reported by the MC estimate.
    MC_LEVEL_KEYS = ('G', 'Rg', 'B', 'P', 'ETA', 'PACK')

    def calculate_uncertainty_mc(self, q, intensity, error, n_runs: int = 10,
                                 seed=None, progress_cb=None, cancel_cb=None,
                                 noise_sigma=None, **fit_kwargs) -> Dict:
        """Monte-Carlo parameter uncertainties, as Irena's "Analyze Results".

        Each pass refits a copy of *this* model — same levels, fit flags,
        limits, links and slit smearing — to ``I + σ·N(0,1)``, starting from
        the current parameter values, so the spread describes exactly the
        model the fit used. Perturbed points that go negative are kept, as
        the main fit keeps measured I ≤ 0 (fit-runner decision, 2026-11-10);
        clipping them to a positive floor biased weak points upward. Call it
        on the fitted model. The model itself is not modified.

        Args:
            q, intensity: The fitted Q range.
            error: Measured 1σ for those points; also what every refit
                weights by, as in the main fit (None = unit weights).
            noise_sigma: σ to perturb with when *error* is None — the
                caller's explicit choice (the GUI and batch pass I × the
                "Generated uncertainty fraction"). With neither, the estimate
                is refused rather than run on an assumed σ.
            n_runs: Number of perturbed refits.
            seed: RNG seed for the perturbations; None = nondeterministic.
            progress_cb: Optional ``callable(n_done, n_runs)``.
            cancel_cb: Optional ``callable() -> bool``; True stops early and
                the passes already finished are still used.
            **fit_kwargs: Passed to :meth:`fit` for every pass (e.g.
                ``no_limits``), so they match the main fit.

        Returns:
            dict with ``available``, ``reason``, ``n_runs``, ``n_ok``,
            ``seed`` and, when available, ``uncertainties`` in the shape
            ``save_unified_fit_results`` stores:
            ``{'background': σ, 'levels': [{'G': σ, 'Rg': σ, …}, …]}``.
        """
        import copy

        from pyirena.core import mc_uncertainty as mcu

        q = np.asarray(q, dtype=float)
        intensity = np.asarray(intensity, dtype=float)
        n_runs = int(n_runs)
        if n_runs < mcu.MIN_SUCCESSFUL_RUNS:
            return mcu.not_available(
                f"n_runs must be at least {mcu.MIN_SUCCESSFUL_RUNS}", n_runs, 0, seed)
        sigma, source, why = mcu.resolve_noise_sigma(error, noise_sigma, len(intensity))
        if why:
            return mcu.not_available(why, n_runs, 0, seed)
        error = np.asarray(error, dtype=float) if error is not None else None

        n_lv = self.num_levels
        start = copy.deepcopy(self)
        samples: Dict[str, list] = {'background': []}
        for key in self.MC_LEVEL_KEYS:
            samples[key] = [[] for _ in range(n_lv)]

        noisy = mcu.perturbed_intensities(intensity, sigma, n_runs, seed)
        n_done = 0
        for I_k in noisy:
            if mcu.cancelled(cancel_cb):
                break
            trial = copy.deepcopy(start)
            try:
                res = trial.fit(q, I_k, error, **fit_kwargs)
            except Exception:
                res = None
            n_done += 1
            mcu.report_progress(progress_cb, n_done, n_runs)
            if not res or not res.get('success', False):
                continue
            samples['background'].append(float(res['background']))
            for i, lv in enumerate(res['levels'][:n_lv]):
                for key in self.MC_LEVEL_KEYS:
                    samples[key][i].append(float(getattr(lv, key)))

        n_ok = len(samples['background'])
        if n_ok < mcu.MIN_SUCCESSFUL_RUNS:
            return mcu.not_available(
                f"only {n_ok} of {n_done} perturbed refits succeeded",
                n_runs, n_ok, seed)

        out = mcu.base_result(n_runs, n_ok, seed)
        out['n_done'] = n_done
        out['sigma_source'] = source
        out['uncertainties'] = {
            'background': mcu.std_of(samples['background']),
            'levels': [
                {key: mcu.std_of(samples[key][i]) for key in self.MC_LEVEL_KEYS}
                for i in range(n_lv)
            ],
        }
        return out

    def get_parameter_summary(self) -> str:
        """Generate a formatted summary of all parameters."""
        summary = []
        summary.append("=" * 70)
        summary.append("UNIFIED FIT MODEL - PARAMETER SUMMARY")
        summary.append("=" * 70)

        for i, level in enumerate(self.levels, 1):
            summary.append(f"\nLevel {i}:")
            summary.append(f"  Rg     = {level.Rg:.4e} Å")
            summary.append(f"  G      = {level.G:.4e} cm⁻¹")
            summary.append(f"  P      = {level.P:.4f}")
            summary.append(f"  B      = {level.B:.4e} cm⁻¹ Å⁻ᴾ")
            summary.append(f"  RgCO   = {level.RgCO:.4e} Å")
            summary.append(f"  K      = {level.K:.4f}")

            if level.correlations:
                summary.append(f"  ETA    = {level.ETA:.4e} Å")
                summary.append(f"  PACK   = {level.PACK:.4f}")

            flags = []
            if level.mass_fractal:
                flags.append("MassFractal")
            if level.link_B:
                flags.append("LinkB")
            if level.link_RGCO:
                flags.append("LinkRGCO")
            if level.correlations:
                flags.append("Correlations")

            if flags:
                summary.append(f"  Flags: {', '.join(flags)}")

        summary.append(f"\nBackground: {self.background:.4e} cm⁻¹")

        if self.chi_squared is not None:
            summary.append("\nFit Quality:")
            summary.append(f"  χ² = {self.chi_squared:.4e}")
            summary.append(f"  Reduced χ² = {self.reduced_chi_squared:.4e}")

        summary.append("=" * 70)

        return "\n".join(summary)


def unified_K(P: float) -> float:
    """The Q* constant K of a level: 1 for P > 3, else 1.06 (Beaucage; Irena)."""
    return 1.0 if P > 3.0 else 1.06


def unified_level_terms(q: np.ndarray, G: float, Rg: float, B: float, P: float,
                        RgCO: float, K: float) -> Dict[str, np.ndarray]:
    """The pieces of one Unified level, before the correlation factor.

    The one implementation of the level formula (decided 26-12-2026), used by
    :func:`unified_level_intensity`, the fit's analytic derivatives, the
    invariant and Modeling's Unified-level population:

        Q* = q / erf(K q Rg / √6)³
        I  = G exp(−q² Rg² / 3) + B / Q*ᴾ · exp(−RgCO² q² / 3)

    erf is clamped at 1e-10 and Q* at 1e-100 (q → 0). Inputs are used as
    given; callers sanitise them (Modeling clamps Rg, ignores RgCO ≤ 0).

    Returns:
        dict with ``u`` (the erf argument), ``erf_raw``, ``E`` (clamped erf),
        ``Q_star_safe``, ``guinier``, ``cutoff`` and ``power_law``.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = K * q * Rg / np.sqrt(6.0)
        erf_raw = erf(u)
        E = np.maximum(erf_raw, 1e-10)
        Q_star_safe = np.maximum(q / (E ** 3), 1e-100)
        guinier = G * np.exp(-q ** 2 * Rg ** 2 / 3.0)
        cutoff = np.exp(-RgCO ** 2 * q ** 2 / 3.0)
        power_law = (B / (Q_star_safe ** P)) * cutoff
    return {"u": u, "erf_raw": erf_raw, "E": E, "Q_star_safe": Q_star_safe,
            "guinier": guinier, "cutoff": cutoff, "power_law": power_law}


def unified_level_intensity(q: np.ndarray, G: float, Rg: float, B: float, P: float,
                            RgCO: float = 0.0, ETA: float = 0.0, PACK: float = 0.0,
                            correlations: bool = False,
                            K: Optional[float] = None) -> np.ndarray:
    """Intensity of one Unified level [cm⁻¹] (Beaucage; Irena's Unified Fit).

    :func:`unified_level_terms` plus the Born-Green correlation factor
    ``1 / (1 + PACK · f(q, ETA))`` when *correlations* and PACK > 0.
    *K* defaults to :func:`unified_K`. No smearing (applied to the total).
    """
    t = unified_level_terms(q, G, Rg, B, P, RgCO, unified_K(P) if K is None else K)
    intensity = t["guinier"] + t["power_law"]
    if correlations and PACK > 0:
        intensity = intensity / (1.0 + PACK * sphere_amplitude(q, ETA))
    return intensity


def sphere_amplitude(q: np.ndarray, eta: float) -> np.ndarray:
    """Born-Green sphere amplitude  f(q,η) = 3[sin(qη) − qη·cos(qη)] / (qη)³.

    Module-level implementation shared by :meth:`UnifiedFitModel.sphere_amplitude`
    and :mod:`pyirena.core.modeling` (structure-factor interference terms).
    """
    q_eta = np.asarray(q) * eta
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # q*eta → 0 limit is 1
        return np.where(
            q_eta < 1e-10,
            1.0,
            3.0 * (np.sin(q_eta) - q_eta * np.cos(q_eta)) / (q_eta ** 3),
        )


def fit_local_guinier(
    q,
    intensity,
    error=None,
    *,
    fit_G: bool = True,
    fit_Rg: bool = True,
    G: Optional[float] = None,
    Rg: Optional[float] = None,
    slit_length: float = 0.0,
) -> Dict:
    """Local single-level Guinier fit  I(q) = G·exp(−q²·Rg²/3) over the data given.

    Mirrors the Igor ``IR1A_FitLocalGuinier`` heuristic and is the single
    implementation shared by the GUI "Fit Rg/G btwn cursors" button
    (:mod:`pyirena.gui.unified_fit`) and the ``fit_local_guinier`` control
    tool (:mod:`pyirena.api.control.unified_fit`).

    Parameters
    ----------
    q, intensity : array-like
        Data already restricted to the fit sub-range.
    error : array-like, optional
        Per-point uncertainties; used as ``curve_fit`` sigma when all positive
        (unweighted otherwise).
    fit_G, fit_Rg : bool
        Whether each parameter is optimised.  A parameter that is not fit is
        held fixed at the corresponding ``G`` / ``Rg`` argument.
    G, Rg : float, optional
        Current/fixed values, required when the matching fit flag is False.
    slit_length : float, optional
        Slit (half-)length [1/Å].  When > 0 the pure-Guinier model is slit
        smeared before comparison, so the fitted ``G``/``Rg`` are ideal-space
        parameters consistent with slit-smeared data.  ``0`` (default) = pinhole.

    Returns
    -------
    dict with keys ``G``, ``Rg``, ``n_points``, ``chi_squared``,
    ``reduced_chi_squared`` and ``model_I`` (model evaluated on ``q``).  A
    ``warning`` key is present (string) when the fit window is below the slit
    length (E2 — weakly determined smeared local fit).

    Raises
    ------
    ValueError
        Fewer than 3 points, or nothing selected to fit.
    Exception
        Propagated from :func:`scipy.optimize.curve_fit` if the fit fails.
    """
    from scipy.optimize import curve_fit  # noqa: PLC0415

    q = np.asarray(q, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    if len(q) < 3:
        raise ValueError(
            f"Need at least 3 points for a local Guinier fit (got {len(q)})."
        )
    if not fit_G and not fit_Rg:
        raise ValueError("At least one of G / Rg must be selected for fitting.")

    warning = None
    smearer = None
    if slit_length and slit_length > 0:
        smearer = SlitSmearer(q, slit_length)
        if q[-1] < slit_length:
            warning = (
                f"Fit range qmax={q[-1]:.4g} is below the slit length "
                f"{slit_length:.4g}; smeared local Guinier fit is weakly "
                "determined."
            )

    # Starting estimates (Igor heuristic): Rg from the mid-Q, G from mean I
    q_avg = (q[0] + q[-1]) / 2.0
    g0 = (intensity[0] + intensity[-1]) / 2.0
    rg0 = 2 * np.pi / q_avg if q_avg > 0 else 10.0
    if not fit_G:
        g0 = float(G)
    if not fit_Rg:
        rg0 = float(Rg)

    sigma = None
    if error is not None:
        error = np.asarray(error, dtype=float)
        if np.all(error > 0):
            sigma = error

    def model(q_, G_, Rg_):
        def ideal(x):
            return G_ * np.exp(-(x ** 2) * (Rg_ ** 2) / 3.0)
        if smearer is None:
            return ideal(q_)
        return smearer.smear_model(ideal)

    if fit_G and fit_Rg:
        popt, _ = curve_fit(model, q, intensity, p0=[g0, rg0], sigma=sigma,
                            absolute_sigma=False, maxfev=5000)
        g_fit, rg_fit = abs(popt[0]), abs(popt[1])
    elif fit_Rg:  # G fixed
        popt, _ = curve_fit(lambda q_, Rg_: model(q_, g0, Rg_), q, intensity,
                            p0=[rg0], sigma=sigma, absolute_sigma=False, maxfev=5000)
        g_fit, rg_fit = g0, abs(popt[0])
    else:  # Rg fixed
        popt, _ = curve_fit(lambda q_, G_: model(q_, G_, rg0), q, intensity,
                            p0=[g0], sigma=sigma, absolute_sigma=False, maxfev=5000)
        g_fit, rg_fit = abs(popt[0]), rg0

    g_fit, rg_fit = float(g_fit), float(rg_fit)
    model_I = model(q, g_fit, rg_fit)
    resid = (intensity - model_I) / (sigma if sigma is not None else 1.0)
    chi_sq = float(np.sum(resid ** 2))
    dof = max(len(q) - (int(fit_G) + int(fit_Rg)), 1)
    result = {
        "G": g_fit,
        "Rg": rg_fit,
        "n_points": int(len(q)),
        "chi_squared": chi_sq,
        "reduced_chi_squared": chi_sq / dof,
        "model_I": model_I,
    }
    if warning:
        result["warning"] = warning
    return result


def fit_local_power_law(
    q,
    intensity,
    error=None,
    *,
    fit_B: bool = True,
    fit_P: bool = True,
    B: Optional[float] = None,
    P: Optional[float] = None,
    slit_length: float = 0.0,
) -> Dict:
    """Local single power-law (Porod) fit  I(q) = B·q⁻ᴾ over the data given.

    Mirrors the Igor ``IR1A_FitLocalPorod`` heuristic and is the single
    implementation shared by the GUI "Fit P/B btwn cursors" button
    (:mod:`pyirena.gui.unified_fit`) and the ``fit_local_power_law`` control
    tool (:mod:`pyirena.api.control.unified_fit`).

    Non-positive intensities (and q ≤ 0) are dropped before fitting.

    Parameters
    ----------
    q, intensity : array-like
        Data already restricted to the fit sub-range.
    error : array-like, optional
        Per-point uncertainties; used as ``curve_fit`` sigma when all positive.
    fit_B, fit_P : bool
        Whether each parameter is optimised.  A parameter that is not fit is
        held fixed at the corresponding ``B`` / ``P`` argument.
    B, P : float, optional
        Current/fixed values, required when the matching fit flag is False.

    Returns
    -------
    dict with keys ``B``, ``P``, ``q`` (positive-only q actually used),
    ``n_points``, ``chi_squared``, ``reduced_chi_squared`` and ``model_I``
    (model evaluated on the returned ``q``).

    Raises
    ------
    ValueError
        Fewer than 3 positive points, or nothing selected to fit.
    Exception
        Propagated from :func:`scipy.optimize.curve_fit` if the fit fails.
    """
    from scipy.optimize import curve_fit  # noqa: PLC0415

    q = np.asarray(q, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    if error is not None:
        error = np.asarray(error, dtype=float)
    if not fit_B and not fit_P:
        raise ValueError("At least one of B / P must be selected for fitting.")

    pos = (intensity > 0) & (q > 0)
    q_pos = q[pos]
    I_pos = intensity[pos]
    err_pos = error[pos] if error is not None else None
    if len(q_pos) < 3:
        raise ValueError(
            "Need at least 3 positive points for a local power-law fit "
            f"(got {len(q_pos)})."
        )

    warning = None
    smearer = None
    if slit_length and slit_length > 0:
        smearer = SlitSmearer(q_pos, slit_length)
        if q_pos[-1] < slit_length:
            warning = (
                f"Fit range qmax={q_pos[-1]:.4g} is below the slit length "
                f"{slit_length:.4g}; smeared local power-law fit is weakly "
                "determined."
            )

    # Starting estimates (Igor heuristic): P from log-log slope, B from I·q^P
    denom = np.log(q_pos[-1]) - np.log(q_pos[0])
    p0 = abs((np.log(I_pos[0]) - np.log(I_pos[-1])) / denom) if denom != 0 else 4.0
    b0 = I_pos[0] * (q_pos[0] ** p0)
    if not fit_P:
        p0 = float(P)
    if not fit_B:
        b0 = float(B)

    sigma = None
    if err_pos is not None and np.all(err_pos > 0):
        sigma = err_pos

    def model(q_, B_, P_):
        def ideal(x):
            return B_ * np.power(x, -P_)
        if smearer is None:
            return ideal(q_)
        return smearer.smear_model(ideal)

    if fit_B and fit_P:
        popt, _ = curve_fit(model, q_pos, I_pos, p0=[b0, p0], sigma=sigma,
                            absolute_sigma=False, maxfev=5000)
        b_fit, p_fit = abs(popt[0]), abs(popt[1])
    elif fit_P:  # B fixed
        popt, _ = curve_fit(lambda q_, P_: model(q_, b0, P_), q_pos, I_pos,
                            p0=[p0], sigma=sigma, absolute_sigma=False, maxfev=5000)
        b_fit, p_fit = b0, abs(popt[0])
    else:  # P fixed
        popt, _ = curve_fit(lambda q_, B_: model(q_, B_, p0), q_pos, I_pos,
                            p0=[b0], sigma=sigma, absolute_sigma=False, maxfev=5000)
        b_fit, p_fit = abs(popt[0]), p0

    b_fit, p_fit = float(b_fit), float(p_fit)
    model_I = model(q_pos, b_fit, p_fit)
    resid = (I_pos - model_I) / (sigma if sigma is not None else 1.0)
    chi_sq = float(np.sum(resid ** 2))
    dof = max(len(q_pos) - (int(fit_B) + int(fit_P)), 1)
    result = {
        "B": b_fit,
        "P": p_fit,
        "q": q_pos,
        "n_points": int(len(q_pos)),
        "chi_squared": chi_sq,
        "reduced_chi_squared": chi_sq / dof,
        "model_I": model_I,
    }
    if warning:
        result["warning"] = warning
    return result


def unified_setup_state(model: "UnifiedFitModel",
                        fit_q_min: Optional[float] = None,
                        fit_q_max: Optional[float] = None,
                        no_limits: bool = False,
                        panel_options: Optional[dict] = None) -> dict:
    """The setup to embed with a saved Unified fit, in the core dialect.

    One builder for every non-GUI writer (control API and batch), so a file
    records the same thing whichever interface produced it: the model's
    settings as they are after the fit (``to_dict()`` — fitted values, fit
    flags, bounds, links, ``K``, ``mass_fractal``, the ``correlated`` flag),
    the Q range the fit used, and the options it actually ran with
    (``no_limits``). The panel reads this dialect, so *Load Setup from File…*
    restores it.

    Args:
        model: The fitted model.
        fit_q_min, fit_q_max: Fit range (``None`` = open), stored as the
            panel's ``cursor_left`` / ``cursor_right``.
        no_limits: Whether the fit ran without limits.
        panel_options: GUI-only switches to carry over (``update_auto``,
            ``display_local``, ``skip_fit_check``, ``store_local``); default
            off.
    """
    state = model.to_dict()
    state["schema_version"] = UNIFIED_STATE_SCHEMA_VERSION
    state["cursor_left"] = fit_q_min
    state["cursor_right"] = fit_q_max
    state["no_limits"] = bool(no_limits)
    for key in ("update_auto", "display_local", "skip_fit_check", "store_local"):
        state[key] = bool((panel_options or {}).get(key, False))
    return state


def compute_invariant_sv(
    G: float,
    Rg: float,
    B: float,
    P: float,
    RgCO: float = 0.0,
    ETA: float = 0.0,
    PACK: float = 0.0,
    correlated: bool = False,
) -> Tuple[Optional[float], Optional[float]]:
    """
    Compute the scattering invariant and surface-to-volume ratio for one
    Unified Fit level.

    This is the Igor-faithful implementation (port of
    ``IR1A_SurfToVolCalcInvarVec`` / ``IR1A_UpdatePorodSfcandInvariant``)
    and the single source of truth used by both the GUI panel and the
    batch API, so both report identical numbers.

    Method
    ------
    - Evaluate the single-level unified intensity on 2000 points from
      Q = 0 to Qmax = 2*pi / (Rg/10).
    - Invariant = Simpson integral of I(Q)*Q^2, plus (when RgCO < 0.1 and
      P is not ~3) the analytic Porod tail  -B * Qmax^(3-P) / (3-P).
    - Sv = 1e4 * pi * B / invariant  [m^2/cm^3], reported only in the
      Porod regime 3.95 <= P <= 4.05.

    Returns
    -------
    (invariant_cm4, sv)
        invariant in cm^-4 (converted from cm^-1 A^-3 via 1e24), or None
        when not computable (Rg <= 0, or a negative invariant indicating a
        bad extrapolation).  sv is None outside the Porod regime.
    """
    from scipy.integrate import simpson

    if Rg <= 0:
        return None, None
    try:
        maxQ = 2 * np.pi / (Rg / 10)
        surf_q = np.linspace(0, maxQ, 2000)

        # Single-level unified intensity, Igor-style q -> 0 regularization
        # The shared level formula (unified_level_intensity), evaluated at
        # q > 0; the correlation factor only with ETA > 0, as before.
        q_safe = np.where(np.abs(surf_q) < 1e-10, 1e-10, surf_q)
        intensity = unified_level_intensity(
            q_safe, G, Rg, B, P, RgCO, ETA, PACK,
            correlations=bool(correlated and ETA > 0), K=unified_K(P))
        intensity = np.where(np.isfinite(intensity), intensity, 0.0)
        # Handle the Q=0 point (use the Q=dQ value)
        if intensity[0] == 0 or np.isnan(intensity[0]):
            intensity[0] = intensity[1]

        # Invariant = integral of I(Q)*Q^2 dQ
        invariant = simpson(intensity * surf_q ** 2, x=surf_q)

        # Analytic Porod tail beyond Qmax when there is no cutoff.
        # Skip when P ~ 3: the integrand becomes B/Q which integrates to
        # B*ln(Q), and the closed-form (3-P) denominator is singular.
        if RgCO < 0.1:
            denom = 3 - abs(P)
            if abs(denom) > 1e-6:
                invariant += -B * maxQ ** denom / denom

        # Negative invariant means the extrapolation is invalid
        if invariant <= 0:
            return None, None

        # Sv is only meaningful in the Porod regime (P ~ 4).
        # 1e4 converts pi*B/Q from A^-1 to m^2/cm^3.
        sv = 1e4 * np.pi * B / invariant if 3.95 <= P <= 4.05 else None
        return invariant * 1e24, sv   # invariant converted to cm^-4
    except Exception:
        return None, None


def load_data_from_nxcansas(file_path: str,
                            use_slit_smeared: bool = False) -> Dict[str, np.ndarray]:
    """
    Load data from NXcanSAS HDF5 file using hdf5code.readGenericNXcanSAS.

    Args:
        file_path: Full path to the HDF5 file
        use_slit_smeared: If True, look for slit-smeared data (SMR)

    Returns:
        Dictionary with Q, Intensity, Error, dQ arrays
    """
    import os

    from pyirena.io.hdf5 import readGenericNXcanSAS

    path, filename = os.path.split(file_path)
    data = readGenericNXcanSAS(path, filename)

    if data is None:
        raise ValueError(f"Could not read data from {file_path}")

    return {
        'Q': data['Q'],
        'Intensity': data['Intensity'],
        'Error': data['Error'],
        'dQ': data['dQ']
    }


# ---------------------------------------------------------------------------
# Report dict (one definition for GUI, API and anything else)
# ---------------------------------------------------------------------------

def level_dicts_from_model(model) -> list:
    """Per-level parameter dicts of *model*, in the saved-results shape."""
    out = []
    for lv in model.levels[: model.num_levels]:
        out.append({
            "G": lv.G, "Rg": lv.Rg, "B": lv.B, "P": lv.P,
            "RgCutoff": getattr(lv, "RgCO", 0.0),
            "correlated": bool(getattr(lv, "correlations", False)),
            "ETA": getattr(lv, "ETA", 0.0),
            "PACK": getattr(lv, "PACK", 0.0),
        })
    return out


def result_to_report_dict(model, fit_result=None, *, q=None, intensity=None, error=None,
                          levels=None, background=None, fit_quality=None) -> dict:
    """A Unified Fit in the dict shape ``load_unified_fit_results()`` returns.

    The one definition of what a Unified report holds; ``core.reporting``
    renders it. The panel passes the data it shows and its own level dicts
    (which carry Sv and the invariant from the display); the control API
    passes the session's arrays and gets the levels from the model.

    Args:
        model: The :class:`UnifiedFitModel` the fit belongs to.
        fit_result: The fit's result dict (for χ²), or None: then the report
            describes a model calculated from the parameters
            (``result_kind = "calculated"``, χ² NaN — never 0, which reads
            as a perfect fit).
        q, intensity, error: Data arrays for the model curve and residuals.
        levels: Per-level dicts; :func:`level_dicts_from_model` when None.
            ``num_levels`` is their count.
        background: Flat background; the model's when None.
        fit_quality: Robust fit-quality metrics, or None.
    """
    from datetime import datetime as _dt

    intensity_model = residuals = None
    if q is not None and model is not None:
        try:
            intensity_model = model.calculate_intensity(q)
            denom = error if error is not None else intensity
            residuals = (intensity - intensity_model) / denom
        except Exception:
            residuals = None
    fitted = bool(fit_result)
    chi_squared = fit_result.get("chi_squared", np.nan) if fitted else np.nan
    levels = levels if levels is not None else level_dicts_from_model(model)
    if not fitted:
        # Monte-Carlo σ belong to a fit, not to a calculated model.
        levels = [{k: v for k, v in lv.items() if not k.endswith("_err")} for lv in levels]
        fit_quality = None
    if background is None:
        background = getattr(model, "background", 0.0)
    return {
        "Q": q,
        "intensity_data": intensity,
        "intensity_model": intensity_model,
        "intensity_error": error,
        "residuals": residuals,
        "num_levels": len(levels),
        "background": float(background or 0.0),
        "chi_squared": chi_squared if chi_squared is not None else np.nan,
        "result_kind": "fitted" if fitted else "calculated",
        "levels": levels,
        "slit_length": (float(model.slit_length)
                        if getattr(model, "use_slit_smearing", False) else 0.0),
        "fit_quality": fit_quality or None,
        "timestamp": _dt.now().strftime("%Y-%m-%d %H:%M:%S"),
    }
