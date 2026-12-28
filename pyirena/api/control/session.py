"""In-memory session registry for the pyirena control API.

A Session holds one loaded dataset and its associated fitting state.
Sessions live for the lifetime of the calling process — there is no
persistence across restarts.
"""
from __future__ import annotations

import hashlib
import json
import uuid
from dataclasses import dataclass, field
from typing import Any, Dict, Optional

import numpy as np


@dataclass
class Session:
    session_id: str
    # None for a session created from arrays (open_dataset_from_data): there
    # is no file behind it, so save_* needs an explicit output_path and the
    # summaries report the file as null rather than inventing a name.
    file_path: Optional[str]
    q: np.ndarray
    intensity: np.ndarray
    error: Optional[np.ndarray]
    label: str = ""

    # Q resolution, when the caller supplied it. Stored for provenance and
    # for future resolution smearing; no fitting tool reads it yet.
    dq: Optional[np.ndarray] = None

    # Model state
    model_name: Optional[str] = None
    model: Optional[Any] = None   # UnifiedFitModel | ... depending on model_name

    # Q-range restriction (None = use full data range)
    fit_q_min: Optional[float] = None
    fit_q_max: Optional[float] = None

    # Slit smearing: is_slit_smeared reflects the loaded data; slit_length (1/Å)
    # is applied to the model when a model is created for this session.
    is_slit_smeared: bool = False
    slit_length: float = 0.0

    # σ for points whose uncertainty is <= 0, as a fraction of |I| (the
    # shared data rule, core/fit_data.py). open_dataset_from_data takes it
    # from its error_fraction argument; 5 % otherwise.
    error_fraction: float = 0.05

    # Backing store for the last_fit_result / last_uncertainty properties
    # below; use the properties, never these.
    _fit_result: Optional[Any] = field(default=None, repr=False)
    _fit_signature: Optional[str] = field(default=None, repr=False)
    _uncertainty: Optional[dict] = field(default=None, repr=False)
    _fit_data: Optional[Any] = field(default=None, repr=False)

    # Last fit output. A plain dict for most tools, but Modeling and the
    # Carbon model store their own result dataclass here, so anything
    # reading it must handle both.
    #
    # A fit belongs to the settings it was computed with. When it is stored,
    # a fingerprint of those settings is taken (fit_signature: the model's
    # to_dict(), the fit Q range, the session's data rule, held parameters).
    # Any later change -- a parameter value, a bound, a fixed flag, a level
    # option, the Q range -- makes the stored fit stale, and it then reads as
    # None everywhere: export, save, quality, residuals, uncertainties. Saving
    # or exporting a curve, χ² or residuals that were never fitted together
    # is therefore impossible, whichever tool or setter made the change
    # (2026 year-end review #5). The stale result is kept in _fit_result
    # only so the error message can say "changed since the fit".
    @property
    def last_fit_result(self) -> Optional[Any]:
        if self._fit_result is None:
            return None
        if self._fit_signature is not None and self._fit_signature != fit_signature(self):
            return None
        return self._fit_result

    @last_fit_result.setter
    def last_fit_result(self, value: Optional[Any]) -> None:
        self._fit_result = value
        self._fit_signature = fit_signature(self) if value is not None else None
        self._fit_data = None          # the run sets it after the result
        if value is None:
            self._uncertainty = None

    # The prepared arrays the last fit ran on (core.fit_data.FitArrays: q,
    # intensity, error after the shared point rule and the Q range), set by
    # each run_*_fit right after last_fit_result. Read by the shared quality
    # tools (api/control/common.py). Goes stale with the fit it belongs to.
    @property
    def last_fit_data(self) -> Optional[Any]:
        if self.last_fit_result is None:
            return None
        return self._fit_data

    @last_fit_data.setter
    def last_fit_data(self, value: Optional[Any]) -> None:
        self._fit_data = value

    @property
    def fit_is_stale(self) -> bool:
        """True when a fit was stored but the settings have changed since."""
        return self._fit_result is not None and self.last_fit_result is None

    # Monte-Carlo uncertainty block for last_fit_result (see
    # api/control/uncertainty.py), or None when none was computed. Every
    # run_*_fit resets it, so an uncertainty never outlives its fit, and it
    # goes stale together with the fit it belongs to.
    @property
    def last_uncertainty(self) -> Optional[dict]:
        if self._uncertainty is None or self.last_fit_result is None:
            return None
        return self._uncertainty

    @last_uncertainty.setter
    def last_uncertainty(self, value: Optional[dict]) -> None:
        self._uncertainty = value


def fit_signature(session: Session) -> Optional[str]:
    """Fingerprint of everything a stored fit depends on, or None if unknown.

    The model's ``to_dict()`` (parameter values, bounds, fit flags, options,
    slit smearing), the selected tool, the points inside the fit Q range,
    the error fraction
    used for points without a valid σ, and the Simple Fits held-parameter
    set, which is session state rather than model state. None when the model
    cannot serialise itself; a fit is then never reported stale.
    """
    model = session.model
    try:
        model_state = model.to_dict() if model is not None else None
    except Exception:
        return None
    held = getattr(session, "_simple_fixed", None)
    # The points the range selects, not the two numbers: a range clamped to
    # the data edge selects the same points as no range at all.
    mask = fit_mask(session)
    state = {
        "tool": session.model_name,
        "model": model_state,
        "fit_points": hashlib.sha1(np.packbits(mask).tobytes()).hexdigest()
                      + f":{mask.size}",
        "error_fraction": session.error_fraction,
        "held": sorted(held) if held else [],
    }
    try:
        text = json.dumps(state, sort_keys=True, default=repr)
    except Exception:
        return None
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


_SESSIONS: Dict[str, Session] = {}


def create_session(
    file_path: Optional[str],
    q: np.ndarray,
    intensity: np.ndarray,
    error: Optional[np.ndarray] = None,
    label: str = "",
    is_slit_smeared: bool = False,
    slit_length: float = 0.0,
    dq: Optional[np.ndarray] = None,
) -> Session:
    sid = str(uuid.uuid4())[:8]
    session = Session(
        session_id=sid,
        file_path=file_path,
        q=np.asarray(q, dtype=float),
        intensity=np.asarray(intensity, dtype=float),
        error=np.asarray(error, dtype=float) if error is not None else None,
        label=label,
        dq=np.asarray(dq, dtype=float) if dq is not None else None,
        is_slit_smeared=is_slit_smeared,
        slit_length=slit_length,
    )
    _SESSIONS[sid] = session
    return session


def get_session(session_id: str) -> Optional[Session]:
    return _SESSIONS.get(session_id)


def drop_session(session_id: str) -> bool:
    return _SESSIONS.pop(session_id, None) is not None


def all_sessions() -> list[Session]:
    return list(_SESSIONS.values())


def fit_mask(session: Session) -> np.ndarray:
    """Boolean mask selecting the Q points used for fitting."""
    mask = np.ones(len(session.q), dtype=bool)
    if session.fit_q_min is not None:
        mask &= session.q >= session.fit_q_min
    if session.fit_q_max is not None:
        mask &= session.q <= session.fit_q_max
    return mask
