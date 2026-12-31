"""Refuse to store a fit after the settings it was computed with have changed.

Review finding 27: *Store in File* wrote the last fit's curve and χ² beside
whatever the controls held at the moment of storing — a typed-in Rg, the
pre-fit values after *Revert*, a new contrast, moved cursors. The file then
held a pair that no calculation produces.

:class:`FitStampMixin` remembers the panel's fit-relevant setup when a fit is
applied (:meth:`_stamp_fit`) and compares it with the current setup when the
user stores (:meth:`_store_blocked_by_edits`). Any difference blocks the store
with a message naming what changed; fitting again (or undoing the edit) clears
it. The comparison uses the panel's own ``_collect_state()`` — the same dict
the file embeds as its setup — minus display-only switches listed in
``_FIT_STAMP_IGNORE`` (dotted names reach into nested dicts), plus whatever
:meth:`_fit_stamp_extra` adds for inputs ``_collect_state`` does not carry
(e.g. a cursor range).

The control API has the same rule for agents (``FIT_STALE``, finding 5).
"""

from __future__ import annotations

import copy
import json
import logging
from typing import Optional

log = logging.getLogger(__name__)


def _strip(state: dict, ignore) -> dict:
    """*state* without the (possibly dotted) keys in *ignore*."""
    out = copy.deepcopy(state)
    for name in ignore:
        parts = name.split(".")
        d = out
        for part in parts[:-1]:
            d = d.get(part) if isinstance(d, dict) else None
            if d is None:
                break
        if isinstance(d, dict):
            d.pop(parts[-1], None)
    return out


def _canonical(value):
    """JSON-comparable form (tuples → lists, numpy scalars → float)."""
    return json.loads(json.dumps(value, sort_keys=True, default=_default))


def _default(obj):
    try:
        return float(obj)
    except (TypeError, ValueError):
        return str(obj)


def _changed_keys(a, b, prefix="") -> list:
    """Top-level-ish description of where two canonical states differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if a.get(k) != b.get(k):
                sub = _changed_keys(a.get(k), b.get(k), f"{prefix}{k}.")
                out.extend(sub or [f"{prefix}{k}"])
        return out
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            if x != y:
                sub = _changed_keys(x, y, f"{prefix}{i + 1}.")
                out.extend(sub or [f"{prefix}{i + 1}"])
        return out
    return [prefix.rstrip(".")] if a != b else []


class FitStampMixin:
    """Mixin for fit panels; see the module docstring."""

    #: State keys that do not affect the fit (display, MC run counts, …).
    _FIT_STAMP_IGNORE: tuple = ()

    def _fit_stamp_extra(self) -> dict:
        """Fit inputs ``_collect_state`` does not carry. Override as needed."""
        return {}

    def _fit_setup_now(self) -> Optional[dict]:
        try:
            state = self._collect_state()
        except Exception:
            log.debug("fit stamp: _collect_state failed", exc_info=True)
            return None
        state = _strip(state, self._FIT_STAMP_IGNORE)
        state["__extra__"] = self._fit_stamp_extra()
        return _canonical(state)

    def _stamp_fit(self) -> None:
        """Call after a fit's values were written into the controls."""
        self._fit_stamp = self._fit_setup_now()

    def _clear_fit_stamp(self) -> None:
        self._fit_stamp = None

    def _fit_edits_since_fit(self) -> list:
        """Names of settings changed since the stamped fit ([] = unchanged)."""
        stamp = getattr(self, "_fit_stamp", None)
        if stamp is None:
            return []
        now = self._fit_setup_now()
        if now is None or now == stamp:
            return []
        return _changed_keys(stamp, now) or ["settings"]

    def _store_blocked_by_edits(self) -> bool:
        """True (and the user told why) when Store must not write the last fit."""
        changed = self._fit_edits_since_fit()
        if not changed:
            return False
        shown = ", ".join(changed[:6]) + (" …" if len(changed) > 6 else "")
        message = (
            "The settings changed since the last fit, so the stored curve and χ² "
            f"would not belong to them (changed: {shown}).\n\n"
            "Fit again before storing, or undo the change.")
        # During a Series run a modal box would stop the walker until someone
        # clicks it; SeriesHostMixin._tell_user puts it on the status line.
        tell = getattr(self, "_tell_user", None)
        if tell is not None:
            tell("Settings changed since the fit", message)
        else:
            from pyirena.gui._qt import QMessageBox
            QMessageBox.warning(self, "Settings changed since the fit", message)
        status = getattr(self, "status_label", None)
        if status is not None and hasattr(status, "setText"):
            status.setText("Not stored: settings changed since the fit.")
        return True

    def _ask_store_calculated_model(self, path=None, group: str | None = None) -> bool:
        """Ask whether to store the model calculated from the current parameters.

        Used by Modeling and Unified Fit when Store is pressed with no fit
        (on measured data; on a model-data template they store without
        asking). The stored group is marked ``result_kind = "calculated"``
        and its χ² is NaN — see :mod:`pyirena.io.result_kind`.

        Args:
            path: The file Store will write to, if known.
            group: The tool's result group under ``entry/`` (e.g.
                ``"modeling_results"``). When *path* already holds a fit
                there, the question says it will be replaced and the default
                answer is No.
        """
        from pyirena.gui._qt import QMessageBox
        from pyirena.io.result_kind import RESULT_KIND_FITTED, stored_result_kind

        replaces_fit = (group is not None
                        and stored_result_kind(path, group) == RESULT_KIND_FITTED)
        text = ("No fit has been performed yet. Do you want to calculate the model "
                "with the current parameters and store it?\n\n"
                "It is stored as a calculated model (not fitted, χ² undefined).")
        if replaces_fit:
            text += ("\n\nThis file already holds a stored fit; it will be replaced "
                     "(with its χ² and uncertainties).")
        no = QMessageBox.StandardButton.No
        reply = QMessageBox.question(
            self,
            "No Fit Results",
            text,
            QMessageBox.StandardButton.Yes | no,
            no if replaces_fit else QMessageBox.StandardButton.Yes,
        )
        return reply == QMessageBox.StandardButton.Yes
