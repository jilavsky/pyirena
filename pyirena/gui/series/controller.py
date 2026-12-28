"""
pyirena.gui.series.controller — the Series walker's state machine (no widgets).

Steps one analysis-tool panel through a list of data files: for each file,
optionally restore a starting setup, load the file, optionally fit it and
optionally store the result. The panel's graphs update as it goes, so the
user can watch every fit. This is pyIrena's version of Irena's Scripting
Tool. Design and decisions: ``planning/series-walker/README.md``.

The walker never blocks the GUI thread and never pumps the event loop. Each
step is scheduled with ``QTimer.singleShot``, and a running fit, which is on
the panel's own worker thread, is watched with a short polling timer until
the panel reports it is idle. This one rule covers every way a panel's fit
can end (success, failure, an early return before any job started, an
exception) without threading a callback through each panel's fit code.

The panel is reached only through the small host protocol below,
implemented by :class:`pyirena.gui.series.host.SeriesHostMixin`:

=============================  ==============================================
``series_load(path)``          load *path* into the tool → bool
``series_fit_start()``         start the tool's own fit → token
``series_fit_busy()``          True while that fit is still running
``series_fit_outcome(token)``  ``(ok, message)`` once it is idle
``series_store()``             Store in File → ``(ok, message)``
``series_restore(state)``      apply a starting-setup snapshot
=============================  ==============================================

Stop takes effect between steps: a fit already running finishes first,
because scipy's optimisers cannot be interrupted (the same limit as
:class:`pyirena.gui.fit_worker.FitJobRunner`).
"""

from __future__ import annotations

import logging
from typing import Optional, Sequence

from pyirena.gui._qt import QObject, QTimer, Signal

log = logging.getLogger(__name__)

__all__ = ["ACTIONS", "ACTION_LABELS", "SeriesWalker"]

#: What one click (or one file of a run) does, in increasing reach.
ACTIONS = ("load", "fit", "fit_store")

ACTION_LABELS = {
    "load": "Load",
    "fit": "Load + Fit",
    "fit_store": "Load + Fit + Store",
}


class SeriesWalker(QObject):
    """Run load / fit / store on a list of files through a host panel.

    Args:
        host: The panel, implementing the host protocol (see module docstring).
        parent: Qt parent (normally the drawer).
        poll_ms: How often to check whether a running fit has finished.

    Signals:
        file_started(path): A file's steps begin.
        file_finished(path, ok, message): A file's steps ended. *message* is a
            short summary on success (e.g. ``"χ²ᵣ 1.07"``) or the reason for a
            failure.
        run_finished(n_ok, n_failed, stopped): The run ended. *stopped* is True
            when files were left unprocessed, by Stop or by pausing on a
            failure.
        busy_changed(busy): The walker started or became idle.
    """

    file_started = Signal(str)
    file_finished = Signal(str, bool, str)
    run_finished = Signal(int, int, bool)
    busy_changed = Signal(bool)

    def __init__(self, host, parent=None, poll_ms: int = 50):
        super().__init__(parent)
        self._host = host
        self._poll_ms = int(poll_ms)
        self._queue: list[str] = []
        self._action = "load"
        self._reset_state: Optional[dict] = None
        self._delay_ms = 0
        self._continue_on_failure = False
        self._busy = False
        self._stop_requested = False
        self._current: Optional[str] = None
        self._fit_token = None
        self._n_ok = 0
        self._n_failed = 0

        self._poll_timer = QTimer(self)
        self._poll_timer.setInterval(self._poll_ms)
        self._poll_timer.timeout.connect(self._poll_fit)

        self._delay_timer = QTimer(self)
        self._delay_timer.setSingleShot(True)
        self._delay_timer.timeout.connect(self._next_file)

    # ── state ────────────────────────────────────────────────────────────

    @property
    def busy(self) -> bool:
        """True from :meth:`run` until ``run_finished`` has been emitted."""
        return self._busy

    @property
    def current_path(self) -> Optional[str]:
        """The file being worked on, or None."""
        return self._current

    # ── control ──────────────────────────────────────────────────────────

    def run(self, paths: Sequence[str], action: str = "load", *,
            reset_state: Optional[dict] = None, delay_s: float = 0.0,
            continue_on_failure: bool = False) -> bool:
        """Start working through *paths* in order.

        Args:
            paths: Data files, in the order to process them.
            action: ``"load"``, ``"fit"`` or ``"fit_store"`` (see ``ACTIONS``).
            reset_state: When given, applied to the panel before every file
                ("start fit from: starting setup"). ``None`` chains: each fit
                starts from the previous result.
            delay_s: Pause between files, in seconds.
            continue_on_failure: Go on to the next file after a failure
                instead of pausing the run.

        Returns:
            False when a run is already in progress, *paths* is empty, or the
            tool's own fit / Monte Carlo is still running — loading a file
            then would let that job's result land on the new file (#26).
        """
        if self._busy or not paths:
            return False
        try:
            if self._host.series_fit_busy():
                return False
        except Exception:
            log.debug("series_fit_busy check failed", exc_info=True)
        if action not in ACTIONS:
            raise ValueError(f"unknown action {action!r}; use one of {ACTIONS}")
        self._queue = [str(p) for p in paths]
        self._action = action
        self._reset_state = reset_state
        self._delay_ms = max(0, int(round(float(delay_s) * 1000)))
        self._continue_on_failure = bool(continue_on_failure)
        self._stop_requested = False
        self._n_ok = self._n_failed = 0
        self._set_busy(True)
        QTimer.singleShot(0, self._next_file)
        return True

    def stop(self) -> None:
        """Stop after the current step. A pending delay is cut short at once."""
        if not self._busy:
            return
        self._stop_requested = True
        if self._delay_timer.isActive():
            self._delay_timer.stop()
            self._end_run()

    def abort(self) -> None:
        """End the run now, without waiting for a running fit.

        For when the tool window closes: the panel joins its fit thread and
        drops the fit's callbacks, so the fit would never be seen to finish.
        """
        if not self._busy:
            return
        self._stop_requested = True
        self._end_run()

    # ── the steps ────────────────────────────────────────────────────────

    def _next_file(self) -> None:
        if self._stop_requested or not self._queue:
            self._end_run()
            return
        path = self._queue.pop(0)
        self._current = path
        self.file_started.emit(path)

        if self._reset_state is not None:
            try:
                self._host.series_restore(self._reset_state)
            except Exception as exc:
                log.exception("Series: restoring the starting setup failed")
                self._finish_file(False, f"Could not restore the starting setup: {exc}")
                return

        try:
            loaded = bool(self._host.series_load(path))
        except Exception as exc:
            log.exception("Series: loading %s failed", path)
            loaded, why = False, str(exc)
        else:
            why = "Could not load the file."
        if not loaded:
            self._finish_file(False, why)
            return

        if self._action == "load":
            self._finish_file(True, "")
            return

        try:
            self._fit_token = self._host.series_fit_start()
        except Exception as exc:
            log.exception("Series: starting the fit failed")
            self._finish_file(False, f"Fit could not start: {exc}")
            return
        self._poll_timer.start()
        # Check at once too: a fit that returned early (no job) is idle now.
        self._poll_fit()

    def _poll_fit(self) -> None:
        try:
            if self._host.series_fit_busy():
                return
        except Exception:
            log.exception("Series: checking the fit state failed")
        self._poll_timer.stop()
        try:
            ok, message = self._host.series_fit_outcome(self._fit_token)
        except Exception as exc:
            log.exception("Series: reading the fit outcome failed")
            ok, message = False, str(exc)
        self._fit_token = None
        if not ok or self._action == "fit":
            self._finish_file(ok, message)
            return

        try:
            stored, store_msg = self._host.series_store()
        except Exception as exc:
            log.exception("Series: storing failed")
            stored, store_msg = False, f"Store failed: {exc}"
        self._finish_file(stored, message if stored else store_msg)

    def _finish_file(self, ok: bool, message: str) -> None:
        path = self._current or ""
        if ok:
            self._n_ok += 1
        else:
            self._n_failed += 1
        self.file_finished.emit(path, bool(ok), message or "")

        if not ok and not self._continue_on_failure:
            self._stop_requested = True      # pause the run on a failure
        if self._stop_requested or not self._queue:
            self._end_run()
            return
        if self._delay_ms > 0:
            self._delay_timer.start(self._delay_ms)
        else:
            QTimer.singleShot(0, self._next_file)

    def _end_run(self) -> None:
        if not self._busy:
            return
        self._poll_timer.stop()
        self._delay_timer.stop()
        stopped = bool(self._queue)          # files left unprocessed
        self._queue = []
        self._current = None
        self._set_busy(False)
        self.run_finished.emit(self._n_ok, self._n_failed, stopped)

    def _set_busy(self, busy: bool) -> None:
        if self._busy != busy:
            self._busy = busy
            # Tells the panel to put messages on its status line instead of
            # in modal boxes while files are processed (review 37).
            try:
                self._host._series_running = busy
            except Exception:
                log.debug("Series: could not flag the host", exc_info=True)
            self.busy_changed.emit(busy)
