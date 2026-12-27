"""
pyirena.gui.series.host — what a tool panel needs to be driven by the Series walker.

A fitting panel opts in with three things:

1. inherit :class:`SeriesHostMixin` (first in the bases) and set its class
   attributes: which method is the tool's *Fit* and *Store in File*, and which
   attribute holds the last fit result;
2. call :func:`attach_series_drawer` once at the end of ``__init__``;
3. override a hook only where the panel differs from the defaults (Modeling
   runs its own fit thread, WAXS caches failed fits too, and so on).

**Loading** goes through the panel's own ``DataFileLoaderRow.load_path``, the
same path as *Open…* and drag-and-drop, so the walker has no loading code
per tool.

**Fit success** is judged without hooking each panel's fit code: every panel
clears its result attribute when new data are loaded and sets it only when a
fit succeeds, so "the result attribute holds a *new* object once the panel is
idle" means the fit finished and succeeded. That one rule covers every early
return, error dialog and exception branch.

Design record: ``planning/series-walker/README.md``.
"""

from __future__ import annotations

import copy
import logging
import math
from typing import Optional

from pyirena.gui._qt import QHBoxLayout, QPushButton, QWidget
from pyirena.gui.theme import set_button_role

log = logging.getLogger(__name__)

__all__ = ["SeriesHostMixin", "attach_series_drawer", "result_summary",
           "SERIES_STATE_SECTION", "NOT_CONVERGED_NOTE"]

#: Appended to a file's summary when its fit was accepted (``success``) but
#: the optimiser did not report convergence (``converged`` False, usually the
#: evaluation budget). Such a fit is kept and stored, as the Fit button would
#: (decided 26-12-2026, review 37); the drawer counts them.
NOT_CONVERGED_NOTE = "not converged"

#: StateManager section holding one sub-dict of drawer options per tool.
SERIES_STATE_SECTION = "series"

_TOGGLE_CLOSED = "« Series"
_TOGGLE_OPEN = "» Series"


def _number(result, *names) -> Optional[float]:
    """First finite number found under *names*, as a dict key or an attribute."""
    for name in names:
        if isinstance(result, dict):
            value = result.get(name)
        else:
            value = getattr(result, name, None)
        try:
            value = float(value)
        except (TypeError, ValueError):
            continue
        if math.isfinite(value):
            return value
    return None


def _not_converged(result) -> bool:
    """True when the result says explicitly that the optimiser did not converge."""
    if isinstance(result, dict):
        flag = result.get("converged", True)
    else:
        flag = getattr(result, "converged", True)
    return flag is not None and not bool(flag)


def result_summary(result) -> str:
    """Short text for the file list: reduced χ² when the result has one.

    A fit that was accepted but did not converge gets
    :data:`NOT_CONVERGED_NOTE` appended.
    """
    from pyirena.gui.fmt_utils import eng_fmt

    red = _number(result, "reduced_chi_squared", "reduced_chi2")
    chi = _number(result, "chi_squared", "chi2")
    if red is not None:
        text = f"χ²ᵣ {eng_fmt(red, sig=3)}"
    elif chi is not None:
        text = f"χ² {eng_fmt(chi, sig=3)}"
    else:
        text = "done"
    if _not_converged(result):
        text += f" — {NOT_CONVERGED_NOTE}"
    return text


class SeriesHostMixin:
    """Host protocol of :class:`pyirena.gui.series.controller.SeriesWalker`.

    Not a QObject: it sits in front of ``QWidget`` in the panel's bases and
    only adds methods. Per-panel configuration is in the class attributes.
    """

    #: Key of this tool's options inside the ``series`` state section.
    _series_tool_key: str = ""
    #: Name of the method the tool's own *Fit* button runs.
    _series_fit_method: str = "run_fit"
    #: Name of the *Store in File* method; must return True on success.
    _series_store_method: str = ""
    #: Attribute holding the last successful fit result (cleared on new data).
    _series_result_attr: str = "fit_result"

    # ── host protocol (called by SeriesWalker) ──────────────────────────

    def series_load(self, path: str) -> bool:
        """Load *path* exactly as *Open…* would, without the picker per file."""
        self._series_loading = True
        try:
            # Unattended: a load error goes to the status line (the walker
            # reads the reason there) and text files convert without asking.
            return bool(self.data_loader.load_path(
                path, choose_dataset=self._series_choose_dataset,
                report_error=lambda title, text: self._tell_user(title, text, "critical")))
        finally:
            self._series_loading = False

    def series_fit_start(self):
        """Run the tool's *Fit*; returns the result held before it (the token)."""
        token = getattr(self, self._series_result_attr, None)
        getattr(self, self._series_fit_method)()
        return token

    def series_fit_busy(self) -> bool:
        """True while the fit started by :meth:`series_fit_start` runs."""
        jobs = getattr(self, "_jobs", None)
        return bool(jobs is not None and jobs.busy)

    def series_fit_outcome(self, token):
        """``(ok, message)`` for the fit that just ended."""
        result = getattr(self, self._series_result_attr, None)
        if result is None or result is token or not self._series_result_ok(result):
            return False, self._series_status_text() or "Fit failed."
        return True, result_summary(result)

    def series_store(self):
        """Run *Store in File*; ``(ok, message)``."""
        ok = getattr(self, self._series_store_method)() is True
        if ok:
            return True, ""
        return False, self._series_status_text() or "Store failed."

    def series_has_data(self) -> bool:
        """Whether a dataset is loaded (the snapshot needs its Q range)."""
        return getattr(self, "data", None) is not None

    def series_snapshot(self) -> dict:
        """The panel's full setup, for "start fit from: starting setup"."""
        return copy.deepcopy(self._collect_state())

    def series_restore(self, state: dict) -> None:
        """Apply a snapshot from :meth:`series_snapshot`."""
        self._apply_state(copy.deepcopy(state))

    # ── hooks a panel may override ──────────────────────────────────────

    def _series_result_ok(self, result) -> bool:
        """Whether a new result object is a successful fit.

        Honours the result's own ``success`` flag (a dict key or an
        attribute) so a fit that did not converge is reported as a failure
        and never reaches *Store*: storing it would replace the file's last
        accepted result. A result type without a flag counts as success.
        """
        if isinstance(result, dict):
            return bool(result.get("success", True))
        return bool(getattr(result, "success", True))

    def _series_status_text(self) -> str:
        """The panel's status line, used as the reason for a failure."""
        label = getattr(self, "status_label", None)
        try:
            return label.text() if label is not None else ""
        except RuntimeError:            # widget already deleted
            return ""

    def _series_set_status(self, text: str) -> None:
        """Write *text* where :meth:`_series_status_text` reads it."""
        label = getattr(self, "status_label", None)
        try:
            if label is not None:
                label.setText(text)
        except RuntimeError:            # widget already deleted
            pass

    # ── messages that must not stop an unattended run ───────────────────

    def series_run_active(self) -> bool:
        """True while the Series walker is working through files."""
        return bool(getattr(self, "_series_running", False))

    def _tell_user(self, title: str, text: str, level: str = "warning") -> None:
        """Show a message box, or during a Series run only the status line.

        A modal box inside a fit or store path stopped an unattended Series
        run until someone clicked it (review 37). During a run the text goes
        to the status line instead, which is also where the walker reads the
        reason a file failed, and to the log.

        Args:
            title: Box title (logged with the text during a run).
            text: The message.
            level: ``"information"``, ``"warning"`` or ``"critical"``.
        """
        if self.series_run_active():
            log.info("%s: %s", title, text)
            self._series_set_status(text.replace("\n", " ").strip())
            return
        from pyirena.gui._qt import QMessageBox

        show = {"information": QMessageBox.information,
                "critical": QMessageBox.critical}.get(level, QMessageBox.warning)
        show(self, title, text)

    # ── helpers ─────────────────────────────────────────────────────────

    def _series_choose_dataset(self, parent, filename, datasets):
        """Ask once per series which dataset of a multi-dataset file to use.

        The choice (the dataset's HDF5 path) is reused for every later file
        that has a dataset at the same path; a file without one asks again.
        """
        from pyirena.gui.data_loading import prompt_dataset_choice

        remembered = getattr(self, "_series_dataset_path", None)
        if remembered and any(d.get("path") == remembered for d in datasets):
            return remembered
        chosen = prompt_dataset_choice(parent, filename, datasets)
        if chosen:
            self._series_dataset_path = chosen
        return chosen

    def _series_forget_dataset_choice(self) -> None:
        self._series_dataset_path = None

    def series_state_manager(self):
        """The panel's own StateManager (attribute names differ per panel)."""
        from pyirena.state.state_manager import StateManager

        for name in ("state_manager", "_state", "_state_mgr"):
            sm = getattr(self, name, None)
            if isinstance(sm, StateManager):
                return sm
        return None

    def set_series_files(self, folder: str, names, sort_index: Optional[int] = None) -> None:
        """List *folder* in the Series drawer with *names* selected.

        Called by the Data Selector when it opens the tool, so the drawer
        shows the files selected there, sorted the way the Data Selector
        sorts them (*sort_index*, an index into ``core.file_sorting``).

        With more than one file the drawer is opened too: a selection
        handed to a closed drawer is invisible, and the user would not know
        it is there. With one file the drawer is left as the user had it.
        """
        drawer = getattr(self, "_series_drawer", None)
        if drawer is None:
            return
        names = list(names)
        drawer.set_files(folder, names, sort_index=sort_index)
        toggle = getattr(self, "_series_toggle", None)
        if len(names) > 1 and toggle is not None and not toggle.isChecked():
            toggle.setChecked(True)


def attach_series_drawer(panel, splitter) -> QWidget:
    """Put a (hidden) Series drawer at the left of *panel* and a toggle on its loader row.

    The drawer sits *beside* the panel's main splitter, not inside it, so the
    splitter keeps its two panes and the pane widths saved by
    ``window_state`` still restore. Opening the drawer widens the window by
    the drawer's width when the screen allows; closing it gives that back.

    Args:
        panel: A panel using :class:`SeriesHostMixin`, with a ``data_loader``.
        splitter: The panel's main horizontal splitter, already in its layout.

    Returns:
        The drawer widget.
    """
    from pyirena.gui.series.drawer import SeriesDrawer

    layout = splitter.parentWidget().layout() if splitter.parentWidget() else None
    if layout is None:
        raise RuntimeError("attach_series_drawer: the splitter must already be in a layout")

    container = QWidget(panel)
    row = QHBoxLayout(container)
    row.setContentsMargins(0, 0, 0, 0)
    row.setSpacing(4)
    item = layout.replaceWidget(splitter, container)
    if item is None:
        raise RuntimeError("attach_series_drawer: splitter not found in its parent layout")
    del item                     # the old layout item; the splitter is re-parented below

    drawer = SeriesDrawer(panel, container)
    drawer.setVisible(False)
    row.addWidget(drawer)
    row.addWidget(splitter, 1)

    toggle = QPushButton(_TOGGLE_CLOSED)
    toggle.setCheckable(True)
    toggle.setToolTip(
        "Series: step this tool through a folder of data files.\n"
        "Click a file to load it (optionally fit and store it), or run a\n"
        "selection with a delay while you watch the fits. Like Irena's\n"
        "Scripting Tool, but the tool stays open and visible.")
    set_button_role(toggle, "tool", "small")
    panel.data_loader.add_widget(toggle)

    resize = {"on": True}

    def _toggled(on: bool) -> None:
        _show_drawer(panel, drawer, on, resize_window=resize["on"])
        toggle.setText(_TOGGLE_OPEN if on else _TOGGLE_CLOSED)
        drawer.remember("open", bool(on))

    toggle.toggled.connect(_toggled)
    panel._series_drawer = drawer
    panel._series_toggle = toggle

    if drawer.option("open", False):
        # Reopened as the user left it. The window geometry restored a moment
        # ago was saved with the drawer open, so do not widen it again (it
        # would grow by one drawer width per launch).
        resize["on"] = False
        toggle.setChecked(True)
        resize["on"] = True
        # That geometry includes the drawer, so closing it gives its width
        # back; otherwise each open/close/quit cycle would add a drawer width.
        drawer._widened_by = drawer.sizeHint().width() + 4
    return drawer


def _show_drawer(panel, drawer, on: bool, resize_window: bool = True) -> None:
    """Show or hide the drawer, widening or narrowing the window to fit."""
    # isHidden(), not isVisible(): the window itself may not be shown yet.
    if drawer.isHidden() == (not on):
        return
    width = drawer.sizeHint().width() + 4
    window = panel.window()
    old_w = window.width() if window is not None else 0
    drawer.setVisible(on)
    if not resize_window:
        return
    if window is None or window.isMaximized() or window.isFullScreen():
        return
    if on:
        new_w = old_w + width
        screen = window.screen() if hasattr(window, "screen") else None
        if screen is not None:
            new_w = min(new_w, screen.availableGeometry().width())
        window.resize(new_w, window.height())
        # Remember what was actually added (the screen may not have room), so
        # closing gives back exactly that and never shrinks the window below
        # the size it had before the drawer opened.
        drawer._widened_by = max(0, window.width() - old_w)
    else:
        give_back = getattr(drawer, "_widened_by", 0)
        drawer._widened_by = 0
        if give_back:
            window.resize(max(window.minimumWidth(), window.width() - give_back),
                          window.height())
