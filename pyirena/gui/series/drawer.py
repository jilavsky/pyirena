"""
pyirena.gui.series.drawer — the Series drawer at the left of a tool window.

A folder's data files, listed with the same filter and sort rules as the Data
Selector, plus what a click does (Load / Load + Fit / Load + Fit + Store),
where each fit starts from (previous result / starting setup), Prev / Next,
and a timed run over the selected files. The work is done by
:class:`pyirena.gui.series.controller.SeriesWalker`; this module is only the
widget. Design record: ``planning/series-walker/README.md``.
"""

from __future__ import annotations

import logging
import os
import time
from pathlib import Path
from typing import List, Optional

from pyirena._docs import docs_url
from pyirena.core.file_sorting import DEFAULT_SORT_INDEX, SORT_LABELS, SORT_TOOLTIP, sort_names
from pyirena.core.file_types import extensions_for, files_with_extensions
from pyirena.gui._qt import (
    QAbstractItemView,
    QApplication,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDesktopServices,
    QDoubleSpinBox,
    QEvent,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QRadioButton,
    Qt,
    QUrl,
    QVBoxLayout,
    QWidget,
)
from pyirena.gui.file_drop import enable_file_drop
from pyirena.gui.file_filter import FILTER_PLACEHOLDER, FILTER_TOOLTIP, make_file_matcher
from pyirena.gui.series.controller import ACTION_LABELS, ACTIONS, SeriesWalker
from pyirena.gui.series.host import NOT_CONVERGED_NOTE, SERIES_STATE_SECTION
from pyirena.gui.theme import muted_css, set_button_role

log = logging.getLogger(__name__)

__all__ = ["SeriesDrawer"]

#: File-type dropdown: label → extensions (from the one table in core/file_types).
_HDF5 = tuple(extensions_for("HDF5 Nexus"))
_TEXT = tuple(extensions_for("Text (.dat/.txt/.csv)"))
FILE_TYPE_CHOICES = [
    ("HDF5 files", _HDF5),
    ("Text files (.dat/.txt/.csv)", _TEXT),
    ("All supported", _HDF5 + _TEXT),
]

_NAME_ROLE = Qt.ItemDataRole.UserRole
_STATUS_MARK = {None: "   ", "running": "▶ ", True: "✓ ", False: "✗ "}

#: Width the drawer asks for; the tool keeps the rest of the window.
DRAWER_WIDTH = 270


class SeriesDrawer(QWidget):
    """The Series drawer for one tool panel.

    Args:
        panel: The host panel (uses :class:`~pyirena.gui.series.host.SeriesHostMixin`).
        parent: Qt parent.
    """

    def __init__(self, panel, parent=None):
        super().__init__(parent)
        self._panel = panel
        self._folder = ""
        self._status: dict[str, tuple[Optional[bool] | str, str]] = {}
        self._start_state: Optional[dict] = None
        self._walker = SeriesWalker(panel, parent=self)
        self._walker.file_started.connect(self._on_file_started)
        self._walker.file_finished.connect(self._on_file_finished)
        self._walker.run_finished.connect(self._on_run_finished)
        self._walker.busy_changed.connect(self._on_busy_changed)
        self._run_is_batch = False
        self._n_not_converged = 0      # accepted fits of this run that did not converge

        self.setFixedWidth(DRAWER_WIDTH)
        self._build()
        self._restore_options()
        # Closing the tool ends a run: a pending delay must not load the next
        # file into a closed window. No change to the panel's closeEvent.
        panel.installEventFilter(self)

    def eventFilter(self, obj, event):  # noqa: N802 (Qt override)
        if obj is self._panel and event.type() == QEvent.Type.Close:
            self._walker.abort()
        return False

    # ── persistence ──────────────────────────────────────────────────────

    def _tool_key(self) -> str:
        return getattr(self._panel, "_series_tool_key", "") or type(self._panel).__name__

    def option(self, key: str, default=None):
        """A remembered drawer option for this tool."""
        sm = self._panel.series_state_manager()
        if sm is None:
            return default
        section = sm.get(SERIES_STATE_SECTION, self._tool_key(), {}) or {}
        return section.get(key, default)

    def remember(self, key: str, value) -> None:
        """Remember a drawer option.

        Written into the panel's own StateManager (so the panel's save on
        close keeps it) *and* straight to disk through a freshly loaded
        manager, so the option survives even if the panel is never saved.
        (``StateManager.save`` writes only the values a manager changed, so
        neither save can put stale settings of another tool back.)
        """
        from pyirena.state.state_manager import StateManager

        tool = self._tool_key()
        sm = self._panel.series_state_manager()
        if sm is not None:
            section = dict(sm.get(SERIES_STATE_SECTION, tool, {}) or {})
            section[key] = value
            sm.set(SERIES_STATE_SECTION, tool, section)
        try:
            disk = StateManager()
            section = dict(disk.get(SERIES_STATE_SECTION, tool, {}) or {})
            section[key] = value
            disk.set(SERIES_STATE_SECTION, tool, section)
            disk.save()
        except Exception:
            log.debug("Series: could not save drawer option %s", key, exc_info=True)

    def _data_selector_option(self, key: str, default=None):
        sm = self._panel.series_state_manager()
        if sm is None:
            return default
        return sm.get("data_selector", key, default)

    # ── layout ───────────────────────────────────────────────────────────

    def _build(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.setSpacing(4)

        hrow = QHBoxLayout()
        title = QLabel("<b>Series</b>")
        title.setToolTip(
            "Step this tool through the files of a folder.\n"
            "Click a file to run the selected action on it, use Prev / Next,\n"
            "or select several files and press Run selected.")
        hrow.addWidget(title)
        hrow.addStretch(1)
        help_btn = QPushButton("? Help")
        set_button_role(help_btn, "help", "small")
        help_btn.setToolTip("Open the Series drawer guide in the web browser.")
        help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("series"))))
        hrow.addWidget(help_btn)
        lay.addLayout(hrow)

        # Folder
        frow = QHBoxLayout()
        self.folder_edit = QLineEdit()
        self.folder_edit.setReadOnly(True)
        self.folder_edit.setPlaceholderText("(no folder)")
        frow.addWidget(self.folder_edit, 1)
        self.folder_btn = QPushButton("Folder…")
        self.folder_btn.setToolTip("Choose the folder to list. You can also drop a folder here.")
        self.folder_btn.clicked.connect(self._choose_folder)
        frow.addWidget(self.folder_btn)
        lay.addLayout(frow)

        # Type + refresh
        trow = QHBoxLayout()
        self.type_combo = QComboBox()
        for label, _exts in FILE_TYPE_CHOICES:
            self.type_combo.addItem(label)
        self.type_combo.currentIndexChanged.connect(self._on_type_changed)
        trow.addWidget(self.type_combo, 1)
        self.refresh_btn = QPushButton("Refresh")
        self.refresh_btn.setToolTip("List the folder again (new files, changed status).")
        self.refresh_btn.clicked.connect(self.refresh)
        trow.addWidget(self.refresh_btn)
        lay.addLayout(trow)

        # Filter + sort, the Data Selector's rules
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText(FILTER_PLACEHOLDER)
        self.filter_edit.setToolTip(FILTER_TOOLTIP)
        self.filter_edit.textChanged.connect(self._apply_filter)
        self.filter_edit.editingFinished.connect(
            lambda: self.remember("filter", self.filter_edit.text()))
        lay.addWidget(self.filter_edit)
        self.sort_combo = QComboBox()
        self.sort_combo.addItems(SORT_LABELS)
        self.sort_combo.setToolTip(SORT_TOOLTIP)
        self.sort_combo.currentIndexChanged.connect(self._on_sort_changed)
        lay.addWidget(self.sort_combo)

        # File list
        self.file_list = QListWidget()
        self.file_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.file_list.setToolTip(
            "Click a file to run the action below on it.\n"
            "Shift/Ctrl-click selects several files for Run selected.\n"
            "↑/↓ then Enter works too.")
        self.file_list.itemClicked.connect(self._on_item_clicked)
        self.file_list.itemActivated.connect(self._on_item_activated)
        lay.addWidget(self.file_list, 1)

        # What a click does
        act_box = QGroupBox("On click")
        act_lay = QVBoxLayout(act_box)
        act_lay.setContentsMargins(6, 2, 6, 2)
        act_lay.setSpacing(0)
        self.action_group = QButtonGroup(self)
        self._action_buttons = {}
        for i, action in enumerate(ACTIONS):
            rb = QRadioButton(ACTION_LABELS[action])
            self.action_group.addButton(rb, i)
            act_lay.addWidget(rb)
            self._action_buttons[action] = rb
        self._action_buttons["fit_store"].setToolTip(
            "Writes this tool's results into each data file (as Store in File does),\n"
            "replacing results the file already holds for this tool.")
        self.action_group.idToggled.connect(self._on_action_toggled)
        lay.addWidget(act_box)

        # Where each fit starts
        start_box = QGroupBox("Start each fit from")
        start_lay = QVBoxLayout(start_box)
        start_lay.setContentsMargins(6, 2, 6, 2)
        start_lay.setSpacing(0)
        self.start_group = QButtonGroup(self)
        self.start_previous_rb = QRadioButton("previous result")
        self.start_previous_rb.setToolTip(
            "Each fit starts from the parameters on screen, i.e. the previous\n"
            "file's result. This is what happens when you fit by hand.")
        self.start_setup_rb = QRadioButton("starting setup")
        self.start_setup_rb.setToolTip(
            "Before each file, the tool is reset to the setup remembered when\n"
            "you chose this (or pressed Remember current), so every file is\n"
            "fitted from the same start.")
        self.start_group.addButton(self.start_previous_rb, 0)
        self.start_group.addButton(self.start_setup_rb, 1)
        start_lay.addWidget(self.start_previous_rb)
        srow = QHBoxLayout()
        srow.addWidget(self.start_setup_rb)
        self.remember_setup_btn = QPushButton("Remember current")
        self.remember_setup_btn.setToolTip("Take the tool's current setup as the starting setup.")
        set_button_role(self.remember_setup_btn, "setup", "small")
        self.remember_setup_btn.clicked.connect(self._take_start_state)
        srow.addWidget(self.remember_setup_btn)
        start_lay.addLayout(srow)
        self.start_info = QLabel("")
        self.start_info.setStyleSheet(muted_css())
        start_lay.addWidget(self.start_info)
        self.start_group.idToggled.connect(self._on_start_toggled)
        lay.addWidget(start_box)

        # Prev / Next
        nrow = QHBoxLayout()
        self.prev_btn = QPushButton("◀ Prev")
        self.prev_btn.setToolTip("Run the action on the file above the current one.")
        self.prev_btn.clicked.connect(lambda: self._step(-1))
        self.next_btn = QPushButton("Next ▶")
        self.next_btn.setToolTip("Run the action on the file below the current one.")
        self.next_btn.clicked.connect(lambda: self._step(+1))
        nrow.addWidget(self.prev_btn)
        nrow.addWidget(self.next_btn)
        lay.addLayout(nrow)

        # Timed run
        rrow = QHBoxLayout()
        rrow.addWidget(QLabel("Delay"))
        self.delay_spin = QDoubleSpinBox()
        self.delay_spin.setRange(0.0, 600.0)
        self.delay_spin.setSingleStep(0.5)
        self.delay_spin.setDecimals(1)
        self.delay_spin.setSuffix(" s")
        self.delay_spin.setToolTip("Pause between files during Run selected, to look at each fit.")
        self.delay_spin.valueChanged.connect(lambda v: self.remember("delay_s", float(v)))
        rrow.addWidget(self.delay_spin)
        rrow.addStretch(1)
        lay.addLayout(rrow)
        self.continue_check = QCheckBox("Continue after a failed file")
        self.continue_check.setToolTip(
            "Unchecked: a run pauses at the first file that fails to load, fit\n"
            "or store, so you can fix the setup and run the rest.")
        self.continue_check.toggled.connect(lambda v: self.remember("continue_on_failure", bool(v)))
        lay.addWidget(self.continue_check)
        self.run_btn = QPushButton("Run selected ▶▶")
        self.run_btn.setMinimumHeight(26)
        self.run_btn.clicked.connect(self._on_run_clicked)
        lay.addWidget(self.run_btn)

        self.status_label = QLabel("")
        self.status_label.setWordWrap(True)
        self.status_label.setStyleSheet(muted_css())
        lay.addWidget(self.status_label)

        enable_file_drop(self, self._on_files_dropped)

    def _restore_options(self) -> None:
        self.type_combo.blockSignals(True)
        self.type_combo.setCurrentIndex(
            max(0, min(int(self.option("file_type", 0) or 0), len(FILE_TYPE_CHOICES) - 1)))
        self.type_combo.blockSignals(False)
        sort_default = self._data_selector_option("sort_index", DEFAULT_SORT_INDEX)
        self.sort_combo.blockSignals(True)
        self.sort_combo.setCurrentIndex(
            max(0, min(int(self.option("sort_index", sort_default) or 0), len(SORT_LABELS) - 1)))
        self.sort_combo.blockSignals(False)
        self.filter_edit.blockSignals(True)
        self.filter_edit.setText(str(self.option("filter", "") or ""))
        self.filter_edit.blockSignals(False)

        action = self.option("action", "load")
        self.action_group.blockSignals(True)
        self._action_buttons.get(action, self._action_buttons["load"]).setChecked(True)
        self.action_group.blockSignals(False)
        # The starting setup is not kept between sessions, so always start
        # from "previous result".
        self.start_group.blockSignals(True)
        self.start_previous_rb.setChecked(True)
        self.start_group.blockSignals(False)
        self.delay_spin.blockSignals(True)
        self.delay_spin.setValue(float(self.option("delay_s", 1.0) or 0.0))
        self.delay_spin.blockSignals(False)
        self.continue_check.blockSignals(True)
        self.continue_check.setChecked(bool(self.option("continue_on_failure", False)))
        self.continue_check.blockSignals(False)
        self._style_run_button()
        self._update_start_info()

        folder = self.option("folder", "") or self._data_selector_option("last_folder", "")
        if folder and os.path.isdir(folder):
            self.set_folder(folder, remember=False)

    # ── folder and list ──────────────────────────────────────────────────

    def set_folder(self, folder: str, remember: bool = True) -> None:
        """List *folder* in the drawer."""
        if folder != self._folder:
            self._status.clear()
            self._panel._series_forget_dataset_choice()
        self._folder = folder or ""
        self.folder_edit.setText(self._folder)
        self.folder_edit.setToolTip(self._folder)
        if remember:
            self.remember("folder", self._folder)
        self.refresh()

    def set_files(self, folder: str, names: List[str], sort_index: Optional[int] = None) -> None:
        """List *folder* and select *names* in it (the Data Selector hand-off)."""
        if sort_index is not None and 0 <= int(sort_index) < len(SORT_LABELS):
            self.sort_combo.blockSignals(True)
            self.sort_combo.setCurrentIndex(int(sort_index))
            self.sort_combo.blockSignals(False)
        wanted = set(names)
        # Show every file that was sent: widen the file type if one is not listed.
        exts = FILE_TYPE_CHOICES[self.type_combo.currentIndex()][1]
        if any(Path(n).suffix.lower() not in exts for n in wanted):
            self.type_combo.blockSignals(True)
            self.type_combo.setCurrentIndex(len(FILE_TYPE_CHOICES) - 1)    # all supported
            self.type_combo.blockSignals(False)
        if self.filter_edit.text() and not all(make_file_matcher(self.filter_edit.text())(n)
                                               for n in wanted):
            self.filter_edit.setText("")          # do not hide what was sent
        self.set_folder(folder)
        self.file_list.clearSelection()
        first = None
        for i in range(self.file_list.count()):
            item = self.file_list.item(i)
            if item.data(_NAME_ROLE) in wanted:
                item.setSelected(True)
                first = first or item
        if first is not None:
            self.file_list.scrollToItem(first)
        self.status_label.setText(
            f"{len(wanted)} file(s) from the Data Selector selected."
            if wanted else "")

    def refresh(self) -> None:
        """Re-list the folder with the current type, sort and filter."""
        selected = {it.data(_NAME_ROLE) for it in self.file_list.selectedItems()}
        current = self.file_list.currentItem()
        current_name = current.data(_NAME_ROLE) if current is not None else None
        self.file_list.clear()
        if not self._folder:
            return
        exts = FILE_TYPE_CHOICES[self.type_combo.currentIndex()][1]
        names = sort_names(files_with_extensions(self._folder, exts),
                           self.sort_combo.currentIndex())
        for name in names:
            item = QListWidgetItem()
            item.setData(_NAME_ROLE, name)
            self._paint_item(item)
            self.file_list.addItem(item)
            if name in selected:
                item.setSelected(True)
            if name == current_name:
                self.file_list.setCurrentItem(item)
                item.setSelected(name in selected)
        self._apply_filter(self.filter_edit.text())

    def _paint_item(self, item: QListWidgetItem) -> None:
        name = item.data(_NAME_ROLE)
        state, msg = self._status.get(name, (None, ""))
        text = _STATUS_MARK.get(state, "   ") + name
        if state is True and msg:
            text += f"   {msg}"
        item.setText(text)
        item.setToolTip(f"{name}\n{msg}" if msg else name)

    def _item_for(self, name: str) -> Optional[QListWidgetItem]:
        for i in range(self.file_list.count()):
            item = self.file_list.item(i)
            if item.data(_NAME_ROLE) == name:
                return item
        return None

    def _apply_filter(self, text: str) -> None:
        matches = make_file_matcher(text)
        for i in range(self.file_list.count()):
            item = self.file_list.item(i)
            item.setHidden(not matches(item.data(_NAME_ROLE)))

    def _visible_items(self) -> List[QListWidgetItem]:
        return [self.file_list.item(i) for i in range(self.file_list.count())
                if not self.file_list.item(i).isHidden()]

    def _choose_folder(self) -> None:
        start = self._folder or self._data_selector_option("last_folder", "") or str(Path.home())
        folder = QFileDialog.getExistingDirectory(self, "Series folder", start)
        if folder:
            self.set_folder(folder)

    def _on_files_dropped(self, paths) -> None:
        if paths:
            self.set_folder(str(Path(paths[0]).parent))

    def _on_type_changed(self, index: int) -> None:
        self.remember("file_type", int(index))
        self.refresh()

    def _on_sort_changed(self, index: int) -> None:
        self.remember("sort_index", int(index))
        self.refresh()

    # ── options ──────────────────────────────────────────────────────────

    def current_action(self) -> str:
        return ACTIONS[max(0, self.action_group.checkedId())]

    def _on_action_toggled(self, _id: int, checked: bool) -> None:
        if checked:
            self.remember("action", self.current_action())
            self._style_run_button()

    def _style_run_button(self) -> None:
        # Store mode writes into data files on every click, so it looks different.
        storing = self.current_action() == "fit_store"
        if not self._walker.busy:
            set_button_role(self.run_btn, "caution" if storing else "primary")
        self._action_buttons["fit_store"].setStyleSheet(
            "QRadioButton { color: #d35400; font-weight: bold; }" if storing else "")

    def _on_start_toggled(self, _id: int, checked: bool) -> None:
        if checked and self.start_setup_rb.isChecked() and self._start_state is None:
            self._take_start_state()
        self._update_start_info()

    def _take_start_state(self) -> None:
        # Without data there are no Q-range cursors to remember: the first
        # file would get default cursors and every later one the previous
        # file's, so results would depend on the order of the walk.
        if not self._panel.series_has_data():
            self.status_label.setText(
                "Load a file and set up the fit (model, Q range) first; "
                "that setup is what each file will start from.")
            if self._start_state is None:
                self.start_previous_rb.setChecked(True)
            return
        try:
            self._start_state = self._panel.series_snapshot()
        except Exception as exc:
            log.exception("Series: could not take the starting setup")
            self._start_state = None
            self.status_label.setText(f"Could not remember the setup: {exc}")
            self.start_previous_rb.setChecked(True)
            return
        self._start_stamp = time.strftime("%H:%M:%S")
        self._update_start_info()

    def _update_start_info(self) -> None:
        if self._start_state is None:
            self.start_info.setText("")
        else:
            self.start_info.setText(f"setup remembered at {self._start_stamp}")

    def _reset_state(self) -> Optional[dict]:
        return self._start_state if self.start_setup_rb.isChecked() else None

    # ── running ──────────────────────────────────────────────────────────

    def _path(self, name: str) -> str:
        return os.path.join(self._folder, name)

    def _run(self, names: List[str], batch: bool) -> None:
        if not names or self._walker.busy:
            return
        # The tool's own fit or Monte Carlo is still running: loading another
        # file now would let that job's result land on the new file (#26).
        try:
            panel_busy = bool(self._panel.series_fit_busy())
        except Exception:
            panel_busy = False
        if panel_busy:
            self.status_label.setText(
                "The tool is still fitting — wait for it (or cancel it) first.")
            return
        self._run_is_batch = batch
        self._n_not_converged = 0
        self._walker.run(
            [self._path(n) for n in names], self.current_action(),
            reset_state=self._reset_state(),
            delay_s=self.delay_spin.value() if batch else 0.0,
            continue_on_failure=self.continue_check.isChecked() if batch else True,
        )

    def _on_item_clicked(self, item: QListWidgetItem) -> None:
        # Shift/Ctrl-click only extends the selection for Run selected.
        mods = QApplication.keyboardModifiers()
        if mods & (Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.ControlModifier
                   | Qt.KeyboardModifier.MetaModifier):
            return
        self._run([item.data(_NAME_ROLE)], batch=False)

    def _on_item_activated(self, item: QListWidgetItem) -> None:
        # Enter / Return (double-click also lands here after the click ran).
        if QApplication.mouseButtons() != Qt.MouseButton.NoButton:
            return
        self._run([item.data(_NAME_ROLE)], batch=False)

    def _step(self, direction: int) -> None:
        visible = self._visible_items()
        if not visible:
            return
        current = self.file_list.currentItem()
        if current is None or current not in visible:
            target = visible[0] if direction > 0 else visible[-1]
        else:
            i = visible.index(current) + direction
            if not 0 <= i < len(visible):
                self.status_label.setText("No more files in this direction.")
                return
            target = visible[i]
        self.file_list.setCurrentItem(target)
        self.file_list.scrollToItem(target)
        self._run([target.data(_NAME_ROLE)], batch=False)

    def _on_run_clicked(self) -> None:
        if self._walker.busy:
            self._walker.stop()
            self.run_btn.setEnabled(False)
            self.run_btn.setText("Stopping…")
            return
        names = [it.data(_NAME_ROLE) for it in self._visible_items() if it.isSelected()]
        if not names:
            self.status_label.setText("Select the files to run (Shift/Ctrl-click).")
            return
        self._run(names, batch=True)

    def stop(self) -> None:
        """Stop a run after its current step (called when the tool closes)."""
        self._walker.stop()

    # ── walker signals ───────────────────────────────────────────────────

    def _on_file_started(self, path: str) -> None:
        name = os.path.basename(path)
        self._status[name] = ("running", "")
        item = self._item_for(name)
        if item is not None:
            self._paint_item(item)
            self.file_list.setCurrentItem(item)
            item.setSelected(True)
            self.file_list.scrollToItem(item)
        self.status_label.setText(f"{ACTION_LABELS[self.current_action()]}: {name}")

    def _on_file_finished(self, path: str, ok: bool, message: str) -> None:
        name = os.path.basename(path)
        self._status[name] = (bool(ok), message)
        item = self._item_for(name)
        if item is not None:
            self._paint_item(item)
        if not ok:
            self.status_label.setText(f"✗ {name}: {message}")
        elif NOT_CONVERGED_NOTE in (message or ""):
            self._n_not_converged += 1

    def _on_run_finished(self, n_ok: int, n_failed: int, stopped: bool) -> None:
        if not self._run_is_batch:
            if n_failed == 0:
                self.status_label.setText("")
            return
        text = f"Run finished: {n_ok} done, {n_failed} failed."
        if stopped:
            text = (f"Run paused after a failure: {n_ok} done, {n_failed} failed. "
                    "Fix the setup, then select the remaining files and run again."
                    if n_failed and not self.continue_check.isChecked()
                    else f"Run stopped: {n_ok} done, {n_failed} failed.")
        if self._n_not_converged:
            text += (f" {self._n_not_converged} of the done fits did not converge "
                     "(kept; marked in the list).")
        self.status_label.setText(text)

    def _on_busy_changed(self, busy: bool) -> None:
        for w in (self.folder_btn, self.refresh_btn, self.type_combo, self.sort_combo,
                  self.filter_edit, self.prev_btn, self.next_btn, self.remember_setup_btn):
            w.setEnabled(not busy)
        for rb in list(self._action_buttons.values()) + [self.start_previous_rb,
                                                          self.start_setup_rb]:
            rb.setEnabled(not busy)
        # Clicks on the list are ignored while busy (one file at a time).
        self.file_list.setEnabled(not busy)
        if busy and self._run_is_batch:
            self.run_btn.setText("Stop")
            set_button_role(self.run_btn, "stop")
            self.run_btn.setEnabled(True)
        elif busy:
            self.run_btn.setEnabled(False)
        else:
            self.run_btn.setText("Run selected ▶▶")
            self.run_btn.setEnabled(True)
            self._style_run_button()
