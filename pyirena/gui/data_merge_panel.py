"""
data_merge_panel.py — GUI panel and CLI entry point for the Data Merge tool.

Merges two SAS datasets (lower-Q DS1 + higher-Q DS2) by optimising a scale
factor, optional Q-shift, and constant background in a user-selected overlap
region.

Entry points
------------
* ``DataMergePanel`` — standalone QWidget; launched from the Data Selector hub.
* ``main()`` — ``pyirena-datamerge`` CLI command.
"""
from __future__ import annotations

import logging

log = logging.getLogger(__name__)


import json
import os
import sys
from pathlib import Path
from typing import Callable, List, Optional, Tuple

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.data_merge import DataMerge, MergeConfig, MergeResult
from pyirena.core.file_sorting import (
    DEFAULT_SORT_INDEX,
    SORT_LABELS,
    SORT_TOOLTIP,
    sort_names,
)
from pyirena.core.file_types import FILE_TYPES, files_in_folder
from pyirena.gui._qt import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDesktopServices,
    QFileDialog,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QTimer,
    QUrl,
    QVBoxLayout,
    QWidget,
    Signal,
)
from pyirena.gui.file_drop import (
    drop_hint,
    enable_file_drop,
    first_folder,
    select_dropped_in_list,
)
from pyirena.gui.file_filter import FILTER_PLACEHOLDER, FILTER_TOOLTIP, filter_names
from pyirena.gui.nudge_field import NudgeField, make_nudge_buttons
from pyirena.gui.sas_plot import (
    SASPlotStyle,
    _SafeInfiniteLine,
    make_sas_plot,
    reset_user_view,
    set_robust_y_range,
)
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.theme import apply_theme, set_button_role
from pyirena.gui.window_state import install_window_state
from pyirena.state.state_manager import StateManager

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Colours specific to this tool
_DS1_BRUSH  = pg.mkBrush('#2980b9')   # blue — absolute-scale data
_DS2_BRUSH  = pg.mkBrush('#e74c3c')   # red  — data to be scaled
_DS1_PEN    = pg.mkPen('#2980b9', width=1)
_DS2_PEN    = pg.mkPen('#e74c3c', width=1)
_MERGED_PEN = pg.mkPen('#27ae60', width=2)   # dark green

_RDONLY_STYLE = "background: #ecf0f1; color: #2c3e50; border: 1px solid #bdc3c7;"

# "Strip" field for Match files mode — normalizes an instrument code glued
# onto the sample name (e.g. an S/W prefix) before the prefix+number match
# key is computed. Only affects matching, not the displayed file list.
STRIP_PLACEHOLDER = "Strip… (regex removed from start, e.g. ^S)"
STRIP_TOOLTIP = (
    "Regex removed once from the start of each filename (before the '.ext') "
    "before Match files computes its pairing key.\n"
    "Use this when the two datasets prefix an instrument code onto an "
    "otherwise identical sample name, e.g.:\n"
    "  Dataset 1: SmySample_0001.dat   ->  Strip: ^S\n"
    "  Dataset 2: WmySample_0001.dat   ->  Strip: ^W\n"
    "Both then key on 'mySample_0001' and pair correctly.\n"
    "Leave blank for the default behavior (prefix before '_' + last number)."
)


# ===========================================================================
# _DatasetSelectorWidget — reusable single-dataset file browser
# ===========================================================================

class _DatasetSelectorWidget(QWidget):
    """A vertical file-browser column for one dataset.

    Attributes
    ----------
    dataset_number : int
        1 or 2 (displayed in the header).
    """

    def __init__(self, dataset_number: int, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.dataset_number = dataset_number
        self.current_folder: Optional[str] = None
        self._all_files: List[str] = []
        # Optional callback invoked when the user clicks "Select Folder" and a new
        # folder is chosen.  Set by DataMergePanel after construction.
        self.folder_changed_callback: Optional[Callable] = None
        # Optional callback invoked when the text filter changes.
        self.filter_changed_callback: Optional[Callable] = None
        # Optional callback(bool) invoked when the "Use slit-smeared copy"
        # checkbox is toggled (set by DataMergePanel).
        self.slit_toggled_callback: Optional[Callable] = None
        # Optional callback(int) invoked when the sort mode changes, so the
        # panel can persist it.
        self.sort_changed_callback: Optional[Callable] = None
        # Order number ↑ — what this panel always did before it had a dropdown.
        self._sort_index: int = DEFAULT_SORT_INDEX

        self._build_ui()

    # ------------------------------------------------------------------ #
    #  UI construction                                                     #
    # ------------------------------------------------------------------ #

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        dn = self.dataset_number
        label_text = (
            f"Dataset {dn} — lower Q (absolute scale)"
            if dn == 1 else
            f"Dataset {dn} — higher Q"
        )
        hdr = QLabel(label_text)
        hdr.setStyleSheet("font-weight: bold; color: #2c3e50;")
        layout.addWidget(hdr)

        # Folder selector
        fld_row = QHBoxLayout()
        self.folder_btn = QPushButton("Select Folder…")
        self.folder_btn.setMinimumHeight(28)
        self.folder_btn.setToolTip("Browse to the folder containing this dataset's data files.")
        self.folder_btn.clicked.connect(self._select_folder)
        fld_row.addWidget(self.folder_btn)
        layout.addLayout(fld_row)

        self.folder_label = QLabel("(no folder selected)")
        self.folder_label.setStyleSheet("color: #7f8c8d; font-size: 11px;")
        self.folder_label.setWordWrap(True)
        layout.addWidget(self.folder_label)

        # File type
        type_row = QHBoxLayout()
        type_row.addWidget(QLabel("Type:"))
        self.type_combo = QComboBox()
        self.type_combo.addItems(FILE_TYPES)
        self.type_combo.currentTextChanged.connect(self._refresh_file_list)
        type_row.addWidget(self.type_combo, stretch=1)
        layout.addLayout(type_row)

        # Sort — the same modes as every other file browser.  This panel used
        # to sort by order number silently, with no way to reorder a
        # temperature or time series.
        sort_row = QHBoxLayout()
        sort_row.addWidget(QLabel("Sort:"))
        self.sort_combo = QComboBox()
        self.sort_combo.addItems(SORT_LABELS)
        self.sort_combo.setToolTip(SORT_TOOLTIP)
        self.sort_combo.setCurrentIndex(self._sort_index)
        self.sort_combo.currentIndexChanged.connect(self._on_sort_changed)
        sort_row.addWidget(self.sort_combo, stretch=1)
        layout.addLayout(sort_row)

        # Filter
        filt_row = QHBoxLayout()
        filt_row.addWidget(QLabel("Filter:"))
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText(FILTER_PLACEHOLDER)
        self.filter_edit.setToolTip(FILTER_TOOLTIP)
        self.filter_edit.textChanged.connect(self._apply_filter)
        filt_row.addWidget(self.filter_edit, stretch=1)
        layout.addLayout(filt_row)

        # Strip — used only by "Match files" mode, to normalize an
        # instrument code glued onto the sample name (e.g. S/W prefixes)
        # before the prefix+number match key is computed.
        strip_row = QHBoxLayout()
        strip_row.addWidget(QLabel("Strip:"))
        self.strip_edit = QLineEdit()
        self.strip_edit.setPlaceholderText(STRIP_PLACEHOLDER)
        self.strip_edit.setToolTip(STRIP_TOOLTIP)
        self.strip_edit.textChanged.connect(self._notify_filter_changed)
        strip_row.addWidget(self.strip_edit, stretch=1)
        layout.addLayout(strip_row)

        # File list — ExtendedSelection allows Ctrl/Shift multi-select.
        # Selected pairs (first DS1 with first DS2, etc.) are used for batch run.
        self.file_list = QListWidget()
        self.file_list.setMinimumWidth(180)
        self.file_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.file_list.setToolTip(drop_hint("a folder or data files"))
        layout.addWidget(self.file_list, stretch=1)

        # Dropping a folder points this dataset at it; dropping files points it
        # at their folder and selects them.
        enable_file_drop(self, self.open_dropped_paths)

        # "Use slit-smeared copy" — shown only when the loaded file carries both
        # a desmeared and a slit-smeared (USAXS) copy (Matilda).  Selects which
        # copy to merge; a slit-smeared choice makes the merged output smeared.
        self.slit_check = QCheckBox("Use slit-smeared copy")
        self.slit_check.setToolTip(
            "This file has both a desmeared and a slit-smeared (USAXS) copy.\n"
            "Check to merge using the slit-smeared data — the merged output is\n"
            "then written slit smeared (dQl) so downstream tools detect it."
        )
        self.slit_check.setVisible(False)
        self.slit_check.stateChanged.connect(self._on_slit_toggled)
        layout.addWidget(self.slit_check)

        self.setMinimumWidth(200)
        self.setMaximumWidth(260)

    def _on_slit_toggled(self, _state) -> None:
        if self.slit_toggled_callback is not None:
            self.slit_toggled_callback(self.slit_check.isChecked())

    def set_slit_check(self, visible: bool, checked: bool) -> None:
        """Show/hide + set the slit checkbox without emitting the toggle callback."""
        self.slit_check.blockSignals(True)
        try:
            self.slit_check.setVisible(visible)
            self.slit_check.setChecked(checked)
        finally:
            self.slit_check.blockSignals(False)

    # ------------------------------------------------------------------ #
    #  Public helpers                                                      #
    # ------------------------------------------------------------------ #

    def set_folder(self, folder: str) -> None:
        """Programmatically set the folder and refresh the file list."""
        self.current_folder = folder
        self.folder_label.setText(os.path.basename(folder))
        self.folder_label.setToolTip(folder)
        self._refresh_file_list()

    def open_dropped_paths(self, paths: List[str]) -> None:
        """Point this dataset at what was dropped and select the dropped files.

        A merge dataset shows one folder, so the first dropped path decides the
        folder and anything dropped from elsewhere is simply not selected.
        """
        if not paths:
            return

        folder = first_folder(paths)
        if folder and folder != self.current_folder:
            self.set_folder(folder)
            if self.folder_changed_callback is not None:
                self.folder_changed_callback(folder)

        select_dropped_in_list(self.file_list, paths, self.current_folder)

    def get_file_type(self) -> str:
        return self.type_combo.currentText()

    def get_selected_filename(self) -> Optional[str]:
        items = self.file_list.selectedItems()
        return items[0].text() if items else None

    def get_selected_filenames(self) -> List[str]:
        """Return all selected filenames in list order."""
        selected = {id(item): item for item in self.file_list.selectedItems()}
        return [
            self.file_list.item(i).text()
            for i in range(self.file_list.count())
            if id(self.file_list.item(i)) in selected
        ]

    def set_displayed_files(self, names: List[str]) -> None:
        """Replace the list contents (used by match mode)."""
        self.file_list.clear()
        for n in names:
            self.file_list.addItem(n)

    def get_all_files(self) -> List[str]:
        """Return the unfiltered file list for the current folder/type."""
        return list(self._all_files)

    def get_filtered_files(self) -> List[str]:
        """Return the file list after the text filter has been applied."""
        return filter_names(self._all_files, self.filter_edit.text())

    def get_strip_pattern(self) -> str:
        """Return the regex to strip from the stem before match-key extraction."""
        return self.strip_edit.text()

    # ------------------------------------------------------------------ #
    #  Private helpers                                                     #
    # ------------------------------------------------------------------ #

    def _select_folder(self) -> None:
        start = self.current_folder or str(Path.home())
        folder = QFileDialog.getExistingDirectory(
            self, f"Select Dataset {self.dataset_number} Folder", start
        )
        if folder and folder != self.current_folder:
            self.set_folder(folder)
            if self.folder_changed_callback is not None:
                self.folder_changed_callback(folder)

    def _on_sort_changed(self, idx: int) -> None:
        self._sort_index = idx
        self._refresh_file_list()
        if self.sort_changed_callback is not None:
            self.sort_changed_callback(idx)

    def set_sort_index(self, idx: int) -> None:
        """Set the sort mode without firing the change callback (state restore)."""
        self._sort_index = idx
        self.sort_combo.blockSignals(True)
        try:
            self.sort_combo.setCurrentIndex(idx)
        finally:
            self.sort_combo.blockSignals(False)
        self._refresh_file_list()

    def get_sort_index(self) -> int:
        return self._sort_index

    def _refresh_file_list(self) -> None:
        files = files_in_folder(self.current_folder, self.type_combo.currentText())
        self._all_files = sort_names(files, self._sort_index)
        self._apply_filter()

    def _apply_filter(self) -> None:
        """Rebuild the visible list using the regex filter (see file_filter)."""
        self.file_list.clear()
        for f in filter_names(self._all_files, self.filter_edit.text()):
            self.file_list.addItem(f)
        if self.filter_changed_callback is not None:
            self.filter_changed_callback()

    def _notify_filter_changed(self) -> None:
        """A "Strip" edit changed — re-run matching, but the displayed
        (unmatched) file list is untouched, unlike an actual filter change."""
        if self.filter_changed_callback is not None:
            self.filter_changed_callback()


# ===========================================================================
# DataMergeGraphWindow — pyqtgraph plot widget
# ===========================================================================

#: Display modes. The merge itself always runs on the original Q and I —
#: these only change what is drawn (GitHub issue #35).
MODE_SAXS = 'saxs'      # I vs Q, log-log
MODE_WAXS = 'waxs'      # I vs Q, lin-lin
MODE_POROD = 'porod'    # log(I·Q⁴) vs log(Q), log-log

MODE_LABELS = {
    MODE_SAXS:  "SAXS (log-log)",
    MODE_WAXS:  "WAXS / diffraction (lin-lin)",
    MODE_POROD: "Porod (log I·Q⁴ vs log Q)",
}


class DataMergeGraphWindow(QWidget):
    """Single-panel I(Q) plot for the Data Merge tool.

    Three display modes — SAXS (log I vs log Q), WAXS/diffraction (lin-lin)
    and Porod (log I·Q⁴ vs log Q). Porod exists because multiplying by Q⁴
    flattens a Q⁻⁴ tail and stretches the y axis there, so a mis-subtracted
    background or beam-stop scattering shows up in the overlap region as a
    slope or a step that is nearly invisible on a plain log I vs log Q plot.

    **Axis scale is read from the plot, not from the mode.** The right-click
    menu (Plot options → Transforms) can switch either axis between linear
    and log at any time, and pyqtgraph then reinterprets every ViewBox
    coordinate. The cursors are therefore converted whenever that happens, and
    Q is always read back using the scale the cursors are currently in.

    **The mode is a display transform and nothing else.** Every public method
    takes and returns physical Q and I; the transform is applied on the way to
    pyqtgraph and inverted on the way back from the cursors. Optimise and
    merge never see a transformed value.

    The two movable cursors A and B define the overlap/optimisation region.
    """

    #: Emitted whenever either cursor moves, however it was moved (drag, mode
    #: switch, reset). Connected once by the panel, so it survives the cursors
    #: being rebuilt with the plot.
    sigCursorsChanged = Signal()

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._mode: str = MODE_SAXS
        self._show_errorbars: bool = True
        self._ds2_right_axis: bool = False
        self._ds2_vb = None           # second ViewBox, only when DS2 is on the right

        # Plot items (None = not yet plotted)
        self._ds1_scatter = None
        self._ds1_err     = None
        self._ds2_scatter = None
        self._ds2_err     = None
        self._merged_item = None
        self._cursor_a: Optional[_SafeInfiniteLine] = None
        self._cursor_b: Optional[_SafeInfiniteLine] = None
        # Scale of the x axis that the cursor ViewBox positions are expressed
        # in. Follows the live axis; see _on_axis_log_changed.
        self._cursor_x_log: bool = self._log_mode

        # Stash raw data for re-plotting after mode switch
        self._q1: Optional[np.ndarray] = None
        self._I1: Optional[np.ndarray] = None
        self._dI1: Optional[np.ndarray] = None
        self._q2: Optional[np.ndarray] = None
        self._I2: Optional[np.ndarray] = None
        self._dI2: Optional[np.ndarray] = None

        self._build_ui()

    # ------------------------------------------------------------------ #
    #  Display transform                                                   #
    # ------------------------------------------------------------------ #
    #
    # Only these methods know what a mode means.  `_log_mode` stays as a
    # property because a dozen call sites below ask "are we on log axes?",
    # which is still a yes/no question — it is just no longer the whole mode.

    @property
    def _log_mode(self) -> bool:
        """True when the *mode's default* axes are logarithmic (SAXS, Porod).

        This is what a freshly built plot starts with. The user can override
        it from the pyqtgraph menu, so code that talks to the live ViewBox
        must use :attr:`_x_log` / :attr:`_y_log` instead.
        """
        return self._mode in (MODE_SAXS, MODE_POROD)

    @property
    def _x_log(self) -> bool:
        """True when the x axis is logarithmic *right now* (menu-aware)."""
        return bool(self._plot.getAxis('bottom').logMode)

    @property
    def _y_log(self) -> bool:
        """True when the y axis is logarithmic *right now* (menu-aware)."""
        return bool(self._plot.getAxis('left').logMode)

    def _tx(self, q):
        """Physical Q → plotted x.

        Identity in every mode at the moment: Porod plots I·Q⁴ against plain
        Q (on a log axis), so only the y transform differs. Kept as a hook
        because Q⁴ on x was tried first and may come back.
        """
        return q

    def _ty(self, q, I):
        """Physical (Q, I) → plotted y."""
        if self._mode == MODE_POROD:
            return np.asarray(I, dtype=float) * np.asarray(q, dtype=float) ** 4
        return I

    def _inv_x(self, x: float) -> float:
        """Plotted x → physical Q.  Inverse of :meth:`_tx`."""
        return float(x)

    def _axis_pos(self, q: float) -> float:
        """Physical Q → the ViewBox coordinate a cursor must sit at.

        pyqtgraph applies log10 itself when an axis is logarithmic, so on a
        log axis a cursor position is log10 of the *plotted* x, not of Q.
        Uses ``_cursor_x_log`` — the scale the cursors are expressed in — which
        :meth:`_on_axis_log_changed` keeps equal to the live axis scale.
        """
        x = float(self._tx(q))
        return float(np.log10(x)) if self._cursor_x_log else x

    def _q_from_axis_pos(self, pos: float) -> float:
        """ViewBox coordinate → physical Q.  Inverse of :meth:`_axis_pos`."""
        x = 10 ** float(pos) if self._cursor_x_log else float(pos)
        return self._inv_x(x)

    def _axis_labels(self) -> tuple:
        if self._mode == MODE_POROD:
            return 'Q  (Å⁻¹)', 'I·Q⁴  (cm⁻¹ Å⁻⁴)'
        return 'Q  (Å⁻¹)', 'I  (cm⁻¹)'

    # ------------------------------------------------------------------ #
    #  UI construction                                                     #
    # ------------------------------------------------------------------ #

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self._gl = pg.GraphicsLayoutWidget()
        self._gl.setBackground('w')
        layout.addWidget(self._gl)

        self._create_plot()
        self._eb_action = self._plot.getViewBox().menu.addAction("Hide Error Bars")
        self._eb_action.triggered.connect(self._toggle_error_bars)

    def _create_plot(self) -> None:
        """Build ``self._plot`` for the current mode (first build or mode switch)."""
        x_label, y_label = self._axis_labels()
        self._plot = make_sas_plot(
            self._gl, row=0, col=0,
            x_label=x_label,
            y_label=y_label,
            log_x=self._log_mode,
            log_y=self._log_mode,
            # The d-spacing top axis (2π/Q) is a diffraction aid — WAXS only.
            d_spacing_axis=(self._mode == MODE_WAXS),
            parent_widget=self,
            jpeg_default_name='data_merge',
        )
        # Mirror the left axis on the right so a value near the right-hand
        # edge can be read without tracking back across the plot (issue #35).
        self._plot.showAxis('right')
        self._plot.getAxis('right').setStyle(showValues=True)
        self._plot.getAxis('right').enableAutoSIPrefix(False)
        self._cursor_x_log = self._x_log
        # Right-click → Plot options → Transforms can flip either axis. Connected
        # after PlotItem's own handler, so the axes are already switched when ours runs.
        self._plot.ctrl.logXCheck.toggled.connect(self._on_axis_log_changed)

    def _on_axis_log_changed(self, *_args) -> None:
        """The user switched the x axis lin ↔ log from the pyqtgraph menu.

        pyqtgraph rescales the data but not the cursors: a cursor at ViewBox
        coordinate 0.05 (Q = 0.05, linear) would suddenly mean Q = 10**0.05
        (log), and the merge would run on the wrong range. Convert each cursor
        from the old scale to the new one so it stays on the same physical Q.
        """
        new_log = bool(self._plot.ctrl.logXCheck.isChecked())
        if new_log != self._cursor_x_log:
            cursors = [c for c in (self._cursor_a, self._cursor_b) if c is not None]
            qs = [self._q_from_axis_pos(c.getPos()[0]) for c in cursors]   # old scale
            self._cursor_x_log = new_log
            # Move both cursors before anyone is told: with only one converted
            # the pair decodes to garbage, which the panel would "recover" from.
            for c in cursors:
                c.blockSignals(True)
            try:
                for c, q in zip(cursors, qs, strict=True):
                    c.setPos(self._axis_pos(q))                             # new scale
            finally:
                for c in cursors:
                    c.blockSignals(False)
            self.sigCursorsChanged.emit()
        self._apply_x_limits()

    # ------------------------------------------------------------------ #
    #  Public API                                                          #
    # ------------------------------------------------------------------ #

    def set_mode(self, mode: str) -> None:
        """Switch display mode: ``MODE_SAXS`` / ``MODE_WAXS`` / ``MODE_POROD``.

        Rebuilds the plot and re-plots any loaded data. Cursor positions are
        preserved in physical Q, so switching modes does not move the overlap
        region the user picked.
        """
        if mode == self._mode:
            return
        # Save cursor Q positions (physical units) before destroying them
        q_cur_min, q_cur_max = self.get_overlap_range()

        self._mode = mode
        # Rebuilding the PlotItem below destroys the second ViewBox, so forget
        # it here and re-create it at the end rather than leaving the flag set
        # against a ViewBox that no longer exists.
        want_right = self._ds2_right_axis
        self._ds2_right_axis = False
        self._ds2_vb = None
        # Rebuild the PlotItem with the new mode
        self._gl.clear()
        self._ds1_scatter = self._ds1_err = None
        self._ds2_scatter = self._ds2_err = None
        self._merged_item = None
        self._cursor_a = self._cursor_b = None

        self._create_plot()
        eb_label = "Hide Error Bars" if self._show_errorbars else "Show Error Bars"
        self._eb_action = self._plot.getViewBox().menu.addAction(eb_label)
        self._eb_action.triggered.connect(self._toggle_error_bars)

        # Re-plot loaded datasets
        if self._q1 is not None:
            self.plot_ds1(self._q1, self._I1, self._dI1)
        if self._q2 is not None:
            self.plot_ds2(self._q2, self._I2, self._dI2)

        # Restore cursors at their previous physical Q positions
        if q_cur_min is not None and q_cur_max is not None:
            self.init_cursors(q_cur_min, q_cur_max)

        if want_right:
            self.set_ds2_right_axis(True)

    def plot_ds1(
        self, q: np.ndarray, I: np.ndarray, dI: Optional[np.ndarray] = None
    ) -> None:
        """Plot DS1 scatter (blue). Replaces any previous DS1 plot."""
        self._q1, self._I1, self._dI1 = q, I, dI
        self._remove_ds1()

        # Use plot.plot(symbol='o') — PlotDataItem — rather than ScatterPlotItem.
        # PlotDataItem explicitly applies log10 to data when setLogMode is active,
        # giving a correct bounding rect for auto-range in log-log mode.
        # Standalone ScatterPlotItem does not pre-transform data; pyqtgraph's
        # auto-range then uses linear Q values as ViewBox (log10-space) coordinates,
        # pushing the actual scatter points entirely out of the visible window.
        mask = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
        qm, Im = q[mask], I[mask]
        self._ds1_scatter = self._plot.plot(
            self._tx(qm), self._ty(qm, Im),
            pen=None,
            symbol='o', symbolSize=SASPlotStyle.DATA_SIZE,
            symbolBrush=_DS1_BRUSH, symbolPen=pg.mkPen(None),
        )

        if dI is not None:
            err = self._make_error_bars(q, I, dI)
            err.setVisible(self._show_errorbars)
            self._ds1_err = err

        self._update_y_range()

    def plot_ds2(
        self, q: np.ndarray, I: np.ndarray, dI: Optional[np.ndarray] = None
    ) -> None:
        """Plot DS2 scatter (red). Replaces any previous DS2 plot."""
        self._q2, self._I2, self._dI2 = q, I, dI
        self._remove_ds2()

        mask = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
        qm, Im = q[mask], I[mask]
        if self._ds2_right_axis and self._ds2_vb is not None:
            item = pg.PlotDataItem(
                x=self._tx(qm), y=self._ty(qm, Im),
                pen=None, symbol='o', symbolSize=SASPlotStyle.DATA_SIZE,
                symbolBrush=_DS2_BRUSH, symbolPen=pg.mkPen(None),
            )
            self._ds2_vb.addItem(item)
            self._ds2_scatter = item
        else:
            self._ds2_scatter = self._plot.plot(
                self._tx(qm), self._ty(qm, Im),
                pen=None,
                symbol='o', symbolSize=SASPlotStyle.DATA_SIZE,
                symbolBrush=_DS2_BRUSH, symbolPen=pg.mkPen(None),
            )

        if dI is not None:
            err = self._make_error_bars(q, I, dI)
            err.setVisible(self._show_errorbars)
            self._ds2_err = err

        self._update_y_range()

    def set_ds2_right_axis(self, enabled: bool) -> None:
        """Put DS2 on its own right-hand Y scale, Igor style.

        Off (the default) the right axis simply mirrors the left, so both
        curves share one scale and their heights can be compared directly —
        which is what merging is about. On, DS2 gets a ViewBox of its own
        linked in X only, so two datasets decades apart in intensity both
        fill the plot. **Then the curves no longer overlap in any physical
        sense**, so the axis label says so and the mode is meant for finding
        a feature, not for judging a match.
        """
        enabled = bool(enabled)
        if enabled == self._ds2_right_axis:
            return
        self._ds2_right_axis = enabled
        self._rebuild_ds2_axis()
        if self._q2 is not None:
            self.plot_ds2(self._q2, self._I2, self._dI2)

    def _rebuild_ds2_axis(self) -> None:
        """Create or tear down the second ViewBox behind the right axis."""
        right = self._plot.getAxis('right')
        if not self._ds2_right_axis:
            if self._ds2_vb is not None:
                try:
                    self._plot.scene().removeItem(self._ds2_vb)
                except Exception:
                    log.debug("could not remove DS2 ViewBox", exc_info=True)
                self._ds2_vb = None
            right.setLabel(None)
            right.linkToView(self._plot.getViewBox())
            return

        vb = pg.ViewBox()
        self._plot.scene().addItem(vb)
        right.linkToView(vb)
        # X is shared so the two curves stay aligned in Q; only Y differs.
        vb.setXLink(self._plot.getViewBox())
        right.setLabel('I  DS2  (cm⁻¹)', **{'color': '#c0392b'})
        self._ds2_vb = vb

        def _follow():
            vb.setGeometry(self._plot.getViewBox().sceneBoundingRect())
            vb.linkedViewChanged(self._plot.getViewBox(), vb.XAxis)

        _follow()
        self._plot.getViewBox().sigResized.connect(lambda *_: _follow())

    def plot_merged(
        self, q: np.ndarray, I: np.ndarray, dI: Optional[np.ndarray] = None
    ) -> None:
        """Overlay merged result (dark green line)."""
        self._remove_merged()
        item = pg.PlotDataItem(x=self._tx(q), y=self._ty(q, I), pen=_MERGED_PEN)
        self._plot.addItem(item)
        self._merged_item = item

    def clear_merged(self) -> None:
        self._remove_merged()

    @staticmethod
    def _usable_q(q) -> bool:
        """True for a physical Q a cursor can sit at: finite and positive.

        A negative Q has no place on a log axis (log10 → NaN, and a cursor at
        NaN is invisible and cannot be grabbed), and Q ≤ 0 is never data.
        """
        try:
            return bool(np.isfinite(q)) and float(q) > 0
        except (TypeError, ValueError):
            return False

    def init_cursors(self, q_min: float, q_max: float) -> bool:
        """Create or reposition the two overlap cursors.

        Returns False, leaving the cursors untouched, when either Q is not
        usable (see :meth:`_usable_q`) — the caller then falls back to a
        default rather than being handed cursors it cannot see.
        """
        if not (self._usable_q(q_min) and self._usable_q(q_max)):
            log.warning("Ignoring unusable cursor positions Q = %r, %r", q_min, q_max)
            return False
        if self._cursor_a is None:
            self._cursor_a = self._make_cursor(q_min, SASPlotStyle.CURSOR_A_PEN, 'A')
            self._cursor_b = self._make_cursor(q_max, SASPlotStyle.CURSOR_B_PEN, 'B')
            self._plot.addItem(self._cursor_a)
            self._plot.addItem(self._cursor_b)
        else:
            self._set_cursor_pos(self._cursor_a, q_min)
            self._set_cursor_pos(self._cursor_b, q_max)
        self.sigCursorsChanged.emit()
        return True

    def get_overlap_range(self) -> Tuple[Optional[float], Optional[float]]:
        """Return (q_min, q_max) in physical units from cursor positions.

        ``(None, None)`` when there are no cursors, or when their positions do
        not decode to a usable Q — so a damaged cursor can never reach the merge
        or be written to the state file as NaN.
        """
        if self._cursor_a is None or self._cursor_b is None:
            return None, None
        qa = self._q_from_axis_pos(self._cursor_a.getPos()[0])
        qb = self._q_from_axis_pos(self._cursor_b.getPos()[0])
        if not (self._usable_q(qa) and self._usable_q(qb)):
            return None, None
        q_min, q_max = (qa, qb) if qa < qb else (qb, qa)
        return q_min, q_max

    def get_cursor_positions_raw(self) -> Tuple[float, float]:
        """Return raw ViewBox positions of both cursors (for state save)."""
        if self._cursor_a is None:
            return 0.0, 0.0
        return self._cursor_a.getPos()[0], self._cursor_b.getPos()[0]

    # ------------------------------------------------------------------ #
    #  Private helpers                                                     #
    # ------------------------------------------------------------------ #

    def _make_cursor(
        self, q: float, pen, label: str
    ) -> _SafeInfiniteLine:
        pos = self._axis_pos(q)
        c = _SafeInfiniteLine(
            pos=pos, angle=90, movable=True, pen=pen,
            label=label, labelOpts={'position': 0.95, 'color': pen.color()},
        )
        c.sigPositionChanged.connect(lambda *_: self.sigCursorsChanged.emit())
        return c

    def _set_cursor_pos(self, cursor: _SafeInfiniteLine, q: float) -> None:
        cursor.setPos(self._axis_pos(q))

    def _make_error_bars(
        self, q: np.ndarray, I: np.ndarray, dI: np.ndarray
    ) -> pg.PlotDataItem:
        """Build NaN-separated error-bar line segments."""
        valid = (q > 0) & (I > 0) & np.isfinite(q) & np.isfinite(I) & np.isfinite(dI)
        q_v, I_v, dI_v = q[valid], I[valid], dI[valid]

        xs: list = []
        ys: list = []
        cap = SASPlotStyle.ERROR_CAP_FRAC

        for qi, Ii, dIi in zip(q_v, I_v, dI_v):
            I_lo = max(Ii - dIi, Ii * 0.001)
            I_hi = Ii + dIi
            # Bars are drawn in plotted coordinates. In Porod mode the ×Q⁴
            # factor is the same for both ends of one bar, so the bar still
            # spans ±dI about the point — it is only rescaled, not distorted.
            xi = qi
            if self._mode == MODE_POROD:
                I_lo = float(self._ty(np.asarray([qi]), np.asarray([I_lo]))[0])
                I_hi = float(self._ty(np.asarray([qi]), np.asarray([I_hi]))[0])
            # Vertical bar
            xs += [xi, xi, float('nan')]
            ys += [I_lo, I_hi, float('nan')]
            if self._x_log:
                q_lo_cap = xi * (10 ** (-cap))
                q_hi_cap = xi * (10 ** cap)
            else:
                q_lo_cap = xi * (1 - cap)
                q_hi_cap = xi * (1 + cap)
            # Top cap
            xs += [q_lo_cap, q_hi_cap, float('nan')]
            ys += [I_hi, I_hi, float('nan')]
            # Bottom cap
            xs += [q_lo_cap, q_hi_cap, float('nan')]
            ys += [I_lo, I_lo, float('nan')]

        item = self._plot.plot(
            xs, ys,
            pen=SASPlotStyle.ERROR_PEN,
            connect='finite',
        )
        return item

    def _update_y_range(self) -> None:
        # Called only when a dataset is (re)plotted or the axis mode changes,
        # so any user zoom is stale.  Merge recalculation does not come here.
        reset_user_view(self._plot)
        """Combine I from all loaded datasets and set robust Y (and X) range."""
        parts = []
        if self._I1 is not None:
            parts.append(self._I1)
        if self._I2 is not None:
            parts.append(self._I2)
        if not parts:
            return
        I_all = np.concatenate(parts)
        if self._mode == MODE_POROD:
            # Range the transformed values, not the raw ones.
            q_for_I = np.concatenate(
                [a for a in (self._q1 if self._I1 is not None else None,
                             self._q2 if self._I2 is not None else None)
                 if a is not None])
            I_all = self._ty(q_for_I, I_all)
        if self._y_log:
            set_robust_y_range(self._plot, I_all)
        else:
            # Lin-lin auto-range
            valid = np.isfinite(I_all) & (I_all > 0)
            if valid.any():
                lo = float(np.percentile(I_all[valid], 1))
                hi = float(np.percentile(I_all[valid], 99))
                pad = (hi - lo) * 0.1
                self._plot.setYRange(lo - pad, hi + pad, padding=0)

        # Constrain x-axis so auto-range does not snap to linear Q values.
        # Without this, NaN-separated error bar segments cause pyqtgraph to
        # auto-range x to the full linear Q span (e.g. 0–20 Å⁻¹) instead of
        # the correct log10 range, hiding the low-Q data.
        valid_q = self._valid_q()
        if valid_q is None:
            return
        self._apply_x_limits()
        if self._x_log:
            # Explicitly set the visible x range to the actual data Q span.
            # Pass log10(physical Q) — these are ViewBox coordinates in log mode.
            # This matches the pattern used in GraphWindow (data_selector.py).
            self._plot.setXRange(
                np.log10(float(valid_q.min())),
                np.log10(float(valid_q.max())),
                padding=0.05,
            )
        else:
            lo = float(valid_q.min())
            hi = float(valid_q.max())
            pad = (hi - lo) * 0.05
            self._plot.setXRange(lo, hi + pad, padding=0)

    def _valid_q(self) -> Optional[np.ndarray]:
        """All finite positive Q of the loaded datasets, or None if < 2 points."""
        q_parts = [q for q in (self._q1, self._q2) if q is not None]
        if not q_parts:
            return None
        q_all = np.concatenate(q_parts)
        valid_q = q_all[(q_all > 0) & np.isfinite(q_all)]
        return valid_q if len(valid_q) >= 2 else None

    def _apply_x_limits(self) -> None:
        """Pan/zoom limits in the x scale the axis is in right now.

        On a log axis the limits are in ViewBox (log10) coordinates; carried
        over unchanged to a linear axis they would clip the view to Q < ~10.
        """
        vb = self._plot.getViewBox()
        valid_q = self._valid_q()
        if self._x_log and valid_q is not None:
            q_lo = int(np.floor(np.log10(float(valid_q.min())))) - 1
            q_hi = int(np.ceil(np.log10(float(valid_q.max())))) + 1
            vb.setLimits(xMin=q_lo, xMax=q_hi)
        else:
            vb.setLimits(xMin=None, xMax=None)

    def _toggle_error_bars(self) -> None:
        """Show/hide error bar items (callable from right-click menu)."""
        self._show_errorbars = not self._show_errorbars
        label = "Show Error Bars" if not self._show_errorbars else "Hide Error Bars"
        self._eb_action.setText(label)
        for item in (self._ds1_err, self._ds2_err):
            if item is not None:
                item.setVisible(self._show_errorbars)

    def _remove_ds1(self) -> None:
        for item in (self._ds1_scatter, self._ds1_err):
            if item is not None:
                self._plot.removeItem(item)
        self._ds1_scatter = self._ds1_err = None

    def _remove_ds2(self) -> None:
        for item in (self._ds2_scatter, self._ds2_err):
            if item is None:
                continue
            # The scatter may live in the second ViewBox; the error bars never
            # do (they are built with self._plot.plot()). Ask the item which
            # ViewBox it is in rather than trying both — removing from the
            # wrong one is harmless but makes Qt log a scene-mismatch warning
            # on every replot.
            owner = self._plot
            if self._ds2_vb is not None:
                try:
                    if item.getViewBox() is self._ds2_vb:
                        owner = self._ds2_vb
                except Exception:
                    log.debug("could not identify DS2 item owner", exc_info=True)
            try:
                owner.removeItem(item)
            except Exception:
                log.debug("could not remove DS2 item", exc_info=True)
        self._ds2_scatter = self._ds2_err = None

    def _remove_merged(self) -> None:
        if self._merged_item is not None:
            self._plot.removeItem(self._merged_item)
            self._merged_item = None


# ===========================================================================
# DataMergePanel — main window
# ===========================================================================

class DataMergePanel(QWidget):
    """Standalone Data Merge window.

    Provides two file selectors (DS1 and DS2), a pyqtgraph plot with cursors,
    merge controls, and save/export controls.  Can be launched from the Data
    Selector hub or run standalone via the ``pyirena-datamerge`` CLI.
    """

    def __init__(
        self,
        state_manager: Optional[StateManager] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__(parent)
        self.setWindowTitle("pyIrena — Data Merge")
        self.resize(1350, 720)

        self._sm = state_manager or StateManager()
        self._engine = DataMerge()

        self._data1: Optional[dict] = None
        self._data2: Optional[dict] = None
        self._last_result: Optional[MergeResult] = None
        self._last_config: Optional[MergeConfig] = None
        self._last_q_merged: Optional[np.ndarray] = None
        self._last_I_merged: Optional[np.ndarray] = None
        self._last_dI_merged: Optional[np.ndarray] = None
        self._last_dQ_merged: Optional[np.ndarray] = None

        # Live preview throttle. Same 150 ms and same "set a pending flag,
        # never restart a running timer" rule as the Unified Fit and Modeling
        # panels, so a fast scroll stays responsive and the redraw always uses
        # the latest field values rather than a queued stale one.
        self._live_pending = False
        self._live_timer = QTimer(self)
        self._live_timer.setSingleShot(True)
        self._live_timer.setInterval(150)
        self._live_timer.timeout.connect(self._do_live_update)

        self._build_ui()
        self.load_state()

        # Reopen where the user left it (Shift while opening = defaults).
        install_window_state(self, 'data_merge')
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)

    # ================================================================== #
    #  UI construction                                                     #
    # ================================================================== #

    def _build_ui(self) -> None:
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(6, 6, 6, 6)
        main_layout.setSpacing(6)

        # ── Top content row ──────────────────────────────────────────────
        top_row = QHBoxLayout()
        top_row.setSpacing(6)

        # DS1 and DS2 columns
        self._ds1 = _DatasetSelectorWidget(1)
        self._ds2 = _DatasetSelectorWidget(2)
        self._ds1.file_list.itemDoubleClicked.connect(self._on_ds1_double_clicked)
        self._ds2.file_list.itemDoubleClicked.connect(self._on_ds2_double_clicked)
        # "Use slit-smeared copy" checkbox per dataset (shown only when the
        # loaded file has both copies) → reload that dataset accordingly.
        self._ds1.slit_toggled_callback = lambda chk: self._reload_ds_smearing(1, chk)
        self._ds2.slit_toggled_callback = lambda chk: self._reload_ds_smearing(2, chk)
        # Re-check Batch button enable state whenever selection changes
        self._ds1.file_list.itemSelectionChanged.connect(self._check_enable_batch_btn)
        self._ds2.file_list.itemSelectionChanged.connect(self._check_enable_batch_btn)
        # When the user picks a new folder via the folder button: clear output folder
        # (DS1 only) and uncheck "Match files" (both datasets).
        self._ds1.folder_changed_callback = self._on_ds1_folder_changed
        self._ds2.folder_changed_callback = self._on_ds2_folder_changed
        self._ds1.filter_changed_callback = self._on_filter_changed
        self._ds2.filter_changed_callback = self._on_filter_changed

        top_row.addWidget(self._ds1)
        top_row.addWidget(self._ds2)

        # Center: controls + graph
        center_col = QVBoxLayout()
        center_col.setSpacing(4)
        center_col.addLayout(self._build_controls())
        center_col.addWidget(self._build_q_range_box())
        self._graph = DataMergeGraphWindow()
        self._healing_cursors = False
        self._graph.sigCursorsChanged.connect(self._update_cursor_display)
        center_col.addWidget(self._graph, stretch=1)
        top_row.addLayout(center_col, stretch=1)

        # Save panel (right column)
        top_row.addWidget(self._build_save_panel())

        main_layout.addLayout(top_row, stretch=1)

        # ── Bottom row: match checkbox + status ──────────────────────────
        bottom_row = QHBoxLayout()
        self._match_chk = QCheckBox("Match files  "
                                    "(prefix before '_'  +  last number must match)")
        self._match_chk.stateChanged.connect(self._on_match_changed)
        bottom_row.addWidget(self._match_chk)
        bottom_row.addStretch()
        main_layout.addLayout(bottom_row)

        self._status = QLabel("Ready — load a DS1 and DS2 file to begin.")
        self._status.setStyleSheet("color: #7f8c8d; padding: 2px;")
        main_layout.addWidget(self._status)

    def _build_controls(self) -> QVBoxLayout:
        vbox = QVBoxLayout()
        vbox.setSpacing(4)

        # ── Row 1: Mode / Scale / Q-shift / Background ───────────────────
        row1 = QHBoxLayout()
        row1.setSpacing(8)

        row1.addWidget(QLabel("Mode:"))
        self._mode_combo = QComboBox()
        for _key in (MODE_SAXS, MODE_WAXS, MODE_POROD):
            self._mode_combo.addItem(MODE_LABELS[_key], _key)
        self._mode_combo.setToolTip(
            "How the data is drawn. The merge itself always runs on the\n"
            "original Q and I, whichever view is selected.\n\n"
            "Porod (log I·Q⁴ vs log Q) stretches the y axis in the overlap\n"
            "region, so a mis-subtracted background or beam-stop scattering\n"
            "shows up as a slope or step instead of a thickened curve.\n\n"
            "Right-click → Plot options → Transforms can switch an axis\n"
            "between linear and log; the cursors follow."
        )
        self._mode_combo.currentIndexChanged.connect(self._on_mode_changed)
        row1.addWidget(self._mode_combo)

        self._ds2_right_chk = QCheckBox("DS2 on right axis")
        self._ds2_right_chk.setToolTip(
            "Give DS2 its own Y scale on the right, so two datasets decades\n"
            "apart in intensity both fill the plot.\n\n"
            "The curves then no longer overlap in any physical sense — use it\n"
            "to find a feature, not to judge whether the match is good.\n"
            "Unchecked, the right axis simply mirrors the left."
        )
        self._ds2_right_chk.toggled.connect(self._on_ds2_right_toggled)
        row1.addWidget(self._ds2_right_chk)

        row1.addWidget(_vline())

        # ── Scale ────────────────────────────────────────────────────────
        row1.addWidget(QLabel("Scale:"))
        self._scale_ds_combo = QComboBox()
        self._scale_ds_combo.addItems(["DS1", "DS2"])
        self._scale_ds_combo.setCurrentIndex(1)   # default: scale DS2
        row1.addWidget(self._scale_ds_combo)

        self._fit_scale_chk = QCheckBox("Fit")
        self._fit_scale_chk.setChecked(True)
        self._fit_scale_chk.setToolTip("Fit scale factor during optimisation")
        row1.addWidget(self._fit_scale_chk)

        self._scale_result = NudgeField("1.0000")
        self._scale_result.setFixedWidth(75)
        self._scale_result.setToolTip(
            "Scale factor applied to the selected dataset." + "\n\nType a value, scroll the wheel over it, press ↑/↓, or use the\n▲▼ buttons — 1% a step, Shift 10%, Ctrl/Cmd 0.1%. The merge preview\nredraws as you go."
        )
        row1.addWidget(self._scale_result)
        row1.addWidget(make_nudge_buttons(self._scale_result))

        row1.addWidget(_vline())

        # ── Q shift ──────────────────────────────────────────────────────
        row1.addWidget(QLabel("Q shift:"))
        self._qshift_combo = QComboBox()
        self._qshift_combo.addItems(["None", "DS1", "DS2"])
        row1.addWidget(self._qshift_combo)

        self._fit_qshift_chk = QCheckBox("Fit")
        self._fit_qshift_chk.setChecked(False)
        self._fit_qshift_chk.setToolTip("Fit Q-shift during optimisation")
        row1.addWidget(self._fit_qshift_chk)

        self._qshift_result = NudgeField("0.000000")
        self._qshift_result.setFixedWidth(80)
        self._qshift_result.setToolTip(
            "Additive Q shift (Å⁻¹) applied to the selected dataset." + "\n\nType a value, scroll the wheel over it, press ↑/↓, or use the\n▲▼ buttons — 1% a step, Shift 10%, Ctrl/Cmd 0.1%. The merge preview\nredraws as you go."
        )
        row1.addWidget(self._qshift_result)
        row1.addWidget(make_nudge_buttons(self._qshift_result))

        row1.addWidget(_vline())

        # ── Background ────────────────────────────────────────────────────
        row1.addWidget(QLabel("BG (DS1):"))
        self._fit_bg_chk = QCheckBox("Fit")
        self._fit_bg_chk.setChecked(True)
        self._fit_bg_chk.setToolTip("Fit background during optimisation")
        row1.addWidget(self._fit_bg_chk)

        self._bg_result = NudgeField("0.000000")
        self._bg_result.setFixedWidth(80)
        self._bg_result.setToolTip(
            "Constant background subtracted from DS1." + "\n\nType a value, scroll the wheel over it, press ↑/↓, or use the\n▲▼ buttons — 1% a step, Shift 10%, Ctrl/Cmd 0.1%. The merge preview\nredraws as you go."
        )
        row1.addWidget(self._bg_result)
        row1.addWidget(make_nudge_buttons(self._bg_result))

        row1.addStretch()
        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("data_merge")))
        )
        row1.addWidget(self._help_btn)
        vbox.addLayout(row1)

        # ── Row 2: Split option / Optimize button / Method ───────────────
        row2 = QHBoxLayout()
        row2.setSpacing(8)

        self._split_chk = QCheckBox("Split at left cursor")
        self._split_chk.setChecked(False)
        self._split_chk.setToolTip(
            "If checked, the final merged curve takes DS1 only below the left cursor "
            "and DS2 from the left cursor onward.  Default (unchecked): include all data "
            "from both datasets (interleaved in the overlap region)."
        )
        row2.addWidget(self._split_chk)

        row2.addWidget(_vline())

        self._optimize_btn = QPushButton("Optimize Merge")
        self._optimize_btn.setMinimumHeight(30)
        set_button_role(self._optimize_btn, 'primary')
        self._optimize_btn.setEnabled(False)
        self._optimize_btn.setToolTip(
            "Optimize scale (and optionally Q-shift) to minimise the residual in the overlap region.\n"
            "Results are previewed on the graph; use 'Save Merged Data' to write the output file."
        )
        self._optimize_btn.clicked.connect(self._optimize_merge)
        row2.addWidget(self._optimize_btn)

        # Method combo (for future extensibility)
        self._method_combo = QComboBox()
        for key, label in DataMerge.METHODS.items():
            self._method_combo.addItem(label, key)
        self._method_combo.setToolTip("Optimisation method")
        row2.addWidget(self._method_combo)

        row2.addStretch()
        vbox.addLayout(row2)

        # Typing, scrolling or nudging any of the three redraws the merge
        # preview with that value held fixed — no Optimize involved.
        for _f in (self._scale_result, self._qshift_result, self._bg_result):
            _f.nudged.connect(self._schedule_live_update)
            _f.editingFinished.connect(self._schedule_live_update)

        return vbox

    def _build_q_range_box(self) -> QGroupBox:
        box = QGroupBox("Overlap Q range")
        row = QHBoxLayout(box)
        row.setSpacing(8)

        row.addWidget(QLabel("Q min (Å⁻¹):"))
        self._q_min_edit = QLineEdit()
        self._q_min_edit.setReadOnly(True)
        self._q_min_edit.setFixedWidth(90)
        self._q_min_edit.setStyleSheet(_RDONLY_STYLE)
        row.addWidget(self._q_min_edit)

        row.addWidget(QLabel("Q max (Å⁻¹):"))
        self._q_max_edit = QLineEdit()
        self._q_max_edit.setReadOnly(True)
        self._q_max_edit.setFixedWidth(90)
        self._q_max_edit.setStyleSheet(_RDONLY_STYLE)
        row.addWidget(self._q_max_edit)

        self._reset_cursors_btn = QPushButton("Reset cursors")
        self._reset_cursors_btn.setToolTip(
            "Put cursors A and B back at the default overlap: the middle 80%\n"
            "of the Q range the two datasets share. Use it if a cursor is\n"
            "missing or the Q values look wrong."
        )
        self._reset_cursors_btn.clicked.connect(self._reset_cursors)
        row.addWidget(self._reset_cursors_btn)

        hint = QLabel("← Drag cursors A / B on the graph to set the overlap range")
        hint.setStyleSheet("color: #7f8c8d; font-style: italic; font-size: 11px;")
        row.addWidget(hint)
        row.addStretch()

        # Update displays whenever cursors move
        # (connected lazily in _update_cursor_display() called from a timer or on data load)
        return box

    def _build_save_panel(self) -> QWidget:
        panel = QWidget()
        panel.setFixedWidth(210)
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        layout.addWidget(QLabel("Output folder:"))
        self._out_folder_label = QLabel("(not set)")
        self._out_folder_label.setWordWrap(True)
        self._out_folder_label.setStyleSheet("color: #2c3e50; font-size: 11px;")
        layout.addWidget(self._out_folder_label)

        create_folder_btn = QPushButton("Create Default Folder")
        create_folder_btn.setMinimumHeight(28)
        set_button_role(create_folder_btn, None)
        create_folder_btn.setToolTip(
            "Create a new folder named '<DS1 folder>_merged' next to the DS1 folder "
            "and use it as the output folder."
        )
        create_folder_btn.clicked.connect(self._create_default_output_folder)
        layout.addWidget(create_folder_btn)

        select_folder_btn = QPushButton("Select Existing Folder…")
        select_folder_btn.setMinimumHeight(28)
        set_button_role(select_folder_btn, None)
        select_folder_btn.setToolTip("Choose an existing folder for saving merged files.")
        select_folder_btn.clicked.connect(self._select_existing_output_folder)
        layout.addWidget(select_folder_btn)

        layout.addWidget(_hline())

        self._save_btn = QPushButton("Save Merged Data")
        self._save_btn.setMinimumHeight(34)
        set_button_role(self._save_btn, 'primary')
        self._save_btn.setEnabled(False)
        self._save_btn.setToolTip(
            "Save the merged dataset to an NXcanSAS/HDF5 file in the output folder.\n"
            "Run 'Optimize Merge' first to scale and align the datasets."
        )
        self._save_btn.clicked.connect(self._save_merged)
        layout.addWidget(self._save_btn)

        layout.addWidget(_hline())

        self._batch_btn = QPushButton("Batch Run")
        self._batch_btn.setMinimumHeight(34)
        set_button_role(self._batch_btn, 'tool')
        self._batch_btn.setEnabled(False)
        self._batch_btn.setToolTip(
            "Automatically merge all matched file pairs from the two dataset folders.\n"
            "Files are matched by name prefix and saved to the output folder."
        )
        self._batch_btn.clicked.connect(self._batch_merge)
        layout.addWidget(self._batch_btn)

        layout.addWidget(_hline())

        save_cfg_btn = QPushButton("Save JSON Config…")
        save_cfg_btn.setMinimumHeight(28)
        set_button_role(save_cfg_btn, 'settings')
        save_cfg_btn.setToolTip(
            "Save the current merge settings (folders, Q range, scale mode) to a JSON file.\n"
            "Use 'Load JSON Config…' to restore them in a future session."
        )
        save_cfg_btn.clicked.connect(self._save_json_config)
        layout.addWidget(save_cfg_btn)

        load_cfg_btn = QPushButton("Load JSON Config…")
        load_cfg_btn.setMinimumHeight(28)
        set_button_role(load_cfg_btn, 'settings')
        load_cfg_btn.setToolTip(
            "Load merge settings from a previously saved JSON config file.\n"
            "Use 'Save JSON Config…' to create a compatible file."
        )
        load_cfg_btn.clicked.connect(self._load_json_config)
        layout.addWidget(load_cfg_btn)

        layout.addStretch()
        return panel

    # ================================================================== #
    #  Public helpers (called by DataSelectorPanel.launch_data_merge())   #
    # ================================================================== #

    def set_folder(self, dataset: int, path: str) -> None:
        """Pre-populate a dataset folder (e.g. from the Data Selector hub)."""
        if dataset == 1:
            self._ds1.set_folder(path)
        else:
            self._ds2.set_folder(path)

    # ================================================================== #
    #  Event handlers                                                      #
    # ================================================================== #

    def _on_ds1_double_clicked(self, item: QListWidgetItem) -> None:
        fname = item.text()
        folder = self._ds1.current_folder
        if not folder:
            return
        data = self._load_file(os.path.join(folder, fname), self._ds1.get_file_type())
        if data is None:
            return
        self._data1 = data
        self._invalidate_merge()
        self._graph.plot_ds1(data['Q'], data['Intensity'], data.get('Error'))
        self._refresh_ds_slit_check(self._ds1, data)
        self._init_cursors_from_data()
        self._update_cursor_display()
        self._check_enable_buttons()
        self._status.setText(f"DS1 loaded: {fname}{self._slit_suffix(data)}")

    def _on_ds2_double_clicked(self, item: QListWidgetItem) -> None:
        fname = item.text()
        folder = self._ds2.current_folder
        if not folder:
            return
        data = self._load_file(os.path.join(folder, fname), self._ds2.get_file_type())
        if data is None:
            return
        self._data2 = data
        self._invalidate_merge()
        self._graph.plot_ds2(data['Q'], data['Intensity'], data.get('Error'))
        self._refresh_ds_slit_check(self._ds2, data)
        self._init_cursors_from_data()
        self._update_cursor_display()
        self._check_enable_buttons()
        self._status.setText(f"DS2 loaded: {fname}{self._slit_suffix(data)}")

    @staticmethod
    def _slit_suffix(data: dict) -> str:
        """Short status suffix noting the loaded copy's smearing state."""
        if data.get('is_slit_smeared'):
            return "  (slit-smeared)"
        return ""

    def _refresh_ds_slit_check(self, selector, data: dict) -> None:
        """Show the 'Use slit-smeared copy' checkbox when the file has both a
        desmeared and a slit-smeared copy; reflect which one is loaded."""
        has_smr = False
        fp = data.get('filepath')
        if fp:
            try:
                from pyirena.io.hdf5 import file_has_smr_entry
                p = Path(fp)
                has_smr = file_has_smr_entry(str(p.parent), p.name)
            except Exception:
                has_smr = False
        # Also show it if the loaded curve is already slit smeared (single-copy
        # file), so the user can see/relax that choice.
        visible = bool(has_smr or data.get('is_slit_smeared'))
        selector.set_slit_check(visible, bool(data.get('is_slit_smeared')))

    def _reload_ds_smearing(self, dataset_number: int, prefer_slit_smeared: bool) -> None:
        """Reload DS1/DS2 selecting the desmeared or slit-smeared copy."""
        selector = self._ds1 if dataset_number == 1 else self._ds2
        cur = self._data1 if dataset_number == 1 else self._data2
        if not cur or not cur.get('filepath'):
            return
        fp = Path(cur['filepath'])
        try:
            from pyirena.io.hdf5 import readGenericNXcanSAS
            data = readGenericNXcanSAS(str(fp.parent), fp.name,
                                       prefer_slit_smeared=prefer_slit_smeared)
        except Exception as exc:
            QMessageBox.warning(self, "Reload Error",
                                f"Could not reload {fp.name}:\n{exc}")
            # Revert the checkbox to the actual loaded state
            selector.set_slit_check(True, bool(cur.get('is_slit_smeared')))
            return
        if data is None:
            return
        data['is_nxcansas'] = True
        data['filepath'] = str(fp)
        data.setdefault('slit_length', 0.0)
        data.setdefault('is_slit_smeared', False)
        self._invalidate_merge()
        if dataset_number == 1:
            self._data1 = data
            self._graph.plot_ds1(data['Q'], data['Intensity'], data.get('Error'))
        else:
            self._data2 = data
            self._graph.plot_ds2(data['Q'], data['Intensity'], data.get('Error'))
        self._init_cursors_from_data()
        self._update_cursor_display()
        self._status.setText(
            f"DS{dataset_number} reloaded{self._slit_suffix(data)}")

    # The three "Fit" boxes used to lock their field read-only, which meant an
    # optimised value could not be touched — the gap against Igor that issue
    # #35 is about. They now say one thing only: whether Optimize is free to
    # vary that parameter. The fields are always editable, and editing one
    # redraws the preview (see _schedule_live_update). Re-running Optimize
    # with the box still ticked overwrites a hand-tuned value, which is what
    # asking to optimise it means.

    def _check_has_fit_target(self) -> bool:
        """At least one of Fit-scale / Fit-background must be enabled —
        otherwise there is nothing for the optimizer to fit (Q-shift alone
        is not a target)."""
        if not self._fit_scale_chk.isChecked() and not self._fit_bg_chk.isChecked():
            QMessageBox.warning(
                self, "Nothing to Optimize",
                "Enable 'Fit' for Scale and/or Background — Q shift alone "
                "has nothing to fit against."
            )
            return False
        return True

    def _on_mode_changed(self, _idx: int) -> None:
        # set_mode() rebuilds the PlotItem and restores the second Y axis
        # itself, so there is nothing to re-apply here.
        self._graph.set_mode(self._mode_combo.currentData() or MODE_SAXS)
        self._update_cursor_display()

    def _on_ds2_right_toggled(self, checked: bool) -> None:
        # No save_state() here: no other view control saves on change, and
        # doing so made this one checkbox persist the whole panel's state at
        # whatever moment it was clicked. Saved on close and after Optimize.
        self._graph.set_ds2_right_axis(checked)

    def _on_filter_changed(self) -> None:
        """Re-run matching when a dataset filter changes while match mode is active."""
        if self._match_chk.isChecked():
            self._apply_match_filter()

    def _on_match_changed(self, _state) -> None:
        if self._match_chk.isChecked():
            self._apply_match_filter()
        else:
            # Restore full (filtered) lists
            self._ds1._apply_filter()
            self._ds2._apply_filter()
        self._check_enable_batch_btn()

    # ================================================================== #
    #  Core operations                                                     #
    # ================================================================== #

    def _optimize_merge(self) -> None:
        if self._data1 is None or self._data2 is None:
            QMessageBox.warning(self, "Missing Data", "Load both DS1 and DS2 first.")
            return
        if not self._check_has_fit_target():
            return

        q_min, q_max = self._graph.get_overlap_range()
        if q_min is None:
            QMessageBox.warning(self, "No Cursors", "Drag the cursors to set the overlap region.")
            return
        if q_min >= q_max:
            QMessageBox.warning(
                self, "Invalid Q Range",
                f"Left cursor ({q_min:.4g}) must be to the left of the right cursor ({q_max:.4g})."
            )
            return

        # Validate that overlap region has sufficient data
        q1, I1 = self._data1['Q'], self._data1['Intensity']
        q2, I2 = self._data2['Q'], self._data2['Intensity']
        n1 = int(np.sum((q1 >= q_min) & (q1 <= q_max) & (I1 > 0)))
        n2 = int(np.sum((q2 >= q_min) & (q2 <= q_max) & (I2 > 0)))
        if n1 < 2:
            QMessageBox.warning(
                self, "Insufficient DS1 Data",
                f"Only {n1} DS1 point(s) in the overlap Q range [{q_min:.4g}, {q_max:.4g}]. "
                "Move the cursors to a region with more DS1 data."
            )
            return
        if n2 < 1:
            QMessageBox.warning(
                self, "Insufficient DS2 Data",
                f"No DS2 points in the overlap Q range [{q_min:.4g}, {q_max:.4g}]. "
                "Move the cursors to a region with DS2 data."
            )
            return

        scale = self._scale_result.value()
        q_shift = self._qshift_result.value()
        background = self._bg_result.value()
        config = self._build_config(
            q_min, q_max,
            1.0 if scale is None else scale,
            0.0 if q_shift is None else q_shift,
            0.0 if background is None else background,
            fit_all=True,
        )

        _dI1 = self._data1.get('Error')
        dI1 = _dI1 if _dI1 is not None else I1 * 0.05
        _dI2 = self._data2.get('Error')
        dI2 = _dI2 if _dI2 is not None else I2 * 0.05

        self._status.setText("Optimising… please wait.")
        # repaint(), not processEvents(): show the message without dispatching
        # clicks into a half-finished operation (GUI rule, review section F).
        self._status.repaint()

        result = self._engine.optimize(q1, I1, dI1, q2, I2, dI2, config)
        self._last_result = result
        self._last_config = config

        # Update result displays
        self._scale_result.setText(f"{result.scale:.5g}")
        self._qshift_result.setText(f"{result.q_shift:.6g}")
        self._bg_result.setText(f"{result.background:.6g}")

        status_txt = (
            f"Optimise {'OK' if result.success else 'FAILED'} — "
            f"scale={result.scale:.4g}  BG={result.background:.4g}  "
            f"Q-shift={result.q_shift:.5g}  "
            f"χ²={result.chi_squared:.4g}  n_pts={result.n_overlap_points}"
        )
        self._status.setText(status_txt)

        # Compute merged arrays and plot preview
        dQ1 = self._data1.get('dQ')
        dQ2 = self._data2.get('dQ')
        q_m, I_m, dI_m, dQ_m = self._engine.merge(
            q1, I1, dI1, dQ1, q2, I2, dI2, dQ2, result, config
        )

        # Surface the merged slit-smearing provenance (and warn on mismatch).
        if result.is_slit_smeared_merged:
            self._status.setText(
                status_txt +
                f"   |  merged output is slit smeared (dQl={result.slit_length_merged:.4g} 1/Å)")
        if result.slit_warning:
            QMessageBox.warning(self, "Slit-length mismatch", result.slit_warning)
        self._last_q_merged = q_m
        self._last_I_merged = I_m
        self._last_dI_merged = dI_m
        self._last_dQ_merged = dQ_m

        self._graph.plot_merged(q_m, I_m)
        self._save_btn.setEnabled(self._out_folder is not None)
        self.save_state()

    # ------------------------------------------------------------------ #
    #  Live preview — recompute without optimising                         #
    # ------------------------------------------------------------------ #

    def _build_config(self, q_min: float, q_max: float, scale: float,
                      q_shift: float, background: float,
                      *, fit_all: bool) -> MergeConfig:
        """Assemble a MergeConfig from the controls plus the three values.

        *fit_all* False forces every fit flag off, which is what the live
        preview wants: apply exactly these numbers and merge, do not optimise.
        Both callers go through here so the two paths cannot drift — the kind
        of divergence that makes a preview disagree with what Save writes.
        """
        qshift_map = {"None": 0, "DS1": 1, "DS2": 2}
        return MergeConfig(
            q_overlap_min=q_min,
            q_overlap_max=q_max,
            fit_scale=fit_all and self._fit_scale_chk.isChecked(),
            scale_dataset=self._scale_ds_combo.currentIndex() + 1,   # 0→1, 1→2
            fixed_scale_value=scale,
            fit_qshift=fit_all and self._fit_qshift_chk.isChecked(),
            fixed_qshift_value=q_shift,
            qshift_dataset=qshift_map[self._qshift_combo.currentText()],
            fit_background=fit_all and self._fit_bg_chk.isChecked(),
            fixed_background_value=background,
            method=self._method_combo.currentData() or 'interpolation',
            split_at_left_cursor=self._split_chk.isChecked(),
            slit_length_ds1=float(self._data1.get('slit_length', 0.0) or 0.0),
            slit_length_ds2=float(self._data2.get('slit_length', 0.0) or 0.0),
        )

    def _schedule_live_update(self) -> None:
        """Ask for a preview redraw, at most once per timer interval."""
        self._live_pending = True
        if not self._live_timer.isActive():
            self._live_timer.start()

    def _do_live_update(self) -> None:
        """Re-merge at the current field values and redraw. No optimiser.

        This is the hand-tuning path: ``merge()`` takes a plain
        :class:`MergeResult`, so the three numbers on screen can be handed
        straight to it with every fit flag off. Optimize is not involved and
        nothing is re-fitted — which is the point, because the case this
        serves is data where Optimize does not converge to anything useful.
        """
        if not self._live_pending:
            return
        self._live_pending = False
        if self._data1 is None or self._data2 is None:
            return

        q_min, q_max = self._graph.get_overlap_range()
        if q_min is None:
            return

        scale = self._scale_result.value()
        q_shift = self._qshift_result.value()
        background = self._bg_result.value()
        if scale is None or q_shift is None or background is None:
            return      # mid-typing; wait for a value that parses

        config = self._build_config(q_min, q_max, scale, q_shift, background,
                                    fit_all=False)
        result = MergeResult(
            scale=scale, q_shift=q_shift, background=background,
            success=True, message='manual',
        )

        q1, I1 = self._data1['Q'], self._data1['Intensity']
        q2, I2 = self._data2['Q'], self._data2['Intensity']
        _dI1 = self._data1.get('Error')
        dI1 = _dI1 if _dI1 is not None else I1 * 0.05
        _dI2 = self._data2.get('Error')
        dI2 = _dI2 if _dI2 is not None else I2 * 0.05

        try:
            q_m, I_m, dI_m, dQ_m = self._engine.merge(
                q1, I1, dI1, self._data1.get('dQ'),
                q2, I2, dI2, self._data2.get('dQ'),
                result, config,
            )
        except Exception as exc:
            self._status.setText(f"Preview failed: {exc}")
            return

        self._last_result = result
        self._last_config = config
        self._last_q_merged = q_m
        self._last_I_merged = I_m
        self._last_dI_merged = dI_m
        self._last_dQ_merged = dQ_m

        self._graph.plot_merged(q_m, I_m)
        self._save_btn.setEnabled(self._out_folder is not None)
        self._status.setText(
            f"Manual — scale={scale:.4g}  BG={background:.4g}  "
            f"Q-shift={q_shift:.5g}  ({len(q_m)} points; "
            f"Save writes exactly this curve)"
        )

        # A nudge that lands while the timer is still running leaves the flag
        # set; run again so the last value the user chose is the one drawn.
        if self._live_pending and not self._live_timer.isActive():
            self._live_timer.start()

    def _save_merged(self) -> None:
        if self._last_q_merged is None:
            QMessageBox.warning(self, "No Result", "Run 'Optimize Merge' first.")
            return
        if not self._out_folder:
            QMessageBox.warning(self, "No Output Folder", "Select an output folder first.")
            return

        from pyirena.io.nxcansas_data_merge import save_merged_data

        ds1_path = Path(self._data1['filepath'])
        ds2_path = Path(self._data2['filepath']) if self._data2 else None

        merge_result_dict = self._build_provenance_dict()
        try:
            out = save_merged_data(
                output_folder=Path(self._out_folder),
                ds1_path=ds1_path,
                ds1_is_nxcansas=self._data1.get('is_nxcansas', False),
                q=self._last_q_merged,
                I=self._last_I_merged,
                dI=self._last_dI_merged,
                dQ=self._last_dQ_merged,
                merge_result_dict=merge_result_dict,
                ds2_path=ds2_path,
            )
            self._status.setText(f"Saved → {out}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Error", str(exc))
            self._status.setText(f"Save error: {exc}")

    def _batch_merge(self) -> None:
        """Process file pairs sequentially.

        Pair source priority:
        1. Selected files — if both lists have selections, zip them in order
           (first selected DS1 with first selected DS2, etc.).
        2. Matched pairs — fall back to the 'Match files' auto-match.
        """
        sel1 = self._ds1.get_selected_filenames()
        sel2 = self._ds2.get_selected_filenames()
        if sel1 and sel2:
            if len(sel1) != len(sel2):
                # Pairing by row position with unequal counts used to drop
                # the extra files silently (review #34).
                QMessageBox.warning(
                    self, "Unequal Selections",
                    f"{len(sel1)} DS1 file(s) and {len(sel2)} DS2 file(s) are selected. "
                    "Hand-selected files are paired by position, so select the same "
                    "number in both lists, or use 'Match files'.")
                return
            pairs = list(zip(sel1, sel2))
        else:
            pairs = self._get_matched_pairs()
        if not pairs:
            QMessageBox.warning(self, "No Pairs",
                                "Select files in both lists, or enable 'Match files'.")
            return
        if not self._out_folder:
            QMessageBox.warning(self, "No Output Folder", "Select an output folder first.")
            return
        if not self._check_has_fit_target():
            return
        if not self._confirm_pairs(pairs):
            self._status.setText("Batch merge cancelled.")
            return

        from pyirena.io.nxcansas_data_merge import save_merged_data

        qshift_map = {"None": 0, "DS1": 1, "DS2": 2}
        q_min, q_max = self._graph.get_overlap_range()
        if q_min is None or q_min >= q_max:
            QMessageBox.warning(self, "Q Range",
                                "Set the overlap Q range with cursors before batch run.")
            return

        n_ok = 0
        failures: list = []  # list of (f1, f2, reason) for the summary dialog
        total = len(pairs)

        try:
            fixed_scale = float(self._scale_result.text())
        except ValueError:
            fixed_scale = 1.0
        try:
            fixed_qshift = float(self._qshift_result.text())
        except ValueError:
            fixed_qshift = 0.0
        try:
            fixed_bg = float(self._bg_result.text())
        except ValueError:
            fixed_bg = 0.0

        import numpy as _np

        for idx, (f1, f2) in enumerate(pairs, 1):
            # ── Progress ───────────────────────────────────────────────────────
            self._status.setText(f"Merging {idx}/{total}: {f1} …")
            # repaint(), not processEvents(): show the message without dispatching
            # clicks into a half-finished operation (GUI rule, review section F).
            self._status.repaint()

            # ── Wrap everything — including load — in one broad guard ──────────
            # We catch BaseException (not just Exception) so that unusual errors
            # from C extensions or scipy never escape silently.  KeyboardInterrupt
            # and SystemExit are re-raised so the user can still abort.
            try:
                path1 = os.path.join(self._ds1.current_folder, f1)
                path2 = os.path.join(self._ds2.current_folder, f2)

                # quiet=True suppresses the modal QMessageBox in _load_file;
                # errors are handled here instead.
                d1 = self._load_file(path1, self._ds1.get_file_type(), quiet=True)
                d2 = self._load_file(path2, self._ds2.get_file_type(), quiet=True)
                if d1 is None or d2 is None:
                    which = []
                    if d1 is None:
                        which.append("DS1")
                    if d2 is None:
                        which.append("DS2")
                    raise RuntimeError(f"could not load {' and '.join(which)}")

                q1, I1 = d1['Q'], d1['Intensity']
                q2, I2 = d2['Q'], d2['Intensity']
                _dI1 = d1.get('Error')
                dI1 = _dI1 if _dI1 is not None else I1 * 0.05
                _dI2 = d2.get('Error')
                dI2 = _dI2 if _dI2 is not None else I2 * 0.05

                # ── Validate data quality ─────────────────────────────────────
                for label, q, I in (('DS1', q1, I1), ('DS2', q2, I2)):
                    valid = _np.isfinite(q) & _np.isfinite(I) & (q > 0) & (I > 0)
                    if not _np.any(valid):
                        raise RuntimeError(
                            f"{label} has no valid (finite, positive) data points")
                    if int(_np.sum(valid)) < 3:
                        raise RuntimeError(
                            f"{label} has fewer than 3 valid data points")

                # Use only finite Q values for the overlap check
                q1_max = float(q1[_np.isfinite(q1)].max())
                q2_min = float(q2[_np.isfinite(q2)].min())
                if q1_max <= q2_min:
                    raise RuntimeError(
                        f"no Q overlap: DS1 ends at {q1_max:.4g}, "
                        f"DS2 starts at {q2_min:.4g}")
                if q_min >= q1_max or q_max <= q2_min:
                    raise RuntimeError(
                        f"cursor range [{q_min:.4g}, {q_max:.4g}] "
                        f"is outside the data overlap region")

                # ── Merge ─────────────────────────────────────────────────────
                config = MergeConfig(
                    q_overlap_min=q_min, q_overlap_max=q_max,
                    fit_scale=self._fit_scale_chk.isChecked(),
                    scale_dataset=self._scale_ds_combo.currentIndex() + 1,
                    fixed_scale_value=fixed_scale,
                    fit_qshift=self._fit_qshift_chk.isChecked(),
                    fixed_qshift_value=fixed_qshift,
                    qshift_dataset=qshift_map[self._qshift_combo.currentText()],
                    fit_background=self._fit_bg_chk.isChecked(),
                    fixed_background_value=fixed_bg,
                    method=self._method_combo.currentData() or 'interpolation',
                    split_at_left_cursor=self._split_chk.isChecked(),
                    slit_length_ds1=float(d1.get('slit_length', 0.0) or 0.0),
                    slit_length_ds2=float(d2.get('slit_length', 0.0) or 0.0),
                )
                result = self._engine.optimize(q1, I1, dI1, q2, I2, dI2, config)
                if not result.success:
                    # Never save an unfitted merge as a success (review #34):
                    # with no DS1 point in the cursor range the optimiser
                    # returns scale 1 and success=False.
                    raise RuntimeError(
                        f"optimisation failed: {result.message or 'did not converge'}")
                q_m, I_m, dI_m, dQ_m = self._engine.merge(
                    q1, I1, dI1, d1.get('dQ'), q2, I2, dI2, d2.get('dQ'), result, config
                )
                prov = {
                    'scale': result.scale, 'q_shift': result.q_shift,
                    'background': result.background, 'chi_squared': result.chi_squared,
                    'n_overlap_points': result.n_overlap_points,
                    'q_overlap_min': config.q_overlap_min, 'q_overlap_max': config.q_overlap_max,
                    'scale_dataset': config.scale_dataset, 'fit_scale': config.fit_scale,
                    'qshift_dataset': config.qshift_dataset, 'fit_qshift': config.fit_qshift,
                    'fit_background': config.fit_background,
                    'split_at_left_cursor': config.split_at_left_cursor,
                    'slit_length_ds1': config.slit_length_ds1,
                    'slit_length_ds2': config.slit_length_ds2,
                    'slit_length_merged': result.slit_length_merged,
                    'is_slit_smeared_merged': result.is_slit_smeared_merged,
                }
                out = save_merged_data(
                    output_folder=Path(self._out_folder),
                    ds1_path=Path(path1),
                    ds1_is_nxcansas=d1.get('is_nxcansas', False),
                    q=q_m, I=I_m, dI=dI_m, dQ=dQ_m,
                    merge_result_dict=prov,
                    ds2_path=Path(path2),
                )
                log.info("[batch] OK  %s + %s → %s  scale=%.4g  BG=%.4g",
                         f1, f2, out.name, result.scale, result.background)
                n_ok += 1

            except (KeyboardInterrupt, SystemExit):
                raise  # always let the user abort
            except BaseException as exc:
                reason = str(exc) or type(exc).__name__
                log.warning("[batch] FAIL %s + %s: %s", f1, f2, reason)
                failures.append((f1, f2, reason))

        n_fail = len(failures)
        msg = f"Batch done: {n_ok} merged OK, {n_fail} skipped/failed."
        self._status.setText(msg)

        if failures:
            detail_lines = [f"  • {f1}  +  {f2}\n    {reason}"
                            for f1, f2, reason in failures]
            detail = "\n".join(detail_lines)
            QMessageBox.warning(
                self, "Batch Complete — Some Pairs Failed",
                f"{msg}\n\nSkipped / failed pairs:\n{detail}",
            )
        else:
            QMessageBox.information(self, "Batch Complete", msg)

    def _confirm_pairs(self, pairs: List[Tuple[str, str]]) -> bool:
        """Show the DS1 + DS2 pairs about to be merged; True to go ahead."""
        shown = pairs[:40]
        lines = [f"{a}  +  {b}" for a, b in shown]
        if len(pairs) > len(shown):
            lines.append(f"… and {len(pairs) - len(shown)} more")
        box = QMessageBox(self)
        box.setWindowTitle("Confirm Batch Merge")
        box.setIcon(QMessageBox.Icon.Question)
        box.setText(f"Merge {len(pairs)} pair(s)? Check that each DS1 file is "
                    "paired with the right DS2 file.")
        box.setDetailedText("\n".join(f"{a}  +  {b}" for a, b in pairs))
        box.setInformativeText("\n".join(lines))
        box.setStandardButtons(QMessageBox.StandardButton.Ok
                               | QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(QMessageBox.StandardButton.Ok)
        return box.exec() == QMessageBox.StandardButton.Ok

    # ================================================================== #
    #  File matching                                                       #
    # ================================================================== #

    def _apply_match_filter(self) -> None:
        files1 = self._ds1.get_filtered_files()
        files2 = self._ds2.get_filtered_files()
        pairs = self._engine.match_files(
            files1, files2, self._ds1.get_strip_pattern(), self._ds2.get_strip_pattern()
        )
        matched1 = [p[0] for p in pairs]
        matched2 = [p[1] for p in pairs]
        self._ds1.set_displayed_files(matched1)
        self._ds2.set_displayed_files(matched2)
        self._status.setText(
            f"Match mode: {len(pairs)} paired file(s) shown. "
            "Lines correspond to matched pairs."
        )

    def _get_matched_pairs(self) -> List[Tuple[str, str]]:
        if not self._match_chk.isChecked():
            return []
        files1 = self._ds1.get_filtered_files()
        files2 = self._ds2.get_filtered_files()
        return self._engine.match_files(
            files1, files2, self._ds1.get_strip_pattern(), self._ds2.get_strip_pattern()
        )

    # ================================================================== #
    #  JSON config save/load                                              #
    # ================================================================== #

    def _save_json_config(self) -> None:
        start_dir = str(Path(self._ds1.current_folder or Path.home()).parent)
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Merge Config", os.path.join(start_dir, "merge_config.json"),
            "JSON files (*.json)"
        )
        if not path:
            return
        cfg = self._current_config_dict()
        try:
            with open(path, 'w', encoding='utf-8') as fh:
                json.dump(cfg, fh, indent=2)
            self._status.setText(f"Config saved → {os.path.basename(path)}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Error", str(exc))

    def _load_json_config(self, path: Optional[str] = None) -> None:
        if path is None:
            start_dir = str(Path(self._ds1.current_folder or Path.home()).parent)
            path, _ = QFileDialog.getOpenFileName(
                self, "Load Merge Config", start_dir, "JSON files (*.json)"
            )
        if not path:
            return
        try:
            with open(path, encoding='utf-8') as fh:
                cfg = json.load(fh)
        except Exception as exc:
            QMessageBox.critical(self, "Load Error", str(exc))
            return
        self._apply_config_dict(cfg)
        self._status.setText(f"Config loaded from {os.path.basename(path)}")

    # ================================================================== #
    #  State persistence                                                   #
    # ================================================================== #

    def load_state(self) -> None:
        s = self._sm.get('data_merge') or {}

        # Sort mode first, so the file lists are built in the remembered order
        # rather than being sorted twice.
        self._ds1.set_sort_index(int(s.get('sort_index1', DEFAULT_SORT_INDEX)))
        self._ds2.set_sort_index(int(s.get('sort_index2', DEFAULT_SORT_INDEX)))

        folder1 = s.get('folder1')
        folder2 = s.get('folder2')
        if folder1 and os.path.isdir(folder1):
            self._ds1.type_combo.setCurrentText(s.get('file_type1', 'HDF5 Nexus'))
            self._ds1.set_folder(folder1)
        if folder2 and os.path.isdir(folder2):
            self._ds2.type_combo.setCurrentText(s.get('file_type2', 'HDF5 Nexus'))
            self._ds2.set_folder(folder2)

        out = s.get('output_folder')
        if out and os.path.isdir(out):
            self._out_folder = out
            self._out_folder_label.setText(os.path.basename(out))
            self._out_folder_label.setToolTip(out)
        else:
            self._out_folder: Optional[str] = None

        self._fit_scale_chk.setChecked(bool(s.get('fit_scale', True)))
        idx = s.get('scale_dataset', 2)
        self._scale_ds_combo.setCurrentIndex(int(idx) - 1)
        qshift_ds = int(s.get('qshift_dataset', 0))
        self._qshift_combo.setCurrentIndex(qshift_ds)
        self._fit_qshift_chk.setChecked(bool(s.get('fit_qshift', False)))
        self._fit_bg_chk.setChecked(bool(s.get('fit_background', True)))
        self._split_chk.setChecked(bool(s.get('split_at_left_cursor', False)))

        # Pre-#35 states hold only 'saxs' or 'waxs'; an unknown value (or a
        # newer one read by an older build) falls back to SAXS.
        mode = s.get('plot_mode', MODE_SAXS)
        idx = self._mode_combo.findData(mode)
        self._mode_combo.setCurrentIndex(idx if idx >= 0 else 0)
        self._ds2_right_chk.setChecked(bool(s.get('ds2_right_axis', False)))

        self._match_chk.setChecked(bool(s.get('match_files', False)))

        self._ds1.filter_edit.setText(s.get('filter1', ''))
        self._ds2.filter_edit.setText(s.get('filter2', ''))
        self._ds1.strip_edit.setText(s.get('strip1', ''))
        self._ds2.strip_edit.setText(s.get('strip2', ''))

    def save_state(self) -> None:
        q_min, q_max = self._graph.get_overlap_range()
        self._sm.update('data_merge', {
            'folder1': self._ds1.current_folder,
            'folder2': self._ds2.current_folder,
            'file_type1': self._ds1.get_file_type(),
            'file_type2': self._ds2.get_file_type(),
            'filter1': self._ds1.filter_edit.text(),
            'filter2': self._ds2.filter_edit.text(),
            'strip1': self._ds1.strip_edit.text(),
            'strip2': self._ds2.strip_edit.text(),
            'sort_index1': self._ds1.get_sort_index(),
            'sort_index2': self._ds2.get_sort_index(),
            'output_folder': self._out_folder,
            'q_overlap_min': q_min,
            'q_overlap_max': q_max,
            'fit_scale': self._fit_scale_chk.isChecked(),
            'scale_dataset': self._scale_ds_combo.currentIndex() + 1,
            'qshift_dataset': self._qshift_combo.currentIndex(),
            'fit_qshift': self._fit_qshift_chk.isChecked(),
            'fit_background': self._fit_bg_chk.isChecked(),
            'split_at_left_cursor': self._split_chk.isChecked(),
            'plot_mode': self._mode_combo.currentData() or MODE_SAXS,
            'ds2_right_axis': self._ds2_right_chk.isChecked(),
            'match_files': self._match_chk.isChecked(),
        })
        self._sm.save()

    def closeEvent(self, event) -> None:
        self.save_state()
        super().closeEvent(event)

    def hideEvent(self, event) -> None:
        """Save state whenever the window is hidden (e.g. Cmd+W on macOS)."""
        self.save_state()
        super().hideEvent(event)

    # ================================================================== #
    #  Private helpers                                                     #
    # ================================================================== #

    def _load_file(self, filepath: str, file_type: str,
                   quiet: bool = False) -> Optional[dict]:
        """Load a SAS data file according to the selected file type.

        When *quiet* is True (batch context) errors are printed to stdout
        rather than shown as a modal dialog, so the batch loop is not blocked.
        """
        from pyirena.io.hdf5 import (
            complete_uncertainty,
            readGenericNXcanSAS,
            readSimpleHDF5,
            readTextFile,
        )
        from pyirena.io.text_import import clean_sas_arrays
        from pyirena.state.state_manager import text_import_settings
        fp = Path(filepath)
        try:
            if file_type == "Text (.dat/.txt/.csv)":
                # Same Q-unit and generated-uncertainty choices as every other
                # text import (Configure → Text File Options).
                _ti = text_import_settings(self._sm)
                data = readTextFile(str(fp.parent), fp.name, **_ti)
                if data is not None:
                    Q, I, E, dQ, _ = clean_sas_arrays(
                        data['Q'], data['Intensity'], data.get('Error'),
                        data.get('dQ'),
                        error_fraction=_ti['error_fraction'],
                    )
                    data['Q'] = Q
                    data['Intensity'] = I
                    data['Error'] = E
                    data['dQ'] = dQ
                data['is_nxcansas'] = False
            elif file_type == "HDF5 Generic":
                data = complete_uncertainty(readSimpleHDF5(str(fp.parent), fp.name), fp.name)
                data['is_nxcansas'] = False
            else:  # HDF5 Nexus
                data = readGenericNXcanSAS(str(fp.parent), fp.name)
                data['is_nxcansas'] = True
            data['filepath'] = filepath
            # Slit-smearing provenance: NXcanSAS files carry it (dQl); text /
            # generic-HDF5 files do not, so default to pinhole.  These drive the
            # merged output's slit provenance (dQl written to the merged file).
            data.setdefault('slit_length', 0.0)
            data.setdefault('is_slit_smeared', False)
            return data
        except Exception as exc:
            if quiet:
                log.warning("[batch] load error %s: %s", fp.name, exc)
            else:
                QMessageBox.warning(self, "Load Error",
                                    f"Could not read {fp.name}:\n{exc}")
            return None

    def _data_q_span(self) -> Optional[Tuple[float, float]]:
        """(lowest, highest) Q over both loaded datasets, or None."""
        if self._data1 is None or self._data2 is None:
            return None
        q1, q2 = self._data1['Q'], self._data2['Q']
        return (min(float(q1.min()), float(q2.min())),
                max(float(q1.max()), float(q2.max())))

    def _default_overlap_range(self) -> Optional[Tuple[float, float]]:
        """Default cursor Q's: the middle 80% of where DS1 and DS2 overlap."""
        if self._data1 is None or self._data2 is None:
            return None
        q1, q2 = self._data1['Q'], self._data2['Q']
        q_ov_lo = max(float(q1.min()), float(q2.min()))
        q_ov_hi = min(float(q1.max()), float(q2.max()))
        if q_ov_lo >= q_ov_hi:
            # No real overlap — place cursors 20% inside each dataset's range
            q_ov_lo = float(q1.max()) * 0.8
            q_ov_hi = float(q2.min()) * 1.2
        # Trim 10% on each side to avoid edge artefacts
        span = q_ov_hi - q_ov_lo
        return q_ov_lo + 0.1 * span, q_ov_hi - 0.1 * span

    def _overlap_is_sane(self, q_min, q_max) -> bool:
        """Can these saved/loaded cursor Q's be trusted?

        They must be finite, positive, ordered, and touch the Q span of the
        loaded data. A state file written by an older version could hold
        log10(Q) in place of Q (negative numbers); those fail here and the
        default is used instead.
        """
        if not (DataMergeGraphWindow._usable_q(q_min)
                and DataMergeGraphWindow._usable_q(q_max)):
            return False
        if float(q_min) >= float(q_max):
            return False
        span = self._data_q_span()
        return span is None or (float(q_max) > span[0] and float(q_min) < span[1])

    def _reset_cursors(self) -> None:
        """Put cursors A and B at the default overlap range (recovery).

        Wired to the "Reset cursors" button, and called automatically when the
        cursors turn out to be unusable.
        """
        default = self._default_overlap_range()
        if default is None:
            self._status.setText("Load DS1 and DS2 first — the default overlap "
                                 "comes from their Q ranges.")
            return
        self._graph.init_cursors(*default)
        self._update_cursor_display()
        self._status.setText(
            f"Cursors reset to Q = {default[0]:.4g} … {default[1]:.4g} Å⁻¹.")

    def _init_cursors_from_data(self) -> None:
        """Place cursors at the intersection of DS1 and DS2 Q ranges."""
        default = self._default_overlap_range()
        if default is None:
            return
        q_min, q_max = default

        # Check if state has a saved Q range
        s = self._sm.get('data_merge') or {}
        saved_min = s.get('q_overlap_min')
        saved_max = s.get('q_overlap_max')
        if saved_min is not None and saved_max is not None:
            if self._overlap_is_sane(saved_min, saved_max):
                q_min, q_max = float(saved_min), float(saved_max)
            else:
                log.warning("Ignoring saved overlap Q range (%r, %r); using the "
                            "default.", saved_min, saved_max)

        # Don't move cursors the user has already placed — but do replace ones
        # that cannot be used.
        if self._graph.get_overlap_range()[0] is None:
            self._graph.init_cursors(q_min, q_max)
        self._update_cursor_display()

    def _update_cursor_display(self) -> None:
        q_min, q_max = self._graph.get_overlap_range()
        if q_min is not None:
            self._q_min_edit.setText(f"{q_min:.5g}")
            self._q_max_edit.setText(f"{q_max:.5g}")
            return
        self._q_min_edit.setText("")
        self._q_max_edit.setText("")
        # Cursors exist but cannot be decoded to a Q (NaN, ≤ 0): recover rather
        # than leave the user with invisible cursors. Guarded so a default that
        # is itself unusable cannot loop.
        if (self._graph._cursor_a is not None and not self._healing_cursors
                and self._default_overlap_range() is not None):
            self._healing_cursors = True
            try:
                self._reset_cursors()
            finally:
                self._healing_cursors = False

    def _on_ds1_folder_changed(self, _folder: str) -> None:
        """Called when the user selects a new DS1 folder via the button."""
        self._invalidate_merge()
        # Clear output folder — the old path is no longer relevant for the new dataset.
        self._out_folder = None
        self._out_folder_label.setText("(not set)")
        self._out_folder_label.setToolTip("")
        # Uncheck Match — existing pairs are invalid after a folder change.
        if self._match_chk.isChecked():
            self._match_chk.setChecked(False)

    def _on_ds2_folder_changed(self, _folder: str) -> None:
        """Called when the user selects a new DS2 folder via the button."""
        self._invalidate_merge()
        # Uncheck Match — existing pairs are invalid after a folder change.
        if self._match_chk.isChecked():
            self._match_chk.setChecked(False)

    def _create_default_output_folder(self) -> None:
        """Create '<DS1 folder name>_merged' next to the DS1 folder and set it."""
        folder1 = self._ds1.current_folder
        if not folder1:
            QMessageBox.warning(self, "No DS1 Folder",
                                "Select a DS1 folder first.")
            return
        p = Path(folder1)
        default = p.parent / f"{p.name}_merged"
        try:
            default.mkdir(parents=True, exist_ok=True)
        except Exception as exc:
            QMessageBox.critical(self, "Create Folder Error",
                                 f"Could not create {default}:\n{exc}")
            return
        self._out_folder = str(default)
        self._out_folder_label.setText(default.name)
        self._out_folder_label.setToolTip(str(default))
        self._save_btn.setEnabled(self._last_q_merged is not None)
        self._status.setText(f"Output folder: {default.name}")
        self.save_state()

    def _select_existing_output_folder(self) -> None:
        """Open a folder-selection dialog to choose an existing output folder."""
        if self._out_folder:
            start = self._out_folder
        elif self._ds1.current_folder:
            start = str(Path(self._ds1.current_folder).parent)
        else:
            start = str(Path.home())
        folder = QFileDialog.getExistingDirectory(
            self, "Select Output Folder", start
        )
        if folder:
            self._out_folder = folder
            self._out_folder_label.setText(os.path.basename(folder))
            self._out_folder_label.setToolTip(folder)
            self._save_btn.setEnabled(self._last_q_merged is not None)
            self.save_state()

    def _invalidate_merge(self) -> None:
        """Forget the merged curve and disable Save.

        Called from every path that changes DS1 or DS2 (loading, reloading
        the other smearing copy, changing folder): Save used to write the
        previous pair's merged curve under the newly loaded file's name
        (review #29).
        """
        self._last_result = None
        self._last_config = None
        self._last_q_merged = None
        self._last_I_merged = None
        self._last_dI_merged = None
        self._last_dQ_merged = None
        try:
            self._graph.clear_merged()
        except Exception:
            log.debug("clear_merged failed", exc_info=True)
        self._save_btn.setEnabled(False)

    def _check_enable_buttons(self) -> None:
        both_loaded = self._data1 is not None and self._data2 is not None
        self._optimize_btn.setEnabled(both_loaded)
        self._check_enable_batch_btn()

    def _check_enable_batch_btn(self) -> None:
        has_folders = (
            self._ds1.current_folder is not None
            and self._ds2.current_folder is not None
        )
        has_match = self._match_chk.isChecked()
        has_selection = (
            len(self._ds1.file_list.selectedItems()) > 0
            and len(self._ds2.file_list.selectedItems()) > 0
        )
        self._batch_btn.setEnabled(has_folders and (has_match or has_selection))

    def _build_provenance_dict(self) -> dict:
        r = self._last_result
        c = self._last_config
        if r is None or c is None:
            return {}
        return {
            'scale': r.scale, 'q_shift': r.q_shift, 'background': r.background,
            'chi_squared': r.chi_squared, 'n_overlap_points': r.n_overlap_points,
            'q_overlap_min': c.q_overlap_min, 'q_overlap_max': c.q_overlap_max,
            'scale_dataset': c.scale_dataset, 'fit_scale': c.fit_scale,
            'qshift_dataset': c.qshift_dataset, 'fit_qshift': c.fit_qshift,
            'fit_background': c.fit_background,
            'split_at_left_cursor': c.split_at_left_cursor,
            'slit_length_ds1': c.slit_length_ds1,
            'slit_length_ds2': c.slit_length_ds2,
            'slit_length_merged': r.slit_length_merged,
            'is_slit_smeared_merged': r.is_slit_smeared_merged,
        }

    def _current_config_dict(self) -> dict:
        q_min, q_max = self._graph.get_overlap_range()
        qshift_map = {"None": 0, "DS1": 1, "DS2": 2}
        return {
            "version": "1.0",
            "q_overlap_min": q_min,
            "q_overlap_max": q_max,
            "fit_scale": self._fit_scale_chk.isChecked(),
            "scale_dataset": self._scale_ds_combo.currentIndex() + 1,
            "fit_qshift": self._fit_qshift_chk.isChecked(),
            "qshift_dataset": qshift_map[self._qshift_combo.currentText()],
            "fit_background": self._fit_bg_chk.isChecked(),
            "split_at_left_cursor": self._split_chk.isChecked(),
        }

    def _apply_config_dict(self, cfg: dict) -> None:
        qds_map = {0: "None", 1: "DS1", 2: "DS2"}
        self._fit_scale_chk.setChecked(bool(cfg.get('fit_scale', True)))
        sds = int(cfg.get('scale_dataset', 2))
        self._scale_ds_combo.setCurrentIndex(sds - 1)
        self._fit_qshift_chk.setChecked(bool(cfg.get('fit_qshift', False)))
        qds = int(cfg.get('qshift_dataset', 0))
        self._qshift_combo.setCurrentText(qds_map.get(qds, "None"))
        self._fit_bg_chk.setChecked(bool(cfg.get('fit_background', True)))
        self._split_chk.setChecked(bool(cfg.get('split_at_left_cursor', False)))

        q_min = cfg.get('q_overlap_min')
        q_max = cfg.get('q_overlap_max')
        if q_min is not None and q_max is not None:
            if self._overlap_is_sane(q_min, q_max):
                self._graph.init_cursors(float(q_min), float(q_max))
            else:
                log.warning("Ignoring overlap Q range (%r, %r) in config.", q_min, q_max)
            self._update_cursor_display()


# ---------------------------------------------------------------------------
# Utility widget helpers
# ---------------------------------------------------------------------------

def _vline() -> QFrame:
    """Vertical separator line for use in QHBoxLayout."""
    sep = QFrame()
    sep.setFrameShape(QFrame.Shape.VLine)
    sep.setFrameShadow(QFrame.Shadow.Sunken)
    return sep


def _hline() -> QFrame:
    """Horizontal separator line for use in QVBoxLayout."""
    sep = QFrame()
    sep.setFrameShape(QFrame.Shape.HLine)
    sep.setFrameShadow(QFrame.Shadow.Sunken)
    return sep


# ===========================================================================
# CLI entry point
# ===========================================================================

def main() -> None:
    """Entry point: ``pyirena-datamerge``.

    With no arguments: launches the full GUI.
    With ``--file1`` and ``--file2``: runs a headless merge (no Qt needed).
    With ``--folder1`` and/or ``--folder2``: launches GUI with pre-filled folders.
    """
    from pyirena.logging_setup import install_excepthook, setup_logging
    setup_logging("gui")
    install_excepthook()
    import argparse

    parser = argparse.ArgumentParser(
        prog='pyirena-datamerge',
        description='Merge two SAS datasets (USAXS+SAXS, SAXS+WAXS, etc.).',
    )
    parser.add_argument('--folder1', metavar='DIR',
                        help='DS1 folder (lower Q).  Pre-populates GUI.')
    parser.add_argument('--folder2', metavar='DIR',
                        help='DS2 folder (higher Q).  Pre-populates GUI.')
    parser.add_argument('--file1', metavar='FILE',
                        help='DS1 single file — triggers headless merge mode.')
    parser.add_argument('--file2', metavar='FILE',
                        help='DS2 single file — triggers headless merge mode.')
    parser.add_argument('--config', metavar='JSON',
                        help='JSON config file with merge parameters.')
    parser.add_argument('--match', action='store_true',
                        help='Enable file-matching mode in GUI.')
    parser.add_argument('--output', metavar='DIR',
                        help='Output folder for headless mode.')

    args = parser.parse_args()

    if args.file1 and args.file2:
        # Headless mode — no Qt
        from pyirena.batch import merge_data
        result = merge_data(
            args.file1, args.file2,
            config_file=args.config,
            output_folder=args.output,
        )
        sys.exit(0 if (result and result.get('success')) else 1)

    # GUI mode
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)
    apply_theme(app)

    window = DataMergePanel()
    if args.folder1:
        window.set_folder(1, args.folder1)
    if args.folder2:
        window.set_folder(2, args.folder2)
    if args.match:
        window._match_chk.setChecked(True)

    window.show()
    sys.exit(app.exec())


if __name__ == '__main__':
    main()
