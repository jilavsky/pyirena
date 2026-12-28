"""
data_manipulation_panel.py — GUI panel and CLI entry point for the Data Manipulation tool.

Provides scaling, trimming, rebinning, averaging, subtracting, and dividing
of SAS datasets.

Entry points
------------
* ``DataManipulationPanel`` — standalone QWidget; launched from the Data Selector hub.
* ``main()`` — ``pyirena-datamanip`` CLI command.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Callable, List, Optional

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.data_manipulation import (
    DataManipulation,
    DivideConfig,
    ManipResult,
    RebinConfig,
    ScaleConfig,
    SubtractConfig,
    TrimConfig,
)
from pyirena.core.file_sorting import SORT_LABELS, SORT_TOOLTIP, sort_names
from pyirena.core.file_types import FILE_TYPES, files_in_folder
from pyirena.gui._qt import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QColor,
    QComboBox,
    QDesktopServices,
    QDoubleSpinBox,
    QDoubleValidator,
    QFileDialog,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QIcon,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QPixmap,
    QPushButton,
    QScrollArea,
    QSpinBox,
    Qt,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTimer,
    QUrl,
    QVBoxLayout,
    QWidget,
)
from pyirena.gui.file_drop import (
    drop_hint,
    enable_file_drop,
    first_folder,
    select_dropped_in_list,
)
from pyirena.gui.file_filter import FILTER_PLACEHOLDER, FILTER_TOOLTIP, filter_names
from pyirena.gui.sas_plot import (
    SASPlotStyle,
    _SafeInfiniteLine,
    get_cursor_q_range,
    make_cursors,
    make_sas_plot,
    note_plotted_data,
    set_robust_y_range,
)
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.table_utils import (
    NumericTableWidgetItem,
    attach_table_copy,
    enable_table_sorting,
    make_numeric_item,
    populating,
    save_rows_as_csv,
)
from pyirena.gui.theme import apply_theme, set_button_role
from pyirena.gui.window_state import install_window_state
from pyirena.state.state_manager import StateManager

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Sort modes come from the one shared implementation; see
# pyirena.core.file_sorting (they used to be copied into every browser).

# Distinct colors for multi-dataset plots (average tab)
_DATASET_COLORS = [
    '#2980b9', '#e74c3c', '#27ae60', '#8e44ad', '#e67e22',
    '#16a085', '#c0392b', '#2c3e50', '#f39c12', '#1abc9c',
    '#d35400', '#7f8c8d', '#9b59b6', '#34495e', '#e91e63',
]

_RESULT_PEN = pg.mkPen('#27ae60', width=3)   # green result line (thick, drawn on top)

_RDONLY_STYLE = "background: #ecf0f1; color: #2c3e50; border: 1px solid #bdc3c7;"

# Tab indices
_TAB_SCALE = 0
_TAB_TRIM = 1
_TAB_REBIN = 2
_TAB_AVERAGE = 3
_TAB_SUBTRACT = 4
_TAB_DIVIDE = 5


def _hline() -> QFrame:
    sep = QFrame()
    sep.setFrameShape(QFrame.Shape.HLine)
    sep.setFrameShadow(QFrame.Shadow.Sunken)
    return sep


# ===========================================================================
# _ManipFileBrowser — file browser with sort
# ===========================================================================

class _ManipFileBrowser(QWidget):
    """Vertical file-browser column with sort and filter."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.current_folder: Optional[str] = None
        self._all_files: List[str] = []
        self.folder_changed_callback: Optional[Callable] = None
        self._context_menu_builder: Optional[Callable] = None
        self._build_ui()

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        hdr = QLabel("Data Files")
        hdr.setStyleSheet("font-weight: bold; color: #2c3e50;")
        layout.addWidget(hdr)

        # Folder selector
        fld_row = QHBoxLayout()
        self.folder_btn = QPushButton("Select Folder\u2026")
        self.folder_btn.setMinimumHeight(28)
        self.folder_btn.setToolTip("Browse to the folder containing the data files to manipulate.")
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

        # Sort
        sort_row = QHBoxLayout()
        sort_row.addWidget(QLabel("Sort:"))
        self.sort_combo = QComboBox()
        self.sort_combo.addItems(SORT_LABELS)
        self.sort_combo.setToolTip(SORT_TOOLTIP)
        self.sort_combo.setCurrentIndex(6)  # Order number up
        self.sort_combo.currentIndexChanged.connect(self._refresh_file_list)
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

        # File count
        self.count_label = QLabel("")
        self.count_label.setStyleSheet("color: #7f8c8d; font-size: 10px;")
        layout.addWidget(self.count_label)

        # File list
        self.file_list = QListWidget()
        self.file_list.setMinimumWidth(180)
        self.file_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.file_list.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.file_list.customContextMenuRequested.connect(self._show_context_menu)
        self.file_list.setToolTip(drop_hint("a folder or data files"))
        layout.addWidget(self.file_list, stretch=1)

        # Dropping a folder browses it; dropping files browses their folder and
        # selects them.
        enable_file_drop(self, self.open_dropped_paths)

        self.setMinimumWidth(200)
        self.setMaximumWidth(260)

    # -- Public helpers ---------------------------------------------------

    def set_folder(self, folder: str) -> None:
        self.current_folder = folder
        self.folder_label.setText(os.path.basename(folder))
        self.folder_label.setToolTip(folder)
        self._refresh_file_list()

    def open_dropped_paths(self, paths: List[str]) -> None:
        """Browse the dropped folder (or the dropped files' folder) and select them."""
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

    def get_selected_filenames(self) -> List[str]:
        selected = {id(item): item for item in self.file_list.selectedItems()}
        return [
            self.file_list.item(i).text()
            for i in range(self.file_list.count())
            if id(self.file_list.item(i)) in selected
        ]

    def get_all_visible_filenames(self) -> List[str]:
        return [self.file_list.item(i).text() for i in range(self.file_list.count())]

    def set_context_menu_builder(self, builder: Optional[Callable]) -> None:
        """Set callback ``builder(menu, item_text, item_row)`` for right-click."""
        self._context_menu_builder = builder

    # -- Private helpers --------------------------------------------------

    def _select_folder(self) -> None:
        start = self.current_folder or str(Path.home())
        folder = QFileDialog.getExistingDirectory(self, "Select Data Folder", start)
        if folder and folder != self.current_folder:
            self.set_folder(folder)
            if self.folder_changed_callback is not None:
                self.folder_changed_callback(folder)

    def _refresh_file_list(self) -> None:
        files = files_in_folder(self.current_folder, self.type_combo.currentText())
        self._all_files = sort_names(files, self.sort_combo.currentIndex())
        self._apply_filter()

    def _apply_filter(self) -> None:
        """Rebuild the visible list using the regex filter (see file_filter)."""
        self.file_list.clear()
        for f in filter_names(self._all_files, self.filter_edit.text()):
            self.file_list.addItem(f)
        n = self.file_list.count()
        self.count_label.setText(f"{n} file(s)")

    def _show_context_menu(self, pos) -> None:
        item = self.file_list.itemAt(pos)
        if item is None or self._context_menu_builder is None:
            return
        menu = QMenu(self)
        row = self.file_list.row(item)
        self._context_menu_builder(menu, item.text(), row)
        if menu.actions():
            menu.exec(self.file_list.mapToGlobal(pos))


# ===========================================================================
# DataManipulationGraphWindow — pyqtgraph plot widget
# ===========================================================================

def _color_icon(color_str: str, size: int = 12) -> QIcon:
    """Create a small square icon filled with the given color."""
    pix = QPixmap(size, size)
    pix.fill(QColor(color_str))
    return QIcon(pix)


class DataManipulationGraphWindow(QWidget):
    """Single-panel I(Q) log-log plot for the Data Manipulation tool."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._show_errorbars: bool = True

        # Plot items: list of (scatter_item, color_str, label_str)
        self._data_items: list = []
        self._result_item = None
        self._cursor_a: Optional[_SafeInfiniteLine] = None
        self._cursor_b: Optional[_SafeInfiniteLine] = None

        # Average-mode dataset management (set by parent panel)
        self._avg_datasets: List[str] = []       # ordered filenames
        self._avg_remove_callback = None         # fn(filename) called on remove
        self._avg_remove_after_callback = None   # fn(filename) called on remove-all-after

        self._build_ui()

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self._gl = pg.GraphicsLayoutWidget()
        self._gl.setBackground('w')
        layout.addWidget(self._gl)

        self._plot = make_sas_plot(
            self._gl, row=0, col=0,
            x_label='Q  (\u00c5\u207b\u00b9)',
            y_label='I  (cm\u207b\u00b9)',
            log_x=True, log_y=True,
            parent_widget=self,
            jpeg_default_name='data_manipulation',
        )
        self._eb_action = self._plot.getViewBox().menu.addAction("Hide Error Bars")
        self._eb_action.triggered.connect(self._toggle_error_bars)

        # Intercept the ViewBox context menu to inject Average dataset actions
        vb = self._plot.getViewBox()
        vb.menu.aboutToShow.connect(self._inject_avg_menu)

    def _inject_avg_menu(self) -> None:
        """Add 'Remove dataset' / 'Remove all after' submenus when in Average mode."""
        menu = self._plot.getViewBox().menu

        # Clean up previously injected actions
        for act in getattr(self, '_injected_actions', []):
            menu.removeAction(act)
        self._injected_actions = []

        if not self._avg_datasets:
            return

        sep = menu.addSeparator()
        self._injected_actions.append(sep)

        # "Remove dataset" submenu
        remove_menu = QMenu("Remove dataset", menu)
        for i, fname in enumerate(self._avg_datasets):
            color = _DATASET_COLORS[i % len(_DATASET_COLORS)]
            act = remove_menu.addAction(_color_icon(color), fname)
            act.triggered.connect(
                lambda _checked=False, fn=fname: self._on_avg_remove(fn)
            )
        remove_action = menu.addMenu(remove_menu)
        self._injected_actions.append(remove_action)

        # "Remove all after" submenu
        remove_after_menu = QMenu("Remove all after\u2026", menu)
        for i, fname in enumerate(self._avg_datasets):
            color = _DATASET_COLORS[i % len(_DATASET_COLORS)]
            act = remove_after_menu.addAction(_color_icon(color), fname)
            act.triggered.connect(
                lambda _checked=False, fn=fname: self._on_avg_remove_after(fn)
            )
        remove_after_action = menu.addMenu(remove_after_menu)
        self._injected_actions.append(remove_after_action)

    def _on_avg_remove(self, filename: str) -> None:
        if self._avg_remove_callback:
            self._avg_remove_callback(filename)

    def _on_avg_remove_after(self, filename: str) -> None:
        if self._avg_remove_after_callback:
            self._avg_remove_after_callback(filename)

    def set_avg_datasets(self, filenames: List[str],
                         remove_cb=None, remove_after_cb=None) -> None:
        """Set the list of average-mode datasets for graph right-click menu."""
        self._avg_datasets = list(filenames)
        self._avg_remove_callback = remove_cb
        self._avg_remove_after_callback = remove_after_cb

    def clear_avg_datasets(self) -> None:
        self._avg_datasets = []
        self._avg_remove_callback = None
        self._avg_remove_after_callback = None

    # -- Public API -------------------------------------------------------

    def clear_all(self) -> None:
        """Remove all data and result items (preserves cursors)."""
        for scatter, _color, _label in self._data_items:
            if scatter is not None:
                self._plot.removeItem(scatter)
        self._data_items.clear()
        if self._result_item is not None:
            self._plot.removeItem(self._result_item)
            self._result_item = None

    def plot_data(
        self, q: np.ndarray, I: np.ndarray, dI: Optional[np.ndarray] = None,
        color: str = '#2980b9', label: str = 'Data',
    ) -> None:
        """Add a dataset scatter to the plot with custom color."""
        q = np.asarray(q, dtype=float)
        I = np.asarray(I, dtype=float)
        mask = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
        q_, I_ = q[mask], I[mask]

        brush = pg.mkBrush(color)
        scatter = self._plot.plot(
            q_, I_, pen=None,
            symbol='o', symbolSize=SASPlotStyle.DATA_SIZE,
            symbolBrush=brush, symbolPen=pg.mkPen(None),
            name=label,
        )
        self._data_items.append((scatter, color, label))

    def plot_result(self, q: np.ndarray, I: np.ndarray) -> None:
        """Overlay the manipulation result as a thick green line on top."""
        if self._result_item is not None:
            self._plot.removeItem(self._result_item)
        valid = (q > 0) & (I > 0) & np.isfinite(q) & np.isfinite(I)
        if valid.sum() < 2:
            self._result_item = None
            return
        self._result_item = self._plot.plot(
            q[valid], I[valid], pen=_RESULT_PEN, name='Result',
        )
        self._result_item.setZValue(10)  # draw on top of data scatter (Z=0)

    def set_y_range_from_data(self, *I_arrays: np.ndarray) -> None:
        """Set robust Y range from one or more intensity arrays."""
        combined = np.concatenate([arr for arr in I_arrays if arr is not None and len(arr) > 0])
        # Same inputs re-previewed (e.g. new subtraction scale): a view the
        # user zoomed into is kept; new inputs get the full view.
        note_plotted_data(self._plot, combined)
        set_robust_y_range(self._plot, combined)

    def ensure_cursors(self, q_min: float, q_max: float,
                       on_moved=None) -> None:
        """Create or reposition cursors at the given Q values.

        Parameters
        ----------
        on_moved : callable or None
            If provided, connected to ``sigPositionChanged`` on both cursors
            (only on first creation to avoid duplicate connections).
        """
        if self._cursor_a is None or self._cursor_b is None:
            self._cursor_a, self._cursor_b = make_cursors(self._plot, q_min, q_max)
            if on_moved is not None:
                self._cursor_a.sigPositionChanged.connect(on_moved)
                self._cursor_b.sigPositionChanged.connect(on_moved)
        else:
            self._cursor_a.setValue(np.log10(q_min))
            self._cursor_b.setValue(np.log10(q_max))

    def remove_cursors(self) -> None:
        if self._cursor_a is not None:
            self._plot.removeItem(self._cursor_a)
            self._cursor_a = None
        if self._cursor_b is not None:
            self._plot.removeItem(self._cursor_b)
            self._cursor_b = None

    def get_cursor_q_range(self):
        return get_cursor_q_range(self._cursor_a, self._cursor_b)

    # -- Private ----------------------------------------------------------

    def _toggle_error_bars(self) -> None:
        self._show_errorbars = not self._show_errorbars
        self._eb_action.setText(
            "Hide Error Bars" if self._show_errorbars else "Show Error Bars"
        )


# ===========================================================================
# _ScalableLineEdit — QLineEdit with mouse-wheel adjustment
# ===========================================================================

class _ScalableLineEdit(QLineEdit):
    """QLineEdit that increments/decrements its float value on mouse wheel."""

    def __init__(self, text: str = "", step: float = 0.001, parent=None):
        super().__init__(text, parent)
        self._step = step
        self.setValidator(QDoubleValidator(-1e10, 1e10, 6))

    def wheelEvent(self, event):
        try:
            val = float(self.text())
        except (ValueError, TypeError):
            return
        delta = event.angleDelta().y()
        if delta > 0:
            val += self._step
        elif delta < 0:
            val -= self._step
        self.setText(f"{val:.6g}")
        self.editingFinished.emit()
        event.accept()


# ===========================================================================
# DataManipulationPanel — main window
# ===========================================================================

class DataManipulationPanel(QWidget):
    """Standalone Data Manipulation window.

    Provides a file browser, six operation tabs, a pyqtgraph plot, and
    save/export controls.
    """

    def __init__(
        self,
        state_manager: Optional[StateManager] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__(parent)
        self.setWindowTitle("pyIrena \u2014 Data Manipulation")
        self.resize(1350, 720)

        self._sm = state_manager or StateManager()
        self._engine = DataManipulation()

        # Loaded data cache: filename -> data dict
        self._loaded: dict = {}
        self._last_result: Optional[ManipResult] = None
        # The file the previewed result was computed from; Save writes under
        # this name, never under whatever is selected now.
        self._last_result_source: Optional[str] = None
        self._buffer_file: Optional[str] = None      # for Subtract tab
        self._denominator_file: Optional[str] = None  # for Divide tab
        self._out_folder: Optional[str] = None

        # Similarity analysis results for Average tab (populated by _on_similarity_check)
        self._sim_results: list = []

        # Throttle timer for auto-recalculate (500 ms)
        self._auto_timer = QTimer(self)
        self._auto_timer.setSingleShot(True)
        self._auto_timer.setInterval(500)
        self._auto_timer.timeout.connect(self._auto_update)

        self._build_ui()
        self._connect_auto_signals()
        self.load_state()

        # Reopen where the user left it (Shift while opening = defaults).
        install_window_state(self, 'data_manipulation')
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)

    # ================================================================== #
    #  UI construction                                                     #
    # ================================================================== #

    def _build_ui(self) -> None:
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(6, 6, 6, 6)
        main_layout.setSpacing(6)

        # -- Top content row -------------------------------------------------
        top_row = QHBoxLayout()
        top_row.setSpacing(6)

        # File browser (left)
        self._fb = _ManipFileBrowser()
        self._fb.file_list.itemSelectionChanged.connect(self._on_selection_changed)
        self._fb.file_list.itemDoubleClicked.connect(self._on_file_double_clicked)
        self._fb.folder_changed_callback = self._on_folder_changed
        self._fb.set_context_menu_builder(self._build_file_context_menu)
        top_row.addWidget(self._fb)

        # Center: title + tabs + graph
        center_col = QVBoxLayout()
        center_col.setSpacing(4)

        # Title row with Help button
        title_row = QHBoxLayout()
        title_row.setContentsMargins(0, 0, 0, 0)
        title_row.setSpacing(6)
        title_row.addStretch()
        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("data_manipulation")))
        )
        title_row.addWidget(self._help_btn)
        center_col.addLayout(title_row)

        self._tabs = QTabWidget()
        self._tabs.setMaximumHeight(200)
        self._build_scale_tab()
        self._build_trim_tab()
        self._build_rebin_tab()
        self._build_average_tab()
        self._build_subtract_tab()
        self._build_divide_tab()
        self._tabs.currentChanged.connect(self._on_tab_changed)
        center_col.addWidget(self._tabs)

        self._graph = DataManipulationGraphWindow()
        center_col.addWidget(self._graph, stretch=1)
        top_row.addLayout(center_col, stretch=1)

        # Save panel (right)
        top_row.addWidget(self._build_save_panel())

        main_layout.addLayout(top_row, stretch=1)

        # -- Status bar ------------------------------------------------------
        self._status = QLabel("Ready \u2014 Select a folder and data files to begin.")
        self._status.setStyleSheet("color: #555; font-size: 11px;")
        main_layout.addWidget(self._status)

    # ------------------------------------------------------------------ #
    #  Scale tab                                                           #
    # ------------------------------------------------------------------ #

    def _build_scale_tab(self) -> None:
        tab = QWidget()
        layout = QHBoxLayout(tab)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(12)

        # Scale I
        layout.addWidget(QLabel("Scale I:"))
        self._scale_I_edit = _ScalableLineEdit("1.0", step=0.01)
        self._scale_I_edit.setMaximumWidth(100)
        layout.addWidget(self._scale_I_edit)

        # Background
        layout.addWidget(QLabel("Background:"))
        self._scale_bg_edit = _ScalableLineEdit("0.0", step=0.001)
        self._scale_bg_edit.setMaximumWidth(100)
        layout.addWidget(self._scale_bg_edit)

        # Scale uncertainty
        layout.addWidget(QLabel("Scale uncert.:"))
        self._scale_unc_edit = QLineEdit("")
        self._scale_unc_edit.setPlaceholderText("= Scale I")
        self._scale_unc_edit.setValidator(QDoubleValidator(-1e10, 1e10, 6))
        self._scale_unc_edit.setMaximumWidth(100)
        layout.addWidget(self._scale_unc_edit)

        layout.addStretch()
        self._tabs.addTab(tab, "Scale")

    # ------------------------------------------------------------------ #
    #  Trim tab                                                            #
    # ------------------------------------------------------------------ #

    def _build_trim_tab(self) -> None:
        tab = QWidget()
        layout = QHBoxLayout(tab)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(12)

        layout.addWidget(QLabel("Q min:"))
        self._trim_qmin = QLineEdit("")
        self._trim_qmin.setReadOnly(True)
        self._trim_qmin.setStyleSheet(_RDONLY_STYLE)
        self._trim_qmin.setMaximumWidth(100)
        layout.addWidget(self._trim_qmin)

        layout.addWidget(QLabel("Q max:"))
        self._trim_qmax = QLineEdit("")
        self._trim_qmax.setReadOnly(True)
        self._trim_qmax.setStyleSheet(_RDONLY_STYLE)
        self._trim_qmax.setMaximumWidth(100)
        layout.addWidget(self._trim_qmax)

        layout.addWidget(QLabel("\u00c5\u207b\u00b9   (drag cursors on plot)"))

        layout.addStretch()
        self._tabs.addTab(tab, "Trim")

    # ------------------------------------------------------------------ #
    #  Rebin tab                                                           #
    # ------------------------------------------------------------------ #

    def _build_rebin_tab(self) -> None:
        tab = QWidget()
        layout = QHBoxLayout(tab)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(12)

        layout.addWidget(QLabel("Grid:"))
        self._rebin_mode = QComboBox()
        self._rebin_mode.addItems(["Log-spaced", "Linear", "From reference file"])
        self._rebin_mode.currentIndexChanged.connect(self._on_rebin_mode_changed)
        layout.addWidget(self._rebin_mode)

        layout.addWidget(QLabel("Points:"))
        self._rebin_npts = QSpinBox()
        self._rebin_npts.setRange(10, 10000)
        self._rebin_npts.setValue(200)
        self._rebin_npts.setMaximumWidth(80)
        layout.addWidget(self._rebin_npts)

        layout.addWidget(QLabel("Q min:"))
        self._rebin_qmin = QLineEdit("")
        self._rebin_qmin.setPlaceholderText("auto")
        self._rebin_qmin.setValidator(QDoubleValidator(0, 100, 8))
        self._rebin_qmin.setMaximumWidth(80)
        layout.addWidget(self._rebin_qmin)

        layout.addWidget(QLabel("Q max:"))
        self._rebin_qmax = QLineEdit("")
        self._rebin_qmax.setPlaceholderText("auto")
        self._rebin_qmax.setValidator(QDoubleValidator(0, 100, 8))
        self._rebin_qmax.setMaximumWidth(80)
        layout.addWidget(self._rebin_qmax)

        self._rebin_ref_btn = QPushButton("Load Reference\u2026")
        self._rebin_ref_btn.setMaximumHeight(26)
        self._rebin_ref_btn.setEnabled(False)
        self._rebin_ref_btn.setToolTip(
            "Select 'From reference file' in the Grid combo first.\n"
            "Then click here to load any data file — its Q values\n"
            "will be used as the new Q grid for rebinning."
        )
        self._rebin_ref_btn.clicked.connect(self._load_rebin_reference)
        layout.addWidget(self._rebin_ref_btn)
        self._rebin_ref_q: Optional[np.ndarray] = None
        self._rebin_ref_label = QLabel("")
        self._rebin_ref_label.setStyleSheet("color: #555; font-size: 10px;")
        layout.addWidget(self._rebin_ref_label)

        layout.addStretch()
        self._tabs.addTab(tab, "Rebin")

    # ------------------------------------------------------------------ #
    #  Average tab                                                         #
    # ------------------------------------------------------------------ #

    def _build_average_tab(self) -> None:
        from pyirena.core.similarity import SIMILARITY_METHOD_LABELS, SIMILARITY_METHODS

        # The tab itself is just a container for the scroll area.
        # All visible content goes into `content_widget` inside the scroll area
        # so that if the panel is small the user can scroll rather than losing
        # controls to clipping.
        tab = QWidget()
        tab_outer = QVBoxLayout(tab)
        tab_outer.setContentsMargins(0, 0, 0, 0)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        tab_outer.addWidget(scroll)

        content_widget = QWidget()
        scroll.setWidget(content_widget)

        layout = QVBoxLayout(content_widget)
        layout.setContentsMargins(8, 6, 8, 6)
        layout.setSpacing(6)

        # --- Top row: info + count ---
        top_row = QHBoxLayout()
        info = QLabel(
            "Select multiple files to average. "
            "Right-click on graph to remove bad datasets."
        )
        info.setStyleSheet("color: #555;")
        top_row.addWidget(info)
        top_row.addStretch()
        self._avg_count_label = QLabel("0 files selected")
        self._avg_count_label.setStyleSheet("font-weight: bold; color: #2c3e50;")
        top_row.addWidget(self._avg_count_label)
        layout.addLayout(top_row)

        # --- Similarity analysis group ---
        sim_group = QGroupBox("Similarity analysis (radiation damage detection)")
        sim_layout = QVBoxLayout(sim_group)
        sim_layout.setContentsMargins(8, 6, 8, 6)
        sim_layout.setSpacing(5)

        # Row 1: method, reference, p-value, normalize checkbox
        ctrl_row = QHBoxLayout()
        ctrl_row.setSpacing(6)

        ctrl_row.addWidget(QLabel("Method:"))
        self._sim_method_combo = QComboBox()
        for key in SIMILARITY_METHODS:
            label = SIMILARITY_METHOD_LABELS.get(key, key)
            self._sim_method_combo.addItem(label, userData=key)
        self._sim_method_combo.setMaximumWidth(200)
        self._sim_method_combo.setToolTip(
            "Similarity test algorithm.\n"
            "CorMap (Franke et al., Nature Methods 2015) detects whether the\n"
            "longest run of same-sign residuals between two curves is longer\n"
            "than expected by chance from random noise."
        )
        ctrl_row.addWidget(self._sim_method_combo)

        ctrl_row.addSpacing(10)
        ctrl_row.addWidget(QLabel("Reference:"))
        self._sim_ref_combo = QComboBox()
        self._sim_ref_combo.addItem("First frame", userData='first')
        self._sim_ref_combo.addItem("Majority vote", userData='majority')
        self._sim_ref_combo.setMaximumWidth(130)
        self._sim_ref_combo.setToolTip(
            "First frame: compare every dataset against dataset #1.\n"
            "Dataset #1 is always accepted (use when you know the first\n"
            "exposure is clean — the standard bioSAXS approach).\n\n"
            "Majority vote: compare each dataset against the median of all\n"
            "datasets. More robust when the first frame may itself be damaged."
        )
        ctrl_row.addWidget(self._sim_ref_combo)

        ctrl_row.addSpacing(10)
        ctrl_row.addWidget(QLabel("P-value threshold:"))
        self._sim_p_spin = QDoubleSpinBox()
        self._sim_p_spin.setRange(1e-6, 1.0)
        self._sim_p_spin.setDecimals(4)
        self._sim_p_spin.setSingleStep(0.001)
        self._sim_p_spin.setValue(0.01)
        self._sim_p_spin.setMaximumWidth(90)
        self._sim_p_spin.setToolTip(
            "Datasets with p-value below this threshold are flagged as outliers.\n\n"
            "p-value = probability that two truly identical curves would produce\n"
            "a run of same-sign differences at least this long by random chance.\n"
            "Low p → curves differ beyond noise → likely radiation damaged.\n\n"
            "Typical values:\n"
            "  0.001 — strict (reject only severe outliers)\n"
            "  0.010 — moderate (recommended starting point)\n"
            "  0.050 — loose (reject more; cleaner average but fewer frames)\n\n"
            "Experiment on test data: looser threshold = better statistics\n"
            "but potentially contaminated by bad frames."
        )
        ctrl_row.addWidget(self._sim_p_spin)

        ctrl_row.addSpacing(10)
        self._sim_normalize_chk = QCheckBox("Normalize scale")
        self._sim_normalize_chk.setChecked(True)
        self._sim_normalize_chk.setToolTip(
            "Recommended: ON for most SAXS data.\n\n"
            "Before comparing, rescales each dataset to match the reference\n"
            "intensity (using the geometric-median amplitude ratio). This removes\n"
            "differences due to flux drift, absorption, or normalization variation\n"
            "so CorMap tests for shape differences only — the relevant signature\n"
            "of radiation damage.\n\n"
            "Turn OFF only if data are already on identical absolute scale and\n"
            "you want to detect pure intensity changes (scale damage) too."
        )
        ctrl_row.addWidget(self._sim_normalize_chk)

        ctrl_row.addStretch()
        sim_layout.addLayout(ctrl_row)

        # Row 2: action buttons
        btn_row = QHBoxLayout()
        btn_row.setSpacing(8)
        self._sim_check_btn = QPushButton("Check Similarity")
        set_button_role(self._sim_check_btn, 'tool')
        self._sim_check_btn.setFixedHeight(26)
        self._sim_check_btn.setToolTip(
            "Run the selected similarity test on all currently selected files.\n"
            "Results appear in the table below: green = accepted, red = rejected.\n"
            "Results are cleared automatically when the file selection changes."
        )
        self._sim_check_btn.clicked.connect(self._on_similarity_check)
        btn_row.addWidget(self._sim_check_btn)

        self._sim_reject_btn = QPushButton("Auto-reject 0 below threshold")
        set_button_role(self._sim_reject_btn, 'stop')
        self._sim_reject_btn.setFixedHeight(26)
        self._sim_reject_btn.setEnabled(False)
        self._sim_reject_btn.setToolTip(
            "Remove all rejected (red) datasets from the selection and\n"
            "re-compute the average preview with the remaining frames."
        )
        self._sim_reject_btn.clicked.connect(self._on_similarity_auto_reject)
        btn_row.addWidget(self._sim_reject_btn)

        # A similarity check over 50 files used to be view-only: no copy, no
        # export.  Save CSV here, clipboard copy on the table itself.
        self._sim_csv_btn = QPushButton("Save CSV…")
        set_button_role(self._sim_csv_btn, 'analysis')
        self._sim_csv_btn.setFixedHeight(26)
        self._sim_csv_btn.setEnabled(False)
        self._sim_csv_btn.setToolTip(
            "Save the similarity results table as CSV.\n"
            "Ctrl+C on the table copies the selection to the clipboard instead."
        )
        self._sim_csv_btn.clicked.connect(self._save_similarity_csv)
        btn_row.addWidget(self._sim_csv_btn)

        btn_row.addStretch()
        sim_layout.addLayout(btn_row)

        # Results table (hidden until a check is run; scrollable, no max height)
        self._sim_results_table = QTableWidget(0, 4)
        self._sim_results_table.setHorizontalHeaderLabels(
            ["File", "p-value", "Run / N pts", "Status"]
        )
        self._sim_results_table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.Stretch
        )
        self._sim_results_table.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.ResizeToContents
        )
        self._sim_results_table.horizontalHeader().setSectionResizeMode(
            2, QHeaderView.ResizeMode.ResizeToContents
        )
        self._sim_results_table.horizontalHeader().setSectionResizeMode(
            3, QHeaderView.ResizeMode.ResizeToContents
        )
        self._sim_results_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        # Cells must be selectable to be copyable; attach_table_copy also
        # installs Ctrl+C / Ctrl+Shift+C and the right-click menu.
        attach_table_copy(self._sim_results_table, on_save_csv=self._save_similarity_csv)
        enable_table_sorting(self._sim_results_table)
        # No fixed/minimum height — table sizes to its content inside the
        # scroll area; setFixedHeight() is called after each populate().
        self._sim_results_table.setVisible(False)
        sim_layout.addWidget(self._sim_results_table)

        layout.addWidget(sim_group)
        layout.addStretch()   # pushes group to top inside scroll canvas
        self._tabs.addTab(tab, "Average")

    # ------------------------------------------------------------------ #
    #  Subtract tab                                                        #
    # ------------------------------------------------------------------ #

    def _build_subtract_tab(self) -> None:
        tab = QWidget()
        outer = QVBoxLayout(tab)
        outer.setContentsMargins(8, 4, 8, 4)
        outer.setSpacing(4)

        # Row 1: dataset names
        row1 = QHBoxLayout()
        row1.setSpacing(16)
        self._sub_sample_label = QLabel("Sample: (none)")
        self._sub_sample_label.setStyleSheet("color: #2980b9;")
        row1.addWidget(self._sub_sample_label)
        self._sub_buffer_label = QLabel("Buffer: (none)")
        self._sub_buffer_label.setStyleSheet("color: #e74c3c; font-weight: bold;")
        row1.addWidget(self._sub_buffer_label)
        row1.addStretch()
        outer.addLayout(row1)

        # Row 2: controls
        row2 = QHBoxLayout()
        row2.setSpacing(8)
        row2.addWidget(QLabel("Buffer scale:"))
        self._sub_scale_edit = _ScalableLineEdit("1.0", step=0.001)
        self._sub_scale_edit.setMaximumWidth(100)
        row2.addWidget(self._sub_scale_edit)

        self._sub_auto_chk = QCheckBox("Auto-scale")
        self._sub_auto_chk.stateChanged.connect(self._on_sub_auto_changed)
        row2.addWidget(self._sub_auto_chk)

        self._sub_qmin_label = QLabel("Q min:")
        self._sub_qmin_label.setVisible(False)
        row2.addWidget(self._sub_qmin_label)
        self._sub_qmin = QLineEdit("")
        self._sub_qmin.setReadOnly(True)
        self._sub_qmin.setStyleSheet(_RDONLY_STYLE)
        self._sub_qmin.setMaximumWidth(80)
        self._sub_qmin.setVisible(False)
        row2.addWidget(self._sub_qmin)

        self._sub_qmax_label = QLabel("Q max:")
        self._sub_qmax_label.setVisible(False)
        row2.addWidget(self._sub_qmax_label)
        self._sub_qmax = QLineEdit("")
        self._sub_qmax.setReadOnly(True)
        self._sub_qmax.setStyleSheet(_RDONLY_STYLE)
        self._sub_qmax.setMaximumWidth(80)
        self._sub_qmax.setVisible(False)
        row2.addWidget(self._sub_qmax)

        row2.addStretch()
        outer.addLayout(row2)

        self._tabs.addTab(tab, "Subtract")

    # ------------------------------------------------------------------ #
    #  Divide tab                                                          #
    # ------------------------------------------------------------------ #

    def _build_divide_tab(self) -> None:
        tab = QWidget()
        outer = QVBoxLayout(tab)
        outer.setContentsMargins(8, 4, 8, 4)
        outer.setSpacing(4)

        # Row 1: dataset names
        row1 = QHBoxLayout()
        row1.setSpacing(16)
        self._div_num_label = QLabel("Numerator: (none)")
        self._div_num_label.setStyleSheet("color: #2980b9;")
        row1.addWidget(self._div_num_label)
        self._div_den_label = QLabel("Denominator: (none)")
        self._div_den_label.setStyleSheet("color: #e74c3c; font-weight: bold;")
        row1.addWidget(self._div_den_label)
        row1.addStretch()
        outer.addLayout(row1)

        # Row 2: controls
        row2 = QHBoxLayout()
        row2.setSpacing(8)
        row2.addWidget(QLabel("Denom. scale:"))
        self._div_scale_edit = QLineEdit("1.0")
        self._div_scale_edit.setValidator(QDoubleValidator(-1e10, 1e10, 6))
        self._div_scale_edit.setMaximumWidth(100)
        row2.addWidget(self._div_scale_edit)

        row2.addWidget(QLabel("Denom. bg:"))
        self._div_bg_edit = QLineEdit("0.0")
        self._div_bg_edit.setValidator(QDoubleValidator(-1e10, 1e10, 6))
        self._div_bg_edit.setMaximumWidth(100)
        row2.addWidget(self._div_bg_edit)

        row2.addStretch()
        outer.addLayout(row2)

        self._tabs.addTab(tab, "Divide")

    # ------------------------------------------------------------------ #
    #  Save panel (right column)                                           #
    # ------------------------------------------------------------------ #

    def _build_save_panel(self) -> QWidget:
        panel = QWidget()
        panel.setFixedWidth(180)
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        layout.addWidget(QLabel("Output folder:"))
        self._out_folder_label = QLabel("(not set)")
        self._out_folder_label.setWordWrap(True)
        self._out_folder_label.setStyleSheet("color: #2c3e50; font-size: 11px;")
        layout.addWidget(self._out_folder_label)

        create_btn = QPushButton("Create Default Folder")
        create_btn.setMinimumHeight(28)
        set_button_role(create_btn, None)
        create_btn.setToolTip(
            "Create a new folder named '<data folder>_manip' next to the data folder."
        )
        create_btn.clicked.connect(self._create_default_output_folder)
        layout.addWidget(create_btn)

        select_btn = QPushButton("Select Existing Folder\u2026")
        select_btn.setMinimumHeight(28)
        set_button_role(select_btn, None)
        select_btn.setToolTip("Choose an existing folder to save manipulated output files.")
        select_btn.clicked.connect(self._select_output_folder)
        layout.addWidget(select_btn)

        layout.addWidget(_hline())

        self._save_btn = QPushButton("Apply && Save")
        self._save_btn.setMinimumHeight(34)
        set_button_role(self._save_btn, 'primary')
        self._save_btn.setEnabled(False)
        self._save_btn.setToolTip(
            "Apply the current operation to the selected file(s) and save the result.\n"
            "Output is written to the configured output folder with a suffix in the filename."
        )
        self._save_btn.clicked.connect(self._apply_and_save)
        layout.addWidget(self._save_btn)

        layout.addWidget(_hline())

        self._batch_btn = QPushButton("Batch All Selected")
        self._batch_btn.setMinimumHeight(34)
        set_button_role(self._batch_btn, 'tool')
        self._batch_btn.setEnabled(False)
        self._batch_btn.setToolTip(
            "Apply the current operation to all selected files in the list and save all results.\n"
            "Each file is processed independently using the current settings."
        )
        self._batch_btn.clicked.connect(self._batch_run)
        layout.addWidget(self._batch_btn)

        layout.addStretch()
        return panel

    # ================================================================== #
    #  Public helpers                                                      #
    # ================================================================== #

    def set_folder(self, path: str) -> None:
        """Pre-populate the file browser folder (called from Data Selector)."""
        self._fb.set_folder(path)

    # ================================================================== #
    #  Data loading                                                        #
    # ================================================================== #

    def _load_file(self, filepath: str) -> Optional[dict]:
        """Load a SAS data file. Returns dict with Q, Intensity, Error, dQ, etc."""
        from pyirena.io.hdf5 import (
            complete_uncertainty,
            readGenericNXcanSAS,
            readSimpleHDF5,
            readTextFile,
        )
        from pyirena.io.text_import import clean_sas_arrays
        from pyirena.state.state_manager import text_import_settings
        fp = Path(filepath)
        file_type = self._fb.get_file_type()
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
            # Slit-smearing provenance drives the compatibility guard and the
            # output's dQl; text / generic-HDF5 files default to pinhole.
            data.setdefault('slit_length', 0.0)
            data.setdefault('is_slit_smeared', False)
            return data
        except Exception as exc:
            QMessageBox.warning(self, "Load Error", f"Could not read {fp.name}:\n{exc}")
            return None

    def _load_key(self, filepath: str) -> tuple:
        """What a cached read depends on besides the path.

        The file type chosen in the browser, the file on disk (modification
        time and size) and the text-import options. The cache used to be keyed
        on the path alone, so a file was never read again once loaded, not
        after Refresh, a change of file type or the file being rewritten
        (review 37).
        """
        from pyirena.state.state_manager import text_import_settings
        try:
            st = os.stat(filepath)
            stamp = (st.st_mtime_ns, st.st_size)
        except OSError:
            stamp = None
        try:
            text_opts = tuple(sorted((k, repr(v)) for k, v in
                                     text_import_settings(self._sm).items()))
        except Exception:
            text_opts = ()
        return (self._fb.get_file_type(), stamp, text_opts)

    def _get_or_load(self, filename: str) -> Optional[dict]:
        """Get cached data, or load from disk when the file or the read settings changed."""
        folder = self._fb.current_folder
        if not folder:
            return None
        filepath = os.path.join(folder, filename)
        key = self._load_key(filepath)
        cached = self._loaded.get(filepath)
        if cached is None or cached[0] != key:
            data = self._load_file(filepath)
            if data is None:
                return None
            cached = (key, data)
            self._loaded[filepath] = cached
        return cached[1]

    # ================================================================== #
    #  Auto-recalculate                                                    #
    # ================================================================== #

    def _connect_auto_signals(self) -> None:
        """Wire parameter-change signals to throttled auto-update."""
        # Scale tab
        self._scale_I_edit.editingFinished.connect(self._schedule_auto_update)
        self._scale_bg_edit.editingFinished.connect(self._schedule_auto_update)
        self._scale_unc_edit.editingFinished.connect(self._schedule_auto_update)

        # Rebin tab
        self._rebin_mode.currentIndexChanged.connect(self._schedule_auto_update)
        self._rebin_npts.valueChanged.connect(self._schedule_auto_update)
        self._rebin_qmin.editingFinished.connect(self._schedule_auto_update)
        self._rebin_qmax.editingFinished.connect(self._schedule_auto_update)

        # Subtract tab — editingFinished also fires from wheelEvent
        self._sub_scale_edit.editingFinished.connect(self._schedule_auto_update)
        self._sub_auto_chk.stateChanged.connect(self._schedule_auto_update)

        # Divide tab
        self._div_scale_edit.editingFinished.connect(self._schedule_auto_update)
        self._div_bg_edit.editingFinished.connect(self._schedule_auto_update)

    def _schedule_auto_update(self) -> None:
        """Restart the throttle timer (500 ms single-shot)."""
        self._auto_timer.start()

    def _auto_update(self) -> None:
        """Fire the appropriate preview for the active tab."""
        selected = self._fb.get_selected_filenames()
        if not selected:
            return

        tab = self._tabs.currentIndex()
        if tab == _TAB_SCALE:
            self._preview_scale()
        elif tab == _TAB_TRIM:
            self._preview_trim()
        elif tab == _TAB_REBIN:
            self._preview_rebin()
        elif tab == _TAB_AVERAGE:
            self._preview_average(auto_triggered=True)
        elif tab == _TAB_SUBTRACT:
            self._preview_subtract()
        elif tab == _TAB_DIVIDE:
            self._preview_divide()

    # ================================================================== #
    #  Event handlers                                                      #
    # ================================================================== #

    def _on_folder_changed(self, folder: str) -> None:
        self._loaded.clear()
        self._buffer_file = None
        self._denominator_file = None
        self._graph.clear_all()
        self._graph.remove_cursors()
        self._update_sub_labels()
        self._update_div_labels()
        self._invalidate_result()

    def _on_selection_changed(self) -> None:
        # A different selection means a different input: the previewed result
        # no longer belongs to it (review #29 — Save used to write the old
        # file's result under the newly selected file's name).
        self._invalidate_result()
        tab = self._tabs.currentIndex()
        if tab == _TAB_AVERAGE:
            n = len(self._fb.get_selected_filenames())
            self._avg_count_label.setText(f"{n} file(s) selected")
            self._clear_similarity_results()
            self._schedule_auto_update()
        elif tab == _TAB_SUBTRACT:
            self._update_sub_labels()
        elif tab == _TAB_DIVIDE:
            self._update_div_labels()

    def _on_file_double_clicked(self, item: QListWidgetItem) -> None:
        """Double-click: plot the file (tab-aware) and auto-calculate."""
        tab = self._tabs.currentIndex()

        if tab == _TAB_SUBTRACT:
            self._update_sub_labels()
            self._plot_subtract_inputs()
            self._status.setText(f"Sample: {item.text()}")
            if self._sub_auto_chk.isChecked():
                data = self._get_or_load(item.text())
                if data is not None:
                    self._ensure_subtract_cursors(data)
            self._schedule_auto_update()
            return

        if tab == _TAB_DIVIDE:
            self._update_div_labels()
            self._plot_divide_inputs()
            self._status.setText(f"Numerator: {item.text()}")
            self._schedule_auto_update()
            return

        # Default: plot the file and trigger auto-calculate
        data = self._get_or_load(item.text())
        if data is None:
            return
        self._graph.clear_all()
        self._graph.plot_data(data['Q'], data['Intensity'], data.get('Error'))
        self._graph.set_y_range_from_data(data['Intensity'])
        self._status.setText(f"Plotted: {item.text()}")

        if tab == _TAB_TRIM:
            self._ensure_trim_cursors(data)

        self._schedule_auto_update()

    def _on_tab_changed(self, index: int) -> None:
        """Handle tab change — clear stale graph and manage cursors."""
        # Clear graph and result when switching tabs
        self._graph.clear_all()
        self._graph.remove_cursors()
        self._invalidate_result()

        # Clear average dataset tracking when leaving Average tab
        if index != _TAB_AVERAGE:
            self._graph.clear_avg_datasets()

        self._update_cursor_display()
        self._check_enable_buttons()

    def _on_rebin_mode_changed(self, index: int) -> None:
        is_ref = (index == 2)  # "From reference file"
        self._rebin_ref_btn.setEnabled(is_ref)
        self._rebin_npts.setEnabled(not is_ref)
        self._rebin_qmin.setEnabled(not is_ref)
        self._rebin_qmax.setEnabled(not is_ref)

    def _on_sub_auto_changed(self, state) -> None:
        auto = self._sub_auto_chk.isChecked()
        for w in (self._sub_qmin_label, self._sub_qmin,
                  self._sub_qmax_label, self._sub_qmax):
            w.setVisible(auto)
        if auto:
            # Show cursors if data is loaded
            selected = self._fb.get_selected_filenames()
            if selected:
                data = self._get_or_load(selected[0])
                if data is not None:
                    self._ensure_subtract_cursors(data)
        else:
            if self._tabs.currentIndex() == _TAB_SUBTRACT:
                self._graph.remove_cursors()

    # ================================================================== #
    #  Context menu                                                        #
    # ================================================================== #

    def _build_file_context_menu(self, menu: QMenu, filename: str, row: int) -> None:
        tab = self._tabs.currentIndex()

        # NOTE: QAction.triggered emits a bool `checked` argument.  Lambdas
        # that use a default-value parameter (e.g. ``lambda fn=val:``) would
        # receive that bool as the first positional arg, shadowing the default.
        # Use an explicit ``_checked`` parameter to absorb it.

        # Average tab context menu
        if tab == _TAB_AVERAGE:
            act_remove = menu.addAction("Remove from selection")
            act_remove.triggered.connect(
                lambda _checked=False, _r=row: self._fb.file_list.item(_r).setSelected(False)
            )
            act_remove_after = menu.addAction("Remove all after this")
            act_remove_after.triggered.connect(
                lambda _checked=False, r=row: self._deselect_after(r)
            )

        # Subtract tab context menu
        elif tab == _TAB_SUBTRACT:
            act_buffer = menu.addAction("Set as buffer")
            act_buffer.triggered.connect(
                lambda _checked=False, fn=filename: self._set_buffer(fn)
            )

        # Divide tab context menu
        elif tab == _TAB_DIVIDE:
            act_denom = menu.addAction("Set as denominator")
            act_denom.triggered.connect(
                lambda _checked=False, fn=filename: self._set_denominator(fn)
            )

    def _deselect_after(self, row: int) -> None:
        for i in range(row + 1, self._fb.file_list.count()):
            self._fb.file_list.item(i).setSelected(False)
        self._on_selection_changed()

    def _set_buffer(self, filename: str) -> None:
        self._buffer_file = filename
        self._invalidate_result()
        self._update_sub_labels()
        self._plot_subtract_inputs()

    def _set_denominator(self, filename: str) -> None:
        self._denominator_file = filename
        self._invalidate_result()
        self._update_div_labels()
        self._plot_divide_inputs()

    def _update_sub_labels(self) -> None:
        buf = self._buffer_file or "(none \u2014 right-click to set)"
        self._sub_buffer_label.setText(f"Buffer: {buf}")
        # Sample = first selected that is not buffer
        selected = self._fb.get_selected_filenames()
        samples = [f for f in selected if f != self._buffer_file]
        if samples:
            self._sub_sample_label.setText(f"Sample: {samples[0]}")
        else:
            self._sub_sample_label.setText("Sample: (none)")

    def _update_div_labels(self) -> None:
        den = self._denominator_file or "(none \u2014 right-click to set)"
        self._div_den_label.setText(f"Denominator: {den}")
        selected = self._fb.get_selected_filenames()
        nums = [f for f in selected if f != self._denominator_file]
        if nums:
            self._div_num_label.setText(f"Numerator: {nums[0]}")
        else:
            self._div_num_label.setText("Numerator: (none)")

    # ================================================================== #
    #  Auto-plot helpers (Subtract / Divide)                               #
    # ================================================================== #

    def _plot_subtract_inputs(self) -> None:
        """Plot sample + buffer datasets when both are identified."""
        selected = self._fb.get_selected_filenames()
        samples = [f for f in selected if f != self._buffer_file]
        self._graph.clear_all()
        all_I = []
        if samples:
            data = self._get_or_load(samples[0])
            if data is not None:
                self._graph.plot_data(data['Q'], data['Intensity'],
                                      data.get('Error'), color='#2980b9', label='Sample')
                all_I.append(data['Intensity'])
        if self._buffer_file:
            data = self._get_or_load(self._buffer_file)
            if data is not None:
                self._graph.plot_data(data['Q'], data['Intensity'],
                                      data.get('Error'), color='#e74c3c', label='Buffer')
                all_I.append(data['Intensity'])
        if all_I:
            self._graph.set_y_range_from_data(*all_I)

    def _plot_divide_inputs(self) -> None:
        """Plot numerator + denominator datasets when both are identified."""
        selected = self._fb.get_selected_filenames()
        nums = [f for f in selected if f != self._denominator_file]
        self._graph.clear_all()
        all_I = []
        if nums:
            data = self._get_or_load(nums[0])
            if data is not None:
                self._graph.plot_data(data['Q'], data['Intensity'],
                                      data.get('Error'), color='#2980b9', label='Numerator')
                all_I.append(data['Intensity'])
        if self._denominator_file:
            data = self._get_or_load(self._denominator_file)
            if data is not None:
                self._graph.plot_data(data['Q'], data['Intensity'],
                                      data.get('Error'), color='#e74c3c', label='Denominator')
                all_I.append(data['Intensity'])
        if all_I:
            self._graph.set_y_range_from_data(*all_I)

    # ================================================================== #
    #  Cursor helpers                                                      #
    # ================================================================== #

    def _on_cursor_moved(self, _line=None) -> None:
        """Called when a cursor is dragged — update display and recalculate."""
        self._update_cursor_display()
        self._schedule_auto_update()

    def _ensure_trim_cursors(self, data: dict) -> None:
        q = data['Q']
        q_lo = float(q.min()) * 1.05
        q_hi = float(q.max()) * 0.95
        self._graph.ensure_cursors(q_lo, q_hi, on_moved=self._on_cursor_moved)
        self._update_cursor_display()

    def _ensure_subtract_cursors(self, data: dict) -> None:
        q = data['Q']
        # Place cursors at high-Q end (last 20%)
        q_lo = float(np.percentile(q, 80))
        q_hi = float(q.max()) * 0.95
        self._graph.ensure_cursors(q_lo, q_hi, on_moved=self._on_cursor_moved)
        self._update_cursor_display()

    def _update_cursor_display(self) -> None:
        q_min, q_max = self._graph.get_cursor_q_range()
        tab = self._tabs.currentIndex()
        if tab == _TAB_TRIM:
            self._trim_qmin.setText(f"{q_min:.6g}" if q_min is not None else "")
            self._trim_qmax.setText(f"{q_max:.6g}" if q_max is not None else "")
        elif tab == _TAB_SUBTRACT and self._sub_auto_chk.isChecked():
            self._sub_qmin.setText(f"{q_min:.6g}" if q_min is not None else "")
            self._sub_qmax.setText(f"{q_max:.6g}" if q_max is not None else "")

    # ================================================================== #
    #  Preview operations                                                  #
    # ================================================================== #

    def _preview_scale(self) -> None:
        selected = self._fb.get_selected_filenames()
        if not selected:
            self._status.setText("Select at least one file to preview.")
            return
        data = self._get_or_load(selected[0])
        if data is None:
            return

        try:
            s = float(self._scale_I_edit.text() or "1")
        except ValueError:
            s = 1.0
        try:
            bg = float(self._scale_bg_edit.text() or "0")
        except ValueError:
            bg = 0.0
        unc_text = self._scale_unc_edit.text().strip()
        s_unc = float(unc_text) if unc_text else None

        config = ScaleConfig(scale_I=s, background=bg, scale_uncertainty=s_unc)
        result = self._engine.scale(
            data['Q'], data['Intensity'], self._error_or_generated(data),
            data.get('dQ'), config,
        )
        self._show_preview(data, result, selected[0])

    def _preview_trim(self) -> None:
        selected = self._fb.get_selected_filenames()
        if not selected:
            self._status.setText("Select at least one file to preview.")
            return
        data = self._get_or_load(selected[0])
        if data is None:
            return

        self._update_cursor_display()
        q_min, q_max = self._graph.get_cursor_q_range()
        if q_min is None or q_max is None:
            self._ensure_trim_cursors(data)
            q_min, q_max = self._graph.get_cursor_q_range()
        if q_min is None or q_max is None:
            self._status.setText("Could not determine cursor positions.")
            return

        config = TrimConfig(q_min=q_min, q_max=q_max)
        result = self._engine.trim(
            data['Q'], data['Intensity'], self._error_or_generated(data),
            data.get('dQ'), config,
        )
        self._show_preview(data, result, selected[0])

    def _preview_rebin(self) -> None:
        selected = self._fb.get_selected_filenames()
        if not selected:
            self._status.setText("Select at least one file to preview.")
            return
        data = self._get_or_load(selected[0])
        if data is None:
            return

        mode_idx = self._rebin_mode.currentIndex()
        mode = ['log', 'linear', 'reference'][mode_idx]
        n_pts = self._rebin_npts.value()
        qmin_text = self._rebin_qmin.text().strip()
        qmax_text = self._rebin_qmax.text().strip()
        q_min = float(qmin_text) if qmin_text else None
        q_max = float(qmax_text) if qmax_text else None

        config = RebinConfig(
            mode=mode, n_points=n_pts, q_min=q_min, q_max=q_max,
            reference_q=self._rebin_ref_q,
        )
        try:
            result = self._engine.rebin(
                data['Q'], data['Intensity'], self._error_or_generated(data),
                data.get('dQ'), config,
            )
        except ValueError as e:
            self._status.setText(f"Error: {e}")
            return
        self._show_preview(data, result, selected[0])

    def _preview_average(self, auto_triggered: bool = False) -> None:
        selected = self._fb.get_selected_filenames()
        if len(selected) < 1:
            if not auto_triggered:
                self._status.setText("Select at least 2 files to average.")
            return

        datasets = []
        slit = []
        loaded_names = []
        self._graph.clear_all()
        all_I = []
        for i, fname in enumerate(selected):
            data = self._get_or_load(fname)
            if data is None:
                continue
            color = _DATASET_COLORS[i % len(_DATASET_COLORS)]
            self._graph.plot_data(data['Q'], data['Intensity'], data.get('Error'), color=color, label=fname)
            q = data['Q']
            I = data['Intensity']
            dI = self._error_or_generated(data)
            dQ = data.get('dQ')
            datasets.append((q, I, dI, dQ))
            slit.append((bool(data.get('is_slit_smeared', False)),
                         float(data.get('slit_length', 0.0) or 0.0)))
            loaded_names.append(fname)
            all_I.append(I)

        # Register datasets for graph right-click menu
        self._graph.set_avg_datasets(
            loaded_names,
            remove_cb=self._avg_remove_dataset,
            remove_after_cb=self._avg_remove_after_dataset,
        )

        if len(datasets) < 2:
            if not auto_triggered:
                self._status.setText("Select at least 2 files to average.")
            self._invalidate_result()
            if all_I:
                self._graph.set_y_range_from_data(*all_I)
            return

        try:
            result = self._engine.average(datasets, reference_index=0, slit=slit)
        except ValueError as e:
            # Mixed slit geometry: nothing to save.
            self._invalidate_result()
            self._status.setText(f"Error: {e}")
            return
        self._set_result(result, loaded_names[0])
        self._graph.plot_result(result.q, result.I)
        if all_I:
            self._graph.set_y_range_from_data(*all_I)
        self._status.setText(f"Average of {len(datasets)} datasets previewed.")

    def _avg_remove_dataset(self, filename: str) -> None:
        """Remove a single dataset from the Average selection and re-plot."""
        # Deselect in file list
        for i in range(self._fb.file_list.count()):
            item = self._fb.file_list.item(i)
            if item.text() == filename and item.isSelected():
                item.setSelected(False)
                break
        self._on_selection_changed()
        self._preview_average(auto_triggered=True)

    def _avg_remove_after_dataset(self, filename: str) -> None:
        """Remove all datasets after the given one and re-plot."""
        selected = self._fb.get_selected_filenames()
        try:
            idx = selected.index(filename)
        except ValueError:
            return
        # Deselect all files after this one in the selected order
        to_deselect = set(selected[idx + 1:])
        for i in range(self._fb.file_list.count()):
            item = self._fb.file_list.item(i)
            if item.text() in to_deselect:
                item.setSelected(False)
        self._on_selection_changed()
        self._preview_average(auto_triggered=True)

    # ------------------------------------------------------------------ #
    #  Average tab — similarity analysis                                   #
    # ------------------------------------------------------------------ #

    def _on_similarity_check(self) -> None:
        """Run CorMap similarity analysis on the current Average selection."""
        from pyirena.core.similarity import check_similarity

        selected = self._fb.get_selected_filenames()
        if len(selected) < 2:
            self._status.setText("Select at least 2 files to check similarity.")
            return

        datasets, filenames = [], []
        for fname in selected:
            data = self._get_or_load(fname)
            if data is None:
                continue
            q = data['Q']
            I = data['Intensity']
            dI = self._error_or_generated(data)
            dQ = data.get('dQ')
            datasets.append((q, I, dI, dQ))
            filenames.append(fname)

        if len(datasets) < 2:
            self._status.setText("Could not load enough files for similarity check.")
            return

        method_key = self._sim_method_combo.currentData()
        ref_key = self._sim_ref_combo.currentData()
        p_min = self._sim_p_spin.value()
        normalize = self._sim_normalize_chk.isChecked()

        try:
            self._sim_results = check_similarity(
                datasets, filenames=filenames,
                method=method_key, reference=ref_key, p_min=p_min,
                normalize_scale=normalize,
            )
        except Exception as exc:
            self._status.setText(f"Similarity check error: {exc}")
            return

        self._populate_sim_table()
        n_results = len(self._sim_results)
        n_rejected = sum(1 for r in self._sim_results if not r.accepted)

        # Size the table to show all rows without scrolling (cap at 300px)
        self._sim_results_table.resizeRowsToContents()
        hh = self._sim_results_table.horizontalHeader().height()
        rows_h = sum(
            self._sim_results_table.rowHeight(i)
            for i in range(self._sim_results_table.rowCount())
        )
        table_h = min(hh + rows_h + 4, 300)
        self._sim_results_table.setFixedHeight(table_h)

        self._sim_reject_btn.setText(f"Auto-reject {n_rejected} below threshold")
        self._sim_reject_btn.setEnabled(n_rejected > 0)
        self._sim_results_table.setVisible(True)
        self._status.setText(
            f"Similarity check: {n_results} results for {len(filenames)} files — "
            f"{n_results - n_rejected} accepted, {n_rejected} rejected "
            f"(p < {p_min:.4f})."
        )

    def _on_similarity_auto_reject(self) -> None:
        """Deselect all rejected datasets and re-run the average preview."""
        for r in self._sim_results:
            if not r.accepted:
                self._avg_remove_dataset(r.filename)
        self._sim_results = []
        self._sim_results_table.setVisible(False)
        self._sim_reject_btn.setEnabled(False)
        self._sim_csv_btn.setEnabled(False)

    def _populate_sim_table(self) -> None:
        """Fill the results QTableWidget from self._sim_results."""
        self._sim_results_table.setRowCount(0)
        # Sorting off while filling; re-enabled on exit by the context manager.
        with populating(self._sim_results_table):
            for r in self._sim_results:
                row = self._sim_results_table.rowCount()
                self._sim_results_table.insertRow(row)

                if r.n_points > 0:
                    p_item = make_numeric_item(r.p_value, fmt="{:.4f}", align_right=False)
                    run_text = f"{r.longest_run} / {r.n_points}"
                else:
                    # Reference dataset: no p-value.  Sorts with the blanks.
                    p_item = NumericTableWidgetItem("— (ref)", None)
                    run_text = "—"

                if r.accepted:
                    status_text, fg, bg = "Accepted", QColor("#196f3d"), QColor("#d5f5e3")
                else:
                    status_text, fg, bg = "Rejected", QColor("#922b21"), QColor("#fde8e8")

                cells = [
                    QTableWidgetItem(r.filename),
                    p_item,
                    QTableWidgetItem(run_text),
                    QTableWidgetItem(status_text),
                ]
                for col in (1, 2, 3):
                    cells[col].setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                cells[3].setForeground(fg)
                for col, item in enumerate(cells):
                    item.setBackground(bg)
                    self._sim_results_table.setItem(row, col, item)

        self._sim_results_table.resizeRowsToContents()
        self._sim_csv_btn.setEnabled(bool(self._sim_results))

    def _save_similarity_csv(self) -> None:
        """Write the similarity results to CSV (full precision, shared writer)."""
        if not self._sim_results:
            self._status.setText("No similarity results to save — run a check first.")
            return
        headers = ["File", "p-value", "Longest run", "N points", "Status"]
        rows = [
            [
                r.filename,
                r.p_value if r.n_points > 0 else None,
                r.longest_run if r.n_points > 0 else None,
                r.n_points if r.n_points > 0 else None,
                "Accepted" if r.accepted else "Rejected",
            ]
            for r in self._sim_results
        ]
        folder = self._fb.current_folder or str(Path.home())
        default = str(Path(folder) / "similarity_results.csv")
        path = save_rows_as_csv(self, headers, rows, default, "Save similarity results as CSV")
        if path:
            self._status.setText(f"Similarity results saved to {Path(path).name}")

    def _clear_similarity_results(self) -> None:
        """Invalidate stale similarity results when selection changes."""
        self._sim_results = []
        self._sim_results_table.setRowCount(0)
        # Release the fixed height set by _on_similarity_check
        self._sim_results_table.setMinimumHeight(0)
        self._sim_results_table.setMaximumHeight(16777215)  # Qt QWIDGETSIZE_MAX
        self._sim_results_table.setVisible(False)
        self._sim_reject_btn.setText("Auto-reject 0 below threshold")
        self._sim_reject_btn.setEnabled(False)
        self._sim_csv_btn.setEnabled(False)

    def _preview_subtract(self) -> None:
        selected = self._fb.get_selected_filenames()
        samples = [f for f in selected if f != self._buffer_file]
        if not samples:
            self._status.setText("Select a sample file.")
            return
        if not self._buffer_file:
            self._status.setText("Right-click a file to set it as buffer.")
            return

        sample_data = self._get_or_load(samples[0])
        buffer_data = self._get_or_load(self._buffer_file)
        if sample_data is None or buffer_data is None:
            return

        try:
            scale = float(self._sub_scale_edit.text() or "1")
        except ValueError:
            scale = 1.0
        auto = self._sub_auto_chk.isChecked()
        if auto:
            self._update_cursor_display()

        # The same call Batch Run makes: slit flags passed, compatibility
        # checked (review #30 — the preview used to drop both, so a smeared
        # result was saved as pinhole and a mixed pair was not refused).
        result = self._run_operation(_TAB_SUBTRACT, samples[0])
        if result is None:
            self._invalidate_result()
            return
        # Update scale display if auto-scaled
        if auto:
            self._sub_scale_edit.setText(f"{result.metadata.get('buffer_scale', scale):.6g}")

        self._graph.clear_all()
        self._graph.plot_data(sample_data['Q'], sample_data['Intensity'],
                              sample_data.get('Error'), color='#2980b9', label='Sample')
        self._graph.plot_data(buffer_data['Q'], buffer_data['Intensity'],
                              buffer_data.get('Error'), color='#e74c3c', label='Buffer')
        self._set_result(result, samples[0])
        self._graph.plot_result(result.q, result.I)
        self._graph.set_y_range_from_data(sample_data['Intensity'], buffer_data['Intensity'])
        self._status.setText(f"Subtraction previewed (scale={result.metadata.get('buffer_scale', scale):.4g}).")

    def _preview_divide(self) -> None:
        selected = self._fb.get_selected_filenames()
        nums = [f for f in selected if f != self._denominator_file]
        if not nums:
            self._status.setText("Select a numerator file.")
            return
        if not self._denominator_file:
            self._status.setText("Right-click a file to set it as denominator.")
            return

        num_data = self._get_or_load(nums[0])
        den_data = self._get_or_load(self._denominator_file)
        if num_data is None or den_data is None:
            return

        # Same call as Batch Run (slit flags and compatibility check, #30).
        result = self._run_operation(_TAB_DIVIDE, nums[0])
        if result is None:
            self._invalidate_result()
            return

        self._graph.clear_all()
        self._graph.plot_data(num_data['Q'], num_data['Intensity'],
                              num_data.get('Error'), color='#2980b9', label='Numerator')
        self._graph.plot_data(den_data['Q'], den_data['Intensity'],
                              den_data.get('Error'), color='#e74c3c', label='Denominator')
        self._set_result(result, nums[0])
        self._graph.plot_result(result.q, result.I)
        self._graph.set_y_range_from_data(num_data['Intensity'], den_data['Intensity'])
        self._status.setText("Division previewed.")

    # ================================================================== #
    #  Common preview helper                                               #
    # ================================================================== #

    def _set_result(self, result: ManipResult, source: str) -> None:
        """Hold *result* as the one Save writes, computed from file *source*."""
        self._last_result = result
        self._last_result_source = source
        self._check_enable_buttons()

    def _invalidate_result(self) -> None:
        """Forget the previewed result and disable Save.

        Called from every path that changes the input (selection, buffer,
        denominator, folder, tab), so Save can never write one file's result
        under another file's name.
        """
        self._last_result = None
        self._last_result_source = None
        self._check_enable_buttons()

    def _error_or_generated(self, data: dict):
        """The dataset's uncertainty, or I × the generated-uncertainty fraction.

        Data without uncertainties get them estimated from the data (1.5.0;
        readers normally do this already), else the Data Selector's
        "Generated uncertainty fraction" (issue #38).
        """
        err = data.get('Error')
        if err is not None:
            return err
        from pyirena.state.state_manager import generated_noise_sigma
        return generated_noise_sigma(data['Intensity'], None, self._sm, q=data.get('Q'))

    def _show_preview(self, data: dict, result: ManipResult, source: str) -> None:
        """Show input data + result on the plot."""
        self._graph.clear_all()
        self._graph.plot_data(data['Q'], data['Intensity'], data.get('Error'))
        self._set_result(result, source)
        self._graph.plot_result(result.q, result.I)
        self._graph.set_y_range_from_data(data['Intensity'])
        n_in = len(data['Q'])
        n_out = len(result.q)
        self._status.setText(
            f"{result.operation} preview: {n_in} \u2192 {n_out} points."
        )

    # ================================================================== #
    #  Reference file loading (Rebin tab)                                  #
    # ================================================================== #

    def _load_rebin_reference(self) -> None:
        start = self._fb.current_folder or str(Path.home())
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Reference Q Grid", start,
            "HDF5/Text (*.h5 *.hdf5 *.hdf *.dat *.txt *.csv);;All files (*)",
        )
        if not path:
            return
        data = self._load_reference_file(path)
        if data is None:
            return
        self._rebin_ref_q = data['Q']
        self._rebin_ref_label.setText(f"({len(data['Q'])} pts from {Path(path).name})")
        self._status.setText(f"Reference Q grid loaded: {len(data['Q'])} points.")

    def _load_reference_file(self, filepath: str) -> Optional[dict]:
        """Load a reference data file, auto-detecting type by extension."""
        from pyirena.io.hdf5 import readGenericNXcanSAS, readTextFile
        from pyirena.io.text_import import clean_sas_arrays
        from pyirena.state.state_manager import text_import_settings
        fp = Path(filepath)
        ext = fp.suffix.lower()
        try:
            if ext in ('.dat', '.txt', '.csv'):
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
                return data
            elif ext in ('.h5', '.hdf5', '.hdf'):
                data = readGenericNXcanSAS(str(fp.parent), fp.name)
            else:
                data = readGenericNXcanSAS(str(fp.parent), fp.name)
            return data
        except Exception as exc:
            QMessageBox.warning(self, "Load Error",
                                f"Could not read reference file {fp.name}:\n{exc}")
            return None

    # ================================================================== #
    #  Save / Batch                                                        #
    # ================================================================== #

    def _apply_and_save(self) -> None:
        """Save the last previewed result to disk."""
        if self._last_result is None:
            self._status.setText("Nothing to save \u2014 preview an operation first.")
            return
        if not self._out_folder:
            self._status.setText("Set an output folder first.")
            return

        # Save under the file the result was computed from (recorded with the
        # result), not whatever happens to be selected now.
        source_file = self._last_result_source
        if not source_file:
            self._status.setText("No source file identified.")
            return

        self._save_result(source_file, self._last_result)

    def _save_result(self, source_filename: str, result: ManipResult) -> Optional[Path]:
        """Save a ManipResult to HDF5."""
        from pyirena.io.nxcansas_data_manipulation import save_manipulated_data

        folder = self._fb.current_folder
        if not folder:
            return None
        source_path = Path(os.path.join(folder, source_filename))

        # Determine if source is NXcanSAS
        data = self._get_or_load(source_filename)
        is_nxcansas = data.get('is_nxcansas', False) if data else False

        # Slit length for the output: subtract/divide record it in the result
        # metadata (operands guaranteed to match); scale/trim/rebin preserve the
        # source's smearing, so fall back to the source data value.
        slit_length_out = float(
            result.metadata.get('slit_length',
                                 (data.get('slit_length', 0.0) if data else 0.0)) or 0.0)

        try:
            out_path = save_manipulated_data(
                output_folder=Path(self._out_folder),
                source_path=source_path,
                source_is_nxcansas=is_nxcansas,
                q=result.q,
                I=result.I,
                dI=result.dI,
                dQ=result.dQ,
                operation=result.operation,
                provenance=result.metadata,
                slit_length=slit_length_out,
            )
            self._status.setText(f"Saved: {out_path.name}")
            return out_path
        except Exception as exc:
            QMessageBox.warning(self, "Save Error", f"Error saving:\n{exc}")
            self._status.setText(f"Save error: {exc}")
            return None

    def _batch_run(self) -> None:
        """Apply current operation to all selected files and save."""
        if not self._out_folder:
            self._status.setText("Set an output folder first.")
            return

        tab = self._tabs.currentIndex()
        selected = self._fb.get_selected_filenames()
        if not selected:
            self._status.setText("No files selected.")
            return

        saved = 0
        errors = 0

        if tab == _TAB_AVERAGE:
            # Average is a single operation on all selected files
            self._preview_average()
            if self._last_result is not None:
                out = self._save_result(self._last_result_source, self._last_result)
                saved = 1 if out else 0
        elif tab in (_TAB_SUBTRACT, _TAB_DIVIDE):
            # Process each sample file (excluding buffer/denominator)
            if tab == _TAB_SUBTRACT:
                exclude = self._buffer_file
                if not exclude:
                    self._status.setText("Set a buffer first.")
                    return
            else:
                exclude = self._denominator_file
                if not exclude:
                    self._status.setText("Set a denominator first.")
                    return

            samples = [f for f in selected if f != exclude]
            for fname in samples:
                data = self._get_or_load(fname)
                if data is None:
                    errors += 1
                    continue
                result = self._run_operation(tab, fname)
                if result is not None:
                    out = self._save_result(fname, result)
                    if out:
                        saved += 1
                    else:
                        errors += 1
                else:
                    errors += 1
        else:
            # Scale, Trim, Rebin: process each selected file independently
            for fname in selected:
                result = self._run_operation(tab, fname)
                if result is not None:
                    out = self._save_result(fname, result)
                    if out:
                        saved += 1
                    else:
                        errors += 1
                else:
                    errors += 1

        msg = f"Batch complete: {saved} saved"
        if errors:
            msg += f", {errors} error(s)"
        self._status.setText(msg)

    def _slit_compatible(self, a: dict, b: dict, op: str) -> bool:
        """Guard: subtract/divide of two curves is only valid when both have the
        same slit-smearing status (and matching slit length).  Delegates to the
        core :meth:`DataManipulation.check_slit_compatible` (the single source of
        truth, also enforced in the engine and batch) and shows its message."""
        ok, msg = DataManipulation.check_slit_compatible(
            bool(a.get('is_slit_smeared', False)), float(a.get('slit_length', 0.0) or 0.0),
            bool(b.get('is_slit_smeared', False)), float(b.get('slit_length', 0.0) or 0.0),
            op=op)
        if not ok:
            self._status.setText(msg)
        return ok

    def _run_operation(self, tab: int, filename: str) -> Optional[ManipResult]:
        """Run the current tab's operation on a single file."""
        data = self._get_or_load(filename)
        if data is None:
            return None

        q = data['Q']
        I = data['Intensity']
        dI = self._error_or_generated(data)
        dQ = data.get('dQ')

        try:
            if tab == _TAB_SCALE:
                s = float(self._scale_I_edit.text() or "1")
                bg = float(self._scale_bg_edit.text() or "0")
                unc_text = self._scale_unc_edit.text().strip()
                s_unc = float(unc_text) if unc_text else None
                return self._engine.scale(q, I, dI, dQ,
                                          ScaleConfig(s, bg, s_unc))
            elif tab == _TAB_TRIM:
                self._update_cursor_display()
                q_min, q_max = self._graph.get_cursor_q_range()
                if q_min is None or q_max is None:
                    return None
                return self._engine.trim(q, I, dI, dQ,
                                         TrimConfig(q_min, q_max))
            elif tab == _TAB_REBIN:
                mode_idx = self._rebin_mode.currentIndex()
                mode = ['log', 'linear', 'reference'][mode_idx]
                n_pts = self._rebin_npts.value()
                qmin_text = self._rebin_qmin.text().strip()
                qmax_text = self._rebin_qmax.text().strip()
                return self._engine.rebin(q, I, dI, dQ, RebinConfig(
                    mode=mode, n_points=n_pts,
                    q_min=float(qmin_text) if qmin_text else None,
                    q_max=float(qmax_text) if qmax_text else None,
                    reference_q=self._rebin_ref_q,
                ))
            elif tab == _TAB_SUBTRACT:
                buf_data = self._get_or_load(self._buffer_file)
                if buf_data is None:
                    return None
                if not self._slit_compatible(data, buf_data, "subtract"):
                    return None
                scale = float(self._sub_scale_edit.text() or "1")
                auto = self._sub_auto_chk.isChecked()
                auto_qmin = auto_qmax = None
                if auto:
                    q_min, q_max = self._graph.get_cursor_q_range()
                    auto_qmin, auto_qmax = q_min, q_max
                return self._engine.subtract(
                    q, I, dI, dQ,
                    buf_data['Q'], buf_data['Intensity'],
                    self._error_or_generated(buf_data),
                    SubtractConfig(scale, auto, auto_qmin, auto_qmax),
                    is_slit_smeared_sample=bool(data.get('is_slit_smeared', False)),
                    slit_length_sample=float(data.get('slit_length', 0.0) or 0.0),
                    is_slit_smeared_buffer=bool(buf_data.get('is_slit_smeared', False)),
                    slit_length_buffer=float(buf_data.get('slit_length', 0.0) or 0.0),
                )
            elif tab == _TAB_DIVIDE:
                den_data = self._get_or_load(self._denominator_file)
                if den_data is None:
                    return None
                if not self._slit_compatible(data, den_data, "divide"):
                    return None
                s = float(self._div_scale_edit.text() or "1")
                bg = float(self._div_bg_edit.text() or "0")
                return self._engine.divide(
                    q, I, dI, dQ,
                    den_data['Q'], den_data['Intensity'],
                    self._error_or_generated(den_data),
                    DivideConfig(s, bg),
                    is_slit_smeared_num=bool(data.get('is_slit_smeared', False)),
                    slit_length_num=float(data.get('slit_length', 0.0) or 0.0),
                    is_slit_smeared_den=bool(den_data.get('is_slit_smeared', False)),
                    slit_length_den=float(den_data.get('slit_length', 0.0) or 0.0),
                )
        except Exception as exc:
            self._status.setText(f"Error processing {filename}: {exc}")
            return None
        return None

    # ================================================================== #
    #  Output folder helpers                                               #
    # ================================================================== #

    def _create_default_output_folder(self) -> None:
        folder = self._fb.current_folder
        if not folder:
            self._status.setText("Select a data folder first.")
            return
        out = folder.rstrip('/\\') + '_manip'
        os.makedirs(out, exist_ok=True)
        self._out_folder = out
        self._out_folder_label.setText(os.path.basename(out))
        self._out_folder_label.setToolTip(out)
        self._check_enable_buttons()
        self._status.setText(f"Output folder: {out}")

    def _select_output_folder(self) -> None:
        start = self._fb.current_folder or str(Path.home())
        folder = QFileDialog.getExistingDirectory(self, "Select Output Folder", start)
        if folder:
            self._out_folder = folder
            self._out_folder_label.setText(os.path.basename(folder))
            self._out_folder_label.setToolTip(folder)
            self._check_enable_buttons()

    # ================================================================== #
    #  Button enable logic                                                 #
    # ================================================================== #

    def _check_enable_buttons(self) -> None:
        has_output = self._out_folder is not None
        has_result = self._last_result is not None
        has_selection = len(self._fb.get_selected_filenames()) > 0
        self._save_btn.setEnabled(has_output and has_result)
        self._batch_btn.setEnabled(has_output and has_selection)

    # ================================================================== #
    #  State persistence                                                   #
    # ================================================================== #

    def load_state(self) -> None:
        s = self._sm.get('data_manipulation') or {}
        folder = s.get('folder')
        if folder and os.path.isdir(folder):
            ft = s.get('file_type', 'HDF5 Nexus')
            self._fb.type_combo.setCurrentText(ft)
            sort_idx = s.get('sort_index', 6)
            self._fb.sort_combo.setCurrentIndex(int(sort_idx))
            self._fb.filter_edit.setText(s.get('filter', ''))
            self._fb.set_folder(folder)

        out = s.get('output_folder')
        if out and os.path.isdir(out):
            self._out_folder = out
            self._out_folder_label.setText(os.path.basename(out))
            self._out_folder_label.setToolTip(out)

        tab = s.get('active_tab', 0)
        self._tabs.setCurrentIndex(int(tab))

        # Scale tab
        self._scale_I_edit.setText(str(s.get('scale_I', 1.0)))
        self._scale_bg_edit.setText(str(s.get('scale_background', 0.0)))
        su = s.get('scale_uncertainty')
        self._scale_unc_edit.setText(str(su) if su is not None else "")

        # Rebin tab
        mode = s.get('rebin_mode', 'log')
        idx = {'log': 0, 'linear': 1, 'reference': 2}.get(mode, 0)
        self._rebin_mode.setCurrentIndex(idx)
        self._rebin_npts.setValue(int(s.get('rebin_n_points', 200)))
        rqmin = s.get('rebin_q_min')
        rqmax = s.get('rebin_q_max')
        self._rebin_qmin.setText(str(rqmin) if rqmin is not None else "")
        self._rebin_qmax.setText(str(rqmax) if rqmax is not None else "")

        # Subtract tab
        self._sub_scale_edit.setText(str(s.get('subtract_buffer_scale', 1.0)))
        self._sub_auto_chk.setChecked(bool(s.get('subtract_auto_scale', False)))

        # Divide tab
        self._div_scale_edit.setText(str(s.get('divide_denominator_scale', 1.0)))
        self._div_bg_edit.setText(str(s.get('divide_denominator_background', 0.0)))

        # Average tab — similarity settings
        from pyirena.core.similarity import SIMILARITY_METHODS
        method_keys = list(SIMILARITY_METHODS.keys())
        saved_method = s.get('similarity_method', 'cormap')
        method_idx = method_keys.index(saved_method) if saved_method in method_keys else 0
        self._sim_method_combo.setCurrentIndex(method_idx)
        saved_ref = s.get('similarity_reference', 'first')
        self._sim_ref_combo.setCurrentIndex(0 if saved_ref == 'first' else 1)
        self._sim_p_spin.setValue(float(s.get('similarity_p_min', 0.01)))
        self._sim_normalize_chk.setChecked(bool(s.get('similarity_normalize_scale', True)))

    def save_state(self) -> None:
        su_text = self._scale_unc_edit.text().strip()
        rqmin_text = self._rebin_qmin.text().strip()
        rqmax_text = self._rebin_qmax.text().strip()

        self._sm.update('data_manipulation', {
            'folder': self._fb.current_folder,
            'file_type': self._fb.get_file_type(),
            'sort_index': self._fb.sort_combo.currentIndex(),
            'filter': self._fb.filter_edit.text(),
            'output_folder': self._out_folder,
            'active_tab': self._tabs.currentIndex(),
            # Scale
            'scale_I': float(self._scale_I_edit.text() or 1),
            'scale_background': float(self._scale_bg_edit.text() or 0),
            'scale_uncertainty': float(su_text) if su_text else None,
            # Rebin
            'rebin_mode': ['log', 'linear', 'reference'][self._rebin_mode.currentIndex()],
            'rebin_n_points': self._rebin_npts.value(),
            'rebin_q_min': float(rqmin_text) if rqmin_text else None,
            'rebin_q_max': float(rqmax_text) if rqmax_text else None,
            # Subtract
            'subtract_buffer_scale': float(self._sub_scale_edit.text() or 1),
            'subtract_auto_scale': self._sub_auto_chk.isChecked(),
            # Divide
            'divide_denominator_scale': float(self._div_scale_edit.text() or 1),
            'divide_denominator_background': float(self._div_bg_edit.text() or 0),
            # Average — similarity
            'similarity_method': self._sim_method_combo.currentData(),
            'similarity_reference': self._sim_ref_combo.currentData(),
            'similarity_p_min': self._sim_p_spin.value(),
            'similarity_normalize_scale': self._sim_normalize_chk.isChecked(),
        })
        self._sm.save()

    def closeEvent(self, event) -> None:
        self.save_state()
        super().closeEvent(event)


# ===========================================================================
# Standalone entry point
# ===========================================================================

def main() -> None:
    """Entry point: ``pyirena-datamanip``."""
    from pyirena.logging_setup import install_excepthook, setup_logging
    setup_logging("gui")
    install_excepthook()
    import argparse

    parser = argparse.ArgumentParser(
        prog='pyirena-datamanip',
        description='Data Manipulation tool for SAS datasets.',
    )
    parser.add_argument('--folder', metavar='DIR',
                        help='Pre-populate the data folder.')
    args = parser.parse_args()

    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)
    apply_theme(app)

    window = DataManipulationPanel()
    if args.folder:
        window.set_folder(args.folder)
    window.show()
    sys.exit(app.exec())


if __name__ == '__main__':
    main()
