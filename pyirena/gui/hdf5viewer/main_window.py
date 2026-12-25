"""
HDF5ViewerWindow — main window for the Data Explorer tool.

Three-panel horizontal splitter:
  left   — FileTreeWidget  (folder/subfolder/file browser)
  centre — HDF5BrowserWidget  (lazy HDF5 content tree)
  right  — PlotControlsPanel  (tabs: 1D Graph / Collect Values)

Manages floating GraphWindow and CollectWindow instances.
State is saved/loaded via StateManager.
"""

from __future__ import annotations

import logging

log = logging.getLogger(__name__)


from pathlib import Path

from pyirena._docs import docs_url
from pyirena.gui._qt import (
    QAction,
    QCloseEvent,
    QDesktopServices,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QPushButton,
    QSplitter,
    QStatusBar,
    Qt,
    QUrl,
    QVBoxLayout,
    QWidget,
)
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.theme import set_button_role
from pyirena.gui.window_state import install_window_state

from . import pyirena_readers as _readers
from .collect_window import CollectWindow
from .file_tree import FileTreeWidget
from .graph_window import GraphWindow
from .hdf5_browser import HDF5BrowserWidget
from .multi_collect_window import MultiCollectWindow
from .plot_controls import PlotControlsPanel


def _collect_x_value(h5, filepath: str, i: int, x_spec: dict) -> float | None:
    """X value of the *i*-th selected file for Collect / Multi-Collect.

    *h5* is the file opened for the row (or its path, if it could not be
    opened); the sort key comes from the file name in *filepath*. "File
    order" is the 1-based position *i* + 1. For a sort key (temperature,
    time, pressure, order number) or a metadata path, a file without that
    value returns ``None``: its cell stays blank, it is left out of the plot
    and the caller counts it. Substituting the row number there put the
    point on a temperature (or time, pressure) axis at a made-up value.
    """
    kind = x_spec.get("type")
    if kind not in ("sortkey", "path"):
        return float(i + 1)
    x_val: float | None = None
    try:
        if kind == "sortkey":
            x_val = _readers.extract_sort_key_value(filepath, x_spec.get("sort_index", 6))
        else:
            x_val = _readers.read_metadata_value(h5, x_spec.get("path", ""))
    except Exception:
        log.debug("suppressed exception", exc_info=True)
    if x_val is None:
        return None
    try:
        return float(x_val)
    except (TypeError, ValueError):
        return None


class HDF5ViewerWindow(QMainWindow):
    """
    Main window for the Data Explorer tool.

    Parameters
    ----------
    initial_folder : str, optional
        If given, the FileTreeWidget is pre-loaded with this folder.
    state_manager : StateManager, optional
        Shared state manager.  If None, a fresh one is created.
    parent : QWidget, optional
    """

    def __init__(
        self,
        initial_folder: str | None = None,
        state_manager=None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Data Explorer")
        self.resize(1150, 700)

        # State
        self._state_manager = state_manager
        if self._state_manager is None:
            try:
                from pyirena.state.state_manager import StateManager
                self._state_manager = StateManager()
            except Exception:
                self._state_manager = None

        # Active graph window for "Add to active graph"
        self._active_graph: GraphWindow | None = None

        # Keep references to all open windows so they aren't GC'd
        self._graph_windows: list[GraphWindow] = []
        self._collect_windows: list[CollectWindow] = []
        self._multi_collect_windows: list[MultiCollectWindow] = []

        self._build_ui()
        self._wire_signals()
        self.load_state()

        if initial_folder:
            self._file_tree.set_folder(initial_folder)

    # ── UI construction ────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        central = QWidget()
        self.setCentralWidget(central)

        vl = QVBoxLayout(central)
        vl.setContentsMargins(0, 0, 0, 0)
        vl.setSpacing(0)

        # Application title + Help button
        title_w = QWidget()
        title_w.setStyleSheet("background:#ecf0f1; color:#202020; border-bottom:1px solid #bdc3c7;")
        title_row = QHBoxLayout(title_w)
        title_row.setContentsMargins(0, 0, 6, 0)
        title_row.setSpacing(6)
        title_lbl = QLabel("pyIrena Data Explorer")
        title_lbl.setStyleSheet(
            "font-size:13pt; font-weight:bold; color:#2c3e50;"
            "padding:6px 10px 5px 10px; background:transparent; border:none;"
        )
        title_row.addWidget(title_lbl, 1)
        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("data_explorer")))
        )
        title_row.addWidget(self._help_btn)
        vl.addWidget(title_w)

        splitter = QSplitter(Qt.Orientation.Horizontal)

        # Left panel — file tree
        self._file_tree = FileTreeWidget()
        self._file_tree.setMinimumWidth(220)
        splitter.addWidget(self._file_tree)

        # Centre panel — HDF5 content browser
        self._hdf5_browser = HDF5BrowserWidget()
        self._hdf5_browser.setMinimumWidth(260)
        splitter.addWidget(self._hdf5_browser)

        # Right panel — plot controls
        self._plot_controls = PlotControlsPanel()
        self._plot_controls.setMinimumWidth(280)
        splitter.addWidget(self._plot_controls)

        # Default widths
        splitter.setSizes([260, 320, 380])
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 0)
        splitter.setStretchFactor(2, 1)

        vl.addWidget(splitter, 1)

        # Status bar
        self._status_bar = QStatusBar()
        self.setStatusBar(self._status_bar)
        self._status_bar.showMessage("Ready")

        # Menu bar
        self._build_menu()

        # Reopen where the user left it, with the three panes as they were.
        install_window_state(self, 'data_explorer',
                             splitters={'main': splitter})
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)

    def _build_menu(self) -> None:
        menu_bar = self.menuBar()

        file_menu = menu_bar.addMenu("&File")
        close_act = QAction("Close", self)
        close_act.triggered.connect(self.close)
        file_menu.addAction(close_act)

        graph_menu = menu_bar.addMenu("&Graph")
        new_graph_act = QAction("New Graph", self)
        new_graph_act.triggered.connect(
            lambda: self._plot_controls._on_new_graph()
        )
        graph_menu.addAction(new_graph_act)

    # ── Signal wiring ──────────────────────────────────────────────────────

    def _wire_signals(self) -> None:
        # File tree → HDF5 browser
        self._file_tree.selection_changed.connect(self._on_file_selection_changed)

        # HDF5 browser → plot controls
        self._hdf5_browser.add_dataset_requested.connect(
            self._plot_controls.set_dataset_role
        )
        self._hdf5_browser.plot_known_type_requested.connect(
            self._on_plot_known_type
        )
        self._hdf5_browser.collect_value_requested.connect(
            self._plot_controls.set_collect_custom_path
        )
        self._hdf5_browser.multi_collect_item_requested.connect(
            self._plot_controls.set_multi_collect_path
        )
        self._hdf5_browser.set_x_axis_path_requested.connect(
            self._plot_controls.set_x_axis_path
        )

        # Plot controls → main window
        self._plot_controls.new_graph_requested.connect(self._open_new_graph)
        self._plot_controls.add_to_active_graph_requested.connect(
            self._add_to_active_graph
        )
        self._plot_controls.collect_requested.connect(self._open_collect_window)
        self._plot_controls.multi_collect_requested.connect(
            self._open_multi_collect_window
        )
        self._plot_controls.status_message.connect(self._status_bar.showMessage)

    # ── File selection ─────────────────────────────────────────────────────

    def _on_file_selection_changed(self, paths: list[str]) -> None:
        # Show first selected file in HDF5 browser
        first = paths[0] if paths else None
        self._hdf5_browser.load_file(first)
        # Tell plot controls which files are selected
        self._plot_controls.set_selected_files(paths)
        n = len(paths)
        if n == 0:
            self._status_bar.showMessage("No files selected")
        elif n == 1:
            self._status_bar.showMessage(Path(paths[0]).name)
        else:
            self._status_bar.showMessage(f"{n} files selected")

    # ── GraphWindow management ─────────────────────────────────────────────

    def _open_new_graph(self, curves: list[dict]) -> None:
        """Create a new GraphWindow and populate it with *curves*."""
        gw = GraphWindow(parent=None)
        self._graph_windows.append(gw)
        gw.became_active.connect(lambda w=gw: self._set_active_graph(w))
        gw.closed.connect(lambda w=gw: self._on_graph_closed(w))
        gw.show()
        self._set_active_graph(gw)

        # Apply per-graph axis labels / title carried on the curves (all curves
        # in one emitted group share the same quantity, hence the same labels).
        if curves:
            first = curves[0]
            gw.set_labels(
                title=first.get("title"),
                x_label=first.get("x_label"),
                y_label=first.get("y_label"),
            )

        for c in curves:
            gw.add_curve(
                x=c["x"], y=c["y"],
                label=c.get("label", ""),
                yerr=c.get("yerr"),
                xerr=c.get("xerr"),
                suggest_log_x=c.get("suggest_log_x", False),
                suggest_log_y=c.get("suggest_log_y", False),
            )

    def _add_to_active_graph(self, curves: list[dict]) -> None:
        """Add *curves* to the currently active GraphWindow."""
        if self._active_graph is None or not self._active_graph.isVisible():
            # No active graph — open a new one
            self._open_new_graph(curves)
            return

        for c in curves:
            self._active_graph.add_curve(
                x=c["x"], y=c["y"],
                label=c.get("label", ""),
                yerr=c.get("yerr"),
                xerr=c.get("xerr"),
                suggest_log_x=c.get("suggest_log_x", False),
                suggest_log_y=c.get("suggest_log_y", False),
            )

    def _set_active_graph(self, gw: GraphWindow) -> None:
        self._active_graph = gw

    def _on_graph_closed(self, gw: GraphWindow) -> None:
        if gw in self._graph_windows:
            self._graph_windows.remove(gw)
        if self._active_graph is gw:
            self._active_graph = (
                self._graph_windows[-1] if self._graph_windows else None
            )

    # ── Known-type plotting (from HDF5 browser right-click) ───────────────

    def _on_plot_known_type(self, type_key: str, group_path: str) -> None:
        """
        Immediately read data for *type_key* from the currently browsed file
        and open a new GraphWindow.
        """
        filepath = self._hdf5_browser._filepath
        if not filepath:
            self._status_bar.showMessage("No file loaded in HDF5 browser.")
            return

        stem = Path(filepath).stem
        curves = []

        try:
            if type_key == "nxcansas":
                result = _readers.read_nxcansas(filepath)
                if result:
                    curves.append({
                        "label": stem,
                        "x": result["Q"], "y": result["I"],
                        "yerr": result.get("dI"),
                        "xerr": None,
                        "suggest_log_x": True,
                        "suggest_log_y": True,
                    })

            elif type_key == "unified_fit":
                result = _readers.read_unified_fit(filepath)
                if result:
                    # Data + model
                    if result.get("I_data") is not None:
                        curves.append({
                            "label": f"{stem}  data",
                            "x": result["Q"], "y": result["I_data"],
                            "yerr": result.get("dI_data"),
                            "xerr": None,
                            "suggest_log_x": True,
                            "suggest_log_y": True,
                        })
                    curves.append({
                        "label": f"{stem}  UF model",
                        "x": result["Q"], "y": result["I_model"],
                        "yerr": None, "xerr": None,
                        "suggest_log_x": True,
                        "suggest_log_y": True,
                    })

            elif type_key == "sizes":
                result = _readers.read_sizes(filepath)
                if result:
                    curves.append({
                        "label": f"{stem}  Sizes I(Q)",
                        "x": result["Q"], "y": result["I_model"],
                        "yerr": None, "xerr": None,
                        "suggest_log_x": True,
                        "suggest_log_y": True,
                    })

            elif type_key == "waxs":
                result = _readers.read_waxs(filepath)
                if result and len(result["Q"]) > 0:
                    curves.append({
                        "label": f"{stem}  WAXS fit",
                        "x": result["Q"], "y": result["I_fit"],
                        "yerr": None, "xerr": None,
                        "suggest_log_x": False,
                        "suggest_log_y": False,
                    })

            elif type_key == "simple_fit":
                result = _readers.read_simple_fit(filepath)
                if result:
                    curves.append({
                        "label": f"{stem}  {result.get('model_name', 'Simple Fit')}",
                        "x": result["Q"], "y": result["I_model"],
                        "yerr": None, "xerr": None,
                        "suggest_log_x": True,
                        "suggest_log_y": True,
                    })

        except Exception as exc:
            self._status_bar.showMessage(f"Error reading {type_key}: {exc}")
            return

        if curves:
            self._open_new_graph(curves)
            self._status_bar.showMessage(
                f"Plotted {len(curves)} curve(s) from {stem}"
            )
        else:
            self._status_bar.showMessage(
                f"No {type_key} data found in {stem}"
            )

    # ── Collect window ─────────────────────────────────────────────────────

    def _open_collect_window(
        self, spec: dict, x_spec: dict, label_spec: dict
    ) -> None:
        """
        Collect 0D values from all selected files and open a CollectWindow.
        """
        selected = self._file_tree.get_selected_paths()
        if not selected:
            self._status_bar.showMessage("No files selected.")
            return

        rows = []
        for i, filepath in enumerate(selected):
            stem = Path(filepath).stem

            # One open of the file serves the Y and the X value.
            with _readers.opened_or_path(filepath) as h5:
                # Collect Y value
                y_val = None
                y_err = None
                try:
                    collected = _readers.collect_value(h5, spec)
                    if collected is not None:
                        if isinstance(collected, (list, tuple)) and len(collected) == 2:
                            y_val, y_err = float(collected[0]), float(collected[1])
                        else:
                            y_val = float(collected)
                except Exception:
                    log.debug("suppressed exception", exc_info=True)

                x_val = _collect_x_value(h5, filepath, i, x_spec)

            rows.append({
                "file": stem,
                "x_value": x_val,
                "y_value": y_val,
                "y_error": y_err,
            })

        if not any(r["y_value"] is not None for r in rows):
            self._status_bar.showMessage("No values could be collected.")
            return

        cw = CollectWindow(
            rows=rows,
            x_label=label_spec.get("x_label", ""),
            y_label=label_spec.get("y_label", ""),
            title=label_spec.get("title", ""),
            parent=None,
        )
        self._collect_windows.append(cw)
        cw.destroyed.connect(lambda obj=None, w=cw: self._on_collect_closed(w))
        cw.show()
        n_no_x = sum(r["x_value"] is None for r in rows)
        self._status_bar.showMessage(
            f"Collected {sum(r['y_value'] is not None for r in rows)}/{len(rows)} values."
            + (f" {n_no_x} file(s) have no {label_spec.get('x_label', 'X')} value and "
               "are not plotted." if n_no_x else "")
        )

    def _on_collect_closed(self, cw: CollectWindow) -> None:
        if cw in self._collect_windows:
            self._collect_windows.remove(cw)

    # ── Multi-Collect window ────────────────────────────────────────────────

    def _open_multi_collect_window(
        self, items_spec: list, x_spec: dict, label_spec: dict
    ) -> None:
        """Collect multiple HDF5 items from all selected files and open a MultiCollectWindow."""
        selected = self._file_tree.get_selected_paths()
        if not selected:
            self._status_bar.showMessage("No files selected.")
            return

        item_labels = [
            it.get("label") or it.get("path", "").split("/")[-1]
            for it in items_spec
        ]

        rows = []
        for i, filepath in enumerate(selected):
            stem = Path(filepath).stem

            # One open of the file serves the X value and every item.
            with _readers.opened_or_path(filepath) as h5:
                x_val = _collect_x_value(h5, filepath, i, x_spec)

                # Collect each item
                values = []
                for item_spec in items_spec:
                    try:
                        val, _kind = _readers.read_hdf5_item(
                            h5,
                            item_spec.get("path", ""),
                            item_spec.get("reduction", "sum"),
                        )
                    except Exception:
                        val = None
                    values.append(val)

            rows.append({
                "file":    stem,
                "x_value": x_val,
                "values":  values,
            })

        mw = MultiCollectWindow(
            rows=rows,
            x_label=label_spec.get("x_label", "X"),
            item_labels=item_labels,
            title=label_spec.get("title", "Multi-Collect"),
            parent=None,
        )
        self._multi_collect_windows.append(mw)
        mw.destroyed.connect(
            lambda obj=None, w=mw: self._on_multi_collect_closed(w)
        )
        mw.show()
        n_ok = sum(any(v is not None for v in r["values"]) for r in rows)
        n_no_x = sum(r["x_value"] is None for r in rows)
        self._status_bar.showMessage(
            f"Multi-Collect: {n_ok}/{len(rows)} file(s), {len(items_spec)} item(s)."
            + (f" {n_no_x} file(s) have no {label_spec.get('x_label', 'X')} value "
               "(left blank)." if n_no_x else "")
        )

    def _on_multi_collect_closed(self, mw: MultiCollectWindow) -> None:
        if mw in self._multi_collect_windows:
            self._multi_collect_windows.remove(mw)

    # ── State save / restore ───────────────────────────────────────────────

    def load_state(self) -> None:
        if self._state_manager is None:
            return
        try:
            st = self._state_manager.get("hdf5_viewer") or {}
            folder = st.get("last_folder", "")
            if folder:
                self._file_tree.set_folder(folder)
            sort_idx = st.get("sort_index", 6)
            self._file_tree.set_sort_index(sort_idx)
            flt = st.get("filter_text", "")
            if flt:
                self._file_tree.set_filter(flt)
        except Exception:
            log.debug("suppressed exception", exc_info=True)

    def save_state(self) -> None:
        if self._state_manager is None:
            return
        try:
            st = {
                "last_folder": self._file_tree.root_folder,
                "sort_index": self._file_tree._sort_index,
                "filter_text": self._file_tree._filter_text,
            }
            self._state_manager.update("hdf5_viewer", st)
            self._state_manager.save()
        except Exception:
            log.debug("suppressed exception", exc_info=True)

    # ── Window lifecycle ───────────────────────────────────────────────────

    def closeEvent(self, event: QCloseEvent) -> None:
        self.save_state()
        # Close child windows
        for gw in list(self._graph_windows):
            gw.close()
        for cw in list(self._collect_windows):
            cw.close()
        self._hdf5_browser.clear()
        super().closeEvent(event)
