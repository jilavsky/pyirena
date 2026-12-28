"""
pyirena.gui.data_loading — shared data-loading helpers and the DataFileLoaderRow widget.

This module provides:

``load_data_file(parent, file_path, error_fraction)``
    The canonical "load one SAS file" function used by every tool panel.
    Text files are routed through ``ensure_nxcansas_sibling`` (clean + convert)
    so all callers receive a valid HDF5 path and ``is_nxcansas=True``.
    HDF5 files with multiple datasets show a picker dialog.
    Returns ``(data_dict, hdf5_path_str, display_name)`` or ``None``.

``DataFileLoaderRow``
    A thin reusable QWidget — one read-only filename field + "Open…" button.
    Emits ``data_loaded(data, hdf5_path, display_name)`` after a successful
    file open via its own dialog.  Also keeps the filename display in sync
    when data is pushed in externally (via the Data Selector).

All tool panels use ``DataFileLoaderRow`` at the top of their left panel so
a file can be opened either from the Data Selector or directly from the tool.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Callable, Optional

from pyirena.gui._qt import (
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QWidget,
    Signal,
)
from pyirena.gui.file_drop import drop_hint, enable_file_drop

log = logging.getLogger(__name__)

# ── Standalone helpers (no Qt parent required) ────────────────────────────────

def prompt_dataset_choice(parent: QWidget, filename: str, datasets: list) -> Optional[str]:
    """Ask the user which SAS dataset to load from a multi-dataset HDF5 file.

    Parameters
    ----------
    parent    : QWidget to use as dialog parent.
    filename  : File name for the dialog title.
    datasets  : List of ``{'path', 'name', ...}`` dicts from
                ``list_nxcansas_datasets``.

    Returns
    -------
    HDF5 data_path string, or ``None`` if the user cancelled.
    """
    items = [f"{d['name']}   [{d['path']}]" for d in datasets]
    item, ok = QInputDialog.getItem(
        parent,
        "Multiple data sets",
        f"'{filename}' contains {len(datasets)} SAS data sets.\n"
        "Select the one to load:",
        items,
        0,      # default — first (the file's @default dataset)
        False,  # not editable
    )
    if not ok:
        return None
    return datasets[items.index(item)]['path']


def _report_load_error(parent, report_error, title: str, text: str) -> None:
    """A load error as a modal box, or through *report_error* when one is given."""
    if report_error is not None:
        report_error(title, text)
    else:
        QMessageBox.critical(parent, title, text)


def read_nxcansas_with_picker(
    parent: QWidget,
    path: str,
    filename: str,
    status_cb: Optional[Callable[[str], None]] = None,
    choose_dataset: Optional[Callable[[QWidget, str, list], Optional[str]]] = None,
    report_error: Optional[Callable[[str, str], None]] = None,
) -> Optional[dict]:
    """Load NXcanSAS data, prompting when the file holds several datasets.

    Parameters
    ----------
    parent    : QWidget to use as dialog parent.
    path      : Directory containing the file.
    filename  : File name.
    status_cb : Optional callable to receive status-text updates.
    choose_dataset : Replaces the picker dialog for multi-dataset files; same
                signature and return as :func:`prompt_dataset_choice`. The
                Series walker passes one that asks once and then reuses the
                choice for every file of the series.
    report_error : ``f(title, text)`` replacing the error box (Series runs,
                which must not stop on a modal dialog).

    Returns
    -------
    Data dict on success, or ``None`` on failure / user cancel.
    """
    from pyirena.io.hdf5 import _filter_smr, list_nxcansas_datasets, readGenericNXcanSAS

    try:
        datasets = list_nxcansas_datasets(path, filename)
    except Exception as e:
        _report_load_error(parent, report_error, "Load Error",
                           f"Could not read {filename}:\n{e}")
        return None

    selectable = _filter_smr(datasets)
    data_path = None
    if len(selectable) > 1:
        chooser = choose_dataset or prompt_dataset_choice
        data_path = chooser(parent, filename, selectable)
        if data_path is None:
            if status_cb:
                status_cb("Load cancelled — no data set selected.")
            return None
    elif selectable:
        data_path = selectable[0]['path']

    data = readGenericNXcanSAS(path, filename, data_path=data_path)
    if data is None:
        _report_load_error(parent, report_error, "Load Error",
                           f"Could not load data from {filename}")
    return data


def sibling_rebuild_prompt(parent):
    """``confirm_rebuild`` callback for ``ensure_nxcansas_sibling`` in the GUI.

    Asks before a converted ``.h5`` that holds stored results is re-converted
    (Q-unit setting changed, or the text file changed): **Recreate** keeps the
    old file as ``….h5.bak`` and converts again; **Keep existing** uses the
    old file and its results unchanged; **Cancel** stops loading.
    """
    from pyirena.gui._qt import QMessageBox

    def confirm(info) -> str:
        box = QMessageBox(parent)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setWindowTitle("Re-convert data file?")
        box.setText(info.describe())
        box.setInformativeText(
            "Recreate: convert again with the current settings; the old file, "
            "with its results, is kept next to it as a .h5.bak backup.\n"
            "Keep existing: use the old file and its results unchanged.")
        recreate = box.addButton("Recreate", QMessageBox.ButtonRole.AcceptRole)
        keep = box.addButton("Keep existing", QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(recreate)
        box.exec()
        clicked = box.clickedButton()
        if clicked is recreate:
            return "recreate"
        if clicked is keep:
            return "keep"
        return "cancel"

    return confirm


def correlated_noise_prompt(parent, state_manager=None):
    """``on_correlated_noise`` callback for ``ensure_nxcansas_sibling`` in the GUI.

    Called when uncertainties estimated for a file without them look
    correlated between neighbouring points (rebinned, desmeared or smoothed
    data, so σ is probably too small). A choice remembered in the Data
    Selector setting (*Configure → Text File Options*) is applied without
    asking; otherwise the user picks **Use estimate** or **Use fraction of
    I**, and may tick *Remember* to store it — batch, api and scripts follow
    the same setting.
    """
    from pyirena.gui._qt import QCheckBox, QMessageBox
    from pyirena.state.state_manager import StateManager, text_import_settings

    def ask(estimate, name) -> str:
        sm = state_manager if state_manager is not None else StateManager()
        settings = text_import_settings(sm)
        if settings["correlated_noise"] in ("estimate", "fraction"):
            return settings["correlated_noise"]
        frac = settings["error_fraction"]
        box = QMessageBox(parent)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setWindowTitle("Uncertainties may be too small")
        box.setText(f"{name} has no uncertainties, so pyIrena estimated them from "
                    "the point-to-point scatter of the data. The scatter of "
                    "neighbouring points is correlated.")
        box.setInformativeText(
            "This usually means the data were rebinned by interpolation, desmeared "
            "or smoothed, and the estimated uncertainties are too small (often 2-3x). "
            "It can also mean the curve has features narrower than the point "
            "spacing.\n\n"
            "Use estimate: keep the estimated uncertainties (a warning is recorded "
            f"in the file).\nUse {frac:g} x I: use the fallback fraction "
            "(Configure → Text File Options).")
        use_est = box.addButton("Use estimate", QMessageBox.ButtonRole.AcceptRole)
        box.addButton(f"Use {frac:g} x I", QMessageBox.ButtonRole.ActionRole)
        remember = QCheckBox("Remember my choice (also used by batch and scripts)")
        box.setCheckBox(remember)
        box.setDefaultButton(use_est)
        box.exec()
        choice = "estimate" if box.clickedButton() is use_est else "fraction"
        if remember.isChecked():
            sm.set('data_selector', 'correlated_noise', choice)
            sm.save()
        return choice

    return ask


def load_data_file(
    parent: QWidget,
    file_path: str,
    error_fraction: float = 0.05,
    q_unit: str = '1/A',
    choose_dataset: Optional[Callable[[QWidget, str, list], Optional[str]]] = None,
    report_error: Optional[Callable[[str, str], None]] = None,
) -> Optional[tuple]:
    """Load one SAS file for use by a fitting tool.

    Text files (.txt/.dat/.csv) are converted to a cleaned NXcanSAS HDF5
    sibling on first use (see ``pyirena.io.text_import``).  All callers
    receive ``is_nxcansas=True`` and a valid HDF5 filepath.

    Parameters
    ----------
    parent         : QWidget to use as dialog parent for error messages.
    file_path      : Path to the data file (text or HDF5).
    error_fraction : Fallback fractional uncertainty (data without uncertainties
                     get them estimated from the data).
    q_unit         : Assumed Q unit of text files; converted to 1/Å on load.
    choose_dataset : Optional replacement for the multi-dataset picker dialog
                     (see :func:`read_nxcansas_with_picker`).
    report_error   : ``f(title, text)``; when given the load is *unattended*
                     (a Series run): errors go to it instead of a modal box,
                     and a text file is converted without the two questions,
                     with the answers batch and the API use: an out-of-date
                     conversion holding results is recreated (the old file
                     kept as a backup), and correlated-looking uncertainty
                     estimates follow the Data Selector setting ("ask" counts
                     as "estimate").

    Returns
    -------
    ``(data_dict, hdf5_path_str, display_name)`` on success, or ``None``.

    ``data_dict``     has keys Q, Intensity, Error, … (from readGenericNXcanSAS).
    ``hdf5_path_str`` is the path tools should use for result saving.
    ``display_name``  is a human-readable label (original filename/stem).
    """
    from pyirena.io.text_import import ConversionCancelled, ensure_nxcansas_sibling

    fp = Path(file_path)
    try:
        if fp.suffix.lower() in ('.txt', '.dat', '.csv'):
            if report_error is None:
                questions = dict(confirm_rebuild=sibling_rebuild_prompt(parent),
                                 on_correlated_noise=correlated_noise_prompt(parent))
            else:
                from pyirena.state.state_manager import StateManager, text_import_settings
                questions = dict(correlated_noise=text_import_settings(
                    StateManager())["correlated_noise"])
            h5_path = ensure_nxcansas_sibling(
                fp, error_fraction=error_fraction, q_unit=q_unit, **questions)
            data = read_nxcansas_with_picker(
                parent, str(h5_path.parent), h5_path.name,
                choose_dataset=choose_dataset, report_error=report_error,
            )
            if data is None:
                return None
            return data, str(h5_path), fp.stem + h5_path.suffix
        else:
            data = read_nxcansas_with_picker(parent, str(fp.parent), fp.name,
                                             choose_dataset=choose_dataset,
                                             report_error=report_error)
            if data is None:
                return None
            return data, str(fp), fp.name
    except ConversionCancelled:
        return None
    except Exception as exc:
        _report_load_error(parent, report_error, "Load Error",
                           f"Could not load '{fp.name}':\n{exc}")
        return None


# ── DataFileLoaderRow widget ──────────────────────────────────────────────────

class DataFileLoaderRow(QWidget):
    """A one-row widget: read-only filename field + 'Open…' button.

    Emits ``data_loaded(data, hdf5_path, display_name)`` after the user picks
    a file through the dialog and it loads successfully.

    Also call ``set_filename(name)`` when data arrives via ``set_data`` from
    the Data Selector so the display stays in sync.

    Usage::

        self.data_loader = DataFileLoaderRow(state_manager=self.state_manager)
        self.data_loader.data_loaded.connect(self._on_data_loaded)
        layout.addWidget(self.data_loader)

        # In set_data():
        self.data_loader.set_filename(display_name)

        # Slot:
        def _on_data_loaded(self, data, hdf5_path, display_name):
            self.set_data(data['Q'], data['Intensity'], data.get('Error'),
                          display_name, filepath=hdf5_path, is_nxcansas=True)
    """

    data_loaded = Signal(object, str, str)   # data_dict, hdf5_path, display_name

    def __init__(self, state_manager=None, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._state_manager = state_manager
        self._error_fraction: float = 0.05
        self._q_unit: str = '1/A'

        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(4)

        self._edit = QLineEdit()
        self._edit.setReadOnly(True)
        self._edit.setPlaceholderText("(no file selected)")
        self._edit.setToolTip(
            "Currently loaded data file.\n"
            "Click 'Open…' to load a different file, or select one in the Data Selector.\n"
            + drop_hint("a data file")
        )
        row.addWidget(self._edit, 1)

        btn = QPushButton("Open…")
        btn.setFixedWidth(60)
        btn.setToolTip(
            "Open an NXcanSAS/HDF5 or ASCII text (.dat/.txt/.csv) file.\n"
            "Text files are automatically cleaned and converted to NXcanSAS."
        )
        btn.clicked.connect(self._on_open_clicked)
        row.addWidget(btn)
        self._row = row

        # Dropping a file anywhere on this row loads it — every fit panel
        # embeds this widget, so they all gain drag-and-drop from here.
        enable_file_drop(self, self._on_files_dropped, accept_folders=False)

    # ── Public API ────────────────────────────────────────────────────────

    def set_filename(self, name: str) -> None:
        """Update the display field (call from set_data when data arrives externally)."""
        self._edit.setText(name)

    def add_widget(self, widget: QWidget) -> None:
        """Append *widget* to the right end of the row (e.g. the Series toggle)."""
        self._row.addWidget(widget)

    def set_error_fraction(self, value: float) -> None:
        """Override the default 5 % fractional uncertainty used for text files."""
        self._error_fraction = value

    def set_q_unit(self, value: str) -> None:
        """Override the assumed Q unit (default '1/A') used for text files."""
        self._q_unit = value

    # ── Internal ──────────────────────────────────────────────────────────

    def _last_folder(self) -> str:
        if self._state_manager is not None:
            return (self._state_manager.get('data_selector') or {}).get('last_folder', '')
        return ''

    def _save_last_folder(self, folder: str) -> None:
        if self._state_manager is not None:
            try:
                self._state_manager.set('data_selector', 'last_folder', folder)
            except Exception:
                log.debug("suppressed exception", exc_info=True)

    def _on_open_clicked(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open SAS data file",
            self._last_folder(),
            "SAS data (*.h5 *.hdf5 *.hdf *.nxs *.dat *.txt *.csv);;All files (*)",
        )
        if not path:
            return
        self.load_path(path)

    def load_path(self, path: str, choose_dataset=None, report_error=None) -> bool:
        """Load one data file and announce it, as if it had been picked in the dialog.

        Shared by the Open button, by dropping a file onto the panel and by
        the Series walker, so every one of them goes through exactly the same
        loading, unit handling and error reporting.

        Args:
            path: File to load.
            choose_dataset: Optional replacement for the multi-dataset picker
                (see :func:`read_nxcansas_with_picker`).
            report_error: ``f(title, text)`` for an unattended load (Series
                run), see :func:`load_data_file`.

        Returns:
            True when the file loaded and ``data_loaded`` was emitted.
        """
        if not path:
            return False

        self._save_last_folder(str(Path(path).parent))

        # Sync error_fraction / q_unit from state manager if available
        if self._state_manager is not None:
            self._error_fraction = self._state_manager.get(
                'data_selector', 'error_fraction', 0.05
            )
            self._q_unit = self._state_manager.get(
                'data_selector', 'q_unit', '1/A'
            )

        res = load_data_file(self, path, error_fraction=self._error_fraction,
                             q_unit=self._q_unit, choose_dataset=choose_dataset,
                             report_error=report_error)
        if res is None:
            return False
        data, hdf5_path, display_name = res
        self._edit.setText(display_name)
        self.data_loaded.emit(data, hdf5_path, display_name)
        return True

    def _on_files_dropped(self, paths) -> None:
        """A file was dropped on the panel — load the first one.

        A fit panel holds one dataset, so dropping several files loads the
        first and says so rather than silently ignoring the rest.
        """
        if not paths:
            return
        if len(paths) > 1:
            log.info("%d files dropped; loading the first (%s)",
                     len(paths), Path(paths[0]).name)
        self.load_path(paths[0])
