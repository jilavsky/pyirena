"""
FileTreeWidget — collapsible file-tree for browsing HDF5 files in a folder
and its subfolders.

Key design:
- Top-level items: HDF5 files in the root folder + subfolder nodes.
- Subfolder nodes expand lazily (children populated on itemExpanded).
- Each file item stores the full absolute path as Qt.UserRole data so that
  identically-named files in different subfolders are unambiguous.
- Multi-selection is enabled across the whole tree.
- Sorting is driven by the same sort-key functions as the Data Selector.
- Folders are listed off the GUI thread (``folder_scan.FolderScanJob``):
  files appear as soon as the folder's listing is back, subfolders as their
  recursive HDF5 check finishes. On an SSHFS drive the recursive check used
  to freeze the window (decided 26-12-2026).
"""

from __future__ import annotations

import logging

log = logging.getLogger(__name__)


import os
from typing import Callable

from pyirena.core.file_sorting import SORT_LABELS, SORT_TOOLTIP, sort_names
from pyirena.gui._qt import (
    QBrush,
    QColor,
    QComboBox,
    QFileDialog,
    QFont,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSizePolicy,
    Qt,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
    Signal,
)
from pyirena.gui.file_drop import drop_hint, enable_file_drop, first_folder
from pyirena.gui.file_filter import FILTER_PLACEHOLDER, FILTER_TOOLTIP, make_file_matcher

from .folder_scan import HDF5_EXTENSIONS, FolderScanJob, start_job  # noqa: F401

# Sort modes come from the one shared implementation; see
# pyirena.core.file_sorting (they used to be copied into every browser).

# Qt user-data role used to store the absolute file path on file items
_PATH_ROLE = Qt.ItemDataRole.UserRole
# Folder nodes: absolute folder path, and whether its children were requested
_FOLDER_ROLE = Qt.ItemDataRole.UserRole + 1
_LOADED_ROLE = Qt.ItemDataRole.UserRole + 2
# Marks the "Loading…" row shown while a folder is being listed
_PLACEHOLDER_ROLE = Qt.ItemDataRole.UserRole + 3


class FileTreeWidget(QWidget):
    """
    A folder browser that lists HDF5 files and supports collapsible subfolders.

    Signals
    -------
    selection_changed(list[str])
        Emitted whenever the tree selection changes.
        Carries the absolute paths of all currently selected *file* items.
    folder_changed(str)
        Emitted when the user picks a new root folder.
    """

    selection_changed = Signal(list)
    folder_changed = Signal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._root_folder: str = ""
        self._sort_index: int = 6   # Order number ↑ (same default as data_selector)
        self._filter_text: str = ""
        self._building: bool = False  # guard against recursive expand signals
        # Background scans (folder_scan): results carry the generation they
        # were started in; a refresh bumps it so older results are dropped.
        self._generation: int = 0
        self._jobs: dict[str, FolderScanJob] = {}        # folder -> running job
        self._folder_items: dict[str, QTreeWidgetItem] = {}
        self._root_listed: bool = False
        self._pending_drop: list[str] | None = None

        self._build_ui()
        # The jobs outlive this widget (folder_scan keeps them); stop them
        # when it goes away. The lambda holds the dict, not the widget.
        self.destroyed.connect(lambda *_a, jobs=self._jobs: [j.cancel() for j in list(jobs.values())])

    # ── UI construction ────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        layout.setSpacing(3)

        # Panel subtitle
        subtitle = QLabel("File Select")
        subtitle.setStyleSheet(
            "font-size:10pt; font-weight:bold; color:#2c3e50;"
            "padding:3px 4px; background:#dfe6e9; border-bottom:1px solid #b2bec3;"
        )
        layout.addWidget(subtitle)

        # Folder selection row
        folder_row = QHBoxLayout()
        self._folder_btn = QPushButton("Select Folder")
        self._folder_btn.setMaximumWidth(100)
        self._folder_btn.clicked.connect(self._select_folder)
        self._folder_label = QLabel("(no folder)")
        self._folder_label.setWordWrap(False)
        self._folder_label.setSizePolicy(
            QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred
        )
        folder_row.addWidget(self._folder_btn)
        folder_row.addWidget(self._folder_label, 1)
        layout.addLayout(folder_row)

        # Sort row
        self._sort_combo = QComboBox()
        self._sort_combo.addItems(SORT_LABELS)
        self._sort_combo.setToolTip(SORT_TOOLTIP)
        self._sort_combo.setCurrentIndex(self._sort_index)
        self._sort_combo.currentIndexChanged.connect(self._on_sort_changed)
        layout.addWidget(self._sort_combo)

        # Filter row (below sort)
        self._filter_edit = QLineEdit()
        self._filter_edit.setPlaceholderText(FILTER_PLACEHOLDER)
        self._filter_edit.setToolTip(FILTER_TOOLTIP)
        self._filter_edit.textChanged.connect(self._on_filter_changed)
        layout.addWidget(self._filter_edit)

        # Count label
        self._count_label = QLabel("")
        self._count_label.setStyleSheet("font-size:9pt; color:#777;")
        layout.addWidget(self._count_label)

        # Tree
        self._tree = QTreeWidget()
        self._tree.setHeaderHidden(True)
        self._tree.setSelectionMode(
            QTreeWidget.SelectionMode.ExtendedSelection
        )
        self._tree.setIndentation(14)
        self._tree.itemExpanded.connect(self._on_item_expanded)
        self._tree.itemSelectionChanged.connect(self._on_selection_changed)
        self._tree.setToolTip(drop_hint("a folder or HDF5 files"))
        layout.addWidget(self._tree, 1)

        # Dropping a folder browses it; dropping files browses their folder and
        # selects them.  Installed on the whole widget so the drop target is the
        # entire left pane, not just the tree rows.
        enable_file_drop(self, self.open_dropped_paths, extensions=tuple(HDF5_EXTENSIONS))

    # ── Public API ─────────────────────────────────────────────────────────

    @property
    def root_folder(self) -> str:
        return self._root_folder

    def set_folder(self, folder: str) -> None:
        """Load a new root folder into the tree."""
        if not folder or not os.path.isdir(folder):
            return
        self._root_folder = folder
        self._folder_label.setText(os.path.basename(folder) or folder)
        self._folder_label.setToolTip(folder)
        self._refresh_tree()
        self.folder_changed.emit(folder)

    def open_dropped_paths(self, paths: list[str]) -> None:
        """Browse what was dropped: switch to its folder and select the files.

        Dropping a folder is the common case (a measurement directory), and
        ``collect_dropped_paths`` has already expanded it to the HDF5 files
        inside, so both gestures land here the same way.
        """
        if not paths:
            return

        folder = first_folder(paths)
        if folder and folder != self._root_folder:
            self.set_folder(folder)
        if not self._root_listed:
            # The folder is still being listed; select when its files arrive.
            self._pending_drop = list(paths)
            return

        wanted = {os.path.basename(p) for p in paths
                  if os.path.dirname(p) == self._root_folder}
        if not wanted:
            return

        self._tree.clearSelection()
        matched = 0
        root = self._tree.invisibleRootItem()
        for i in range(root.childCount()):
            item = root.child(i)
            if item.data(0, _PATH_ROLE) and item.text(0) in wanted:
                item.setSelected(True)
                matched += 1
                if matched == 1:
                    self._tree.scrollToItem(item)
        if not matched and self._filter_text:
            # The dropped files exist but the filter hides them; clearing it is
            # less confusing than a drop that appears to do nothing.
            log.info("dropped files hidden by filter %r — clearing it", self._filter_text)
            self.set_filter("")
            self.open_dropped_paths(paths)

    def get_selected_paths(self) -> list[str]:
        """Absolute paths of the selected files the user can see, in display order.

        Walks the tree top to bottom, so every consumer (plots, the "File
        order" X axis, CSV export) gets the order shown on screen rather than
        the order the files were clicked, and never a file the filter hides.
        """
        paths: list[str] = []

        def walk(parent: QTreeWidgetItem) -> None:
            for i in range(parent.childCount()):
                child = parent.child(i)
                if child.isHidden():
                    continue
                path = child.data(0, _PATH_ROLE)
                if path is None:
                    walk(child)
                elif child.isSelected():
                    paths.append(str(path))

        walk(self._tree.invisibleRootItem())
        return paths

    def set_sort_index(self, idx: int) -> None:
        self._sort_combo.setCurrentIndex(idx)

    def scanning(self) -> bool:
        """True while a folder of the current tree is still being listed."""
        return bool(self._jobs)

    def wait_for_scan(self, timeout_s: float = 60.0) -> bool:
        """Process events until every scan of the current tree has finished.

        For tests and scripts; the GUI itself never waits. Returns False on
        timeout.
        """
        import time

        from pyirena.gui._qt import QApplication

        deadline = time.monotonic() + timeout_s
        while self._jobs and time.monotonic() < deadline:
            QApplication.processEvents()
            time.sleep(0.005)
        QApplication.processEvents()
        return not self._jobs

    def set_filter(self, text: str) -> None:
        self._filter_edit.setText(text)

    # ── Folder selection ───────────────────────────────────────────────────

    def _select_folder(self) -> None:
        start = self._root_folder or os.path.expanduser("~")
        folder = QFileDialog.getExistingDirectory(
            self, "Select Folder", start,
            QFileDialog.Option.ShowDirsOnly,
        )
        if folder:
            self.set_folder(folder)

    # ── Tree building (background scans, see folder_scan) ─────────────────

    def _refresh_tree(self) -> None:
        """Rebuild the tree from the current root folder."""
        self._cancel_scans()
        self._generation += 1
        self._building = True
        try:
            self._tree.clear()
        finally:
            self._building = False
        self._folder_items.clear()
        self._root_listed = False
        if self._root_folder:
            self._scan(self._root_folder, None)
        self._update_count()

    def _cancel_scans(self) -> None:
        for job in list(self._jobs.values()):
            job.cancel()
        self._jobs.clear()

    def _parent_for(self, folder: str) -> QTreeWidgetItem | None:
        """The tree node a folder's children go under (root: invisible root)."""
        if folder not in self._folder_items:
            return None
        item = self._folder_items[folder]
        return self._tree.invisibleRootItem() if item is None else item

    def _scan(self, folder: str, item: QTreeWidgetItem | None) -> None:
        """List *folder* in the background; its children go under *item*."""
        if item is not None:
            placeholder = QTreeWidgetItem(item, ["Loading…"])
            placeholder.setData(0, _PLACEHOLDER_ROLE, True)
            placeholder.setFlags(Qt.ItemFlag.ItemIsEnabled)
            placeholder.setForeground(0, QBrush(QColor("#95a5a6")))
        self._folder_items[folder] = item
        job = FolderScanJob(folder, self._generation)
        job.files_listed.connect(self._on_files_listed)
        job.subdir_found.connect(self._on_subdir_found)
        job.finished_scan.connect(self._on_scan_finished)
        self._jobs[folder] = job
        start_job(job)

    def _remove_placeholder(self, parent: QTreeWidgetItem) -> None:
        for i in reversed(range(parent.childCount())):
            if parent.child(i).data(0, _PLACEHOLDER_ROLE):
                parent.takeChild(i)

    def _on_files_listed(self, generation: int, folder: str, files: list) -> None:
        if generation != self._generation:
            return
        parent = self._parent_for(folder)
        if parent is None:
            return
        self._remove_placeholder(parent)
        for name in self._sort_names(list(files)):
            full_path = os.path.join(folder, name)
            file_item = QTreeWidgetItem(parent, [name])
            file_item.setData(0, _PATH_ROLE, full_path)
            file_item.setToolTip(0, full_path)
        self._apply_filter()
        self._update_count()
        if folder == self._root_folder:
            self._root_listed = True
            if self._pending_drop is not None:
                pending, self._pending_drop = self._pending_drop, None
                self.open_dropped_paths(pending)

    def _on_subdir_found(self, generation: int, folder: str, name: str) -> None:
        """Add a folder node, keeping folder nodes first and alphabetical."""
        if generation != self._generation:
            return
        parent = self._parent_for(folder)
        if parent is None:
            return
        dir_item = QTreeWidgetItem([name])
        dir_item.setData(0, _PATH_ROLE, None)   # no file path
        font = QFont()
        font.setBold(True)
        font.setItalic(True)
        dir_item.setFont(0, font)
        dir_item.setForeground(0, QBrush(QColor("#2980b9")))
        # Show the expand triangle before the children are loaded.
        dir_item.setChildIndicatorPolicy(QTreeWidgetItem.ChildIndicatorPolicy.ShowIndicator)
        dir_item.setData(0, _FOLDER_ROLE, os.path.join(folder, name))
        dir_item.setData(0, _LOADED_ROLE, False)
        index = 0
        while index < parent.childCount():
            child = parent.child(index)
            if child.data(0, _FOLDER_ROLE) is None:          # files start here
                break
            if child.text(0).lower() > name.lower():
                break
            index += 1
        parent.insertChild(index, dir_item)
        self._apply_filter()
        self._update_count()

    def _on_scan_finished(self, generation: int, folder: str, error: str) -> None:
        if generation != self._generation:
            return
        self._jobs.pop(folder, None)
        parent = self._parent_for(folder)
        if parent is not None:
            self._remove_placeholder(parent)
        if error:
            self._count_label.setToolTip(f"Could not list {folder}: {error}")
        if folder == self._root_folder and not self._root_listed:
            self._root_listed = True
            self._pending_drop = None
        self._update_count()

    def _on_item_expanded(self, item: QTreeWidgetItem) -> None:
        """Populate a subfolder node, in the background, when it is expanded."""
        if self._building:
            return
        if item.data(0, _LOADED_ROLE):
            return
        folder = item.data(0, _FOLDER_ROLE)
        if not folder:
            return
        item.setData(0, _LOADED_ROLE, True)     # before scanning: no re-entry
        self._scan(folder, item)

    # ── Sort / filter ──────────────────────────────────────────────────────

    def _sort_names(self, names: list[str]) -> list[str]:
        return sort_names(names, self._sort_index)

    def _on_sort_changed(self, idx: int) -> None:
        # Re-order what is already listed instead of scanning again: on a
        # network drive a rescan of the whole tree costs seconds.
        self._sort_index = idx
        self._resort(self._tree.invisibleRootItem())
        self._apply_filter()

    def _resort(self, parent: QTreeWidgetItem) -> None:
        """Re-order *parent*'s file rows by the sort mode (folder nodes stay first)."""
        files = {}
        for i in reversed(range(parent.childCount())):
            child = parent.child(i)
            if child.data(0, _PATH_ROLE):
                files[child.text(0)] = parent.takeChild(i)
            elif child.data(0, _LOADED_ROLE):
                self._resort(child)
        for name in self._sort_names(list(files)):
            parent.addChild(files[name])

    def _on_filter_changed(self, text: str) -> None:
        self._filter_text = text.strip()
        self._apply_filter()
        self._update_count()

    def _apply_filter(self) -> None:
        """Show/hide file items based on the filter text."""
        # Compile once here rather than per filename inside the recursion.
        matcher = make_file_matcher(self._filter_text)
        root = self._tree.invisibleRootItem()
        self._filter_node(root, matcher)

    def _filter_node(self, parent: QTreeWidgetItem, flt: Callable[[str], bool]) -> bool:
        """Recursively filter items; return True if any child is visible."""
        any_visible = False
        for i in range(parent.childCount()):
            child = parent.child(i)
            path = child.data(0, _PATH_ROLE)
            if path is None:
                # Folder node (or the "Loading…" row)
                loaded = child.data(0, _LOADED_ROLE)
                if not loaded:
                    # Not expanded yet — assume it has content, keep visible
                    child.setHidden(False)
                    any_visible = True
                else:
                    child_visible = self._filter_node(child, flt)
                    child.setHidden(not child_visible)
                    any_visible |= child_visible
            else:
                # File item
                visible = flt(child.text(0))
                child.setHidden(not visible)
                if not visible and child.isSelected():
                    # A hidden file must not stay selected: plots, exports
                    # and trends would include a file the user cannot see.
                    child.setSelected(False)
                any_visible |= visible
        return any_visible

    def _update_count(self) -> None:
        visible = self._count_visible(self._tree.invisibleRootItem())
        busy = "  — scanning folders…" if self._jobs else ""
        self._count_label.setText(f"{visible} file(s){busy}")

    def _count_visible(self, parent: QTreeWidgetItem) -> int:
        count = 0
        for i in range(parent.childCount()):
            child = parent.child(i)
            if child.isHidden():
                continue
            if child.data(0, _PATH_ROLE):
                count += 1
            else:
                count += self._count_visible(child)
        return count

    # ── Selection ──────────────────────────────────────────────────────────

    def _on_selection_changed(self) -> None:
        paths = self.get_selected_paths()
        self.selection_changed.emit(paths)
