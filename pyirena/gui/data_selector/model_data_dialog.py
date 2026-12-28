"""
pyirena.gui.data_selector.model_data_dialog — "Create Model Data…" dialog.

Asks for a Q grid (Qmin, Qmax, points, log/linear), pinhole or slit-smeared
geometry and file names, then the Data Selector writes the templates with
:func:`pyirena.io.model_data.create_model_data_files`. The dialog only
collects and checks settings; it writes nothing itself.
"""

from __future__ import annotations

from pathlib import Path

from pyirena.core.model_data import (
    DEFAULT_SLIT_LENGTH,
    GEOMETRIES,
    SPACINGS,
    ModelDataSpec,
)
from pyirena.gui._qt import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    Qt,
    QVBoxLayout,
    QWidget,
)
from pyirena.gui.theme import status_css
from pyirena.io.model_data import (
    MAX_MODEL_DATA_FILES,
    is_model_data_file,
    plan_model_data_files,
)

#: Dialog settings remembered in StateManager under data_selector/model_data.
DEFAULT_MODEL_DATA_STATE: dict = {
    **ModelDataSpec().to_dict(),
    "slit_length": DEFAULT_SLIT_LENGTH,
    "geometry": "pinhole",
    "name": "model_data",
    "n_files": 1,
}

_GEOMETRY_LABELS = {
    "pinhole": "Pinhole (SAXS/WAXS)",
    "slit": "Slit smeared (USAXS)",
    "both": "Both — one pinhole and one slit-smeared file",
}
_SPACING_LABELS = {"log": "Logarithmic", "linear": "Linear"}

_INTRO = (
    "Creates NXcanSAS files with a Q grid and intensity = 1 cm⁻¹ — no "
    "measurement. Open one in any tool, set your model parameters and "
    "calculate the model: you see how the system scatters on absolute "
    "scale, e.g. to plan an experiment. Save the model into the file as "
    "usual. Do not fit these files."
)


class ModelDataDialog(QDialog):
    """Settings prompt for model-data templates.

    After ``exec()`` returns Accepted, :meth:`request` gives the keyword
    arguments for :func:`pyirena.io.model_data.create_model_data_files` and
    :attr:`overwrite` says whether existing templates of those names may be
    replaced (the user agreed). :meth:`state` returns the settings to
    remember.
    """

    def __init__(self, folder: str | None, state: dict | None = None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Create Model Data")
        self.setMinimumWidth(520)
        self.overwrite = False
        st = {**DEFAULT_MODEL_DATA_STATE, **(state or {})}
        spec = ModelDataSpec.from_dict(st)

        layout = QVBoxLayout(self)
        intro = QLabel(_INTRO)
        intro.setWordWrap(True)
        layout.addWidget(intro)

        # ── Files ─────────────────────────────────────────────────────────
        grp_files = QGroupBox("Files")
        ff = QFormLayout(grp_files)
        self._folder_edit = QLineEdit(folder or "")
        self._folder_edit.setToolTip("Folder for the new files; created if missing.")
        browse = QPushButton("Browse…")
        browse.clicked.connect(self._browse_folder)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self._folder_edit, stretch=1)
        row.addWidget(browse)
        w = QWidget()
        w.setLayout(row)
        ff.addRow("Folder:", w)

        self._name_edit = QLineEdit(str(st.get("name") or "model_data"))
        self._name_edit.setToolTip(
            "File name without extension, e.g. model_Au50nm.\n"
            "Several files are numbered: model_Au50nm_01.h5, _02, …")
        ff.addRow("File name:", self._name_edit)

        self._n_files_spin = QSpinBox()
        self._n_files_spin.setRange(1, MAX_MODEL_DATA_FILES)
        self._n_files_spin.setValue(_int(st.get("n_files"), 1))
        self._n_files_spin.setToolTip(
            "One file per system you want to model — each tool stores one\n"
            "result per file, so model different systems in different files.")
        ff.addRow("Number of files:", self._n_files_spin)
        layout.addWidget(grp_files)

        # ── Q grid ────────────────────────────────────────────────────────
        grp_q = QGroupBox("Q grid")
        qf = QFormLayout(grp_q)
        self._qmin_edit = QLineEdit(f"{spec.q_min:g}")
        self._qmin_edit.setToolTip("Lowest Q in 1/Å, e.g. 1e-4 for USAXS.")
        qf.addRow("Qmin [1/Å]:", self._qmin_edit)
        self._qmax_edit = QLineEdit(f"{spec.q_max:g}")
        self._qmax_edit.setToolTip("Highest Q in 1/Å.")
        qf.addRow("Qmax [1/Å]:", self._qmax_edit)
        self._npts_spin = QSpinBox()
        self._npts_spin.setRange(2, 100_000)
        self._npts_spin.setValue(spec.n_points)
        qf.addRow("Number of points:", self._npts_spin)
        self._spacing_combo = QComboBox()
        for key in SPACINGS:
            self._spacing_combo.addItem(_SPACING_LABELS[key], key)
        self._spacing_combo.setCurrentIndex(max(0, SPACINGS.index(spec.spacing)))
        self._spacing_combo.setToolTip(
            "Logarithmic spacing (equal steps in log Q) is the usual choice for\n"
            "small-angle scattering.")
        qf.addRow("Spacing:", self._spacing_combo)
        layout.addWidget(grp_q)

        # ── Geometry ──────────────────────────────────────────────────────
        grp_g = QGroupBox("Geometry")
        gf = QFormLayout(grp_g)
        self._geometry_combo = QComboBox()
        for key in GEOMETRIES:
            self._geometry_combo.addItem(_GEOMETRY_LABELS[key], key)
        geometry = st.get("geometry") if st.get("geometry") in GEOMETRIES else "pinhole"
        self._geometry_combo.setCurrentIndex(GEOMETRIES.index(geometry))
        self._geometry_combo.setToolTip(
            "Slit-smeared files carry the slit length (dQl); every tool then\n"
            "slit-smears its model, as for measured USAXS data.")
        gf.addRow("Data type:", self._geometry_combo)

        self._slit_edit = QLineEdit(f"{spec.slit_length:g}")
        self._slit_edit.setToolTip(
            "Slit (half-)length in 1/Å, the dQl of slit-smeared data.\n"
            f"Default {DEFAULT_SLIT_LENGTH:g} is a common APS USAXS value; the real\n"
            "one depends on the instrument geometry and energy — copy it from\n"
            "a measured file of the same setup with 'From file…'.")
        self._slit_from_file = QPushButton("From file…")
        self._slit_from_file.setToolTip(
            "Copy the slit length from a measured slit-smeared NXcanSAS file.")
        self._slit_from_file.clicked.connect(self._slit_length_from_file)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self._slit_edit, stretch=1)
        row.addWidget(self._slit_from_file)
        self._slit_row = QWidget()
        self._slit_row.setLayout(row)
        gf.addRow("Slit length [1/Å]:", self._slit_row)
        layout.addWidget(grp_g)

        # ── What will be written ──────────────────────────────────────────
        self._preview = QLabel()
        self._preview.setWordWrap(True)
        self._preview.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self._preview)

        btn_box = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        self._ok_button = btn_box.button(QDialogButtonBox.StandardButton.Ok)
        self._ok_button.setText("Create")
        btn_box.accepted.connect(self.accept)
        btn_box.rejected.connect(self.reject)
        layout.addWidget(btn_box)

        for edit in (self._folder_edit, self._name_edit, self._qmin_edit,
                     self._qmax_edit, self._slit_edit):
            edit.textChanged.connect(self._update_preview)
        for spin in (self._n_files_spin, self._npts_spin):
            spin.valueChanged.connect(self._update_preview)
        for combo in (self._spacing_combo, self._geometry_combo):
            combo.currentIndexChanged.connect(self._update_preview)
        self._update_preview()

    # ── settings ──────────────────────────────────────────────────────────

    def _geometry(self) -> str:
        return self._geometry_combo.currentData()

    def _spec(self) -> ModelDataSpec:
        """Spec from the fields; raises ValueError naming the bad field."""
        return ModelDataSpec(
            q_min=_float(self._qmin_edit.text(), "Qmin"),
            q_max=_float(self._qmax_edit.text(), "Qmax"),
            n_points=self._npts_spin.value(),
            spacing=self._spacing_combo.currentData(),
            slit_length=(_float(self._slit_edit.text(), "Slit length")
                         if self._geometry() != "pinhole"
                         else _float_or(self._slit_edit.text(), 0.0)),
        )

    def state(self) -> dict:
        """Settings to remember; unreadable numbers keep their defaults."""
        spec = ModelDataSpec.from_dict({
            "q_min": _float_or(self._qmin_edit.text(), None),
            "q_max": _float_or(self._qmax_edit.text(), None),
            "n_points": self._npts_spin.value(),
            "spacing": self._spacing_combo.currentData(),
            "slit_length": _float_or(self._slit_edit.text(), None),
        })
        return {
            **spec.to_dict(),
            "geometry": self._geometry(),
            "name": self._name_edit.text().strip() or "model_data",
            "n_files": self._n_files_spin.value(),
        }

    def request(self) -> dict:
        """Keyword arguments for ``create_model_data_files``; raises ValueError."""
        folder = self._folder_edit.text().strip()
        if not folder:
            raise ValueError("Choose a folder for the new files.")
        return {
            "folder": folder,
            "base_name": self._name_edit.text(),
            "spec": self._spec(),
            "geometry": self._geometry(),
            "n_files": self._n_files_spin.value(),
        }

    def _make_plan(self) -> list:
        return plan_model_data_files(**self.request())

    # ── feedback ──────────────────────────────────────────────────────────

    def _update_preview(self, *_):
        self._slit_row.setEnabled(self._geometry() != "pinhole")
        try:
            plan = self._make_plan()
        except ValueError as exc:
            self._show(str(exc), "error")
            self._ok_button.setEnabled(False)
            return
        self._ok_button.setEnabled(True)
        names = [p.name for p, _ in plan]
        shown = ", ".join(names[:4]) + (f", … ({len(names)} files)" if len(names) > 4 else "")
        existing = [p for p, _ in plan if p.exists()]
        described = dict.fromkeys(s.describe() for _, s in plan)   # ordered, unique
        text = f"Will create: {shown}\n" + "\n".join(described)
        if existing:
            text += f"\n{len(existing)} of these already exist."
            self._show(text, "warning")
        else:
            self._show(text, "info")

    def _show(self, text: str, kind: str):
        self._preview.setText(text)
        self._preview.setStyleSheet(status_css(kind))

    # ── actions ───────────────────────────────────────────────────────────

    def _browse_folder(self):
        start = self._folder_edit.text() or str(Path.home())
        folder = QFileDialog.getExistingDirectory(
            self, "Folder for model data", start, QFileDialog.Option.ShowDirsOnly)
        if folder:
            self._folder_edit.setText(folder)

    def _slit_length_from_file(self):
        from pyirena.io.hdf5 import readGenericNXcanSAS

        start = self._folder_edit.text() or str(Path.home())
        path, _ = QFileDialog.getOpenFileName(
            self, "Slit-smeared data file", start,
            "NXcanSAS HDF5 (*.h5 *.hdf5 *.hdf *.nxs);;All Files (*)")
        if not path:
            return
        p = Path(path)
        try:
            data = readGenericNXcanSAS(str(p.parent), p.name, prefer_slit_smeared=True)
            slit_length = float((data or {}).get("slit_length") or 0.0)
        except Exception as exc:
            QMessageBox.warning(self, "Slit length", f"Could not read {p.name}:\n\n{exc}")
            return
        if not slit_length > 0:
            QMessageBox.information(
                self, "Slit length", f"{p.name} is not slit smeared (it has no dQl).")
            return
        self._slit_edit.setText(f"{slit_length:.6g}")
        if self._geometry() == "pinhole":
            self._geometry_combo.setCurrentIndex(GEOMETRIES.index("slit"))

    def accept(self):
        try:
            plan = self._make_plan()
        except ValueError as exc:
            self._show(str(exc), "error")
            return
        existing = [p for p, _ in plan if p.exists()]
        foreign = [p for p in existing if not is_model_data_file(p)]
        if foreign:
            self._show(
                f"{foreign[0].name} already exists and is not a model-data file; "
                "it is never overwritten. Choose another file name.", "error")
            return
        if existing:
            answer = QMessageBox.question(
                self, "Replace model data?",
                f"{len(existing)} model-data file(s) with these names already exist "
                f"(e.g. {existing[0].name}).\nReplace them? Results stored in them "
                "are lost.",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.overwrite = bool(existing)
        super().accept()


def _float(text: str, what: str) -> float:
    try:
        return float(str(text).strip())
    except ValueError:
        raise ValueError(f"{what} is not a number ('{text}').") from None


def _float_or(text: str, default):
    try:
        return float(str(text).strip())
    except ValueError:
        return default


def _int(value, default: int) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


__all__ = ["DEFAULT_MODEL_DATA_STATE", "ModelDataDialog"]
