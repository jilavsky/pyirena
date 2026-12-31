"""
Shared "Slit smeared data" GUI row + wiring for pyIrena fitting panels.

Every fitting tool that can fit slit-smeared USAXS data shows the same compact
control: a "Slit smeared data" checkbox, an editable slit-length field, and a
status label.  The behaviour (SasView-style) is uniform:

* Slit-length (``dQl``) presence in the loaded NXcanSAS data drives smearing
  automatically; the checkbox reflects/toggles it.
* When a file carries BOTH a desmeared and a slit-smeared copy (Matilda),
  toggling the checkbox reloads the appropriate dataset from file.
* The slit length is file-derived but user-editable (rarely changed).

Panels mix in :class:`SlitSmearingMixin` and:

1. call ``self._build_slit_row(layout)`` while constructing controls;
2. call ``self._refresh_slit_ui_from_data(slit_length, is_slit_smeared,
   filepath)`` from ``set_data``;
3. read ``self.slit_active()`` / ``self.current_slit_length()`` when building
   the fit/model object;
4. optionally implement ``_reload_data_with_smearing(prefer)`` (to reload the
   smeared/desmeared sibling) and ``_replot_after_slit_change()`` (to redraw).

Qt names come from the pyirena.gui._qt shim (PySide6).
"""

from __future__ import annotations

from pathlib import Path

from pyirena.gui._qt import (
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QVBoxLayout,
    QWidget,
)


class SlitSmearingMixin:
    """Provides the shared "Slit smeared data" control row and its logic."""

    # ── construction ────────────────────────────────────────────────────────
    def _build_slit_row(self, layout) -> None:
        """Create the slit-smearing control row and add it to ``layout``."""
        self._slit_length = 0.0
        self._has_smr_sibling = False
        self._updating_slit_ui = False

        # Compact controls on one row; the (potentially long) status text goes
        # on its own word-wrapped line below so it never forces the control
        # panel wider than the fitting widgets need — narrow panels (Sizes /
        # Modeling) were being stretched by a single wide slit row.
        outer = QVBoxLayout()
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(1)

        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        self.slit_smear_check = QCheckBox("Slit smeared")
        self.slit_smear_check.setToolTip(
            "When checked, the model is slit smeared (Lake infinite-slit) before\n"
            "comparison with the data, so fitted parameters are ideal-space.\n"
            "For files with both desmeared and slit-smeared copies, this selects\n"
            "which dataset pyIrena uses.  Auto-enabled for slit-smeared data."
        )
        self.slit_smear_check.stateChanged.connect(self._on_slit_smear_changed)
        row.addWidget(self.slit_smear_check)
        row.addSpacing(6)
        row.addWidget(QLabel("SL (1/Å):"))
        self.slit_length_edit = QLineEdit("0.0")
        self.slit_length_edit.setFixedWidth(80)
        self.slit_length_edit.setToolTip(
            "Slit (half-)length dQl in 1/Å.  File-derived; edit to override.\n"
            "Rarely changed — the file value is the most trusted."
        )
        self.slit_length_edit.editingFinished.connect(self._on_slit_length_edited)
        row.addWidget(self.slit_length_edit)
        row.addStretch()
        outer.addLayout(row)

        self.slit_status_label = QLabel("")
        self.slit_status_label.setStyleSheet("color:#666;font-style:italic;font-size:10px;")
        self.slit_status_label.setWordWrap(True)
        outer.addWidget(self.slit_status_label)

        self.slit_row_widget = QWidget()
        self.slit_row_widget.setLayout(outer)
        # Don't let this row dictate the panel's minimum width.
        self.slit_row_widget.setMaximumWidth(16777215)
        self.slit_status_label.setMinimumWidth(0)
        self.slit_row_widget.setVisible(False)   # shown once data is loaded
        layout.addWidget(self.slit_row_widget)

    # ── public accessors panels read when building their fit object ──────────
    def slit_active(self) -> bool:
        """True when smearing should be applied to the model."""
        if not hasattr(self, "slit_smear_check"):
            return False
        return bool(self.slit_smear_check.isChecked()) and self.current_slit_length() > 0

    def current_slit_length(self) -> float:
        """The slit length to use (0.0 => pinhole), read from the edit field."""
        try:
            return float(self.slit_length_edit.text())
        except (ValueError, TypeError, AttributeError):
            return float(getattr(self, "_slit_length", 0.0) or 0.0)

    def slit_state_keys(self) -> dict:
        """The canonical slit keys for a saved / exported setup.

        ``load_slit_smeared`` records that the file's slit-smeared copy is
        the one loaded (the checkbox selects it when the file carries both).
        Without it a replay (``pyirena.batch``, ``analyze``) loaded the
        desmeared copy and smeared the model against it (issue #38).
        """
        checked = bool(self.slit_smear_check.isChecked()) \
            if hasattr(self, "slit_smear_check") else False
        return {
            "use_slit_smearing": checked,
            "slit_length": float(self.current_slit_length() or 0.0),
            "load_slit_smeared": bool(checked and getattr(self, "_has_smr_sibling", False)),
        }

    # ── a slit setting the user entered for data that carry none ────────────
    def _remember_manual_slit(self) -> None:
        """Record the checkbox + length as the user's own setting (review #31).

        A file without slit metadata (text files, most pinhole-looking
        HDF5) keeps this setting when it loads, instead of resetting the
        panel to pinhole — a Series run over such files used to fit every
        file after the first without smearing.
        """
        if not hasattr(self, "slit_smear_check"):
            return
        length = float(self.current_slit_length() or 0.0)
        if self.slit_smear_check.isChecked() and length > 0:
            self._manual_slit = length
        else:
            self._manual_slit = None

    def _apply_slit_state(self, state) -> None:
        """Restore ``use_slit_smearing`` / ``slit_length`` from a saved setup.

        Shared by every panel's Load Setup / state restore, so the slit keys
        each panel saves are also read back (Sizes, Simple Fits and Modeling
        did not). A restored smeared setting counts as the user's own, so
        files without slit metadata keep it.
        """
        if not hasattr(self, "slit_smear_check") or not state:
            return
        if "use_slit_smearing" not in state and "slit_length" not in state:
            return
        self._updating_slit_ui = True
        try:
            self._slit_length = float(state.get("slit_length", 0.0) or 0.0)
            self.slit_length_edit.setText(f"{self._slit_length:.5g}")
            checked = bool(state.get("use_slit_smearing", False))
            self.slit_smear_check.setChecked(checked)
            self.slit_length_edit.setEnabled(checked)
        finally:
            self._updating_slit_ui = False
        self._remember_manual_slit()
        self._sync_smearing_hook()

    # ── sync from freshly-loaded data ───────────────────────────────────────
    def _refresh_slit_ui_from_data(self, slit_length, is_slit_smeared, filepath) -> None:
        """Sync the controls to freshly loaded data (call from ``set_data``).

        Data with slit metadata set the controls. Data without any keep a
        slit setting the user entered (see :meth:`_remember_manual_slit`),
        and the status label says so.

        A model-data template (:mod:`pyirena.io.model_data`) states its
        geometry: pinhole when it has no ``dQl``, slit smeared with its own
        slit length when it has one. A typed-in slit length is never applied
        to it (it stays remembered for the next measured file).
        """
        if not hasattr(self, "slit_row_widget"):
            return
        self._slit_length = float(slit_length or 0.0)
        self._has_smr_sibling = False
        is_model_data = False
        if filepath:
            try:
                from pyirena.io.hdf5 import file_has_smr_entry
                p = Path(filepath)
                self._has_smr_sibling = file_has_smr_entry(str(p.parent), p.name)
            except Exception:
                self._has_smr_sibling = False
            from pyirena.io.model_data import is_model_data_file
            is_model_data = is_model_data_file(filepath)

        manual = getattr(self, "_manual_slit", None)
        file_has_slit_info = bool(is_slit_smeared) or self._slit_length > 0 \
            or self._has_smr_sibling or is_model_data
        keep_manual = manual is not None and not file_has_slit_info

        self._updating_slit_ui = True
        try:
            self.slit_row_widget.setVisible(True)
            if keep_manual:
                self._slit_length = float(manual)
                self.slit_smear_check.setChecked(True)
                self.slit_length_edit.setEnabled(True)
                self.slit_length_edit.setText(f"{self._slit_length:.5g}")
                self.slit_status_label.setText("no slit info in file — your slit length kept")
                self.slit_status_label.setToolTip(
                    "This file carries no slit-smearing information, so the slit "
                    "length you entered is kept. Untick the box for pinhole data.")
            else:
                self.slit_smear_check.setChecked(bool(is_slit_smeared))
                # Editable only while smearing is on, as after a checkbox
                # click: an edit with the box unticked would forget the
                # remembered slit (_remember_manual_slit).
                self.slit_length_edit.setEnabled(bool(is_slit_smeared))
                self.slit_length_edit.setText(f"{self._slit_length:.5g}")
            if keep_manual:
                pass
            elif is_model_data:
                self.slit_status_label.setText(
                    "model data, slit smeared" if is_slit_smeared else "model data, pinhole")
                self.slit_status_label.setToolTip(
                    "Model-data file: its geometry is set when the file is created "
                    "(Create Model Data…), so a slit length entered earlier is not used.")
            elif self._has_smr_sibling:
                self.slit_status_label.setText("desmeared + smeared in file")
                self.slit_status_label.setToolTip(
                    "File has both a desmeared and a slit-smeared copy; the "
                    "checkbox selects which pyIrena loads.")
            elif is_slit_smeared:
                self.slit_status_label.setText("slit-smeared data")
                self.slit_status_label.setToolTip("")
            else:
                self.slit_status_label.setText("pinhole data")
                self.slit_status_label.setToolTip("")
        finally:
            self._updating_slit_ui = False
        self._sync_smearing_hook()

    # ── handlers ────────────────────────────────────────────────────────────
    def _on_slit_smear_changed(self, _state) -> None:
        if getattr(self, "_updating_slit_ui", False):
            return
        checked = self.slit_smear_check.isChecked()
        # File carries both copies -> the checkbox selects which to load.
        if self._has_smr_sibling and getattr(self, "_reload_data_with_smearing", None):
            try:
                self._reload_data_with_smearing(checked)
            except Exception:
                # Reload failed — revert the checkbox so the UI matches the
                # still-loaded (unchanged) dataset rather than lying about it.
                self._updating_slit_ui = True
                try:
                    self.slit_smear_check.setChecked(not checked)
                finally:
                    self._updating_slit_ui = False
            return
        self.slit_length_edit.setEnabled(checked)
        self._remember_manual_slit()
        self._sync_smearing_hook()
        self._replot_after_slit_change()

    def _on_slit_length_edited(self) -> None:
        if getattr(self, "_updating_slit_ui", False):
            return
        try:
            self._slit_length = float(self.slit_length_edit.text())
        except (ValueError, TypeError):
            pass
        self._remember_manual_slit()
        self._sync_smearing_hook()
        if self.slit_active():
            self._replot_after_slit_change()

    # ── optional model-sync hook ─────────────────────────────────────────────
    def _sync_smearing_hook(self) -> None:
        """Call the panel's ``_sync_smearing_to_model()`` if it defines one.

        Panels (e.g. Unified Fit) that hold a persistent model object push the
        current slit state onto it here.  Panels that read ``slit_active()`` /
        ``current_slit_length()`` at fit time (Sizes/Simple/Modeling) don't
        define this and the hook is a no-op.
        """
        fn = getattr(self, "_sync_smearing_to_model", None)
        if callable(fn):
            try:
                fn()
            except Exception:
                pass

    # ── default hooks (panels may override) ─────────────────────────────────
    def _replot_after_slit_change(self) -> None:
        """Redraw after a slit-setting change.  Best-effort default."""
        for name in ("graph_data", "update_plot", "_replot", "replot", "graph"):
            fn = getattr(self, name, None)
            if callable(fn):
                try:
                    fn()
                except Exception:
                    pass
                return

    # panels that support the desmeared/smeared toggle implement:
    #   def _reload_data_with_smearing(self, prefer_slit_smeared: bool) -> None
