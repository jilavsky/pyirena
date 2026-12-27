"""
contrast_panel.py — Scattering Contrast Calculator GUI.

Computes X-ray and neutron scattering length densities (SLDs) and contrast for
two user-defined compounds using:
  * periodictable  — neutron b_c, molecular weights, element data
  * xraydb         — Chantler anomalous scattering factors (f1) and absorption

Entry points
------------
* ``ContrastPanel`` — QWidget launched from Data Selector (Support Tools group).
* ``main()``        — ``pyirena-contrast`` CLI command.
"""
from __future__ import annotations

import logging

log = logging.getLogger(__name__)


import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.scattering_contrast import (
    VACUUM,
    CompoundProperties,
    ContrastResult,
    compute_anomalous_scan,
    compute_compound,
    compute_contrast_anomalous,
    compute_sample_dose,
    get_isotopes_for_element,
    parse_formula,
)
from pyirena.gui._qt import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QColor,
    QComboBox,
    QDesktopServices,
    QDialog,
    QDoubleSpinBox,
    QDoubleValidator,
    QFileDialog,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSpinBox,
    Qt,
    QTableWidget,
    QTableWidgetItem,
    QUrl,
    QVBoxLayout,
    QWidget,
)
from pyirena.gui.plot_export import (
    attach_plot_export,
    export_folder,
    remember_export_folder,
)
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.table_utils import attach_table_copy
from pyirena.gui.theme import apply_theme, set_button_role
from pyirena.gui.window_state import install_window_state
from pyirena.io.contrast_io import (
    default_library_path,
    delete_compound_from_library,
    export_results_csv,
    export_scan_csv,
    list_compounds_in_library,
    load_compound_from_library,
    save_compound_to_library,
    save_scan_to_hdf5,
)

# Composition modes: (display label, internal key)
_MODES: List[tuple] = [
    ("Atomic formula  (e.g. H2O, Fe3O4)", "atomic_ratio"),
    ("Wt-fractions of elements  (e.g. Au0.35Ag0.65)", "weight_fraction_elements"),
    ("Wt-fractions of compounds  (e.g. Y2O3:0.10 ZrO2:0.90)", "weight_fraction_compounds"),
]
_MODE_KEYS: List[str] = [m[1] for m in _MODES]

# GroupBox title colours
_C_COMP1  = "#1a5276"   # dark blue
_C_COMP2  = "#7b241c"   # dark red
_C_PARAMS = "#1e8449"   # dark green
_C_SCAN   = "#6c3483"   # dark purple
_C_DOSE   = "#9a5b00"   # dark amber

# Radiation-dose defaults (PLAN radiation-dose §5: the output then reads as
# "dose per 10¹² ph/mm² per second", which is always meaningful).
_DOSE_DEFAULTS: Dict[str, Any] = {
    "flux_ph_s": 1e12,
    "flux_is_per_mm2": False,
    "beam_width_mm": 1.0,
    "beam_height_mm": 1.0,
    "exposure_s": 1.0,
    "dose_limit_Gy": 1000.0,
    "use_measured_transmission": False,
    "measured_transmission": 0.5,
    "fluorescence_escape": True,
}

# Results table row definitions  (row_type, label, units, comp1_key, comp2_key)
_T_ROWS: List[tuple] = [
    ("hdr", "── Molecular Properties ──", "", None, None),
    ("cpd", "Molecular weight", "g/mol", "mol_weight", "mol_weight"),
    ("cpd", "Weight / formula unit", "g", "weight_1mol", "weight_1mol"),
    ("cpd", "Formula units / cm³", "cm⁻³", "n_mol_per_cm3", "n_mol_per_cm3"),
    ("cpd", "Electrons / formula unit", "", "n_electrons_per_mol", "n_electrons_per_mol"),
    ("cpd", "Electrons / cm³", "cm⁻³", "n_electrons_per_cm3", "n_electrons_per_cm3"),
    ("cpd", "Volume / formula unit", "cm³", "volume_1mol", "volume_1mol"),
    ("hdr", "── X-ray (free electron) ──", "", None, None),
    ("cpd", "X-ray SLD", "10¹⁰ cm⁻²", "xray_sld", "xray_sld"),
    ("cpd", "X-ray SLD / gram", "10¹⁰ cm/g", "xray_sld_per_gram", "xray_sld_per_gram"),
    ("hdr", "── Neutron ──", "", None, None),
    ("cpd", "Total neutron b", "cm", "neutron_total_b", "neutron_total_b"),
    ("cpd", "Neutron SLD", "10¹⁰ cm⁻²", "neutron_sld", "neutron_sld"),
    ("cpd", "Neutron SLD / gram", "10¹⁰ cm/g", "neutron_sld_per_gram", "neutron_sld_per_gram"),
    ("hdr", "── Contrast ──", "", None, None),
    ("ctr", "X-ray contrast (Δρ)²", "10²⁰ cm⁻⁴", "xray_contrast", None),
    ("ctr", "Neutron contrast (Δρ)²", "10²⁰ cm⁻⁴", "neutron_contrast", None),
    ("ctr", "X-ray / Neutron contrast ratio", "", "ratio_xn", None),
    ("hdr", "── Anomalous X-ray (Chantler tables) ──", "", None, None),
    ("ano", "X-ray SLD (anomalous)", "10¹⁰ cm⁻²", "xray_sld_anom_1", "xray_sld_anom_2"),
    ("ano", "Linear absorption μ", "cm⁻¹", "mu_1", "mu_2"),
    ("ano", "Transmission (compound)", "", "transmission_1", "transmission_2"),
    ("ano", "Sample transmission", "", "transmission_sample", None),
    ("ano", "X-ray contrast (anomalous) (Δρ)²", "10²⁰ cm⁻⁴", "xray_contrast_anom", None),
    # Radiation dose: "dose" rows read the DoseResult dict (sample value in the
    # Compound 1 column, a note in the Compound 2 column).
    ("hdr", "── Radiation dose ──", "", None, None),
    ("ano", "Energy absorption μ_en", "cm⁻¹", "mu_en_1", "mu_en_2"),
    ("dose", "Transmission used", "", "transmission", None),
    ("dose", "Attenuated fraction (1 − T)", "", "attenuated_fraction", None),
    ("dose", "Absorbed share μ_en/μ_tot", "", "mu_en_over_mu_tot", None),
    ("dose", "Absorbed fraction", "", "absorbed_fraction", None),
    ("dose", "Fluorescence escape share", "", "fluorescence_escape_share", None),
    ("dose", "Irradiated mass", "mg", "irradiated_mass_mg", None),
    ("dose", "Dose rate", "Gy/s", "dose_rate_Gy_s", None),
    ("dose", "Dose for exposure", "Gy", "dose_Gy", None),
    ("dose", "Eq. 10 upper bound", "Gy", "dose_upper_Gy", None),
    ("dose", "Energy per volume", "J/cm³", "energy_density_J_cm3", None),
    ("dose", "Time to dose limit", "s", "time_to_limit_s", None),
    ("dose", "Entrance / mean dose", "", "entrance_to_mean_dose_ratio", None),
]

#: The headline row, shown in bold.
_DOSE_HEADLINE_KEY = "dose_Gy"


# ─── Module helpers ────────────────────────────────────────────────────────────

def _fmt(val: Any, sig: int = 4) -> str:
    if val is None:
        return "—"
    try:
        v = float(val)
        if not np.isfinite(v):
            return str(v)
        if v == 0:
            return "0"
        from pyirena.gui.fmt_utils import eng_fmt
        return eng_fmt(v, sig=sig)
    except Exception:
        return str(val)


def _dose_status(dsd_or_result) -> str:
    """One status-line fragment for a DoseResult (or its dict)."""
    if dsd_or_result is None:
        return "Dose: —"
    d = dsd_or_result if isinstance(dsd_or_result, dict) else dsd_or_result.to_dict()
    if not d.get("computed"):
        return f"Dose not computed: {d.get('reason', '')}"
    warn = "  ⚠" if d.get("warnings") else ""
    if d.get("dose_Gy") is not None:
        return (f"Dose: {_fmt(d['dose_Gy'])} Gy  (Eq. 10 bound "
                f"{_fmt(d.get('dose_upper_Gy'))} Gy){warn}")
    if d.get("dose_upper_Gy") is not None:
        return f"Dose ≤ {_fmt(d['dose_upper_Gy'])} Gy (upper bound){warn}"
    return f"Energy per volume: {_fmt(d.get('energy_density_J_cm3'))} J/cm³{warn}"


def _dose_notes(d: Dict[str, Any]) -> Dict[str, str]:
    """Notes for the second value column of the dose rows."""
    if not d:
        return {}
    if not d.get("computed"):
        return {_DOSE_HEADLINE_KEY: "not computed (see status line)"}
    notes = {
        "transmission": ("measured" if str(d.get("method", "")).startswith("measured")
                         else "calculated"),
        "energy_density_J_cm3": ("absorbed" if d.get("energy_density_is_absorbed")
                                 else "attenuated (upper bound)"),
    }
    if d.get("flux_is_per_mm2"):
        notes["irradiated_mass_mg"] = "per mm² of beam"
    if d.get("fluorescence_escape_share") is None and d.get("mu_en_over_mu_tot") is not None:
        notes["fluorescence_escape_share"] = "not corrected"
    if d.get("dose_Gy") is None and d.get("dose_upper_Gy") is not None:
        notes[_DOSE_HEADLINE_KEY] = "needs composition"
    elif d.get("dose_upper_Gy") is None:
        notes[_DOSE_HEADLINE_KEY] = "needs density: kGy = (J/cm³) / ρ"
    if d.get("time_to_limit_basis") == "upper_bound":
        notes["time_to_limit_s"] = "from the upper bound"
    if d.get("dose_limit_Gy") is not None:
        notes.setdefault("time_to_limit_s", f"to {_fmt(d['dose_limit_Gy'])} Gy")
    return notes


def _dose_tooltip(d: Dict[str, Any]) -> str:
    if not d:
        return ""
    if not d.get("computed"):
        return f"Dose not computed: {d.get('reason', '')}"
    lines = [f"Method: {d.get('method', '')}"]
    if d.get("warnings"):
        lines += ["", "Warnings:"] + [f"  ⚠ {w}" for w in d["warnings"]]
    lines += ["", "Assumptions:"] + [f"  • {a}" for a in d.get("assumptions", [])]
    return "\n".join(lines)


def _grp_style(color: str) -> str:
    """Return a QGroupBox stylesheet that colours the title and border."""
    return (
        f"QGroupBox{{font-weight:bold;border:2px solid {color};"
        f"border-radius:5px;margin-top:10px;padding-top:2px;}}"
        f"QGroupBox::title{{subcontrol-origin:margin;"
        f"subcontrol-position:top left;padding:0 6px;color:{color};font-weight:bold;}}"
    )


def _add_jpeg_action(plot_item, parent: QWidget, default_name: str = "graph") -> None:
    """Attach the shared export menu to one of the energy-scan plots.

    The energy-scan window gains clipboard copy, PNG/JPEG/SVG, curve CSV and
    Igor ITX like every other pyIrena plot — it previously had JPEG only.
    """
    attach_plot_export(plot_item, parent, default_name,
                       window=getattr(parent, "gl", None))


def _ro_item(text: str) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
    return item


def _hdr_item(text: str) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemFlag.ItemIsEnabled)
    f = item.font()
    f.setBold(True)
    item.setFont(f)
    item.setBackground(QColor("#dfe6e9"))
    return item


def _configure_white_plot(ax: pg.PlotItem) -> None:
    """Configure axis pens and labels for a white-background pyqtgraph plot."""
    dark = pg.mkPen("#2c3e50", width=1)
    dark_text = pg.mkPen("#2c3e50")
    for side in ("left", "bottom", "right", "top"):
        axis = ax.getAxis(side)
        axis.setPen(dark)
        axis.setTextPen(dark_text)


# ─── Density field ────────────────────────────────────────────────────────────

class _DensitySpinBox(QDoubleSpinBox):
    """Density in g/cm³ that keeps gas densities.

    A fixed 4 decimals rounded helium (0.000166 g/cm³) to 0.0002 and
    hydrogen to 0.0001, and anything below 0.00005 to zero, which the panel
    treats as vacuum (review 37). This box keeps 10 decimals and shows the
    shortest text that reads back as the same value, without trailing zeros
    and in plain (not exponent) notation, so the text always parses back.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setDecimals(10)

    def textFromValue(self, value: float) -> str:  # noqa: N802 (Qt API)
        if value == 0:
            return "0"
        return np.format_float_positional(float(value), trim="-")


# ─── Energy Scan Graph Window ─────────────────────────────────────────────────

class ContrastGraphWindow(QWidget):
    """Floating window with four energy-scan plots and a crosshair cursor."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent, Qt.WindowType.Window)
        self.setWindowTitle("Scattering Contrast — Energy Scan")
        self.resize(820, 900)
        self._proxies: list = []          # keep SignalProxy refs alive
        self._vlines: list = []
        self._hlines: list = []
        self._scan_data: Optional[Dict] = None
        self._build_ui()

        # ⌘W / Ctrl+W closes this window (GitHub issue #16).
        install_standard_shortcuts(self)

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)

        # Toolbar row
        tb = QHBoxLayout()
        self._log_y_cb = QCheckBox("Log Y axis (contrast plot)")
        self._log_y_cb.setChecked(False)
        self._log_y_cb.toggled.connect(self._toggle_log_y)
        tb.addWidget(self._log_y_cb)
        self._log_dose_cb = QCheckBox("Log Y axis (dose plot)")
        self._log_dose_cb.setChecked(True)
        self._log_dose_cb.toggled.connect(self._toggle_log_dose)
        tb.addWidget(self._log_dose_cb)
        tb.addStretch()
        lay.addLayout(tb)

        self.gl = pg.GraphicsLayoutWidget()
        self.gl.setBackground("w")        # white background
        lay.addWidget(self.gl)

        # ── Plot 1: X-ray contrast (Δρ)² ──
        self._ax_ctr = self.gl.addPlot(row=0, col=0)
        self._ax_ctr.setLabel("left", "(Δρ)² X-ray", units="10²⁰ cm⁻⁴")
        self._ax_ctr.setLabel("bottom", "X-ray energy", units="keV")
        self._ax_ctr.showGrid(x=True, y=True, alpha=0.25)
        _configure_white_plot(self._ax_ctr)
        _add_jpeg_action(self._ax_ctr, self, "xray_contrast_vs_energy")

        # ── Plot 2: Linear absorption ──
        self._ax_mu = self.gl.addPlot(row=1, col=0)
        self._ax_mu.setLabel("left", "Linear absorption μ", units="cm⁻¹")
        self._ax_mu.setLabel("bottom", "X-ray energy", units="keV")
        self._ax_mu.showGrid(x=True, y=True, alpha=0.25)
        _configure_white_plot(self._ax_mu)
        _add_jpeg_action(self._ax_mu, self, "absorption_vs_energy")

        # ── Plot 3: Transmission ──
        self._ax_tr = self.gl.addPlot(row=2, col=0)
        self._ax_tr.setLabel("left", "Transmission")
        self._ax_tr.setLabel("bottom", "X-ray energy", units="keV")
        self._ax_tr.showGrid(x=True, y=True, alpha=0.25)
        self._ax_tr.setYRange(0, 1.05, padding=0)
        _configure_white_plot(self._ax_tr)
        _add_jpeg_action(self._ax_tr, self, "transmission_vs_energy")

        # ── Plot 4: Radiation dose per fluence ──
        self._ax_dose = self.gl.addPlot(row=3, col=0)
        self._ax_dose.setLabel("left", "Dose per 10¹² ph/mm²", units="Gy")
        self._ax_dose.setLabel("bottom", "X-ray energy", units="keV")
        self._ax_dose.showGrid(x=True, y=True, alpha=0.25)
        self._ax_dose.setLogMode(y=True)
        _configure_white_plot(self._ax_dose)
        _add_jpeg_action(self._ax_dose, self, "dose_vs_energy")

        # Link x-axes
        self._ax_mu.setXLink(self._ax_ctr)
        self._ax_tr.setXLink(self._ax_ctr)
        self._ax_dose.setXLink(self._ax_ctr)

        # Crosshair cursor lines (one pair per plot)
        dash = pg.mkPen("#888888", width=1, style=Qt.PenStyle.DashLine)
        self._axes_list = [self._ax_ctr, self._ax_mu, self._ax_tr, self._ax_dose]
        for ax in self._axes_list:
            vl = pg.InfiniteLine(angle=90, movable=False, pen=dash)
            hl = pg.InfiniteLine(angle=0, movable=False, pen=dash)
            hl.setVisible(False)
            ax.addItem(vl, ignoreBounds=True)
            ax.addItem(hl, ignoreBounds=True)
            self._vlines.append(vl)
            self._hlines.append(hl)

        # Set up mouse-move proxies for each plot
        for i, ax in enumerate(self._axes_list):
            proxy = pg.SignalProxy(
                ax.scene().sigMouseMoved,
                rateLimit=60,
                slot=lambda ev, _ax=ax, _i=i: self._mouse_moved(ev, _ax, _i),
            )
            self._proxies.append(proxy)

        # Status / cursor readout row
        bot = QHBoxLayout()
        self._scan_lbl = QLabel("No scan data.")
        self._scan_lbl.setStyleSheet("color:#7f8c8d; font-size:11px;")
        bot.addWidget(self._scan_lbl, stretch=1)
        self._cursor_lbl = QLabel("")
        self._cursor_lbl.setStyleSheet(
            "color:#2c3e50; font-size:11px; font-weight:bold; padding:0 4px;"
        )
        bot.addWidget(self._cursor_lbl)
        lay.addLayout(bot)

    # ------------------------------------------------------------------
    def _mouse_moved(self, event: tuple, ax: pg.PlotItem, plot_idx: int) -> None:
        pos = event[0]
        if not ax.sceneBoundingRect().contains(pos):
            return
        mp = ax.getViewBox().mapSceneToView(pos)
        x, y = mp.x(), mp.y()

        # Move all vertical lines to the same energy
        for vl in self._vlines:
            vl.setPos(x)

        # Show horizontal line only in the active plot
        for i, hl in enumerate(self._hlines):
            hl.setVisible(i == plot_idx)
            if i == plot_idx:
                hl.setPos(y)

        # Update readout label (the dose plot is in log mode: undo it)
        if plot_idx == 3 and self._log_dose_cb.isChecked():
            y = 10.0 ** y
        unit_map = {0: "10²⁰ cm⁻⁴", 1: "cm⁻¹", 2: "", 3: "Gy per 10¹² ph/mm²"}
        lbl_map  = {0: "(Δρ)²", 1: "μ", 2: "T", 3: "Dose"}
        units = unit_map.get(plot_idx, "")
        lbl   = lbl_map.get(plot_idx, "Y")
        u_str = f" {units}" if units else ""
        self._cursor_lbl.setText(f"E: {x:.4f} keV  │  {lbl}: {y:.4g}{u_str}")

    # ------------------------------------------------------------------
    def _toggle_log_y(self, checked: bool) -> None:
        self._ax_ctr.setLogMode(y=checked)
        self._ax_ctr.autoRange()

    def _toggle_log_dose(self, checked: bool) -> None:
        self._ax_dose.setLogMode(y=checked)
        self._ax_dose.autoRange()

    # ------------------------------------------------------------------
    def update_scan(
        self,
        scan_data: Dict[str, np.ndarray],
        comp1_name: str,
        comp2_name: str,
    ) -> None:
        self._scan_data = scan_data
        E = scan_data.get("energy")
        if E is None or len(E) == 0:
            return

        self._ax_ctr.clear()
        self._ax_mu.clear()
        self._ax_tr.clear()
        self._ax_dose.clear()
        # Re-add crosshair items (clear() removes them)
        for i, ax in enumerate(self._axes_list):
            ax.addItem(self._vlines[i], ignoreBounds=True)
            ax.addItem(self._hlines[i], ignoreBounds=True)
        for hl in self._hlines:
            hl.setVisible(False)

        self._ax_ctr.setLogMode(y=self._log_y_cb.isChecked())

        c1 = comp1_name or "Compound 1"
        c2 = comp2_name or "Compound 2"

        # Contrast
        contrast = scan_data.get("xray_contrast_anom", np.zeros(len(E)))
        # Named so the shared CSV/ITX exporters can pick the curve up; the two
        # plots below already name theirs.
        self._ax_ctr.plot(E, contrast, pen=pg.mkPen("#2980b9", width=2),
                          name="X-ray contrast (Δρ)²")
        self._ax_ctr.autoRange()

        # Absorption
        for key, label, color in [
            ("mu_1", c1, "#e74c3c"),
            ("mu_2", c2, "#2980b9"),
        ]:
            arr = scan_data.get(key)
            if arr is not None:
                self._ax_mu.plot(E, arr, pen=pg.mkPen(color, width=1.5), name=label)
        self._ax_mu.addLegend(offset=(5, 5), labelTextColor='k')
        self._ax_mu.autoRange()

        # Transmission
        for key, label, color in [
            ("transmission_1", c1, "#e74c3c"),
            ("transmission_2", c2, "#2980b9"),
            ("transmission_sample", "Sample", "#27ae60"),
        ]:
            arr = scan_data.get(key)
            if arr is not None:
                self._ax_tr.plot(E, arr, pen=pg.mkPen(color, width=1.5), name=label)
        self._ax_tr.addLegend(offset=(5, 5), labelTextColor='k')
        self._ax_tr.setYRange(0, 1.05, padding=0)

        # Radiation dose of the sample per 10¹² ph/mm² (the panel's default
        # beam: 10¹² ph/s on 1 mm² for 1 s). NaN (vacuum, outside the Elam
        # tables) is left out; log mode cannot draw non-positive values.
        self._ax_dose.setLogMode(y=self._log_dose_cb.isChecked())
        for key, label, color, style in [
            ("dose_per_fluence", "Dose (sample)", "#9a5b00", Qt.PenStyle.SolidLine),
            ("dose_per_fluence_upper", "Eq. 10 upper bound", "#7f8c8d",
             Qt.PenStyle.DashLine),
        ]:
            arr = scan_data.get(key)
            if arr is None:
                continue
            y = np.asarray(arr, dtype=float) * 1e12
            good = np.isfinite(y) & (y > 0)
            if good.any():
                self._ax_dose.plot(np.asarray(E)[good], y[good],
                                   pen=pg.mkPen(color, width=1.5, style=style), name=label)
        self._ax_dose.addLegend(offset=(5, 5), labelTextColor='k')
        self._ax_dose.autoRange()

        self._scan_lbl.setText(
            f"Energy: {E[0]:.2f}–{E[-1]:.2f} keV, {len(E)} points | {c1} vs {c2}"
            "   (move mouse over plot for cursor readout)"
        )


# ─── Compound-pick dialog (used by import) ────────────────────────────────────

class _CompoundPickDialog(QDialog):
    """
    Dialog shown when an HDF5 file contains multiple compounds.

    The user can:
      * Select one compound and click "Load into slot" — loads it into the caller's
        compound slot and optionally adds it to the local library.
      * Click "Add all to local library" — adds every compound in the file to the
        local library without loading any into a slot.
    """

    def __init__(self, file_name: str, names: List[str], parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Select Compound to Import")
        self._load_all = False

        lay = QVBoxLayout(self)
        lay.addWidget(QLabel(
            f"'{file_name}' contains {len(names)} compound(s).\n"
            "Select one to load into the compound slot, or add all to the local library."
        ))

        self._list = QListWidget()
        self._list.addItems(names)
        self._list.setCurrentRow(0)
        self._list.itemDoubleClicked.connect(self.accept)
        lay.addWidget(self._list)

        btn_row = QHBoxLayout()
        load_btn = QPushButton("Load Selected into Slot")
        set_button_role(load_btn, 'tool')
        load_btn.clicked.connect(self.accept)
        btn_row.addWidget(load_btn)

        all_btn = QPushButton("Add All to Local Library")
        set_button_role(all_btn, 'analysis')
        all_btn.clicked.connect(self._on_load_all)
        btn_row.addWidget(all_btn)

        cancel_btn = QPushButton("Cancel")
        set_button_role(cancel_btn, None, 'small')
        cancel_btn.clicked.connect(self.reject)
        btn_row.addWidget(cancel_btn)
        lay.addLayout(btn_row)

    def selected_name(self) -> Optional[str]:
        item = self._list.currentItem()
        return item.text() if item else None

    def load_all_requested(self) -> bool:
        return self._load_all

    def _on_load_all(self) -> None:
        self._load_all = True
        self.accept()


# ─── Main contrast panel ───────────────────────────────────────────────────────

class ContrastPanel(QWidget):
    """
    Scattering Contrast Calculator.

    Left panel: two compound editors + calculation parameters.
    Right panel: results table (with right-click Copy).
    Separate ContrastGraphWindow: energy-scan plots with crosshair.
    """

    def __init__(
        self,
        parent: Optional[QWidget] = None,
        state_manager=None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Scattering Contrast Calculator")
        self.resize(1120, 740)

        self._state_mgr = state_manager
        self._scan_data: Optional[Dict[str, np.ndarray]] = None
        self._comp1: Optional[CompoundProperties] = None
        self._comp2: Optional[CompoundProperties] = None
        self._contrast: Optional[ContrastResult] = None
        self._dose = None   # radiation_dose.DoseResult of the last Calculate
        self._graph_win: Optional[ContrastGraphWindow] = None
        self._c1_refs: Dict[str, Any] = {}
        self._c2_refs: Dict[str, Any] = {}

        self._build_ui()
        self._refresh_library(1)
        self._refresh_library(2)
        self.load_state()

        # Reopen where the user left it (Shift while opening = defaults).
        install_window_state(self, 'scattering_contrast')
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)

    # ══════════════════════════════════════════════════════════════════
    #  UI construction
    # ══════════════════════════════════════════════════════════════════

    def _build_ui(self) -> None:
        root = QHBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(6)

        # ── Left scroll panel ──────────────────────────────────────────
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setMinimumWidth(390)
        scroll.setMaximumWidth(450)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

        left_w = QWidget()
        ll = QVBoxLayout(left_w)
        ll.setContentsMargins(4, 4, 4, 4)
        ll.setSpacing(6)

        self._build_compound_group(1, "Compound 1 (Phase)", "H2O", 1.0, ll)
        self._build_compound_group(2, "Compound 2 (Matrix / Solvent)", "", 0.0, ll)
        ll.addWidget(self._make_params_group())
        ll.addWidget(self._make_dose_group())
        ll.addWidget(self._make_scan_range_group())
        ll.addStretch()
        ll.addWidget(self._make_action_buttons())

        scroll.setWidget(left_w)
        root.addWidget(scroll)

        # ── Right panel ────────────────────────────────────────────────
        right_w = QWidget()
        rl = QVBoxLayout(right_w)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(4)

        # Status label + Help button on the same row
        top_row = QHBoxLayout()
        self._status_lbl = QLabel("Enter compound definitions and click Calculate.")
        self._status_lbl.setStyleSheet("color:#7f8c8d; padding:3px; font-style:italic;")
        top_row.addWidget(self._status_lbl, stretch=1)

        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("scattering_contrast")))
        )
        top_row.addWidget(self._help_btn)
        rl.addLayout(top_row)

        self._tbl = self._make_results_table()
        rl.addWidget(self._tbl, stretch=1)
        rl.addWidget(self._make_export_buttons())

        root.addWidget(right_w, stretch=1)

    # ------------------------------------------------------------------
    def _build_compound_group(
        self, n: int, title: str, formula: str, density: float,
        parent_lay: QVBoxLayout,
    ) -> None:
        refs = self._c1_refs if n == 1 else self._c2_refs
        color = _C_COMP1 if n == 1 else _C_COMP2

        grp = QGroupBox(title)
        grp.setStyleSheet(_grp_style(color))
        lay = QVBoxLayout(grp)
        lay.setSpacing(4)

        # Name
        row = QHBoxLayout()
        row.addWidget(QLabel("Name:"))
        name_le = QLineEdit()
        name_le.setPlaceholderText("e.g. Water")
        refs["name"] = name_le
        row.addWidget(name_le)
        lay.addLayout(row)

        # Formula + Parse
        row = QHBoxLayout()
        row.addWidget(QLabel("Formula:"))
        formula_le = QLineEdit(formula)
        formula_le.setPlaceholderText("e.g. H2O")
        refs["formula"] = formula_le
        row.addWidget(formula_le)
        pb = QPushButton("Parse ▸")
        set_button_role(pb, None, 'small')
        pb.setFixedWidth(58)
        pb.setToolTip("Parse formula and update the isotope selection table below.")
        # NOTE: use *_ to absorb the 'checked' bool that clicked() emits
        pb.clicked.connect(lambda *_, _n=n: self._update_isotope_table(_n))
        row.addWidget(pb)
        lay.addLayout(row)

        # Composition mode
        row = QHBoxLayout()
        row.addWidget(QLabel("Mode:"))
        mode_cb = QComboBox()
        for lbl, _ in _MODES:
            mode_cb.addItem(lbl)
        refs["mode"] = mode_cb
        row.addWidget(mode_cb)
        lay.addLayout(row)

        # Density
        row = QHBoxLayout()
        row.addWidget(QLabel("Density:"))
        dspin = _DensitySpinBox()
        dspin.setRange(0.0, 99.0)
        dspin.setSuffix("  g/cm³")
        dspin.setValue(density)
        refs["density"] = dspin
        row.addWidget(dspin)
        vac = QPushButton("Set Vacuum")
        set_button_role(vac, None, 'small')
        vac.setToolTip("Set this compound to vacuum (empty formula, density = 0).")
        vac.clicked.connect(lambda *_, _n=n: self._set_vacuum(_n))
        row.addWidget(vac)
        lay.addLayout(row)

        # Isotope table
        iso_grp = QGroupBox("Neutron Isotope Selection")
        iso_grp.setStyleSheet("QGroupBox{font-size:10px;}")
        iso_lay = QVBoxLayout(iso_grp)
        iso_lay.setContentsMargins(4, 8, 4, 4)

        hint = QLabel(
            "Click Parse ▸ or Calculate to populate.\n"
            "'natural (default)' uses natural-abundance b_c."
        )
        hint.setStyleSheet("font-size:10px; color:#7f8c8d;")
        hint.setWordWrap(True)
        iso_lay.addWidget(hint)

        iso_tbl = QTableWidget(0, 2)
        iso_tbl.setHorizontalHeaderLabels(["Element", "Isotope"])
        iso_tbl.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.ResizeToContents)
        iso_tbl.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.Stretch)
        iso_tbl.verticalHeader().setVisible(False)
        iso_tbl.setMaximumHeight(110)
        iso_tbl.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        iso_tbl.setStyleSheet("font-size:11px;")
        # Same clipboard behaviour as every other table (the isotope column is
        # a combo box, so a whole-table copy reads the selected isotope text).
        attach_table_copy(iso_tbl)
        refs["iso_table"] = iso_tbl
        iso_lay.addWidget(iso_tbl)
        lay.addWidget(iso_grp)

        # Library controls
        lib_grp = QGroupBox("Saved Compounds Library")
        lib_grp.setStyleSheet("QGroupBox{font-size:10px;}")
        lib_lay = QVBoxLayout(lib_grp)
        lib_lay.setContentsMargins(4, 8, 4, 4)
        lib_lay.setSpacing(3)

        lc = QComboBox()
        lc.setPlaceholderText("─ select compound ─")
        lc.setToolTip(f"Library: {default_library_path()}")
        refs["lib_combo"] = lc

        # Row 1: combo + action buttons
        row1 = QHBoxLayout()
        row1.setSpacing(3)
        row1.addWidget(lc, stretch=1)
        for sym, tip, meth, role, w in [
            ("↻",    "Refresh list",        "_refresh_library",       None,   28),
            ("Load", "Load into this slot", "_load_from_library",     'tool', 40),
            ("Save", "Save to library",     "_save_to_library",       'tool', 40),
            ("Del",  "Delete from library", "_delete_from_library",   'stop', 38),
        ]:
            b = QPushButton(sym)
            set_button_role(b, role, 'small')
            b.setFixedWidth(w)
            b.setToolTip(tip)
            # CRITICAL fix: use *_ to absorb the bool 'checked' emitted by clicked()
            _meth = meth
            b.clicked.connect(
                lambda *_, _n=n, _m=_meth: getattr(self, _m)(_n)
            )
            row1.addWidget(b)
        lib_lay.addLayout(row1)

        # Row 2: file-based export / import
        row2 = QHBoxLayout()
        row2.setSpacing(3)
        exp_f = QPushButton("Export to File…")
        set_button_role(exp_f, 'tool', 'small')
        exp_f.setToolTip(
            "Save this compound definition to a portable HDF5 file\n"
            "that can be shared with other users / computers."
        )
        exp_f.clicked.connect(lambda *_, _n=n: self._export_compound_to_file(_n))
        row2.addWidget(exp_f, stretch=1)

        imp_f = QPushButton("Import from File…")
        set_button_role(imp_f, 'tool', 'small')
        imp_f.setToolTip(
            "Load a compound from a shared HDF5 file into this slot.\n"
            "Optionally also adds it to the local library."
        )
        imp_f.clicked.connect(lambda *_, _n=n: self._import_compound_from_file(_n))
        row2.addWidget(imp_f, stretch=1)
        lib_lay.addLayout(row2)

        lay.addWidget(lib_grp)
        parent_lay.addWidget(grp)

    # ------------------------------------------------------------------
    def _make_params_group(self) -> QGroupBox:
        grp = QGroupBox("Calculation Parameters")
        grp.setStyleSheet(_grp_style(_C_PARAMS))
        g = QGridLayout(grp)
        g.setColumnStretch(1, 1)

        g.addWidget(QLabel("X-ray energy:"), 0, 0)
        self._energy_spin = QDoubleSpinBox()
        self._energy_spin.setRange(0.5, 200.0)
        self._energy_spin.setDecimals(3)
        self._energy_spin.setValue(12.0)
        self._energy_spin.setSuffix("  keV")
        g.addWidget(self._energy_spin, 0, 1)

        g.addWidget(QLabel("Sample thickness:"), 1, 0)
        self._thick_spin = QDoubleSpinBox()
        self._thick_spin.setRange(0.0, 10000.0)
        self._thick_spin.setDecimals(3)
        self._thick_spin.setValue(1.0)
        self._thick_spin.setSuffix("  mm")
        g.addWidget(self._thick_spin, 1, 1)

        g.addWidget(QLabel("Vol. frac. compound 1:"), 2, 0)
        self._vf_spin = QDoubleSpinBox()
        self._vf_spin.setRange(0.0, 1.0)
        self._vf_spin.setDecimals(4)
        self._vf_spin.setValue(0.01)
        self._vf_spin.setToolTip(
            "Volume fraction of Compound 1 in the mixed sample.\n"
            "Used to calculate the combined sample transmission."
        )
        g.addWidget(self._vf_spin, 2, 1)

        return grp

    # ------------------------------------------------------------------
    def _make_dose_group(self) -> QGroupBox:
        """Beam and exposure for the radiation dose (core/radiation_dose.py)."""
        grp = QGroupBox("Radiation Dose")
        grp.setStyleSheet(_grp_style(_C_DOSE))
        g = QGridLayout(grp)
        g.setColumnStretch(1, 1)
        d = _DOSE_DEFAULTS

        g.addWidget(QLabel("Flux on sample:"), 0, 0)
        row = QHBoxLayout()
        self._flux_le = QLineEdit(f"{d['flux_ph_s']:g}")
        val = QDoubleValidator(0.0, 1e30, 6, self._flux_le)
        val.setNotation(QDoubleValidator.Notation.ScientificNotation)
        self._flux_le.setValidator(val)
        self._flux_le.setToolTip(
            "Photon flux on the sample, e.g. 1e12 or 3.5e13.\n"
            "Nobody can guess this for you: take it from the beamline\n"
            "(ion chamber or diode reading).")
        row.addWidget(self._flux_le, stretch=1)
        self._flux_unit_lbl = QLabel("ph/s")
        self._flux_unit_lbl.setMinimumWidth(62)
        row.addWidget(self._flux_unit_lbl)
        g.addLayout(row, 0, 1)

        self._flux_per_mm2_cb = QCheckBox("Flux is per mm²  (no beam size needed)")
        self._flux_per_mm2_cb.setToolTip(
            "Enter the flux density in ph/s/mm². The dose does not depend on\n"
            "the beam size then; the irradiated mass is per mm² of beam.")
        self._flux_per_mm2_cb.toggled.connect(self._on_flux_per_mm2_toggled)
        g.addWidget(self._flux_per_mm2_cb, 1, 0, 1, 2)

        g.addWidget(QLabel("Beam W × H:"), 2, 0)
        row = QHBoxLayout()
        beam_tip = (
            "Illuminated sample area, width × height in mm (slit-defined beam:\n"
            "the result is the mean dose over the area).\n"
            "For a Gaussian beam enter 1.065·FWHM for each size\n"
            "(area 1.133·FWHMx·FWHMy): the result is then the PEAK dose.")
        self._beam_w_spin = QDoubleSpinBox()
        self._beam_h_spin = QDoubleSpinBox()
        for sp, v in ((self._beam_w_spin, d["beam_width_mm"]),
                      (self._beam_h_spin, d["beam_height_mm"])):
            sp.setRange(0.0001, 1000.0)
            sp.setDecimals(4)
            sp.setValue(v)
            sp.setToolTip(beam_tip)
        row.addWidget(self._beam_w_spin)
        row.addWidget(QLabel("×"))
        row.addWidget(self._beam_h_spin)
        row.addWidget(QLabel("mm"))
        g.addLayout(row, 2, 1)

        g.addWidget(QLabel("Exposure time:"), 3, 0)
        self._exposure_spin = QDoubleSpinBox()
        self._exposure_spin.setRange(0.0, 1e7)
        self._exposure_spin.setDecimals(3)
        self._exposure_spin.setValue(d["exposure_s"])
        self._exposure_spin.setSuffix("  s")
        self._exposure_spin.setToolTip("Total exposure of this sample spot.")
        g.addWidget(self._exposure_spin, 3, 1)

        g.addWidget(QLabel("Dose limit:"), 4, 0)
        self._dose_limit_spin = QDoubleSpinBox()
        self._dose_limit_spin.setRange(0.001, 1e9)
        self._dose_limit_spin.setDecimals(3)
        self._dose_limit_spin.setValue(d["dose_limit_Gy"])
        self._dose_limit_spin.setSuffix("  Gy")
        self._dose_limit_spin.setToolTip(
            "Dose you do not want to exceed; the table shows the time to reach it.\n"
            "Proteins in solution at room temperature: about 0.3 kGy (RNase)\n"
            "to 7–10 kGy (BSA), Möller et al., IUCrJ 6 (2019) 794.")
        g.addWidget(self._dose_limit_spin, 4, 1)

        row = QHBoxLayout()
        self._use_meas_T_cb = QCheckBox("Use measured transmission  T =")
        self._use_meas_T_cb.setToolTip(
            "Use a measured sample transmission instead of the calculated one.\n"
            "The mass in the beam then comes from −ln T / (μ/ρ) of the composition,\n"
            "which does not depend on packing (right for powders).\n"
            "With both compounds vacuum only the energy per volume is reported.")
        self._meas_T_spin = QDoubleSpinBox()
        self._meas_T_spin.setRange(0.00001, 1.1)
        self._meas_T_spin.setDecimals(5)
        self._meas_T_spin.setSingleStep(0.01)
        self._meas_T_spin.setValue(d["measured_transmission"])
        self._use_meas_T_cb.toggled.connect(self._meas_T_spin.setEnabled)
        self._meas_T_spin.setEnabled(False)
        row.addWidget(self._use_meas_T_cb)
        row.addWidget(self._meas_T_spin, stretch=1)
        g.addLayout(row, 5, 0, 1, 2)

        self._fluor_escape_cb = QCheckBox("Subtract escaping fluorescence")
        self._fluor_escape_cb.setChecked(d["fluorescence_escape"])
        self._fluor_escape_cb.setToolTip(
            "Fluorescence from heavy elements above an absorption edge partly\n"
            "leaves the sample and is not dose (ZrO2 at 21 keV: 45 % of the\n"
            "absorbed energy for 1 µm, 12 % for 1 mm). On: the escaping part is subtracted\n"
            "(flat sample, both faces). Off: all fluorescence counts as absorbed.\n"
            "Light samples (water, proteins, polymers) are not affected.")
        g.addWidget(self._fluor_escape_cb, 6, 0, 1, 2)

        return grp

    def _on_flux_per_mm2_toggled(self, per_mm2: bool) -> None:
        self._flux_unit_lbl.setText("ph/s/mm²" if per_mm2 else "ph/s")
        self._beam_w_spin.setEnabled(not per_mm2)
        self._beam_h_spin.setEnabled(not per_mm2)

    def _flux_value(self) -> float:
        """The flux field as a float; NaN if unreadable (the core reports why)."""
        try:
            return float(self._flux_le.text().strip())
        except ValueError:
            return float("nan")

    # ------------------------------------------------------------------
    def _make_scan_range_group(self) -> QGroupBox:
        grp = QGroupBox("Energy Scan Range")
        grp.setStyleSheet(_grp_style(_C_SCAN))
        g = QGridLayout(grp)
        g.setColumnStretch(1, 1)

        g.addWidget(QLabel("Start energy:"), 0, 0)
        self._e_start = QDoubleSpinBox()
        self._e_start.setRange(0.5, 200.0)
        self._e_start.setDecimals(2)
        self._e_start.setValue(5.0)
        self._e_start.setSuffix("  keV")
        g.addWidget(self._e_start, 0, 1)

        g.addWidget(QLabel("End energy:"), 1, 0)
        self._e_end = QDoubleSpinBox()
        self._e_end.setRange(0.5, 200.0)
        self._e_end.setDecimals(2)
        self._e_end.setValue(25.0)
        self._e_end.setSuffix("  keV")
        g.addWidget(self._e_end, 1, 1)

        g.addWidget(QLabel("Number of points:"), 2, 0)
        self._n_pts = QSpinBox()
        self._n_pts.setRange(10, 5000)
        self._n_pts.setValue(500)
        g.addWidget(self._n_pts, 2, 1)

        return grp

    # ------------------------------------------------------------------
    def _make_action_buttons(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(5)

        calc_btn = QPushButton("Calculate")
        set_button_role(calc_btn, 'tool')
        calc_btn.setMinimumHeight(36)
        calc_btn.setToolTip(
            "Compute SLDs, free-electron and anomalous contrast at the\n"
            "specified X-ray energy and fill the results table."
        )
        calc_btn.clicked.connect(self._on_calculate)
        lay.addWidget(calc_btn)

        scan_btn = QPushButton("Energy Scan")
        set_button_role(scan_btn, 'helper')
        scan_btn.setMinimumHeight(34)
        scan_btn.setToolTip(
            "Compute anomalous X-ray contrast and transmission over the\n"
            "energy scan range and open the graph window."
        )
        scan_btn.clicked.connect(self._on_energy_scan)
        lay.addWidget(scan_btn)

        return w

    # ------------------------------------------------------------------
    def _make_results_table(self) -> QTableWidget:
        tbl = QTableWidget(len(_T_ROWS), 4)
        tbl.setHorizontalHeaderLabels(
            ["Property", "Units", "Compound 1", "Compound 2"]
        )
        tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        tbl.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.ResizeToContents)
        tbl.horizontalHeader().setSectionResizeMode(
            2, QHeaderView.ResizeMode.ResizeToContents)
        tbl.horizontalHeader().setSectionResizeMode(
            3, QHeaderView.ResizeMode.ResizeToContents)
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        tbl.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectItems)
        tbl.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        tbl.setAlternatingRowColors(True)

        # Shared clipboard behaviour: right-click menu + Ctrl+C / Ctrl+Shift+C.
        # Sorting is deliberately NOT enabled — the rows are grouped under
        # section headers, which a column sort would scramble.
        attach_table_copy(tbl, on_save_csv=self._export_csv)

        for row, (rtype, label, units, _k1, _k2) in enumerate(_T_ROWS):
            if rtype == "hdr":
                tbl.setItem(row, 0, _hdr_item(label))
                for col in range(1, 4):
                    it = QTableWidgetItem("")
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    it.setBackground(QColor("#dfe6e9"))
                    tbl.setItem(row, col, it)
                tbl.setRowHeight(row, 22)
            else:
                tbl.setItem(row, 0, _ro_item(label))
                tbl.setItem(row, 1, _ro_item(units))
                tbl.setItem(row, 2, _ro_item(""))
                tbl.setItem(row, 3, _ro_item(""))
                if rtype == "dose" and _k1 == _DOSE_HEADLINE_KEY:
                    for col in (0, 2):
                        it = tbl.item(row, col)
                        f = it.font()
                        f.setBold(True)
                        it.setFont(f)

        return tbl

    # ------------------------------------------------------------------
    def _make_export_buttons(self) -> QWidget:
        w = QWidget()
        lay = QHBoxLayout(w)
        lay.setContentsMargins(0, 2, 0, 2)
        lay.setSpacing(5)

        for lbl, tip, slot, role in [
            ("Export Results CSV",
             "Save the results table to CSV.  Ctrl+C also copies selected cells.",
             self._export_csv, 'analysis'),
            ("Export Scan CSV",
             "Save the energy-scan arrays to CSV.",
             self._export_scan_csv, 'analysis'),
            ("Save Scan HDF5",
             "Save the energy-scan arrays plus compound definitions to HDF5.",
             self._save_scan_hdf5, 'tool'),
            ("Show Graphs",
             "Open the energy-scan graph window.",
             self._show_graph_window, 'graph'),
        ]:
            btn = QPushButton(lbl)
            set_button_role(btn, role)
            btn.setToolTip(tip)
            btn.clicked.connect(slot)
            lay.addWidget(btn)

        return w

    # ══════════════════════════════════════════════════════════════════
    #  Isotope table
    # ══════════════════════════════════════════════════════════════════

    def _refs(self, n: int) -> Dict[str, Any]:
        return self._c1_refs if n == 1 else self._c2_refs

    def _update_isotope_table(self, n: int) -> None:
        refs = self._refs(n)
        formula = refs["formula"].text().strip()
        mode = _MODE_KEYS[refs["mode"].currentIndex()]

        # Pending overrides (from state restore) take priority; otherwise read table
        pending = refs.pop("_pending_iso", None)
        saved = pending if pending is not None else self._read_isotope_overrides(n)

        iso_tbl: QTableWidget = refs["iso_table"]
        iso_tbl.setRowCount(0)

        if not formula or formula.lower() == "vacuum":
            return

        try:
            element_counts = parse_formula(formula, mode)
            elements = sorted(element_counts.keys())
        except Exception as exc:
            self._set_status(f"Formula parse error: {exc}", error=True)
            return

        iso_tbl.setRowCount(len(elements))
        for row, sym in enumerate(elements):
            el_item = QTableWidgetItem(sym)
            el_item.setFlags(Qt.ItemFlag.ItemIsEnabled)
            iso_tbl.setItem(row, 0, el_item)

            combo = QComboBox()
            combo.addItem("natural (default)")
            for label, bc in get_isotopes_for_element(sym):
                if label != "natural":
                    combo.addItem(f"{label}  [b_c = {bc:.3f} fm]")

            if sym in saved:
                target = saved[sym]
                for i in range(combo.count()):
                    if combo.itemText(i).split()[0] == target:
                        combo.setCurrentIndex(i)
                        break

            iso_tbl.setCellWidget(row, 1, combo)

        iso_tbl.resizeRowsToContents()

    def _read_isotope_overrides(self, n: int) -> Dict[str, str]:
        tbl: QTableWidget = self._refs(n)["iso_table"]
        overrides: Dict[str, str] = {}
        for row in range(tbl.rowCount()):
            sym_item = tbl.item(row, 0)
            if not sym_item:
                continue
            sym = sym_item.text()
            combo: Optional[QComboBox] = tbl.cellWidget(row, 1)
            if combo is None:
                continue
            text = combo.currentText().strip()
            if text and not text.startswith("natural"):
                iso_num = text.split()[0]
                if iso_num.isdigit():
                    overrides[sym] = iso_num
        return overrides

    # ══════════════════════════════════════════════════════════════════
    #  Compound input accessors
    # ══════════════════════════════════════════════════════════════════

    def _get_compound_spec(self, n: int) -> Dict[str, Any]:
        refs = self._refs(n)
        return {
            "name": refs["name"].text().strip() or f"Compound {n}",
            "formula_str": refs["formula"].text().strip(),
            "composition_mode": _MODE_KEYS[refs["mode"].currentIndex()],
            "density": refs["density"].value(),
            "isotope_overrides": self._read_isotope_overrides(n),
        }

    def _set_vacuum(self, n: int) -> None:
        refs = self._refs(n)
        refs["formula"].setText("")
        refs["density"].setValue(0.0)
        refs["iso_table"].setRowCount(0)
        refs["name"].setText("vacuum")

    def _compute_one(self, n: int) -> Optional[CompoundProperties]:
        spec = self._get_compound_spec(n)
        if not spec["formula_str"] or spec["density"] == 0.0:
            return VACUUM
        try:
            return compute_compound(
                formula_str=spec["formula_str"],
                density=spec["density"],
                mode=spec["composition_mode"],
                isotope_overrides=spec["isotope_overrides"],
                name=spec["name"],
            )
        except Exception as exc:
            self._set_status(f"Compound {n} error: {exc}", error=True)
            return None

    # ══════════════════════════════════════════════════════════════════
    #  Calculation
    # ══════════════════════════════════════════════════════════════════

    def _on_calculate(self) -> None:
        for n in (1, 2):
            if self._refs(n)["iso_table"].rowCount() == 0:
                self._update_isotope_table(n)

        comp1 = self._compute_one(1)
        comp2 = self._compute_one(2)
        if comp1 is None or comp2 is None:
            return

        energy_keV = self._energy_spin.value()
        thickness_mm = self._thick_spin.value()
        vol_frac = self._vf_spin.value()

        try:
            contrast = compute_contrast_anomalous(
                comp1, comp2,
                energy_keV=energy_keV,
                thickness_mm=thickness_mm,
                vol_frac_comp1=vol_frac,
            )
        except Exception as exc:
            self._set_status(f"Calculation error: {exc}", error=True)
            return

        self._comp1 = comp1
        self._comp2 = comp2
        self._contrast = contrast
        self._dose = self._compute_dose(comp1, comp2)
        self._fill_results_table(comp1, comp2, contrast, self._dose)

        self._set_status(
            f"Calculated at {energy_keV:.3f} keV  |  "
            f"X-ray contrast (anom): {_fmt(contrast.xray_contrast_anom)} × 10²⁰ cm⁻⁴  |  "
            f"Neutron contrast: {_fmt(contrast.neutron_contrast)} × 10²⁰ cm⁻⁴  |  "
            + _dose_status(self._dose)
        )
        self.save_state()

    def _compute_dose(self, comp1: CompoundProperties, comp2: CompoundProperties):
        """DoseResult for the current fields; never raises (an error becomes the reason)."""
        from pyirena.core.radiation_dose import DoseResult, beam_area_mm2
        per_mm2 = self._flux_per_mm2_cb.isChecked()
        try:
            return compute_sample_dose(
                comp1, comp2,
                energy_keV=self._energy_spin.value(),
                thickness_mm=self._thick_spin.value(),
                vol_frac_comp1=self._vf_spin.value(),
                flux_ph_s=self._flux_value(),
                area_mm2=None if per_mm2 else beam_area_mm2(
                    self._beam_w_spin.value(), self._beam_h_spin.value()),
                exposure_s=self._exposure_spin.value(),
                flux_is_per_mm2=per_mm2,
                measured_transmission=(self._meas_T_spin.value()
                                       if self._use_meas_T_cb.isChecked() else None),
                dose_limit_Gy=self._dose_limit_spin.value(),
                fluorescence_escape=self._fluor_escape_cb.isChecked(),
            )
        except Exception as exc:
            log.debug("dose not computed", exc_info=True)
            return DoseResult(computed=False, reason=str(exc))

    def _on_energy_scan(self) -> None:
        for n in (1, 2):
            if self._refs(n)["iso_table"].rowCount() == 0:
                self._update_isotope_table(n)

        comp1 = self._compute_one(1)
        comp2 = self._compute_one(2)
        if comp1 is None or comp2 is None:
            return

        e_start = self._e_start.value()
        e_end = self._e_end.value()
        if e_end <= e_start:
            QMessageBox.warning(
                self, "Invalid range", "End energy must be > start energy."
            )
            return

        thickness_mm = self._thick_spin.value()
        vol_frac = self._vf_spin.value()
        n_pts = self._n_pts.value()

        self._set_status(
            f"Computing energy scan {e_start:.2f}–{e_end:.2f} keV, {n_pts} points…"
        )
        # repaint(), not processEvents(): show the message without dispatching
        # clicks into a half-finished operation (GUI rule, review section F).
        self._status_lbl.repaint()

        try:
            scan_data = compute_anomalous_scan(
                comp1, comp2,
                e_start_keV=e_start,
                e_end_keV=e_end,
                n_points=n_pts,
                thickness_mm=thickness_mm,
                vol_frac_comp1=vol_frac,
                fluorescence_escape=self._fluor_escape_cb.isChecked(),
            )
        except Exception as exc:
            self._set_status(f"Energy scan error: {exc}", error=True)
            return

        self._scan_data = scan_data
        self._comp1 = comp1
        self._comp2 = comp2

        try:
            contrast = compute_contrast_anomalous(
                comp1, comp2,
                energy_keV=self._energy_spin.value(),
                thickness_mm=thickness_mm,
                vol_frac_comp1=vol_frac,
            )
            self._contrast = contrast
            self._dose = self._compute_dose(comp1, comp2)
            self._fill_results_table(comp1, comp2, contrast, self._dose)
        except Exception:
            log.debug("suppressed exception", exc_info=True)

        self._show_graph_window()
        self._graph_win.update_scan(scan_data, comp1.name, comp2.name)

        self._set_status(
            f"Energy scan complete: {e_start:.2f}–{e_end:.2f} keV, {n_pts} points."
        )
        self.save_state()

    # ══════════════════════════════════════════════════════════════════
    #  Results table
    # ══════════════════════════════════════════════════════════════════

    def _fill_results_table(
        self,
        comp1: CompoundProperties,
        comp2: CompoundProperties,
        contrast: ContrastResult,
        dose=None,
    ) -> None:
        c1d = comp1.__dict__
        c2d = comp2.__dict__
        ctd = contrast.__dict__
        dsd = dose.to_dict() if dose is not None else {}
        dose_notes = _dose_notes(dsd)

        self._tbl.setHorizontalHeaderLabels([
            "Property", "Units",
            comp1.name or "Compound 1",
            comp2.name or "Compound 2",
        ])

        for row, (rtype, _lbl, _units, key1, key2) in enumerate(_T_ROWS):
            if rtype == "hdr":
                continue
            if rtype == "cpd":
                v1 = _fmt(c1d.get(key1))
                v2 = _fmt(c2d.get(key2)) if key2 else "—"
            elif rtype == "ctr":
                v1 = _fmt(ctd.get(key1))
                v2 = "—"
            elif rtype == "ano":
                v1 = _fmt(ctd.get(key1)) if key1 else "—"
                v2 = _fmt(ctd.get(key2)) if key2 else "—"
            elif rtype == "dose":
                v1 = _fmt(dsd.get(key1))
                v2 = dose_notes.get(key1, "")
            else:
                v1 = v2 = "—"

            for col, val in [(2, v1), (3, v2)]:
                it = self._tbl.item(row, col)
                if it:
                    it.setText(val)

        # Assumptions and warnings ride on the section header's tooltip.
        tip = _dose_tooltip(dsd)
        for row, (rtype, lbl, *_rest) in enumerate(_T_ROWS):
            if rtype == "hdr" and "Radiation dose" in lbl:
                for col in range(4):
                    it = self._tbl.item(row, col)
                    if it:
                        it.setToolTip(tip)
                hdr = self._tbl.item(row, 0)
                if hdr:
                    warn = " ⚠" if dsd.get("warnings") else ""
                    hdr.setText(f"── Radiation dose ──{warn}   (hover for assumptions)")
                break

        self._tbl.resizeColumnsToContents()

    # ══════════════════════════════════════════════════════════════════
    #  Library operations (local library)
    # ══════════════════════════════════════════════════════════════════

    def _refresh_library(self, n: int) -> None:
        combo: QComboBox = self._refs(n)["lib_combo"]
        names = list_compounds_in_library()
        current = combo.currentText()
        combo.blockSignals(True)
        combo.clear()
        combo.addItems(names)
        idx = combo.findText(current)
        if idx >= 0:
            combo.setCurrentIndex(idx)
        combo.blockSignals(False)

    def _save_to_library(self, n: int) -> None:
        spec = self._get_compound_spec(n)
        if not spec["formula_str"]:
            QMessageBox.warning(self, "Nothing to save", "Formula is empty.")
            return
        name, ok = QInputDialog.getText(
            self, "Save Compound",
            "Compound name in library:",
            text=spec["name"],
        )
        if not ok or not name.strip():
            return
        try:
            saved = save_compound_to_library(spec, name=name.strip())
            self._refresh_library(1)
            self._refresh_library(2)
            self._set_status(f"Compound '{saved}' saved to library.")
        except Exception as exc:
            QMessageBox.critical(self, "Save failed", str(exc))

    def _load_from_library(self, n: int) -> None:
        combo: QComboBox = self._refs(n)["lib_combo"]
        name = combo.currentText()
        if not name:
            QMessageBox.information(self, "Load", "No compound selected in list.")
            return
        try:
            d = load_compound_from_library(name)
        except Exception as exc:
            QMessageBox.critical(self, "Load failed", str(exc))
            return
        self._apply_compound_dict(n, d)
        self._set_status(f"Loaded '{name}' into Compound {n}.")

    def _delete_from_library(self, n: int) -> None:
        combo: QComboBox = self._refs(n)["lib_combo"]
        name = combo.currentText()
        if not name:
            return
        ans = QMessageBox.question(
            self, "Delete compound",
            f"Delete '{name}' from the library?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        )
        if ans != QMessageBox.StandardButton.Yes:
            return
        try:
            delete_compound_from_library(name)
            self._refresh_library(1)
            self._refresh_library(2)
            self._set_status(f"Deleted '{name}' from library.")
        except Exception as exc:
            QMessageBox.critical(self, "Delete failed", str(exc))

    # ══════════════════════════════════════════════════════════════════
    #  File-based export / import (portable sharing)
    # ══════════════════════════════════════════════════════════════════

    def _export_compound_to_file(self, n: int) -> None:
        spec = self._get_compound_spec(n)
        if not spec["formula_str"]:
            QMessageBox.warning(self, "Nothing to export", "Formula is empty.")
            return

        # Use a dialog that does NOT ask "overwrite?" — we handle that ourselves.
        dlg = QFileDialog(self)
        dlg.setWindowTitle("Export Compound to HDF5 File")
        dlg.setFileMode(QFileDialog.FileMode.AnyFile)
        dlg.setAcceptMode(QFileDialog.AcceptMode.AcceptSave)
        dlg.setNameFilter("HDF5 Files (*.h5 *.hdf5);;All Files (*)")
        dlg.setOption(QFileDialog.Option.DontConfirmOverwrite, True)
        dlg.selectFile(str(Path.home() / f"{spec['name']}.h5"))
        if not dlg.exec():
            return
        fpath = Path(dlg.selectedFiles()[0])

        # If the file already has compounds ask what to do
        if fpath.exists():
            existing = list_compounds_in_library(fpath)
            if existing:
                msg_dlg = QMessageBox(self)
                msg_dlg.setWindowTitle("File already has compounds")
                msg_dlg.setText(
                    f"'{fpath.name}' already contains {len(existing)} compound(s):\n"
                    f"  {', '.join(existing)}\n\n"
                    "What do you want to do?"
                )
                append_btn = msg_dlg.addButton(
                    "Append compound", QMessageBox.ButtonRole.AcceptRole
                )
                replace_btn = msg_dlg.addButton(
                    "Replace entire file", QMessageBox.ButtonRole.DestructiveRole
                )
                msg_dlg.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
                msg_dlg.exec()
                clicked = msg_dlg.clickedButton()
                if clicked == replace_btn:
                    fpath.unlink()
                elif clicked != append_btn:
                    return  # cancelled

        try:
            saved = save_compound_to_library(spec, library_path=fpath, name=spec["name"])
            total = len(list_compounds_in_library(fpath))
            self._set_status(
                f"Exported '{saved}' to {fpath.name}  ({total} compound(s) in file)."
            )
        except Exception as exc:
            QMessageBox.critical(self, "Export failed", str(exc))

    def _import_compound_from_file(self, n: int) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Import Compound from File",
            str(Path.home()),
            "HDF5 Files (*.h5 *.hdf5);;All Files (*)",
        )
        if not path:
            return

        fpath = Path(path)
        names = list_compounds_in_library(fpath)
        if not names:
            QMessageBox.information(
                self, "No compounds",
                f"No compounds found in {fpath.name}."
            )
            return

        if len(names) == 1:
            # Single compound — load directly, no selection dialog needed
            name = names[0]
            self._import_one_compound(n, name, fpath)
        else:
            # Multiple compounds — let the user pick or grab them all
            pick = _CompoundPickDialog(fpath.name, names, self)
            if not pick.exec():
                return

            if pick.load_all_requested():
                # Add every compound from the file to the local library
                errors = []
                for cname in names:
                    try:
                        d = load_compound_from_library(cname, library_path=fpath)
                        save_compound_to_library(d, name=cname)
                    except Exception as exc:
                        errors.append(f"{cname}: {exc}")
                self._refresh_library(1)
                self._refresh_library(2)
                msg = f"Added {len(names)} compound(s) from {fpath.name} to local library."
                if errors:
                    msg += f"\nErrors: {'; '.join(errors)}"
                self._set_status(msg)
            else:
                name = pick.selected_name()
                if name:
                    self._import_one_compound(n, name, fpath)

    def _import_one_compound(self, n: int, name: str, fpath: Path) -> None:
        """Load a single compound from fpath into slot n, offer to add to library."""
        try:
            d = load_compound_from_library(name, library_path=fpath)
        except Exception as exc:
            QMessageBox.critical(self, "Import failed", str(exc))
            return
        self._apply_compound_dict(n, d)
        self._set_status(f"Imported '{name}' from {fpath.name} into Compound {n}.")

        ans = QMessageBox.question(
            self, "Add to local library?",
            f"Also add '{name}' to the local library?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        )
        if ans == QMessageBox.StandardButton.Yes:
            try:
                save_compound_to_library(d, name=name)
                self._refresh_library(1)
                self._refresh_library(2)
            except Exception as exc:
                QMessageBox.warning(self, "Library save failed", str(exc))

    # ------------------------------------------------------------------
    def _apply_compound_dict(self, n: int, d: Dict[str, Any]) -> None:
        """Populate compound n's widgets from a compound dict (from library or file)."""
        refs = self._refs(n)
        refs["name"].setText(d.get("name", ""))
        refs["formula"].setText(d.get("formula_str", ""))
        mode_key = d.get("composition_mode", "atomic_ratio")
        refs["mode"].setCurrentIndex(
            _MODE_KEYS.index(mode_key) if mode_key in _MODE_KEYS else 0
        )
        refs["density"].setValue(float(d.get("density", 0.0)))
        refs["_pending_iso"] = d.get("isotope_overrides", {})
        self._update_isotope_table(n)

    # ══════════════════════════════════════════════════════════════════
    #  Export (results CSV, scan CSV/HDF5)
    # ══════════════════════════════════════════════════════════════════

    def _export_csv(self) -> None:
        if self._comp1 is None or self._contrast is None:
            QMessageBox.information(self, "No data", "Run Calculate first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Results CSV",
            str(Path(export_folder()) / "contrast_results.csv"),
            "CSV Files (*.csv)",
        )
        if not path:
            return
        remember_export_folder(path)
        try:
            results = {
                "comp1": self._comp1.__dict__,
                "comp2": self._comp2.__dict__,
                "contrast": self._contrast.__dict__,
                "anomalous": {"energy_keV": self._energy_spin.value()},
                "dose": self._dose.to_dict() if self._dose is not None else {},
            }
            export_results_csv(results, Path(path))
            self._set_status(f"Results exported to {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Export failed", str(exc))

    def _export_scan_csv(self) -> None:
        if self._scan_data is None:
            QMessageBox.information(self, "No scan data", "Run Energy Scan first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Scan CSV",
            str(Path(export_folder()) / "contrast_scan.csv"),
            "CSV Files (*.csv)",
        )
        if not path:
            return
        remember_export_folder(path)
        try:
            export_scan_csv(self._scan_data, Path(path))
            self._set_status(f"Scan CSV exported to {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Export failed", str(exc))

    def _save_scan_hdf5(self) -> None:
        if self._scan_data is None:
            QMessageBox.information(self, "No scan data", "Run Energy Scan first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Scan HDF5",
            str(Path(export_folder()) / "contrast_scan.h5"),
            "HDF5 Files (*.h5 *.hdf5)",
        )
        if not path:
            return
        remember_export_folder(path)
        try:
            meta = {
                "comp1_name": self._comp1.name if self._comp1 else "",
                "comp2_name": self._comp2.name if self._comp2 else "",
                "thickness_mm": self._thick_spin.value(),
                "vol_frac_comp1": self._vf_spin.value(),
                "fluorescence_escape": self._fluor_escape_cb.isChecked(),
            }
            save_scan_to_hdf5(self._scan_data, Path(path), metadata=meta)

            # Write compound definitions and all computed properties
            from pyirena.io.h5open import open_h5
            with open_h5(path, "a") as f:
                grp = f["contrast_scan"]
                _prop_fields = [
                    "mol_weight", "weight_1mol", "n_mol_per_cm3",
                    "n_electrons_per_mol", "n_electrons_per_cm3", "volume_1mol",
                    "xray_sld", "xray_sld_per_gram",
                    "neutron_total_b", "neutron_sld", "neutron_sld_per_gram",
                ]
                for label, comp in [("compound_1", self._comp1),
                                     ("compound_2", self._comp2)]:
                    if comp is None:
                        continue
                    cg = grp.require_group(label)
                    cg.attrs["name"]             = comp.name
                    cg.attrs["formula_str"]       = comp.formula_str
                    cg.attrs["composition_mode"]  = comp.composition_mode
                    cg.attrs["density_g_cm3"]     = comp.density
                    for field in _prop_fields:
                        val = getattr(comp, field, None)
                        if val is not None:
                            cg.attrs[field] = float(val)

            self._set_status(f"Scan + compound data saved to {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Save failed", str(exc))

    # ══════════════════════════════════════════════════════════════════
    #  Graph window
    # ══════════════════════════════════════════════════════════════════

    def _show_graph_window(self) -> None:
        if self._graph_win is None:
            self._graph_win = ContrastGraphWindow()
        self._graph_win.show()
        self._graph_win.raise_()
        self._graph_win.activateWindow()

    # ══════════════════════════════════════════════════════════════════
    #  State save / restore
    # ══════════════════════════════════════════════════════════════════

    def load_state(self) -> None:
        if self._state_mgr is None:
            return
        st = self._state_mgr.state.get("contrast", {})
        if not st:
            return
        self._apply_compound_state(1, st.get("comp1", {}))
        self._apply_compound_state(2, st.get("comp2", {}))
        self._energy_spin.setValue(float(st.get("energy_keV", 12.0)))
        self._thick_spin.setValue(float(st.get("thickness_mm", 1.0)))
        self._vf_spin.setValue(float(st.get("vol_frac_comp1", 0.01)))
        self._e_start.setValue(float(st.get("e_start_keV", 5.0)))
        self._e_end.setValue(float(st.get("e_end_keV", 25.0)))
        self._n_pts.setValue(int(st.get("n_points", 500)))
        self._apply_dose_state(st.get("dose") or {})

    def _apply_dose_state(self, ds: Dict[str, Any]) -> None:
        """Radiation-dose fields; any missing or unreadable key takes its default."""
        d = dict(_DOSE_DEFAULTS)
        d.update({k: v for k, v in ds.items() if k in d and v is not None})

        def num(key):
            try:
                return float(d[key])
            except (TypeError, ValueError):
                return float(_DOSE_DEFAULTS[key])

        self._flux_le.setText(f"{num('flux_ph_s'):g}")
        self._flux_per_mm2_cb.setChecked(bool(d["flux_is_per_mm2"]))
        self._beam_w_spin.setValue(num("beam_width_mm"))
        self._beam_h_spin.setValue(num("beam_height_mm"))
        self._exposure_spin.setValue(num("exposure_s"))
        self._dose_limit_spin.setValue(num("dose_limit_Gy"))
        self._use_meas_T_cb.setChecked(bool(d["use_measured_transmission"]))
        self._meas_T_spin.setValue(num("measured_transmission"))
        self._fluor_escape_cb.setChecked(bool(d["fluorescence_escape"]))

    def _collect_dose_state(self) -> Dict[str, Any]:
        flux = self._flux_value()
        return {
            "flux_ph_s": flux if np.isfinite(flux) else _DOSE_DEFAULTS["flux_ph_s"],
            "flux_is_per_mm2": self._flux_per_mm2_cb.isChecked(),
            "beam_width_mm": self._beam_w_spin.value(),
            "beam_height_mm": self._beam_h_spin.value(),
            "exposure_s": self._exposure_spin.value(),
            "dose_limit_Gy": self._dose_limit_spin.value(),
            "use_measured_transmission": self._use_meas_T_cb.isChecked(),
            "measured_transmission": self._meas_T_spin.value(),
            "fluorescence_escape": self._fluor_escape_cb.isChecked(),
        }

    def _apply_compound_state(self, n: int, cd: Dict[str, Any]) -> None:
        if not cd:
            return
        refs = self._refs(n)
        refs["name"].setText(cd.get("name", ""))
        refs["formula"].setText(cd.get("formula_str", ""))
        mode_key = cd.get("composition_mode", "atomic_ratio")
        refs["mode"].setCurrentIndex(
            _MODE_KEYS.index(mode_key) if mode_key in _MODE_KEYS else 0
        )
        refs["density"].setValue(float(cd.get("density", 0.0)))
        refs["_pending_iso"] = cd.get("isotope_overrides", {})
        self._update_isotope_table(n)

    def save_state(self) -> None:
        if self._state_mgr is None:
            return
        self._state_mgr.state["contrast"] = {
            "comp1": self._get_compound_spec(1),
            "comp2": self._get_compound_spec(2),
            "energy_keV": self._energy_spin.value(),
            "thickness_mm": self._thick_spin.value(),
            "vol_frac_comp1": self._vf_spin.value(),
            "e_start_keV": self._e_start.value(),
            "e_end_keV": self._e_end.value(),
            "n_points": self._n_pts.value(),
            "dose": self._collect_dose_state(),
        }
        self._state_mgr.save()

    def closeEvent(self, event) -> None:
        self.save_state()
        if self._graph_win is not None:
            self._graph_win.close()
        super().closeEvent(event)

    # ══════════════════════════════════════════════════════════════════
    #  Status bar
    # ══════════════════════════════════════════════════════════════════

    def _set_status(self, msg: str, error: bool = False) -> None:
        self._status_lbl.setText(msg)
        color = "#c0392b" if error else "#2c3e50"
        self._status_lbl.setStyleSheet(
            f"color:{color}; padding:3px;"
            + (" font-weight:bold;" if error else "")
        )


# ─── CLI entry point ───────────────────────────────────────────────────────────

def main() -> None:
    """Entry point for ``pyirena-contrast`` CLI command."""
    from pyirena.logging_setup import install_excepthook, setup_logging
    setup_logging("gui")
    install_excepthook()
    from pyirena.state.state_manager import StateManager

    app = QApplication.instance() or QApplication(sys.argv)
    apply_theme(app)
    state_manager = StateManager()
    win = ContrastPanel(state_manager=state_manager)
    win.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
