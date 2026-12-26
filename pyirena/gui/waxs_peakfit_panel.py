"""
WAXS Peak-Fitting GUI panel for pyIrena.

Classes
-------
WAXSPeakFitGraphWindow  — standalone graph window (2 linear/linear panels)
WAXSPeakFitPanel        — full GUI: left controls + right graph window
PeakRowWidget           — collapsible widget for one peak's parameters
"""

from __future__ import annotations

import logging

log = logging.getLogger(__name__)

#: Weighting combo index → core ``weight_mode``.
_WEIGHT_MAP = {0: "standard", 1: "equal", 2: "relative"}


import copy
import json
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.waxs_peakfit import (
    _BG_ADAPTIVE_PARAMS,
    _PARAM_DEFAULTS,
    _PEAK_PARAM_NAMES,
    BG_ADAPTIVE,
    BG_SHAPES,
    PEAK_SHAPES,
    WAXSPeakFitModel,
    bg_param_names,
    default_bg_params,
    default_peak_params,
    eval_model,
    eval_model_components,
    find_peaks_in_data,
)
from pyirena.gui._qt import (
    QCheckBox,
    QComboBox,
    QDesktopServices,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QDoubleValidator,
    QFileDialog,
    QFont,
    QFrame,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    Qt,
    QTabWidget,
    QTimer,
    QUrl,
    QVBoxLayout,
    QWidget,
    Signal,
)
from pyirena.gui.data_loading import DataFileLoaderRow
from pyirena.gui.fit_worker import FitJobRunner
from pyirena.gui.plot_export import attach_plot_export, tag_curve_uncertainty
from pyirena.gui.report_buttons import make_report_buttons
from pyirena.gui.sas_plot import (
    DSpacingAxisItem,
    reset_user_view,
    track_user_view,
    user_view_active,
)
from pyirena.gui.series import SeriesHostMixin, attach_series_drawer
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.theme import set_button_role
from pyirena.gui.window_state import install_window_state

# ── colour palette for peaks ──────────────────────────────────────────────
_PEAK_COLORS = [
    '#e74c3c', '#3498db', '#2ecc71', '#f39c12', '#9b59b6',
    '#1abc9c', '#e67e22', '#34495e', '#d35400', '#27ae60',
    '#2980b9', '#8e44ad', '#16a085', '#c0392b', '#7f8c8d',
]


def _peak_color(i: int) -> str:
    return _PEAK_COLORS[i % len(_PEAK_COLORS)]


# ── shared field styles ───────────────────────────────────────────────────
_FIELD_STYLE = "QLineEdit { max-width: 90px; }"
_SPIN_STYLE  = "QDoubleSpinBox { max-width: 90px; }"


# Sensible hi-limit defaults for peak parameters (when user hasn't set them)
_PEAK_PARAM_HI_DEFAULTS = {"A": 1e9, "Q0": 100.0, "FWHM": 10.0, "FWHM_L": 10.0,
                           "eta": 1.0}
_PEAK_PARAM_LO_DEFAULTS = {"A": 0.0,  "Q0": 0.0,   "FWHM": 1e-6, "FWHM_L": 0.0,
                           "eta": 0.0}

# Wheel-spin min/max for peak param value fields (prevents negative)
_PEAK_PARAM_VAL_MIN = {"A": 0.0, "Q0": 0.0, "FWHM": 0.0, "FWHM_L": 0.0, "eta": 0.0}
_PEAK_PARAM_VAL_MAX = {"A": np.inf, "Q0": np.inf, "FWHM": np.inf,
                       "FWHM_L": np.inf, "eta": 1.0}


def _connect_limit_check(val_fld, lo_fld, hi_fld):
    """Connect val_fld so that typing outside [lo, hi] auto-expands the limit."""
    def _check():
        v  = val_fld.float_value()
        lo = lo_fld.float_value()
        hi = hi_fld.float_value()
        if v < lo:
            lo_fld.set_float(v)
        elif v > hi:
            hi_fld.set_float(v)
    val_fld.editingFinished.connect(_check)


def _label(text: str, bold: bool = False, size: int = 0) -> QLabel:
    lbl = QLabel(text)
    if bold or size:
        f = lbl.font()
        if bold:
            f.setBold(True)
        if size:
            f.setPointSize(size)
        lbl.setFont(f)
    return lbl


def _hline() -> QFrame:
    line = QFrame()
    line.setFrameShape(QFrame.Shape.HLine)
    line.setFrameShadow(QFrame.Shadow.Sunken)
    return line


class _ValidatedField(QLineEdit):
    """QLineEdit that accepts float input with optional bounds and mouse-wheel support.

    Two step modes:
      fixed_step  — absolute step per notch (e.g. 0.001 Å⁻¹ for Q0/FWHM).
                    Shift multiplies by 10.  Trackpad sub-notches are scaled
                    proportionally (angleDelta / 120).
      wheel_frac  — relative step: frac × |value|  (for amplitude, eta, …).
    """

    def __init__(self, value: float = 0.0,
                 min_val: float = -np.inf, max_val: float = np.inf,
                 wheel_enabled: bool = True,
                 wheel_frac: float = 0.01,
                 fixed_step: Optional[float] = None,
                 parent=None):
        super().__init__(parent)
        self._min_val = min_val
        self._max_val = max_val
        self._wheel_enabled = wheel_enabled
        self._wheel_frac = wheel_frac
        self._fixed_step = fixed_step
        self.setValidator(QDoubleValidator())
        self.setText(f"{value:.6g}")
        self.setFixedWidth(90)

    def float_value(self) -> float:
        try:
            return float(self.text())
        except ValueError:
            return 0.0

    def set_float(self, v: float):
        self.setText(f"{v:g}")

    def wheelEvent(self, ev):
        """Scroll wheel: fixed or relative step, trackpad-smooth, Shift = 10×."""
        if not self._wheel_enabled:
            ev.ignore()
            return
        delta = ev.angleDelta().y()
        if delta == 0:
            ev.ignore()
            return
        val  = self.float_value()
        mods = ev.modifiers()
        shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
        # Scale step proportionally to scroll amount so trackpad is smooth
        # (standard mouse notch = 120 units; trackpad delivers fractions)
        notch = delta / 120.0
        if self._fixed_step is not None:
            base = self._fixed_step * (10.0 if shift else 1.0)
        else:
            frac = self._wheel_frac * (10.0 if shift else 1.0)
            base = max(abs(val) * frac, 1e-6)
        val = float(np.clip(val + base * notch, self._min_val, self._max_val))
        self.set_float(val)
        self.editingFinished.emit()
        ev.accept()


# ===========================================================================
# PeakRowWidget — one peak's UI row
# ===========================================================================

class PeakRowWidget(QWidget):
    """Widget displaying controls for a single peak (shape + parameters).

    Emits ``changed`` whenever a value is edited.
    Emits ``remove_requested`` with its own index when the Remove button is clicked.
    """
    changed         = Signal()
    remove_requested = Signal(object)  # self

    # Column indices in the grid
    _COL_NAME  = 0
    _COL_VAL   = 1
    _COL_FIT   = 2
    _COL_LO    = 3
    _COL_HI    = 4

    def __init__(self, index: int, peak_dict: Dict, parent=None):
        super().__init__(parent)
        self._index = index
        self._limit_widgets: List[QWidget] = []  # Lo/Hi fields + header labels
        self._param_rows: Dict[str, dict] = {}   # pname → {val, fit, lo, hi widgets}
        self._show_limits: bool = True            # current limits-column visibility
        # The last fit's values for this peak at full precision, with their
        # 1σ uncertainties. They travel with the row (sorting, removing
        # other peaks) so a σ always stays with its own peak; they count only
        # while the displayed values are still the fitted ones.
        self._fit_values: Optional[Dict] = None
        self._fit_std: Dict[str, float] = {}
        self._setup_ui(peak_dict)

    # ── UI construction ──────────────────────────────────────────────────

    def _setup_ui(self, peak_dict: Dict):
        outer = QVBoxLayout(self)
        outer.setContentsMargins(2, 2, 2, 2)
        outer.setSpacing(2)

        # ── Header row: "Peak N" + shape combo + Remove button ────────────
        hdr = QHBoxLayout()
        hdr.setSpacing(4)
        color = _peak_color(self._index)
        lbl = QLabel(f"Peak {self._index + 1}")
        lbl.setStyleSheet(f"color:{color}; font-weight:bold;")
        hdr.addWidget(lbl)

        self._shape_combo = QComboBox()
        self._shape_combo.addItems(PEAK_SHAPES)
        shape = peak_dict.get("shape", "Gauss")
        self._shape_combo.setCurrentText(shape)
        self._shape_combo.currentTextChanged.connect(self._on_shape_changed)
        hdr.addWidget(self._shape_combo)

        hdr.addStretch()
        remove_btn = QPushButton("Remove")
        set_button_role(remove_btn, 'stop', 'small')
        remove_btn.setFixedHeight(20)
        remove_btn.setMaximumWidth(65)
        remove_btn.clicked.connect(lambda: self.remove_requested.emit(self))
        hdr.addWidget(remove_btn)
        outer.addLayout(hdr)

        # ── Parameter grid ────────────────────────────────────────────────
        self._grid = QGridLayout()
        self._grid.setHorizontalSpacing(4)
        self._grid.setVerticalSpacing(2)
        self._grid.setColumnMinimumWidth(self._COL_LO, 81)
        self._grid.setColumnMinimumWidth(self._COL_HI, 81)

        # Column headers (order: Name | Value | Fit? | Lo limit | Hi limit)
        for col, txt in [(self._COL_NAME, "Param"),
                         (self._COL_VAL,  "Value"),
                         (self._COL_FIT,  "Fit?"),
                         (self._COL_LO,   "Lo limit"),
                         (self._COL_HI,   "Hi limit")]:
            h = _label(txt, bold=True)
            self._grid.addWidget(h, 0, col)
            if col in (self._COL_LO, self._COL_HI):
                self._limit_widgets.append(h)

        outer.addLayout(self._grid)
        outer.addWidget(_hline())

        # Build rows for current shape
        self._build_param_rows(peak_dict)

    def _build_param_rows(self, peak_dict: Dict):
        """Create parameter rows from scratch for the current shape."""
        shape  = self._shape_combo.currentText()
        pnames = _PEAK_PARAM_NAMES.get(shape, [])

        # Clear old rows (keep header at row 0)
        for row_widgets in self._param_rows.values():
            for w in row_widgets.values():
                if hasattr(w, "setParent"):
                    w.setParent(None)
        self._limit_widgets = [w for w in self._limit_widgets if w.text() in ("Lo limit", "Hi limit", "Param", "Value", "Fit?")]
        self._param_rows = {}

        for row_i, pname in enumerate(pnames, start=1):
            pd = peak_dict.get(pname, {})
            if isinstance(pd, dict):
                val  = float(pd.get("value", _PARAM_DEFAULTS.get(pname, {}).get("value", 0.0)))
                fit  = bool(pd.get("fit", True))
                lo   = pd.get("lo")
                hi   = pd.get("hi")
            else:
                val, fit, lo, hi = float(pd), True, None, None

            name_lbl = _label(pname)
            # Q0 and FWHM: fixed 0.001 Å⁻¹ step (absolute, Shift×10).
            # A and eta: 1% relative step.
            _fixed = 0.001 if pname in ("Q0", "FWHM", "FWHM_L") else None
            _frac  = 0.01  if _fixed is None else 0.01
            val_fld  = _ValidatedField(
                val,
                min_val=_PEAK_PARAM_VAL_MIN.get(pname, -np.inf),
                max_val=_PEAK_PARAM_VAL_MAX.get(pname, np.inf),
                wheel_frac=_frac,
                fixed_step=_fixed,
            )
            val_fld.setFixedWidth(104)
            fit_chk  = QCheckBox()
            fit_chk.setChecked(fit)
            lo_fld   = _ValidatedField(lo if lo is not None else _PEAK_PARAM_LO_DEFAULTS.get(pname, -1e6),
                                       wheel_enabled=False)
            lo_fld.setFixedWidth(81)
            hi_fld   = _ValidatedField(hi if hi is not None else _PEAK_PARAM_HI_DEFAULTS.get(pname, 1e6),
                                       wheel_enabled=False)
            hi_fld.setFixedWidth(81)

            # Auto-expand limits when value is typed outside range
            _connect_limit_check(val_fld, lo_fld, hi_fld)

            # Connect change signals
            val_fld.editingFinished.connect(self.changed)
            fit_chk.stateChanged.connect(self.changed)
            lo_fld.editingFinished.connect(self.changed)
            hi_fld.editingFinished.connect(self.changed)

            self._grid.addWidget(name_lbl, row_i, self._COL_NAME)
            self._grid.addWidget(val_fld,  row_i, self._COL_VAL)
            self._grid.addWidget(fit_chk,  row_i, self._COL_FIT)
            self._grid.addWidget(lo_fld,   row_i, self._COL_LO)
            self._grid.addWidget(hi_fld,   row_i, self._COL_HI)

            self._limit_widgets.extend([lo_fld, hi_fld])
            self._param_rows[pname] = {
                "val": val_fld, "fit": fit_chk, "lo": lo_fld, "hi": hi_fld,
            }

        # Re-apply limits visibility to all freshly created widgets so that
        # rebuilding rows (e.g. after Fit) respects the current No-limits state.
        for w in self._limit_widgets:
            w.setVisible(self._show_limits)

    def _on_shape_changed(self, shape: str):
        """Rebuild parameter rows when shape changes; preserve A, Q0, FWHM."""
        old_dict = self.get_params()
        old_dict["shape"] = shape
        # Keep existing A/Q0/FWHM values
        self._build_param_rows(old_dict)
        self.changed.emit()

    # ── Public API ────────────────────────────────────────────────────────

    @property
    def index(self) -> int:
        return self._index

    def set_index(self, i: int):
        self._index = i
        # Update header label color
        for child in self.children():
            if isinstance(child, QHBoxLayout):
                for j in range(child.count()):
                    w = child.itemAt(j).widget()
                    if isinstance(w, QLabel) and w.text().startswith("Peak "):
                        w.setText(f"Peak {i + 1}")
                        w.setStyleSheet(f"color:{_peak_color(i)};font-weight:bold;")
                        break
                break

    def get_params(self) -> Dict:
        shape  = self._shape_combo.currentText()
        pnames = _PEAK_PARAM_NAMES.get(shape, [])
        d: Dict = {"shape": shape}
        for pname in pnames:
            if pname not in self._param_rows:
                continue
            row = self._param_rows[pname]
            lo_v = row["lo"].float_value()
            hi_v = row["hi"].float_value()
            d[pname] = {
                "value": row["val"].float_value(),
                "fit":   row["fit"].isChecked(),
                "lo":    lo_v,
                "hi":    hi_v,
            }
        return d

    def set_params(self, peak_dict: Dict):
        shape = peak_dict.get("shape", self._shape_combo.currentText())
        self._shape_combo.blockSignals(True)
        self._shape_combo.setCurrentText(shape)
        self._shape_combo.blockSignals(False)
        self._build_param_rows(peak_dict)

    def set_fit(self, peak_dict: Dict, std: Optional[Dict] = None):
        """Show a fitted peak and remember it, with its uncertainties, as this row's fit."""
        self.set_params(peak_dict)
        self._fit_values = copy.deepcopy(peak_dict)
        self._fit_std = {k: float(v) for k, v in (std or {}).items()}

    def clear_fit(self):
        """Forget this row's fit record (new data, or a fit that failed)."""
        self._fit_values = None
        self._fit_std = {}

    def fit_record(self) -> Optional[tuple]:
        """``(fitted peak dict, σ dict)`` while the row still shows its fit, else None.

        The fields show 6 significant figures, so a value counts as unchanged
        when it matches the fitted one to 1e-5 relative. A changed shape or
        value, a Revert, or a row added after the fit gives None.
        """
        fit = self._fit_values
        if fit is None:
            return None
        now = self.get_params()
        if now.get("shape") != fit.get("shape"):
            return None
        for pname in _PEAK_PARAM_NAMES.get(now["shape"], []):
            if pname not in now or pname not in fit:
                continue
            shown = float(now[pname]["value"])
            fitted = float(fit[pname]["value"])
            if not np.isclose(shown, fitted, rtol=1e-5, atol=1e-12):
                return None
        return copy.deepcopy(fit), dict(self._fit_std)

    def uncertainties(self) -> Dict[str, float]:
        """This peak's fitted σ values, or {} when the row no longer shows its fit."""
        rec = self.fit_record()
        return rec[1] if rec is not None else {}

    def set_q0(self, value: float):
        """Set the Q0 value field directly (used after pre-search)."""
        row = self._param_rows.get("Q0")
        if row:
            row["val"].set_float(float(value))

    def toggle_limits(self, show: bool):
        """Show/hide Lo and Hi columns (state is remembered for row rebuilds)."""
        self._show_limits = show
        for w in self._limit_widgets:
            w.setVisible(show)


def _read_nxcansas_wavelength(filepath: Optional[Path]) -> Optional[float]:
    """Best-effort read of incident wavelength (Å) from an NXcanSAS HDF5 file.

    Tries the canonical NXcanSAS path /entry/instrument/wavelength first, then
    a few common variants seen in real files. Returns None if nothing usable
    is found — callers must tolerate that (manual spinbox is the fallback).
    """
    if filepath is None:
        return None
    try:
        from pyirena.io.h5open import open_h5
    except ImportError:
        return None
    candidate_paths = [
        "/entry/instrument/wavelength",
        "/entry/instrument/monochromator/wavelength",
        "/entry/Metadata/wavelength",
    ]
    try:
        with open_h5(str(filepath), "r") as f:
            for path in candidate_paths:
                if path in f:
                    val = f[path][()]
                    if hasattr(val, "item"):
                        val = val.item()
                    val = float(val)
                    if val > 0:
                        return val
    except Exception:
        return None
    return None


def _read_nxcansas_distance_mm(filepath: Optional[Path]) -> Optional[float]:
    """Best-effort read of sample-to-detector distance (mm) from NXcanSAS.

    Tries common NXcanSAS / NeXus paths in priority order. Honours a `units`
    attribute on the dataset when present (m → ×1000 to mm). When units are
    missing, applies a heuristic: values < 50 are assumed to be metres
    (typical SAXS/WAXS distances in mm are ≥ ~30 mm), otherwise mm.
    Returns None if nothing usable is found.
    """
    if filepath is None:
        return None
    try:
        from pyirena.io.h5open import open_h5
    except ImportError:
        return None
    candidate_paths = [
        "/entry/instrument/detector/distance",
        "/entry/instrument/detector/sample_distance",
        "/entry/instrument/detector/SDD",
        "/entry/instrument/sas_detector/SDD",
        "/entry/instrument/sample_distance",
        "/entry/Metadata/detector_distance",
    ]
    try:
        with open_h5(str(filepath), "r") as f:
            for path in candidate_paths:
                if path not in f:
                    continue
                ds = f[path]
                val = ds[()]
                if hasattr(val, "item"):
                    val = val.item()
                val = float(val)
                if val <= 0:
                    continue
                units = ds.attrs.get("units")
                if isinstance(units, bytes):
                    units = units.decode("utf-8", errors="ignore")
                if units:
                    u = str(units).strip().lower()
                    if u in ("m", "meter", "metre", "meters", "metres"):
                        return val * 1000.0
                    if u in ("mm", "millimeter", "millimetre", "millimeters", "millimetres"):
                        return val
                    if u in ("cm", "centimeter", "centimetre"):
                        return val * 10.0
                # Unitless heuristic: small numbers ≈ metres, large ≈ mm
                return val * 1000.0 if val < 50.0 else val
    except Exception:
        return None
    return None


# ===========================================================================
# WAXSPeakFitGraphWindow
# ===========================================================================

class WAXSPeakFitGraphWindow(QWidget):
    """Two-panel LINEAR/LINEAR graph for WAXS peak fitting.

    Top panel: data scatter/line + total model (red) + per-peak overlays
               (coloured) + background (dashed grey).
    Bottom panel: normalised residuals with zero line.

    The ``add_peak_requested`` signal is emitted (with Q position) when the
    user selects "Add Peak at Q = …" from the right-click menu.
    """

    add_peak_requested           = Signal(float, float)  # Q position, I amplitude
    remove_nearest_peak_requested = Signal(float)        # Q position
    q_range_changed              = Signal(float, float)  # qmin, qmax from cursors

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("pyIrena – WAXS Peak Fit")
        self.setGeometry(120, 120, 900, 700)
        # No geometry persistence here: this is the panel's right-hand pane,
        # not a window (see gui/window_state.is_top_level).

        self._itx_technique = 'WAXSPeakFit'   # ITX export → root:WAXSPeakFit:<sample>
        self._itx_sample_label = None         # set by WAXSPeakFitPanel.set_data

        self.gl = pg.GraphicsLayoutWidget()
        self.gl.setBackground('w')

        # ── Top plot: data + model ────────────────────────────────────────
        self.main_plot = self.gl.addPlot(
            row=0, col=0,
            axisItems={'top': DSpacingAxisItem(orientation='top')},
        )
        self.main_plot.setLogMode(False, False)
        self.main_plot.setLabel('left',   'Intensity')
        self.main_plot.setLabel('bottom', 'Q  (Å⁻¹)')
        self.main_plot.getAxis('top').setLabel('d = 2π/Q  (Å)', **{'color': '#888', 'font-size': '9pt'})
        self.main_plot.getAxis('top').setTextPen('#888')
        self.main_plot.showGrid(x=True, y=True, alpha=0.3)
        self._legend = self.main_plot.addLegend(offset=(-10, 10), labelTextSize='13pt', labelTextColor='k')
        self._style_axes(self.main_plot)

        # ── Bottom plot: residuals ────────────────────────────────────────
        self.resid_plot = self.gl.addPlot(row=1, col=0)
        self.resid_plot.setLogMode(False, False)
        self.resid_plot.setLabel('left',   "Residuals r' (rescaled)")
        self.resid_plot.setLabel('bottom', 'Q  (Å⁻¹)')
        self.resid_plot.showGrid(x=True, y=True, alpha=0.3)
        self.resid_plot.setXLink(self.main_plot)
        self._style_axes(self.resid_plot)
        track_user_view(self.main_plot)
        track_user_view(self.resid_plot)
        self._zero_line = pg.InfiniteLine(
            pos=0, angle=0,
            pen=pg.mkPen('k', width=1, style=Qt.PenStyle.DashLine),
        )
        self.resid_plot.addItem(self._zero_line)

        # Height ratios 4:1
        ci = self.gl.ci
        ci.layout.setRowStretchFactor(0, 4)
        ci.layout.setRowStretchFactor(1, 1)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.gl)

        # ── Right-click: JPEG export + add-peak + display toggles ─────────
        self._add_jpeg_export(self.main_plot, "waxs_peakfit_main")
        self._add_jpeg_export(self.resid_plot, "waxs_peakfit_resid")
        self._last_right_click_q: Optional[float] = None
        self._setup_right_click_add_peak()
        self._setup_display_toggles()

        # ── Q-range cursors ───────────────────────────────────────────────
        _cursor_pen_lo = pg.mkPen('#3498db', width=2, style=Qt.PenStyle.DashLine)
        _cursor_pen_hi = pg.mkPen('#e74c3c', width=2, style=Qt.PenStyle.DashLine)
        self._cursor_qmin = pg.InfiniteLine(
            pos=0.1, angle=90, movable=True, pen=_cursor_pen_lo,
            label='Q_min', labelOpts={'position': 0.92, 'color': '#3498db',
                                      'fill': (240, 248, 255, 180)},
        )
        self._cursor_qmax = pg.InfiniteLine(
            pos=1.0, angle=90, movable=True, pen=_cursor_pen_hi,
            label='Q_max', labelOpts={'position': 0.92, 'color': '#e74c3c',
                                      'fill': (255, 245, 245, 180)},
        )
        self.main_plot.addItem(self._cursor_qmin)
        self.main_plot.addItem(self._cursor_qmax)
        self._cursor_qmin.sigPositionChanged.connect(self._on_cursor_moved)
        self._cursor_qmax.sigPositionChanged.connect(self._on_cursor_moved)

        # ── Data display state ────────────────────────────────────────────
        self._data_as_lines: bool = False
        self._show_error_bars: bool = True
        self._dI_stored: Optional[np.ndarray] = None  # saved for error bar rebuild

        # ── Data item (added/removed when data is loaded) ─────────────────
        self._data_item:  Optional[pg.PlotDataItem] = None
        self._err_item:   Optional[pg.PlotDataItem] = None

        # ── Persistent overlay items — created once, updated via setData() ─
        # Keeping items permanently in the scene and calling setData() is
        # significantly faster than removing and re-adding PlotDataItems on
        # every model redraw, because it avoids scene-graph layout passes.
        _ex: np.ndarray = np.array([], dtype=float)
        _ey: np.ndarray = np.array([], dtype=float)
        self._model_item: pg.PlotDataItem = self.main_plot.plot(
            _ex, _ey, pen=pg.mkPen('#e74c3c', width=2),
        )
        self._bg_item: pg.PlotDataItem = self.main_plot.plot(
            _ex, _ey,
            pen=pg.mkPen('#7f8c8d', width=1.5, style=Qt.PenStyle.DashLine),
        )
        self._resid_item: pg.PlotDataItem = self.resid_plot.plot(
            _ex, _ey,
            pen=None, symbol='o', symbolSize=3,
            symbolPen=pg.mkPen('#7f8c8d', width=1),
            symbolBrush=pg.mkBrush('#7f8c8d'),
        )
        # Peak item pool — grows on demand; excess slots hidden via setData([])
        self._peak_items:       List[pg.PlotDataItem] = []
        self._peak_label_items: List[pg.TextItem]     = []

        # Diffraction-lines overlay item pools
        self._diff_stick_items: List[pg.PlotDataItem] = []
        self._diff_label_items: List[pg.TextItem]     = []

    # ── Internal helpers ─────────────────────────────────────────────────

    @staticmethod
    def _style_axes(plot: pg.PlotItem):
        for side in ('left', 'bottom'):
            ax = plot.getAxis(side)
            ax.setPen(pg.mkPen('k'))
            ax.setTextPen(pg.mkPen('k'))
            ax.enableAutoSIPrefix(False)

    def _add_jpeg_export(self, plot: pg.PlotItem, stem: str):
        """Attach the shared export menu (clipboard, image, curve CSV, ITX)."""
        attach_plot_export(plot, self, stem, window=getattr(self, 'gl', None))

    # ── Cursor helpers ────────────────────────────────────────────────────

    def _on_cursor_moved(self):
        qmin = float(self._cursor_qmin.value())
        qmax = float(self._cursor_qmax.value())
        self.q_range_changed.emit(min(qmin, qmax), max(qmin, qmax))

    def get_q_range(self) -> tuple:
        """Return (qmin, qmax) from cursor positions."""
        qmin = float(self._cursor_qmin.value())
        qmax = float(self._cursor_qmax.value())
        return min(qmin, qmax), max(qmin, qmax)

    def set_q_range(self, qmin: float, qmax: float):
        """Move cursors to given Q range."""
        self._cursor_qmin.setValue(min(qmin, qmax))
        self._cursor_qmax.setValue(max(qmin, qmax))

    def _setup_right_click_add_peak(self):
        """Add peak-management entries to the ViewBox right-click menu.

        Intercepts ``raiseContextMenu`` (called just before the menu is
        shown) to capture the exact click position and update action labels.
        """
        vb = self.main_plot.getViewBox()
        vb.menu.addSeparator()
        self._add_peak_action    = vb.menu.addAction("Add Peak at Q = ?")
        self._rm_peak_action     = vb.menu.addAction("Remove Nearest Peak")
        self._last_click_pos     = (0.1, 1.0)   # (Q, I) updated on each right-click

        # Triggered: read stored position (set by the patched raiseContextMenu)
        self._add_peak_action.triggered.connect(
            lambda: self.add_peak_requested.emit(*self._last_click_pos)
        )
        self._rm_peak_action.triggered.connect(
            lambda: self.remove_nearest_peak_requested.emit(self._last_click_pos[0])
        )

        # Patch raiseContextMenu so we capture position BEFORE the menu is shown
        _orig_raise = vb.raiseContextMenu

        def _patched_raise(ev):
            pos = vb.mapToView(ev.pos())
            q   = float(pos.x())
            I   = float(pos.y())
            self._last_click_pos = (q, I)
            self._add_peak_action.setText(f"Add Peak at Q = {q:.4f} Å⁻¹")
            _orig_raise(ev)

        vb.raiseContextMenu = _patched_raise

    def _setup_display_toggles(self):
        """Add data-display toggle actions to the main plot right-click menu."""
        vb = self.main_plot.getViewBox()
        vb.menu.addSeparator()
        self._data_mode_action = vb.menu.addAction("Show data as line")
        self._errbar_action    = vb.menu.addAction("Hide error bars")
        self._data_mode_action.triggered.connect(self._toggle_data_mode)
        self._errbar_action.triggered.connect(self._toggle_error_bars)

    def _toggle_data_mode(self):
        """Switch data display between scatter points and connected line."""
        self._data_as_lines = not self._data_as_lines
        if self._data_item is not None:
            if self._data_as_lines:
                self._data_item.setData(
                    pen=pg.mkPen('#2c3e50', width=1.5),
                    symbol=None,
                )
                self._data_mode_action.setText("Show data as points")
            else:
                self._data_item.setData(
                    pen=None, symbol='o', symbolSize=4,
                    symbolPen=pg.mkPen('#2c3e50', width=1),
                    symbolBrush=pg.mkBrush('#2c3e50'),
                )
                self._data_mode_action.setText("Show data as line")

    def _toggle_error_bars(self):
        """Show or hide error bar lines."""
        self._show_error_bars = not self._show_error_bars
        if self._err_item is not None:
            self._err_item.setVisible(self._show_error_bars)
        self._errbar_action.setText(
            "Hide error bars" if self._show_error_bars else "Show error bars"
        )

    # ── Plot API ─────────────────────────────────────────────────────────

    def _clear_overlay_data(self):
        """Clear all overlay curves without removing items from the scene graph."""
        _ex: np.ndarray = np.array([], dtype=float)
        _ey: np.ndarray = np.array([], dtype=float)
        self._model_item.setData(_ex, _ey)
        self._bg_item.setData(_ex, _ey)
        for item in self._peak_items:
            item.setData(_ex, _ey)
        for lbl in self._peak_label_items:
            lbl.setVisible(False)

    @staticmethod
    def _make_errbar_data(q: np.ndarray, I: np.ndarray,
                          dI: np.ndarray) -> tuple:
        """Build NaN-segmented vertical error bar arrays for linear/linear scale."""
        n = len(q)
        xs = np.empty(3 * n)
        ys = np.empty(3 * n)
        xs[0::3] = q
        xs[1::3] = q
        xs[2::3] = np.nan
        ys[0::3] = I - dI
        ys[1::3] = I + dI
        ys[2::3] = np.nan
        return xs, ys

    def _set_range_limits(self, q: np.ndarray, I: np.ndarray) -> None:
        """Set hard zoom/pan limits rounded to the nearest power of 10.

        For LINEAR/LINEAR axes the limits are physical values (Å⁻¹ and counts),
        not log10.  Called once from plot_data() when new data is loaded.

        X: decade below q_min to decade above q_max.
        Y main: 0 (or decade-rounded negative minimum) to decade above I_max.
        Y residuals: ±10 initially; updated to ±decade(r_max) after each fit.
        """
        q_ = np.asarray(q, float)
        I_ = np.asarray(I, float)

        # ── X limits ──────────────────────────────────────────────────────
        valid_q = q_[(q_ > 0) & np.isfinite(q_)]
        if len(valid_q) >= 2:
            x_min_lim = 10.0 ** np.floor(np.log10(float(valid_q.min())))
            x_max_lim = 10.0 ** np.ceil( np.log10(float(valid_q.max())))
            self.main_plot.getViewBox().setLimits(xMin=x_min_lim, xMax=x_max_lim)

        # ── Y limits (main plot) ───────────────────────────────────────────
        valid_I = I_[np.isfinite(I_)]
        if len(valid_I) >= 2:
            I_max = float(valid_I.max())
            I_min = float(valid_I.min())
            y_max_lim = (10.0 ** np.ceil(np.log10(I_max))
                         if I_max > 0 else 1.0)
            y_min_lim = (-(10.0 ** np.ceil(np.log10(abs(I_min))))
                         if I_min < 0 else -0.01 * I_max)
            self.main_plot.getViewBox().setLimits(yMin=y_min_lim, yMax=y_max_lim)
            # Initial visible range: data fills the plot vertically
            self.main_plot.setYRange(y_min_lim, I_max * 1.05, padding=0)

        # ── Y limits (residuals) — fixed ±10 until first fit ──────────────
        self.resid_plot.getViewBox().setLimits(yMin=-10.0, yMax=10.0)

    def plot_data(self, q: np.ndarray, I: np.ndarray, dI: Optional[np.ndarray] = None,
                  label: str = "Data"):
        """Plot raw data (scatter) and optional error bars."""
        reset_user_view(self.main_plot, self.resid_plot)   # new data → full view
        if self._data_item is not None:
            self.main_plot.removeItem(self._data_item)
        if self._err_item is not None:
            self.main_plot.removeItem(self._err_item)
            self._err_item = None
        q_, I_ = np.asarray(q, float), np.asarray(I, float)
        mask = np.isfinite(q_) & np.isfinite(I_)
        self._data_item = self.main_plot.plot(
            q_[mask], I_[mask],
            pen=None, symbol='o', symbolSize=4,
            symbolPen=pg.mkPen('#2c3e50', width=1),
            symbolBrush=pg.mkBrush('#2c3e50'),
            name=label,
        )
        # Uncertainties for CSV/ITX export, masked to match the plotted points.
        if dI is not None:
            tag_curve_uncertainty(self._data_item,
                                  np.asarray(dI, dtype=float)[mask])
        # Error bars (thin gray vertical segments, NaN-separated)
        if dI is not None:
            dI_ = np.asarray(dI, float)
            em = mask & np.isfinite(dI_) & (dI_ > 0)
            if em.any():
                self._dI_stored = dI_
                ex, ey = self._make_errbar_data(q_[em], I_[em], dI_[em])
                self._err_item = self.main_plot.plot(
                    ex, ey,
                    pen=pg.mkPen('#7f8c8d', width=0.8),
                    connect='finite',
                )
                self._err_item.setVisible(self._show_error_bars)
        # Style the legend entry: bold, larger, dark
        try:
            for _, lbl_item in self._legend.items:
                f = QFont()
                f.setPointSize(13)
                f.setBold(True)
                f.setWeight(QFont.Weight.Black)
                lbl_item.item.setFont(f)
                lbl_item.item.setDefaultTextColor(pg.mkColor('#1a1a2e'))
        except Exception:
            log.debug("suppressed exception", exc_info=True)
        # Set x-range and cursor positions to data range
        qv = q_[mask & (q_ > 0)]
        if len(qv) >= 2:
            self.main_plot.setXRange(float(qv.min()), float(qv.max()), padding=0.02)
            self.set_q_range(float(qv.min()), float(qv.max()))
            self.q_range_changed.emit(float(qv.min()), float(qv.max()))
        # Set decade-rounded hard limits so zoom/pan cannot stray far from data
        self._set_range_limits(q_, I_)

    def plot_model(
        self,
        q: np.ndarray,
        I_model: np.ndarray,
        I_bg: Optional[np.ndarray],
        peak_curves: List[Dict],
    ):
        """Overlay model, background, and per-peak curves via setData() (no add/remove)."""
        _ex: np.ndarray = np.array([], dtype=float)
        _ey: np.ndarray = np.array([], dtype=float)
        q_ = np.asarray(q, float)
        mask = np.isfinite(q_)

        # Total model (red)
        if I_model is not None:
            Im = np.asarray(I_model, float)
            self._model_item.setData(q_[mask], Im[mask])
        else:
            self._model_item.setData(_ex, _ey)

        # Background (dashed grey)
        if I_bg is not None:
            Ib = np.asarray(I_bg, float)
            self._bg_item.setData(q_[mask], Ib[mask])
        else:
            self._bg_item.setData(_ex, _ey)

        # Per-peak curves + number labels — grow pool on demand
        n_peaks = len(peak_curves)
        while len(self._peak_items) < n_peaks:
            idx = len(self._peak_items)
            col = _peak_color(idx)
            item = self.main_plot.plot(_ex, _ey, pen=pg.mkPen(col, width=1.5))
            lbl = pg.TextItem(text='', color=col, anchor=(0.5, 1.2))
            f = QFont()
            f.setBold(True)
            f.setPointSize(20)
            lbl.setFont(f)
            self.main_plot.addItem(lbl)
            self._peak_items.append(item)
            self._peak_label_items.append(lbl)

        for i, pc in enumerate(peak_curves):
            item = self._peak_items[i]
            lbl  = self._peak_label_items[i]
            col  = _peak_color(i)
            item.setPen(pg.mkPen(col, width=1.5))  # colour may shift if peaks reordered
            qp = pc.get("q")
            Ip = pc.get("I")
            if qp is None or Ip is None:
                item.setData(_ex, _ey)
                lbl.setVisible(False)
                continue
            qp_, Ip_ = np.asarray(qp, float), np.asarray(Ip, float)
            pm = np.isfinite(qp_) & np.isfinite(Ip_)
            item.setData(qp_[pm], Ip_[pm])
            if pm.any():
                top_idx = int(np.argmax(Ip_[pm]))
                lbl.setText(str(i + 1))
                lbl.setColor(col)
                lbl.setPos(float(qp_[pm][top_idx]), float(Ip_[pm][top_idx]))
                lbl.setVisible(True)
            else:
                lbl.setVisible(False)

        # Hide excess pool slots
        for i in range(n_peaks, len(self._peak_items)):
            self._peak_items[i].setData(_ex, _ey)
            self._peak_label_items[i].setVisible(False)

    def plot_residuals(self, q: np.ndarray, residuals: np.ndarray):
        """Plot normalised residuals and update y-axis zoom limits."""
        q_  = np.asarray(q, float)
        res = np.asarray(residuals, float)
        mask = np.isfinite(q_) & np.isfinite(res)
        self._resid_item.setData(q_[mask], res[mask])
        # Update y limits and initial view from actual residual spread
        valid_r = res[mask]
        if len(valid_r) >= 3:
            r_max = float(np.percentile(np.abs(valid_r), 99))
            r_lim = (10.0 ** np.ceil(np.log10(r_max))) if r_max > 0 else 1.0
            self.resid_plot.getViewBox().setLimits(yMin=-r_lim, yMax=r_lim)
            if not user_view_active(self.resid_plot):
                view_r = max(r_max * 1.5, 0.5)
                self.resid_plot.setYRange(-view_r, view_r, padding=0)

    # ── Diffraction lines (CIF stick patterns) ───────────────────────────

    def _data_peak_in(self, q_lo: float, q_hi: float) -> float:
        """Return max intensity in [q_lo, q_hi] from the loaded data, or NaN."""
        if self._data_item is None:
            return float('nan')
        try:
            xd, yd = self._data_item.getData()
        except Exception:
            return float('nan')
        if xd is None or yd is None or len(xd) == 0:
            return float('nan')
        m = np.isfinite(xd) & np.isfinite(yd) & (xd >= q_lo) & (xd <= q_hi)
        if not m.any():
            # Fall back to global max if the pattern's Q range doesn't intersect the data
            m = np.isfinite(yd)
            if not m.any():
                return float('nan')
        return float(np.max(yd[m]))

    def set_diffraction_lines(self, patterns: list) -> None:
        """Render theoretical diffraction stick patterns on the main plot.

        Parameters
        ----------
        patterns
            List of dicts: ``{pattern, color, scale, show_hkl, name}`` where
            ``pattern`` is a :class:`pyirena.core.diffraction_lines.DiffractionPattern`.
            Pass an empty list to hide all sticks.
        """
        from pyirena.core.diffraction_lines import hkl_label

        # Hide previous labels (we'll rebuild what we need)
        for lbl in self._diff_label_items:
            lbl.setVisible(False)

        # Grow stick-item pool to required size
        n_needed = len(patterns)
        while len(self._diff_stick_items) < n_needed:
            item = self.main_plot.plot(
                np.array([], dtype=float),
                np.array([], dtype=float),
                pen=pg.mkPen('#2980b9', width=2),
                connect='finite',
            )
            self._diff_stick_items.append(item)

        # Hide leftover stick items from previous calls
        _ex: np.ndarray = np.array([], dtype=float)
        _ey: np.ndarray = np.array([], dtype=float)
        for i in range(n_needed, len(self._diff_stick_items)):
            self._diff_stick_items[i].setData(_ex, _ey)

        if n_needed == 0:
            return

        label_idx = 0
        for i, p in enumerate(patterns):
            pat = p["pattern"]
            color = p.get("color", "#2980b9")
            user_scale = float(p.get("scale", 1.0))
            show_hkl = bool(p.get("show_hkl", False))

            # q_display = pattern.q shifted for any sample-to-detector
            # distance correction set in the Diffraction Lines tab. Falls
            # back to raw Bragg Q for legacy callers / robustness.
            q_arr = np.asarray(p.get("q_display", pat.q), float)
            i_arr = np.asarray(pat.intensity, float)
            if q_arr.size == 0:
                self._diff_stick_items[i].setData(_ex, _ey)
                continue

            # Auto-scale to data peak in the pattern's Q span
            data_peak = self._data_peak_in(float(q_arr.min()), float(q_arr.max()))
            if not np.isfinite(data_peak) or data_peak <= 0:
                # Fall back to a sensible scale so sticks are still visible
                data_peak = 1.0
            heights = i_arr * data_peak * user_scale

            # NaN-separated vertical segments: bottom (y=0), top (y=h), gap
            n = q_arr.size
            xs = np.empty(3 * n)
            ys = np.empty(3 * n)
            xs[0::3] = q_arr
            xs[1::3] = q_arr
            xs[2::3] = np.nan
            ys[0::3] = 0.0
            ys[1::3] = heights
            ys[2::3] = np.nan

            self._diff_stick_items[i].setData(
                xs, ys,
                pen=pg.mkPen(color, width=2),
                connect='finite',
            )
            self._diff_stick_items[i].setZValue(5)   # under data (10) but over background

            if not show_hkl:
                continue

            # Add hkl labels for the strongest reflections only (avoid clutter)
            # Threshold: 5% of pattern max
            label_mask = i_arr >= 0.05
            for j in np.where(label_mask)[0]:
                # Reuse pool of TextItems
                if label_idx >= len(self._diff_label_items):
                    txt = pg.TextItem(anchor=(0.5, 1.0), color=color)
                    self.main_plot.addItem(txt)
                    self._diff_label_items.append(txt)
                txt = self._diff_label_items[label_idx]
                txt.setText(hkl_label(pat.hkl[j]), color=color)
                txt.setPos(float(q_arr[j]), float(heights[j]))
                txt.setVisible(True)
                label_idx += 1

    def clear_all(self):
        """Reset graph without calling plot.clear() — preserves persistent items."""
        if self._data_item is not None:
            self.main_plot.removeItem(self._data_item)
            self._data_item = None
        if self._err_item is not None:
            self.main_plot.removeItem(self._err_item)
            self._err_item = None
        self._dI_stored = None
        self._legend.clear()
        self._clear_overlay_data()
        # Also hide diffraction stick overlays
        _ex: np.ndarray = np.array([], dtype=float)
        _ey: np.ndarray = np.array([], dtype=float)
        for item in self._diff_stick_items:
            item.setData(_ex, _ey)
        for lbl in self._diff_label_items:
            lbl.setVisible(False)
        self._resid_item.setData(_ex, _ey)


# ===========================================================================
# _FixLimitsDialog — fraction-based limit setter
# ===========================================================================

class _FixLimitsDialog(QDialog):
    """Dialog for setting ±fraction limits on all fit parameters."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Fix Limits — Fractions")
        self.setFixedWidth(340)
        layout = QGridLayout(self)
        layout.setHorizontalSpacing(8)
        layout.setVerticalSpacing(4)

        layout.addWidget(_label("Parameter", bold=True), 0, 0)
        layout.addWidget(_label("±Fraction", bold=True), 0, 1)
        layout.addWidget(_label("Example at val=1.0", bold=True), 0, 2)

        _params = [
            ("Q0  (position)",  "Q0",    0.05),
            ("FWHM  (width)",   "FWHM",  0.10),
            ("A  (amplitude)",  "A",     0.50),
            ("Other params",    "other", 0.30),
        ]
        self._spins: Dict[str, QDoubleSpinBox] = {}
        for row, (label, key, default) in enumerate(_params, start=1):
            layout.addWidget(_label(label), row, 0)
            sp = QDoubleSpinBox()
            sp.setRange(0.001, 10.0)
            sp.setDecimals(3)
            sp.setSingleStep(0.01)
            sp.setValue(default)
            sp.setFixedWidth(80)
            layout.addWidget(sp, row, 1)
            example_lbl = QLabel(f"[{1-default:.2f}, {1+default:.2f}]")
            example_lbl.setStyleSheet("color:#777;font-size:9pt;")
            sp.valueChanged.connect(
                lambda v, lbl=example_lbl: lbl.setText(f"[{1-v:.2f}, {1+v:.2f}]")
            )
            layout.addWidget(example_lbl, row, 2)
            self._spins[key] = sp

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons, len(_params) + 1, 0, 1, 3)

    def get_fracs(self) -> Dict[str, float]:
        return {k: sp.value() for k, sp in self._spins.items()}


# ===========================================================================
# WAXSPeakFitPanel — main panel
# ===========================================================================

class WAXSPeakFitPanel(SeriesHostMixin, QWidget):
    # Series drawer (gui/series/). A series always refits with the current
    # peaks: set_data skips the stored-peak restore while the drawer loads
    # (decision Q5, planning/series-walker/README.md §7).
    _series_tool_key = "waxs_peakfit"
    _series_fit_method = "_run_fit"
    _series_store_method = "_store_in_file"
    _series_result_attr = "_last_fit_result"

    """Main WAXS Peak-Fitting GUI: left controls + right graph."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("pyIrena – WAXS Peak Fit")
        self.setMinimumSize(1000, 860)
        self.resize(1200, 1020)

        # ── Application state ─────────────────────────────────────────────
        from pyirena.state.state_manager import StateManager
        self._state_mgr = StateManager()

        # ── Working data ──────────────────────────────────────────────────
        self._q:   Optional[np.ndarray] = None
        self._I:   Optional[np.ndarray] = None
        self._dI:  Optional[np.ndarray] = None
        self._filepath: Optional[Path]  = None
        self._is_nxcansas: bool         = False

        self._pre_fit_bg_params: Optional[Dict] = None   # for Revert
        self._pre_fit_peaks:     Optional[List] = None
        self._result_annotation: Optional[pg.TextItem] = None
        self._last_fit_result:   Optional[Dict] = None   # for std propagation to file
        self._last_fit_context:  Optional[Dict] = None   # data/range the last fit used
        # Q range from saved state / Load Setup applied while no data were
        # loaded; the next set_data uses it (clamped) instead of the full range.
        self._pending_q_range: Optional[tuple] = None

        # ── Graph window (embedded on right side) ─────────────────────────
        self._graph = WAXSPeakFitGraphWindow()
        self._graph.add_peak_requested.connect(self._add_peak_at_q)
        self._graph.remove_nearest_peak_requested.connect(self._remove_nearest_peak)
        self._graph.q_range_changed.connect(self._on_q_range_changed)

        # ── Debounce timer for auto-recalculation (wheel events) ──────────
        self._debounce_timer = QTimer(self)
        self._debounce_timer.setSingleShot(True)
        self._debounce_timer.setInterval(10)
        self._debounce_timer.timeout.connect(self._graph_model)

        # ── Build layout ──────────────────────────────────────────────────
        splitter = QSplitter(Qt.Orientation.Horizontal, self)
        splitter.setChildrenCollapsible(False)

        # Existing peak-fit controls live in their own tab
        self._peakfit_tab = QWidget()
        self._left_layout = QVBoxLayout(self._peakfit_tab)
        self._left_layout.setContentsMargins(4, 4, 4, 4)
        self._left_layout.setSpacing(4)
        self._build_left_panel()

        # New diffraction-lines tab
        from pyirena.gui.diffraction_lines_panel import DiffractionLinesPanel
        self._diffraction_panel = DiffractionLinesPanel(self._state_mgr)
        self._diffraction_panel.patterns_changed.connect(
            self._graph.set_diffraction_lines
        )

        left_tabs = QTabWidget()
        left_tabs.setFixedWidth(440)
        left_tabs.setMaximumWidth(440)
        left_tabs.addTab(self._peakfit_tab, "WAXS Peak Fit")
        left_tabs.addTab(self._diffraction_panel, "Diffraction Lines")

        splitter.addWidget(left_tabs)
        splitter.addWidget(self._graph)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)

        root = QVBoxLayout(self)
        root.setContentsMargins(4, 4, 4, 4)
        root.addWidget(splitter)

        # The fit runs on a worker thread (issue #38).
        self._jobs = FitJobRunner(self, lock=[
            self._fit_btn, self._find_btn, self._graph_btn,
            self._fix_limits_btn, self._revert_btn,
        ])
        # Open / drag-and-drop stay off while a job runs, and a job that
        # finishes after new data arrived is dropped (review #26).
        self._jobs.add_lock(self.data_loader)

        # ── Apply saved state ─────────────────────────────────────────────
        self.load_state()

        # Reopen where the user left it (Shift while opening = defaults).
        install_window_state(self, 'waxs_peakfit_panel',
                             splitters={'main': splitter})
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)
        # Series drawer (hidden until its button on the loader row is pressed).
        attach_series_drawer(self, splitter)

    # ===========================================================================
    # Left panel construction
    # ===========================================================================

    def _build_left_panel(self):
        ll = self._left_layout

        # ── Title + Help ──────────────────────────────────────────────────
        title_row = QHBoxLayout()
        title_lbl = _label("WAXS Peak Fit", bold=True, size=12)
        title_lbl.setStyleSheet(
            "background:#2c3e50;color:white;padding:4px 6px;border-radius:3px;"
        )
        title_row.addWidget(title_lbl)
        title_row.addStretch()
        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("waxs_peakfit")))
        )
        title_row.addWidget(self._help_btn)
        ll.addLayout(title_row)

        # ── Data file loader ──────────────────────────────────────────────
        self.data_loader = DataFileLoaderRow(state_manager=self._state_mgr)
        self.data_loader.data_loaded.connect(self._on_loader_data_loaded)
        ll.addWidget(self.data_loader)

        # ── Q fit range + No limits ───────────────────────────────────────
        qr_row = QHBoxLayout()
        qr_row.addWidget(_label("Fit Q range:"))
        self._qmin_label = QLabel("–")
        self._qmin_label.setStyleSheet("color:#3498db;")
        self._qmax_label = QLabel("–")
        self._qmax_label.setStyleSheet("color:#e74c3c;")
        qr_row.addWidget(self._qmin_label)
        qr_row.addWidget(_label("–"))
        qr_row.addWidget(self._qmax_label)
        qr_row.addWidget(_label("Å⁻¹"))
        qr_row.addStretch()
        self._no_limits_chk = QCheckBox("No limits?")
        self._no_limits_chk.stateChanged.connect(self._on_no_limits_toggled)
        qr_row.addWidget(self._no_limits_chk)
        ll.addLayout(qr_row)

        # ── Background section ────────────────────────────────────────────
        bg_box = QGroupBox("Background")
        bg_layout = QVBoxLayout(bg_box)
        bg_layout.setSpacing(2)

        bg_shape_row = QHBoxLayout()
        bg_shape_row.addWidget(_label("Shape:"))
        self._bg_combo = QComboBox()
        self._bg_combo.addItems(BG_SHAPES)
        self._bg_combo.currentTextChanged.connect(self._on_bg_shape_changed)
        bg_shape_row.addWidget(self._bg_combo)
        bg_shape_row.addStretch()
        bg_layout.addLayout(bg_shape_row)

        self._bg_grid = QGridLayout()
        self._bg_grid.setHorizontalSpacing(4)
        self._bg_grid.setVerticalSpacing(2)
        bg_layout.addLayout(self._bg_grid)
        self._bg_param_rows: Dict[str, dict] = {}
        self._bg_limit_widgets: List[QWidget] = []
        ll.addWidget(bg_box)

        # ── Peak finding section ──────────────────────────────────────────
        pf_box = QGroupBox("Peak Finding")
        pf_layout = QGridLayout(pf_box)
        pf_layout.setHorizontalSpacing(6)
        pf_layout.setVerticalSpacing(2)

        def _dspin(val, lo, hi, dec=4, step=0.001):
            s = QDoubleSpinBox()
            s.setRange(lo, hi)
            s.setDecimals(dec)
            s.setSingleStep(step)
            s.setValue(val)
            s.setFixedWidth(90)
            return s

        self._pf_prom  = _dspin(0.05,  0.0,  1.0, dec=3, step=0.01)
        self._pf_minfwhm = _dspin(0.001, 0.0, 10.0, dec=4, step=0.0005)
        self._pf_maxfwhm = _dspin(0.5,  0.001,100.0,dec=3, step=0.05)
        self._pf_mindist = _dspin(0.005, 0.0, 10.0, dec=4, step=0.001)
        self._pf_sgwin  = _dspin(15.0,  1.0, 80.0, dec=1, step=1.0)

        rows = [
            ("Min. Prominence (frac.)", self._pf_prom),
            ("Min. FWHM (Å⁻¹)",        self._pf_minfwhm),
            ("Max. FWHM (Å⁻¹)",        self._pf_maxfwhm),
            ("Min. Distance (Å⁻¹)",     self._pf_mindist),
            ("BG smooth window (%)",    self._pf_sgwin),
        ]
        for i, (lbl_txt, widget) in enumerate(rows):
            pf_layout.addWidget(_label(lbl_txt), i, 0)
            pf_layout.addWidget(widget, i, 1)

        self._find_btn = QPushButton("Find Peaks")
        set_button_role(self._find_btn, 'tool')
        self._find_btn.setMinimumHeight(28)
        self._find_btn.setToolTip(
            "Automatically locate peaks in the data using the threshold and width settings above.\n"
            "Found peaks are added to the peak list and shown on the graph."
        )
        self._find_btn.clicked.connect(self._find_peaks)
        pf_layout.addWidget(self._find_btn, len(rows), 0, 1, 2)
        ll.addWidget(pf_box)

        # ── Peaks scroll area ─────────────────────────────────────────────
        peaks_outer = QGroupBox("Peaks")
        peaks_outer_layout = QVBoxLayout(peaks_outer)
        peaks_outer_layout.setSpacing(2)

        # "Sort by Q" button sits at the top-right of the groupbox content area.
        # "Add peak" and "Remove peak" are available via right-click on the graph.
        peaks_hdr = QHBoxLayout()
        peaks_hdr.addStretch()
        sort_btn = QPushButton("Sort by Q")
        set_button_role(sort_btn, 'tool')
        sort_btn.setFixedSize(82, 20)
        sort_btn.setToolTip("Sort all peaks in the list by ascending Q₀ position.")
        sort_btn.clicked.connect(self._sort_peaks_by_q)
        peaks_hdr.addWidget(sort_btn)
        peaks_outer_layout.addLayout(peaks_hdr)

        self._peaks_scroll = QScrollArea()
        self._peaks_scroll.setWidgetResizable(True)
        self._peaks_scroll.setMinimumHeight(180)
        self._peaks_container = QWidget()
        self._peaks_vbox = QVBoxLayout(self._peaks_container)
        self._peaks_vbox.setSpacing(4)
        self._peaks_vbox.setContentsMargins(2, 2, 2, 2)
        self._peaks_vbox.addStretch()
        self._peaks_scroll.setWidget(self._peaks_container)
        peaks_outer_layout.addWidget(self._peaks_scroll)

        hint_lbl = _label("Right-click graph to add / remove peaks")
        hint_lbl.setStyleSheet("color: #777777; font-style: italic; font-size: 10px;")
        peaks_outer_layout.addWidget(hint_lbl)

        ll.addWidget(peaks_outer)

        # ── Fit controls: Graph Model | Fit | ··· | Fix Limits ────────────
        # Revert and Reset live in the standard output section below — matches
        # the shared template used by the other fit panels. Fit is large (as
        # in Unified, Sizes, Simple Fits) and sits next to Graph Model, with
        # the stretch between it and Fix Limits so the two are hard to confuse.
        fit_row = QHBoxLayout()
        self._graph_btn = QPushButton("Graph Model")
        set_button_role(self._graph_btn, 'graph')
        self._graph_btn.setMinimumHeight(28)
        self._graph_btn.setMaximumWidth(120)
        self._graph_btn.setToolTip(
            "Compute and display the current peak model without fitting.\n"
            "Use this to preview the model before running a fit."
        )
        self._graph_btn.clicked.connect(self._graph_model)
        fit_row.addWidget(self._graph_btn)
        fit_row.addSpacing(8)

        self._fit_btn = QPushButton("Fit")
        set_button_role(self._fit_btn, 'primary', size='large')
        self._fit_btn.setMinimumHeight(32)
        self._fit_btn.setMinimumWidth(120)
        self._fit_btn.setMaximumWidth(160)
        self._fit_btn.setToolTip(
            "Fit all active peaks to the data within the Q range.\n"
            "Checked parameters per peak are varied; unchecked are held fixed."
        )
        self._fit_btn.clicked.connect(self._run_fit)
        fit_row.addWidget(self._fit_btn)
        fit_row.addStretch()

        self._fix_limits_btn = QPushButton("Fix Limits")
        set_button_role(self._fix_limits_btn, 'helper')
        self._fix_limits_btn.setMinimumHeight(28)
        self._fix_limits_btn.setMaximumWidth(120)
        self._fix_limits_btn.setToolTip(
            "Set all fit limits to ±5× the current peak parameter values.\n"
            "Convenient starting point before running a constrained fit."
        )
        self._fix_limits_btn.clicked.connect(self._fix_limits)
        fit_row.addWidget(self._fix_limits_btn)
        ll.addLayout(fit_row)

        # ── Weighting mode ────────────────────────────────────────────────
        wt_row = QHBoxLayout()
        wt_row.addWidget(_label("Weighting:"))
        self._weight_combo = QComboBox()
        self._weight_combo.addItems([
            "1/σ²  (standard)",
            "Equal  (σ = 1)",
            "Relative  (σ = dI/I)",
        ])
        self._weight_combo.setCurrentIndex(1)  # default: Equal
        self._weight_combo.setToolTip(
            "standard — use measured uncertainties (σ)\n"
            "equal    — all points weighted equally\n"
            "relative — weight by dI/I (emphasises peaks)"
        )
        wt_row.addWidget(self._weight_combo)
        ll.addLayout(wt_row)

        # ── Q0 pre-search ─────────────────────────────────────────────────
        ps_box = QGroupBox("Q₀ pre-search")
        ps_box.setToolTip(
            "Run before the main Fit to find better Q0 starting values.\n"
            "Useful for narrow peaks whose centres have drifted from the\n"
            "initial guess (e.g. lattice expansion/contraction with conditions)."
        )
        ps_box.setStyleSheet("QGroupBox { font-weight: bold; margin-top: 6px; } "
                             "QGroupBox::title { subcontrol-position: top left; padding: 0 4px; }")
        ps_layout = QGridLayout(ps_box)
        ps_layout.setContentsMargins(6, 14, 6, 6)
        ps_layout.setHorizontalSpacing(6)
        ps_layout.setVerticalSpacing(5)

        # Row 0: cross-corr checkbox | window label | window spin
        self._ps_crosscorr_cb = QCheckBox("Cross-corr. (global shift)")
        self._ps_crosscorr_cb.setChecked(False)
        self._ps_crosscorr_cb.setToolTip(
            "FFT cross-correlation between model and data.\n"
            "Detects a single rigid Q-shift and applies it to all Q0 values.\n"
            "Best when all peaks shift together (e.g. lattice expansion)."
        )
        ps_layout.addWidget(self._ps_crosscorr_cb, 0, 0)

        self._ps_window_lbl = _label("Window (Å⁻¹):")
        ps_layout.addWidget(self._ps_window_lbl, 0, 1)

        self._ps_window_spin = QDoubleSpinBox()
        self._ps_window_spin.setRange(0.001, 5.0)
        self._ps_window_spin.setSingleStep(0.005)
        self._ps_window_spin.setDecimals(3)
        self._ps_window_spin.setValue(0.050)
        self._ps_window_spin.setFixedWidth(80)
        self._ps_window_spin.setToolTip(
            "Half-width of the Q0 search range (Å⁻¹).\n"
            "Used by both cross-correlation (max allowed shift)\n"
            "and per-peak scan (scan range = ±window)."
        )
        ps_layout.addWidget(self._ps_window_spin, 0, 2)

        # Row 1: per-peak scan checkbox | steps label | steps spin
        self._ps_scan_cb = QCheckBox("Per-peak Q₀ scan")
        self._ps_scan_cb.setChecked(False)
        self._ps_scan_cb.setToolTip(
            "Scans Q0 independently for each peak over the search window\n"
            "and picks the position with the lowest residual.\n"
            "Best for narrow peaks that may have shifted by different amounts."
        )
        ps_layout.addWidget(self._ps_scan_cb, 1, 0)

        self._ps_steps_lbl = _label("Grid steps:")
        ps_layout.addWidget(self._ps_steps_lbl, 1, 1)

        self._ps_steps_spin = QSpinBox()
        self._ps_steps_spin.setRange(5, 500)
        self._ps_steps_spin.setValue(50)
        self._ps_steps_spin.setFixedWidth(80)
        self._ps_steps_spin.setToolTip(
            "Number of trial Q0 positions per peak in the per-peak scan.\n"
            "More steps → finer grid but slower (50 is usually sufficient)."
        )
        ps_layout.addWidget(self._ps_steps_spin, 1, 2)

        # Connect visibility updates and initialise
        self._ps_crosscorr_cb.stateChanged.connect(self._update_ps_visibility)
        self._ps_scan_cb.stateChanged.connect(self._update_ps_visibility)
        self._update_ps_visibility()

        ll.addWidget(ps_box)

        # ── Results section ───────────────────────────────────────────────
        res_lbl = _label("Results", bold=True)
        res_lbl.setStyleSheet("color:#3498db;margin-top:4px;")
        ll.addWidget(res_lbl)

        # Output buttons — shared template (Row 1..4).  WAXS has no MC row.
        # Row 1: Results to graphs + Revert back
        row1 = QHBoxLayout()
        rgraph_btn = QPushButton("Results to graphs")
        set_button_role(rgraph_btn, 'graph')
        rgraph_btn.setMinimumHeight(26)
        rgraph_btn.setToolTip("Annotate the I(Q) plot with the current peak fit results.")
        rgraph_btn.clicked.connect(self._results_to_graphs)
        row1.addWidget(rgraph_btn)

        self._revert_btn = QPushButton("Revert back")
        set_button_role(self._revert_btn, 'revert')
        self._revert_btn.setMinimumHeight(26)
        self._revert_btn.setEnabled(False)
        self._revert_btn.setToolTip(
            "Restore all peak parameters to their values before the last fit.\n"
            "Useful if a fit diverged or gave unreasonable results."
        )
        self._revert_btn.clicked.connect(self._revert)
        row1.addWidget(self._revert_btn)
        ll.addLayout(row1)

        # Row 2: Store in File + Load Setup from File…
        # (State is saved automatically on close — see closeEvent — so an
        # explicit "Save State" button is no longer needed.)
        row2 = QHBoxLayout()

        store_btn = QPushButton("Store in File")
        set_button_role(store_btn, 'settings')
        store_btn.setMinimumHeight(26)
        store_btn.setToolTip(
            "Save fit results to the HDF5 (NXcanSAS) file.\n"
            "The full GUI setup is embedded so 'Load Setup from File…' can\n"
            "later restore every control."
        )
        store_btn.clicked.connect(self._store_in_file)
        row2.addWidget(store_btn)

        load_setup_btn = QPushButton("Load Setup from File…")
        set_button_role(load_setup_btn, 'setup')
        load_setup_btn.setMinimumHeight(26)
        load_setup_btn.setToolTip(
            "Restore every WAXS Peak Fit control (peak list, background, q-range, …)\n"
            "from a NXcanSAS file previously saved by pyirena or by the pyirena-ai agent.\n"
            "Use this to pick up where an AI run left off."
        )
        load_setup_btn.clicked.connect(self._load_setup_from_file)
        row2.addWidget(load_setup_btn)
        ll.addLayout(row2)

        # Row 3: Save params to JSON + Load params from JSON
        row3 = QHBoxLayout()
        for txt, slot, tip in [
            ("Save params to JSON", self._export_params,
             "Save current peak fit parameters to a pyIrena JSON file.\n"
             "Use 'Load params from JSON' to restore them later."),
            ("Load params from JSON", self._import_params,
             "Load peak fit parameters from a previously saved pyIrena JSON file.\n"
             "Use 'Save params to JSON' to create a compatible file."),
        ]:
            b = QPushButton(txt)
            set_button_role(b, 'settings')
            b.setMinimumHeight(26)
            b.setToolTip(tip)
            b.clicked.connect(slot)
            row3.addWidget(b)
        ll.addLayout(row3)

        # Row 3b: results as text — clipboard or a Markdown file
        ll.addLayout(make_report_buttons(
            self,
            self.results_for_report,
            tool_key='waxs_peakfit_results',
            default_stem='waxs_peakfit',
            file_path_provider=lambda: str(self._filepath or ''),
            data_info_provider=self._data_info_for_report,
            status_setter=lambda msg: self._set_status(msg),
            folder_provider=lambda: (
                str(self._filepath.parent) if self._filepath else None
            ),
            # Ctrl/⌘-click also writes the graph beside the report.
            image_widget_provider=lambda: getattr(self._graph, 'gl', None),
        ))

        # Row 4: Reset to Defaults (full width)
        reset_btn = QPushButton("Reset to Defaults")
        set_button_role(reset_btn, 'revert')
        reset_btn.setMinimumHeight(26)
        reset_btn.setToolTip(
            "Reset all peak parameters to their factory default values.\n"
            "This cannot be undone — use 'Revert back' to undo only the last fit."
        )
        reset_btn.clicked.connect(self._reset_defaults)
        ll.addWidget(reset_btn)

        # ── Status label ──────────────────────────────────────────────────
        self._status = QLabel("")
        self._status.setStyleSheet(
            "font-size:10pt;color:#555;border-top:1px solid #ccc;padding-top:2px;"
        )
        self._status.setWordWrap(True)
        self._status.setMaximumHeight(60)
        ll.addWidget(self._status)
        ll.addStretch()

        # ── Populate background parameter grid ────────────────────────────
        self._bg_combo.blockSignals(True)
        self._bg_combo.setCurrentText("SNIP")
        self._bg_combo.blockSignals(False)
        self._rebuild_bg_grid("SNIP")

    # ===========================================================================
    # Background parameter grid
    # ===========================================================================

    def _rebuild_bg_grid(self, bg_shape: str, saved_params: Optional[Dict] = None):
        """Rebuild the background parameter grid for a new shape.

        For polynomial shapes the full grid is shown (Param, Value, Fit?,
        Lo limit, Hi limit).  For adaptive shapes only a compact spinbox
        row is shown (Param, Value) — no Fit?/lo/hi columns, since adaptive
        backgrounds are pre-computed rather than optimised by curve_fit.
        """
        # Clear old widgets
        for row_d in self._bg_param_rows.values():
            for w in row_d.values():
                if hasattr(w, "setParent"):
                    w.setParent(None)
        self._bg_param_rows = {}
        self._bg_limit_widgets = []

        # Clear grid
        while self._bg_grid.count():
            item = self._bg_grid.takeAt(0)
            if item.widget():
                item.widget().deleteLater()

        is_adaptive = bg_shape in BG_ADAPTIVE
        names    = bg_param_names(bg_shape)
        defaults = default_bg_params(bg_shape)

        if is_adaptive:
            # Compact layout: Param | Value  (no Fit?/Lo/Hi)
            for col, txt in [(0, "Parameter"), (1, "Value")]:
                h = _label(txt, bold=True)
                self._bg_grid.addWidget(h, 0, col)

            param_info = _BG_ADAPTIVE_PARAMS[bg_shape]
            for row_i, name in enumerate(names, start=1):
                info = param_info[name]
                saved_val = (saved_params or {}).get(name, {})
                val = float(saved_val.get("value", info["value"]))

                name_lbl = _label(info["label"])
                spin = QDoubleSpinBox()
                spin.setDecimals(3)
                spin.setSingleStep(0.01)
                spin.setRange(float(info["lo"]), float(info["hi"]))
                spin.setValue(val)
                spin.setFixedWidth(90)
                spin.valueChanged.connect(self._request_model_update)

                self._bg_grid.addWidget(name_lbl, row_i, 0)
                self._bg_grid.addWidget(spin,     row_i, 1)
                self._bg_param_rows[name] = {"spin": spin}
        else:
            # Full polynomial layout: Param | Value | Fit? | Lo limit | Hi limit
            for col, txt in [(0, "Param"), (1, "Value"), (2, "Fit?"),
                             (3, "Lo limit"), (4, "Hi limit")]:
                h = _label(txt, bold=True)
                self._bg_grid.addWidget(h, 0, col)
                if col in (3, 4):
                    self._bg_limit_widgets.append(h)

            for row_i, name in enumerate(names, start=1):
                pd  = (saved_params or {}).get(name, defaults[name])
                val = float(pd.get("value", 0.0))
                fit = bool(pd.get("fit", True))
                lo  = pd.get("lo")
                hi  = pd.get("hi")

                name_lbl = _label(name)
                val_fld  = _ValidatedField(val)
                val_fld.setFixedWidth(104)
                fit_chk  = QCheckBox()
                fit_chk.setChecked(fit)
                lo_fld  = _ValidatedField(lo if lo is not None else -1e6, wheel_enabled=False)
                lo_fld.setFixedWidth(81)
                hi_fld  = _ValidatedField(hi if hi is not None else 1e6, wheel_enabled=False)
                hi_fld.setFixedWidth(81)

                _connect_limit_check(val_fld, lo_fld, hi_fld)
                val_fld.editingFinished.connect(self._request_model_update)
                fit_chk.stateChanged.connect(self._request_model_update)

                self._bg_grid.addWidget(name_lbl, row_i, 0)
                self._bg_grid.addWidget(val_fld,  row_i, 1)
                self._bg_grid.addWidget(fit_chk,  row_i, 2)
                self._bg_grid.addWidget(lo_fld,   row_i, 3)
                self._bg_grid.addWidget(hi_fld,   row_i, 4)

                self._bg_limit_widgets.extend([lo_fld, hi_fld])
                self._bg_param_rows[name] = {
                    "val": val_fld, "fit": fit_chk, "lo": lo_fld, "hi": hi_fld,
                }

            # Apply current no-limits toggle
            show = not self._no_limits_chk.isChecked()
            for w in self._bg_limit_widgets:
                w.setVisible(show)

    # ===========================================================================
    # Peaks list management
    # ===========================================================================

    @property
    def _peak_rows(self) -> List[PeakRowWidget]:
        rows = []
        layout = self._peaks_vbox
        for i in range(layout.count()):
            item = layout.itemAt(i)
            if item and isinstance(item.widget(), PeakRowWidget):
                rows.append(item.widget())
        return rows

    def _add_peak_row(self, peak_dict: Dict):
        idx    = len(self._peak_rows)
        row    = PeakRowWidget(idx, peak_dict)
        row.changed.connect(self._request_model_update)
        row.remove_requested.connect(self._remove_peak_row)

        # Apply no-limits state
        row.toggle_limits(not self._no_limits_chk.isChecked())

        # Insert before the trailing stretch
        layout = self._peaks_vbox
        stretch_idx = layout.count() - 1
        layout.insertWidget(stretch_idx, row)

    def _remove_peak_row_silent(self, row: PeakRowWidget):
        """Remove a peak row without triggering a model redraw."""
        self._peaks_vbox.removeWidget(row)
        row.setParent(None)
        row.deleteLater()
        # Re-number remaining rows
        for i, r in enumerate(self._peak_rows):
            r.set_index(i)

    def _remove_peak_row(self, row: PeakRowWidget):
        self._remove_peak_row_silent(row)
        self._graph_model()

    def _clear_peaks(self):
        for row in list(self._peak_rows):
            self._peaks_vbox.removeWidget(row)
            row.setParent(None)
            row.deleteLater()

    # ===========================================================================
    # Slots: background shape change + no-limits
    # ===========================================================================

    def _on_bg_shape_changed(self, shape: str):
        # Preserve existing values for coefficients that still exist
        old_params = self._get_bg_params()
        self._rebuild_bg_grid(shape, old_params)
        # Redraw the model so the background curve updates immediately
        self._request_model_update()

    def _on_no_limits_toggled(self, state):
        show = (state == Qt.CheckState.Unchecked.value or state == 0)
        for w in self._bg_limit_widgets:
            w.setVisible(show)
        for row in self._peak_rows:
            row.toggle_limits(show)

    # ===========================================================================
    # Parameter collection helpers
    # ===========================================================================

    def _get_bg_params(self) -> Dict:
        shape = self._bg_combo.currentText()
        result = {}
        for name in bg_param_names(shape):
            if name not in self._bg_param_rows:
                continue
            row = self._bg_param_rows[name]
            if shape in BG_ADAPTIVE:
                # Adaptive shapes: only "value" from QDoubleSpinBox
                result[name] = {"value": row["spin"].value()}
            else:
                result[name] = {
                    "value": row["val"].float_value(),
                    "fit":   row["fit"].isChecked(),
                    "lo":    row["lo"].float_value(),
                    "hi":    row["hi"].float_value(),
                }
        return result

    def _get_peaks(self) -> List[Dict]:
        return [r.get_params() for r in self._peak_rows]

    # ===========================================================================
    # Slots: find / add peaks
    # ===========================================================================

    def _find_peaks(self):
        if self._q is None or self._I is None:
            self._set_status("No data loaded.", error=True)
            return
        # Restrict search to cursor Q range
        qmin, qmax = self._graph.get_q_range()
        mask = (self._q >= qmin) & (self._q <= qmax) & np.isfinite(self._I)
        q_search = self._q[mask]
        I_search = self._I[mask]
        if len(q_search) < 10:
            self._set_status(
                f"Too few points in Q range [{qmin:.4g}, {qmax:.4g}].", error=True
            )
            return
        self._set_status("Finding peaks…")
        peaks = find_peaks_in_data(
            q_search, I_search,
            prominence_frac=self._pf_prom.value(),
            min_fwhm=self._pf_minfwhm.value(),
            max_fwhm=self._pf_maxfwhm.value(),
            min_distance=self._pf_mindist.value(),
            sg_window_frac=self._pf_sgwin.value() / 100.0,
        )
        self._clear_peaks()
        for p in peaks:
            self._add_peak_row(p)
        self._set_status(f"Found {len(peaks)} peak(s) in Q=[{qmin:.4g}, {qmax:.4g}].")
        self._graph_model()

    def _add_peak_at_q(self, q0: Optional[float], amplitude: Optional[float] = None):
        """Add a new peak row (optionally centred at q0 with given amplitude)."""
        if q0 is None:
            q0 = float(np.median(self._q)) if self._q is not None else 0.1

        # Determine amplitude A
        if amplitude is not None and np.isfinite(amplitude) and amplitude > 0:
            A = float(amplitude)
        elif self._q is not None and self._I is not None:
            idx = int(np.argmin(np.abs(self._q - q0)))
            A = max(float(self._I[idx]), 1e-30)
        else:
            A = 1.0

        # Estimate FWHM: prefer median of existing peaks, then fraction of Q range
        existing_fwhms = []
        for r in self._peak_rows:
            p = r.get_params()
            v = p.get("FWHM", {})
            if isinstance(v, dict):
                fv = float(v.get("value", 0))
            else:
                fv = float(v)
            if fv > 0:
                existing_fwhms.append(fv)

        if existing_fwhms:
            fwhm = float(np.median(existing_fwhms))
        elif self._q is not None and len(self._q) >= 2:
            fwhm = max(0.005, 0.02 * (float(self._q.max()) - float(self._q.min())))
        else:
            fwhm = 0.01

        pd = default_peak_params("Gauss", Q0=q0, A=A, FWHM=fwhm)
        self._add_peak_row(pd)
        self._graph_model()

    # ===========================================================================
    # Slots: Graph / Fit / Revert / Reset
    # ===========================================================================

    def _compute_model(self):
        """Evaluate model from current GUI state. Returns (I_model, I_bg, peak_curves)."""
        if self._q is None:
            return None, None, []
        try:
            fit_range = self._graph.get_q_range()
        except Exception:
            fit_range = None
        I_model, I_bg, curves = eval_model_components(
            self._q, self._bg_combo.currentText(), self._get_bg_params(),
            self._get_peaks(), I=self._I, fit_range=fit_range)
        if I_model is None:
            return None, None, []
        return I_model, I_bg, [{"q": self._q, "I": c} for c in curves]

    def _prune_peaks_to_range(self) -> int:
        """Remove peaks whose Q0 falls outside the cursor Q range. Returns count removed."""
        if self._q is None:
            return 0
        qmin, qmax = self._graph.get_q_range()
        to_remove = []
        for row in self._peak_rows:
            p = row.get_params()
            v = p.get("Q0", {})
            q0 = float(v.get("value", 0) if isinstance(v, dict) else v)
            if q0 < qmin or q0 > qmax:
                to_remove.append(row)
        for row in to_remove:
            self._remove_peak_row_silent(row)
        if to_remove:
            self._set_status(
                f"Removed {len(to_remove)} peak(s) outside Q range "
                f"[{qmin:.4g}, {qmax:.4g}] Å⁻¹."
            )
        return len(to_remove)

    def _request_model_update(self):
        """Debounced model update — used by auto-recalculation on value changes."""
        self._debounce_timer.start()  # restarts the timer if already running

    def _graph_model(self):
        self._debounce_timer.stop()  # cancel any pending debounce
        self._prune_peaks_to_range()
        I_model, I_bg, peak_curves = self._compute_model()
        if I_model is None:
            return  # No data — silently do nothing
        self._graph.plot_model(self._q, I_model, I_bg, peak_curves)
        # Residuals (if dI available) — NaN outside cursor Q range so they don't blow up
        if self._dI is not None and np.any(self._dI > 0):
            s = np.where(self._dI > 0, self._dI, 1.0)
            r = (self._I - I_model) / s
            qmin, qmax = self._graph.get_q_range()
            r = r.copy()
            r[(self._q < qmin) | (self._q > qmax)] = np.nan
            # Rescaled residuals (robust, MAD-based) — uniform across all fit tools.
            from pyirena.core.fit_metrics import rescale_residuals
            r_prime, _ = rescale_residuals(r)
            self._graph.plot_residuals(self._q, r_prime)

    def _run_presearch(
        self, q, I, bg_shape, bg_params, peaks,
        run_cc: bool = True, run_scan: bool = True,
        window: float | None = None, n_steps: int | None = None,
    ):
        """Run Q0 pre-search steps and return an updated peaks list.

        Steps (applied in order when enabled):
        1. Cross-correlation global shift — adds the same offset to all Q0s.
        2. Per-peak Q0 scan — optimises each Q0 independently by grid search.

        Returns a deep-copied peaks list; the input is not modified.
        *window* / *n_steps* default to the panel's spin boxes; pass them when
        calling off the GUI thread, which must not read widgets.
        """
        from pyirena.core.waxs_peakfit import (
            cross_corr_q_shift,
            presearch_q0_per_peak,
        )

        if window is None:
            window = self._ps_window_spin.value()
        if n_steps is None:
            n_steps = int(self._ps_steps_spin.value())
        updated = copy.deepcopy(peaks)

        # ── Step 1: Cross-correlation global Q-shift ──────────────────────
        # Only peaks whose Q0 is marked "Fit?" receive the shift; locked Q0s
        # stay exactly where the user set them.
        if run_cc and updated:
            I_model = eval_model(q, bg_shape, bg_params, updated, I=I)
            shift   = cross_corr_q_shift(q, I, I_model, max_shift=window)
            if abs(shift) > 1e-6:
                for pk in updated:
                    if bool(pk.get("Q0", {}).get("fit", True)):
                        pk["Q0"]["value"] = float(pk["Q0"]["value"]) + shift

        # ── Step 2: Per-peak Q0 brute-force scan ──────────────────────────
        if run_scan and updated:
            updated = presearch_q0_per_peak(
                q, I, bg_shape, bg_params, updated,
                search_window=window, n_steps=n_steps,
            )

        return updated

    def _run_fit(self):
        if self._jobs.busy:          # a fit is already running
            return
        if self._q is None:
            self._set_status("No data loaded.", error=True)
            return

        # Crop data to cursor Q range
        qmin, qmax = self._graph.get_q_range()
        mask = (self._q >= qmin) & (self._q <= qmax) & np.isfinite(self._I)
        if mask.sum() < 3:
            self._set_status(
                f"Too few data points in Q range [{qmin:.4g}, {qmax:.4g}] Å⁻¹.",
                error=True,
            )
            return
        # The shared point rule (core/fit_data.py, issue #38): σ <= 0 is
        # repaired to |I| × the generated-uncertainty fraction rather than
        # the point being dropped by the fit.
        from pyirena.core.fit_data import prepare_fit_arrays
        from pyirena.state.state_manager import text_import_settings
        prep = prepare_fit_arrays(
            self._q, self._I, self._dI,
            text_import_settings(self._state_mgr)["error_fraction"], base_mask=mask)
        q_fit, I_fit, dI_fit = prep.q, prep.intensity, prep.error

        # Remove peaks outside Q range before fitting
        self._prune_peaks_to_range()

        # Save state for revert
        self._pre_fit_bg_params = copy.deepcopy(self._get_bg_params())
        self._pre_fit_peaks     = copy.deepcopy(self._get_peaks())

        bg_shape  = self._bg_combo.currentText()
        no_limits = self._no_limits_chk.isChecked()
        engine    = WAXSPeakFitModel(bg_shape=bg_shape, peaks=[], no_limits=no_limits)

        self._set_status("Fitting…", progress=True)

        weight_mode = _WEIGHT_MAP.get(self._weight_combo.currentIndex(), "standard")

        peaks_now     = self._get_peaks()
        bg_params_now = self._get_bg_params()

        # Everything below the widget reads runs on a worker thread (issue #38):
        # the Q0 pre-search, then the fit.
        run_cc   = self._ps_crosscorr_cb.isChecked()
        run_scan = self._ps_scan_cb.isChecked()
        ps_window = self._ps_window_spin.value()
        ps_steps = int(self._ps_steps_spin.value())
        presearch = (run_cc or run_scan) and bool(peaks_now)

        def job(progress_cb, cancel_cb):
            peaks = peaks_now
            if presearch:
                progress_cb("presearch", None)
                peaks = self._run_presearch(
                    q_fit, I_fit, bg_shape, bg_params_now, peaks,
                    run_cc=run_cc, run_scan=run_scan,
                    window=ps_window, n_steps=ps_steps,
                )
                progress_cb("fit", None)
            result = engine.fit(
                q_fit, I_fit, dI_fit,
                bg_params=bg_params_now,
                peaks=peaks,
                weight_mode=weight_mode,
            )
            return peaks, result

        def progress(stage, _):
            self._set_status("Pre-searching Q₀…" if stage == "presearch" else "Fitting…",
                             progress=True)

        self._jobs.start(
            job, lambda out: self._finish_fit(out, presearch, q_fit, I_fit, dI_fit,
                                              fit_range=(qmin, qmax), bg_shape=bg_shape),
            on_error=lambda m: self._set_status(f"Fit error: {m}", error=True),
            on_progress=progress, button=self._fit_btn, busy_text="Fitting…")

    def _finish_fit(self, out, presearch, q_fit, I_fit, dI_fit, fit_range=None, bg_shape=None):
        """Apply a finished background fit (GUI thread)."""
        peaks_now, result = out
        # What the fit ran on, for Store: the fitted points (σ as repaired for
        # the fit), the cursor range and the background shape.
        self._last_fit_context = {
            "q": np.asarray(q_fit, float), "I": np.asarray(I_fit, float),
            "dI": None if dI_fit is None else np.asarray(dI_fit, float),
            "q_range": fit_range, "bg_shape": bg_shape or self._bg_combo.currentText(),
        }
        if presearch:
            # Show the pre-searched Q0 start values, as before the fit.
            for row_w, pk in zip(self._peak_rows, peaks_now):
                row_w.set_q0(float(pk["Q0"]["value"]))

        if not result.get("success", False):
            self._set_status(f"Fit failed: {result.get('message', '')}", error=True)
        else:
            chi2 = result.get("reduced_chi2", float("nan"))
            # Robust fit-quality suffix (uniform across all fit tools)
            _q_suffix = ""
            I_model = result.get("I_model")
            if I_model is not None:
                from pyirena.gui.quality_display import compute_quality_display
                _, _, _q_suffix, _ = compute_quality_display(
                    q_fit, I_fit, I_model, dI_fit, n_params=max(1, len(peaks_now) * 3),
                    include_cormap=False)  # CorMap not meaningful for peak fitting
            self._set_status(
                f"Fit converged.  Reduced χ² = {chi2:.4g}  "
                f"(DOF = {result.get('dof', 0)}){_q_suffix}",
                success=True,
            )

        # Cache result so _store_in_file can propagate stds to the HDF5 file.
        self._last_fit_result = result

        # Apply fitted parameters back to GUI
        try:
            self._apply_fit_result(result)
        except Exception:
            log.exception("Error traceback")
        self._revert_btn.setEnabled(True)

        # Re-graph
        self._graph_model()

    def _apply_fit_result(self, result: Dict):
        """Write fitted param values back into the GUI fields."""
        bg_shape = self._bg_combo.currentText()
        bg_params_new = result.get("bg_params", {})
        for name, row in self._bg_param_rows.items():
            if name not in bg_params_new:
                continue
            val = float(bg_params_new[name].get("value", 0.0))
            if bg_shape in BG_ADAPTIVE:
                # Adaptive rows use a QDoubleSpinBox (key "spin")
                if "spin" in row:
                    row["spin"].blockSignals(True)
                    row["spin"].setValue(val)
                    row["spin"].blockSignals(False)
            else:
                row["val"].set_float(val)

        peaks_new = result.get("peaks", [])
        peaks_std = result.get("peaks_std", [])
        ok = bool(result.get("success", False))
        for i, row_widget in enumerate(self._peak_rows):
            if i < len(peaks_new):
                if ok:
                    row_widget.set_fit(peaks_new[i], peaks_std[i] if i < len(peaks_std) else {})
                else:
                    row_widget.set_params(peaks_new[i])
                    row_widget.clear_fit()

    def _revert(self):
        if self._pre_fit_bg_params is not None:
            bg_shape = self._bg_combo.currentText()
            for name, row in self._bg_param_rows.items():
                if name not in self._pre_fit_bg_params:
                    continue
                val = float(self._pre_fit_bg_params[name].get("value", 0.0))
                if bg_shape in BG_ADAPTIVE:
                    if "spin" in row:
                        row["spin"].blockSignals(True)
                        row["spin"].setValue(val)
                        row["spin"].blockSignals(False)
                else:
                    row["val"].set_float(val)
        if self._pre_fit_peaks is not None:
            for i, row_widget in enumerate(self._peak_rows):
                if i < len(self._pre_fit_peaks):
                    row_widget.set_params(self._pre_fit_peaks[i])
        self._revert_btn.setEnabled(False)
        self._graph_model()

    def _update_ps_visibility(self):
        """Show/hide pre-search parameter fields based on checkbox state."""
        cc = self._ps_crosscorr_cb.isChecked()
        sc = self._ps_scan_cb.isChecked()
        self._ps_window_lbl.setVisible(cc or sc)
        self._ps_window_spin.setVisible(cc or sc)
        self._ps_steps_lbl.setVisible(sc)
        self._ps_steps_spin.setVisible(sc)

    def _reset_defaults(self):
        self._bg_combo.blockSignals(True)
        self._bg_combo.setCurrentText("SNIP")
        self._bg_combo.blockSignals(False)
        self._rebuild_bg_grid("SNIP")
        self._weight_combo.setCurrentIndex(1)  # Equal
        self._ps_crosscorr_cb.setChecked(False)
        self._ps_scan_cb.setChecked(False)
        self._ps_window_spin.setValue(0.050)
        self._ps_steps_spin.setValue(50)
        self._update_ps_visibility()
        self._clear_peaks()
        # Also clear all imported diffraction-line CIFs
        self._diffraction_panel.clear_all()
        self._graph.clear_all()
        if self._q is not None and self._I is not None:
            self._graph.plot_data(self._q, self._I, self._dI)
        self._set_status("Reset to defaults.")

    def _on_q_range_changed(self, qmin: float, qmax: float):
        """Update Q-range display labels when cursors move."""
        self._qmin_label.setText(f"{qmin:.5g}")
        self._qmax_label.setText(f"{qmax:.5g}")

    def _fix_limits(self):
        """Show Fix Limits dialog and apply ± fraction limits to all params."""
        dlg = _FixLimitsDialog(self)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        fracs = dlg.get_fracs()

        # Determine a data-scale reference for zero-valued params
        if self._I is not None and len(self._I) > 0:
            _data_ref = max(float(np.nanmax(np.abs(self._I))), 1.0)
        else:
            _data_ref = 1.0

        def _apply_limits(val, frac, row_dict):
            if abs(val) < 1e-10:
                # val ≈ 0: use fraction of data range as absolute half-range
                half = _data_ref * frac
                row_dict["lo"].set_float(-half)
                row_dict["hi"].set_float(half)
            else:
                lo = val * (1.0 - frac)
                hi = val * (1.0 + frac)
                # Negative val flips the ordering (e.g. val=-1, frac=0.3 →
                # lo=-0.7, hi=-1.3).  Swap so that lo ≤ hi is always correct.
                if lo > hi:
                    lo, hi = hi, lo
                row_dict["lo"].set_float(lo)
                row_dict["hi"].set_float(hi)

        # Apply to background params (skip adaptive shapes — no lo/hi fields)
        bg_shape = self._bg_combo.currentText()
        if bg_shape not in BG_ADAPTIVE:
            for name, row in self._bg_param_rows.items():
                _apply_limits(row["val"].float_value(), fracs.get("other", 0.30), row)

        # Apply to peak params
        for peak_row in self._peak_rows:
            for pname, row in peak_row._param_rows.items():
                frac = fracs.get(pname, fracs.get("other", 0.30))
                _apply_limits(row["val"].float_value(), frac, row)

        self._set_status("Limits set to ±fraction of current values.")

    def _sort_peaks_by_q(self):
        """Re-order peak rows by ascending Q0 value."""
        rows = self._peak_rows
        if len(rows) <= 1:
            return
        params_list = [r.get_params() for r in rows]

        def _q0(p):
            v = p.get("Q0", {})
            return float(v.get("value", 0) if isinstance(v, dict) else v)

        # Move the row widgets themselves, so each keeps its fit record (the
        # fitted values and σ). Rebuilding rows from their parameters lost it,
        # and Store then matched uncertainties to peaks by list position.
        order = sorted(range(len(rows)), key=lambda i: _q0(params_list[i]))
        layout = self._peaks_vbox
        for row in rows:
            layout.removeWidget(row)
        for new_i, old_i in enumerate(order):
            row = rows[old_i]
            layout.insertWidget(layout.count() - 1, row)   # before the stretch
            row.set_index(new_i)
        self._graph_model()
        self._set_status("Peaks sorted by Q position.")

    def _remove_nearest_peak(self, q: float):
        """Remove the peak whose Q0 is closest to q."""
        rows = self._peak_rows
        if not rows:
            return

        def _q0(r):
            p = r.get_params()
            v = p.get("Q0", {})
            return float(v.get("value", 0) if isinstance(v, dict) else v)

        nearest = min(rows, key=lambda r: abs(_q0(r) - q))
        self._remove_peak_row(nearest)
        self._graph_model()

    # ===========================================================================
    # Slots: Results buttons
    # ===========================================================================

    def load_state(self):
        """Restore every control from the saved state (public half of the pair).

        The panel used to apply saved state inline in ``__init__`` with no named
        entry point, so nothing outside could re-apply it.
        """
        self._apply_state(self._state_mgr.get("waxs_peakfit", default={}))

    def save_state(self):
        state = self._collect_state()
        self._state_mgr.update("waxs_peakfit", state)
        # Persist diffraction-lines tab too (CIF list, wavelength, last folder)
        self._state_mgr.update(
            "diffraction_lines", self._diffraction_panel.collect_state()
        )
        if self._state_mgr.save():
            self._set_status("State saved.")
        else:
            self._set_status("Failed to save state.", error=True)

    def closeEvent(self, event):
        """Auto-save state on close (the explicit Save State button was removed)."""
        self._jobs.shutdown()
        try:
            self.save_state()
        except Exception as exc:
            log.warning("Could not auto-save WAXS peak-fit state on close: %s", exc)
        super().closeEvent(event)

    def _load_setup_from_file(self):
        """Restore the full WAXS Peak Fit setup from a NXcanSAS file.

        Reads the ``_pyirena_config`` attribute embedded by
        :func:`pyirena.io.nxcansas_waxs_peakfit.save_waxs_peakfit_results`
        (or by the pyirena-ai agent) and replays it through
        :meth:`_apply_state` so every control matches what was stored.
        """
        from pyirena.gui.setup_loader import prompt_and_load_setup
        if self._filepath is not None:
            default_folder = str(self._filepath.parent)
            suggested = str(self._filepath)
        else:
            default_folder = str(Path.home())
            suggested = None

        prompt_and_load_setup(
            parent=self,
            tool="waxs_peakfit",
            default_folder=default_folder,
            apply_state=self._apply_state,
            on_status=lambda msg: self._set_status(msg),
            suggested_path=suggested,
        )

    def results_for_report(self) -> Optional[Dict]:
        """Current peak fit in the dict shape :mod:`pyirena.core.reporting` takes.

        ``WAXSPeakFitModel.fit()`` returns ``chi2`` / ``reduced_chi2`` while the
        saved-and-reloaded form uses ``chi_squared`` / ``reduced_chi_squared``;
        the mapping lives here so the panel's text matches the report the Data
        Selector writes from the file.  Reads the peak rows directly, so the
        report describes what is on screen even when the last fit is older than
        a hand edit.
        """
        peaks = self._get_peaks()
        if not peaks:
            return None
        from datetime import datetime as _dt

        cached = self._last_fit_result or {}
        # Each row carries its own fitted σ (empty once the row was edited).
        peaks_std = [row.uncertainties() for row in self._peak_rows]
        try:
            q_min, q_max = self._graph.get_q_range()
        except Exception:
            q_min = q_max = None

        return {
            "n_peaks":             len(peaks),
            "bg_shape":            self._bg_combo.currentText(),
            "chi_squared":         cached.get("chi2"),
            "reduced_chi_squared": cached.get("reduced_chi2"),
            "dof":                 cached.get("dof"),
            "q_min":               q_min,
            "q_max":               q_max,
            "peaks":               peaks,
            "peaks_std":           peaks_std,
            "fit_quality":         getattr(self, "_last_quality_metrics", None),
            "timestamp":           _dt.now().strftime("%Y-%m-%d %H:%M:%S"),
        }

    def _data_info_for_report(self) -> Optional[Dict]:
        """Q/I/error arrays for the report's data-summary section."""
        if self._q is None or self._I is None:
            return None
        return {"Q": self._q, "I": self._I, "I_error": self._dI}

    def _store_in_file(self):
        """Store the last successful fit — exactly what the fit produced.

        Peaks are stored in the order shown, each with its own σ (carried by
        its row, so sorting cannot swap them). χ², degrees of freedom, the
        weighting, the model, the background and the residuals are the fit's
        own, over the points the fit used; they used to be recomputed over the
        whole data range with σ weights, and an adaptive background was
        re-evaluated on the full data. Refused, with a status message, when
        there is no successful fit or the peaks or background were changed
        since it.
        """
        if self._filepath is None:
            QMessageBox.warning(self, "No file", "No data file is open.")
            return False
        fit = self._last_fit_result
        ctx = self._last_fit_context
        if not fit or ctx is None or not fit.get("success", False):
            self._set_status("Fit the data before storing results "
                             "(Store in File saves the last successful fit).", error=True)
            return False

        rows = self._peak_rows
        records = [row.fit_record() for row in rows]
        if len(rows) != len(fit.get("peaks", [])) or any(r is None for r in records):
            self._set_status("Peaks changed since the last fit — fit again before storing.",
                             error=True)
            return False
        if not self._background_matches_fit(fit, ctx):
            self._set_status("Background changed since the last fit — fit again before "
                             "storing.", error=True)
            return False

        result = {
            "bg_shape":       ctx["bg_shape"],
            "bg_params":      fit.get("bg_params", {}),
            "bg_params_std":  fit.get("bg_params_std", {}),
            "peaks":          [r[0] for r in records],
            "peaks_std":      [r[1] for r in records],
            "I_model":        fit.get("I_model"),
            "I_bg":           fit.get("I_bg"),
            "residuals":      fit.get("residuals"),
            "chi2":           fit.get("chi2"),
            "dof":            fit.get("dof"),
            "reduced_chi2":   fit.get("reduced_chi2"),
            "weight_mode":    fit.get("weight_mode"),
            "chi2_weighting": fit.get("chi2_weighting"),
        }
        q_fit_min, q_fit_max = ctx["q_range"] or (float(ctx["q"].min()), float(ctx["q"].max()))
        try:
            from pyirena.io.nxcansas_waxs_peakfit import save_waxs_peakfit_results
            # Snapshot the full GUI state for round-trip restore via
            # "Load Setup from File…".
            try:
                setup_state = self._collect_state()
            except Exception:
                setup_state = None
            save_waxs_peakfit_results(
                self._filepath, result, ctx["q"],
                intensity_data=ctx["I"],
                intensity_error=ctx["dI"],
                q_min=q_fit_min,
                q_max=q_fit_max,
                setup_state=setup_state,
            )
            self._set_status(f"Saved to {self._filepath.name}.")
            return True
        except Exception as exc:
            self._set_status(f"Save error: {exc}", error=True)
        return False

    def _background_matches_fit(self, fit: Dict, ctx: Dict) -> bool:
        """Whether the background controls still hold what the last fit used."""
        if self._bg_combo.currentText() != ctx.get("bg_shape"):
            return False
        fitted = fit.get("bg_params", {}) or {}
        for name, pd in self._get_bg_params().items():
            if name not in fitted:
                continue
            shown = float(pd.get("value", 0.0))
            value = float(fitted[name].get("value", 0.0))
            if not np.isclose(shown, value, rtol=1e-5, atol=1e-12):
                return False
        return True

    def _results_to_graphs(self):
        """Replace annotation with key fit results on the graph."""
        # Remove any previous annotation before placing a fresh one.
        if self._result_annotation is not None:
            try:
                self._graph.main_plot.removeItem(self._result_annotation)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self._result_annotation = None

        bg_shape  = self._bg_combo.currentText()
        bg_params = self._get_bg_params()
        peaks     = self._get_peaks()

        lines = [f"Background: {bg_shape}"]
        for name, pd in bg_params.items():
            lines.append(f"  {name} = {pd['value']:.4g}")
        lines.append(f"Peaks: {len(peaks)}")
        for i, pk in enumerate(peaks):
            q0   = pk.get("Q0",   {}).get("value", 0.0)
            fwhm = pk.get("FWHM", {}).get("value", 0.0)
            A    = pk.get("A",    {}).get("value", 0.0)
            lines.append(f"  P{i+1}: Q0={q0:.4g}  FWHM={fwhm:.4g}  A={A:.4g}")

        text = "\n".join(lines)
        vr = self._graph.main_plot.viewRange()
        dx = vr[0][1] - vr[0][0]
        dy = vr[1][1] - vr[1][0]
        # anchor=(1, 0): top-right corner of the TextItem at the set position,
        # so text is right-aligned and placed below the legend (top-right area)
        ann = pg.TextItem(text=text, color=(40, 40, 40), anchor=(1, 0))
        ann.setPos(vr[0][1] - 0.02 * dx, vr[1][1] - 0.12 * dy)
        self._graph.main_plot.addItem(ann)
        self._result_annotation = ann

    def _export_params(self):
        # Default to the folder where the current data file lives
        default_dir = str(self._filepath.parent) if self._filepath else str(Path.cwd())
        try:
            _save_opts = QFileDialog.Option.DontConfirmOverwrite | QFileDialog.Option.DontUseNativeDialog
        except AttributeError:
            _save_opts = QFileDialog.DontConfirmOverwrite | QFileDialog.DontUseNativeDialog
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Parameters",
            str(Path(default_dir) / "pyirena_config.json"),
            "JSON (*.json);;All Files (*)",
            options=_save_opts,
        )
        if not path:
            return
        try:
            import datetime
            try:
                from pyirena import __version__ as _version
            except Exception:
                _version = 'unknown'
            state = self._collect_state()
            # Load existing config and merge so other tool sections are preserved
            config_path = Path(path)
            config: Dict = {}
            if config_path.exists():
                try:
                    config = json.loads(config_path.read_text(encoding='utf-8'))
                except Exception:
                    log.debug("suppressed exception", exc_info=True)
                if '_pyirena_config' not in config:
                    QMessageBox.warning(
                        self, "Not a pyIrena File",
                        f"The selected file is not a pyIrena configuration file:\n{config_path}\n\n"
                        "Choose a different file or enter a new filename.",
                    )
                    return
                if 'waxs_peakfit' in config:
                    reply = QMessageBox.question(
                        self, "Update WAXS Peak Fit Section?",
                        f"This file already has a WAXS Peak Fit section. Only that section will be "
                        f"updated — all other tool settings in this file are preserved.\n\n"
                        f"{config_path}",
                        QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                        QMessageBox.StandardButton.Yes,
                    )
                    if reply != QMessageBox.StandardButton.Yes:
                        return
            now = datetime.datetime.now().isoformat(timespec='seconds')
            if '_pyirena_config' not in config:
                config['_pyirena_config'] = {
                    'file_type': 'pyIrena Configuration File',
                    'version': _version,
                    'created': now,
                }
            config['_pyirena_config']['modified'] = now
            config['_pyirena_config']['written_by'] = f'pyIrena {_version}'
            config['waxs_peakfit'] = state
            config_path.write_text(json.dumps(config, indent=2), encoding='utf-8')
            self._set_status(f"Exported to {config_path.name}.")
        except Exception as exc:
            self._set_status(f"Export error: {exc}", error=True)

    def _import_params(self):
        default_dir = str(self._filepath.parent) if self._filepath else str(Path.cwd())
        path, _ = QFileDialog.getOpenFileName(
            self, "Import Parameters", default_dir,
            "JSON (*.json);;All Files (*)",
        )
        if not path:
            return
        try:
            raw = json.loads(Path(path).read_text(encoding='utf-8'))
            # Support both wrapped {"waxs_peakfit": {...}} and unwrapped formats
            state = raw.get('waxs_peakfit', raw)
            self._apply_state(state)
            self._set_status(f"Imported from {Path(path).name}.")
        except Exception as exc:
            self._set_status(f"Import error: {exc}", error=True)

    # ===========================================================================
    # State helpers
    # ===========================================================================

    def _collect_state(self) -> Dict:
        qmin, qmax = self._graph.get_q_range()
        return {
            "q_min":       qmin,
            "q_max":       qmax,
            "bg_shape":    self._bg_combo.currentText(),
            "bg_params":   self._get_bg_params(),
            "peaks":       self._get_peaks(),
            "no_limits":   self._no_limits_chk.isChecked(),
            "weight_mode": _WEIGHT_MAP.get(self._weight_combo.currentIndex(), "standard"),
            "peak_find": {
                "prominence":    self._pf_prom.value(),
                "min_fwhm":      self._pf_minfwhm.value(),
                "max_fwhm":      self._pf_maxfwhm.value(),
                "min_distance":  self._pf_mindist.value(),
                "sg_window_frac": self._pf_sgwin.value() / 100.0,
            },
            "presearch": {
                "cross_corr":    self._ps_crosscorr_cb.isChecked(),
                "per_peak_scan": self._ps_scan_cb.isChecked(),
                "search_window": self._ps_window_spin.value(),
                "n_steps":       self._ps_steps_spin.value(),
            },
        }

    def _apply_state(self, state: Dict):
        if not state:
            return

        # No limits — only update if explicitly in state
        if "no_limits" in state:
            self._no_limits_chk.setChecked(bool(state["no_limits"]))

        # Background — only update if explicitly in state (user preference)
        if "bg_shape" in state:
            bg_shape = state["bg_shape"]
            self._bg_combo.blockSignals(True)
            self._bg_combo.setCurrentText(bg_shape)
            self._bg_combo.blockSignals(False)
            self._rebuild_bg_grid(bg_shape, state.get("bg_params", {}))

        # Peaks
        if "peaks" in state:
            self._clear_peaks()
            for pk in state["peaks"]:
                self._add_peak_row(pk)

        # Weighting mode — only update if explicitly in state (user preference, not a fit result)
        if "weight_mode" in state:
            _WEIGHT_IDX = {"standard": 0, "equal": 1, "relative": 2}
            self._weight_combo.setCurrentIndex(
                _WEIGHT_IDX.get(state["weight_mode"], 0)
            )

        # Peak-find params
        pf = state.get("peak_find", {})
        if "prominence"    in pf: self._pf_prom.setValue(pf["prominence"])
        if "min_fwhm"      in pf: self._pf_minfwhm.setValue(pf["min_fwhm"])
        if "max_fwhm"      in pf: self._pf_maxfwhm.setValue(pf["max_fwhm"])
        if "min_distance"  in pf: self._pf_mindist.setValue(pf["min_distance"])
        if "sg_window_frac" in pf: self._pf_sgwin.setValue(pf["sg_window_frac"] * 100.0)

        # Pre-search
        ps = state.get("presearch", {})
        if "cross_corr"    in ps: self._ps_crosscorr_cb.setChecked(bool(ps["cross_corr"]))
        if "per_peak_scan" in ps: self._ps_scan_cb.setChecked(bool(ps["per_peak_scan"]))
        if "search_window" in ps: self._ps_window_spin.setValue(float(ps["search_window"]))
        if "n_steps"       in ps: self._ps_steps_spin.setValue(int(ps["n_steps"]))
        self._update_ps_visibility()

        # Q range — restore cursor positions when data is already loaded
        q_min = state.get("q_min")
        q_max = state.get("q_max")
        if q_min is not None and q_max is not None:
            if self._q is not None:
                self._graph.set_q_range(float(q_min), float(q_max))
            else:
                self._pending_q_range = (float(q_min), float(q_max))

    # ===========================================================================
    # Public data API
    # ===========================================================================

    def _on_loader_data_loaded(self, data, hdf5_path: str, display_name: str):
        """Slot wired to DataFileLoaderRow.data_loaded — calls set_data."""
        self.set_data(
            np.asarray(data['Q'],        float),
            np.asarray(data['Intensity'], float),
            data.get('Error'),
            label=display_name,
            filepath=hdf5_path,
            is_nxcansas=True,
        )

    def set_data(
        self,
        q: np.ndarray,
        I: np.ndarray,
        dI: Optional[np.ndarray] = None,
        label: str = "Data",
        filepath: Optional[Path] = None,
        is_nxcansas: bool = False,
    ):
        """Load data into the panel and display it."""
        # New data: a fit or MC still running on the previous data must not
        # land here (review #26).
        jobs = getattr(self, '_jobs', None)
        if jobs is not None:
            jobs.invalidate()
        # The Q range is part of the setup, like the peaks: keep it across
        # files (clamped to the new data below). First load after start-up
        # uses the saved one. plot_data alone would reset it to the full range.
        if self._q is not None:
            keep_q_range = self._graph.get_q_range()
        else:
            keep_q_range = self._pending_q_range
        self._pending_q_range = None
        self._q  = np.asarray(q,  float)
        self._I  = np.asarray(I,  float)
        self._dI = np.asarray(dI, float) if dI is not None else None
        self._filepath   = Path(filepath) if filepath else None
        self._is_nxcansas = is_nxcansas

        # New data invalidate the previous fit. Store in File takes the
        # parameter σ from the cached result, so without this it wrote the
        # previous file's uncertainties into the new file, silently.
        self._last_fit_result = None
        self._last_fit_context = None
        for row in self._peak_rows:
            row.clear_fit()

        if hasattr(self, 'data_loader'):
            self.data_loader.set_filename(label)

        self._graph._itx_sample_label = label   # route ITX export into this sample's folder
        self._graph.plot_data(self._q, self._I, self._dI, label=label)
        if keep_q_range is not None:
            from pyirena.gui.q_range_ui import clamp_q_range
            rng = clamp_q_range(*keep_q_range, self._q)
            if rng is not None:
                self._graph.set_q_range(*rng)
                self._graph.q_range_changed.emit(*rng)

        # Diffraction-lines tab: pass data Q-range and (best-effort) wavelength
        try:
            qv = self._q[np.isfinite(self._q) & (self._q > 0)]
            if qv.size >= 2:
                self._diffraction_panel.set_data_q_range(
                    float(qv.min()), float(qv.max())
                )
            wl = _read_nxcansas_wavelength(self._filepath) if is_nxcansas else None
            self._diffraction_panel.set_wavelength_from_data(wl)
            sdd = _read_nxcansas_distance_mm(self._filepath) if is_nxcansas else None
            self._diffraction_panel.set_distance_from_data(sdd)
        except Exception:
            log.debug("suppressed exception", exc_info=True)   # diffraction overlay is non-critical

        # Stored results in the file: the current setup wins unless the user
        # chooses otherwise. A Series run never asks and never restores; it
        # refits every file with the current setup (Q5). Scripts (batch/waxs)
        # and the control API do not read stored peaks at all.
        if (is_nxcansas and filepath is not None
                and not getattr(self, '_series_loading', False)):
            self._try_load_stored_results(Path(filepath))

    # ── Series drawer hooks (see gui/series/host.py) ─────────────────────────

    def _series_result_ok(self, result) -> bool:
        # _finish_fit caches failed fits too.
        return bool(result.get('success', False))

    def series_has_data(self) -> bool:
        return self._q is not None

    def _series_status_text(self) -> str:
        return self._status.text()

    def _try_load_stored_results(self, filepath: Path):
        """Offer the file's stored peaks and Q range in place of the current setup.

        Called on interactive loads only (Data Selector, Open…, drag-and-drop).
        With no peaks set up in the panel the stored ones are restored without
        a question, since nothing would be lost. Otherwise the user chooses;
        the default (and Esc) keeps the current setup, which is what a Series
        run and the scripting API always do.
        """
        try:
            from pyirena.io.nxcansas_waxs_peakfit import load_waxs_peakfit_results
            res = load_waxs_peakfit_results(filepath)
        except KeyError:
            return   # no stored results in this file
        except Exception as exc:
            self._set_status(f"Could not read stored results: {exc}", error=True)
            return

        stored_peaks = res.get("peaks", []) or []
        if not stored_peaks:
            return
        if self._peak_rows and not self._ask_use_stored_peaks(filepath, res):
            self._set_status(
                f"{filepath.name} has stored peaks; kept the current setup.")
            return

        # Restore only peaks and Q range from the stored result.
        # bg_shape, bg_params, and weight_mode are user preferences — they come
        # from state.json (applied at startup) and must not be overridden here.
        try:
            self._apply_state({
                "peaks": stored_peaks,
                "q_min": res.get("q_min"),
                "q_max": res.get("q_max"),
            })
            self._graph_model()
            self._set_status(f"Loaded stored results from {filepath.name}.")
        except Exception as exc:
            self._set_status(f"Could not load stored results: {exc}", error=True)

    def _ask_use_stored_peaks(self, filepath: Path, res: Dict) -> bool:
        """Ask whether to replace the current setup with the file's stored peaks.

        Returns True for "Use stored peaks". Separate method so tests can
        replace the modal dialog.
        """
        n_stored = len(res.get("peaks", []) or [])
        n_now = len(self._peak_rows)
        q_lo, q_hi = res.get("q_min"), res.get("q_max")
        rng = (f", Q {q_lo:.4g}–{q_hi:.4g} Å⁻¹"
               if q_lo is not None and q_hi is not None else "")
        box = QMessageBox(self if self.isVisible() else None)
        box.setIcon(QMessageBox.Icon.Question)
        box.setWindowTitle("Stored WAXS peaks")
        box.setText(f"{filepath.name} holds stored peak-fit results "
                    f"({n_stored} peak{'s' if n_stored != 1 else ''}{rng}).")
        box.setInformativeText(
            f"Use the stored peaks and Q range, or keep the current setup "
            f"({n_now} peak{'s' if n_now != 1 else ''} and the current Q range)?")
        use_btn = box.addButton("Use stored peaks", QMessageBox.ButtonRole.AcceptRole)
        keep_btn = box.addButton("Keep current setup", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(keep_btn)
        box.setEscapeButton(keep_btn)
        box.exec()
        return box.clickedButton() is use_btn

    # ===========================================================================
    # Status
    # ===========================================================================

    def _set_status(self, msg: str, error: bool = False,
                    progress: bool = False, success: bool = False):
        if error:
            color = "#c0392b"   # red
        elif progress:
            color = "#e67e22"   # orange
        elif success:
            color = "#27ae60"   # green
        else:
            color = "#555"
        self._status.setStyleSheet(
            f"font-size:10pt;color:{color};border-top:1px solid #ccc;padding-top:2px;"
        )
        self._status.setText(msg)
