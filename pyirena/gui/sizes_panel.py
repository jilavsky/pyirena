"""
Sizes Distribution GUI panel for pyIrena.

Provides SizesFitGraphWindow (3-panel pyqtgraph plot: I(Q), residuals, P(r))
and SizesFitPanel (controls + graph) for interactive particle size distribution
fitting from SAS data using the SizesDistribution core class.
"""
import logging

log = logging.getLogger(__name__)


from pathlib import Path

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.sizes import SizesDistribution
from pyirena.gui._qt import (
    QBrush,
    QCheckBox,
    QColor,
    QComboBox,
    QDesktopServices,
    QDoubleValidator,
    QFileDialog,
    QFrame,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    Qt,
    QTabWidget,
    QTextEdit,
    QTransform,
    QUrl,
    QVBoxLayout,
    QWidget,
)
from pyirena.gui.data_loading import DataFileLoaderRow
from pyirena.gui.fit_stamp import FitStampMixin
from pyirena.gui.fit_worker import FitJobRunner
from pyirena.gui.plot_export import attach_plot_export, tag_curve_uncertainty
from pyirena.gui.report_buttons import make_report_buttons
from pyirena.gui.sas_plot import (
    RadiusAxisItem,
    add_slope_line_menu,
    log_cursor_q,
    note_plotted_data,
    place_log_cursor,
    reset_user_view,
    track_user_view,
    user_view_active,
)
from pyirena.gui.series import SeriesHostMixin, attach_series_drawer
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.slit_smearing_ui import SlitSmearingMixin
from pyirena.gui.theme import READONLY_FIELD_CSS, set_button_role
from pyirena.gui.window_state import install_window_state
from pyirena.state.state_manager import StateManager

# ─────────────────────────────────────────────────────────────────────────────
# ScrubbableLineEdit  (mouse-wheel-enabled numeric input, same as unified_fit)
# ─────────────────────────────────────────────────────────────────────────────

class ScrubbableLineEdit(QLineEdit):
    """A QLineEdit that responds to mouse wheel to increment/decrement values.

    Parameters
    ----------
    step_factor : float
        Fraction of the current magnitude used as step size per wheel tick.
        Default 0.1 (10% of magnitude).  Use a smaller value such as 0.02
        for fields that need fine-grained control (e.g. error_scale).
    """

    def __init__(self, text="", parent=None, step_factor=0.1):
        super().__init__(text, parent)
        self.setFocusPolicy(Qt.FocusPolicy.WheelFocus)
        self._step_factor = step_factor

    def wheelEvent(self, event):
        try:
            text = self.text().strip()
            if not text:
                return
            value = float(text)
            delta = event.angleDelta().y()
            if delta == 0:
                return
            direction = 1 if delta > 0 else -1
            if abs(value) < 1e-300:
                value = direction * 1e-10
            else:
                import math
                magnitude = 10 ** math.floor(math.log10(abs(value)))
                step = magnitude * self._step_factor
                value += direction * step
            from pyirena.gui.fmt_utils import eng_fmt_edit
            self.setText(eng_fmt_edit(value, sig=4))
            self.editingFinished.emit()
            event.accept()   # stop the enclosing QScrollArea from also scrolling
        except (ValueError, OverflowError):
            log.debug("suppressed exception", exc_info=True)


# ─────────────────────────────────────────────────────────────────────────────
# LogDecadeAxis — log-scale axis that shows only decade (10^n) labels
# ─────────────────────────────────────────────────────────────────────────────

class LogDecadeAxis(pg.AxisItem):
    """
    AxisItem for log-mode plots that:
    - Labels only decade positions (1e-3, 0.01, 0.1, 1, 10, 100, 1e3 …)
    - Shows minor ticks at ×2 and ×5 per decade (no labels)
    """

    def tickValues(self, minVal, maxVal, size):
        if not self.logMode:
            return super().tickValues(minVal, maxVal, size)
        import math
        lo = math.floor(minVal - 0.001)
        hi = math.ceil(maxVal + 0.001)
        # Major ticks at every decade
        major = [float(v) for v in range(lo, hi + 1)
                 if minVal - 0.01 <= float(v) <= maxVal + 0.01]
        # Minor ticks at ×2 (log10≈0.301) and ×5 (log10≈0.699) per decade
        minor = []
        for decade in range(lo, hi + 1):
            for offset in (0.301, 0.699):
                v = float(decade) + offset
                if minVal - 0.01 <= v <= maxVal + 0.01:
                    minor.append(v)
        return [(1.0, major), (0.301, minor)]

    def tickStrings(self, values, scale, spacing):
        if not self.logMode:
            return super().tickStrings(values, scale, spacing)
        strings = []
        for v in values:
            if abs(v - round(v)) < 0.05:          # decade tick → show label
                pwr = int(round(v))
                val = 10.0 ** pwr
                if 0.001 <= abs(val) <= 999:
                    strings.append(f'{val:g}')    # 0.001 … 999
                else:
                    strings.append(f'1e{pwr}')   # 1e-4, 1e3, …
            else:
                strings.append('')               # minor tick → no label
        return strings


# RadiusAxisItem imported from pyirena.gui.sas_plot

# ─────────────────────────────────────────────────────────────────────────────
# SizesFitGraphWindow
# ─────────────────────────────────────────────────────────────────────────────

class SizesFitGraphWindow(QWidget):
    """
    pyqtgraph window with three stacked plots:
      - Row 0 (50%): I(Q) vs Q, log-log, with two draggable cursors
      - Row 1 (12%): Residuals vs Q, log-x linear-y
      - Row 2 (38%): Size distribution P(r) vs r, linear-linear
    Plus a status message label at the bottom.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self.data_folder = None
        self._itx_technique = 'Sizes'      # ITX export → root:Sizes:<sample>
        self._itx_sample_label = None      # set to current sample in plot_data
        self._data_item = None
        self._error_item = None
        self._fit_item = None
        self._corrected_item = None    # I(Q) minus complex background
        self._complex_bg_item = None   # Complex background model curve
        self._resid_item = None
        self._dist_item = None
        self._dist_unc_item = None     # Distribution uncertainty error bars
        self._trust_bar_item = None    # Trust-region color bar on distribution plot
        self._cursor_a = None
        self._cursor_b = None
        self._result_text_items = []   # pyqtgraph TextItems for "Results to graph"
        self.init_ui()

    def init_ui(self):
        layout = QVBoxLayout()
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(2)

        # ── pyqtgraph widget ─────────────────────────────────────────────────
        self.graphics_layout = pg.GraphicsLayoutWidget()
        self.graphics_layout.setBackground('w')

        # Create three plot areas with custom decade-only log axes
        self.main_plot = self.graphics_layout.addPlot(
            row=0, col=0,
            axisItems={
                'left':   LogDecadeAxis(orientation='left'),
                'bottom': LogDecadeAxis(orientation='bottom'),
                'top':    RadiusAxisItem(orientation='top'),
            }
        )
        self.residuals_plot = self.graphics_layout.addPlot(
            row=1, col=0,
            axisItems={
                'bottom': LogDecadeAxis(orientation='bottom'),
            }
        )
        self.distribution_plot = self.graphics_layout.addPlot(
            row=2, col=0,
            axisItems={
                'bottom': LogDecadeAxis(orientation='bottom'),
            }
        )

        # Height ratios  5 : 1 : 4  ≈ 50% : 10% : 40%
        gl = self.graphics_layout.ci.layout
        gl.setRowStretchFactor(0, 6)
        gl.setRowStretchFactor(1, 1)
        gl.setRowStretchFactor(2, 3)

        # Link residuals X-axis to main plot so zooming/panning stays in sync
        self.residuals_plot.setXLink(self.main_plot)
        # Keep a view the user zoomed into across fit redraws.
        for _plot in (self.main_plot, self.residuals_plot, self.distribution_plot):
            track_user_view(_plot)

        # ── Main I(Q) plot  (log-log) ────────────────────────────────────────
        self.main_plot.setLogMode(x=True, y=True)
        add_slope_line_menu(self.main_plot)
        # Use units IN the label string — avoids pyqtgraph's SI-prefix auto-scaling
        self.main_plot.setLabel('left',   'I  (cm⁻¹)')
        self.main_plot.setLabel('bottom', 'Q  (Å⁻¹)')
        self.main_plot.showAxis('top')
        self.main_plot.setLabel('top', 'Radius  (Å)')
        self.main_plot.showGrid(x=True, y=True, alpha=0.3)
        self.main_plot.addLegend(offset=(10, 10), labelTextSize='14pt', labelTextColor='k')
        _style_axes(self.main_plot)
        top_ax = self.main_plot.getAxis('top')
        top_ax.setPen(pg.mkPen('k'))
        top_ax.setTextPen(pg.mkPen('k'))
        top_ax.enableAutoSIPrefix(False)
        self.main_plot.getAxis('left').setWidth(65)

        # ── Residuals plot  (log-x, linear-y) ───────────────────────────────
        self.residuals_plot.setLogMode(x=True, y=False)
        self.residuals_plot.setLabel('left',   "Residuals r' (rescaled)")
        self.residuals_plot.setLabel('bottom', 'Q  (Å⁻¹)')
        self.residuals_plot.showGrid(x=True, y=True, alpha=0.3)
        self._zero_line = pg.InfiniteLine(
            pos=0, angle=0,
            pen=pg.mkPen('k', width=1, style=Qt.PenStyle.DashLine)
        )
        self.residuals_plot.addItem(self._zero_line)
        _style_axes(self.residuals_plot)
        self.residuals_plot.getAxis('left').setWidth(65)

        # ── Distribution plot  (log-x, linear-y — r in Å) ───────────────────
        self.distribution_plot.setLogMode(x=True, y=False)
        self.distribution_plot.setLabel('left',   'P(r)  (a.u.)')
        self.distribution_plot.setLabel('bottom', 'r  (Å)')
        self.distribution_plot.showGrid(x=True, y=True, alpha=0.3)
        self.distribution_plot.addLegend(offset=(10, 10), labelTextSize='14pt', labelTextColor='k')
        _style_axes(self.distribution_plot)
        self.distribution_plot.getAxis('left').setWidth(65)

        # Shared export menu (clipboard, image, whole window, curve CSV, ITX)
        for _plot, _stem in [
            (self.main_plot,         'sizes_iq'),
            (self.residuals_plot,    'sizes_residuals'),
            (self.distribution_plot, 'sizes_dist'),
        ]:
            attach_plot_export(_plot, self, _stem, window=self.graphics_layout)

        layout.addWidget(self.graphics_layout)

        # ── Status message (QTextEdit so the user can select/copy text) ─────────
        self.status_message = QTextEdit("")
        self.status_message.setReadOnly(True)
        self.status_message.setMaximumHeight(60)
        self.status_message.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.status_message.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.status_message.setStyleSheet("""
            QTextEdit {
                color: #2c3e50;
                background-color: #f8f9fa;
                border: 1px solid #dee2e6;
                border-radius: 3px;
                padding: 4px 8px;
                font-size: 11px;
            }
        """)
        layout.addWidget(self.status_message)

        self.setLayout(layout)

    # ── Cursor management ────────────────────────────────────────────────────

    def _ensure_cursors(self, q_array=None):
        """Add draggable vertical cursor lines to main plot if not yet done."""
        if self._cursor_a is not None:
            return
        # Default positions: 10th and 90th percentile of Q
        if q_array is not None and len(q_array) > 2:
            lo = float(np.log10(q_array[len(q_array) // 10]))
            hi = float(np.log10(q_array[9 * len(q_array) // 10]))
        else:
            lo, hi = -3.0, -0.5   # log10 values in log mode

        self._cursor_a = pg.InfiniteLine(
            pos=lo, angle=90, movable=True,
            pen=pg.mkPen('#e74c3c', width=2),
            label='A', labelOpts={'color': '#e74c3c', 'position': 0.92}
        )
        self._cursor_b = pg.InfiniteLine(
            pos=hi, angle=90, movable=True,
            pen=pg.mkPen('#3498db', width=2),
            label='B', labelOpts={'color': '#3498db', 'position': 0.85}
        )
        self.main_plot.addItem(self._cursor_a)
        self.main_plot.addItem(self._cursor_b)
        if q_array is not None and len(q_array) > 2:
            # The defaults sit on data points: remember them exactly.
            place_log_cursor(self._cursor_a, float(q_array[len(q_array) // 10]))
            place_log_cursor(self._cursor_b, float(q_array[9 * len(q_array) // 10]))

    def get_cursor_range(self):
        """Return (q_min, q_max) from cursors, or None if not initialized.
        Values are in linear Q space (cursors live in log10 space)."""
        if self._cursor_a is None or self._cursor_b is None:
            return None
        a = log_cursor_q(self._cursor_a)
        b = log_cursor_q(self._cursor_b)
        return min(a, b), max(a, b)

    def set_cursor_range(self, q_min: float, q_max: float):
        """Set cursor positions from linear Q values.
        Must be called after data has been loaded (cursors must exist)."""
        if self._cursor_a is not None and q_min > 0 and q_max > 0:
            place_log_cursor(self._cursor_a, min(q_min, q_max))
            place_log_cursor(self._cursor_b, max(q_min, q_max))

    # ── Plot methods ─────────────────────────────────────────────────────────

    def init_plots(self):
        """Clear all plots completely, then restore persistent overlays."""
        # Clear legends before clearing items (prevents duplicate legend entries)
        for plot in (self.main_plot, self.distribution_plot):
            if getattr(plot, 'legend', None) is not None:
                plot.legend.clear()

        # Remove all plot items (fastest + most reliable approach)
        self.main_plot.clear()
        self.residuals_plot.clear()
        self.distribution_plot.clear()

        # Restore zero reference line on residuals
        self._zero_line = pg.InfiniteLine(
            pos=0, angle=0,
            pen=pg.mkPen('k', width=1, style=Qt.PenStyle.DashLine)
        )
        self.residuals_plot.addItem(self._zero_line)

        # Restore cursors (they are persistent objects; clear() removed them)
        if self._cursor_a is not None:
            self.main_plot.addItem(self._cursor_a)
        if self._cursor_b is not None:
            self.main_plot.addItem(self._cursor_b)

        # Reset tracked item references
        self._data_item = None
        self._error_item = None
        self._fit_item = None
        self._corrected_item = None
        self._complex_bg_item = None
        self._resid_item = None
        self._dist_item = None
        self._dist_unc_item = None
        self._trust_bar_item = None

    def plot_data(self, q, intensity, error=None, label='Data'):
        """Plot I(Q) data on the main plot with optional error bars.

        Pass linear Q and intensity values — pyqtgraph applies log10 internally
        when the plot is in log mode.  Robust Y-range is set automatically to
        avoid a single bad low-intensity point compressing the view.
        """
        q_ = np.asarray(q, dtype=float)
        I_ = np.asarray(intensity, dtype=float)
        self._itx_sample_label = label     # route ITX export into this sample's folder

        # Error bars drawn first so data symbols render on top.
        # Use the same NaN-separated line-segment approach as unified_fit.py:
        # pass raw (linear) data coordinates to a plot() call — pyqtgraph
        # applies log10 internally, so the vertical bars are correct in log-log.
        if error is not None:
            err_ = np.asarray(error, dtype=float)
            cap_width_log = 0.05   # 5% multiplicative cap half-width in log space

            x_lines = []
            y_lines = []
            for i in range(len(q_)):
                if q_[i] <= 0 or I_[i] <= 0 or err_[i] <= 0:
                    continue
                y_top    = I_[i] + err_[i]
                y_bottom = max(I_[i] - err_[i], I_[i] * 0.001)

                # Vertical bar
                x_lines.extend([q_[i], q_[i], np.nan])
                y_lines.extend([y_bottom, y_top, np.nan])

                # Horizontal caps (symmetric in log space)
                x_left  = q_[i] / (1 + cap_width_log)
                x_right = q_[i] * (1 + cap_width_log)
                x_lines.extend([x_left, x_right, np.nan])
                y_lines.extend([y_top, y_top, np.nan])
                x_lines.extend([x_left, x_right, np.nan])
                y_lines.extend([y_bottom, y_bottom, np.nan])

            if x_lines:
                self._error_item = self.main_plot.plot(
                    x_lines, y_lines,
                    pen=pg.mkPen('#7f8c8d', width=1),
                    connect='finite',
                )

        # Data symbols (pyqtgraph handles log10 transform automatically)
        self._data_item = self.main_plot.plot(
            q_, I_,
            pen=None, symbol='o', symbolSize=4,
            symbolPen=pg.mkPen('#2c3e50', width=1),
            symbolBrush=pg.mkBrush('#2c3e50'),
            name=label,
        )
        # Record the uncertainties so CSV/ITX export a dY column; the drawn
        # error bars are NaN-separated segments and cannot be read back.
        if error is not None:
            tag_curve_uncertainty(self._data_item, np.asarray(error, dtype=float))
        self._ensure_cursors(q_)
        # Same data redrawn after a fit: keep a view the user zoomed into.
        if note_plotted_data(self.main_plot, q_, I_):
            reset_user_view(self.residuals_plot, self.distribution_plot)
        if not user_view_active(self.main_plot):
            self._set_robust_y_range(I_, q_)

    def _set_robust_y_range(self, intensity, q=None):
        """Set Y range (and optionally x range) of main plot to percentile-based bounds.

        Excludes extreme outlier data points from the initial view and sets hard
        ViewBox limits so the user cannot accidentally zoom to astronomically large
        or small values (e.g. from cosmic rays, uncalibrated detectors, Bragg peaks).
        """
        valid = (np.asarray(intensity) > 0) & np.isfinite(intensity)
        if np.sum(valid) < 3:
            return
        log_i = np.log10(np.asarray(intensity)[valid])
        lo = np.percentile(log_i, 2) - 0.5    # 2nd percentile minus half-decade
        hi = np.max(log_i) + 0.2   # 100th percentile plus 0.2-decade
        # In pyqtgraph log mo
        # de the ViewBox coordinate space is log10(data),
        # so we pass log10 values directly to setYRange.
        self.main_plot.setYRange(lo, hi, padding=0)
        # Hard y limits: 3 extra decades of zoom room beyond the percentile range.
        limits = dict(yMin=lo - 3, yMax=hi + 3)
        # Hard x limits: nearest full decade beyond data Q range, plus 1 decade slack.
        # e.g. data 0.003–0.8 → hard limits 0.0001–10 (log10 coords: -4 to 1).
        if q is not None:
            valid_q = np.asarray(q)
            valid_q = valid_q[(valid_q > 0) & np.isfinite(valid_q)]
            if len(valid_q) >= 2:
                limits['xMin'] = int(np.floor(np.log10(float(valid_q.min())))) - 1
                limits['xMax'] = int(np.ceil(np.log10(float(valid_q.max())))) + 1
                # Visible x range = data Q span, so a zoom left over from the
                # previous data set does not carry over to new data.
                self.main_plot.setXRange(
                    np.log10(float(valid_q.min())),
                    np.log10(float(valid_q.max())),
                    padding=0.05,
                )
        self.main_plot.getViewBox().setLimits(**limits)

    def update_error_bars(self, q, intensity, error):
        """Redraw only the error bars without touching data or fit lines.

        Call this when the Error scale changes so the user can immediately see
        what the scaled uncertainties look like before running a new fit.
        """
        # Remove old error bar item
        if self._error_item is not None:
            try:
                self.main_plot.removeItem(self._error_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self._error_item = None

        if error is None:
            return

        q_   = np.asarray(q,         dtype=float)
        I_   = np.asarray(intensity,  dtype=float)
        err_ = np.asarray(error,      dtype=float)
        cap_width_log = 0.05

        x_lines, y_lines = [], []
        for i in range(len(q_)):
            if q_[i] <= 0 or I_[i] <= 0 or err_[i] <= 0:
                continue
            y_top    = I_[i] + err_[i]
            y_bottom = max(I_[i] - err_[i], I_[i] * 0.001)
            x_lines.extend([q_[i], q_[i], np.nan])
            y_lines.extend([y_bottom, y_top, np.nan])
            x_left  = q_[i] / (1 + cap_width_log)
            x_right = q_[i] * (1 + cap_width_log)
            x_lines.extend([x_left, x_right, np.nan])
            y_lines.extend([y_top, y_top, np.nan])
            x_lines.extend([x_left, x_right, np.nan])
            y_lines.extend([y_bottom, y_bottom, np.nan])

        if x_lines:
            self._error_item = self.main_plot.plot(
                x_lines, y_lines,
                pen=pg.mkPen('#7f8c8d', width=1),
                connect='finite',
            )

    def plot_fit(self, q, intensity_model, label='Fitted Model'):
        """Plot model I(Q) on main plot."""
        if self._fit_item is not None:
            try:
                self.main_plot.removeItem(self._fit_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
        self._fit_item = self.main_plot.plot(
            q, intensity_model,
            pen=pg.mkPen('#e74c3c', width=4),
            name=label
        )

    def plot_residuals(self, q, residuals):
        """Plot residuals on residuals plot."""
        if self._resid_item is not None:
            try:
                self.residuals_plot.removeItem(self._resid_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
        self._resid_item = self.residuals_plot.plot(
            q, residuals,
            pen=None, symbol='o', symbolSize=3,
            symbolPen=pg.mkPen('#7f8c8d', width=1),
            symbolBrush=pg.mkBrush('#7f8c8d')
        )

    def plot_distribution(self, r, distribution, label='P(r)'):
        """Plot size distribution as a bar chart with green slanted-line fill.

        ``stepMode=True`` (boolean) is used instead of the string ``'center'``
        for compatibility with all pyqtgraph versions: it requires the x array
        to have N+1 elements (bin edges) while y has N elements (bar heights).
        Bin edges are computed as geometric midpoints in log space so that
        log-spaced bins appear as equal-width bars on the log-x axis.
        """
        if self._dist_item is not None:
            try:
                self.distribution_plot.removeItem(self._dist_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            if (hasattr(self.distribution_plot, 'legend')
                    and self.distribution_plot.legend is not None):
                try:
                    self.distribution_plot.legend.removeItem(self._dist_item)
                except Exception:
                    log.debug("suppressed exception", exc_info=True)

        r = np.asarray(r, dtype=float).ravel()
        y = np.asarray(distribution, dtype=float).ravel()

        # Build N+1 bin edges in log10 space from N bin centres.
        # PlotCurveItem added via addItem() does NOT inherit the plot's log mode:
        # setLogMode() is only applied to items present when PlotItem.setLogMode()
        # is called, and PlotCurveItem doesn't even have that method in most
        # pyqtgraph versions.  Instead we pass x data already in log10 space,
        # which is exactly what the ViewBox expects when in log-x mode.
        if len(r) >= 2:
            log_r = np.log10(np.maximum(r, 1e-300))
            log_edges = np.empty(len(r) + 1)
            log_edges[1:-1] = 0.5 * (log_r[:-1] + log_r[1:])
            log_edges[0]  = log_r[0]  - 0.5 * (log_r[1]  - log_r[0])
            log_edges[-1] = log_r[-1] + 0.5 * (log_r[-1] - log_r[-2])
        else:
            log_r = np.log10(np.maximum(r, 1e-300))
            log_edges = np.array([log_r[0] - np.log10(1.2), log_r[0] + np.log10(1.2)])

        green_brush = QBrush(QColor(0, 160, 0, 230), Qt.BrushStyle.BDiagPattern)
        self._dist_item = pg.PlotCurveItem(
            log_edges,           # already in log10 space — ViewBox renders directly
            y,
            stepMode=True,       # boolean True: compatible with all pyqtgraph versions
            fillLevel=0,
            brush=green_brush,
            pen=pg.mkPen('#006400', width=1),
        )
        # The distribution is a stepMode PlotCurveItem whose x data is in log10
        # space with N+1 bin edges — neither a PlotDataItem nor in linear units,
        # so the generic ITX exporter cannot read it.  Attach the linear bin
        # centres + P(r) so ``save_itx_from_plot`` can export it directly.
        self._dist_item._itx_export = {
            'name': label or 'SizeDistribution',
            'x': r.copy(),
            'y': y.copy(),
        }
        self.distribution_plot.addItem(self._dist_item)

        # ── Axis ranges ──────────────────────────────────────────────────────
        # addItem() does not trigger autoRange; set ranges explicitly —
        # unless the user has zoomed in, then their view stays.
        if user_view_active(self.distribution_plot):
            if (hasattr(self.distribution_plot, 'legend')
                    and self.distribution_plot.legend is not None):
                self.distribution_plot.legend.addItem(self._dist_item, label)
            return
        # distribution_plot is in log-x mode so setXRange takes log10 values.
        x_lo = float(log_edges[0])
        x_hi = float(log_edges[-1])
        self.distribution_plot.setXRange(x_lo, x_hi, padding=0.02)

        # Y: bars extend from 0 to max(P(r)); show a small margin above.
        y_max = float(np.max(y)) if len(y) > 0 else 1.0
        if y_max <= 0:
            y_max = 1.0
        self.distribution_plot.setYRange(0, y_max * 1.15, padding=0)

        if (hasattr(self.distribution_plot, 'legend')
                and self.distribution_plot.legend is not None):
            self.distribution_plot.legend.addItem(self._dist_item, label)

    def plot_distribution_uncertainty(self, r, dist_mean, dist_std):
        """Overlay ±1σ error bars on the distribution plot.

        Uses NaN-separated line segments.  The distribution plot is in log-x
        mode and ``.plot()`` items get log10 applied automatically by pyqtgraph,
        so we pass LINEAR r values here.
        """
        if self._dist_unc_item is not None:
            try:
                self.distribution_plot.removeItem(self._dist_unc_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self._dist_unc_item = None

        r = np.asarray(r, dtype=float).ravel()
        mean = np.asarray(dist_mean, dtype=float).ravel()
        std = np.asarray(dist_std, dtype=float).ravel()

        if len(r) < 2:
            return

        # Cap half-width in linear r space: ~5% of neighbouring spacing
        dr_half = np.zeros(len(r))
        dr_half[0]  = 0.05 * (r[1] - r[0])
        dr_half[-1] = 0.05 * (r[-1] - r[-2])
        dr_half[1:-1] = 0.05 * 0.5 * (r[2:] - r[:-2])

        x_lines, y_lines = [], []
        for i in range(len(r)):
            if std[i] <= 0 or not np.isfinite(mean[i]) or r[i] <= 0:
                continue
            y_top = mean[i] + std[i]
            y_bot = max(0.0, mean[i] - std[i])
            # Vertical bar
            x_lines.extend([r[i], r[i], np.nan])
            y_lines.extend([y_bot, y_top, np.nan])
            # Horizontal caps
            x_lines.extend([r[i] - dr_half[i], r[i] + dr_half[i], np.nan])
            y_lines.extend([y_top, y_top, np.nan])
            x_lines.extend([r[i] - dr_half[i], r[i] + dr_half[i], np.nan])
            y_lines.extend([y_bot, y_bot, np.nan])

        if x_lines:
            self._dist_unc_item = self.distribution_plot.plot(
                x_lines, y_lines,
                pen=pg.mkPen('#2c7a2c', width=1),
                connect='finite',
            )

    def update_trust_bar(self, r, q_min, q_max):
        """Add or update the trust-region color bar on the distribution plot.

        Reproduces Igor's IR1R_AddTrustRanges logic: a thin colored bar at the
        top of the P(r) plot, green in the trusted radius range with smooth
        red→green→red transitions at the boundaries.

        Trust boundaries (converted from Igor's diameter formulas to radius):
          small-r trust start : 0.9 × π / Q_max  (≈ 0.9 × Nyquist radius)
          large-r trust end   : 0.475 × π / Q_min (≈ 0.475 × Guinier radius)
        Transition widths follow Igor's WideSmallSizes=0.66 / WideLargeSizes=1.1
        index-fraction factors and are smoothed with a 1/25-width uniform filter.
        """
        # Remove old bar
        if self._trust_bar_item is not None:
            try:
                self.distribution_plot.removeItem(self._trust_bar_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self._trust_bar_item = None

        if r is None or len(r) < 2 or q_min is None or q_max is None:
            return
        if q_min <= 0 or q_max <= 0:
            return

        r_arr = np.asarray(r, dtype=float).ravel()
        n = len(r_arr)

        # ── Trust boundaries in radius space ────────────────────────────────
        r_trust_small = 0.9  * np.pi / q_max   # inner small-r edge (green starts)
        r_trust_large = 0.475 * np.pi / q_min  # inner large-r edge (green ends)

        idx_small = int(np.searchsorted(r_arr, r_trust_small))
        idx_large = int(np.searchsorted(r_arr, r_trust_large))

        # Wide (transition) boundaries — index-fraction, same as Igor
        idx_small_wide = max(0, int(0.66 * idx_small))
        idx_large_wide = min(n - 1, int(1.1 * max(idx_large, 0)))

        # Clamp
        idx_small = min(max(idx_small, 0), n - 1)
        idx_large = min(max(idx_large, 0), n - 1)

        # ── Trust value array: 0=red, 1=transition, 2=green ─────────────────
        trust = np.zeros(n)
        if idx_small < idx_large:
            trust[idx_small:idx_large + 1] = 2.0
        trust[idx_small_wide:idx_small] = 1.0
        if idx_large < n - 1:
            trust[idx_large:idx_large_wide + 1] = 1.0

        from scipy.ndimage import uniform_filter1d
        trust = uniform_filter1d(trust, size=max(1, n // 25))

        # ── Map trust [0,2] → RGBA  (0=red, 1=yellow, 2=green) ─────────────
        t = np.clip(trust, 0.0, 2.0)
        rgba = np.zeros((n, 1, 4), dtype=np.uint8)
        rgba[:, 0, 3] = 220
        # Red: 255 for t≤1, then fades to 0 at t=2
        rgba[:, 0, 0] = np.clip(255 * np.where(t <= 1, 1.0, 2.0 - t), 0, 255).astype(np.uint8)
        # Green: rises from 0 to 255 as t goes 0→1, stays 255 for t≥1
        rgba[:, 0, 1] = np.clip(255 * np.minimum(t, 1.0), 0, 255).astype(np.uint8)

        # ── Position ImageItem in ViewBox (log10-r, linear-y) coords ────────
        log_r = np.log10(np.maximum(r_arr, 1e-300))
        x_lo = float(log_r[0])
        x_hi = float(log_r[-1])

        vb_range = self.distribution_plot.getViewBox().viewRange()
        y_lo_vb, y_hi_vb = vb_range[1]
        bar_height = (y_hi_vb - y_lo_vb) * 0.035
        bar_bottom = y_hi_vb - bar_height * 1.3

        img = pg.ImageItem()
        img.setImage(rgba)
        tr = QTransform()
        tr.translate(x_lo, bar_bottom)
        tr.scale((x_hi - x_lo) / n, bar_height)
        img.setTransform(tr)
        self.distribution_plot.addItem(img)
        self._trust_bar_item = img

    def plot_corrected_data(self, q, I_corrected, label='I−bg'):
        """Plot background-corrected data (I − complex background) as blue triangles.

        Replaces any existing corrected-data item.
        """
        if self._corrected_item is not None:
            try:
                self.main_plot.removeItem(self._corrected_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            if (hasattr(self.main_plot, 'legend')
                    and self.main_plot.legend is not None):
                try:
                    self.main_plot.legend.removeItem(self._corrected_item)
                except Exception:
                    log.debug("suppressed exception", exc_info=True)
        q_ = np.asarray(q, dtype=float)
        I_ = np.asarray(I_corrected, dtype=float)
        self._corrected_item = self.main_plot.plot(
            q_, I_,
            pen=None, symbol='t', symbolSize=5,
            symbolPen=pg.mkPen('#2980b9', width=1),
            symbolBrush=pg.mkBrush('#2980b9'),
            name=label,
        )

    def plot_complex_background(self, q, bg_values, label='Complex bg'):
        """Plot the complex background model as a dashed grey line.

        Replaces any existing background-model item.
        """
        if self._complex_bg_item is not None:
            try:
                self.main_plot.removeItem(self._complex_bg_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            if (hasattr(self.main_plot, 'legend')
                    and self.main_plot.legend is not None):
                try:
                    self.main_plot.legend.removeItem(self._complex_bg_item)
                except Exception:
                    log.debug("suppressed exception", exc_info=True)
        q_ = np.asarray(q, dtype=float)
        bg_ = np.asarray(bg_values, dtype=float)
        # Only plot positive background values (log-log plot requires y > 0)
        valid = (bg_ > 0) & np.isfinite(bg_) & (q_ > 0)
        if np.any(valid):
            self._complex_bg_item = self.main_plot.plot(
                q_[valid], bg_[valid],
                pen=pg.mkPen('#95a5a6', width=1.5,
                             style=Qt.PenStyle.DashLine),
                name=label,
            )

    # ── Status helpers ───────────────────────────────────────────────────────

    def show_message(self, text, color='#2c3e50'):
        print(text)   # always echo to terminal so messages can be copy-pasted there too
        self.status_message.setPlainText(text)
        self.status_message.setStyleSheet(f"""
            QTextEdit {{
                color: {color};
                background-color: #f8f9fa;
                border: 1px solid #dee2e6;
                border-radius: 3px;
                padding: 4px 8px;
                font-size: 11px;
            }}
        """)

    def show_error_message(self, text):
        self.show_message(text, '#c0392b')

    def show_success_message(self, text):
        self.show_message(text, '#27ae60')

    # ── Result text annotations (Results to graph) ──────────────────────────

    def clear_result_text_annotations(self):
        """Remove all result text annotations from the main I(Q) plot."""
        for text_item in self._result_text_items:
            self.main_plot.removeItem(text_item)
        self._result_text_items = []

    def add_result_text_annotation(self, q_pos, y_pos, text, color='black'):
        """Add a text box with fit-result values on the main I(Q) plot.

        The main plot is in log-log mode, so the (q_pos, y_pos) inputs are
        in *linear* coordinates and are converted to log10 internally —
        matches the convention used by ``UnifiedFitGraphWindow``.
        """
        if q_pos is None or not np.isfinite(q_pos) or q_pos <= 0:
            q_pos = 1e-10
        if y_pos is None or not np.isfinite(y_pos) or y_pos <= 0:
            y_pos = 1e-10

        text_item = pg.TextItem(
            text=text,
            color=color,
            anchor=(0, 1),
            fill=pg.mkBrush(255, 255, 255, 200),  # near-opaque white
            border=pg.mkPen(color='black', width=1),
        )
        text_item.setPos(np.log10(q_pos), np.log10(y_pos))
        self.main_plot.addItem(text_item)
        self._result_text_items.append(text_item)


def _style_axes(plot_item):
    """Apply white background / black axes styling and disable SI prefix scaling."""
    for side in ('left', 'bottom'):
        ax = plot_item.getAxis(side)
        ax.setPen(pg.mkPen('k'))
        ax.setTextPen(pg.mkPen('k'))
        ax.enableAutoSIPrefix(False)   # prevents '1 GCm⁻¹' style mangling


# ─────────────────────────────────────────────────────────────────────────────
# SizesFitPanel
# ─────────────────────────────────────────────────────────────────────────────

class SizesFitPanel(SeriesHostMixin, FitStampMixin, SlitSmearingMixin, QWidget):
    # Series drawer (gui/series/): "Fit" is Fit Cmplx. Bckg. & Sizes, which runs
    # the checked power-law/background pre-fits first, as batch does (fit-runner D4).
    _series_tool_key = "sizes"
    _series_fit_method = "fit_all_action"

    #: Explains Rg since 1.5.0 (year-end review 52).
    _RG_TOOLTIP = ("Guinier radius of gyration of the fitted particles: what a "
                   "Guinier fit to the model extended to Q → 0 gives, for the "
                   "chosen shape. Dominated by the largest particles.\n"
                   "Before 1.5.0 (and in Igor Irena) \"Rg\" was the "
                   "volume-weighted RMS radius, shown below after a fit.")
    _series_store_method = "store_results_to_file"
    _series_result_attr = "fit_result"
    # Not fit inputs: changing them does not change the stored fit (#27).
    _FIT_STAMP_IGNORE = ("unc_n_runs", "load_slit_smeared")

    """
    Main Sizes Distribution panel for pyIrena.

    Left panel: all model controls (shape, grid, method, results).
    Right panel: SizesFitGraphWindow (3-plot layout).
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self.graph_window = None
        self.data = None
        self.fit_result = None
        self._last_distribution = None      # Tuple (r, P) from last fit/compute
        self._param_backup = None           # For revert functionality
        self._pending_cursor_q_range = None # Q range restored after data load
        self._mc_rg_std = None              # MC scalar uncertainties (None until MC run)
        self._mc_vf_std = None
        self._mc_pr_std = None
        self._mc_dist_std = None
        self._mc_summary = None
        self._feature_dialog = None         # Feature Identifier (non-modal)

        self.state_manager = StateManager()
        self.sizes = SizesDistribution()

        self.init_ui()
        # Fits and MC run on a worker thread (issue #38); these stay disabled
        # meanwhile so nothing is started twice.
        self._jobs = FitJobRunner(self, lock=[
            self.fit_button, self.fit_all_button, self.fit_pl_button,
            self.fit_bg_button, self.graph_button, self.revert_button,
            self.store_file_button, self.load_setup_button,
            self.import_params_button, self.reset_button,
            self.uncertainty_button, self.results_to_graph_button,
        ])
        # Open / drag-and-drop stay off while a job runs, and a job that
        # finishes after new data arrived is dropped (review #26).
        self._jobs.add_lock(self.data_loader)
        self.load_state()

    # ── UI construction ──────────────────────────────────────────────────────

    def init_ui(self):
        self.setWindowTitle("pyIrena - Size Distribution")

        main_splitter = QSplitter(Qt.Orientation.Horizontal)

        left_panel = self._create_control_panel()
        main_splitter.addWidget(left_panel)

        self.graph_window = SizesFitGraphWindow()
        main_splitter.addWidget(self.graph_window)

        main_splitter.setSizes([420, 800])
        # Control panel keeps its width on window resize (stretch 0); the graph
        # absorbs the extra space (stretch 1).  The splitter handle stays
        # draggable so the user can still widen the controls when needed.
        main_splitter.setStretchFactor(0, 0)
        main_splitter.setStretchFactor(1, 1)
        self.main_splitter = main_splitter

        root_layout = QVBoxLayout()
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.addWidget(main_splitter)
        self.setLayout(root_layout)

        self.setMinimumSize(1200, 960)
        self.resize(1200, 960)

        # Reopen where the user left it (Shift while opening = defaults).
        install_window_state(self, 'sizes_panel',
                             splitters={'main': main_splitter})
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)
        # Series drawer (hidden until its button on the loader row is pressed).
        attach_series_drawer(self, main_splitter)

    def _open_feature_identifier(self):
        """Open the Feature Identifier dialog (non-modal) for the loaded data."""
        if self.data is None or self.data.get("Q") is None:
            QMessageBox.information(
                self, "No data",
                "Load a dataset into the Size Distribution panel before running "
                "feature detection."
            )
            return
        if self._feature_dialog is None:
            from pyirena.gui.sizes_feature_identifier import (
                SizesFeatureIdentifierDialog,
            )
            self._feature_dialog = SizesFeatureIdentifierDialog(self)
        self._feature_dialog.show()
        self._feature_dialog.raise_()
        self._feature_dialog.activateWindow()

    def _create_control_panel(self) -> QWidget:
        """Build the left control panel (tabbed) inside a scroll area."""
        # 420 px is the comfortable default, but the panel is user-widenable via
        # the splitter (Preferred policy, minimum-but-not-fixed width) so wider
        # controls are never clipped.
        outer = QWidget()
        outer.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        outer.setMinimumWidth(420)

        outer_layout = QVBoxLayout(outer)
        outer_layout.setContentsMargins(0, 0, 0, 0)
        outer_layout.setSpacing(0)

        # Scroll area so controls don't get clipped on short screens.  Allow a
        # horizontal scrollbar as a last resort if the panel is dragged narrow.
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        scroll.setFrameShape(QFrame.Shape.NoFrame)

        inner = QWidget()
        layout = QVBoxLayout(inner)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(6)

        # ── Title + Help button ──────────────────────────────────────────────
        title = QLabel("Sizes Distribution Input")
        title.setStyleSheet(
            "font-size: 14px; font-weight: bold; color: #2c3e50;"
        )
        # Identify Features button — opens the (non-modal) Feature Identifier,
        # which segments the I(Q) and shows the size-distribution recommendation.
        self.identify_features_btn = QPushButton("Identify Features…")
        self.identify_features_btn.setFixedHeight(26)
        set_button_role(self.identify_features_btn, 'tool', 'large')
        self.identify_features_btn.setToolTip(
            "Open the Feature Identifier — segments the data's log-log slope\n"
            "profile and shows the recommended size-distribution setup\n"
            "(radius grid, inversion Q-range, background windows) plus a\n"
            "suitability verdict.  Visualisation only; does not modify your fit."
        )
        self.identify_features_btn.clicked.connect(self._open_feature_identifier)

        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("size_distribution")))
        )
        title_row = QHBoxLayout()
        title_row.setContentsMargins(0, 0, 0, 0)
        title_row.setSpacing(4)
        title_row.addWidget(title, 1)
        title_row.addWidget(self.identify_features_btn)
        title_row.addWidget(self._help_btn)
        layout.addLayout(title_row)

        # ── Data file loader ────────────────────────────────────────────────
        self.data_loader = DataFileLoaderRow(state_manager=self.state_manager)
        self.data_loader.data_loaded.connect(self._on_loader_data_loaded)
        layout.addWidget(self.data_loader)
        self._build_slit_row(layout)

        # ── Tab widget ───────────────────────────────────────────────────────
        tabs = QTabWidget()
        tabs.setDocumentMode(True)

        # ════════════════════ SIZES TAB ══════════════════════════════════════
        sizes_tab = QWidget()
        sizes_layout = QVBoxLayout(sizes_tab)
        sizes_layout.setContentsMargins(4, 6, 4, 4)
        sizes_layout.setSpacing(6)

        # ── Shape group ───────────────────────────────────────────────────
        shape_box = QGroupBox("Particle Shape")
        shape_layout = QVBoxLayout(shape_box)
        shape_layout.setSpacing(4)

        row = QHBoxLayout()
        row.addWidget(QLabel("Particle type:"))
        self.shape_combo = QComboBox()
        self.shape_combo.addItems(["sphere", "spheroid"])
        self.shape_combo.currentTextChanged.connect(self._on_shape_changed)
        row.addWidget(self.shape_combo)
        row.addStretch()
        shape_layout.addLayout(row)

        row2 = QHBoxLayout()
        self.aspect_label = QLabel("Aspect ratio:")
        row2.addWidget(self.aspect_label)
        self.aspect_ratio_edit = ScrubbableLineEdit("1.5")
        self.aspect_ratio_edit.setValidator(QDoubleValidator(0.01, 1000.0, 6))
        self.aspect_ratio_edit.setMaximumWidth(90)
        self.aspect_ratio_edit.editingFinished.connect(self._on_param_changed)
        row2.addWidget(self.aspect_ratio_edit)
        row2.addStretch()
        shape_layout.addLayout(row2)

        row3 = QHBoxLayout()
        row3.addWidget(QLabel("Contrast (Δρ²):"))
        self.contrast_edit = ScrubbableLineEdit("1.0")
        self.contrast_edit.setValidator(QDoubleValidator(0.0, 1e10, 6))
        self.contrast_edit.setMaximumWidth(90)
        self.contrast_edit.editingFinished.connect(self._on_param_changed)
        row3.addWidget(self.contrast_edit)
        row3.addWidget(QLabel("×10²⁰ cm⁻⁴"))
        row3.addStretch()
        shape_layout.addLayout(row3)

        sizes_layout.addWidget(shape_box)

        # ── Q range display (from cursors) ────────────────────────────────
        q_box = QGroupBox("Q Range (cursors)")
        q_layout = QVBoxLayout(q_box)
        q_layout.setSpacing(3)

        q_row = QHBoxLayout()
        q_row.addWidget(QLabel("Q min:"))
        self.qmin_display = QLineEdit("—")
        self.qmin_display.setReadOnly(True)
        self.qmin_display.setMaximumWidth(90)
        self.qmin_display.setStyleSheet(READONLY_FIELD_CSS)
        q_row.addWidget(self.qmin_display)
        q_row.addWidget(QLabel("  Q max:"))
        self.qmax_display = QLineEdit("—")
        self.qmax_display.setReadOnly(True)
        self.qmax_display.setMaximumWidth(90)
        self.qmax_display.setStyleSheet(READONLY_FIELD_CSS)
        q_row.addWidget(self.qmax_display)
        q_row.addWidget(QLabel("Å⁻¹"))
        q_row.addStretch()
        q_layout.addLayout(q_row)

        d_row = QHBoxLayout()
        d_row.addWidget(QLabel("R max:"))
        self.rmax_display = QLineEdit("—")
        self.rmax_display.setReadOnly(True)
        self.rmax_display.setMaximumWidth(90)
        self.rmax_display.setStyleSheet(READONLY_FIELD_CSS)
        d_row.addWidget(self.rmax_display)
        d_row.addWidget(QLabel("  R min:"))
        self.rmin_display = QLineEdit("—")
        self.rmin_display.setReadOnly(True)
        self.rmin_display.setMaximumWidth(90)
        self.rmin_display.setStyleSheet(READONLY_FIELD_CSS)
        d_row.addWidget(self.rmin_display)
        d_row.addWidget(QLabel("Å"))
        d_row.addStretch()
        q_layout.addLayout(d_row)

        hint = QLabel("Drag cursors on I(Q) graph to set Q range")
        hint.setStyleSheet("color: #7f8c8d; font-size: 10px;")
        q_layout.addWidget(hint)

        sizes_layout.addWidget(q_box)

        # ── Size grid ─────────────────────────────────────────────────────
        grid_box = QGroupBox("Size Grid")
        grid_layout = QVBoxLayout(grid_box)
        grid_layout.setSpacing(4)

        for label_text, attr, default in [
            ("r min [Å]:", "rmin_edit", "10"),
            ("r max [Å]:", "rmax_edit", "1000"),
        ]:
            row = QHBoxLayout()
            row.addWidget(QLabel(label_text))
            edit = ScrubbableLineEdit(default)
            edit.setValidator(QDoubleValidator(0.01, 1e7, 6))
            edit.setMaximumWidth(90)
            edit.editingFinished.connect(self._on_param_changed)
            setattr(self, attr, edit)
            row.addWidget(edit)
            row.addWidget(QLabel("Å"))
            btn_div = QPushButton("÷10")
            btn_mul = QPushButton("×10")
            for btn in (btn_div, btn_mul):
                btn.setMaximumWidth(36)
                btn.setMaximumHeight(22)
                set_button_role(btn, None, 'small')
            btn_div.setToolTip("Divide this parameter value by 10.")
            btn_mul.setToolTip("Multiply this parameter value by 10.")
            btn_div.clicked.connect(lambda _=False, e=edit: self._scale_edit(e, 0.1))
            btn_mul.clicked.connect(lambda _=False, e=edit: self._scale_edit(e, 10.0))
            row.addWidget(btn_div)
            row.addWidget(btn_mul)
            row.addStretch()
            grid_layout.addLayout(row)

        # "From Q range" — set both r min and r max from the cursor Q-range.
        fromq_row = QHBoxLayout()
        self.grid_from_q_btn = QPushButton("Set r min/max from Q range")
        self.grid_from_q_btn.setToolTip(
            "Set both r min and r max from the current cursor Q-range using\n"
            "r ≈ π/Q, rounded outward to tidy values so the grid comfortably\n"
            "brackets the resolvable size range (a too-tight grid piles the\n"
            "distribution against an edge)."
        )
        self.grid_from_q_btn.clicked.connect(self._set_grid_from_q_range)
        fromq_row.addWidget(self.grid_from_q_btn)
        fromq_row.addStretch()
        grid_layout.addLayout(fromq_row)

        bins_row = QHBoxLayout()
        bins_row.addWidget(QLabel("Number of bins:"))
        self.nbins_spin = QSpinBox()
        self.nbins_spin.setMinimum(5)
        self.nbins_spin.setMaximum(501)
        self.nbins_spin.setValue(200)
        self.nbins_spin.setMaximumWidth(70)
        self.nbins_spin.valueChanged.connect(self._snap_bins_to_decades)
        self.nbins_spin.valueChanged.connect(self._on_param_changed)
        bins_row.addWidget(self.nbins_spin)
        self.log_spacing_check = QCheckBox("Logarithmic spacing")
        self.log_spacing_check.setChecked(True)
        self.log_spacing_check.stateChanged.connect(self._on_param_changed)
        bins_row.addWidget(self.log_spacing_check)
        bins_row.addStretch()
        grid_layout.addLayout(bins_row)

        sizes_layout.addWidget(grid_box)

        # ── Error scaling ─────────────────────────────────────────────────
        err_box = QGroupBox("Error Scaling")
        err_box_layout = QVBoxLayout(err_box)
        err_row = QHBoxLayout()
        err_row.addWidget(QLabel("Error scale:"))
        self.error_scale_edit = ScrubbableLineEdit("1.0", step_factor=0.02)
        self.error_scale_edit.setValidator(QDoubleValidator(0.001, 1000.0, 6))
        self.error_scale_edit.setMaximumWidth(100)
        self.error_scale_edit.setToolTip(
            "Multiply measurement errors by this factor before fitting.\n"
            "Increase (>1) if MaxEnt cannot find a solution within the\n"
            "current error bars."
        )
        self.error_scale_edit.editingFinished.connect(self._on_param_changed)
        self.error_scale_edit.editingFinished.connect(self._update_error_display)
        err_row.addWidget(self.error_scale_edit)
        err_row.addWidget(QLabel("(default 1.0)"))
        err_row.addStretch()
        err_box_layout.addLayout(err_row)

        # Which σ the fit weights by (core SizesDistribution.uncertainty_mode).
        frac_row = QHBoxLayout()
        frac_row.addWidget(QLabel("Uncertainty:"))
        self.uncertainty_mode_combo = QComboBox()
        for label, mode in (("Data σ", "data"),
                            ("Estimated from data", "estimate"),
                            ("Fraction of I", "fraction")):
            self.uncertainty_mode_combo.addItem(label, mode)
        self.uncertainty_mode_combo.setToolTip(
            "Which uncertainty the fit weights by:\n"
            "  Data σ — the uncertainties that came with the data, × Error scale.\n"
            "     Data without any get them estimated (as below).\n"
            "  Estimated from data — ignore the data's σ and estimate it from\n"
            "     the point-to-point scatter of the fitted points, × Error scale.\n"
            "     Random noise only: use Error scale > 1 for systematic errors.\n"
            "  Fraction of I — σ = |I| × Fraction; Error scale is not used."
        )
        self.uncertainty_mode_combo.currentIndexChanged.connect(self._on_frac_error_toggled)
        self.uncertainty_mode_combo.currentIndexChanged.connect(self._on_param_changed)
        self.uncertainty_mode_combo.currentIndexChanged.connect(self._update_error_display)
        frac_row.addWidget(self.uncertainty_mode_combo)
        frac_row.addWidget(QLabel("Fraction:"))
        self.frac_error_value_edit = ScrubbableLineEdit("0.03", step_factor=0.1)
        self.frac_error_value_edit.setValidator(QDoubleValidator(1e-6, 1.0, 6))
        self.frac_error_value_edit.setMaximumWidth(100)
        self.frac_error_value_edit.setToolTip(
            "Fractional uncertainty applied to the intensity (0.03 = 3%)."
        )
        self.frac_error_value_edit.editingFinished.connect(self._on_param_changed)
        self.frac_error_value_edit.editingFinished.connect(self._update_error_display)
        frac_row.addWidget(self.frac_error_value_edit)
        frac_row.addStretch()
        err_box_layout.addLayout(frac_row)
        # Initialise enabled/disabled state of the two fields
        self._on_frac_error_toggled()
        sizes_layout.addWidget(err_box)

        # ── Method & parameters ───────────────────────────────────────────
        method_box = QGroupBox("Fitting Method")
        method_layout = QVBoxLayout(method_box)
        method_layout.setSpacing(5)

        meth_row = QHBoxLayout()
        meth_row.addWidget(QLabel("Method:"))
        self.method_combo = QComboBox()
        self.method_combo.addItems(["regularization", "maxent", "tnnls", "montecarlo"])
        self.method_combo.currentTextChanged.connect(self._on_method_changed)
        meth_row.addWidget(self.method_combo)
        meth_row.addStretch()
        method_layout.addLayout(meth_row)

        # MaxEnt params — Sky bg and Max iter (Stability is hardcoded at 0.01)
        self.maxent_group = QWidget()
        maxent_layout = QVBoxLayout(self.maxent_group)
        maxent_layout.setContentsMargins(0, 0, 0, 0)
        maxent_layout.setSpacing(2)

        r1 = QHBoxLayout()
        r1.addWidget(QLabel("Sky bg:"))
        self.maxent_sky_edit = ScrubbableLineEdit("1e-06")
        self.maxent_sky_edit.setValidator(QDoubleValidator(0.0, 1e10, 6))
        self.maxent_sky_edit.setMaximumWidth(80)
        self.maxent_sky_edit.editingFinished.connect(self._on_param_changed)
        r1.addWidget(self.maxent_sky_edit)
        r1.addWidget(QLabel("  Max iter:"))
        self.maxent_maxiter_spin = QSpinBox()
        self.maxent_maxiter_spin.setMinimum(10)
        self.maxent_maxiter_spin.setMaximum(10000)
        self.maxent_maxiter_spin.setValue(1000)
        self.maxent_maxiter_spin.setMaximumWidth(70)
        self.maxent_maxiter_spin.valueChanged.connect(self._on_param_changed)
        r1.addWidget(self.maxent_maxiter_spin)
        r1.addStretch()
        maxent_layout.addLayout(r1)
        method_layout.addWidget(self.maxent_group)

        # Regularization params — χ² and Min ratio on one row
        self.reg_group = QWidget()
        reg_layout = QVBoxLayout(self.reg_group)
        reg_layout.setContentsMargins(0, 0, 0, 0)
        reg_layout.setSpacing(2)

        r1 = QHBoxLayout()
        r1.addWidget(QLabel("χ² (evalue):"))
        self.reg_evalue_edit = ScrubbableLineEdit("1.0")
        self.reg_evalue_edit.setValidator(QDoubleValidator(0.0, 1e10, 6))
        self.reg_evalue_edit.setMaximumWidth(70)
        self.reg_evalue_edit.editingFinished.connect(self._on_param_changed)
        r1.addWidget(self.reg_evalue_edit)
        r1.addWidget(QLabel("  Min ratio:"))
        self.reg_minratio_edit = ScrubbableLineEdit("1e-04")
        self.reg_minratio_edit.setValidator(QDoubleValidator(0.0, 1e10, 6))
        self.reg_minratio_edit.setMaximumWidth(70)
        self.reg_minratio_edit.editingFinished.connect(self._on_param_changed)
        r1.addWidget(self.reg_minratio_edit)
        r1.addStretch()
        reg_layout.addLayout(r1)
        method_layout.addWidget(self.reg_group)

        # TNNLS params — Approach and Max iter on one row
        self.tnnls_group = QWidget()
        tnnls_layout = QVBoxLayout(self.tnnls_group)
        tnnls_layout.setContentsMargins(0, 0, 0, 0)
        tnnls_layout.setSpacing(2)

        r1 = QHBoxLayout()
        r1.addWidget(QLabel("Approach:"))
        self.tnnls_approach_edit = ScrubbableLineEdit("0.95")
        self.tnnls_approach_edit.setValidator(QDoubleValidator(0.01, 1.0, 6))
        self.tnnls_approach_edit.setMaximumWidth(70)
        self.tnnls_approach_edit.editingFinished.connect(self._on_param_changed)
        r1.addWidget(self.tnnls_approach_edit)
        r1.addWidget(QLabel("  Max iter:"))
        self.tnnls_maxiter_spin = QSpinBox()
        self.tnnls_maxiter_spin.setMinimum(10)
        self.tnnls_maxiter_spin.setMaximum(100000)
        self.tnnls_maxiter_spin.setValue(1000)
        self.tnnls_maxiter_spin.setMaximumWidth(70)
        self.tnnls_maxiter_spin.valueChanged.connect(self._on_param_changed)
        r1.addWidget(self.tnnls_maxiter_spin)
        r1.addStretch()
        tnnls_layout.addLayout(r1)
        method_layout.addWidget(self.tnnls_group)

        # Monte Carlo params — Convergence, Max iter
        # (N contributions = N size bins, shared with the Size Grid above)
        self.montecarlo_group = QWidget()
        montecarlo_layout = QVBoxLayout(self.montecarlo_group)
        montecarlo_layout.setContentsMargins(0, 0, 0, 0)
        montecarlo_layout.setSpacing(2)

        r2 = QHBoxLayout()
        r2.addWidget(QLabel("Convergence:"))
        self.montecarlo_conv_edit = ScrubbableLineEdit("1.0")
        self.montecarlo_conv_edit.setValidator(QDoubleValidator(0.01, 100.0, 6))
        self.montecarlo_conv_edit.setMaximumWidth(65)
        self.montecarlo_conv_edit.editingFinished.connect(self._on_param_changed)
        r2.addWidget(self.montecarlo_conv_edit)
        r2.addWidget(QLabel("  Max iter:"))
        self.montecarlo_maxiter_spin = QSpinBox()
        self.montecarlo_maxiter_spin.setMinimum(1000)
        self.montecarlo_maxiter_spin.setMaximum(10000000)
        self.montecarlo_maxiter_spin.setSingleStep(10000)
        self.montecarlo_maxiter_spin.setValue(100000)
        self.montecarlo_maxiter_spin.setMaximumWidth(80)
        self.montecarlo_maxiter_spin.valueChanged.connect(self._on_param_changed)
        r2.addWidget(self.montecarlo_maxiter_spin)
        r2.addStretch()
        montecarlo_layout.addLayout(r2)
        method_layout.addWidget(self.montecarlo_group)

        sizes_layout.addWidget(method_box)
        sizes_layout.addStretch()

        tabs.addTab(sizes_tab, "Sizes")

        # ════════════════════ BACKGROUND TAB ═════════════════════════════════
        bg_tab = QWidget()
        bg_tab_layout = QVBoxLayout(bg_tab)
        bg_tab_layout.setContentsMargins(4, 6, 4, 4)
        bg_tab_layout.setSpacing(8)

        info_lbl = QLabel(
            "Corrected data  I − (B·q⁻ᴾ + background)  is shown in blue on "
            "the I(Q) graph."
        )
        info_lbl.setWordWrap(True)
        info_lbl.setStyleSheet("color: #2980b9; font-size: 10px;")
        bg_tab_layout.addWidget(info_lbl)

        # ── Power-law group ───────────────────────────────────────────────
        pl_box = QGroupBox("Power-Law Term  B·q⁻ᴾ")
        pl_layout = QVBoxLayout(pl_box)
        pl_layout.setSpacing(4)

        # B row
        b_row = QHBoxLayout()
        b_row.addWidget(QLabel("B:"))
        self.power_law_B_edit = ScrubbableLineEdit("0.0")
        self.power_law_B_edit.setValidator(QDoubleValidator(0.0, 1e20, 6))
        self.power_law_B_edit.setMaximumWidth(100)
        self.power_law_B_edit.setToolTip("Amplitude of B·q⁻ᴾ power-law background term")
        self.power_law_B_edit.editingFinished.connect(self._on_param_changed)
        b_row.addWidget(self.power_law_B_edit)
        self.fit_B_check = QCheckBox("Fit B?")
        self.fit_B_check.stateChanged.connect(self._on_param_changed)
        b_row.addWidget(self.fit_B_check)
        b_row.addStretch()
        pl_layout.addLayout(b_row)

        # P row
        p_row = QHBoxLayout()
        p_row.addWidget(QLabel("P:"))
        self.power_law_P_edit = ScrubbableLineEdit("4.0")
        self.power_law_P_edit.setValidator(QDoubleValidator(0.1, 12.0, 6))
        self.power_law_P_edit.setMaximumWidth(100)
        self.power_law_P_edit.setToolTip("Exponent of B·q⁻ᴾ power-law background term")
        self.power_law_P_edit.editingFinished.connect(self._on_param_changed)
        p_row.addWidget(self.power_law_P_edit)
        self.fit_P_check = QCheckBox("Fit P?")
        self.fit_P_check.stateChanged.connect(self._on_param_changed)
        p_row.addWidget(self.fit_P_check)
        p_row.addStretch()
        pl_layout.addLayout(p_row)

        # Q range for power-law fit
        pl_q_lbl = QLabel("Q range for fit:")
        pl_q_lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
        pl_q_lbl.setStyleSheet("font-size: 10px; color: #555;")
        pl_layout.addWidget(pl_q_lbl)

        pl_q_grid = QGridLayout()
        pl_q_grid.setSpacing(4)
        pl_q_grid.addWidget(QLabel("  Q min:"), 0, 0)
        self.pl_q_min_edit = ScrubbableLineEdit("")
        self.pl_q_min_edit.setPlaceholderText("cursor")
        self.pl_q_min_edit.setValidator(QDoubleValidator(0.0, 100.0, 8))
        self.pl_q_min_edit.setMaximumWidth(90)
        pl_q_grid.addWidget(self.pl_q_min_edit, 0, 1)
        pl_q_grid.addWidget(QLabel("Å⁻¹"), 0, 2)
        pl_q_grid.addWidget(QLabel("  Q max:"), 1, 0)
        self.pl_q_max_edit = ScrubbableLineEdit("")
        self.pl_q_max_edit.setPlaceholderText("cursor")
        self.pl_q_max_edit.setValidator(QDoubleValidator(0.0, 100.0, 8))
        self.pl_q_max_edit.setMaximumWidth(90)
        pl_q_grid.addWidget(self.pl_q_max_edit, 1, 1)
        pl_q_grid.addWidget(QLabel("Å⁻¹"), 1, 2)
        pl_cursor_btn = QPushButton("Set Q\nfrom cursors")
        pl_cursor_btn.setMinimumHeight(40)
        set_button_role(pl_cursor_btn, None, 'small')
        pl_cursor_btn.setToolTip("Set the power-law Q range from the current cursor positions.")
        pl_cursor_btn.clicked.connect(self._set_pl_q_from_cursors)
        pl_q_grid.addWidget(pl_cursor_btn, 0, 3, 2, 1)
        pl_layout.addLayout(pl_q_grid)

        self.fit_pl_button = QPushButton("Fit P/B")
        self.fit_pl_button.setMinimumHeight(26)
        set_button_role(self.fit_pl_button, 'helper')
        self.fit_pl_button.setToolTip(
            "Fit a power-law B·Q⁻ᴾ to the data within the Q range above.\n"
            "Result sets P and B starting values for the size distribution fit."
        )
        self.fit_pl_button.clicked.connect(self.fit_power_law_action)
        pl_layout.addWidget(self.fit_pl_button)

        bg_tab_layout.addWidget(pl_box)

        # ── Flat background group ─────────────────────────────────────────
        flat_box = QGroupBox("Flat Background (constant)")
        flat_layout = QVBoxLayout(flat_box)
        flat_layout.setSpacing(4)

        bg_val_row = QHBoxLayout()
        bg_val_row.addWidget(QLabel("Background:"))
        self.background_edit = ScrubbableLineEdit("0.0")
        self.background_edit.setValidator(QDoubleValidator(-1e10, 1e10, 6))
        self.background_edit.setMaximumWidth(100)
        self.background_edit.editingFinished.connect(self._on_param_changed)
        bg_val_row.addWidget(self.background_edit)
        bg_val_row.addWidget(QLabel("cm⁻¹"))
        bg_val_row.addStretch()
        flat_layout.addLayout(bg_val_row)

        bg_q_lbl = QLabel("Q range for fit:")
        bg_q_lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
        bg_q_lbl.setStyleSheet("font-size: 10px; color: #555;")
        flat_layout.addWidget(bg_q_lbl)

        bg_q_grid = QGridLayout()
        bg_q_grid.setSpacing(4)
        bg_q_grid.addWidget(QLabel("  Q min:"), 0, 0)
        self.bg_q_min_edit = ScrubbableLineEdit("")
        self.bg_q_min_edit.setPlaceholderText("cursor")
        self.bg_q_min_edit.setValidator(QDoubleValidator(0.0, 100.0, 8))
        self.bg_q_min_edit.setMaximumWidth(90)
        bg_q_grid.addWidget(self.bg_q_min_edit, 0, 1)
        bg_q_grid.addWidget(QLabel("Å⁻¹"), 0, 2)
        bg_q_grid.addWidget(QLabel("  Q max:"), 1, 0)
        self.bg_q_max_edit = ScrubbableLineEdit("")
        self.bg_q_max_edit.setPlaceholderText("cursor")
        self.bg_q_max_edit.setValidator(QDoubleValidator(0.0, 100.0, 8))
        self.bg_q_max_edit.setMaximumWidth(90)
        bg_q_grid.addWidget(self.bg_q_max_edit, 1, 1)
        bg_q_grid.addWidget(QLabel("Å⁻¹"), 1, 2)
        bg_cursor_btn = QPushButton("Set Q\nfrom cursors")
        bg_cursor_btn.setMinimumHeight(40)
        set_button_role(bg_cursor_btn, None, 'small')
        bg_cursor_btn.setToolTip("Set the background Q range from the current cursor positions.")
        bg_cursor_btn.clicked.connect(self._set_bg_q_from_cursors)
        bg_q_grid.addWidget(bg_cursor_btn, 0, 3, 2, 1)
        flat_layout.addLayout(bg_q_grid)

        self.fit_bg_button = QPushButton("Fit Background")
        self.fit_bg_button.setMinimumHeight(26)
        set_button_role(self.fit_bg_button, 'helper')
        self.fit_bg_button.setToolTip(
            "Fit a flat background constant to data within the Q range above.\n"
            "Result sets the Background starting value for the size distribution fit."
        )
        self.fit_bg_button.clicked.connect(self.fit_background_action)
        flat_layout.addWidget(self.fit_bg_button)

        bg_tab_layout.addWidget(flat_box)
        bg_tab_layout.addStretch()

        tabs.addTab(bg_tab, "Background")

        layout.addWidget(tabs)

        # ── Action buttons (always visible outside tabs) ──────────────────────
        btn_row1 = QHBoxLayout()

        self.graph_button = QPushButton("Graph Model")
        self.graph_button.setMinimumHeight(28)
        set_button_role(self.graph_button, 'graph')
        self.graph_button.setToolTip(
            "Compute and display the current size distribution model without fitting.\n"
            "Use this to preview the model before running a fit."
        )
        self.graph_button.clicked.connect(self.compute_model)
        btn_row1.addWidget(self.graph_button)

        self.fit_button = QPushButton("Fit Sizes")
        self.fit_button.setMinimumHeight(28)
        set_button_role(self.fit_button, 'primary', 'large')
        self.fit_button.setToolTip(
            "Fit the size distribution model to the loaded data.\n"
            "Uses the Q range defined by the cursors."
        )
        self.fit_button.clicked.connect(self.run_fit)
        btn_row1.addWidget(self.fit_button)

        self.fit_all_button = QPushButton("Fit Cmplx. Bckg. & Sizes")
        self.fit_all_button.setMinimumHeight(28)
        self.fit_all_button.setMinimumWidth(180)
        set_button_role(self.fit_all_button, 'tool', 'large')
        self.fit_all_button.setToolTip(
            "Fit power law (if P or B checked), then flat background (if Q range set),\n"
            "then size distribution — all on the current loaded data in one click."
        )
        self.fit_all_button.clicked.connect(self.fit_all_action)
        btn_row1.addWidget(self.fit_all_button)

        layout.addLayout(btn_row1)

        # ── Results section ──────────────────────────────────────────────────
        results_header = QLabel("Results")
        results_header.setStyleSheet("""
            QLabel { font-weight: bold; color: #3498db; font-size: 12px; margin-top: 4px; }
        """)
        layout.addWidget(results_header)

        results_box = QGroupBox("")
        res_layout = QVBoxLayout(results_box)
        res_layout.setSpacing(2)

        # Row 1: χ² and Volume fraction
        chi_vf_row = QHBoxLayout()
        chi_vf_row.addWidget(QLabel("χ²:"))
        self.result_chi2 = QLineEdit("—")
        self.result_chi2.setReadOnly(True)
        self.result_chi2.setStyleSheet(
            "background-color: #ecf0f1; color: #2c3e50; font-weight: bold;")
        chi_vf_row.addWidget(self.result_chi2)
        self.result_chi2_target = QLineEdit("")
        self.result_chi2_target.setReadOnly(True)
        self.result_chi2_target.setMaximumWidth(78)
        self.result_chi2_target.setStyleSheet(
            "background-color: transparent; color: #999999; border: none; font-size: 10px;")
        chi_vf_row.addWidget(self.result_chi2_target)
        chi_vf_row.addWidget(QLabel("Vf:"))
        self.result_vf = QLineEdit("—")
        self.result_vf.setReadOnly(True)
        self.result_vf.setStyleSheet(
            "background-color: #ecf0f1; color: #2c3e50; font-weight: bold;")
        chi_vf_row.addWidget(self.result_vf)
        res_layout.addLayout(chi_vf_row)

        # Row 2: Rg and Peak r  (expand to fill; no addStretch — uncertainties need room)
        rg_pr_row = QHBoxLayout()
        rg_pr_row.addWidget(QLabel("Rg:"))
        self.result_rg = QLineEdit("—")
        self.result_rg.setReadOnly(True)
        self.result_rg.setStyleSheet(
            "background-color: #ecf0f1; color: #2c3e50; font-weight: bold;")
        self.result_rg.setToolTip(self._RG_TOOLTIP)
        rg_pr_row.addWidget(self.result_rg)
        rg_pr_row.addWidget(QLabel("Å  Peak r:"))
        self.result_peak_r = QLineEdit("—")
        self.result_peak_r.setReadOnly(True)
        self.result_peak_r.setStyleSheet(
            "background-color: #ecf0f1; color: #2c3e50; font-weight: bold;")
        rg_pr_row.addWidget(self.result_peak_r)
        rg_pr_row.addWidget(QLabel("Å"))
        res_layout.addLayout(rg_pr_row)

        layout.addWidget(results_box)

        # ── Output buttons — shared template (Row 1..5) ─────────────────────
        # Row 1: Results to graph + Revert back
        row1 = QHBoxLayout()

        self.results_to_graph_button = QPushButton("Results to graph")
        self.results_to_graph_button.setMinimumHeight(26)
        set_button_role(self.results_to_graph_button, 'graph')
        self.results_to_graph_button.setToolTip(
            "Annotate the I(Q) plot with the current fitted Sizes results\n"
            "(Rg, peak r, volume fraction, χ²).  The text box is anchored\n"
            "near the data at Q ≈ 2π/Rg."
        )
        self.results_to_graph_button.clicked.connect(self._results_to_graph)
        row1.addWidget(self.results_to_graph_button)

        self.revert_button = QPushButton("Revert back")
        self.revert_button.setMinimumHeight(26)
        set_button_role(self.revert_button, 'revert')
        self.revert_button.setToolTip(
            "Restore all parameters to the values they had before the last fit.\n"
            "Useful if a fit diverged or gave unreasonable results."
        )
        self.revert_button.clicked.connect(self._revert)
        row1.addWidget(self.revert_button)

        layout.addLayout(row1)

        # Row 2: Store in File + Load Setup from File…
        # (State is saved automatically on close — see closeEvent — so an
        # explicit "Save State" button is no longer needed.)
        store_row = QHBoxLayout()

        self.store_file_button = QPushButton("Store in File")
        self.store_file_button.setMinimumHeight(26)
        set_button_role(self.store_file_button, 'settings')
        self.store_file_button.setToolTip(
            "Save fit results (parameters and model curves) into the source HDF5/NXcanSAS file.\n"
            "Results are appended as a pyirena NXprocess group, and the full\n"
            "GUI setup is embedded so 'Load Setup from File…' can later restore it."
        )
        self.store_file_button.clicked.connect(self.store_results_to_file)
        store_row.addWidget(self.store_file_button)

        self.load_setup_button = QPushButton("Load Setup from File…")
        self.load_setup_button.setMinimumHeight(26)
        set_button_role(self.load_setup_button, 'setup')
        self.load_setup_button.setToolTip(
            "Restore every Sizes control (shape, r-range, method, bounds, …)\n"
            "from a NXcanSAS file previously saved by pyirena or by the\n"
            "pyirena-ai agent.  Use this to pick up where an AI run left off."
        )
        self.load_setup_button.clicked.connect(self._load_setup_from_file)
        store_row.addWidget(self.load_setup_button)

        layout.addLayout(store_row)

        # Row 3: Save params to JSON + Load params from JSON
        params_row = QHBoxLayout()

        self.export_params_button = QPushButton("Save params to JSON")
        self.export_params_button.setMinimumHeight(26)
        set_button_role(self.export_params_button, 'settings')
        self.export_params_button.setToolTip(
            "Save current Sizes parameters to a pyIrena JSON file.\n"
            "Use 'Load params from JSON' to restore them later."
        )
        self.export_params_button.clicked.connect(self.export_parameters)
        params_row.addWidget(self.export_params_button)

        self.import_params_button = QPushButton("Load params from JSON")
        self.import_params_button.setMinimumHeight(26)
        set_button_role(self.import_params_button, 'settings')
        self.import_params_button.setToolTip(
            "Load Sizes parameters from a previously saved pyIrena JSON file.\n"
            "Use 'Save params to JSON' to create a compatible file."
        )
        self.import_params_button.clicked.connect(self.import_parameters)
        params_row.addWidget(self.import_params_button)

        layout.addLayout(params_row)

        # Row 3b: results as text — clipboard or a Markdown file
        layout.addLayout(make_report_buttons(
            self,
            self.results_for_report,
            tool_key='sizes_results',
            default_stem='size_distribution',
            file_path_provider=lambda: (self.data or {}).get('filepath', ''),
            data_info_provider=self._data_info_for_report,
            status_setter=lambda msg: self.status_label.setText(msg),
            folder_provider=lambda: (
                str(Path((self.data or {}).get('filepath', '')).parent)
                if (self.data or {}).get('filepath') else None
            ),
            # Ctrl/⌘-click also writes the graph beside the report.
            image_widget_provider=lambda: getattr(
                self.graph_window, 'graphics_layout', None),
        ))

        # Row 4: Reset to defaults (full width)
        self.reset_button = QPushButton("Reset to Defaults")
        self.reset_button.setMinimumHeight(26)
        set_button_role(self.reset_button, 'revert')
        self.reset_button.setToolTip(
            "Reset all parameters to their factory default values.\n"
            "This cannot be undone — use 'Revert back' to undo only the last fit."
        )
        self.reset_button.clicked.connect(self.reset_to_defaults)
        layout.addWidget(self.reset_button)

        # Row 5: Passes + Calc. Uncertainty (MC)
        btn_row_unc = QHBoxLayout()
        btn_row_unc.addWidget(QLabel("Passes:"))
        self.unc_n_runs_spin = QSpinBox()
        self.unc_n_runs_spin.setMinimum(1)
        self.unc_n_runs_spin.setMaximum(200)
        self.unc_n_runs_spin.setValue(10)
        self.unc_n_runs_spin.setMaximumWidth(52)
        self.unc_n_runs_spin.setToolTip("Number of noise-perturbed fits for uncertainty estimation")
        btn_row_unc.addWidget(self.unc_n_runs_spin)
        self.uncertainty_button = QPushButton("Calc. Uncertainty (MC)")
        self.uncertainty_button.setMinimumHeight(26)
        set_button_role(self.uncertainty_button, 'analysis')
        self.uncertainty_button.setToolTip(
            "Estimate parameter uncertainties by repeating the fit on noise-perturbed data.\n"
            "Set 'Passes' to control how many Monte Carlo replicates are used."
        )
        self.uncertainty_button.clicked.connect(self.calculate_uncertainty)
        btn_row_unc.addWidget(self.uncertainty_button)
        layout.addLayout(btn_row_unc)

        # ── Status label (left panel) ────────────────────────────────────────
        self.status_label = QLabel("Ready — load data to begin")
        self.status_label.setStyleSheet("""
            QLabel { color: #7f8c8d; padding: 5px; border-top: 1px solid #bdc3c7; font-size: 10px; }
        """)
        layout.addWidget(self.status_label)

        layout.addStretch()

        scroll.setWidget(inner)
        outer_layout.addWidget(scroll)

        # Initialise visibility
        self._on_method_changed(self.method_combo.currentText())
        self._on_shape_changed(self.shape_combo.currentText())

        return outer

    # ── Slot helpers ─────────────────────────────────────────────────────────

    def _on_shape_changed(self, shape):
        show_ar = (shape == "spheroid")
        self.aspect_label.setVisible(show_ar)
        self.aspect_ratio_edit.setVisible(show_ar)

    def _on_method_changed(self, method):
        self.maxent_group.setVisible(method == "maxent")
        self.reg_group.setVisible(method == "regularization")
        self.tnnls_group.setVisible(method == "tnnls")
        self.montecarlo_group.setVisible(method == "montecarlo")

    def _on_param_changed(self):
        """Called when any parameter field changes."""
        pass  # Could add auto-update here

    def _snap_bins_to_decades(self, value: int):
        """Silently round multiples of 100 up by 1 so bins align to exact decades.

        100 bins per decade requires (N-1) divisible by 100.  Users naturally
        type round numbers (100, 200, 300, 400, 500) which are each one short;
        this corrects them transparently without interrupting typing.
        """
        if value >= 100 and value % 100 == 0:
            snapped = value + 1
            if snapped <= self.nbins_spin.maximum():
                self.nbins_spin.blockSignals(True)
                self.nbins_spin.setValue(snapped)
                self.nbins_spin.blockSignals(False)

    def _scale_edit(self, edit: ScrubbableLineEdit, factor: float):
        """Multiply the numeric value in *edit* by *factor* (for ÷10 / ×10 buttons)."""
        try:
            val = float(edit.text()) * factor
            from pyirena.gui.fmt_utils import eng_fmt_edit
            edit.setText(eng_fmt_edit(val, sig=4))
            edit.editingFinished.emit()
        except ValueError:
            log.debug("suppressed exception", exc_info=True)

    def _set_grid_from_q_range(self):
        """Set r min / r max edits from the cursor Q-range (r ≈ π/Q, padded)."""
        cursor_range = None
        try:
            cursor_range = self.graph_window.get_cursor_range()
        except Exception:  # noqa: BLE001
            log.debug("get_cursor_range failed", exc_info=True)
        if cursor_range is None:
            self.graph_window.show_error_message(
                "Drag the cursors on the I(Q) graph to set a Q range first."
            )
            return
        q_min, q_max = cursor_range
        from pyirena.core.form_factors import r_bounds_from_q_range  # noqa: PLC0415
        from pyirena.gui.fmt_utils import eng_fmt_edit  # noqa: PLC0415

        r_min, r_max = r_bounds_from_q_range(q_min, q_max, pad=True)
        self.rmin_edit.setText(eng_fmt_edit(r_min, sig=4))
        self.rmax_edit.setText(eng_fmt_edit(r_max, sig=4))
        self._on_param_changed()

    def _uncertainty_mode(self) -> str:
        return self.uncertainty_mode_combo.currentData() or "data"

    def _set_uncertainty_mode(self, mode: str) -> None:
        idx = self.uncertainty_mode_combo.findData(mode)
        self.uncertainty_mode_combo.setCurrentIndex(idx if idx >= 0 else 0)

    def _on_frac_error_toggled(self):
        """Enable/disable the error-scale and fraction fields so only the
        active uncertainty mode's field is editable.  The fraction and error
        scaling are mutually exclusive."""
        frac_on = self._uncertainty_mode() == "fraction"
        self.error_scale_edit.setEnabled(not frac_on)
        self.frac_error_value_edit.setEnabled(frac_on)

    def _effective_error(self, intensity, raw_err, s):
        """Return the error array used for fitting/display given the current
        uncertainty mode, mirroring :meth:`SizesDistribution.fit`.

        The rule lives in :meth:`SizesDistribution.effective_error`.  The
        display estimates from the full curve; the fit from its Q range.
        """
        q = None
        if self.data is not None and len(self.data['Q']) == len(intensity):
            q = self.data['Q']
        return s.effective_error(intensity, raw_err, q)

    def _update_error_display(self):
        """Redraw error bars on I(Q) plot immediately when the error settings
        change.

        This lets the user see the effect of the scaling / fractional error
        without running a fit.  The data points and any existing fit line are
        left untouched.
        """
        if self.data is None or self.graph_window is None:
            return
        try:
            s = self._collect_params()
        except ValueError:
            return
        disp_err = self._effective_error(self.data['Intensity'],
                                         self.data.get('Error'), s)
        if disp_err is None:
            return
        self.graph_window.update_error_bars(
            self.data['Q'], self.data['Intensity'], disp_err
        )

    # ── Data loading ─────────────────────────────────────────────────────────

    def _on_loader_data_loaded(self, data, hdf5_path: str, display_name: str):
        """Slot wired to DataFileLoaderRow.data_loaded — calls set_data."""
        import numpy as _np
        self.set_data(
            _np.asarray(data['Q'],        dtype=float),
            _np.asarray(data['Intensity'], dtype=float),
            data.get('Error'),
            label=display_name,
            filepath=hdf5_path,
            is_nxcansas=True,
            slit_length=float(data.get('slit_length', 0.0) or 0.0),
            is_slit_smeared=bool(data.get('is_slit_smeared', False)),
        )

    def _reload_data_with_smearing(self, prefer_slit_smeared):
        """Reload the current file's desmeared or slit-smeared dataset."""
        fp = self.data.get('filepath') if self.data else None
        if not fp:
            return
        try:
            import numpy as _np

            from pyirena.io.hdf5 import readGenericNXcanSAS
            p = Path(fp)
            d = readGenericNXcanSAS(str(p.parent), p.name,
                                    prefer_slit_smeared=prefer_slit_smeared)
            if d is None:
                return
            self.set_data(
                _np.asarray(d['Q'], dtype=float),
                _np.asarray(d['Intensity'], dtype=float),
                d.get('Error'),
                label=self.data.get('label', 'Data'), filepath=fp, is_nxcansas=True,
                slit_length=float(d.get('slit_length', 0.0) or 0.0),
                is_slit_smeared=bool(d.get('is_slit_smeared', False)),
            )
        except Exception as exc:
            self.status_label.setText(f"Could not reload data: {exc}")

    def _replot_after_slit_change(self):
        """Redraw the loaded data after a slit-setting change (no refit)."""
        if self.data is not None and self.graph_window:
            self.graph_window.plot_data(
                self.data['Q'], self.data['Intensity'],
                self.data.get('Error'), self.data.get('label', 'Data'))

    def set_data(self, q, intensity, error=None, label='Data', filepath=None,
                 is_nxcansas=False, slit_length=0.0, is_slit_smeared=False):
        """Set the SAS data to be fitted."""
        # New data: a fit or MC still running on the previous data must not
        # land here (review #26).
        jobs = getattr(self, '_jobs', None)
        if jobs is not None:
            jobs.invalidate()
        self._fit_stamp = None   # no fit belongs to the new data (#27)
        self.data = {
            'Q': q,
            'Intensity': intensity,
            'Error': error,
            'label': label,
            'filepath': filepath,
            'is_nxcansas': is_nxcansas,
            'slit_length': slit_length,
            'is_slit_smeared': is_slit_smeared,
        }
        self._refresh_slit_ui_from_data(slit_length, is_slit_smeared, filepath)
        self.fit_result = None
        self._last_distribution = None
        self._mc_rg_std = None
        self._mc_vf_std = None
        self._mc_pr_std = None
        self._mc_dist_std = None
        self._mc_summary = None

        if hasattr(self, 'data_loader'):
            self.data_loader.set_filename(label)

        if self.graph_window:
            if filepath:
                self.graph_window.data_folder = str(Path(filepath).parent)
            self.graph_window.init_plots()
            self.graph_window.plot_data(q, intensity, error, label)
            # Restore saved cursor Q range (cursors exist after plot_data),
            # clamped to this file's data by the shared rule (#32).
            if self._pending_cursor_q_range is not None:
                from pyirena.gui.q_range_ui import clamp_q_range
                rng = clamp_q_range(*self._pending_cursor_q_range, q)
                if rng is not None:
                    self.graph_window.set_cursor_range(*rng)
                self._pending_cursor_q_range = None

        self.status_label.setText(f"Loaded: {label} ({len(q)} points)")

    # ── Parameter collection ─────────────────────────────────────────────────

    def _collect_params(self) -> SizesDistribution:
        """Read all GUI fields and return a configured SizesDistribution."""
        s = SizesDistribution()
        s.r_min = float(self.rmin_edit.text() or 10.0)
        s.r_max = float(self.rmax_edit.text() or 1000.0)
        s.n_bins = self.nbins_spin.value()
        s.log_spacing = self.log_spacing_check.isChecked()
        s.shape = self.shape_combo.currentText()
        s.contrast = float(self.contrast_edit.text() or 1.0)
        if s.shape == "spheroid":
            s.shape_params = {'aspect_ratio': float(self.aspect_ratio_edit.text() or 1.5)}
        else:
            s.shape_params = {}
        s.background = float(self.background_edit.text() or 0.0)
        s.error_scale = float(self.error_scale_edit.text() or 1.0)
        s.uncertainty_mode = self._uncertainty_mode()
        s.fractional_error_value = float(self.frac_error_value_edit.text() or 0.03)
        s.power_law_B = float(self.power_law_B_edit.text() or 0.0)
        s.power_law_P = float(self.power_law_P_edit.text() or 4.0)
        s.method = self.method_combo.currentText()
        s.maxent_sky_background = float(self.maxent_sky_edit.text() or 1e-6)
        s.maxent_stability = 0.01   # hardcoded; see docs/methods/size-distribution-methods.md
        s.maxent_max_iter = self.maxent_maxiter_spin.value()
        s.regularization_evalue = float(self.reg_evalue_edit.text() or 1.0)
        s.regularization_min_ratio = float(self.reg_minratio_edit.text() or 1e-4)
        s.tnnls_approach_param = float(self.tnnls_approach_edit.text() or 0.95)
        s.tnnls_max_iter = self.tnnls_maxiter_spin.value()
        s.montecarlo_n_repetitions = 1  # main fit always uses a single MC run
        s.montecarlo_convergence = float(self.montecarlo_conv_edit.text() or 1.0)
        s.montecarlo_max_iter = self.montecarlo_maxiter_spin.value()
        # Slit smearing: smear the G matrix so the recovered distribution is
        # ideal-space when fitting slit-smeared data.
        s.use_slit_smearing = self.slit_active()
        s.slit_length = self.current_slit_length()
        return s

    def _get_bg_fit_q_range(self, q_min_edit, q_max_edit) -> tuple:
        """Return (q_min, q_max) for a background fit using the edit fields,
        falling back to the cursor range if the fields are empty."""
        raw_min = q_min_edit.text().strip()
        raw_max = q_max_edit.text().strip()
        if raw_min and raw_max:
            try:
                return float(raw_min), float(raw_max)
            except ValueError:
                log.debug("suppressed exception", exc_info=True)
        # Fall back to cursor range
        cr = self.graph_window.get_cursor_range() if self.graph_window else None
        if cr is not None:
            return cr
        # Last resort: full Q range of loaded data
        if self.data is not None:
            q = self.data['Q']
            return float(q.min()), float(q.max())
        return 0.0, 1.0

    def _get_q_filtered_data(self):
        """Return Q-range filtered (q, intensity, error) using cursor positions."""
        q = self.data['Q']
        intensity = self.data['Intensity']
        error = self.data.get('Error')
        # The shared point rule (core/fit_data.py, issue #38): σ <= 0 is
        # repaired to |I| × the generated-uncertainty fraction instead of the
        # point being dropped by the inversion; non-finite points go.
        from pyirena.core.fit_data import prepare_fit_arrays
        from pyirena.state.state_manager import text_import_settings
        prep = prepare_fit_arrays(
            q, intensity, error, text_import_settings(self.state_manager)["error_fraction"])
        q, intensity, error = prep.q, prep.intensity, prep.error

        cursor_range = self.graph_window.get_cursor_range()
        if cursor_range is not None:
            q_min, q_max = cursor_range
            # Update Q range display
            from pyirena.gui.fmt_utils import eng_fmt
            self.qmin_display.setText(eng_fmt(q_min))
            self.qmax_display.setText(eng_fmt(q_max))
            # D = 2π/Q: larger Q → smaller D, so D_min comes from Q_max
            self.rmax_display.setText(f"{np.pi/q_min:.1f}")
            self.rmin_display.setText(f"{np.pi/q_max:.1f}")
            mask = (q >= q_min) & (q <= q_max)
            q = q[mask]
            intensity = intensity[mask]
            error = error[mask] if error is not None else None

        return q, intensity, error

    # ── Compute model (no fitting) ───────────────────────────────────────────

    def compute_model(self):
        """Compute model I(Q) using current parameters (no fitting)."""
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return

        try:
            s = self._collect_params()
            q, intensity, error = self._get_q_filtered_data()

            # Build G matrix and compute forward model with a flat distribution
            from pyirena.core.form_factors import build_g_matrix, make_r_grid
            r_grid = make_r_grid(s.r_min, s.r_max, s.n_bins, s.log_spacing)
            G = build_g_matrix(q, r_grid, s.shape, s.contrast, **s.shape_params)

            from pyirena.core.form_factors import bin_widths as _bin_widths
            dw = _bin_widths(r_grid)

            # P(r) = x_raw / bin_widths, so to recover x_raw: multiply back
            if self._last_distribution is not None:
                r_prev, p_prev = self._last_distribution
                if len(r_prev) == len(r_grid):
                    x_raw = p_prev * dw
                else:
                    x_raw = np.ones(len(r_grid)) / len(r_grid)
            else:
                x_raw = np.ones(len(r_grid)) / len(r_grid)

            # Slit smearing: smear the model scattering + background so the
            # displayed curve matches the (smeared) data (mirrors the fit).
            if s.use_slit_smearing and s.slit_length > 0:
                from pyirena.core.smearing import SlitSmearer
                _sm = SlitSmearer(q, s.slit_length)
                G_ext = build_g_matrix(_sm.q_ext, r_grid, s.shape, s.contrast, **s.shape_params)
                model_scatter = _sm.smear_columns(G_ext) @ x_raw
            else:
                model_scatter = G @ x_raw
            complex_bg = self._display_background(s, q)
            I_model = model_scatter + complex_bg

            # Plot — display errors match what is used for fitting
            disp_err = self._effective_error(
                self.data['Intensity'], self.data.get('Error'), s)
            self.graph_window.init_plots()
            self.graph_window.plot_data(
                self.data['Q'], self.data['Intensity'], disp_err, self.data['label']
            )

            # Show complex background and corrected data when background is non-trivial
            q_full = self.data['Q']
            bg_full = self._display_background(s, q_full)
            if s.power_law_B != 0.0 or s.background != 0.0:
                self.graph_window.plot_complex_background(q_full, bg_full, 'Complex bg')
                I_corrected = self.data['Intensity'] - bg_full
                cursor_range = self.graph_window.get_cursor_range()
                if cursor_range is not None:
                    cq_min, cq_max = cursor_range
                    fit_mask = ((q_full >= cq_min) & (q_full <= cq_max)
                                & (I_corrected > 0))
                else:
                    fit_mask = I_corrected > 0
                if np.any(fit_mask):
                    self.graph_window.plot_corrected_data(
                        q_full[fit_mask], I_corrected[fit_mask], 'I−bg'
                    )

            # Plot model on top
            self.graph_window.plot_fit(q, I_model, 'Model')

            # Rescaled residuals (robust, MAD-based) — uniform across all fit tools.
            from pyirena.gui.quality_display import compute_quality_display
            q_plot, r_prime, _suffix, _m = compute_quality_display(
                q, intensity, I_model, error)
            self.graph_window.plot_residuals(q_plot, r_prime)

            if self._last_distribution is not None:
                r_prev, p_prev = self._last_distribution
                self.graph_window.plot_distribution(r_prev, p_prev)
                cr = self.graph_window.get_cursor_range()
                if cr is not None:
                    self.graph_window.update_trust_bar(r_prev, *cr)

            self.status_label.setText("Model computed (not fitted)")

        except Exception as exc:
            self.graph_window.show_error_message(f"Error computing model: {exc}")
            log.exception("Error traceback")

    # ── Fit ──────────────────────────────────────────────────────────────────

    def run_fit(self):
        """Run the size distribution fit with current parameters."""
        if self._jobs.busy:          # a fit/MC job is already running
            return
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return

        # Backup current results for revert
        self._param_backup = self._collect_params()

        try:
            s = self._collect_params()
            q, intensity, error = self._get_q_filtered_data()

            if len(q) < 5:
                self.graph_window.show_error_message(
                    "Too few data points in Q range (need ≥ 5)."
                )
                return

            self.status_label.setText(f"Fitting {len(q)} points with {s.method}…")

            # Monte Carlo: single-run for the main Fit button (no error bars).
            # Uncertainty comes from "Calculate Uncertainty" like other methods.
            if s.method == 'montecarlo':
                s.montecarlo_n_repetitions = 1

            # The inversion runs on a worker thread; s is a fresh object from
            # _collect_params(), so nothing on the GUI side shares it.
            q, intensity = np.array(q), np.array(intensity)
            error = np.array(error) if error is not None else None

            def job(progress_cb, cancel_cb):
                return s.fit(q, intensity, error)

            self._jobs.start(job, lambda result: self._finish_fit(result, s, q),
                             on_error=self._fit_failed, button=self.fit_button,
                             busy_text="Fitting…")
        except Exception as exc:
            self.graph_window.show_error_message(f"Error during fitting: {exc}")
            self.status_label.setText("Fit failed")
            log.exception("Error traceback")

    def _fit_failed(self, message):
        """A background inversion raised."""
        self.graph_window.show_error_message(f"Error during fitting: {message}")
        self.status_label.setText("Fit failed")

    def _finish_fit(self, result, s, q):
        """Apply a finished background inversion (GUI thread)."""
        try:
            if not result.get('success', False):
                self.graph_window.show_error_message(
                    f"Fit did not converge: {result.get('message', '')}"
                )
                self.status_label.setText("Fit failed")
                return

            self.fit_result = result
            self.sizes = s  # Store fitted object
            # Clear stale MC uncertainties from a previous run
            self._mc_rg_std = None
            self._mc_vf_std = None
            self._mc_pr_std = None
            self._mc_dist_std = None
            self._mc_summary = None

            r_grid = result['r_grid']
            distribution = result['distribution']
            self._last_distribution = (r_grid, distribution)

            # ── Update results display ────────────────────────────────────────
            chi2 = result.get('chi_squared', float('nan'))
            vf = result.get('volume_fraction', float('nan'))
            rg = result.get('rg', float('nan'))
            # chi² target = number of data points used in the fit (good fit → chi² ≈ target)
            n_data = result.get('n_data', len(q))

            peak_idx = int(np.argmax(distribution)) if distribution is not None else 0
            peak_r = float(r_grid[peak_idx]) if r_grid is not None else float('nan')

            self.result_chi2.setText(_fmt(chi2))
            self.result_chi2_target.setText(f"(target: {n_data})")
            self.result_vf.setText(_fmt(vf, sig=4))
            self.result_rg.setText(_fmt(rg))
            self.result_rg.setToolTip(
                f"{self._RG_TOOLTIP}\n\nVolume-weighted RMS radius (Igor Irena's "
                f"\"Rg\"): {_fmt(result.get('r_rms_volume', float('nan')))} Å")
            self.result_peak_r.setText(_fmt(peak_r))

            # ── Plots ─────────────────────────────────────────────────────────
            # model_intensity from fit() is G@x_raw (background already subtracted
            # from data before fitting).  Add the complex background back so the
            # model curve sits on top of the raw measured data in the graph.
            #
            # Use result['q'] — the q the fit actually used after its internal
            # NaN/non-positive-I mask — so model_intensity, residuals, and the
            # background curve all share the same length.  Falls back to the
            # input q if the result lacks this key (legacy fit objects).
            q_used = result.get('q', q)
            # model_intensity is the SMEARED distribution scattering when
            # smearing is on; add the SMEARED background so the red model+bg
            # curve overlays the (smeared) data instead of the ideal (pinhole)
            # curve, which misfits at low q.
            I_model_bg_subtracted = result['model_intensity']
            complex_bg_q = self._display_background(s, q_used)
            I_model_display = I_model_bg_subtracted + complex_bg_q
            residuals = result.get('residuals', None)

            # Re-plot on full Q range — display errors match fitting
            disp_err = self._effective_error(
                self.data['Intensity'], self.data.get('Error'), s)
            self.graph_window.init_plots()
            self.graph_window.plot_data(
                self.data['Q'], self.data['Intensity'],
                disp_err, self.data['label']
            )

            # Show complex background model and corrected data
            # (corrected data limited to the cursor Q range used for the fit)
            q_full = self.data['Q']
            bg_full = self._display_background(s, q_full)
            if s.power_law_B != 0.0 or s.background != 0.0:
                self.graph_window.plot_complex_background(q_full, bg_full, 'Complex bg')
                I_corrected = self.data['Intensity'] - bg_full
                # Limit to cursor Q range (the range actually used in the fit)
                cursor_range = self.graph_window.get_cursor_range()
                if cursor_range is not None:
                    cq_min, cq_max = cursor_range
                    fit_mask = ((q_full >= cq_min) & (q_full <= cq_max)
                                & (I_corrected > 0))
                else:
                    fit_mask = I_corrected > 0
                if np.any(fit_mask):
                    self.graph_window.plot_corrected_data(
                        q_full[fit_mask], I_corrected[fit_mask], 'I−bg'
                    )

            # Plot fit on top so it is visible over other items
            self.graph_window.plot_fit(q_used, I_model_display, 'Fitted Model')

            # Rescaled residuals + quality summary (uniform across all fit tools).
            # Use the raw-basis triple (observed I, model+bg, err) at q_used.
            _quality_suffix = ""
            self._last_quality_metrics = None
            if result.get('I_data') is not None:
                from pyirena.gui.quality_display import compute_quality_display
                q_plot, r_prime, _quality_suffix, _m = compute_quality_display(
                    q_used, result['I_data'], I_model_display, result.get('err'))
                self.graph_window.plot_residuals(q_plot, r_prime)
                self._last_quality_metrics = _m  # stashed for save → NeXus
            elif residuals is not None:
                self.graph_window.plot_residuals(q_used, residuals)
            self.graph_window.plot_distribution(r_grid, distribution)
            dist_std = result.get('distribution_std')
            if dist_std is not None:
                self.graph_window.plot_distribution_uncertainty(r_grid, distribution, dist_std)
            cr = self.graph_window.get_cursor_range()
            if cr is not None:
                self.graph_window.update_trust_bar(r_grid, *cr)

            # ── Status message ────────────────────────────────────────────────
            n_iter = result.get('n_iterations', '?')
            sky_note = result.get('sky_note')
            if sky_note:
                # Update the sky background field to show the auto-adjusted value
                self.maxent_sky_edit.setText(f"{s.maxent_sky_background:.3g}")

            msg = (
                f"Fit complete | method: {s.method} | "
                f"χ²: {chi2:.4g} | "
                f"Vf: {vf:.4g} | "
                f"Rg: {rg:.4g} Å | "
                f"peak r: {peak_r:.4g} Å | "
                f"iterations: {n_iter}"
                f"{_quality_suffix}"
            )
            if sky_note:
                msg += f" | Auto: {sky_note}"
                self.graph_window.show_message(msg, '#e67e22')
            else:
                self.graph_window.show_success_message(msg)
            src = result.get('uncertainty_source')
            unc = result.get('uncertainty') or {}
            how = (" | σ estimated from data" if src == 'estimated' else
                   " | σ = fraction of I (fallback)" if src == 'fraction'
                   and s.uncertainty_mode != 'fraction' else "")
            if unc.get('correlated'):
                how += " — noise looks correlated, σ may be too small"
            self.status_label.setText(f"Fit done: χ²={chi2:.4g}, Vf={vf:.4g}{how}")
            # Remember the setup this fit belongs to; Store refuses after any
            # change to it (review #27).
            self._stamp_fit()

        except Exception as exc:
            self.graph_window.show_error_message(f"Error during fitting: {exc}")
            self.status_label.setText("Fit failed")
            log.exception("Error traceback")

    # ── Slit-smearing display helpers ─────────────────────────────────────────

    def _display_background(self, s, q):
        """Complex background for display/subtraction — SMEARED when smearing is
        active, so the curve overlays the (smeared) data and ``I − bg`` is
        correct.  Mirrors the main fit, which subtracts smear(bg) from the data.
        """
        q = np.asarray(q, dtype=float)
        if getattr(s, 'use_slit_smearing', False) and s.slit_length > 0:
            from pyirena.core.smearing import SlitSmearer
            return SlitSmearer(q, s.slit_length).smear_model(s.compute_complex_background)
        return s.compute_complex_background(q)

    # ── Background fit actions ────────────────────────────────────────────────

    def _replot_background_preview(self):
        """Replot the complex background model and corrected data on the main graph
        without running a full size-distribution fit."""
        if self.data is None or self.graph_window is None:
            return
        s = self._collect_params()
        q_full = self.data['Q']
        # Display (and subtract) the SMEARED background on slit-smeared data so
        # the curve matches the data (see _display_background).
        bg_full = self._display_background(s, q_full)
        # Remove old background/corrected items and redraw
        if self.graph_window._complex_bg_item is not None:
            try:
                self.graph_window.main_plot.removeItem(self.graph_window._complex_bg_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self.graph_window._complex_bg_item = None
        if self.graph_window._corrected_item is not None:
            try:
                self.graph_window.main_plot.removeItem(self.graph_window._corrected_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self.graph_window._corrected_item = None
        if s.power_law_B != 0.0 or s.background != 0.0:
            self.graph_window.plot_complex_background(q_full, bg_full, 'Complex bg')
            I_corrected = self.data['Intensity'] - bg_full
            cursor_range = self.graph_window.get_cursor_range()
            if cursor_range is not None:
                cq_min, cq_max = cursor_range
                fit_mask = ((q_full >= cq_min) & (q_full <= cq_max)
                            & (I_corrected > 0))
            else:
                fit_mask = I_corrected > 0
            if np.any(fit_mask):
                self.graph_window.plot_corrected_data(
                    q_full[fit_mask], I_corrected[fit_mask], 'I−bg'
                )

    def fit_power_law_action(self) -> bool:
        """Fit B·q^(-P) to data using the Q range in the Background tab.

        Returns True when the fit succeeded and its values are in the fields
        (Fit All goes on to the size fit only then).
        """
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return False
        fit_B = self.fit_B_check.isChecked()
        fit_P = self.fit_P_check.isChecked()
        if not fit_B and not fit_P:
            msg = "Check 'Fit B?' and/or 'Fit P?' before fitting the power law."
            self.graph_window.show_error_message(msg)
            self.status_label.setStyleSheet("color: #c0392b; font-weight: bold; padding: 5px;")
            self.status_label.setText(f"⚠ {msg}")
            return False
        try:
            s = self._collect_params()
            q_min, q_max = self._get_bg_fit_q_range(self.pl_q_min_edit, self.pl_q_max_edit)
            result = s.fit_power_law(
                self.data['Q'], self.data['Intensity'],
                q_min, q_max, fit_B=fit_B, fit_P=fit_P
            )
            if result['success']:
                self.power_law_B_edit.setText(f"{result['B']:.6g}")
                self.power_law_P_edit.setText(f"{result['P']:.6g}")
                self.graph_window.show_success_message(result['message'])
                self.status_label.setStyleSheet(
                    "QLabel { color: #7f8c8d; padding: 5px; border-top: 1px solid #bdc3c7; font-size: 10px; }"
                )
                self.status_label.setText(f"P/B fit: B={result['B']:.4g}, P={result['P']:.4g}")
                self._replot_background_preview()
                return True
            self.graph_window.show_error_message(result['message'])
            self.status_label.setText(f"P/B fit failed: {result['message']}")
        except Exception as exc:
            self.graph_window.show_error_message(f"Error fitting P/B: {exc}")
            self.status_label.setText(f"P/B fit failed: {exc}")
            log.exception("Error traceback")
        return False

    def fit_background_action(self) -> bool:
        """Fit flat background by averaging I − B·q^(-P) in the Q range.

        Returns True when the fit succeeded and its value is in the field.
        """
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return False
        try:
            s = self._collect_params()
            q_min, q_max = self._get_bg_fit_q_range(self.bg_q_min_edit, self.bg_q_max_edit)
            result = s.fit_background_term(
                self.data['Q'], self.data['Intensity'], q_min, q_max
            )
            if result['success']:
                self.background_edit.setText(f"{result['background']:.6g}")
                self.graph_window.show_success_message(result['message'])
                self.status_label.setText(f"Background fit: {result['background']:.4g}")
                self._replot_background_preview()
                return True
            self.graph_window.show_error_message(result['message'])
            self.status_label.setText(f"Background fit failed: {result['message']}")
        except Exception as exc:
            self.graph_window.show_error_message(f"Error fitting background: {exc}")
            self.status_label.setText(f"Background fit failed: {exc}")
            log.exception("Error traceback")
        return False

    def fit_all_action(self):
        """Fit power law (if checked), then background (if Q range specified), then sizes."""
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return
        fit_B = self.fit_B_check.isChecked()
        fit_P = self.fit_P_check.isChecked()
        # Each pre-fit step reports its own success; a failed one stops here so
        # the size fit never runs on the old background values (review 37:
        # this used to search the status label for "Error"/"failed", which a
        # failed pre-fit did not always write).  Series runs this method for
        # Sizes and sees the stop as an unchanged fit result.
        # Step 1: Fit power law if at least one parameter is selected
        if (fit_B or fit_P) and not self.fit_power_law_action():
            return
        # Step 2: Fit flat background if a Q range is specified
        bg_qmin = self.bg_q_min_edit.text().strip()
        bg_qmax = self.bg_q_max_edit.text().strip()
        if bg_qmin and bg_qmax and not self.fit_background_action():
            return
        # Step 3: Fit size distribution
        self.run_fit()

    # ── Cursor range helpers (Background tab) ────────────────────────────────

    def _set_pl_q_from_cursors(self):
        """Copy current cursor Q positions into the power-law Q range fields."""
        if self.graph_window is None:
            return
        cr = self.graph_window.get_cursor_range()
        if cr is None:
            self.graph_window.show_error_message("Load data first to initialise cursors.")
            return
        q_min, q_max = cr
        self.pl_q_min_edit.setText(f"{q_min:.6g}")
        self.pl_q_max_edit.setText(f"{q_max:.6g}")

    def _set_bg_q_from_cursors(self):
        """Copy current cursor Q positions into the flat-background Q range fields."""
        if self.graph_window is None:
            return
        cr = self.graph_window.get_cursor_range()
        if cr is None:
            self.graph_window.show_error_message("Load data first to initialise cursors.")
            return
        q_min, q_max = cr
        self.bg_q_min_edit.setText(f"{q_min:.6g}")
        self.bg_q_max_edit.setText(f"{q_max:.6g}")

    # ── Monte-Carlo uncertainty estimation ───────────────────────────────────

    def calculate_uncertainty(self):
        """Run N noise-perturbed fits to estimate size distribution uncertainties.

        Runs on a worker thread; a second click cancels (finished fits are kept).

        Each data point is perturbed by  ΔI = σᵢ · N(0,1)  where σᵢ is the
        measurement error.  The spread of the resulting size distributions gives
        per-bin statistical uncertainties; Rg, Vf, and peak r are also propagated.

        The number of perturbed fits is controlled by the Passes spinner (default 10).
        For Monte Carlo each perturbed fit uses a single internal MC run.
        """
        if self._jobs.busy:
            self._jobs.cancel()
            return
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return
        if self.fit_result is None:
            self.graph_window.show_error_message(
                "Run a fit first before calculating uncertainty."
            )
            return

        s = self._collect_params()

        # Number of perturbed fits — controlled by the Passes spinner.  (For
        # the Monte Carlo method the core uses one internal run per refit.)
        N_runs = self.unc_n_runs_spin.value()

        q, intensity, error = self._get_q_filtered_data()

        if len(q) < 5:
            self.graph_window.show_error_message(
                "Too few data points in Q range (need ≥ 5)."
            )
            return

        self.status_label.setText(f"Running {N_runs} MC fits for uncertainty…")
        q, intensity = np.array(q), np.array(intensity)
        error = np.array(error) if error is not None else None

        # Perturbation σ is the effective error the fit weights by (fractional
        # error / error scale honoured); data with no measured error are
        # refused unless fractional error is on (issue #38). Runs on a worker
        # thread; clicking the button again cancels and keeps finished fits.
        from pyirena.state.state_manager import generated_noise_sigma
        noise = generated_noise_sigma(intensity, error, self.state_manager)

        def job(progress_cb, cancel_cb):
            return s.calculate_uncertainty_mc(q, intensity, error, n_runs=N_runs,
                                              noise_sigma=noise,
                                              progress_cb=progress_cb,
                                              cancel_cb=cancel_cb)

        def progress(n_done, n_runs):
            self.status_label.setText(f"MC uncertainty: fit {n_done}/{n_runs} …")

        self._jobs.start(job, lambda mc: self._finish_uncertainty(mc, N_runs),
                         on_error=lambda m: self.graph_window.show_error_message(
                             f"MC uncertainty failed: {m}"),
                         on_progress=progress, button=self.uncertainty_button,
                         cancellable=True, busy_text="Cancel MC")

    def _finish_uncertainty(self, mc, N_runs):
        """Show a finished (or cancelled) MC uncertainty run (GUI thread)."""
        n_ok = mc['n_ok']
        if not mc['available']:
            self.graph_window.show_error_message(
                f"MC uncertainty not computed: {mc['reason']}."
            )
            self.status_label.setText(f"MC uncertainty: {n_ok}/{N_runs} fits OK — not computed")
            return

        r_grid_ref = mc['r_grid']
        dist_mean, dist_std = mc['distribution_mean'], mc['distribution_std']
        rg_mean, rg_std = mc['rg_mean'], mc['rg_std']
        vf_mean, vf_std = mc['volume_fraction_mean'], mc['volume_fraction_std']
        pr_mean, pr_std = mc['peak_r_mean'], mc['peak_r_std']

        # Store MC scalar stats so _results_to_graph can include uncertainties
        self._mc_rg_std   = rg_std
        self._mc_vf_std   = vf_std
        self._mc_pr_std   = pr_std
        # Per-bin σ of the distribution, written by Store in File as
        # distribution_std (the batch MC path stores the same thing).
        self._mc_dist_std = (np.asarray(dist_std, dtype=float)
                             if dist_std is not None else None)
        # The whole MC result: Store in File writes rg_std, volume_fraction_std,
        # peak_r_std and the run counts next to the fit's own values.
        self._mc_summary = mc

        # Update result fields with ± notation (2 sig figs on uncertainty)
        self.result_rg.setText(_fmt_unc(rg_mean, rg_std))
        self.result_vf.setText(_fmt_unc(vf_mean, vf_std))
        self.result_peak_r.setText(_fmt_unc(pr_mean, pr_std))

        # Re-plot the mean distribution with uncertainty error bars
        self.graph_window.plot_distribution(r_grid_ref, dist_mean)
        self.graph_window.plot_distribution_uncertainty(r_grid_ref, dist_mean, dist_std)
        cr = self.graph_window.get_cursor_range()
        if cr is not None:
            self.graph_window.update_trust_bar(r_grid_ref, *cr)

        runs = (f"cancelled — {n_ok} of {mc.get('n_done', n_ok)} finished fits OK"
                if self._jobs.cancelled else f"{n_ok}/{N_runs} fits OK")
        if mc.get('sigma_source') == 'generated':
            runs += ", σ = I × generated-uncertainty fraction"
        msg = (
            f"MC uncertainty ({runs}) | "
            f"Rg: {rg_mean:.4g} ± {rg_std:.4g} Å | "
            f"Vf: {vf_mean:.4g} ± {vf_std:.4g} | "
            f"peak r: {pr_mean:.4g} ± {pr_std:.4g} Å"
        )
        self.graph_window.show_success_message(msg)
        self.status_label.setText(
            f"MC done ({n_ok}/{N_runs}): Rg={rg_mean:.4g}±{rg_std:.4g} Å"
        )

    # ── Revert / Reset ───────────────────────────────────────────────────────

    def _revert(self):
        if self._param_backup is None:
            self.graph_window.show_error_message("No previous state to revert to.")
            return
        # Revert by re-applying the backed-up SizesDistribution params
        s = self._param_backup
        self._apply_sizes_to_gui(s)
        self.graph_window.show_message("Reverted to pre-fit parameters.")

    def _results_to_graph(self):
        """Annotate the I(Q) plot with the current fitted Sizes results.

        Mirrors the Unified Fit "Results to graphs" behaviour: a text box
        with the key result values is anchored on top of the data near
        Q ≈ 2π/Rg, which is the Guinier knee for a single-size system.
        """
        if self.fit_result is None:
            self.graph_window.show_error_message(
                "No fit results yet — run a fit first."
            )
            return
        if self.data is None or self.data.get('Q') is None:
            self.graph_window.show_error_message(
                "No data loaded — cannot anchor the annotation."
            )
            return

        from pyirena.gui.fmt_utils import eng_fmt

        result = self.fit_result
        rg     = result.get('rg')
        vf     = result.get('volume_fraction')
        chi2   = result.get('chi_squared')
        n_data = result.get('n_data')
        r_grid = result.get('r_grid')
        dist   = result.get('distribution')

        peak_r = None
        if r_grid is not None and dist is not None and len(dist) > 0:
            peak_idx = int(np.argmax(dist))
            peak_r = float(r_grid[peak_idx])

        # Pick anchor point on the data near Q = 2π/Rg.  Fall back to the
        # middle of the data range if Rg is missing or out of bounds.
        q_data = np.asarray(self.data['Q'])
        i_data = np.asarray(self.data['Intensity'])
        valid  = np.isfinite(q_data) & np.isfinite(i_data) & (q_data > 0) & (i_data > 0)
        if not np.any(valid):
            self.graph_window.show_error_message(
                "Data has no positive Q / I points — cannot anchor the annotation."
            )
            return
        qv, iv = q_data[valid], i_data[valid]

        if rg is not None and np.isfinite(rg) and rg > 0:
            target_q = 2.0 * np.pi / rg
        else:
            target_q = qv[len(qv) // 2]
        target_q = float(np.clip(target_q, qv.min(), qv.max()))
        anchor_idx = int(np.argmin(np.abs(qv - target_q)))
        q_pos = float(qv[anchor_idx])
        y_pos = float(iv[anchor_idx])

        # MC uncertainties stored by calculate_uncertainty() (None if MC not run)
        rg_std = getattr(self, '_mc_rg_std', None)
        vf_std = getattr(self, '_mc_vf_std', None)
        pr_std = getattr(self, '_mc_pr_std', None)

        def _with_unc(val, std, unit=''):
            if std is not None and np.isfinite(std) and std > 0:
                return f"{eng_fmt(val)}{unit} ± {eng_fmt(std)}{unit}"
            return f"{eng_fmt(val)}{unit}"

        # Build the annotation text.  Skip values the fit didn't supply.
        lines = ["Sizes fit:"]
        if rg     is not None and np.isfinite(rg):
            lines.append(f"Rg     = {_with_unc(rg, rg_std, ' Å')}")
        if peak_r is not None and np.isfinite(peak_r):
            lines.append(f"Peak r = {_with_unc(peak_r, pr_std, ' Å')}")
        if vf     is not None and np.isfinite(vf):
            lines.append(f"Vf     = {_with_unc(vf, vf_std)}")
        if chi2   is not None and np.isfinite(chi2):
            chi2_line = f"χ²     = {eng_fmt(chi2)}"
            if n_data:
                chi2_line += f"  (target: {int(n_data)})"
            lines.append(chi2_line)

        self.graph_window.clear_result_text_annotations()
        self.graph_window.add_result_text_annotation(
            q_pos, y_pos, "\n".join(lines), color='black'
        )
        self.graph_window.show_success_message(
            "Results annotated on graph."
        )

    def reset_to_defaults(self):
        s = SizesDistribution()  # Default values
        self._apply_sizes_to_gui(s)
        self.graph_window.show_message("Reset to default parameters.")

    def _apply_sizes_to_gui(self, s: SizesDistribution):
        self.shape_combo.setCurrentText(s.shape)
        ar = s.shape_params.get('aspect_ratio', 1.5)
        self.aspect_ratio_edit.setText(str(ar))
        self.contrast_edit.setText(str(s.contrast))
        self.rmin_edit.setText(str(s.r_min))
        self.rmax_edit.setText(str(s.r_max))
        self.nbins_spin.setValue(s.n_bins)
        self.log_spacing_check.setChecked(s.log_spacing)
        self.background_edit.setText(str(s.background))
        self.power_law_B_edit.setText(str(s.power_law_B))
        self.power_law_P_edit.setText(str(s.power_law_P))
        self.method_combo.setCurrentText(s.method)
        self.maxent_sky_edit.setText(str(s.maxent_sky_background))
        self.maxent_maxiter_spin.setValue(s.maxent_max_iter)
        self.reg_evalue_edit.setText(str(s.regularization_evalue))
        self.reg_minratio_edit.setText(str(s.regularization_min_ratio))
        self.tnnls_approach_edit.setText(str(s.tnnls_approach_param))
        self.tnnls_maxiter_spin.setValue(s.tnnls_max_iter)
        self.error_scale_edit.setText(str(s.error_scale))
        self._set_uncertainty_mode(s.uncertainty_mode)
        self.frac_error_value_edit.setText(str(s.fractional_error_value))
        self._on_frac_error_toggled()

    # ── State save / load ────────────────────────────────────────────────────

    def _collect_state(self) -> dict:
        """Serialize current GUI state to a flat dict."""
        s = self._collect_params()
        state = {
            'r_min': s.r_min,
            'r_max': s.r_max,
            'n_bins': s.n_bins,
            'log_spacing': s.log_spacing,
            'shape': s.shape,
            'contrast': s.contrast,
            'aspect_ratio': s.shape_params.get('aspect_ratio', 1.5),
            'background': s.background,
            'method': s.method,
            'maxent_sky_background': s.maxent_sky_background,
            'maxent_stability': s.maxent_stability,
            'maxent_max_iter': s.maxent_max_iter,
            'regularization_evalue': s.regularization_evalue,
            'regularization_min_ratio': s.regularization_min_ratio,
            'tnnls_approach_param': s.tnnls_approach_param,
            'tnnls_max_iter': s.tnnls_max_iter,
            'montecarlo_convergence': s.montecarlo_convergence,
            'unc_n_runs': self.unc_n_runs_spin.value(),
            'montecarlo_max_iter': s.montecarlo_max_iter,
            'error_scale': s.error_scale,
            'uncertainty_mode': s.uncertainty_mode,
            'fractional_error': s.fractional_error,
            'fractional_error_value': s.fractional_error_value,
            'power_law_B': s.power_law_B,
            'power_law_P': s.power_law_P,
            # Slit smearing changes the fitted sizes, so a saved setup that
            # omits it comes back as a pinhole fit — a different answer, with
            # nothing to show it changed.
            'use_slit_smearing': bool(s.use_slit_smearing),
            'slit_length': float(s.slit_length or 0.0),
            'load_slit_smeared': self.slit_state_keys()['load_slit_smeared'],
            # Whether to fit B / P when "Fit P/B" or "Fit All" runs.  Persisted
            # so the GUI remembers the user's choice and scripts can drive a
            # background pre-fit before the size fit (see batch.fit_sizes).
            'fit_power_law_B': self.fit_B_check.isChecked(),
            'fit_power_law_P': self.fit_P_check.isChecked(),
            'power_law_q_min': self.pl_q_min_edit.text().strip() or None,
            'power_law_q_max': self.pl_q_max_edit.text().strip() or None,
            'background_q_min': self.bg_q_min_edit.text().strip() or None,
            'background_q_max': self.bg_q_max_edit.text().strip() or None,
        }
        # Save cursor Q range so it survives across sessions
        if self.graph_window is not None:
            cr = self.graph_window.get_cursor_range()
            if cr is not None:
                state['cursor_q_min'] = cr[0]
                state['cursor_q_max'] = cr[1]
        return state

    def _apply_state(self, state: dict):
        # Cursor Q range: store for application once data (and thus cursors) are loaded
        q_min = state.get('cursor_q_min')
        q_max = state.get('cursor_q_max')
        if q_min is not None and q_max is not None:
            try:
                self._pending_cursor_q_range = (float(q_min), float(q_max))
            except (TypeError, ValueError):
                self._pending_cursor_q_range = None
            # Data already loaded: apply now, where it can be seen, instead of
            # holding it back for the next file (#32).
            if self._pending_cursor_q_range is not None and self.data is not None:
                from pyirena.gui.q_range_ui import clamp_q_range
                rng = clamp_q_range(*self._pending_cursor_q_range, self.data['Q'])
                if rng is not None:
                    self.graph_window.set_cursor_range(*rng)
                self._pending_cursor_q_range = None

        self.rmin_edit.setText(str(state.get('r_min', 10.0)))
        self.rmax_edit.setText(str(state.get('r_max', 1000.0)))
        self.nbins_spin.setValue(int(state.get('n_bins', 200)))
        self.log_spacing_check.setChecked(bool(state.get('log_spacing', True)))
        self.shape_combo.setCurrentText(state.get('shape', 'sphere'))
        self.contrast_edit.setText(str(state.get('contrast', 1.0)))
        self.aspect_ratio_edit.setText(str(state.get('aspect_ratio', 1.5)))
        self.background_edit.setText(str(state.get('background', 0.0)))
        method = state.get('method', 'regularization')
        if method == 'mcsas':
            method = 'montecarlo'
        self.method_combo.setCurrentText(method)
        self.maxent_sky_edit.setText(str(state.get('maxent_sky_background', 1e-6)))
        self.maxent_maxiter_spin.setValue(int(state.get('maxent_max_iter', 1000)))
        self.reg_evalue_edit.setText(str(state.get('regularization_evalue', 1.0)))
        self.reg_minratio_edit.setText(str(state.get('regularization_min_ratio', 1e-4)))
        self.tnnls_approach_edit.setText(str(state.get('tnnls_approach_param', 0.95)))
        self.tnnls_maxiter_spin.setValue(int(state.get('tnnls_max_iter', 1000)))
        self.montecarlo_conv_edit.setText(str(
            state.get('montecarlo_convergence') or state.get('mcsas_convergence', 1.0)))
        self.montecarlo_maxiter_spin.setValue(int(
            state.get('montecarlo_max_iter') or state.get('mcsas_max_iter', 100000)))
        self.unc_n_runs_spin.setValue(int(state.get('unc_n_runs', 10)))
        self.error_scale_edit.setText(str(state.get('error_scale', 1.0)))
        mode = state.get('uncertainty_mode')
        if mode not in ('data', 'estimate', 'fraction'):     # before 1.5.0
            mode = 'fraction' if state.get('fractional_error', False) else 'data'
        self._set_uncertainty_mode(mode)
        self.frac_error_value_edit.setText(str(state.get('fractional_error_value', 0.03)))
        self._on_frac_error_toggled()
        self.power_law_B_edit.setText(str(state.get('power_law_B', 0.0)))
        self.power_law_P_edit.setText(str(state.get('power_law_P', 4.0)))
        self.fit_B_check.setChecked(bool(state.get('fit_power_law_B', False)))
        self.fit_P_check.setChecked(bool(state.get('fit_power_law_P', False)))
        pl_q_min = state.get('power_law_q_min')
        pl_q_max = state.get('power_law_q_max')
        self.pl_q_min_edit.setText(str(pl_q_min) if pl_q_min is not None else '')
        self.pl_q_max_edit.setText(str(pl_q_max) if pl_q_max is not None else '')
        bg_q_min = state.get('background_q_min')
        bg_q_max = state.get('background_q_max')
        self.bg_q_min_edit.setText(str(bg_q_min) if bg_q_min is not None else '')
        self.bg_q_max_edit.setText(str(bg_q_max) if bg_q_max is not None else '')
        # Slit keys are saved; read them back too (review #31).
        self._apply_slit_state(state)

    def load_state(self):
        state = self.state_manager.get('sizes')
        if state:
            try:
                self._apply_state(state)
            except Exception as exc:
                log.warning("Could not restore sizes state: %s", exc)

    def save_state(self):
        state = self._collect_state()
        self.state_manager.update('sizes', state)
        if self.state_manager.save():
            QMessageBox.information(self, "State Saved", "State saved successfully.")
            self.status_label.setText("State saved")
        else:
            QMessageBox.warning(self, "Save Failed", "Failed to save state.")

    def closeEvent(self, event):
        """Auto-save state on close (silent — no confirmation dialog)."""
        self._jobs.shutdown()
        try:
            self.state_manager.update('sizes', self._collect_state())
            self.state_manager.save()
        except Exception as exc:
            log.warning("Could not auto-save sizes state on close: %s", exc)
        super().closeEvent(event)

    def _load_setup_from_file(self):
        """Restore the full Sizes setup from a NXcanSAS file.

        Reads the ``_pyirena_config`` attribute embedded by
        :func:`pyirena.io.nxcansas_sizes.save_sizes_results` (or by the
        pyirena-ai agent) and replays it through :meth:`_apply_state` so
        every control matches what was stored.
        """
        from pyirena.gui.setup_loader import prompt_and_load_setup
        if self.data is not None and self.data.get('filepath'):
            default_folder = str(Path(self.data['filepath']).parent)
            suggested = str(self.data['filepath'])
        else:
            default_folder = self._get_data_folder()
            suggested = None

        prompt_and_load_setup(
            parent=self,
            tool="sizes",
            default_folder=default_folder,
            apply_state=self._apply_state,
            on_status=lambda msg: self.status_label.setText(msg),
            suggested_path=suggested,
        )

    def _get_data_folder(self) -> str:
        """Return the folder of the currently loaded data file, or cwd."""
        if self.data is not None:
            fp = self.data.get('filepath')
            if fp:
                return str(Path(fp).parent)
        return str(Path.cwd())

    def export_parameters(self):
        """Export current Sizes parameters to a pyIrena JSON config file."""
        import datetime
        import json

        from pyirena import __version__ as _version

        default_dir = self._get_data_folder()
        default_path = str(Path(default_dir) / "pyirena_config.json")

        try:
            _save_opts = QFileDialog.Option.DontConfirmOverwrite | QFileDialog.Option.DontUseNativeDialog
        except AttributeError:
            _save_opts = QFileDialog.DontConfirmOverwrite | QFileDialog.DontUseNativeDialog
        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "Export Sizes Parameters",
            default_path,
            "pyIrena Config (*.json);;All Files (*)",
            options=_save_opts,
        )
        if not file_path:
            return

        file_path = Path(file_path)

        # Load existing config or start fresh
        config = {}
        if file_path.exists():
            try:
                with open(file_path, 'r', encoding='utf-8') as f:
                    config = json.load(f)
            except Exception:
                config = {}

            if '_pyirena_config' not in config:
                QMessageBox.warning(
                    self,
                    "Not a pyIrena File",
                    f"The selected file is not a pyIrena configuration file:\n{file_path}\n\n"
                    "Choose a different file or enter a new filename."
                )
                return

            if 'sizes' in config:
                reply = QMessageBox.question(
                    self,
                    "Update Sizes Section?",
                    f"This file already has a Sizes section. Only that section will be "
                    f"updated — all other tool settings in this file are preserved.\n\n"
                    f"{file_path}",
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
        config['_pyirena_config']['written_by'] = f"pyIrena {_version}"

        state = self._collect_state()
        self.state_manager.update('sizes', state)
        config['sizes'] = self.state_manager.get('sizes')

        try:
            with open(file_path, 'w', encoding='utf-8') as f:
                json.dump(config, f, indent=2)
        except Exception as e:
            QMessageBox.warning(self, "Export Failed", f"Could not write file:\n{e}")
            return

        msg = f"Sizes parameters saved to: {file_path.name}"
        self.status_label.setText(msg)
        if self.graph_window:
            self.graph_window.show_success_message(msg)

    def import_parameters(self):
        """Import Sizes parameters from a pyIrena JSON config file."""
        import json

        default_dir = self._get_data_folder()

        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Import Sizes Parameters",
            default_dir,
            "pyIrena Config (*.json);;All Files (*)"
        )
        if not file_path:
            return

        file_path = Path(file_path)

        try:
            with open(file_path, 'r', encoding='utf-8') as f:
                config = json.load(f)
        except Exception as e:
            QMessageBox.warning(self, "Import Failed", f"Could not read file:\n{e}")
            return

        if '_pyirena_config' not in config:
            QMessageBox.warning(
                self,
                "Not a pyIrena File",
                f"The selected file is not a pyIrena configuration file:\n{file_path}"
            )
            return

        if 'sizes' not in config:
            QMessageBox.warning(
                self,
                "No Sizes Parameters",
                f"The file does not contain a Sizes parameter group:\n{file_path}"
            )
            return

        sizes_state = config['sizes']
        self.state_manager.update('sizes', sizes_state)
        self._apply_state(sizes_state)

        written_by = config['_pyirena_config'].get('written_by', 'unknown version')
        msg = f"Sizes parameters loaded from: {file_path.name}  (written by {written_by})"
        self.status_label.setText(f"Loaded config: {file_path.name}")
        if self.graph_window:
            self.graph_window.show_success_message(msg)

    # ── Results as text ──────────────────────────────────────────────────────

    def results_for_report(self):
        """Current results in the dict shape :mod:`pyirena.core.reporting` takes.

        Mirrors ``load_sizes_results()``: the setup state (grid, method, shape,
        background…) with the fit scalars merged in, so the text a user copies
        from the panel matches what the Data Selector reports from the saved
        file.
        """
        if self.fit_result is None:
            return None
        from datetime import datetime as _dt

        result = self.fit_result
        try:
            report = dict(self._collect_state())
        except Exception:
            log.debug("suppressed exception collecting sizes state", exc_info=True)
            report = {}

        report.update({
            'r_grid':          result.get('r_grid'),
            'distribution':    result.get('distribution'),
            'residuals':       result.get('residuals'),
            'chi_squared':     result.get('chi_squared'),
            'volume_fraction': result.get('volume_fraction'),
            'rg':              result.get('rg'),
            'r_rms_volume':    result.get('r_rms_volume'),
            'n_iterations':    result.get('n_iterations'),
            'slit_length':     float(result.get('slit_length', 0.0) or 0.0),
            'fit_quality':     getattr(self, '_last_quality_metrics', None),
            'timestamp':       _dt.now().strftime('%Y-%m-%d %H:%M:%S'),
        })
        cursor_range = (
            self.graph_window.get_cursor_range() if self.graph_window else None
        )
        if cursor_range is not None:
            report['cursor_q_min'], report['cursor_q_max'] = cursor_range
        return report

    def _data_info_for_report(self):
        """Q/I/error arrays for the report's data-summary section."""
        if not self.data:
            return None
        return {
            'Q': self.data['Q'],
            'I': self.data['Intensity'],
            'I_error': self.data.get('Error'),
        }

    # ── Store results to file ────────────────────────────────────────────────

    def _distribution_std_to_store(self, result):
        """Per-bin σ of P(r) for Store in File.

        The Monte-Carlo uncertainty run wins (as in ``batch.fit_sizes``); the
        fit method's own spread (Monte Carlo inversion with several
        repetitions) is the fallback.  An MC σ on a different grid than the
        stored distribution is not written.
        """
        mc_std = getattr(self, '_mc_dist_std', None)
        r_grid = result.get('r_grid')
        if (mc_std is not None and r_grid is not None
                and np.shape(mc_std) == np.shape(r_grid)):
            return mc_std
        return result.get('distribution_std')


    def _fit_stamp_extra(self) -> dict:
        """The fit's Q range, which the setup dict does not carry (#27)."""
        rng = self.graph_window.get_cursor_range()
        return {"q_range": None if rng is None else [float(rng[0]), float(rng[1])]}

    def store_results_to_file(self):
        """Save size distribution results to NXcanSAS HDF5 file."""
        from pyirena.io.nxcansas_sizes import save_sizes_results

        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return False
        if self.fit_result is None:
            self.graph_window.show_error_message(
                "No fit results yet — run a fit first."
            )
            return False
        if self._store_blocked_by_edits():
            return False

        try:
            source_path = self.data.get('filepath')
            is_nxcansas = self.data.get('is_nxcansas', False)

            if source_path is None:
                self.graph_window.show_error_message(
                    "Cannot determine output file — load data from a file first."
                )
                return False

            from pyirena.io.nxcansas_unified import get_output_filepath
            output_path = get_output_filepath(Path(source_path), is_nxcansas)

            q = self.data['Q']
            i_err_raw = self.data.get('Error')

            # Apply cursor Q range if set
            cursor_range = self.graph_window.get_cursor_range()
            if cursor_range is not None:
                q_min, q_max = cursor_range
                mask = (q >= q_min) & (q <= q_max)
                q_fit = q[mask]
                i_data = self.data['Intensity'][mask]
                i_err = i_err_raw[mask] if i_err_raw is not None else None
            else:
                q_fit = q
                i_data = self.data['Intensity']
                i_err = i_err_raw

            result = self.fit_result
            params = self._collect_state()
            # Fit results
            params['chi_squared'] = result.get('chi_squared')
            params['volume_fraction'] = result.get('volume_fraction')
            params['rg'] = result.get('rg')
            params['r_rms_volume'] = result.get('r_rms_volume')
            params['n_iterations'] = result.get('n_iterations')
            params.update(self.sizes.uncertainty_record(result)
                          if self.sizes is not None else {})
            # Slit-smearing provenance (stored as attrs via the params whitelist).
            params['slit_length'] = float(result.get('slit_length', 0.0) or 0.0)
            params['data_is_slit_smeared'] = bool(result.get('data_is_slit_smeared', False))

            # Use the q/I/err the fit actually used (post internal NaN/non-positive
            # mask) so all stored arrays have matching lengths.  Falls back to the
            # cursor-range arrays for legacy fit objects.
            q_fit  = result.get('q',      q_fit)
            i_data = result.get('I_data', i_data)
            i_err  = result.get('err',    i_err)

            # Snapshot the full GUI state for round-trip restore via
            # "Load Setup from File…".  Re-derived from controls so it
            # mirrors exactly what the user sees right now.
            try:
                setup_state = self._collect_state()
            except Exception:
                setup_state = None

            save_sizes_results(
                filepath=output_path,
                q=q_fit,
                intensity_data=i_data,
                intensity_model=result['model_intensity'],
                residuals=result.get('residuals', np.zeros_like(q_fit)),
                r_grid=result['r_grid'],
                distribution=result['distribution'],
                params=params,
                intensity_error=i_err,
                distribution_std=self._distribution_std_to_store(result),
                mc_uncertainty=getattr(self, '_mc_summary', None),
                setup_state=setup_state,
                fit_quality=getattr(self, '_last_quality_metrics', None),
                intensity_model_ideal=result.get('model_intensity_ideal'),
            )

            self.graph_window.show_success_message(
                f"Results stored to: {output_path.name}"
            )
            self.status_label.setText(f"Stored to {output_path.name}")
            return True

        except Exception as exc:
            self.graph_window.show_error_message(f"Error storing results: {exc}")
            log.exception("Error traceback")
        return False


# ─────────────────────────────────────────────────────────────────────────────
# Utility
# ─────────────────────────────────────────────────────────────────────────────

def _fmt(value, sig=4):
    """Format a scalar for display (3-4 sig figs)."""
    try:
        v = float(value)
        if not np.isfinite(v):
            return "—"
        if v == 0:
            return "0"
        if abs(v) < 0.01 or abs(v) >= 10000:
            return f"{v:.{sig-1}e}"
        return f"{v:.{sig}g}"
    except Exception:
        return "—"


def _fmt_unc(value, uncertainty):
    """Format 'value ± uncertainty' with 2 significant figures on the uncertainty.

    The value is rounded to the same decimal place as the last significant digit
    of the uncertainty.  Falls back to _fmt for each if uncertainty is not finite
    or positive.

    Examples
    --------
    _fmt_unc(123.456, 1.23)   → "123 ± 1.2"
    _fmt_unc(0.01234, 0.00123) → "0.0123 ± 0.0012"
    _fmt_unc(1.23e-5, 1.1e-6) → "1.23e-05 ± 1.1e-06"
    """
    import math
    try:
        v = float(value)
        u = float(uncertainty)
        if not (np.isfinite(v) and np.isfinite(u) and u > 0):
            return f"{_fmt(v)} ± {_fmt(u)}"
        mag_u = math.floor(math.log10(abs(u)))       # exponent of leading digit of u
        dp = max(0, 1 - mag_u)                        # decimal places for 2 sig figs
        # Use plain fixed-point when values are in a human-friendly range
        use_exp = abs(v) >= 1e5 or (abs(v) < 1e-3 and v != 0)
        if use_exp:
            # Scale both to same power of 10 as the value for consistency
            exp = math.floor(math.log10(abs(v))) if v != 0 else 0
            scale = 10 ** exp
            v_s = v / scale
            u_s = u / scale
            dp_s = max(0, 1 - (mag_u - exp))
            return f"{v_s:.{dp_s}f}e{exp:+03d} ± {u_s:.{dp_s}f}e{exp:+03d}"
        return f"{v:.{dp}f} ± {u:.{dp}f}"
    except Exception:
        return f"{_fmt(value)} ± {_fmt(uncertainty)}"
