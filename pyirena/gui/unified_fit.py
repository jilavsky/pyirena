"""Unified Fit GUI panel for pyIrena.

The largest panel in the package: ``UnifiedFitPanel`` (controls, level
management, fitting) plus ``UnifiedFitGraphWindow`` (I(Q) plot, cursors,
residuals).  Thin over :mod:`pyirena.core.unified`; state round-trips
through ``StateManager`` and the HDF5-embedded ``_pyirena_config``.

See ``docs/tools/unified-fit.md``.
"""

import logging

log = logging.getLogger(__name__)


import copy
import sys
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.tool_config import is_panel_level, unified_level_from_config, without_view_state
from pyirena.core.unified import (
    UNIFIED_STATE_SCHEMA_VERSION,
    UnifiedFitModel,
    UnifiedLevel,
    panel_auto_limits,
)
from pyirena.gui._qt import (
    QApplication,
    QBrush,
    QCheckBox,
    QColor,
    QComboBox,
    QDesktopServices,
    QDialog,
    QDoubleValidator,
    QFileDialog,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPen,
    QPointF,
    QPushButton,
    QRadioButton,
    QRectF,
    QScrollArea,
    QSizePolicy,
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
from pyirena.gui.fit_stamp import FitStampMixin
from pyirena.gui.fit_worker import FitJobRunner
from pyirena.gui.plot_export import (
    attach_plot_export,
    save_plot_image,
    tag_curve_uncertainty,
)
from pyirena.gui.q_range_ui import QRangeFields
from pyirena.gui.report_buttons import make_report_buttons
from pyirena.gui.sas_plot import (
    RadiusAxisItem,
    _LimitedAxisItem,
    add_slope_line_menu,
    is_flat_intensity,
    robust_y_bounds,
)
from pyirena.gui.series import SeriesHostMixin, attach_series_drawer
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.slit_smearing_ui import SlitSmearingMixin
from pyirena.gui.theme import apply_theme, set_button_role
from pyirena.gui.window_state import install_window_state
from pyirena.io.model_data import is_model_data_file
from pyirena.io.result_kind import RESULT_KIND_CALCULATED, RESULT_KIND_FITTED
from pyirena.state import StateManager

# AI advisor — optional; buttons hidden if anthropic/keyring not installed
_AI_ADVISOR_AVAILABLE = False
try:
    import anthropic as _anthropic_check  # noqa: F401

    from pyirena.gui.ai_advisor import (
        AiAdvisorConfigDialog,
        launch_unified_fit_advisor,
    )
    _AI_ADVISOR_AVAILABLE = True
except ImportError:
    log.debug("suppressed exception", exc_info=True)


class ScrubbableLineEdit(QLineEdit):
    """
    Enhanced QLineEdit that allows changing values with mouse wheel.

    Features:
    - Mouse wheel alone: Change by 1% of current value (or by 1 if small)
    - Shift + wheel: Change by 10% of current value (coarse)
    - Ctrl/Cmd + wheel: Change by 0.1% of current value (fine)

    For most parameters (B, Rg, G), step adapts to current value so you can explore large ranges.
    For P parameter, use fixed step based on typical values (3-4) for precision.
    """

    def __init__(self, *args, use_fixed_step=False, fixed_reference=4.0, **kwargs):
        super().__init__(*args, **kwargs)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.use_fixed_step = use_fixed_step
        self.fixed_reference = fixed_reference

    def wheelEvent(self, event):
        """Handle mouse wheel events to change numerical values."""
        # Only process if widget has focus or mouse is over it
        if not self.hasFocus():
            # Give focus when wheel is used
            self.setFocus()

        # Try to get current value
        try:
            current_value = float(self.text())
        except (ValueError, AttributeError):
            # Not a valid number, don't process
            super().wheelEvent(event)
            return

        # Determine delta based on wheel movement
        # event.angleDelta().y() is typically +120 or -120 for one notch
        delta_notches = event.angleDelta().y() / 120.0

        # Determine step size based on modifier keys
        modifiers = event.modifiers()

        if modifiers & Qt.KeyboardModifier.ShiftModifier:
            # Shift = coarse adjustment (10% of value)
            step_factor = 0.1
        elif modifiers & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier):
            # Ctrl/Cmd = fine adjustment (0.1% of value)
            step_factor = 0.001
        else:
            # No modifier = medium adjustment (1% of value)
            step_factor = 0.01

        # Calculate step size
        # Use fixed reference for P parameter (stays in narrow range)
        # Use current value for B, Rg, G (can span many orders of magnitude)
        if self.use_fixed_step:
            # P parameter: step based on fixed reference (e.g., 4.0)
            reference_value = self.fixed_reference
        else:
            # B, Rg, G: step adapts to current value
            reference_value = current_value

        # Special case: if exactly at zero, use small absolute step to get started
        if abs(current_value) == 0:
            step = 0.01  # Small starting value when at zero
        else:
            # Pure percentage-based step (works from 1e-9 to 1e9)
            step = abs(reference_value) * step_factor

        # Apply delta
        new_value = current_value + (delta_notches * step)

        # Physical parameters (G, Rg, B, P) should never be negative
        # Enforce minimum of 0 (or validator minimum if set)
        minimum_value = 0.0

        # Check validator limits if present
        if self.validator():
            validator = self.validator()
            if hasattr(validator, 'bottom') and hasattr(validator, 'top'):
                # QDoubleValidator has bottom/top
                bottom = validator.bottom()
                top = validator.top()
                minimum_value = max(0.0, bottom)  # Use validator min but not less than 0
                new_value = max(minimum_value, min(top, new_value))
            else:
                # No explicit limits, but still enforce >= 0
                new_value = max(minimum_value, new_value)
        else:
            # No validator, enforce >= 0
            new_value = max(minimum_value, new_value)

        from pyirena.gui.fmt_utils import eng_fmt_edit
        self.setText(eng_fmt_edit(new_value, sig=4))
        self.editingFinished.emit()

        # Accept the event so it doesn't propagate
        event.accept()


class _SafeInfiniteLine(pg.InfiniteLine):
    """
    pg.InfiniteLine subclass that prevents PySide6/Shiboken segfaults on macOS ARM.

    On PySide6 6.x, if a Python exception escapes a QGraphicsItem virtual method
    override (mouseMoveEvent, mouseDragEvent), Shiboken calls PepException_GetArgs()
    on an already-invalid pointer and segfaults.  Wrapping those overrides here in
    try/except ensures no exception can reach the C++→Python boundary.
    """

    def mouseMoveEvent(self, ev):
        try:
            super().mouseMoveEvent(ev)
        except Exception:
            ev.ignore()

    def mouseDragEvent(self, ev):
        try:
            super().mouseDragEvent(ev)
        except Exception:
            ev.ignore()


class DraggableCursor(pg.GraphicsObject):
    """
    Igor-style draggable cursor with vertical line and marker symbol.

    Combines a vertical dashed line with a draggable marker (circle/square/cross)
    at the top, similar to Igor Pro cursors.
    """

    sigPositionChanged = Signal(object)  # Signal emitted when cursor moves

    def __init__(self, pos, symbol='o', color=(255, 0, 0), label=''):
        super().__init__()
        self.pos_x = pos
        self.symbol = symbol
        self.color = color
        self.label_text = label
        self.plot_item = None
        self.marker_size = 10

        # Enable mouse interaction
        self.setAcceptHoverEvents(True)
        self.setFlag(pg.GraphicsObject.ItemIsMovable, False)  # Custom movement
        self.setZValue(1000)  # Draw on top

        # CRITICAL: Tell ViewBox to ignore this item when autoscaling
        # This prevents the cursor from affecting the data range
        self._shape = None
        self._boundingRect = None

    def set_plot_item(self, plot_item):
        """Set the parent plot item for coordinate conversion."""
        self.plot_item = plot_item

    def boundingRect(self):
        """
        Return bounding rectangle in item coordinates.

        NOTE: Returns a large static rectangle to ensure rendering works.
        dataBounds() returning None ensures we don't affect autoscale.
        """
        # Return a large rectangle that covers any reasonable plot range
        # This is safe because dataBounds() returns None, so this won't
        # affect autoscaling
        return QRectF(-1000, -1e10, 2000, 2e10)

    def paint(self, painter, option, widget):
        """Paint the cursor."""
        log.debug("paint() called for cursor at x=%s", self.pos_x)
        if self.plot_item is None:
            log.debug("plot_item is None, skipping paint")
            return

        # Get plot Y range in data coordinates
        view_range = self.plot_item.viewRange()
        y_range = view_range[1]  # (y_min, y_max) in log space if log scale
        x_range = view_range[0]  # (x_min, x_max)

        # For log scale, y_range is already in log space (e.g., 2 to 10 for 10^2 to 10^10)
        # Convert to linear for drawing
        if self.plot_item.ctrl.logYCheck.isChecked():
            y_min = max(10**y_range[0], 1e-300)  # Clamp to avoid underflow
            y_max = min(10**y_range[1], 1e300)   # Clamp to avoid overflow
        else:
            y_min, y_max = y_range

        # Safety checks
        if not (abs(y_min) < 1e100 and abs(y_max) < 1e100):
            return  # Skip drawing if values are too extreme
        if y_max <= y_min:
            return  # Invalid range

        # Draw vertical dashed line spanning the full plot height
        pen = QPen(QColor(*self.color))
        pen.setStyle(Qt.PenStyle.DashLine)
        pen.setWidth(2)
        painter.setPen(pen)

        # Line from bottom to near top (in data coordinates)
        painter.drawLine(QPointF(0, y_min), QPointF(0, y_max * 0.92))

        # Draw marker at top
        marker_y = y_max * 0.96
        pen.setStyle(Qt.PenStyle.SolidLine)
        pen.setWidth(2)
        painter.setPen(pen)

        # Calculate marker size - use log-space for better scaling
        x_span = x_range[1] - x_range[0]
        if x_span <= 0:
            return

        # Marker size as fraction of view range
        if self.plot_item.ctrl.logYCheck.isChecked():
            # In log scale, work in log space for Y
            log_y_span = y_range[1] - y_range[0]
            # Convert to data space carefully
            marker_size_y_fraction = 0.03  # 3% of log range
            marker_size_y = 10**(y_range[1] - marker_size_y_fraction * log_y_span / 2)
            marker_size_y = min(marker_size_y, y_max * 0.05)  # Clamp to 5% of max
        else:
            marker_size_y = (y_max - y_min) * 0.02

        # X marker size
        marker_size_x = x_span * 0.015  # 1.5% of X range

        # Additional safety: clamp marker sizes
        marker_size_x = max(min(marker_size_x, x_span * 0.1), x_span * 0.005)
        if self.plot_item.ctrl.logYCheck.isChecked():
            marker_size_y = max(min(marker_size_y, y_max * 0.1), y_max * 0.001)
        else:
            y_span = y_max - y_min
            marker_size_y = max(min(marker_size_y, y_span * 0.1), y_span * 0.001)

        # Draw symbols
        if self.symbol == 'o':  # Circle
            painter.setBrush(QBrush(Qt.BrushStyle.NoBrush))
            # Use QRectF for ellipse to ensure float precision
            try:
                painter.drawEllipse(QPointF(0, marker_y), float(marker_size_x), float(marker_size_y))
            except (OverflowError, ValueError):
                log.debug("suppressed exception", exc_info=True)  # Skip if still overflows

        elif self.symbol == 's':  # Square
            painter.setBrush(QBrush(Qt.BrushStyle.NoBrush))
            try:
                rect = QRectF(
                    float(-marker_size_x),
                    float(marker_y - marker_size_y),
                    float(marker_size_x * 2),
                    float(marker_size_y * 2)
                )
                painter.drawRect(rect)
            except (OverflowError, ValueError):
                log.debug("suppressed exception", exc_info=True)  # Skip if still overflows

        elif self.symbol == '+':  # Cross
            try:
                painter.drawLine(
                    QPointF(float(-marker_size_x), float(marker_y)),
                    QPointF(float(marker_size_x), float(marker_y))
                )
                painter.drawLine(
                    QPointF(0, float(marker_y - marker_size_y)),
                    QPointF(0, float(marker_y + marker_size_y))
                )
            except (OverflowError, ValueError):
                log.debug("suppressed exception", exc_info=True)  # Skip if still overflows

    def setPos(self, x, y=0):
        """Override setPos to only allow X movement."""
        self.pos_x = x
        super().setPos(x, 0)  # Y is always 0 in item coordinates

    def value(self):
        """Get current X position."""
        return self.pos_x

    def setValue(self, x):
        """Set X position."""
        self.setPos(x)

    def dataBounds(self, ax, frac=1.0, orthoRange=None):
        """
        Override dataBounds to return None, preventing this item from
        affecting the ViewBox's autoscale range.
        """
        return None

    def mouseDragEvent(self, ev):
        """Handle mouse drag - only horizontal movement."""
        if ev.button() == Qt.MouseButton.LeftButton:
            if ev.isStart():
                self.moving = True
                self.cursorOffset = self.pos() - self.mapToParent(ev.buttonDownPos())
                ev.accept()
            elif ev.isFinish():
                self.moving = False
                ev.accept()
            else:
                if self.moving:
                    # Only allow horizontal movement
                    new_pos = self.mapToParent(ev.pos()) + self.cursorOffset
                    self.setPos(new_pos.x(), 0)  # Lock Y to 0
                    self.pos_x = new_pos.x()
                    self.sigPositionChanged.emit(self)
                    ev.accept()


class UnifiedFitGraphWindow(QWidget):
    """
    Graph window for displaying data and unified fit results using pyqtgraph.

    Much faster than matplotlib version with built-in cursor support.
    """

    #: Emitted whenever either Q cursor moves, so the panel's editable
    #: Q min / Q max fields can track a drag live.
    cursor_moved = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("pyIrena - Unified Fit")
        self.setGeometry(100, 100, 900, 700)
        # No geometry persistence here: despite the name this widget is the
        # right-hand pane of the panel's splitter, and setting a pane's
        # geometry fights the layout.  The panel remembers the split instead.

        self._itx_technique = 'UnifiedFit'   # ITX export → root:UnifiedFit:<sample>
        self._itx_sample_label = None        # set to current sample in plot_data

        # Two graphics layouts, one per tab.
        # Tab 1 ("I vs Q") holds the main I/Q plot + residuals + cursors.
        # Tab 2 ("Porod (I·Q⁴)") holds a single full-height Porod-presentation plot.
        self.graphics_layout = pg.GraphicsLayoutWidget()
        self.porod_layout = pg.GraphicsLayoutWidget()

        # Plot widget references (renamed to avoid conflicts with methods)
        self.main_plot = None
        self.residual_plot = None
        self.porod_plot = None

        # Cursor attributes
        self.cursor_left = None
        self.cursor_right = None
        self.cursor_left_line = None  # pg.InfiniteLine object
        self.cursor_right_line = None  # pg.InfiniteLine object
        self._cursor_updating = False  # re-entrancy guard for cursor callbacks
        self.q_data = None
        # Intensity the main-plot Y range is computed from, and the last Y
        # range (log10) this window set itself — see is_own_y_range().
        self._range_I = None
        self._own_main_y = None

        # Result text annotations
        self.result_text_items = []  # Store text items for later removal

        # Current data folder — updated when data is loaded; used for file dialogs
        self.data_folder = str(Path.cwd())

        # Layout — tab widget hosts both plots so users can switch presentations
        # without losing the I-Q view (with cursors) or the Porod view.
        self.tab_widget = QTabWidget()
        self.tab_widget.addTab(self.graphics_layout, "I vs Q")
        self.tab_widget.addTab(self.porod_layout, "Porod (I·Q⁴)")

        layout = QVBoxLayout()
        layout.addWidget(self.tab_widget)

        # Status message area (2-3 lines under graphs)
        self.status_message = QLabel("")
        self.status_message.setWordWrap(True)
        self.status_message.setMaximumHeight(60)
        self.status_message.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        self.status_message.setStyleSheet("""
            QLabel {
                padding: 8px;
                border: 1px solid #ccc;
                border-radius: 4px;
                font-size: 11pt;
            }
        """)
        layout.addWidget(self.status_message)

        self.setLayout(layout)

        # Initialize plots
        self.init_plots()

    def show_success_message(self, message):
        """Show success message with green background."""
        self.status_message.setText(message)
        self.status_message.setStyleSheet("""
            QLabel {
                background-color: #d4edda;
                color: #155724;
                padding: 8px;
                border: 1px solid #c3e6cb;
                border-radius: 4px;
                font-size: 11pt;
            }
        """)

    def show_error_message(self, message):
        """Show error message with red background."""
        self.status_message.setText(message)
        self.status_message.setStyleSheet("""
            QLabel {
                background-color: #f8d7da;
                color: #721c24;
                padding: 8px;
                border: 1px solid #f5c6cb;
                border-radius: 4px;
                font-size: 11pt;
            }
        """)

    def clear_message(self):
        """Clear the status message."""
        self.status_message.setText("")
        self.status_message.setStyleSheet("""
            QLabel {
                padding: 8px;
                border: 1px solid #ccc;
                border-radius: 4px;
                font-size: 11pt;
            }
        """)

    def _detach_cursors(self):
        """Disconnect signals and remove cursor lines via pyqtgraph's cleanup.

        Must be called before ``graphics_layout.clear()``.  Without this,
        Qt's parent-child cleanup destroys the cursor C++ objects directly,
        which bypasses pyqtgraph's GraphicsScene bookkeeping and leaves
        ``lastHoverEvent`` pointing at deleted items — that triggers a
        RuntimeError ("Internal C++ object already deleted") the next time
        the user drags anywhere on the plot.
        """
        for attr in ('cursor_left_line', 'cursor_right_line'):
            line = getattr(self, attr, None)
            if line is None:
                continue
            try:
                line.sigPositionChanged.disconnect()
            except (TypeError, RuntimeError):
                log.debug("suppressed exception", exc_info=True)
            try:
                if self.main_plot is not None:
                    self.main_plot.removeItem(line)
            except (RuntimeError, AttributeError):
                log.debug("suppressed exception", exc_info=True)
            setattr(self, attr, None)

    def init_plots(self, rebuild_porod=True):
        """Initialize the plot widgets.

        Parameters
        ----------
        rebuild_porod : bool
            True  — full teardown + rebuild of the Porod tab (use on first
                    load, after fit, and on state restore).
            False — only clear the Porod plot's data items, leaving the
                    plot widget, axes, and layout intact (use during
                    auto-updates to stop the frame from "breathing").
                    porod_layout.clear() collapses the QGraphicsScene
                    bounding rect, triggers updateGeometry() on the parent,
                    and then addPlot() expands it again — two layout passes
                    that visibly resize the tab frame on every scroll tick.
        """
        self._detach_cursors()
        self.graphics_layout.clear()

        # Set white background for the graphics layout
        self.graphics_layout.setBackground('w')

        # Main plot (data + fit) - 80% of height
        self.main_plot = self.graphics_layout.addPlot(
            row=0, col=0,
            axisItems={
                'top': RadiusAxisItem(orientation='top'),
                'left': _LimitedAxisItem(orientation='left'),
                'bottom': _LimitedAxisItem(orientation='bottom'),
            },
        )
        self.main_plot.setLabel('bottom', 'Q (Å⁻¹)', **{'color': 'k', 'font-size': '11pt'})
        self.main_plot.setLabel('left', 'Intensity (cm⁻¹)', **{'color': 'k', 'font-size': '11pt'})
        self.main_plot.getAxis('top').setLabel('R = π/Q  (Å)', **{'color': '#888', 'font-size': '9pt'})
        self.main_plot.setLogMode(x=True, y=True)
        self.main_plot.showGrid(x=True, y=True, alpha=0.3)
        self.main_plot.setTitle('Unified Fit Model', size='12pt', color='k')
        self.main_plot.addLegend(labelTextColor='k')

        # Set axis colors to black for visibility on white background
        # Disable SI-prefix auto-scaling so axes show plain units (e.g. cm⁻¹, not ×10⁹ cm⁻¹)
        for side in ('left', 'bottom'):
            ax = self.main_plot.getAxis(side)
            ax.setPen('k')
            ax.setTextPen('k')
            ax.enableAutoSIPrefix(False)

        # Show top axis (RadiusAxisItem) with values and right axis as a box border
        self.main_plot.showAxis('top')
        self.main_plot.showAxis('right')
        self.main_plot.getAxis('top').setPen('k')
        self.main_plot.getAxis('top').setTextPen('#888')
        self.main_plot.getAxis('right').setPen('k')
        self.main_plot.getAxis('right').setStyle(showValues=False)

        # Slope guide lines (right-click submenu)
        add_slope_line_menu(self.main_plot)

        # Enable auto-range
        self.main_plot.enableAutoRange()

        # Residuals plot - 20% of height
        self.residual_plot = self.graphics_layout.addPlot(
            row=1, col=0,
            axisItems={
                'left': _LimitedAxisItem(orientation='left'),
                'bottom': _LimitedAxisItem(orientation='bottom'),
            },
        )
        self.residual_plot.setLabel('bottom', 'Q (Å⁻¹)', **{'color': 'k', 'font-size': '11pt'})
        self.residual_plot.setLabel('left', "Residuals r' (rescaled)", **{'color': 'k', 'font-size': '11pt'})
        self.residual_plot.setLogMode(x=True, y=False)
        self.residual_plot.showGrid(x=True, y=True, alpha=0.3)

        # Set axis colors to black, disable SI-prefix auto-scaling
        for side in ('left', 'bottom'):
            ax = self.residual_plot.getAxis(side)
            ax.setPen('k')
            ax.setTextPen('k')
            ax.enableAutoSIPrefix(False)

        # Show top and right axes (without labels) to create a box
        self.residual_plot.showAxis('top')
        self.residual_plot.showAxis('right')
        self.residual_plot.getAxis('top').setPen('k')
        self.residual_plot.getAxis('right').setPen('k')
        self.residual_plot.getAxis('top').setStyle(showValues=False)
        self.residual_plot.getAxis('right').setStyle(showValues=False)

        # Enable auto-range
        self.residual_plot.enableAutoRange()

        # Add zero line for residuals
        self.residual_plot.addLine(y=0, pen=pg.mkPen('k', style=Qt.PenStyle.DashLine))

        # Set height ratios: main plot gets 4 parts (80%), residuals get 1 part (20%)
        self.graphics_layout.ci.layout.setRowStretchFactor(0, 4)
        self.graphics_layout.ci.layout.setRowStretchFactor(1, 1)

        # Shared export menu (clipboard, image, whole window, curve CSV, ITX)
        attach_plot_export(
            self.main_plot, self, 'unified_fit_graph',
            window=self.graphics_layout, folder=self._export_folder,
        )
        attach_plot_export(
            self.residual_plot, self, 'unified_fit_residuals',
            window=self.graphics_layout, folder=self._export_folder,
        )

        # Porod tab: full-height single plot of I·Q⁴ vs Q (no cursors, no residuals).
        if rebuild_porod:
            # Full teardown — only done on initial load, after fit, state restore.
            self.porod_layout.clear()
            self.porod_layout.setBackground('w')
            self.porod_plot = self.porod_layout.addPlot(
                row=0, col=0,
                axisItems={
                    'left': _LimitedAxisItem(orientation='left'),
                    'bottom': _LimitedAxisItem(orientation='bottom'),
                },
            )
            self.porod_plot.setLabel('bottom', 'Q (Å⁻¹)', **{'color': 'k', 'font-size': '11pt'})
            self.porod_plot.setLabel('left', 'I·Q⁴ (cm⁻¹·Å⁻⁴)', **{'color': 'k', 'font-size': '11pt'})
            self.porod_plot.setLogMode(x=True, y=True)
            self.porod_plot.showGrid(x=True, y=True, alpha=0.3)
            self.porod_plot.setTitle('Porod Plot (I·Q⁴ vs Q)', size='12pt', color='k')
            self.porod_plot.addLegend(labelTextColor='k')

            for side in ('left', 'bottom'):
                ax = self.porod_plot.getAxis(side)
                ax.setPen('k')
                ax.setTextPen('k')
                ax.enableAutoSIPrefix(False)

            self.porod_plot.showAxis('top')
            self.porod_plot.showAxis('right')
            self.porod_plot.getAxis('top').setPen('k')
            self.porod_plot.getAxis('right').setPen('k')
            self.porod_plot.getAxis('top').setStyle(showValues=False)
            self.porod_plot.getAxis('right').setStyle(showValues=False)
            self.porod_plot.enableAutoRange()

            # Shared export menu for the Porod plot
            attach_plot_export(
                self.porod_plot, self, 'unified_fit_porod',
                window=self.porod_layout, folder=self._export_folder,
            )
        else:
            # Soft clear: remove only data items from the existing plot.
            # PlotItem.clear() calls removeItem() on each item which also
            # strips entries from the legend — no legend.clear() needed.
            # The plot widget, axes, title, and layout all stay in place,
            # so the QGraphicsScene bounding rect never collapses and no
            # updateGeometry() is propagated to the parent tab.
            if self.porod_plot is not None:
                self.porod_plot.clear()

    def _export_folder(self):
        """Folder the export dialogs open in — next to the loaded data."""
        return getattr(self, 'data_folder', None)

    def save_top_graph_as_jpeg(self):
        """Export the top (main) plot to an image file chosen by the user.

        Kept as a public method because external callers (and the toolbar) use
        it; the dialog now offers PNG/JPEG/SVG via the shared exporter.
        """
        save_plot_image(self.main_plot, self, 'unified_fit_graph',
                        folder=self._export_folder())

    def clear_result_text_annotations(self):
        """Remove all result text annotations from the graph."""
        for text_item in self.result_text_items:
            self.main_plot.removeItem(text_item)
        self.result_text_items = []

    def add_result_text_annotation(self, q_pos, y_pos, text, color='black'):
        """
        Add text annotation to the graph at specified position.

        Args:
            q_pos: Q position for the text (linear coordinates)
            y_pos: Intensity position for the text (linear coordinates)
            text: Text string to display
            color: Color for the text
        """
        import numpy as np

        # Convert to log coordinates since plot is in log mode
        # Ensure values are positive before taking log
        if q_pos <= 0:
            q_pos = 1e-10
        if y_pos <= 0:
            y_pos = 1e-10

        q_log = np.log10(q_pos)
        y_log = np.log10(y_pos)

        log.debug("Converting position - Linear: Q=%s, Y=%s", q_pos, y_pos)
        log.debug("Log coordinates: Q_log=%s, Y_log=%s", q_log, y_log)

        # Create text item with white background box for visibility
        text_item = pg.TextItem(
            text=text,
            color=color,
            anchor=(0, 1),
            fill=pg.mkBrush(255, 255, 255, 200),  # White background with slight transparency
            border=pg.mkPen(color='black', width=1)  # Black border
        )
        # Set position in log coordinates
        text_item.setPos(q_log, y_log)
        self.main_plot.addItem(text_item)
        self.result_text_items.append(text_item)
        log.debug("Added text item at log coordinates Q_log=%s, Y_log=%s", q_log, y_log)

    def plot_data(self, q, intensity, error=None, label='Data'):
        """Plot experimental data on the main I-Q plot and the Porod tab."""
        self.q_data = q
        self._itx_sample_label = label   # route ITX export into this sample's folder

        # Mirror onto the Porod tab (same data, transformed presentation).
        self.plot_data_porod(q, intensity, error, label)

        # Disable auto-range before adding items so pyqtgraph's deferred
        # sigRangeChanged updates don't override the explicit setXRange/setYRange
        # we apply after all data is plotted (same pattern as plot_data_porod).
        self.main_plot.disableAutoRange()

        # Plot data points
        data_item = self.main_plot.plot(
            q, intensity,
            pen=None,
            symbol='o',
            symbolSize=4,
            symbolBrush=(100, 100, 255, 150),
            name=label
        )
        # Error bars are NaN-separated line segments that no exporter can turn
        # back into uncertainties; record the array so CSV/ITX carry a dY
        # column matching what is drawn.
        tag_curve_uncertainty(data_item, error)

        # Add error bars if available - batch all segments for fast rendering
        if error is not None and len(error) > 0:
            n_points = len(q)

            # Global cap: prevent error bar tops from exceeding 3 decades above the 99th
            # percentile of the intensity data. Prevents extreme outlier data points
            # (Bragg peaks, cosmic rays, uncalibrated detectors) from driving caps to
            # astronomically large values visible on extreme zoom-out.
            valid_I = intensity[(intensity > 0) & np.isfinite(intensity)]
            if len(valid_I) >= 5:
                y_global_max = 10.0 ** (float(np.percentile(np.log10(valid_I), 99)) + 3)
            else:
                y_global_max = None

            x_lines = []
            y_lines = []
            cap_width_log = 0.05  # 5% in log space for cap width

            for i in range(n_points):
                if q[i] <= 0 or intensity[i] <= 0 or error[i] <= 0:
                    continue
                # Clip y_top to 3 decades above local I and global 99th-percentile cap
                y_top = min(intensity[i] + error[i], intensity[i] * 1000)
                if y_global_max is not None:
                    y_top = min(y_top, y_global_max)
                y_bottom = max(intensity[i] - error[i], intensity[i] * 0.001)

                # Vertical bar
                x_lines.extend([q[i], q[i], np.nan])
                y_lines.extend([y_bottom, y_top, np.nan])

                # Cap coordinates
                x_left = q[i] / (1 + cap_width_log)
                x_right = q[i] * (1 + cap_width_log)

                # Top cap
                x_lines.extend([x_left, x_right, np.nan])
                y_lines.extend([y_top, y_top, np.nan])

                # Bottom cap
                x_lines.extend([x_left, x_right, np.nan])
                y_lines.extend([y_bottom, y_bottom, np.nan])

            if x_lines:
                error_pen = pg.mkPen((100, 100, 255, 120), width=1)
                self.main_plot.plot(
                    x_lines, y_lines,
                    pen=error_pen,
                    connect='finite'
                )

        # Initialize or validate cursor positions
        if len(q) > 0:
            q_min, q_max = q.min(), q.max()

            # The shared rule (review #32): clamp each saved cursor to the data
            # boundary it overshot, preserving "include all low-Q data"; with
            # nothing saved, the 10 %–90 % log-range default.
            from pyirena.gui.q_range_ui import clamp_q_range
            default = (q_min * (q_max / q_min) ** 0.1, q_min * (q_max / q_min) ** 0.9)
            rng = clamp_q_range(self.cursor_left, self.cursor_right, q, default=default)
            if rng is not None:
                self.cursor_left, self.cursor_right = rng

        if self.cursor_left is not None and self.cursor_right is not None:
            self.add_cursors()

        # Set robust y range based on data percentiles (replaces enableAutoRange which
        # would include extreme error bar values in the range computation).
        # The rule is shared with the other tools (sas_plot.robust_y_bounds).
        self.main_plot.setMouseEnabled(x=True, y=True)
        self._range_I = np.asarray(intensity, dtype=float)
        bounds = robust_y_bounds(self._range_I)
        if bounds is not None:
            lo, hi, y_min, y_max = bounds
            # Hard limits (set before the view, so old ones cannot clamp it):
            # y zoom room from the shared rule + nearest-decade x bounds.
            limits = dict(yMin=y_min, yMax=y_max)
            valid_q = q[(q > 0) & np.isfinite(q)]
            x_lo = x_hi = None
            if len(valid_q) >= 2:
                x_lo = np.log10(float(valid_q.min()))
                x_hi = np.log10(float(valid_q.max()))
                limits['xMin'] = int(np.floor(x_lo)) - 1
                limits['xMax'] = int(np.ceil(x_hi)) + 1
            self.main_plot.getViewBox().setLimits(**limits)
            self.main_plot.setYRange(lo, hi, padding=0)
            self._own_main_y = (lo, hi)
            if x_lo is not None:
                self.main_plot.setXRange(x_lo, x_hi, padding=0.05)
        else:
            self.main_plot.enableAutoRange()

    def plot_fit(self, q, fit, label='Unified Fit'):
        """Plot fit curve on the main plot and the Porod tab.

        On model data (a flat placeholder intensity, see
        :func:`~pyirena.gui.sas_plot.is_flat_intensity`) the Y range and zoom
        limits are recomputed from the model, so the model stays in view;
        measured data keep the range :meth:`plot_data` set from the data.
        """
        self.main_plot.plot(
            q, fit,
            pen=pg.mkPen('r', width=2),
            name=label
        )
        if self._range_I is not None and is_flat_intensity(self._range_I):
            bounds = robust_y_bounds(self._range_I, model=fit)
            if bounds is not None:
                lo, hi, y_min, y_max = bounds
                self.main_plot.getViewBox().setLimits(yMin=y_min, yMax=y_max)
                self.main_plot.setYRange(lo, hi, padding=0)
                self._own_main_y = (lo, hi)
        self.plot_fit_porod(q, fit, label)

    def is_own_y_range(self, y_range) -> bool:
        """True if *y_range* (log10) is the main-plot Y range this window set.

        A redraw restores the user's zoom; a range the window set itself is
        recomputed instead, so a model on model data stays in view.  For
        measured data the recomputed range is the same one, so nothing changes.
        """
        if self._own_main_y is None or y_range is None:
            return False
        return bool(np.allclose(y_range, self._own_main_y, rtol=0.0, atol=1e-6))

    def plot_data_porod(self, q, intensity, error=None, label='Data'):
        """Plot experimental data on the Porod tab as I·Q⁴ vs Q (log-log).

        Mirrors the I-Q tab style (blue scatter + faint error bars) but no
        cursors and no global Y-cap percentile (Porod presentation amplifies
        high-Q noise; we use a percentile-based Y range to clip outliers).
        """
        if self.porod_plot is None:
            return

        q = np.asarray(q, dtype=float)
        intensity = np.asarray(intensity, dtype=float)
        valid = (q > 0) & (intensity > 0) & np.isfinite(q) & np.isfinite(intensity)
        if not np.any(valid):
            return

        q_v = q[valid]
        i_porod = intensity[valid] * q_v ** 4

        # Disable auto-range BEFORE adding items.  init_plots() left auto-range
        # enabled, so without this each subsequent .plot() call triggers a
        # transient sigRangeChanged → repaint at the auto-computed extent
        # (which is huge for I·Q⁴, especially with wild error bars), and the
        # user sees a flash before the explicit setYRange() snaps the view
        # back.  The I-Q tab gets away with this because raw I has a much
        # tighter log-decade range than I·Q⁴, so the flash is imperceptible.
        self.porod_plot.getViewBox().disableAutoRange()

        porod_item = self.porod_plot.plot(
            q_v.tolist(), i_porod.tolist(),
            pen=None,
            symbol='o',
            symbolSize=4,
            symbolBrush=(100, 100, 255, 150),
            name=label,
        )
        # Uncertainties in the Porod presentation are dI·Q⁴, matching i_porod.
        if error is not None and len(error) == len(q):
            tag_curve_uncertainty(
                porod_item, np.asarray(error, dtype=float)[valid] * q_v ** 4
            )

        # Error bars: dI scaled by Q⁴ (Q is exact). Skip if not provided.
        if error is not None and len(error) == len(q):
            err = np.asarray(error, dtype=float)
            x_lines: List[float] = []
            y_lines: List[float] = []
            cap_width_log = 0.05
            for qi, ii, ei in zip(q_v, i_porod, err[valid]):
                if not np.isfinite(ei) or ei <= 0:
                    continue
                ei_porod = ei * qi ** 4
                y_top = ii + ei_porod
                y_bottom = max(ii - ei_porod, ii * 0.001)
                x_lines.extend([qi, qi, np.nan])
                y_lines.extend([y_bottom, y_top, np.nan])
                x_left = qi / (1 + cap_width_log)
                x_right = qi * (1 + cap_width_log)
                x_lines.extend([x_left, x_right, np.nan])
                y_lines.extend([y_top, y_top, np.nan])
                x_lines.extend([x_left, x_right, np.nan])
                y_lines.extend([y_bottom, y_bottom, np.nan])
            if x_lines:
                self.porod_plot.plot(
                    x_lines, y_lines,
                    pen=pg.mkPen((100, 100, 255, 120), width=1),
                    connect='finite',
                )

        # Percentile-based Y range (Porod plots span many decades and have
        # noisy high-Q tails; use the same approach as the I-Q tab).
        if len(i_porod) >= 3:
            log_y = np.log10(i_porod)
            lo = float(np.percentile(log_y, 2)) - 0.5
            hi = float(np.percentile(log_y, 99)) + 0.5
            x_lo = np.log10(float(q_v.min()))
            x_hi = np.log10(float(q_v.max()))
            self.porod_plot.setYRange(lo, hi, padding=0)
            limits = dict(yMin=lo - 3, yMax=hi + 3,
                          xMin=int(np.floor(x_lo)) - 1,
                          xMax=int(np.ceil(x_hi)) + 1)
            self.porod_plot.getViewBox().setLimits(**limits)
            self.porod_plot.setXRange(x_lo, x_hi, padding=0.05)
        else:
            self.porod_plot.enableAutoRange()

    def plot_fit_porod(self, q, fit, label='Unified Fit'):
        """Plot the model curve on the Porod tab as model·Q⁴ vs Q."""
        if self.porod_plot is None:
            return
        q = np.asarray(q, dtype=float)
        fit = np.asarray(fit, dtype=float)
        valid = (q > 0) & (fit > 0) & np.isfinite(q) & np.isfinite(fit)
        if not np.any(valid):
            return
        q_v = q[valid]
        self.porod_plot.plot(
            q_v.tolist(), (fit[valid] * q_v ** 4).tolist(),
            pen=pg.mkPen('r', width=2),
            name=label,
        )

    def plot_residuals(self, q, residuals):
        """Plot fit residuals with symmetric Y-axis around 0."""
        self.residual_plot.clear()
        self.residual_plot.addLine(y=0, pen=pg.mkPen('k', style=Qt.PenStyle.DashLine))
        # Named so the curve can be exported (CSV/ITX skip unlabelled items);
        # the residual plot has no legend, so nothing changes on screen.
        self.residual_plot.plot(
            q, residuals,
            pen=None,
            symbol='o',
            symbolSize=3,
            symbolBrush=(100, 100, 255, 150),
            name='Residuals',
        )

        # Set symmetric Y-axis range around 0
        if len(residuals) > 0:
            max_abs = np.max(np.abs(residuals))
            if max_abs > 0:
                self.residual_plot.setYRange(-max_abs * 1.1, max_abs * 1.1)

    def add_cursors(self):
        """
        Add draggable cursor lines.

        Using pyqtgraph's InfiniteLine for reliability.
        """
        # Remove old cursors if they exist
        if self.cursor_left_line is not None:
            try:
                self.main_plot.removeItem(self.cursor_left_line)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
        if self.cursor_right_line is not None:
            try:
                self.main_plot.removeItem(self.cursor_right_line)
            except Exception:
                log.debug("suppressed exception", exc_info=True)

        # IMPORTANT: Since X-axis is in log mode, InfiniteLine expects positions in log space!
        # Convert linear positions to log10
        import numpy as np
        cursor_left_log = np.log10(self.cursor_left) if self.cursor_left > 0 else -10
        cursor_right_log = np.log10(self.cursor_right) if self.cursor_right > 0 else -10

        # Left cursor: RED, dashed  (_SafeInfiniteLine prevents PySide6 segfaults)
        self.cursor_left_line = _SafeInfiniteLine(
            pos=cursor_left_log,  # Position in log space
            angle=90,  # Vertical
            movable=True,
            pen=pg.mkPen(color=(255, 0, 0), width=2, style=Qt.PenStyle.DashLine),
            label='A',
            labelOpts={'position': 0.95, 'color': (200, 0, 0), 'fill': (200, 0, 0, 50)}
        )
        self.cursor_left_line.setZValue(100)  # Draw on top

        # Right cursor: BLUE, dashed  (_SafeInfiniteLine prevents PySide6 segfaults)
        self.cursor_right_line = _SafeInfiniteLine(
            pos=cursor_right_log,  # Position in log space
            angle=90,  # Vertical
            movable=True,
            pen=pg.mkPen(color=(0, 0, 255), width=2, style=Qt.PenStyle.DashLine),
            label='B',
            labelOpts={'position': 0.95, 'color': (0, 0, 200), 'fill': (0, 0, 200, 50)}
        )
        self.cursor_right_line.setZValue(100)  # Draw on top

        # Connect signals for cursor movement
        self.cursor_left_line.sigPositionChanged.connect(self.on_left_cursor_moved)
        self.cursor_right_line.sigPositionChanged.connect(self.on_right_cursor_moved)

        # Add to plot with ignoreBounds to prevent affecting autoscale
        self.main_plot.addItem(self.cursor_left_line, ignoreBounds=True)
        self.main_plot.addItem(self.cursor_right_line, ignoreBounds=True)

    def on_left_cursor_moved(self, line):
        """Handle left cursor movement."""
        if self._cursor_updating:
            return
        try:
            new_pos_log = line.value()
            new_pos_linear = 10**new_pos_log
            if new_pos_linear < self.cursor_right:
                self.cursor_left = new_pos_linear
                self.cursor_moved.emit()
            else:
                # Defer snap-back so it never happens mid-drag inside pyqtgraph
                QTimer.singleShot(0, self._snap_left_cursor)
        except Exception:
            log.debug("suppressed exception", exc_info=True)

    def _snap_left_cursor(self):
        """Deferred: snap left cursor back to last valid position."""
        if self.cursor_left_line is None or self.cursor_left is None:
            return
        self._cursor_updating = True
        try:
            self.cursor_left_line.setValue(np.log10(self.cursor_left))
        except Exception:
            log.debug("suppressed exception", exc_info=True)
        finally:
            self._cursor_updating = False

    def on_right_cursor_moved(self, line):
        """Handle right cursor movement."""
        if self._cursor_updating:
            return
        try:
            new_pos_log = line.value()
            new_pos_linear = 10**new_pos_log
            if new_pos_linear > self.cursor_left:
                self.cursor_right = new_pos_linear
                self.cursor_moved.emit()
            else:
                # Defer snap-back so it never happens mid-drag inside pyqtgraph
                QTimer.singleShot(0, self._snap_right_cursor)
        except Exception:
            log.debug("suppressed exception", exc_info=True)

    def _snap_right_cursor(self):
        """Deferred: snap right cursor back to last valid position."""
        if self.cursor_right_line is None or self.cursor_right is None:
            return
        self._cursor_updating = True
        try:
            self.cursor_right_line.setValue(np.log10(self.cursor_right))
        except Exception:
            log.debug("suppressed exception", exc_info=True)
        finally:
            self._cursor_updating = False

    def get_cursor_range(self):
        """Get the current cursor Q range."""
        if self.cursor_left is not None and self.cursor_right is not None:
            return (self.cursor_left, self.cursor_right)
        return None

    def set_cursor_range(self, q_min: float, q_max: float):
        """Move both Q cursors to *q_min* / *q_max* (linear Å⁻¹).

        Counterpart of :meth:`get_cursor_range`, added so the panel's editable
        Q min / Q max fields can drive the cursors the same way Simple Fits,
        Size Distribution and Modeling do.  Positions are stored linearly and
        drawn in log10 space, matching :meth:`add_cursors`.

        The ``_cursor_updating`` guard is held across the two ``setValue``
        calls: without it the first line's ``sigPositionChanged`` fires while
        the second is still at its old position, and the "cursors crossed"
        snap-back in :meth:`on_left_cursor_moved` would undo the move.
        """
        q_min, q_max = float(q_min), float(q_max)
        if q_min > q_max:
            q_min, q_max = q_max, q_min
        if q_min <= 0 or q_max <= 0 or q_min == q_max:
            return
        self.cursor_left, self.cursor_right = q_min, q_max
        if self.cursor_left_line is None or self.cursor_right_line is None:
            # No data plotted yet — add_cursors() will pick up the values.
            return
        self._cursor_updating = True
        try:
            self.cursor_left_line.setValue(np.log10(q_min))
            self.cursor_right_line.setValue(np.log10(q_max))
        except Exception:
            log.debug("suppressed exception", exc_info=True)
        finally:
            self._cursor_updating = False
        self.cursor_moved.emit()


class LevelParametersWidget(QWidget):
    """
    Widget for a single level's parameters in the Unified Fit model.
    """

    parameter_changed = Signal()  # Signal emitted when any parameter changes

    def __init__(self, level_number: int, parent=None):
        super().__init__(parent)
        self.level_number = level_number
        self._limits_visible = True  # tracks current state of "No limits?" (True = limits shown)
        self.init_ui()

    def init_ui(self):
        """Initialize the user interface for this level."""
        layout = QVBoxLayout()
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(10)

        # Define colors for each level (Red, Green, Blue, Orange, Purple)
        level_colors = {
            1: '#d32f2f',  # Red
            2: '#388e3c',  # Green
            3: '#1976d2',  # Blue
            4: '#f57c00',  # Orange
            5: '#7b1fa2'   # Purple
        }
        header_color = level_colors.get(self.level_number, '#e74c3c')

        # Level header
        header = QLabel(f"Level {self.level_number}")
        header.setStyleSheet(f"""
            QLabel {{
                background-color: {header_color};
                color: white;
                font-weight: bold;
                font-size: 12px;
                padding: 5px;
            }}
        """)
        layout.addWidget(header)

        # Feasibility status header — shows "Level feasible" or "Level not feasible"
        self.feasibility_label = QLabel("Level feasible")
        self.feasibility_label.setStyleSheet("""
            QLabel {
                background-color: #888888;
                color: white;
                font-weight: bold;
                font-size: 11px;
                padding: 3px;
            }
        """)
        layout.addWidget(self.feasibility_label)

        # Parameters grid
        grid = QGridLayout()
        grid.setSpacing(8)

        # Set minimum column widths to prevent layout shift when hiding limit fields
        grid.setColumnMinimumWidth(3, 85)  # Low limit column
        grid.setColumnMinimumWidth(4, 85)  # High limit column

        # Column headers
        grid.addWidget(QLabel(""), 0, 0)
        grid.addWidget(QLabel("Fit?"), 0, 2, Qt.AlignmentFlag.AlignCenter)
        self.low_limit_header = QLabel("Low limit:")
        self.low_limit_header.setAlignment(Qt.AlignmentFlag.AlignRight)
        grid.addWidget(self.low_limit_header, 0, 3)
        self.high_limit_header = QLabel("High Limit:")
        self.high_limit_header.setAlignment(Qt.AlignmentFlag.AlignRight)
        grid.addWidget(self.high_limit_header, 0, 4)

        # G parameter
        row = 1
        grid.addWidget(QLabel("G"), row, 0)
        self.g_value = ScrubbableLineEdit("100")
        self.g_value.setValidator(QDoubleValidator())
        self.g_value.setMinimumWidth(108)
        self.g_value.setMaximumWidth(108)
        self.g_value.setMinimumHeight(24)
        self.g_value.editingFinished.connect(self._on_g_changed)
        grid.addWidget(self.g_value, row, 1)
        self.g_fit = QCheckBox()
        grid.addWidget(self.g_fit, row, 2, Qt.AlignmentFlag.AlignCenter)
        self.g_low = QLineEdit("20")
        self.g_low.setMaximumWidth(76)
        self.g_low.setMinimumHeight(24)
        self.g_low.setValidator(QDoubleValidator())
        grid.addWidget(self.g_low, row, 3)
        self.g_high = QLineEdit("500")
        self.g_high.setMaximumWidth(76)
        self.g_high.setMinimumHeight(24)
        self.g_high.setValidator(QDoubleValidator())
        grid.addWidget(self.g_high, row, 4)

        # Rg parameter
        row = 2
        grid.addWidget(QLabel("Rg"), row, 0)
        self.rg_value = ScrubbableLineEdit("100")
        self.rg_value.setValidator(QDoubleValidator())
        self.rg_value.setMinimumWidth(108)
        self.rg_value.setMaximumWidth(108)
        self.rg_value.setMinimumHeight(24)
        self.rg_value.editingFinished.connect(self._on_rg_changed)
        grid.addWidget(self.rg_value, row, 1)
        self.rg_fit = QCheckBox()
        grid.addWidget(self.rg_fit, row, 2, Qt.AlignmentFlag.AlignCenter)
        self.rg_low = QLineEdit("20")
        self.rg_low.setMaximumWidth(76)
        self.rg_low.setMinimumHeight(24)
        self.rg_low.setValidator(QDoubleValidator())
        grid.addWidget(self.rg_low, row, 3)
        self.rg_high = QLineEdit("500")
        self.rg_high.setMaximumWidth(76)
        self.rg_high.setMinimumHeight(24)
        self.rg_high.setValidator(QDoubleValidator())
        grid.addWidget(self.rg_high, row, 4)

        layout.addLayout(grid)

        # Fit Rg/G button - 35% width, right aligned with high limit
        fit_rg_g_layout = QHBoxLayout()
        fit_rg_g_layout.addStretch()
        self.fit_rg_g_button = QPushButton("Fit Rg/G btwn cursors")
        self.fit_rg_g_button.setMinimumHeight(24)
        # Calculate width to align with high limit field (roughly 35% of total width)
        button_width = 140  # Approximate width for 35%
        self.fit_rg_g_button.setMaximumWidth(button_width)
        set_button_role(self.fit_rg_g_button, 'helper', 'small')
        self.fit_rg_g_button.setToolTip(
            "Fit Rg and G for this level using data between the two cursors.\n"
            "Results are applied as starting values for the full Unified Fit."
        )
        fit_rg_g_layout.addWidget(self.fit_rg_g_button)
        layout.addLayout(fit_rg_g_layout)

        # Estimate B checkbox
        estimate_b_layout = QHBoxLayout()
        self.estimate_b_check = QCheckBox("Estimate B from G/Rg/P?")
        self.estimate_b_check.stateChanged.connect(self._on_estimate_b_changed)
        estimate_b_layout.addWidget(self.estimate_b_check)
        estimate_b_layout.addStretch()
        layout.addLayout(estimate_b_layout)

        # B and P parameters
        grid2 = QGridLayout()
        grid2.setSpacing(8)

        # Set minimum column widths to prevent layout shift when hiding limit fields
        grid2.setColumnMinimumWidth(3, 85)  # Low limit column
        grid2.setColumnMinimumWidth(4, 85)  # High limit column

        # B parameter
        row = 0
        grid2.addWidget(QLabel("B"), row, 0)
        self.b_value = ScrubbableLineEdit("0.01")
        self.b_value.setValidator(QDoubleValidator())
        self.b_value.setMinimumWidth(108)
        self.b_value.setMaximumWidth(108)
        self.b_value.setMinimumHeight(24)
        self.b_value.editingFinished.connect(self._on_b_changed)
        grid2.addWidget(self.b_value, row, 1)
        self.b_fit = QCheckBox()
        grid2.addWidget(self.b_fit, row, 2, Qt.AlignmentFlag.AlignCenter)
        self.b_low = QLineEdit("0.002")
        self.b_low.setMaximumWidth(76)
        self.b_low.setMinimumHeight(24)
        self.b_low.setValidator(QDoubleValidator())
        grid2.addWidget(self.b_low, row, 3)
        self.b_high = QLineEdit("0.05")
        self.b_high.setMaximumWidth(76)
        self.b_high.setMinimumHeight(24)
        self.b_high.setValidator(QDoubleValidator())
        grid2.addWidget(self.b_high, row, 4)

        # P parameter
        row = 1
        grid2.addWidget(QLabel("P"), row, 0)
        self.p_value = ScrubbableLineEdit("4", use_fixed_step=True, fixed_reference=4.0)
        self.p_value.setValidator(QDoubleValidator())
        self.p_value.setMinimumWidth(108)
        self.p_value.setMaximumWidth(108)
        self.p_value.setMinimumHeight(24)
        self.p_value.editingFinished.connect(self._on_p_changed)
        grid2.addWidget(self.p_value, row, 1)
        self.p_fit = QCheckBox()
        grid2.addWidget(self.p_fit, row, 2, Qt.AlignmentFlag.AlignCenter)
        self.p_low = QLineEdit("2")
        self.p_low.setMaximumWidth(76)
        self.p_low.setMinimumHeight(24)
        self.p_low.setValidator(QDoubleValidator())
        grid2.addWidget(self.p_low, row, 3)
        self.p_high = QLineEdit("5")
        self.p_high.setMaximumWidth(76)
        self.p_high.setMinimumHeight(24)
        self.p_high.setValidator(QDoubleValidator())
        grid2.addWidget(self.p_high, row, 4)

        layout.addLayout(grid2)

        # Warning label
        self.warning_label = QLabel("Level may not be physically feasible")
        self.warning_label.setStyleSheet("""
            QLabel {
                color: #e74c3c;
                font-style: italic;
                font-size: 10px;
            }
        """)
        self.warning_label.setVisible(False)
        layout.addWidget(self.warning_label)

        # Fit P/B button - 35% width, right aligned with high limit
        fit_p_b_layout = QHBoxLayout()
        fit_p_b_layout.addStretch()
        self.fit_p_b_button = QPushButton("Fit P/B btwn cursors")
        self.fit_p_b_button.setMinimumHeight(24)
        self.fit_p_b_button.setMaximumWidth(button_width)
        set_button_role(self.fit_p_b_button, 'helper', 'small')
        self.fit_p_b_button.setToolTip(
            "Fit power-law exponent P and prefactor B using data between the two cursors.\n"
            "Results are applied as starting values for the full Unified Fit."
        )
        fit_p_b_layout.addWidget(self.fit_p_b_button)
        layout.addLayout(fit_p_b_layout)

        # Link RgCutoff checkbox (only for levels 2-5)
        if self.level_number > 1:
            self.link_rgco_check = QCheckBox("Link RgCutoff")
            self.link_rgco_check.setToolTip(f"Link RgCutoff to Rg of Level {self.level_number - 1}")
            self.link_rgco_check.stateChanged.connect(lambda: self.parameter_changed.emit())
            layout.addWidget(self.link_rgco_check)
        else:
            self.link_rgco_check = None

        # RgCutoff and Correlations checkbox on same row
        # RgCutoff is hidden for level 1 (always 0); shown for levels 2-5
        self.rg_cutoff = ScrubbableLineEdit("0")
        self.rg_cutoff.setValidator(QDoubleValidator())
        self.rg_cutoff.setMaximumWidth(90)
        rg_cutoff_corr_layout = QHBoxLayout()
        if self.level_number > 1:
            rg_cutoff_corr_layout.addWidget(QLabel("RgCutoff"))
            rg_cutoff_corr_layout.addWidget(self.rg_cutoff)
            rg_cutoff_corr_layout.addSpacing(20)
        self.correlated_check = QCheckBox("Correlations?")
        self.correlated_check.stateChanged.connect(self._on_correlations_changed)
        rg_cutoff_corr_layout.addWidget(self.correlated_check)
        rg_cutoff_corr_layout.addStretch()
        layout.addLayout(rg_cutoff_corr_layout)

        # ETA and PACK parameters (visible only when Correlations is checked)
        self.corr_params_widget = QWidget()
        corr_params_layout = QVBoxLayout()
        corr_params_layout.setContentsMargins(0, 0, 0, 0)
        corr_params_layout.setSpacing(8)

        # Grid for ETA and PACK
        corr_grid = QGridLayout()
        corr_grid.setSpacing(8)

        # Set minimum column widths to prevent layout shift when hiding limit fields
        corr_grid.setColumnMinimumWidth(3, 85)  # Low limit column
        corr_grid.setColumnMinimumWidth(4, 85)  # High limit column

        # ETA parameter
        row = 0
        corr_grid.addWidget(QLabel("ETA"), row, 0)
        self.eta_value = ScrubbableLineEdit("0")
        self.eta_value.setValidator(QDoubleValidator())
        self.eta_value.setMinimumWidth(85)
        self.eta_value.setMaximumWidth(85)
        self.eta_value.setMinimumHeight(24)
        self.eta_value.editingFinished.connect(self._on_eta_changed)
        corr_grid.addWidget(self.eta_value, row, 1)
        self.eta_fit = QCheckBox()
        corr_grid.addWidget(self.eta_fit, row, 2, Qt.AlignmentFlag.AlignCenter)
        self.eta_low = QLineEdit("0")
        self.eta_low.setMaximumWidth(76)
        self.eta_low.setMinimumHeight(24)
        self.eta_low.setValidator(QDoubleValidator())
        corr_grid.addWidget(self.eta_low, row, 3)
        self.eta_high = QLineEdit("1")
        self.eta_high.setMaximumWidth(76)
        self.eta_high.setMinimumHeight(24)
        self.eta_high.setValidator(QDoubleValidator())
        corr_grid.addWidget(self.eta_high, row, 4)

        # PACK parameter
        row = 1
        corr_grid.addWidget(QLabel("PACK"), row, 0)
        self.pack_value = ScrubbableLineEdit("0")
        self.pack_value.setValidator(QDoubleValidator())
        self.pack_value.setMinimumWidth(85)
        self.pack_value.setMaximumWidth(85)
        self.pack_value.setMinimumHeight(24)
        self.pack_value.editingFinished.connect(self._on_pack_changed)
        corr_grid.addWidget(self.pack_value, row, 1)
        self.pack_fit = QCheckBox()
        corr_grid.addWidget(self.pack_fit, row, 2, Qt.AlignmentFlag.AlignCenter)
        self.pack_low = QLineEdit("0")
        self.pack_low.setMaximumWidth(76)
        self.pack_low.setMinimumHeight(24)
        self.pack_low.setValidator(QDoubleValidator())
        corr_grid.addWidget(self.pack_low, row, 3)
        self.pack_high = QLineEdit("1")
        self.pack_high.setMaximumWidth(76)
        self.pack_high.setMinimumHeight(24)
        self.pack_high.setValidator(QDoubleValidator())
        corr_grid.addWidget(self.pack_high, row, 4)

        corr_params_layout.addLayout(corr_grid)
        self.corr_params_widget.setLayout(corr_params_layout)
        self.corr_params_widget.setVisible(False)  # Hidden by default
        layout.addWidget(self.corr_params_widget)

        # Copy/Swap button — kept narrow (same cap as Graph Unified) since it's secondary
        self.copy_move_button = QPushButton("Copy/Swap level")
        self.copy_move_button.setMinimumHeight(24)
        self.copy_move_button.setMaximumWidth(120)
        self.copy_move_button.setToolTip(
            "Copy or swap parameters between this level and another level.\n"
            "Useful for reorganizing levels or duplicating a good starting guess."
        )
        layout.addWidget(self.copy_move_button)

        # Calculated values display - Sv and Invariant
        calc_values_layout = QVBoxLayout()
        calc_values_layout.setSpacing(4)

        # Sv (Surface to Volume ratio)
        sv_layout = QHBoxLayout()
        sv_layout.addWidget(QLabel("Sv [m2/cm3]:"))
        self.sv_value = QLineEdit("0")
        self.sv_value.setReadOnly(True)
        self.sv_value.setMaximumWidth(100)
        sv_layout.addWidget(self.sv_value)
        sv_layout.addStretch()
        calc_values_layout.addLayout(sv_layout)

        # Invariant
        invariant_layout = QHBoxLayout()
        invariant_layout.addWidget(QLabel("Invariant [cm^-4]:"))
        self.invariant_value = QLineEdit("0")
        self.invariant_value.setReadOnly(True)
        self.invariant_value.setMaximumWidth(100)
        invariant_layout.addWidget(self.invariant_value)
        invariant_layout.addStretch()
        calc_values_layout.addLayout(invariant_layout)

        layout.addLayout(calc_values_layout)

        layout.addStretch()
        self.setLayout(layout)

        # Store all limit fields for easy show/hide
        self.limit_fields = [
            self.g_low, self.g_high,
            self.rg_low, self.rg_high,
            self.b_low, self.b_high,
            self.p_low, self.p_high,
            self.eta_low, self.eta_high,
            self.pack_low, self.pack_high
        ]
        self.limit_headers = [self.low_limit_header, self.high_limit_header]

        # Initialize limits based on default values
        self.fix_limits()

    def _format_value(self, value: float) -> str:
        """Format a value to 3 significant digits."""
        from pyirena.gui.fmt_utils import eng_fmt_edit
        return eng_fmt_edit(value, sig=3)

    def toggle_limits_visibility(self, show: bool):
        """Show or hide all limit fields and headers."""
        self._limits_visible = show
        for field in self.limit_fields:
            # Don't show B limits if estimate_B is checked
            if field in [self.b_low, self.b_high] and self.estimate_b_check.isChecked():
                field.setVisible(False)
            else:
                field.setVisible(show)
        for header in self.limit_headers:
            header.setVisible(show)

    def _on_g_changed(self):
        """Update G limits when G value changes."""
        try:
            value = float(self.g_value.text() or 0)
            # If G is essentially 0, set Rg to 1e10 and uncheck fit boxes
            if value < 1e-10:
                self.rg_value.setText(self._format_value(1e10))
                self.g_fit.setChecked(False)
                self.rg_fit.setChecked(False)
                self.g_value.setText("0")
            elif value > 0:
                self.g_low.setText(self._format_value(value * 0.2))
                self.g_high.setText(self._format_value(value * 5))
                self.g_value.setText(self._format_value(value))

            # Recalculate B if estimate_B is checked
            if self.estimate_b_check.isChecked():
                self._calculate_and_set_b()
        except ValueError:
            log.debug("suppressed exception", exc_info=True)
        self.parameter_changed.emit()

    def _on_rg_changed(self):
        """Update Rg limits when Rg value changes."""
        try:
            value = float(self.rg_value.text() or 0)
            if value > 0:
                low_val = max(0.1, value * 0.2)
                high_val = value * 5
                self.rg_low.setText(self._format_value(low_val))
                self.rg_high.setText(self._format_value(high_val))
                self.rg_value.setText(self._format_value(value))

            # Recalculate B if estimate_B is checked
            if self.estimate_b_check.isChecked():
                self._calculate_and_set_b()
        except ValueError:
            log.debug("suppressed exception", exc_info=True)
        self.parameter_changed.emit()

    def _on_b_changed(self):
        """Update B limits when B value changes."""
        try:
            value = float(self.b_value.text() or 0)
            if value > 0:
                self.b_low.setText(self._format_value(value * 0.2))
                self.b_high.setText(self._format_value(value * 5))
                self.b_value.setText(self._format_value(value))
        except ValueError:
            log.debug("suppressed exception", exc_info=True)
        # Update Sv and Invariant when B changes
        self._update_calculated_values()
        self.parameter_changed.emit()

    def _on_p_changed(self):
        """Update P limits when P value changes."""
        try:
            value = float(self.p_value.text() or 0)
            if value > 0:
                # P has special limits: 0.5-1.5x but clamped to [1, 5]
                low_val = max(1.0, value * 0.5)
                high_val = min(5.0, value * 1.5)
                self.p_low.setText(self._format_value(low_val))
                self.p_high.setText(self._format_value(high_val))
                self.p_value.setText(self._format_value(value))

            # Recalculate B if estimate_B is checked
            if self.estimate_b_check.isChecked():
                self._calculate_and_set_b()
        except ValueError:
            log.debug("suppressed exception", exc_info=True)
        # Update Sv and Invariant when P changes
        self._update_calculated_values()
        self.parameter_changed.emit()

    def _on_eta_changed(self):
        """Update ETA limits when ETA value changes."""
        try:
            value = float(self.eta_value.text() or 0)
            if value > 0:
                # Same logic as Rg: clamp to absolute limits [0.1, 1e4]
                low_val = max(0.1, value * 0.2)
                high_val = min(1e4, value * 5)
                self.eta_low.setText(self._format_value(low_val))
                self.eta_high.setText(self._format_value(high_val))
                self.eta_value.setText(self._format_value(value))
        except ValueError:
            log.debug("suppressed exception", exc_info=True)
        self.parameter_changed.emit()

    def _on_pack_changed(self):
        """Update PACK limits when PACK value changes."""
        try:
            value = float(self.pack_value.text() or 0)
            if value > 0:
                # Same fractional logic as ETA/Rg but absolute limits [0, 12]
                low_val = max(0.0, value * 0.2)
                high_val = min(12.0, value * 5)
                self.pack_low.setText(self._format_value(low_val))
                self.pack_high.setText(self._format_value(high_val))
                self.pack_value.setText(self._format_value(value))
        except ValueError:
            log.debug("suppressed exception", exc_info=True)
        self.parameter_changed.emit()

    def _on_correlations_changed(self, state):
        """Show/hide correlation parameters when checkbox changes."""
        self.corr_params_widget.setVisible(self.correlated_check.isChecked())
        self.parameter_changed.emit()

    def _on_estimate_b_changed(self, state):
        """Handle Estimate B checkbox change."""
        estimate_b = self.estimate_b_check.isChecked()

        if estimate_b:
            # Calculate B from G, Rg, and P
            self._calculate_and_set_b()

            # Uncheck and disable B fit checkbox
            self.b_fit.setChecked(False)
            self.b_fit.setEnabled(False)

            # Hide B limit fields
            self.b_low.setVisible(False)
            self.b_high.setVisible(False)
        else:
            # Re-enable B fit checkbox
            self.b_fit.setEnabled(True)

            # Show B limit fields only if limits are currently visible ("No limits?" unchecked)
            self.b_low.setVisible(self._limits_visible)
            self.b_high.setVisible(self._limits_visible)

        self.parameter_changed.emit()

    def _calculate_and_set_b(self):
        """Calculate B from formula: B = G * exp(-P/2) * (3*P/2)^(P/2) * (1/Rg^P)"""
        try:
            import numpy as np

            G = float(self.g_value.text() or 0)
            Rg = float(self.rg_value.text() or 0)
            P = float(self.p_value.text() or 0)

            if G > 0 and Rg > 0 and P > 0:
                # B = G * exp(-P/2) * (3*P/2)^(P/2) * (1/Rg^P)
                B = G * np.exp(-P/2.0) * ((3.0 * P / 2.0) ** (P / 2.0)) * (1.0 / Rg ** P)

                # Set B value
                self.b_value.setText(self._format_value(B))

                # Update B limits based on new value
                self.b_low.setText(self._format_value(B / 5.0))
                self.b_high.setText(self._format_value(B * 5.0))
        except (ValueError, ZeroDivisionError):
            log.debug("suppressed exception", exc_info=True)

    def _update_calculated_values(self):
        """Trigger calculation update - needs to be called from parent with Q vector."""
        # This will be called by the parent UnifiedFitPanel when it has Q data
        # For now, just emit signal to notify parent
        pass

    def update_porod_surface_and_invariant(self, q_vector):
        """
        Calculate and update Porod surface (Sv) and Invariant for this level.

        Delegates to pyirena.core.unified.compute_invariant_sv(), the single
        (Igor-faithful, IR1A_UpdatePorodSfcandInvariant-equivalent)
        implementation shared with the batch API.

        Args:
            q_vector: Q vector from the experimental data (unused; kept for
                API compatibility — the integration grid is derived from Rg)
        """
        try:
            from pyirena.core.unified import compute_invariant_sv

            # Get parameters
            P = float(self.p_value.text() or 0)
            B = float(self.b_value.text() or 0)
            Rg = float(self.rg_value.text() or 0)
            G = float(self.g_value.text() or 0)
            RgCO = float(self.rg_cutoff.text() or 0)
            ETA = float(self.eta_value.text() or 0)
            PACK = float(self.pack_value.text() or 0)
            correlated = self.correlated_check.isChecked()

            invariant_cm4, sv = compute_invariant_sv(
                G, Rg, B, P, RgCO, ETA, PACK, correlated
            )

            self.invariant_value.setText(
                self._format_value(invariant_cm4) if invariant_cm4 is not None else "N/A"
            )
            self.sv_value.setText(
                self._format_value(sv) if sv is not None else "N/A"
            )

        except Exception as e:
            log.warning("Error calculating Sv and Invariant: %s", e)
            log.exception("Error traceback")
            self.sv_value.setText("Error")
            self.invariant_value.setText("Error")

    def fix_limits(self):
        """
        Fix all fitting limits based on current parameter values.
        Called when limits get out of sync with values (e.g., after fitting).
        """
        # Fix G limits
        try:
            g_val = float(self.g_value.text() or 0)
            if g_val < 1e-10:
                # G is essentially 0 - set Rg to 1e10 and uncheck fit boxes
                self.rg_value.setText(self._format_value(1e10))
                self.g_fit.setChecked(False)
                self.rg_fit.setChecked(False)
                self.g_value.setText("0")
            elif g_val > 0:
                lo, hi = panel_auto_limits('G', g_val)
                self.g_low.setText(self._format_value(lo))
                self.g_high.setText(self._format_value(hi))
        except ValueError:
            log.debug("suppressed exception", exc_info=True)

        # Remaining limits all follow the shared panel_auto_limits policy
        # (core/unified.py) — the same policy fit_with_limit_walking uses to
        # walk pinned parameters, so the two can never drift apart.
        for name, val_w, lo_w, hi_w in (
            ('Rg',   self.rg_value,   self.rg_low,   self.rg_high),
            ('B',    self.b_value,    self.b_low,    self.b_high),
            ('P',    self.p_value,    self.p_low,    self.p_high),
            ('ETA',  self.eta_value,  self.eta_low,  self.eta_high),
            ('PACK', self.pack_value, self.pack_low, self.pack_high),
        ):
            try:
                val = float(val_w.text() or 0)
                if val > 0:
                    lo, hi = panel_auto_limits(name, val)
                    lo_w.setText(self._format_value(lo))
                    hi_w.setText(self._format_value(hi))
            except ValueError:
                log.debug("suppressed exception", exc_info=True)

    def get_parameters(self) -> Dict:
        """Get all parameters for this level."""
        return {
            'G': float(self.g_value.text() or 0),
            'Rg': float(self.rg_value.text() or 0),
            'B': float(self.b_value.text() or 0),
            'P': float(self.p_value.text() or 0),
            'RgCutoff': 0.0 if self.level_number == 1 else float(self.rg_cutoff.text() or 0),
            'ETA': float(self.eta_value.text() or 0),
            'PACK': float(self.pack_value.text() or 0),
            'fit_G': self.g_fit.isChecked(),
            'fit_Rg': self.rg_fit.isChecked(),
            'fit_B': self.b_fit.isChecked(),
            'fit_P': self.p_fit.isChecked(),
            'fit_ETA': self.eta_fit.isChecked(),
            'fit_PACK': self.pack_fit.isChecked(),
            'estimate_B': self.estimate_b_check.isChecked(),
            'correlated': self.correlated_check.isChecked(),
            'link_rgco': self.link_rgco_check.isChecked() if self.link_rgco_check else False,
            'G_low': float(self.g_low.text() or 0),
            'G_high': float(self.g_high.text() or 0),
            'Rg_low': float(self.rg_low.text() or 0),
            'Rg_high': float(self.rg_high.text() or 0),
            'B_low': float(self.b_low.text() or 0),
            'B_high': float(self.b_high.text() or 0),
            'P_low': float(self.p_low.text() or 0),
            'P_high': float(self.p_high.text() or 0),
            'ETA_low': float(self.eta_low.text() or 0),
            'ETA_high': float(self.eta_high.text() or 0),
            'PACK_low': float(self.pack_low.text() or 0),
            'PACK_high': float(self.pack_high.text() or 0),
        }

    def set_parameters(self, params: Dict):
        """Set parameters for this level."""
        if 'G' in params:
            self.g_value.setText(self._format_value(params['G']))
        if 'Rg' in params:
            self.rg_value.setText(self._format_value(params['Rg']))
        if 'B' in params:
            self.b_value.setText(self._format_value(params['B']))
        if 'P' in params:
            self.p_value.setText(self._format_value(params['P']))
        if 'RgCutoff' in params:
            self.rg_cutoff.setText(self._format_value(params['RgCutoff']))
        if 'G_low' in params:
            self.g_low.setText(self._format_value(params['G_low']))
        if 'G_high' in params:
            self.g_high.setText(self._format_value(params['G_high']))
        if 'Rg_low' in params:
            self.rg_low.setText(self._format_value(params['Rg_low']))
        if 'Rg_high' in params:
            self.rg_high.setText(self._format_value(params['Rg_high']))
        if 'B_low' in params:
            self.b_low.setText(self._format_value(params['B_low']))
        if 'B_high' in params:
            self.b_high.setText(self._format_value(params['B_high']))
        if 'P_low' in params:
            self.p_low.setText(self._format_value(params['P_low']))
        if 'P_high' in params:
            self.p_high.setText(self._format_value(params['P_high']))
        if 'ETA' in params:
            self.eta_value.setText(self._format_value(params['ETA']))
        if 'PACK' in params:
            self.pack_value.setText(self._format_value(params['PACK']))
        if 'ETA_low' in params:
            self.eta_low.setText(self._format_value(params['ETA_low']))
        if 'ETA_high' in params:
            self.eta_high.setText(self._format_value(params['ETA_high']))
        if 'PACK_low' in params:
            self.pack_low.setText(self._format_value(params['PACK_low']))
        if 'PACK_high' in params:
            self.pack_high.setText(self._format_value(params['PACK_high']))
        if 'fit_G' in params:
            self.g_fit.setChecked(params['fit_G'])
        if 'fit_Rg' in params:
            self.rg_fit.setChecked(params['fit_Rg'])
        if 'fit_B' in params:
            self.b_fit.setChecked(params['fit_B'])
        if 'fit_P' in params:
            self.p_fit.setChecked(params['fit_P'])
        if 'fit_ETA' in params:
            self.eta_fit.setChecked(params['fit_ETA'])
        if 'fit_PACK' in params:
            self.pack_fit.setChecked(params['fit_PACK'])
        if 'estimate_B' in params:
            self.estimate_b_check.setChecked(params['estimate_B'])
            # Update B fit checkbox and limits visibility
            if params['estimate_B']:
                self.b_fit.setChecked(False)
                self.b_fit.setEnabled(False)
                self.b_low.setVisible(False)
                self.b_high.setVisible(False)
            else:
                self.b_fit.setEnabled(True)
                self.b_low.setVisible(True)
                self.b_high.setVisible(True)
        if 'correlated' in params:
            self.correlated_check.setChecked(params['correlated'])
            # Update visibility of correlation parameters
            self.corr_params_widget.setVisible(params['correlated'])
        if 'link_rgco' in params and self.link_rgco_check:
            self.link_rgco_check.setChecked(params['link_rgco'])

        # setText() does not emit editingFinished, so a fit, local fit, revert
        # or level copy that lands here would otherwise leave the feasibility
        # banner showing the state before the new values.
        self.update_feasibility_status()

    def update_feasibility_status(self):
        """Update the feasibility status label based on current parameters."""
        try:
            g = float(self.g_value.text() or 0)
            rg = float(self.rg_value.text() or 0)
            p = float(self.p_value.text() or 0)
            b = float(self.b_value.text() or 0)

            # Create a temporary level object to check feasibility
            level = UnifiedLevel(Rg=rg, G=g, P=p, B=b)
            is_feasible = level.check_physical_feasibility()

            # Soft slit-smearing note (E3): flag features washed out by the slit.
            slit_note = ''
            if getattr(self, 'model', None) is not None and getattr(
                    self.model, 'use_slit_smearing', False):
                slit_note = level.slit_smearing_note(
                    float(getattr(self.model, 'slit_length', 0.0) or 0.0))

            # Update label text and color
            if is_feasible:
                self.feasibility_label.setText(
                    "Level feasible  ⚠ slit-limited" if slit_note else "Level feasible")
                if slit_note:
                    self.feasibility_label.setToolTip(slit_note)
                self.feasibility_label.setStyleSheet("""
                    QLabel {
                        background-color: #888888;
                        color: white;
                        font-weight: bold;
                        font-size: 11px;
                        padding: 3px;
                    }
                """)
            else:
                self.feasibility_label.setText("Level not feasible")
                self.feasibility_label.setStyleSheet("""
                    QLabel {
                        background-color: #c41c3b;
                        color: white;
                        font-weight: bold;
                        font-size: 11px;
                        padding: 3px;
                    }
                """)
        except (ValueError, AttributeError):
            # If values are invalid, mark as not feasible
            self.feasibility_label.setText("Level not feasible")
            self.feasibility_label.setStyleSheet("""
                QLabel {
                    background-color: #c41c3b;
                    color: white;
                    font-weight: bold;
                    font-size: 11px;
                    padding: 3px;
                }
            """)


"""
UnifiedFitPanel class - main control panel for Unified Fit GUI.
This will be merged into unified_fit_pyqtgraph.py
"""


def _level_state_to_panel_params(level_state: dict) -> dict:
    """One saved level, in either dialect, as the panel's key names.

    Bounds the saved state did not actually state are left out, so the level
    widget keeps the narrower starting limits it ships with (G low "20", B
    low "0.002", …) instead of being overwritten with the model's wide
    defaults. Users have state files whose bounds are ``null``; loading one
    should not silently widen every limit field they see.
    """
    params = unified_level_from_config(level_state).to_panel_params()

    stated = set()
    for name in UnifiedLevel._PANEL_PARAMS:
        if is_panel_level(level_state):
            entry = level_state.get(name)
            if isinstance(entry, dict) and entry.get('low_limit') is not None \
                    and entry.get('high_limit') is not None:
                stated.add(name)
            elif level_state.get(f'{name}_low') is not None \
                    and level_state.get(f'{name}_high') is not None:
                stated.add(name)
        else:
            pair = level_state.get(f'{name}_limits')
            if isinstance(pair, (list, tuple)) and len(pair) == 2 \
                    and None not in pair:
                stated.add(name)

    for name in UnifiedLevel._PANEL_PARAMS:
        if name not in stated:
            params.pop(f'{name}_low', None)
            params.pop(f'{name}_high', None)
    return params


class UnifiedFitPanel(SeriesHostMixin, FitStampMixin, SlitSmearingMixin, QWidget):
    """
    Main Unified Fit panel for pyIrena with state management.

    Uses the shared :class:`SlitSmearingMixin` for the "Slit smeared data"
    control row and its handlers; the panel supplies a ``_sync_smearing_to_model``
    hook (pushed onto the held :class:`UnifiedFitModel`) and a
    ``_reload_data_with_smearing`` implementation for the desmeared/smeared
    dataset toggle.

    :class:`SeriesHostMixin` lets the Series drawer (``gui/series/``) step the
    panel through a folder of files with its own Fit and Store in File.
    """

    _series_tool_key = "unified_fit"
    _series_fit_method = "run_fit"
    # Display-only switches: changing them does not change the fit (#27).
    _FIT_STAMP_IGNORE = ("display_local", "update_auto", "schema_version",
                         "load_slit_smeared")
    _series_store_method = "store_results_to_file"
    _series_result_attr = "fit_result"

    def __init__(self, parent=None):
        super().__init__(parent)
        self.graph_window = None
        self.data = None
        self.model = UnifiedFitModel()
        self.fit_result = None

        # Slit-smearing UI state (see slit-smearing plan §5.1).
        # _slit_length is the current file-derived (or user-edited) slit length;
        # _has_smr_sibling => the file has both desmeared and slit-smeared
        # copies, so the checkbox selects which one to load; _updating_slit_ui
        # guards against reentrant reloads while the UI is being synced.
        self._slit_length = 0.0
        self._has_smr_sibling = False
        self._updating_slit_ui = False

        # State management
        self.state_manager = StateManager()

        # Backup for revert functionality
        self.parameter_backup = None

        # Feature Identifier dialog — created lazily on first open, set back
        # to None when the dialog is closed so re-opening creates a fresh one
        self._feature_dialog = None

        # Monte Carlo uncertainty estimates (std dev across MC runs).
        # Structure mirrors fit parameters; all zeros when not yet computed.
        # Reset whenever the number of levels changes.
        self.fit_uncertainties = self._empty_uncertainties()

        # Throttle timer: fires every 150ms; only starts when not already running.
        # Scroll events set a pending flag but never restart the timer, so the GUI
        # stays responsive and graph_unified() always reads the latest values.
        self._auto_update_pending = False
        self._auto_update_timer = QTimer()
        self._auto_update_timer.setSingleShot(True)
        self._auto_update_timer.setInterval(150)
        self._auto_update_timer.timeout.connect(self._do_auto_update)

        self.init_ui()
        self._jobs = FitJobRunner(self, lock=self._job_locked_widgets())
        # Open / drag-and-drop stay off while a job runs, and a job that
        # finishes after new data arrived is dropped (review #26).
        self._jobs.add_lock(self.data_loader)
        self.load_state()

    def _job_locked_widgets(self) -> list:
        """Controls that must not start anything while a fit/MC job runs."""
        widgets = [
            self.fit_button, self.graph_unified_button, self.fix_limits_button,
            self.results_graphs_button, self.revert_button, self.store_data_button,
            self.load_setup_button, self.import_params_button, self.reset_button,
            self.analyze_results_button, self.num_levels_spin,
        ]
        for lw in self.level_widgets:
            widgets += [lw.fit_rg_g_button, lw.fit_p_b_button, lw.copy_move_button]
        return widgets

    def init_ui(self):
        """Initialize the user interface."""
        self.setWindowTitle("pyIrena - Unified Fit Model")

        # Main horizontal splitter
        main_splitter = QSplitter(Qt.Orientation.Horizontal)

        # Left panel (controls) - maintain 33% width ratio
        left_panel = self.create_control_panel()
        main_splitter.addWidget(left_panel)

        # Right panel (graph) - maintain 67% width ratio
        self.graph_window = UnifiedFitGraphWindow()
        # Keep the editable Q min / Q max fields in step with cursor drags.
        self.graph_window.cursor_moved.connect(self.q_range_fields.refresh)
        main_splitter.addWidget(self.graph_window)

        # Set initial sizes (1:2 ratio = 33%:67%) and stretch factors to maintain ratio
        main_splitter.setSizes([400, 800])
        main_splitter.setStretchFactor(0, 1)  # Left panel: 1 part (33%)
        main_splitter.setStretchFactor(1, 2)  # Right panel: 2 parts (67%)

        # Store splitter reference to maintain ratio
        self.main_splitter = main_splitter

        # Main layout
        main_layout = QVBoxLayout()
        main_layout.addWidget(main_splitter)
        self.setLayout(main_layout)

        # Set minimum and initial window size (taller for better field visibility)
        self.setMinimumSize(1200, 960)  # Same width, 20% taller (800 * 1.2 = 960)
        self.resize(1200, 960)  # Set initial size

        # Reopen where the user left it, at the width they gave the controls.
        # Hold Shift while opening the tool to ignore the saved geometry.
        install_window_state(self, 'unified_fit_panel',
                             splitters={'main': main_splitter})
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)
        # Series drawer (hidden until its button on the loader row is pressed).
        attach_series_drawer(self, main_splitter)

    def format_value_3sig(self, value: float) -> str:
        """Format a value to 3 significant digits for display."""
        from pyirena.gui.fmt_utils import eng_fmt
        return eng_fmt(value, sig=3)

    def _open_feature_identifier(self):
        """Open the Feature Identifier dialog (non-modal) for the loaded data."""
        if self.data is None or "Q" not in self.data:
            QMessageBox.information(
                self, "No data",
                "Load a dataset into the Unified Fit panel before running "
                "feature detection."
            )
            return
        if self._feature_dialog is None:
            from pyirena.gui.feature_identifier import FeatureIdentifierDialog
            self._feature_dialog = FeatureIdentifierDialog(self)
        self._feature_dialog.show()
        self._feature_dialog.raise_()
        self._feature_dialog.activateWindow()

    def _data_q_range(self):
        """Return the loaded data's (q_lo, q_hi), or None — used to clamp typed Q."""
        q = getattr(self.graph_window, 'q_data', None) if self.graph_window else None
        if q is None or len(q) == 0:
            return None
        return float(np.nanmin(q)), float(np.nanmax(q))

    def _set_status(self, text: str):
        """Write to the status label if it has been built yet."""
        lbl = getattr(self, 'status_label', None)
        if lbl is not None:
            lbl.setText(text)

    def create_control_panel(self) -> QWidget:
        """Create the left control panel."""
        panel = QWidget()

        # Set size policy to prevent content-driven expansion
        size_policy = QSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        panel.setSizePolicy(size_policy)
        panel.setMinimumWidth(400)

        layout = QVBoxLayout()
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(6)  # Reduced from 10 to 6 to save vertical space

        # ── Title + Help ────────────────────────────────────────────────
        title_row = QHBoxLayout()
        title_label = QLabel("Unified model input")
        title_label.setStyleSheet(
            "font-size: 14px; font-weight: bold; color: #2c3e50;"
        )
        title_row.addWidget(title_label)
        title_row.addStretch()
        self._help_btn = QPushButton("? Help")
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open online documentation in your browser")
        self._help_btn.clicked.connect(
            lambda: QDesktopServices.openUrl(QUrl(docs_url("unified_fit")))
        )
        title_row.addWidget(self._help_btn)
        layout.addLayout(title_row)

        # ── Data file loader ────────────────────────────────────────────
        self.data_loader = DataFileLoaderRow(state_manager=self.state_manager)
        self.data_loader.data_loaded.connect(self._on_loader_data_loaded)
        layout.addWidget(self.data_loader)

        # ── Slit smearing row (shared SlitSmearingMixin) ────────────────
        # Builds the "Slit smeared data" checkbox + editable slit-length field
        # + status label (hidden until data is loaded).  Handlers live in the
        # mixin; this panel supplies _sync_smearing_to_model + _reload_data_with_smearing.
        self._build_slit_row(layout)

        # ── Q range for fit (cursors ↔ editable fields) ─────────────────
        # Unified Fit previously showed the fit window nowhere at all — the
        # user had to read it off the cursors.  The same QRangeFields widget
        # used by Simple Fits, Modeling and Size Distribution now gives every
        # tool an identical, editable Q min / Q max.
        q_box = QGroupBox("Q range for fit")
        q_box_layout = QVBoxLayout(q_box)
        q_box_layout.setContentsMargins(6, 4, 6, 4)
        self.q_range_fields = QRangeFields(
            get_range=lambda: self.graph_window.get_cursor_range()
            if self.graph_window else None,
            set_range=lambda lo, hi: self.graph_window.set_cursor_range(lo, hi),
            get_data_range=self._data_q_range,
        )
        self.q_range_fields.message.connect(self._set_status)
        q_box_layout.addWidget(self.q_range_fields)
        layout.addWidget(q_box)
        # graph_window does not exist yet at this point (the control panel is
        # built first) — cursor_moved is connected right after it is created.

        # ── Controls: levels, no limits, Identify Features ─────────────
        top_controls = QHBoxLayout()
        top_controls.addWidget(QLabel("Number of levels:"))
        self.num_levels_spin = QSpinBox()
        self.num_levels_spin.setMinimum(1)
        self.num_levels_spin.setMaximum(5)
        self.num_levels_spin.setValue(1)
        self.num_levels_spin.setMinimumHeight(26)
        self.num_levels_spin.valueChanged.connect(self.on_num_levels_changed)
        top_controls.addWidget(self.num_levels_spin)

        top_controls.addSpacing(12)

        self.no_limits_check = QCheckBox("No limits?")
        self.no_limits_check.stateChanged.connect(self.on_no_limits_changed)
        top_controls.addWidget(self.no_limits_check)
        top_controls.addStretch()

        # Identify Features button — opens FeatureIdentifierDialog (non-modal)
        self.identify_features_btn = QPushButton("Identify Features…")
        self.identify_features_btn.setFixedHeight(26)
        set_button_role(self.identify_features_btn, 'tool', size='large')
        self.identify_features_btn.setToolTip(
            "Open the Feature Identifier — analyses the data's log-log slope\n"
            "profile to suggest the number of Unified Fit levels and the\n"
            "Guinier Q-windows.  Visualisation only; does not modify your fit."
        )
        self.identify_features_btn.clicked.connect(self._open_feature_identifier)
        top_controls.addWidget(self.identify_features_btn)
        layout.addLayout(top_controls)

        # Level tabs
        self.level_tabs = QTabWidget()
        self.level_widgets = []

        # Create widgets for all 5 possible levels
        for i in range(1, 6):
            level_widget = LevelParametersWidget(i)
            # Connect parameter changed signal
            level_widget.parameter_changed.connect(self.on_parameter_changed)
            # Connect fit buttons
            level_widget.fit_rg_g_button.clicked.connect(lambda checked, level=i: self.fit_local_guinier(level))
            level_widget.fit_p_b_button.clicked.connect(lambda checked, level=i: self.fit_local_porod(level))
            level_widget.copy_move_button.clicked.connect(lambda checked, level=i: self.copy_swap_level(level))
            self.level_widgets.append(level_widget)
            # Wrap in scroll area so controls are not squeezed when Correlations rows are shown
            scroll = QScrollArea()
            scroll.setWidget(level_widget)
            scroll.setWidgetResizable(True)
            scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            self.level_tabs.addTab(scroll, f"{i}. Level")

        # Apply stylesheet for tab colors (Level 1: Red, Level 2: Green, etc.)
        tab_stylesheet = """
            QTabBar::tab:nth-child(1) { background-color: #d32f2f; color: white; }
            QTabBar::tab:nth-child(2) { background-color: #388e3c; color: white; }
            QTabBar::tab:nth-child(3) { background-color: #1976d2; color: white; }
            QTabBar::tab:nth-child(4) { background-color: #f57c00; color: white; }
            QTabBar::tab:nth-child(5) { background-color: #7b1fa2; color: white; }
            QTabBar::tab:selected { border: 2px solid #ffd700; font-weight: bold; }
            QTabBar::tab { padding: 6px 10px; }
        """
        self.level_tabs.setStyleSheet(tab_stylesheet)

        # When "Show selected level?" is on, redraw so the per-level overlay
        # tracks whichever level tab the user selects.
        self.level_tabs.currentChanged.connect(self.on_level_tab_changed)

        # Initially disable unused levels
        self.update_level_tabs()

        # Set reasonable minimum height for tab widget
        self.level_tabs.setMinimumHeight(350)  # Balanced with other layout improvements

        layout.addWidget(self.level_tabs)

        # SAS Background
        background_layout = QHBoxLayout()
        background_layout.addWidget(QLabel("SAS Background"))
        self.background_value = ScrubbableLineEdit("1e-06")
        self.background_value.setValidator(QDoubleValidator())
        self.background_value.setMaximumWidth(100)
        self.background_value.editingFinished.connect(self.on_parameter_changed)
        background_layout.addWidget(self.background_value)
        self.fit_background_check = QCheckBox("Fit Bckg?")
        background_layout.addWidget(self.fit_background_check)
        background_layout.addStretch()
        layout.addLayout(background_layout)

        # Checkboxes row - Update automatically and Show selected level
        checkboxes_layout = QHBoxLayout()
        self.update_auto_check = QCheckBox("Update automatically?")
        checkboxes_layout.addWidget(self.update_auto_check)
        checkboxes_layout.addSpacing(20)
        self.display_local_check = QCheckBox("Show selected level?")
        self.display_local_check.setToolTip(
            "Overlay the currently-selected level's model contribution on top of\n"
            "the full unified model, in both the I–Q and Porod plots.\n"
            "The overlay tracks whichever level tab is selected."
        )
        self.display_local_check.stateChanged.connect(self.on_display_local_changed)
        checkboxes_layout.addWidget(self.display_local_check)
        checkboxes_layout.addStretch()
        layout.addLayout(checkboxes_layout)

        # Fit buttons row - Graph Unified (lighter green), Fit (darker green), Revert back (orange)
        fit_buttons = QHBoxLayout()

        self.graph_unified_button = QPushButton("Graph Unified")
        self.graph_unified_button.setMinimumHeight(28)
        self.graph_unified_button.setMaximumWidth(120)
        set_button_role(self.graph_unified_button, 'graph')
        self.graph_unified_button.setToolTip(
            "Compute and display the current Unified Fit model without fitting.\n"
            "Use this to preview the model before running a fit."
        )
        self.graph_unified_button.clicked.connect(self.graph_unified)
        fit_buttons.addWidget(self.graph_unified_button)
        fit_buttons.addStretch()

        self.fit_button = QPushButton("Fit")
        self.fit_button.setMinimumHeight(40)
        self.fit_button.setMinimumWidth(140)
        self.fit_button.setMaximumWidth(160)
        set_button_role(self.fit_button, 'primary', size='large')
        self.fit_button.setToolTip(
            "Fit the Unified Fit model to the loaded data using the current parameters.\n"
            "Results are displayed in the graph and the Results section below."
        )
        self.fit_button.clicked.connect(self.run_fit)
        fit_buttons.addWidget(self.fit_button)

        self.fix_limits_button = QPushButton("Fix limits?")
        self.fix_limits_button.setFixedHeight(24)
        self.fix_limits_button.setMaximumWidth(120)
        set_button_role(self.fix_limits_button, 'helper')
        self.fix_limits_button.setToolTip(
            "Set all fit limits to ±5× the current parameter values.\n"
            "Convenient starting point before running a constrained fit."
        )
        self.fix_limits_button.clicked.connect(self.fix_all_limits)
        fit_buttons.addWidget(self.fix_limits_button)

        layout.addLayout(fit_buttons)

        # Results section header
        results_header = QLabel("Results")
        results_header.setStyleSheet("""
            QLabel {
                font-weight: bold;
                color: #3498db;
                font-size: 12px;
                margin-top: 5px;
            }
        """)
        layout.addWidget(results_header)

        # Output buttons — shared template (Row 1..5) + AI advisor (Row 6).
        # Row 1: Results to graphs + Revert back
        results_buttons1 = QHBoxLayout()

        self.results_graphs_button = QPushButton("Results to graphs")
        self.results_graphs_button.setMinimumHeight(26)
        set_button_role(self.results_graphs_button, 'graph')
        self.results_graphs_button.setToolTip(
            "Plot fit results for all selected files in the data selector.\n"
            "Useful for comparing parameters across a dataset."
        )
        self.results_graphs_button.clicked.connect(self.display_results_on_graph)
        results_buttons1.addWidget(self.results_graphs_button)

        self.revert_button = QPushButton("Revert back")
        self.revert_button.setMinimumHeight(26)
        set_button_role(self.revert_button, 'revert')
        self.revert_button.setToolTip(
            "Restore all parameters to the values they had before the last fit.\n"
            "Useful if a fit diverged or gave unreasonable results."
        )
        self.revert_button.clicked.connect(self.revert_to_backup)
        results_buttons1.addWidget(self.revert_button)

        layout.addLayout(results_buttons1)

        # Row 2: Store in File + Load Setup from File…
        # (State is saved automatically on close — see closeEvent — so an
        # explicit "Save State" button is no longer needed.)
        results_buttons2 = QHBoxLayout()

        self.store_data_button = QPushButton("Store in File")
        self.store_data_button.setMinimumHeight(26)
        set_button_role(self.store_data_button, 'settings')
        self.store_data_button.setToolTip(
            "Save fit results (parameters and model curve) into the source HDF5/NXcanSAS file.\n"
            "Results are appended as a pyirena NXprocess group, and the full\n"
            "GUI setup is embedded so 'Load Setup from File…' can later restore it."
        )
        self.store_data_button.clicked.connect(self.store_results_to_file)
        results_buttons2.addWidget(self.store_data_button)

        self.load_setup_button = QPushButton("Load Setup from File…")
        self.load_setup_button.setMinimumHeight(26)
        set_button_role(self.load_setup_button, 'setup')
        self.load_setup_button.setToolTip(
            "Restore every Unified Fit control (parameters, fit flags, bounds,\n"
            "link options, cursors, …) from a NXcanSAS file previously saved\n"
            "by pyirena or by the pyirena-ai agent.\n"
            "Use this to pick up where an AI run left off."
        )
        self.load_setup_button.clicked.connect(self._load_setup_from_file)
        results_buttons2.addWidget(self.load_setup_button)

        layout.addLayout(results_buttons2)

        # Row 3: Save params to JSON + Load params from JSON
        results_buttons3 = QHBoxLayout()

        self.export_params_button = QPushButton("Save params to JSON")
        self.export_params_button.setMinimumHeight(26)
        set_button_role(self.export_params_button, 'settings')
        self.export_params_button.setToolTip(
            "Save current Unified Fit parameters to a pyIrena JSON file.\n"
            "Use 'Load params from JSON' to restore them later."
        )
        self.export_params_button.clicked.connect(self.export_parameters)
        results_buttons3.addWidget(self.export_params_button)

        self.import_params_button = QPushButton("Load params from JSON")
        self.import_params_button.setMinimumHeight(26)
        set_button_role(self.import_params_button, 'settings')
        self.import_params_button.setToolTip(
            "Load Unified Fit parameters from a previously saved pyIrena JSON file.\n"
            "Use 'Save params to JSON' to create a compatible file."
        )
        self.import_params_button.clicked.connect(self.import_parameters)
        results_buttons3.addWidget(self.import_params_button)

        layout.addLayout(results_buttons3)

        # Row 3b: results as text — clipboard or a Markdown file
        layout.addLayout(make_report_buttons(
            self,
            self.results_for_report,
            tool_key='fit_results',
            default_stem='unified_fit',
            file_path_provider=lambda: (self.data or {}).get('filepath', ''),
            data_info_provider=self._data_info_for_report,
            # Looked up lazily: status_label is created further down in the UI
            # build, after this row.
            status_setter=lambda msg: self.status_label.setText(msg),
            folder_provider=lambda: (
                str(Path((self.data or {}).get('filepath', '')).parent)
                if (self.data or {}).get('filepath') else None
            ),
            # Ctrl/⌘-click also writes the graph beside the report.  The
            # graphics layout is grabbed rather than the window, so the figure
            # is the plots alone — no tab bar, no status line.
            image_widget_provider=lambda: getattr(
                self.graph_window, 'graphics_layout', None),
        ))

        # Row 4: Reset to Defaults (full width)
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
        results_buttons5 = QHBoxLayout()
        results_buttons5.addWidget(QLabel("Passes:"))
        self.n_runs_spin = QSpinBox()
        self.n_runs_spin.setMinimum(1)
        self.n_runs_spin.setMaximum(500)
        self.n_runs_spin.setValue(10)
        self.n_runs_spin.setMaximumWidth(55)
        self.n_runs_spin.setToolTip("Number of noise-perturbed fits for uncertainty estimation")
        results_buttons5.addWidget(self.n_runs_spin)
        self.analyze_results_button = QPushButton("Calc. Uncertainty (MC)")
        self.analyze_results_button.setMinimumHeight(28)
        set_button_role(self.analyze_results_button, 'analysis')
        self.analyze_results_button.setToolTip(
            "Estimate parameter uncertainties by repeating the fit on noise-perturbed data.\n"
            "Set 'Passes' to control how many Monte Carlo replicates are used."
        )
        self.analyze_results_button.clicked.connect(self.analyze_results)
        results_buttons5.addWidget(self.analyze_results_button)
        layout.addLayout(results_buttons5)

        # Row 6: AI Advisor (Unified Fit only; hidden when anthropic isn't installed)
        if _AI_ADVISOR_AVAILABLE:
            ai_row = QHBoxLayout()
            self.ask_ai_button = QPushButton("Ask AI advisor")
            self.ask_ai_button.setToolTip(
                "Send the current fit parameters and plot to an AI assistant\n"
                "for advice on next steps. Requires an API key — see 'Configure AI'."
            )
            set_button_role(self.ask_ai_button, 'helper')
            self.ask_ai_button.clicked.connect(
                lambda: launch_unified_fit_advisor(self)
            )

            self.configure_ai_button = QPushButton("Configure AI")
            self.configure_ai_button.setFixedWidth(110)
            self.configure_ai_button.setToolTip(
                "Set the AI provider, model, API key, and custom instructions."
            )
            self.configure_ai_button.clicked.connect(self._open_ai_config)

            ai_row.addWidget(self.ask_ai_button)
            ai_row.addWidget(self.configure_ai_button)
            layout.addLayout(ai_row)

        # Status label
        self.status_label = QLabel("Ready - Load data to begin")
        self.status_label.setStyleSheet("""
            QLabel {
                color: #7f8c8d;
                padding: 5px;
                border-top: 1px solid #bdc3c7;
                font-size: 10px;
            }
        """)
        layout.addWidget(self.status_label)

        panel.setLayout(layout)
        return panel

    @staticmethod
    def _empty_uncertainties() -> dict:
        """Return a fresh uncertainty dict with all values zero."""
        return {
            'levels': [
                {'G': 0.0, 'Rg': 0.0, 'B': 0.0, 'P': 0.0, 'ETA': 0.0, 'PACK': 0.0}
                for _ in range(5)
            ],
            'background': 0.0,
        }

    def reset_uncertainties(self):
        """Reset all MC uncertainties to zero (called when model structure changes)."""
        self.fit_uncertainties = self._empty_uncertainties()

    def on_num_levels_changed(self, value):
        """Handle change in number of levels."""
        self.update_level_tabs()
        self.reset_uncertainties()

        # Recalculate if "Update automatically" is checked
        if self.update_auto_check.isChecked() and self.data is not None:
            self._auto_update_pending = True
            if not self._auto_update_timer.isActive():
                self._auto_update_timer.start()

    def update_level_tabs(self):
        """Update which level tabs are enabled."""
        num_levels = self.num_levels_spin.value()
        for i in range(5):
            self.level_tabs.setTabEnabled(i, i < num_levels)

    def _do_auto_update(self):
        """Throttled auto-update: recalculate with current (latest) values, then
        re-arm the timer if more scroll events arrived during the blocking call."""
        self._auto_update_pending = False
        self.graph_unified()
        # Scroll events queued during graph_unified() will have set pending=True;
        # re-arm so they get processed without the user having to scroll again.
        if self._auto_update_pending and not self._auto_update_timer.isActive():
            self._auto_update_timer.start()

    def on_parameter_changed(self):
        """Called when any parameter changes. Auto-update if enabled."""
        # Clear result text annotations when parameters change
        if self.graph_window:
            self.graph_window.clear_result_text_annotations()

        # Update feasibility status for each level
        for level_widget in self.level_widgets:
            level_widget.update_feasibility_status()

        # Sync RgCutoff links whenever parameters change
        self.sync_rgcutoff_links()

        if self.update_auto_check.isChecked() and self.data is not None:
            self._auto_update_pending = True
            if not self._auto_update_timer.isActive():
                self._auto_update_timer.start()

    def on_no_limits_changed(self, state):
        """Handle change in 'No limits?' checkbox."""
        show_limits = not self.no_limits_check.isChecked()
        # Toggle visibility of limit fields in all level widgets
        for level_widget in self.level_widgets:
            level_widget.toggle_limits_visibility(show_limits)

    def on_display_local_changed(self, state):
        """Handle change in 'Show selected level?' checkbox."""
        if self.data is not None:
            self.graph_unified()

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

    def set_data(self, q, intensity, error=None, label='Data', filepath=None,
                 is_nxcansas=False, slit_length=0.0, is_slit_smeared=False):
        """Set the data to be fitted.

        ``slit_length`` (1/Å) and ``is_slit_smeared`` come from the NXcanSAS
        loader (dQl presence).  When the loaded curve is slit smeared, model
        smearing is enabled automatically (SasView-style); the user can override
        via the "Slit smeared data" checkbox and the slit-length field.
        """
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
            # Model-data template (pyirena.io.model_data): Store then saves
            # the model calculated from the current parameters, no fit needed.
            'is_model_data': bool(filepath) and is_model_data_file(filepath),
        }

        # New data invalidate the previous fit. Without this, Store in File
        # after loading another file (without fitting it) wrote the previous
        # file's χ², MC uncertainties and fit-quality metrics into the new
        # file, silently. The parameters stay: the next fit starts from them.
        self.fit_result = None
        self.reset_uncertainties()
        self._last_quality_metrics = None

        # Update slit-smearing UI + model from the loaded data.
        self._refresh_slit_ui_from_data(slit_length, is_slit_smeared, filepath)

        if hasattr(self, 'data_loader'):
            self.data_loader.set_filename(label)

        # Clear local fits when new data is loaded (they would be invalid for different data)
        self.clear_local_fits()

        # Plot the data
        if self.graph_window:
            if filepath:
                self.graph_window.data_folder = str(Path(filepath).parent)
            self.graph_window.init_plots()
            self.graph_window.plot_data(q, intensity, error, label)

        # Update status
        if hasattr(self, 'status_label'):
            self.status_label.setText(f"Loaded: {label} ({len(q)} points)")
            self.q_range_fields.refresh()

    # ── Slit smearing (row + handlers live in SlitSmearingMixin) ────────────
    def _sync_smearing_to_model(self):
        """Push the current slit-smearing UI state onto the fitting model.

        Called by the mixin (via ``_sync_smearing_hook``) after any slit-UI
        change and from the fit/graph paths.  Unified Fit holds a persistent
        model object, so it needs this; the other panels read ``slit_active()``
        at fit time and do not define it.
        """
        use = bool(self.slit_smear_check.isChecked()) if hasattr(self, 'slit_smear_check') else False
        try:
            sl = float(self.slit_length_edit.text()) if hasattr(self, 'slit_length_edit') else 0.0
        except (ValueError, TypeError):
            sl = self._slit_length
        self._slit_length = sl
        self.model.use_slit_smearing = bool(use and sl > 0)
        self.model.slit_length = sl if use else 0.0

    def _replot_after_slit_change(self):
        """Mixin hook: redraw the unified curve after a slit-setting change."""
        if self.data is not None:
            self.graph_unified()

    def _reload_data_with_smearing(self, prefer_slit_smeared):
        """Mixin hook: reload the file's desmeared or slit-smeared dataset."""
        fp = self.data.get('filepath') if self.data else None
        if not fp:
            return
        try:
            from pyirena.io.hdf5 import readGenericNXcanSAS
            p = Path(fp)
            data = readGenericNXcanSAS(
                str(p.parent), p.name, prefer_slit_smeared=prefer_slit_smeared)
        except Exception as exc:
            # Reload failed — revert the checkbox so the UI matches the still-
            # loaded (unchanged) dataset (F10 nit), then report.
            self._updating_slit_ui = True
            try:
                self.slit_smear_check.setChecked(not prefer_slit_smeared)
            finally:
                self._updating_slit_ui = False
            self.status_label.setText(f"Could not reload data: {exc}")
            return
        if data is None:
            self._updating_slit_ui = True
            try:
                self.slit_smear_check.setChecked(not prefer_slit_smeared)
            finally:
                self._updating_slit_ui = False
            self.status_label.setText("Could not reload data from file.")
            return
        import numpy as _np
        self.set_data(
            _np.asarray(data['Q'], dtype=float),
            _np.asarray(data['Intensity'], dtype=float),
            data.get('Error'),
            label=self.data.get('label', 'Data'),
            filepath=fp,
            is_nxcansas=True,
            slit_length=float(data.get('slit_length', 0.0) or 0.0),
            is_slit_smeared=bool(data.get('is_slit_smeared', False)),
        )

    def _model_curve(self, q):
        """Total model intensity for display — smeared when smearing is active."""
        self._sync_smearing_to_model()
        return self.model.calculate_intensity_smeared(q)

    def graph_unified(self):
        """Graph the unified fit with current parameters."""
        if self.data is None:
            self.graph_window.show_error_message("No data loaded. Please load data first.")
            return

        # Clear result text annotations when graphing
        self.graph_window.clear_result_text_annotations()

        try:
            # Get parameters
            num_levels = self.num_levels_spin.value()
            levels = []

            for i in range(num_levels):
                params = self.level_widgets[i].get_parameters()
                # Draw exactly what the user typed: no links (they would
                # recompute B from G/Rg/P) and no fit flags (a plot has none).
                level = UnifiedLevel.from_panel_params(
                    params, with_links=False, with_fit_flags=False)
                levels.append(level)

            background = float(self.background_value.text() or 0)

            # Update model
            self.model.num_levels = num_levels
            self.model.levels = levels
            self.model.background = background

            # Calculate
            intensity_calc = self._model_curve(self.data['Q'])

            # Preserve user zoom: save ranges if the user has manually zoomed
            # (PyQtGraph disables auto-range when the user pans/zooms)
            _main_range = None
            _resid_range = None
            _porod_range = None
            main_vb = self.graph_window.main_plot.getViewBox()
            resid_vb = self.graph_window.residual_plot.getViewBox()
            porod_vb = (
                self.graph_window.porod_plot.getViewBox()
                if getattr(self.graph_window, 'porod_plot', None) is not None
                else None
            )
            _main_y_is_own = False
            if not all(main_vb.autoRangeEnabled()):
                _main_range = main_vb.viewRange()
                # Not zoomed by the user in Y: let the redraw recompute it
                # (on model data it follows the model).
                _main_y_is_own = self.graph_window.is_own_y_range(_main_range[1])
            if not all(resid_vb.autoRangeEnabled()):
                _resid_range = resid_vb.viewRange()
            if porod_vb is not None and not all(porod_vb.autoRangeEnabled()):
                _porod_range = porod_vb.viewRange()

            # rebuild_porod=False: keep the Porod layout widget intact and
            # only clear its data items.  porod_layout.clear() collapses
            # the QGraphicsScene bounding rect → updateGeometry() → parent
            # layout resizes the tab frame → "breathing" on every scroll tick.
            self.graph_window.init_plots(rebuild_porod=False)
            self.graph_window.plot_data(
                self.data['Q'],
                self.data['Intensity'],
                self.data.get('Error'),
                self.data['label']
            )
            self.graph_window.plot_fit(self.data['Q'], intensity_calc, 'Unified Fit')

            # Residuals: rescaled by robust (MAD-based) noise floor by default —
            # more informative when σ are mis-scaled. See pyirena.core.fit_metrics.
            # Set _USE_RESCALED_RESIDUALS=False to revert to plain normalized.
            _USE_RESCALED_RESIDUALS = True

            if self.data.get('Error') is not None:
                norm_residuals = (self.data['Intensity'] - intensity_calc) / self._residual_sigma()
            else:
                norm_residuals = (self.data['Intensity'] - intensity_calc) / self.data['Intensity']

            if _USE_RESCALED_RESIDUALS:
                from pyirena.core.fit_metrics import rescale_residuals
                residuals, _ = rescale_residuals(norm_residuals)
            else:
                residuals = norm_residuals

            self.graph_window.plot_residuals(self.data['Q'], residuals)

            # When "Show selected level?" is enabled, overlay the selected
            # level's pure model contribution (both plots) and a horizontal
            # reference line at the SAS background level.
            if self.display_local_check.isChecked():
                self._plot_selected_level_overlay()
                self._draw_background_line()

            # Restore zoom after replot if user had manually zoomed
            if _main_range is not None:
                self.graph_window.main_plot.setXRange(_main_range[0][0], _main_range[0][1], padding=0)
                if not _main_y_is_own:
                    self.graph_window.main_plot.setYRange(_main_range[1][0], _main_range[1][1], padding=0)
            if _resid_range is not None:
                self.graph_window.residual_plot.setXRange(_resid_range[0][0], _resid_range[0][1], padding=0)
                self.graph_window.residual_plot.setYRange(_resid_range[1][0], _resid_range[1][1], padding=0)
            if _porod_range is not None and getattr(self.graph_window, 'porod_plot', None) is not None:
                self.graph_window.porod_plot.setXRange(_porod_range[0][0], _porod_range[0][1], padding=0)
                self.graph_window.porod_plot.setYRange(_porod_range[1][0], _porod_range[1][1], padding=0)

            # Update Sv and Invariant for all active levels
            for i in range(num_levels):
                self.level_widgets[i].update_porod_surface_and_invariant(self.data['Q'])

            self.status_label.setText(f"Calculated unified fit with {num_levels} level(s)")

        except Exception as e:
            self.graph_window.show_error_message(f"Error calculating unified fit: {str(e)}")
            log.exception("Error traceback")

    def run_fit(self):
        """Run the unified fit."""
        if self._jobs.busy:          # a fit/MC job is already running
            return
        if self.data is None:
            self.graph_window.show_error_message("No data loaded. Please load data first.")
            return

        # Clear result text annotations when fitting
        self.graph_window.clear_result_text_annotations()

        # Sync RgCutoff links before fitting
        self.sync_rgcutoff_links()

        # Backup current parameters before fitting
        self.backup_parameters()

        try:
            # Get parameters
            num_levels = self.num_levels_spin.value()
            levels = []

            # Check if limits should be applied
            no_limits = self.no_limits_check.isChecked()

            for i in range(num_levels):
                params = self.level_widgets[i].get_parameters()

                # "No limits?" swaps the user's bounds for wide defaults;
                # the links are propagated either way so B (and RgCO) are
                # recomputed at every iteration from the live G/Rg/P.
                level = UnifiedLevel.from_panel_params(
                    params, with_limits=not no_limits)
                levels.append(level)

            background = float(self.background_value.text() or 0)
            fit_background = self.fit_background_check.isChecked()

            # Update model
            self.model.num_levels = num_levels
            self.model.levels = levels
            self.model.background = background
            self.model.fit_background = fit_background
            # Apply slit smearing to the model so the fit compares the smeared
            # model to the (smeared) data and returns ideal-space parameters.
            self._sync_smearing_to_model()

            # Get cursor range and filter data. The shared point rule
            # (core/fit_data.py, issue #38): σ <= 0 is repaired to |I| × the
            # generated-uncertainty fraction — it used to give that point
            # ~1e60 weight — and non-finite points are left out.
            from pyirena.core.fit_data import prepare_fit_arrays, q_range_mask
            from pyirena.state.state_manager import text_import_settings
            cursor_range = self.graph_window.get_cursor_range()
            if cursor_range is not None:
                q_min, q_max = cursor_range
            prep = prepare_fit_arrays(
                self.data['Q'], self.data['Intensity'], self.data.get('Error'),
                text_import_settings(self.state_manager)["error_fraction"],
                base_mask=(q_range_mask(self.data['Q'], *cursor_range)
                           if cursor_range is not None else None))
            q_fit, intensity_fit, error_fit = prep.q, prep.intensity, prep.error
            num_points = len(q_fit)

            # Pre-flight: verify all initial guesses are inside their bounds.
            # scipy least_squares raises a generic ValueError that doesn't name
            # the offending parameter — we give a clear message here instead.
            if not no_limits:
                param_names = {
                    'fit_Rg': ('Rg', 'Rg_low', 'Rg_high'),
                    'fit_G':  ('G',  'G_low',  'G_high'),
                    'fit_P':  ('P',  'P_low',  'P_high'),
                    'fit_B':  ('B',  'B_low',  'B_high'),
                    'fit_ETA':  ('ETA',  'ETA_low',  'ETA_high'),
                    'fit_PACK': ('PACK', 'PACK_low', 'PACK_high'),
                }
                violations = []
                for i in range(num_levels):
                    p = self.level_widgets[i].get_parameters()
                    for fit_key, (val_key, lo_key, hi_key) in param_names.items():
                        if not p.get(fit_key, False):
                            continue
                        val, lo, hi = p[val_key], p[lo_key], p[hi_key]
                        if not (lo <= val <= hi):
                            violations.append(
                                f"Level {i+1} {val_key}: value={val:.4g} "
                                f"is outside [{lo:.4g}, {hi:.4g}]"
                            )
                if violations:
                    msg = ("Initial guess is outside fitting bounds — "
                           "use 'Fix limits' button to reset:\n  "
                           + "\n  ".join(violations))
                    self.graph_window.show_error_message(msg)
                    self.status_label.setText("Fit aborted: bounds violation")
                    return

            # Run fit
            self.status_label.setText(f"Fitting {num_levels} level(s) with {num_points} points...")

            # fit_with_limit_walking: the panel keeps limits centred on the
            # current values (fix_limits), so when the optimum lies far
            # outside that window (changing P moves the matching B by orders
            # of magnitude) a plain fit ends pinned at a limit and the user
            # had to press Fit repeatedly. The walking fit recentres the
            # auto-limits and refits until nothing is pinned — one press now
            # does what several used to.
            # Runs on a worker thread (the window stays live; issue #38) and on
            # a copy, because the GUI keeps redrawing from self.model meanwhile.
            trial = copy.deepcopy(self.model)

            def job(progress_cb, cancel_cb):
                return trial, trial.fit_with_limit_walking(q_fit, intensity_fit, error_fit)

            ctx = {
                'num_levels': num_levels, 'num_points': num_points,
                'cursor_range': cursor_range,
                'q_min': cursor_range[0] if cursor_range is not None else None,
                'q_max': cursor_range[1] if cursor_range is not None else None,
            }
            self._jobs.start(job, lambda out: self._finish_fit(out, ctx),
                             on_error=self._fit_failed, button=self.fit_button,
                             busy_text="Fitting…")

        except Exception as e:
            self.graph_window.show_error_message(f"Error during fitting: {str(e)}")
            self.status_label.setText("Fit failed")
            log.exception("Error traceback")

    def _residual_sigma(self):
        """The data's σ for residual display, σ <= 0 repaired as for the fit
        (core/fit_data.py, issue #38) so one zero-σ point cannot make the
        residual axis infinite. Call only when the data have an Error array."""
        from pyirena.core.fit_data import residual_sigma
        from pyirena.state.state_manager import text_import_settings
        return residual_sigma(
            self.data['Intensity'], self.data['Error'],
            text_import_settings(self.state_manager)["error_fraction"])

    def _fit_failed(self, message: str):
        """A background fit raised."""
        self.graph_window.show_error_message(f"Error during fitting: {message}")
        self.status_label.setText("Fit failed")

    def _finish_fit(self, out, ctx):
        """Apply a finished background fit (GUI thread)."""
        trial, result = out
        # Copy the fitted state into the panel's model object rather than
        # replacing it, so anything holding self.model keeps the same object.
        self.model.__dict__.update(trial.__dict__)
        num_levels = ctx['num_levels']
        num_points = ctx['num_points']
        cursor_range = ctx['cursor_range']
        q_min, q_max = ctx['q_min'], ctx['q_max']
        try:
            self.fit_result = result

            # Update GUI with fitted values and reset limits around them
            for i in range(num_levels):
                fitted_level = result['levels'][i]
                self.level_widgets[i].set_parameters({
                    'G': fitted_level.G,
                    'Rg': fitted_level.Rg,
                    'B': fitted_level.B,
                    'P': fitted_level.P,
                    'ETA': fitted_level.ETA,
                    'PACK': fitted_level.PACK
                })
                self.level_widgets[i].fix_limits()
            # The fit propagated linked RgCutoffs from the fitted Rg values;
            # show them, so "Results to graphs" and "Store in File" (which
            # read these fields) do not keep the pre-fit cutoff.
            self.sync_rgcutoff_links()

            from pyirena.gui.fmt_utils import eng_fmt_edit
            self.background_value.setText(eng_fmt_edit(result['background'], sig=3))

            # Calculate and plot
            intensity_calc = self._model_curve(self.data['Q'])

            self.graph_window.init_plots()
            self.graph_window.plot_data(
                self.data['Q'],
                self.data['Intensity'],
                self.data.get('Error'),
                self.data['label']
            )
            self.graph_window.plot_fit(self.data['Q'], intensity_calc, 'Fitted Model')

            # Residuals: rescaled by robust (MAD-based) noise floor by default —
            # more informative when σ are mis-scaled. See pyirena.core.fit_metrics.
            # Set _USE_RESCALED_RESIDUALS=False to revert to plain normalized.
            _USE_RESCALED_RESIDUALS = True

            if self.data.get('Error') is not None:
                norm_residuals = (self.data['Intensity'] - intensity_calc) / self._residual_sigma()
            else:
                norm_residuals = (self.data['Intensity'] - intensity_calc) / self.data['Intensity']

            if _USE_RESCALED_RESIDUALS:
                from pyirena.core.fit_metrics import rescale_residuals
                residuals, _ = rescale_residuals(norm_residuals)
            else:
                residuals = norm_residuals

            self.graph_window.plot_residuals(self.data['Q'], residuals)

            # Fit-quality metrics as the fit scored them: fitted points, the
            # σ the fit used, the optimiser's parameter count — the same
            # numbers Store writes (review #7).
            metrics = self.model.fit_quality() or {}
            # Kept so the text report can quote the same numbers the status
            # line shows (same attribute name as sizes_panel).
            self._last_quality_metrics = metrics

            # CorMap (Franke 2015): longest run of same-sign residuals.
            # C/log2(N) ≈ 1.0 means random noise; >> 1 means systematic misfit.
            from pyirena.core.similarity import _longest_run
            _cormap_c = _longest_run(residuals)
            _cormap_n = int(np.sum(np.isfinite(residuals)))
            cormap_ratio = _cormap_c / np.log2(_cormap_n) if _cormap_n > 1 else 0.0

            # Show statistics
            chi2 = result.get('chi_squared', 0.0)
            reduced_chi2 = result.get('reduced_chi_squared', 0.0)
            robust_scale_s = metrics.get('robust_scale_s')
            max_frac_misfit = metrics.get('max_abs_frac_misfit')

            from pyirena.gui.fmt_utils import eng_fmt as _efmt
            if cursor_range is not None:
                self.status_label.setText(
                    f"Fit complete: {num_levels} level(s), {num_points} pts (Q: {_efmt(q_min)} - {_efmt(q_max)}), χ² = {chi2:.4f}"
                )
            else:
                self.status_label.setText(f"Fit complete: {num_levels} level(s), χ² = {chi2:.4f}")

            cursor_info = f" | Q: {_efmt(q_min)} - {_efmt(q_max)} ({num_points} pts)" if cursor_range else ""

            # Build quality summary: show robust_scale_s and max fractional misfit
            quality_str = ""
            if robust_scale_s is not None and max_frac_misfit is not None:
                quality_str = (
                    f" | σ-scale: {robust_scale_s:.2f}× "
                    f"(χ²ᵣ floor: {metrics['realistic_reduced_chi2_floor']:.1f}) | "
                    f"max|(I−M)/I|: {max_frac_misfit*100:.1f}%"
                )

            self.graph_window.show_success_message(
                f"Fit completed successfully! "
                f"Levels: {num_levels} | "
                f"χ²: {chi2:.4f} | "
                f"Reduced χ²: {reduced_chi2:.4f} | "
                f"CorMap C/log₂(N): {cormap_ratio:.2f} (N={_cormap_n}, C={_cormap_c}){quality_str}{cursor_info}"
            )

            # Update Sv and Invariant for all fitted levels
            for i in range(num_levels):
                self.level_widgets[i].update_porod_surface_and_invariant(self.data['Q'])

            # Remember the setup this fit belongs to; Store refuses after
            # any change to it (review #27).
            self._stamp_fit()

        except Exception as e:
            self.graph_window.show_error_message(f"Error during fitting: {str(e)}")
            self.status_label.setText("Fit failed")
            log.exception("Error traceback")

    def fit_local_guinier(self, level):
        """
        Fit Rg and G for a single level using data between cursors.
        This is a local Guinier fit that ignores limits.

        Based on IR1A_FitLocalGuinier from Igor Pro code.
        """
        if self.data is None:
            self.graph_window.show_error_message("No data loaded. Please load data first.")
            return

        # Get the level widget
        level_widget = self.level_widgets[level - 1]
        params = level_widget.get_parameters()

        # Check that at least one parameter is selected for fitting
        if not params['fit_G'] and not params['fit_Rg']:
            self.graph_window.show_error_message(
                f"No fitting parameters selected for Level {level}. "
                "Please check 'Fit?' for G and/or Rg before fitting."
            )
            return

        # Get cursor range
        cursor_range = self.graph_window.get_cursor_range()
        if cursor_range is None:
            self.graph_window.show_error_message(
                "Both cursors must be set on the graph. "
                "Use the cursors to select the Q range for Guinier fit."
            )
            return

        try:
            q_min, q_max = cursor_range

            # Filter data to cursor range
            q = self.data['Q']
            intensity = self.data['Intensity']

            mask = (q >= q_min) & (q <= q_max)
            q_fit = q[mask]
            intensity_fit = intensity[mask]

            if len(q_fit) < 3:
                self.graph_window.show_error_message(
                    f"Not enough data points between cursors ({len(q_fit)} points). "
                    "Need at least 3 points for fitting."
                )
                return

            # Delegate the actual fit to the shared core implementation (same
            # Igor-faithful heuristic used by the api.control fit_local_guinier
            # tool).  The GUI fit is unweighted, matching historical behaviour.
            from pyirena.core.unified import fit_local_guinier as _core_guinier
            result = _core_guinier(
                q_fit, intensity_fit, error=None,
                fit_G=params['fit_G'], fit_Rg=params['fit_Rg'],
                G=params['G'], Rg=params['Rg'],
                slit_length=(self._slit_length
                             if self.model.use_slit_smearing else 0.0),
            )
            fitted_g = result['G']
            fitted_rg = result['Rg']
            if result.get('warning'):
                self.status_label.setText(result['warning'])

            # Update GUI with fitted values
            level_widget.set_parameters({
                'G': fitted_g,
                'Rg': fitted_rg,
                'G_low': fitted_g / 5,
                'G_high': fitted_g * 5,
                'Rg_low': max(0.1, fitted_rg / 5),
                'Rg_high': min(1e4, fitted_rg * 5)
            })

            # Fix limits for this level
            level_widget.fix_limits()
            # A new Rg changes the linked RgCutoff of the next level.
            self.sync_rgcutoff_links()

            # Local Guinier curve over the Q range used for fitting (from core)
            guinier_calc = result['model_I']

            # Redraw with the updated parameters, then overlay the local-fit
            # curve.  The overlay is always shown right after the fit and is
            # wiped on the next redraw (it is inherently temporary).
            self.graph_unified()
            self._draw_local_fit_overlay('guinier', q_fit, guinier_calc)

            # Show success message
            from pyirena.gui.fmt_utils import eng_fmt as _efmt
            self.status_label.setText(
                f"Local Guinier fit complete for Level {level}: "
                f"G = {_efmt(fitted_g)}, Rg = {_efmt(fitted_rg)} "
                f"(Q: {_efmt(q_min)} - {_efmt(q_max)}, {len(q_fit)} pts)"
            )

            self.graph_window.show_success_message(
                f"Local Guinier fit completed for Level {level}! "
                f"G = {_efmt(fitted_g)}, Rg = {_efmt(fitted_rg)} | "
                f"Q: {_efmt(q_min)} - {_efmt(q_max)} ({len(q_fit)} pts) | "
                f"Limits updated automatically."
            )

        except Exception as e:
            self.graph_window.show_error_message(f"Error during local Guinier fit: {str(e)}")
            self.status_label.setText("Fit failed")
            log.exception("Error traceback")

    def fit_local_porod(self, level):
        """
        Fit P and B for a single level using data between cursors.
        This is a local Porod/power law fit that ignores limits.

        Based on IR1A_FitLocalPorod from Igor Pro code.
        """
        if self.data is None:
            self.graph_window.show_error_message("No data loaded. Please load data first.")
            return

        # Get the level widget
        level_widget = self.level_widgets[level - 1]
        params = level_widget.get_parameters()

        # Check that at least one parameter is selected for fitting
        if not params['fit_B'] and not params['fit_P']:
            self.graph_window.show_error_message(
                f"No fitting parameters selected for Level {level}. "
                "Please check 'Fit?' for B and/or P before fitting."
            )
            return

        # Get cursor range
        cursor_range = self.graph_window.get_cursor_range()
        if cursor_range is None:
            self.graph_window.show_error_message(
                "Both cursors must be set on the graph. "
                "Use the cursors to select the Q range for Porod fit."
            )
            return

        try:
            q_min, q_max = cursor_range

            # Filter data to cursor range
            q = self.data['Q']
            intensity = self.data['Intensity']

            mask = (q >= q_min) & (q <= q_max)
            q_fit = q[mask]
            intensity_fit = intensity[mask]

            if len(q_fit) < 3:
                self.graph_window.show_error_message(
                    f"Not enough data points between cursors ({len(q_fit)} points). "
                    "Need at least 3 points for fitting."
                )
                return

            # Delegate the actual fit to the shared core implementation (same
            # Igor-faithful heuristic used by the api.control fit_local_power_law
            # tool).  Non-positive intensities in the range are dropped by core.
            from pyirena.core.unified import fit_local_power_law as _core_power_law
            result = _core_power_law(
                q_fit, intensity_fit, error=None,
                fit_B=params['fit_B'], fit_P=params['fit_P'],
                B=params['B'], P=params['P'],
                slit_length=(self._slit_length
                             if self.model.use_slit_smearing else 0.0),
            )
            fitted_b = result['B']
            fitted_p = result['P']
            if result.get('warning'):
                self.status_label.setText(result['warning'])

            # Set P limits based on Igor code (lines 427-432)
            # P low limit = 1
            # P high limit = 3 (if mass fractal) or 4 (otherwise)
            # For now, we'll use 4 as the high limit (non-mass fractal)
            p_low = 1.0
            p_high = 4.0

            # Update GUI with fitted values
            level_widget.set_parameters({
                'B': fitted_b,
                'P': fitted_p,
                'B_low': fitted_b / 5,
                'B_high': fitted_b * 5,
                'P_low': p_low,
                'P_high': p_high
            })

            # Fix limits for this level
            level_widget.fix_limits()

            # Local Porod/power-law curve over the Q range fitted (from core;
            # q_pos excludes any non-positive-intensity points that were dropped)
            q_pos = result['q']
            porod_calc = result['model_I']

            # Redraw with the updated parameters, then overlay the local-fit
            # curve.  The overlay is always shown right after the fit and is
            # wiped on the next redraw (it is inherently temporary).
            self.graph_unified()
            self._draw_local_fit_overlay('porod', q_pos, porod_calc)

            # Show success message
            from pyirena.gui.fmt_utils import eng_fmt as _efmt
            self.status_label.setText(
                f"Local Porod fit complete for Level {level}: "
                f"B = {_efmt(fitted_b)}, P = {_efmt(fitted_p)} "
                f"(Q: {_efmt(q_min)} - {_efmt(q_max)}, {len(q_fit)} pts)"
            )

            self.graph_window.show_success_message(
                f"Local Porod fit completed for Level {level}! "
                f"B = {_efmt(fitted_b)}, P = {_efmt(fitted_p)} | "
                f"Q: {_efmt(q_min)} - {_efmt(q_max)} ({len(q_fit)} pts) | "
                f"Limits updated automatically."
            )

        except Exception as e:
            self.graph_window.show_error_message(f"Error during local Porod fit: {str(e)}")
            self.status_label.setText("Fit failed")
            log.exception("Error traceback")

    # Per-level overlay colours, matching the level tab colours
    # (Level 1 red, 2 green, 3 blue, 4 orange, 5 purple).
    LEVEL_COLORS = [
        (211, 47, 47), (56, 142, 60), (25, 118, 210),
        (245, 124, 0), (123, 31, 162),
    ]

    def on_level_tab_changed(self, _index):
        """Redraw so the selected-level overlay tracks the active level tab."""
        if self.display_local_check.isChecked() and self.data is not None:
            self.graph_unified()

    def _plot_selected_level_overlay(self):
        """Overlay the currently-selected level's pure model contribution on the
        main (I–Q) and Porod plots.

        Used when 'Show selected level?' is checked.  The curve is the level's
        own scattering only (``calculate_level_intensity`` — no background), so
        the user can see how each level sits under the full model.  When slit
        smearing is active the level curve is smeared too, so it sits correctly
        under the (smeared) model and data rather than showing an ideal curve
        the smeared data never follows.
        """
        if self.data is None:
            return
        num_levels = self.num_levels_spin.value()
        idx = self.level_tabs.currentIndex()
        if idx < 0 or idx >= num_levels:
            return  # selected tab is a disabled/unused level

        q = np.asarray(self.data['Q'], dtype=float)
        try:
            prev_Rg = self.model.levels[idx - 1].Rg if idx > 0 else 0.0
            self._sync_smearing_to_model()
            smearer = self.model._get_smearer(q)
            if smearer is not None:
                lvl_I = smearer.smear_model(
                    lambda qq: self.model.calculate_level_intensity(qq, idx, prev_Rg)
                )
            else:
                lvl_I = self.model.calculate_level_intensity(q, idx, prev_Rg)
        except Exception:
            return

        lvl_I = np.asarray(lvl_I, dtype=float)
        valid = (q > 0) & (lvl_I > 0) & np.isfinite(q) & np.isfinite(lvl_I)
        if not np.any(valid):
            return

        color = self.LEVEL_COLORS[idx % len(self.LEVEL_COLORS)]
        pen = pg.mkPen(color=color, width=2, style=Qt.PenStyle.DashLine)
        name = f'Level {idx + 1}'

        self.graph_window.main_plot.plot(q[valid], lvl_I[valid], pen=pen, name=name)

        porod_plot = getattr(self.graph_window, 'porod_plot', None)
        if porod_plot is not None:
            porod_plot.plot(
                q[valid].tolist(),
                (lvl_I[valid] * q[valid] ** 4).tolist(),
                pen=pen, name=name,
            )

    def _draw_background_line(self):
        """Draw a horizontal reference line at the SAS background level on the
        main I–Q plot."""
        try:
            bg_val = float(self.background_value.text() or 0)
            if bg_val > 0:
                bg_line = pg.InfiniteLine(
                    pos=np.log10(bg_val),
                    angle=0,
                    pen=pg.mkPen(color=(150, 75, 0), width=2, style=Qt.PenStyle.DashLine),
                )
                self.graph_window.main_plot.addItem(bg_line)
        except (ValueError, TypeError):
            log.debug("suppressed exception", exc_info=True)

    def _draw_local_fit_overlay(self, kind, q, intensity):
        """Draw a single transient local-fit curve (Guinier or Porod) on both
        plots.  These are always shown right after a between-cursors local fit
        and are wiped on the next graph redraw (they are inherently temporary).

        kind: 'guinier' (green dashed) or 'porod' (green dotted).
        """
        local_fit_color = (0, 180, 0)  # green, distinct from data (blue) / full fit (red)
        style = Qt.PenStyle.DashLine if kind == 'guinier' else Qt.PenStyle.DotLine
        pen = pg.mkPen(color=local_fit_color, width=2, style=style)
        label = f'Local {kind} fit'

        q_arr = np.asarray(q, dtype=float)
        i_arr = np.asarray(intensity, dtype=float)
        valid = (q_arr > 0) & (i_arr > 0) & np.isfinite(q_arr) & np.isfinite(i_arr)
        if not np.any(valid):
            return

        self.graph_window.main_plot.plot(
            q_arr[valid], i_arr[valid], pen=pen, name=label
        )
        porod_plot = getattr(self.graph_window, 'porod_plot', None)
        if porod_plot is not None:
            porod_plot.plot(
                q_arr[valid].tolist(),
                (i_arr[valid] * q_arr[valid] ** 4).tolist(),
                pen=pen, name=label,
            )

    def clear_local_fits(self):
        """Back-compat no-op: local fits are now transient (drawn once after a
        local fit, wiped on the next redraw) rather than stored."""
        pass

    # STATE MANAGEMENT METHODS

    def _collect_state(self) -> Dict:
        """Get current GUI state for saving.

        Written in the **core** dialect: each level is
        :meth:`UnifiedLevel.to_dict`, the same shape the other five tools
        embed, rather than the panel's older ``{"value", "fit", "low_limit",
        "high_limit"}`` blocks. The panel vocabulary is still read — by
        :meth:`_apply_state`, for every state file and ``.h5`` a user already
        has — but it is no longer written. See ``planning/config-dialects/``
        §4 rule 3.
        """
        state = {
            'schema_version': UNIFIED_STATE_SCHEMA_VERSION,
            'num_levels': self.num_levels_spin.value(),
            # All five levels, not just the active ones, so switching the
            # level count does not discard the settings of the ones hidden.
            'levels': [
                UnifiedLevel.from_panel_params(
                    self.level_widgets[i].get_parameters()).to_dict()
                for i in range(5)
            ],
            'background': float(self.background_value.text() or 0),
            'fit_background': self.fit_background_check.isChecked(),
            'cursor_left': self.graph_window.cursor_left,
            'cursor_right': self.graph_window.cursor_right,
            'update_auto': self.update_auto_check.isChecked(),
            'display_local': self.display_local_check.isChecked(),
            'no_limits': self.no_limits_check.isChecked(),
            # Slit smearing (canonical keys — see slit-smearing plan §5.1).
            'use_slit_smearing': (bool(self.slit_smear_check.isChecked())
                                  if hasattr(self, 'slit_smear_check') else False),
            'slit_length': float(getattr(self, '_slit_length', 0.0) or 0.0),
            'load_slit_smeared': self.slit_state_keys()['load_slit_smeared'],
        }
        return state

    def _apply_state(self, state: Dict):
        """Apply a saved state to the GUI, in either dialect.

        Every state file and every saved ``.h5`` a user already has speaks
        the panel dialect; everything written from now on speaks the core
        one. Both are read, told apart by shape, and translated in exactly
        one place — :func:`pyirena.core.tool_config.unified_level_from_config`
        — rather than by a second copy of the mapping here.
        """
        # Set number of levels
        self.num_levels_spin.setValue(state.get('num_levels', 1))

        # Background: a bare number (core) or a {'value', 'fit'} block (panel).
        from pyirena.gui.fmt_utils import eng_fmt_edit
        bg = state.get('background', {})
        if isinstance(bg, dict):
            bg_value, bg_fit = bg.get('value', 1e-6), bg.get('fit', False)
        else:
            bg_value = 1e-6 if bg is None else bg
            bg_fit = state.get('fit_background', False)
        self.background_value.setText(eng_fmt_edit(bg_value, sig=3))
        self.fit_background_check.setChecked(bool(bg_fit))

        # Set checkboxes
        self.update_auto_check.setChecked(state.get('update_auto', False))
        self.display_local_check.setChecked(state.get('display_local', False))
        self.no_limits_check.setChecked(state.get('no_limits', False))

        # Slit smearing: restore length + on/off (guard against reentrant
        # reload — apply_state must not trigger a file reload).
        if hasattr(self, 'slit_smear_check'):
            self._apply_slit_state(state)
            self._sync_smearing_to_model()

        # Set cursor positions. With data loaded, move the drawn cursors too:
        # the fit uses this range, and it must be the one on screen (#32).
        if state.get('cursor_left') is not None:
            self.graph_window.cursor_left = state['cursor_left']
        if state.get('cursor_right') is not None:
            self.graph_window.cursor_right = state['cursor_right']
        g = self.graph_window
        if (getattr(self, 'data', None) is not None
                and g.cursor_left_line is not None and g.cursor_right_line is not None
                and g.cursor_left is not None and g.cursor_right is not None):
            # Only the drawn lines move (clamped to this data); the saved
            # values stay as they are, so a setup restored before the next
            # file loads is applied to that file unchanged.
            from pyirena.gui.q_range_ui import clamp_q_range
            rng = clamp_q_range(g.cursor_left, g.cursor_right, self.data['Q'])
            if rng is not None:
                g._cursor_updating = True
                try:
                    g.cursor_left_line.setValue(np.log10(rng[0]))
                    g.cursor_right_line.setValue(np.log10(rng[1]))
                finally:
                    g._cursor_updating = False
                if hasattr(self, 'q_range_fields'):
                    self.q_range_fields.refresh()

        # Set level parameters
        for i, level_state in enumerate(state.get('levels', [])[:5]):
            level_widget = self.level_widgets[i]
            level_widget.set_parameters(_level_state_to_panel_params(level_state))
            level_widget.update_feasibility_status()

    def get_current_state(self) -> Dict:
        """Public alias of :meth:`_collect_state`.

        Kept because this name is the documented shape of the embedded
        ``_pyirena_config`` setup state (see ``pyirena/io/setup_config.py`` and
        the api/control layer), and AI-agent scripts call it directly.
        """
        return self._collect_state()

    def apply_state(self, state: Dict) -> None:
        """Public alias of :meth:`_apply_state` — see :meth:`get_current_state`."""
        self._apply_state(state)

    def load_state(self):
        """Load state from state manager."""
        state = self.state_manager.get('unified_fit')
        if state:
            self._apply_state(state)
            log.info("Loaded saved state")

    def save_state(self):
        """Save current state."""
        state = self._collect_state()
        self.state_manager.update('unified_fit', state)
        if self.state_manager.save():
            QMessageBox.information(self, "State Saved", "Current state has been saved successfully!")
            self.status_label.setText("State saved")
        else:
            QMessageBox.warning(self, "Save Failed", "Failed to save state")

    def _load_setup_from_file(self):
        """Restore the full Unified Fit setup from a NXcanSAS file.

        Reads the ``_pyirena_config`` attribute embedded by
        :func:`pyirena.io.nxcansas_unified.save_unified_fit_results` (or by
        the pyirena-ai agent's save_fit call) and replays it through
        :meth:`apply_state` so every control matches what was stored.
        """
        from pyirena.gui.setup_loader import prompt_and_load_setup
        # Prefer the currently loaded data file's folder; otherwise home.
        if self.data is not None and self.data.get('filepath'):
            default_folder = str(Path(self.data['filepath']).parent)
            suggested = str(self.data['filepath'])
        else:
            default_folder = str(Path.home())
            suggested = None

        prompt_and_load_setup(
            parent=self,
            tool="unified_fit",
            default_folder=default_folder,
            apply_state=self._apply_state,
            on_status=lambda msg: self.status_label.setText(msg),
            suggested_path=suggested,
        )

    def copy_swap_level(self, source_level: int):
        """Copy or swap all parameters between source level and a chosen target level."""
        num_levels = self.num_levels_spin.value()

        # Build list of valid target levels (all active levels except the source)
        target_options = [l for l in range(1, num_levels + 1) if l != source_level]
        if not target_options:
            self.graph_window.show_error_message(
                "Only one level active — nothing to copy/swap."
            )
            return

        # --- Dialog ---
        dialog = QDialog(self)
        dialog.setWindowTitle(f"Copy / Swap Level {source_level}")
        dialog.setModal(True)
        dlg_layout = QVBoxLayout(dialog)
        dlg_layout.setSpacing(12)

        # Target level selector
        target_row = QHBoxLayout()
        target_row.addWidget(QLabel("Target level:"))
        target_combo = QComboBox()
        for l in target_options:
            target_combo.addItem(f"Level {l}", l)
        target_row.addWidget(target_combo)
        target_row.addStretch()
        dlg_layout.addLayout(target_row)

        # Copy vs Swap radio buttons
        copy_radio = QRadioButton(
            f"Copy  —  source Level {source_level} → target level\n"
            f"(target gets same parameters as source; source unchanged)"
        )
        swap_radio = QRadioButton(
            f"Swap  —  exchange parameters between Level {source_level} and target level"
        )
        copy_radio.setChecked(True)
        dlg_layout.addWidget(copy_radio)
        dlg_layout.addWidget(swap_radio)

        # OK / Cancel buttons
        btn_row = QHBoxLayout()
        ok_btn = QPushButton("OK")
        ok_btn.setDefault(True)
        cancel_btn = QPushButton("Cancel")
        btn_row.addStretch()
        btn_row.addWidget(ok_btn)
        btn_row.addWidget(cancel_btn)
        dlg_layout.addLayout(btn_row)

        ok_btn.clicked.connect(dialog.accept)
        cancel_btn.clicked.connect(dialog.reject)

        if dialog.exec() != QDialog.DialogCode.Accepted:
            return

        target_level = target_combo.currentData()
        do_swap = swap_radio.isChecked()

        src_widget = self.level_widgets[source_level - 1]
        tgt_widget = self.level_widgets[target_level - 1]

        src_params = src_widget.get_parameters()
        tgt_params = tgt_widget.get_parameters()

        # Apply: always write source params to target
        tgt_widget.set_parameters(src_params)
        if do_swap:
            # Also write original target params to source
            src_widget.set_parameters(tgt_params)

        action = "Swapped" if do_swap else "Copied"
        msg = (
            f"{action} parameters between Level {source_level} "
            f"and Level {target_level}"
        )
        self.status_label.setText(msg)
        self.graph_window.show_success_message(msg)
        self.on_parameter_changed()

    def fix_all_limits(self):
        """Fix fitting limits for all levels based on current parameter values."""
        num_levels = self.num_levels_spin.value()
        for i in range(num_levels):
            self.level_widgets[i].fix_limits()
        self.status_label.setText(f"Fixed limits for {num_levels} level(s)")

    def sync_rgcutoff_links(self):
        """
        Sync RgCutoff values based on Link RgCutoff checkboxes.
        For each level with Link RgCutoff checked, set RgCutoff to Rg of previous level.
        """
        num_levels = self.num_levels_spin.value()
        for i in range(1, num_levels):  # Start from level 2 (index 1)
            level_widget = self.level_widgets[i]
            # Check if this level has the link checkbox and if it's checked
            if level_widget.link_rgco_check and level_widget.link_rgco_check.isChecked():
                # Get Rg from previous level (i-1)
                prev_rg = float(self.level_widgets[i-1].rg_value.text() or 0)
                # Set current level's RgCutoff to previous level's Rg
                level_widget.rg_cutoff.setText(level_widget._format_value(prev_rg))

    def backup_parameters(self):
        """Backup current parameters before fitting."""
        self.parameter_backup = {
            'num_levels': self.num_levels_spin.value(),
            'background': float(self.background_value.text() or 0),
            'levels': []
        }

        # Backup all level parameters
        for i in range(5):
            params = self.level_widgets[i].get_parameters()
            self.parameter_backup['levels'].append(params.copy())

        self.status_label.setText("Parameters backed up before fitting")

    def revert_to_backup(self):
        """Restore parameters from backup and recalculate the model."""
        if self.parameter_backup is None:
            QMessageBox.warning(
                self,
                "No Backup",
                "No parameter backup available. Run a fit first to create a backup."
            )
            return

        if self.data is None:
            QMessageBox.warning(self, "No Data", "Please load data first.")
            return

        try:
            # Restore number of levels
            self.num_levels_spin.setValue(self.parameter_backup['num_levels'])

            # Restore background
            from pyirena.gui.fmt_utils import eng_fmt_edit
            self.background_value.setText(eng_fmt_edit(self.parameter_backup['background'], sig=3))

            # Restore all level parameters
            for i in range(5):
                if i < len(self.parameter_backup['levels']):
                    self.level_widgets[i].set_parameters(self.parameter_backup['levels'][i])

            # Recalculate the model with restored parameters
            num_levels = self.parameter_backup['num_levels']
            levels = []

            for i in range(num_levels):
                params = self.parameter_backup['levels'][i]
                level = UnifiedLevel.from_panel_params(
                    params, with_links=False, with_fit_flags=False)
                levels.append(level)

            # Update model
            self.model.num_levels = num_levels
            self.model.levels = levels
            self.model.background = self.parameter_backup['background']

            # Recalculate
            intensity_calc = self._model_curve(self.data['Q'])

            # Re-plot
            self.graph_window.init_plots()
            self.graph_window.plot_data(
                self.data['Q'],
                self.data['Intensity'],
                self.data.get('Error'),
                self.data['label']
            )
            self.graph_window.plot_fit(self.data['Q'], intensity_calc, 'Restored Model')

            # Residuals
            if self.data.get('Error') is not None:
                residuals = (self.data['Intensity'] - intensity_calc) / self._residual_sigma()
            else:
                residuals = (self.data['Intensity'] - intensity_calc) / self.data['Intensity']

            self.graph_window.plot_residuals(self.data['Q'], residuals)
            self.status_label.setText("Reverted to pre-fit parameters")

        except Exception as e:
            QMessageBox.critical(self, "Revert Error", f"Error reverting to backup:\n{str(e)}")
            log.exception("Error traceback")

    def reset_to_defaults(self):
        """Reset all parameters to defaults."""
        reply = QMessageBox.question(
            self,
            "Reset to Defaults",
            "Are you sure you want to reset all parameters to their default values?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No
        )

        if reply == QMessageBox.StandardButton.Yes:
            self.state_manager.reset('unified_fit')
            self.load_state()
            QMessageBox.information(self, "Reset Complete", "All parameters reset to defaults")
            self.status_label.setText("Reset to defaults")

    def analyze_results(self):
        """Monte Carlo uncertainty analysis on Gaussian-randomised data.

        Runs on a worker thread with progress; clicking the button again
        cancels, keeping the refits that finished.
        """
        if self._jobs.busy:
            self._jobs.cancel()
            return
        if self.data is None:
            self.graph_window.show_error_message("No data loaded.")
            return
        if not hasattr(self, 'fit_result') or self.fit_result is None:
            self.graph_window.show_error_message(
                "No fit result available. Run Fit first, then Analyze Results."
            )
            return
        N_RUNS = self.n_runs_spin.value()
        num_levels = self.num_levels_spin.value()
        no_limits = self.no_limits_check.isChecked()

        # Refit exactly the model Fit uses (run_fit): same fit flags and
        # limits, links ON, and the slit smearing of the loaded data. Until
        # 1.2.1 this refit dropped the links and the slit smearing, so smeared
        # data got pinhole refits and the error bars described another model.
        self.sync_rgcutoff_links()
        self._sync_smearing_to_model()
        mc_model = UnifiedFitModel(num_levels=num_levels)
        mc_model.levels = [
            UnifiedLevel.from_panel_params(
                self.level_widgets[i].get_parameters(), with_limits=not no_limits)
            for i in range(num_levels)
        ]
        mc_model.background = float(self.background_value.text() or 0)
        mc_model.fit_background = self.fit_background_check.isChecked()
        mc_model.use_slit_smearing = self.model.use_slit_smearing
        mc_model.slit_length = self.model.slit_length

        # Apply cursor Q range
        Q = self.data['Q']
        cursor_range = self.graph_window.get_cursor_range()
        if cursor_range is not None:
            q_min, q_max = cursor_range
            mask = (Q >= q_min) & (Q <= q_max)
        else:
            mask = np.ones(len(Q), dtype=bool)
        from pyirena.core.fit_data import prepare_fit_arrays
        from pyirena.state.state_manager import text_import_settings
        prep = prepare_fit_arrays(
            Q, self.data['Intensity'], self.data.get('Error'),
            text_import_settings(self.state_manager)["error_fraction"], base_mask=mask)
        q_mc, I_mc, err_mc = prep.q, prep.intensity, prep.error
        # No measured uncertainties: perturb with I × the Data Selector's
        # "Generated uncertainty fraction" (the user's σ); refits keep the
        # main fit's weighting.
        from pyirena.state.state_manager import generated_noise_sigma
        noise = generated_noise_sigma(I_mc, err_mc, self.state_manager)

        def job(progress_cb, cancel_cb):
            return mc_model.calculate_uncertainty_mc(
                q_mc, I_mc, err_mc, n_runs=N_RUNS, noise_sigma=noise,
                progress_cb=progress_cb, cancel_cb=cancel_cb)

        def progress(n_done, n_runs):
            self.status_label.setText(f"Monte Carlo: run {n_done}/{n_runs} …")

        self.status_label.setText(f"Monte Carlo: 0/{N_RUNS} …")
        self._jobs.start(job, lambda mc: self._finish_mc(mc, num_levels, N_RUNS),
                         on_error=lambda m: self.graph_window.show_error_message(
                             f"Monte Carlo failed: {m}"),
                         on_progress=progress, button=self.analyze_results_button,
                         cancellable=True, busy_text="Cancel MC")

    def _finish_mc(self, mc, num_levels, N_RUNS):
        """Store a finished (or cancelled) Monte-Carlo run (GUI thread)."""
        cancelled = self._jobs.cancelled
        self.fit_uncertainties = self._empty_uncertainties()
        n_success = mc['n_ok']
        if mc['available']:
            unc = mc['uncertainties']
            self.fit_uncertainties['background'] = unc['background']
            for i in range(num_levels):
                self.fit_uncertainties['levels'][i].update(unc['levels'][i])

        # --- Restore original model and replot ---
        self.graph_unified()

        if not mc['available']:
            self.status_label.setText(f"MC analysis: {n_success}/{N_RUNS} runs OK")
            self.graph_window.show_error_message(
                f"Monte Carlo uncertainties not computed: {mc['reason']}.")
            return

        what = (f"cancelled after {mc.get('n_done', n_success)} of {N_RUNS} runs, "
                f"{n_success} successful" if cancelled
                else f"{n_success}/{N_RUNS} successful runs")
        if mc.get('sigma_source') == 'generated':
            what += " (σ = I × generated-uncertainty fraction; data have no uncertainties)"
        msg = (f"Monte Carlo analysis complete: {what}. "
               f"Uncertainties updated — click 'Results to graphs' to display.")
        self.status_label.setText(
            f"MC analysis: {n_success}/{N_RUNS} runs OK"
        )
        self.graph_window.show_success_message(msg)

    def display_results_on_graph(self):
        """Display formatted text boxes with results for each level on the graph.

        If Monte Carlo uncertainties are available (from Analyze Results), each
        fitted parameter is shown as  value ± std_dev.
        """
        from pyirena.gui.fmt_utils import eng_fmt

        def _fmt(val, err=0.0, fmt='e'):
            """Format a value with optional ±uncertainty."""
            v_str = eng_fmt(val, sig=4)
            if err > 0.0:
                return f"{v_str} ± {eng_fmt(err, sig=3)}"
            return v_str

        try:
            if self.data is None:
                self.graph_window.show_error_message("No data loaded. Please load data first.")
                return

            self.graph_window.clear_result_text_annotations()

            view_range = self.graph_window.main_plot.viewRange()

            num_levels = self.num_levels_spin.value()
            q = self.data['Q']
            intensity = self.data['Intensity']

            unc = self.fit_uncertainties  # may be all-zeros if MC not run

            for i in range(num_levels):
                params = self.level_widgets[i].get_parameters()
                ud = unc['levels'][i]
                level_num = i + 1

                # Attach annotation near Q = 2/Rg for each level
                Rg = params['Rg']
                target_q = (2.0 / Rg) if (0 < Rg < 1e9) else q[0]
                q_index = np.argmin(np.abs(q - np.clip(target_q, q[0], q[-1])))
                q_pos = q[q_index]
                y_pos = intensity[q_index]

                text_lines = [f"Level {level_num}:"]
                text_lines.append(f"G  = {_fmt(params['G'],  ud['G'])}")
                text_lines.append(f"Rg = {_fmt(params['Rg'], ud['Rg'])}")
                text_lines.append(f"B  = {_fmt(params['B'],  ud['B'])}")
                text_lines.append(f"P  = {_fmt(params['P'],  ud['P'], fmt='f')}")

                if params['RgCutoff'] > 0.01:
                    text_lines.append(f"RgCO = {eng_fmt(params['RgCutoff'])}")

                if params['correlated']:
                    text_lines.append(f"ETA  = {_fmt(params['ETA'],  ud['ETA'])}")
                    text_lines.append(f"PACK = {_fmt(params['PACK'], ud['PACK'], fmt='f')}")

                self.graph_window.add_result_text_annotation(
                    q_pos, y_pos, "\n".join(text_lines), color='black'
                )

            # Restore view so text items don't force a re-zoom
            self.graph_window.main_plot.setRange(
                xRange=view_range[0], yRange=view_range[1], padding=0
            )

            has_unc = any(
                self.fit_uncertainties['levels'][i]['Rg'] > 0
                for i in range(num_levels)
            )
            suffix = " (with MC uncertainties)" if has_unc else ""
            self.status_label.setText(
                f"Displayed results for {num_levels} level(s) on graph{suffix}"
            )

        except Exception as e:
            log.exception("Error traceback")
            self.graph_window.show_error_message(f"Error displaying results: {str(e)}")

    def _fit_is_current(self) -> bool:
        """A fit result exists and no fit setting changed since (#27)."""
        return (getattr(self, 'fit_result', None) is not None
                and getattr(self, '_fit_stamp', None) is not None
                and not self._fit_edits_since_fit())

    def _collect_level_dicts(self) -> list:
        """Per-level parameter dicts in the shape saved to (and loaded from) HDF5.

        Shared by the HDF5 save and the text report so the two can never
        disagree about what a level contains.  ``Sv`` and ``Invariant`` are read
        from the display fields, which is where they are computed; they are
        omitted rather than guessed when unavailable.
        """
        current = self._fit_is_current()
        levels = []
        for i in range(self.num_levels_spin.value()):
            params = self.level_widgets[i].get_parameters()

            def _display_value(text):
                try:
                    return float(text) if text not in ('N/A', 'Error', '0') else None
                except (TypeError, ValueError):
                    return None

            level_dict = {
                'G': params['G'],
                'Rg': params['Rg'],
                'B': params['B'],
                'P': params['P'],
                'RgCutoff': params['RgCutoff'],
                'ETA': params['ETA'],
                'PACK': params['PACK'],
                'correlated': params['correlated'],
            }
            sv_val = _display_value(self.level_widgets[i].sv_value.text())
            if sv_val is not None:
                level_dict['Sv'] = sv_val
            inv_val = _display_value(self.level_widgets[i].invariant_value.text())
            if inv_val is not None:
                level_dict['Invariant'] = inv_val
            if current and i < len(self.model.levels):
                # The fitted values at full precision rather than the
                # 3-digit text of the fields; Sv and Invariant recomputed from
                # them (review #27). Same mapping batch and the API use.
                from pyirena.io.nxcansas_unified import unified_level_result_fields
                level_dict.pop('Sv', None)
                level_dict.pop('Invariant', None)
                level_dict.update(unified_level_result_fields(self.model.levels[i]))

            # Monte-Carlo 1σ uncertainties, when a run has produced them.
            level_errs = ((self.fit_uncertainties or {}).get('levels') or [])
            if i < len(level_errs):
                for key, err in (level_errs[i] or {}).items():
                    if err:
                        level_dict[f'{key}_err'] = err

            levels.append(level_dict)
        return levels

    def _data_info_for_report(self) -> Optional[dict]:
        """Q/I/error arrays for the report's data-summary section."""
        if not self.data:
            return None
        return {
            'Q': self.data['Q'],
            'I': self.data['Intensity'],
            'I_error': self.data.get('Error'),
        }

    def results_for_report(self) -> dict:
        """Current fit in the dict shape :mod:`pyirena.core.reporting` takes.

        Built by :func:`pyirena.core.unified.result_to_report_dict`, the one
        definition the control API uses too, from the data on screen and the
        panel's level dicts (which carry Sv and the invariant).
        """
        from pyirena.core.unified import result_to_report_dict

        d = self.data or {}
        # On model data the report describes the calculated model, as Store
        # writes it (a fit to the I = 1 placeholder means nothing).
        fitted = not d.get('is_model_data', False)
        return result_to_report_dict(
            self.model, getattr(self, 'fit_result', None) if fitted else None,
            q=d.get('Q'), intensity=d.get('Intensity'), error=d.get('Error'),
            levels=self._collect_level_dicts(),
            background=float(self.background_value.text() or 0),
            fit_quality=getattr(self, '_last_quality_metrics', None) if fitted else None)

    def store_results_to_file(self):
        """Store Unified Fit results to NXcanSAS HDF5 file."""
        from pyirena.io.nxcansas_unified import (
            create_nxcansas_file,
            get_output_filepath,
            save_unified_fit_results,
        )

        if self.data is None:
            self.graph_window.show_error_message("No data loaded. Please load data first.")
            return False

        # A calculated model (no fit) is stored on a model-data template, or
        # with no fit after the user agrees: result_kind "calculated", χ² NaN,
        # no MC uncertainties or fit quality (pyirena.io.result_kind).
        is_model_data = bool(self.data.get('is_model_data', False))
        have_fit_result = getattr(self, 'fit_result', None) is not None
        calculated = is_model_data or not have_fit_result
        if calculated and not is_model_data:
            if self.series_run_active():
                # Never ask during a Series run (the walker only stores after a
                # successful fit, so this is a failure to report, not a choice).
                self._tell_user("No Fit Results", "No fit result to store.")
                return False
            source = self.data.get('filepath')
            target = (get_output_filepath(Path(source), self.data.get('is_nxcansas', False))
                      if source else None)
            if not self._ask_store_calculated_model(target, 'unified_fit_results'):
                return False
        if calculated:
            self.graph_unified()  # model from the fields as typed
        elif self._store_blocked_by_edits():
            return False

        try:
            # Get source filepath
            source_path = self.data.get('filepath')
            is_nxcansas = self.data.get('is_nxcansas', False)

            if source_path is None:
                # No source file - must ask user where to save
                self.graph_window.show_error_message(
                    "Cannot determine output file. Please load data from a file first."
                )
                return False

            # Automatically determine output path
            # For NXcanSAS: use same file
            # For others (.dat, .txt, non-NXcanSAS .h5): create {name}_NX.h5
            output_path = get_output_filepath(Path(source_path), is_nxcansas)

            # Gather parameters
            num_levels = self.num_levels_spin.value()
            levels = self._collect_level_dicts()   # writer drops *_err if calculated

            background = float(self.background_value.text() or 0)
            if not calculated and self._fit_is_current():
                # Full precision, not the 3 digits the field shows (#27).
                background = float(self.model.background)

            chi_squared = (np.nan if calculated
                           else self.fit_result.get('chi_squared', np.nan))

            # Calculate model intensity.  When slit smearing is active the
            # stored intensity_model is the SMEARED curve (matches the data);
            # the ideal (pinhole) model is saved alongside as *_ideal.
            self._sync_smearing_to_model()
            slit_length = float(self.model.slit_length) if self.model.use_slit_smearing else 0.0
            intensity_model_ideal = None
            if slit_length > 0:
                intensity_model = self.model.calculate_intensity_smeared(self.data['Q'])
                intensity_model_ideal = self.model.calculate_intensity(self.data['Q'])
            else:
                intensity_model = self.model.calculate_intensity(self.data['Q'])

            # Residuals with the fit's weighting (σ ≤ 0 repaired as for the
            # fit; unscaled without errors, which is what unit weights mean).
            from pyirena.core.fit_data import fit_residuals
            from pyirena.state.state_manager import text_import_settings
            residuals = fit_residuals(
                self.data['Intensity'], intensity_model, self.data.get('Error'),
                text_import_settings(self.state_manager)["error_fraction"])
            # Fit quality as the fit scored it: fitted points only, the
            # optimiser's parameter count.
            have_fit = (not calculated and bool(self.fit_result)
                        and self.model.q_data is not None)
            fit_quality = self.model.fit_quality() if have_fit else None
            fit_q_range = ((float(np.min(self.model.q_data)), float(np.max(self.model.q_data)))
                           if have_fit else None)

            # If creating new file, create basic NXcanSAS structure first
            if not is_nxcansas and not output_path.exists():
                # Remove extension from sample name
                label = self.data.get('label', 'data')
                sample_name = Path(label).stem  # Remove extension

                create_nxcansas_file(
                    output_path,
                    self.data['Q'],
                    self.data['Intensity'],
                    self.data.get('Error'),
                    sample_name=sample_name
                )

            # Save Unified Fit results, embedding the full GUI state so the
            # panel can later restore every control from this file.
            try:
                setup_state = self._collect_state()
            except Exception:
                setup_state = None

            save_unified_fit_results(
                filepath=output_path,
                q=self.data['Q'],
                intensity_data=self.data['Intensity'],
                intensity_model=intensity_model,
                residuals=residuals,
                levels=levels,
                background=background,
                chi_squared=chi_squared,
                num_levels=num_levels,
                error=self.data.get('Error'),
                uncertainties=self.fit_uncertainties,   # dropped if calculated
                setup_state=setup_state,
                slit_length=slit_length,
                intensity_model_ideal=intensity_model_ideal,
                fit_quality=fit_quality,
                fit_q_range=fit_q_range,
                result_kind=RESULT_KIND_CALCULATED if calculated else RESULT_KIND_FITTED,
            )

            what = ("Calculated Unified model (not fitted)" if calculated
                    else "Unified Fit results")
            self.status_label.setText(f"Saved results to {output_path.name}")
            self.graph_window.show_success_message(f"{what} saved to: {output_path}")
            return True

        except OSError as e:
            # errno 35 / errno 11 = resource temporarily unavailable (file locked)
            if e.errno in (11, 35):
                self.graph_window.show_error_message(
                    f"Cannot write to file — it is locked by another application "
                    f"(e.g. HDFView or another Python process).\n"
                    f"Close the file in the other tool and try again.\n"
                    f"File: {output_path if 'output_path' in dir() else 'unknown'}"
                )
            else:
                self.graph_window.show_error_message(f"Error saving results: {str(e)}")
            log.exception("Error traceback")
        except Exception as e:
            self.graph_window.show_error_message(f"Error saving results: {str(e)}")
            log.exception("Error traceback")
        return False

    def _get_data_folder(self) -> str:
        """Return the folder of the currently loaded data file, or cwd."""
        if self.data is not None:
            fp = self.data.get('filepath')
            if fp:
                return str(Path(fp).parent)
        return str(Path.cwd())

    def export_parameters(self):
        """Export current Unified Fit configuration to a pyIrena JSON config file."""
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
            "Export pyIrena Configuration",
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

            # Reject files that are not pyIrena config files
            if '_pyirena_config' not in config:
                QMessageBox.warning(
                    self,
                    "Not a pyIrena File",
                    f"The selected file is not a pyIrena configuration file:\n{file_path}\n\n"
                    "Choose a different file or enter a new filename."
                )
                return

            # Confirm update of existing Unified Fit section
            if 'unified_fit' in config:
                reply = QMessageBox.question(
                    self,
                    "Update Unified Fit Section?",
                    f"This file already has a Unified Fit section. Only that section will be "
                    f"updated — all other tool settings in this file are preserved.\n\n"
                    f"{file_path}",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.Yes,
                )
                if reply != QMessageBox.StandardButton.Yes:
                    return

        # Build / update the config envelope
        now = datetime.datetime.now().isoformat(timespec='seconds')
        if '_pyirena_config' not in config:
            config['_pyirena_config'] = {
                'file_type': 'pyIrena Configuration File',
                'version': _version,
                'created': now,
            }
        config['_pyirena_config']['modified'] = now
        config['_pyirena_config']['written_by'] = f"pyIrena {_version}"

        # Collect full Unified Fit state and write it into the config
        self.state_manager.update('unified_fit', self._collect_state())
        # View state (a remembered folder, a tab index) is kept in the
        # StateManager but never written into a shared config file.
        config['unified_fit'] = without_view_state(
            self.state_manager.get('unified_fit'))

        try:
            with open(file_path, 'w', encoding='utf-8') as f:
                json.dump(config, f, indent=2)
        except Exception as e:
            QMessageBox.warning(self, "Export Failed", f"Could not write file:\n{e}")
            return

        msg = f"Configuration saved to: {file_path.name}"
        self.status_label.setText(msg)
        self.graph_window.show_success_message(msg)

    def import_parameters(self):
        """Import Unified Fit configuration from a pyIrena JSON config file."""
        import json

        default_dir = self._get_data_folder()

        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Import pyIrena Configuration",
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

        if 'unified_fit' not in config:
            QMessageBox.warning(
                self,
                "No Unified Fit Parameters",
                f"The file does not contain a Unified Fit parameter group:\n{file_path}"
            )
            return

        unified_state = config['unified_fit']
        self.state_manager.update('unified_fit', unified_state)
        self._apply_state(unified_state)

        written_by = config['_pyirena_config'].get('written_by', 'unknown version')
        msg = f"Unified Fit parameters loaded from: {file_path.name}  (written by {written_by})"
        self.status_label.setText(f"Loaded config: {file_path.name}")
        self.graph_window.show_success_message(msg)

    def _open_ai_config(self):
        """Open the AI advisor configuration dialog."""
        if not _AI_ADVISOR_AVAILABLE:
            return
        dlg = AiAdvisorConfigDialog(self.state_manager, parent=self)
        dlg.exec()

    def closeEvent(self, event):
        """Handle window close - auto-save state."""
        self._jobs.shutdown()
        state = self._collect_state()
        self.state_manager.update('unified_fit', state)
        self.state_manager.save()
        event.accept()


def main():
    """Main entry point."""
    app = QApplication(sys.argv)
    apply_theme(app)

    window = UnifiedFitPanel()

    # Test data
    q = np.logspace(-3, 0, 100)
    intensity = 1e10 * np.exp(-(q * 100)**2 / 3) + 1e6 * q**-4
    error = 0.05 * intensity
    window.set_data(q, intensity, error, "Test Data")

    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
