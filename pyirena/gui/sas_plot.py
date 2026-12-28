"""
Reusable SAS I(Q) log-log plot utilities for pyIrena.

This module provides a standard set of helpers for creating and populating
pyqtgraph plot items that display I(Q) vs Q data.  Using these helpers
ensures a consistent look-and-feel (colors, error bars, cursors, grid,
labels) and shared features (right-click "Save as JPEG") across ALL
pyIrena panels.

Design notes
------------
* All public helpers work with pyqtgraph ``PlotItem`` objects.
* Data values passed to ``plot_iq_data`` / ``plot_iq_model`` must be in
  **physical (linear) units**.  ``make_sas_plot`` calls
  ``setLogMode(x=True, y=True)`` so pyqtgraph applies the log10 transform
  internally — you never pre-transform the data.
* Cursor positions and ``TextItem`` positions go into the **ViewBox
  coordinate system**, which equals log10(data) when setLogMode is active.
  Use ``get_cursor_q_range()`` to read back cursor positions in linear units.

Quick-start example
-------------------
::

    import pyqtgraph as pg
    from pyirena.gui.sas_plot import (
        make_sas_plot, plot_iq_data, plot_iq_model,
        make_cursors, get_cursor_q_range,
    )

    gl = pg.GraphicsLayoutWidget()
    plot = make_sas_plot(
        gl, row=0, col=0,
        x_label='Q (Å⁻¹)', y_label='I (cm⁻¹)',
        parent_widget=my_widget,
        jpeg_default_name='my_graph',
    )
    plot_iq_data(plot, q, I, dI)
    cursor_a, cursor_b = make_cursors(plot, q.min(), q.max())
    q_min, q_max = get_cursor_q_range(cursor_a, cursor_b)
"""

from __future__ import annotations

import logging

log = logging.getLogger(__name__)


import numpy as np
import pyqtgraph as pg

from pyirena.gui._qt import (
    QFont,
    QInputDialog,
    QMenu,
    QPainterPath,
    QPointF,
    QRectF,
    Qt,
)

# Export lives in one shared module so every plot in pyIrena offers the same
# actions (clipboard, image, curve CSV, Igor ITX).  These names are re-exported
# here because panels — and ``hdf5viewer/export.py`` — import them from
# ``sas_plot``; new code should import from ``pyirena.gui.plot_export``.
from pyirena.gui.plot_export import (  # noqa: F401  (re-exported for callers)
    _itx_folder_cmds,
    attach_plot_export,
    collect_plot_curves,
    copy_plot_to_clipboard,
    save_curves_as_csv,
    save_itx_from_plot,
    save_plot_image,
)

# ===========================================================================
# Style constants — change here to update all tools simultaneously
# ===========================================================================

class SASPlotStyle:
    """Central definition of visual style for all pyIrena SAS plots.

    Edit these class-level constants to change the appearance of every plot
    that uses the ``sas_plot`` helpers.
    """

    # ── Data scatter ──────────────────────────────────────────────────────
    DATA_BRUSH       = pg.mkBrush(44, 62, 80, 200)    # #2c3e50 dark slate
    DATA_SIZE        = 5                               # symbol diameter (px)

    # ── Error bars ────────────────────────────────────────────────────────
    ERROR_PEN        = pg.mkPen((127, 140, 141, 180), width=1)  # #7f8c8d grey
    ERROR_CAP_FRAC   = 0.05    # half-cap width as fraction of Q in log space

    # ── Model / fit line ─────────────────────────────────────────────────
    FIT_PEN          = pg.mkPen(color=(200, 30, 30), width=2)   # red

    # ── Residuals scatter ─────────────────────────────────────────────────
    RESID_BRUSH      = pg.mkBrush(127, 140, 141, 200)           # grey
    RESID_SIZE       = 4

    # ── Cursors ───────────────────────────────────────────────────────────
    CURSOR_A_PEN     = pg.mkPen('#e74c3c', width=2)             # red
    CURSOR_B_PEN     = pg.mkPen('#3498db', width=2)             # blue
    CURSOR_A_COLOR   = '#e74c3c'
    CURSOR_B_COLOR   = '#3498db'

    # ── Annotation text ───────────────────────────────────────────────────
    ANNOT_COLOR      = (40, 40, 40)    # near-black

    # ── Legend ────────────────────────────────────────────────────────────
    LEGEND_TEXT_COLOR = 'k'     # black — visible on the white background used by all tools

    # ── Grid ──────────────────────────────────────────────────────────────
    GRID_ALPHA       = 0.3


# ===========================================================================
# RadiusAxisItem — top axis showing R = π/Q
# ===========================================================================

class RadiusAxisItem(pg.AxisItem):
    """Top axis for I(Q) log-log plots showing feature radius R = π/Q [Å].

    The ViewBox x-coordinates are log10(Q).  This axis selects nice round
    radius values (1, 2, 5, 10, 20, 50, 100, … Å), converts them to
    log10(Q) positions, and labels them.  Labels decrease from left to
    right because R ∝ 1/Q.
    """

    _NICE_MULTIPLIERS = (1, 2, 5)
    _MAX_TICKS = 8  # keep the top axis readable

    def tickValues(self, minVal, maxVal, size):
        import math
        PI = math.pi
        r_min = PI / (10.0 ** maxVal)
        r_max = PI / (10.0 ** minVal)
        if r_min <= 0 or r_max <= 0 or r_min >= r_max:
            return []
        decade_lo = math.floor(math.log10(r_min)) - 1
        decade_hi = math.ceil(math.log10(r_max)) + 1
        positions = []
        for exp in range(int(decade_lo), int(decade_hi) + 1):
            for mult in self._NICE_MULTIPLIERS:
                r = mult * (10.0 ** exp)
                if r_min <= r <= r_max:
                    positions.append(math.log10(PI / r))
        if not positions:
            return []
        # Thin to at most _MAX_TICKS evenly-spaced entries
        if len(positions) > self._MAX_TICKS:
            step = max(1, len(positions) // self._MAX_TICKS)
            positions = positions[::step]
        return [(1.0, positions)]

    def tickStrings(self, values, scale, spacing):
        import math
        PI = math.pi
        strings = []
        for v in values:
            R = PI / (10.0 ** v)
            if R >= 10:
                strings.append(f'{R:.0f}')
            elif R >= 1:
                strings.append(f'{R:.1f}')
            else:
                strings.append(f'{R:.2f}')
        return strings


# ===========================================================================
# DSpacingAxisItem — top axis showing d = 2π/Q for WAXS lin-lin plots
# ===========================================================================

class DSpacingAxisItem(pg.AxisItem):
    """Top axis for WAXS I(Q) lin-lin plots showing d-spacing d = 2π/Q [Å].

    The ViewBox x-coordinates are physical Q [Å⁻¹] (linear scale).
    This axis picks nice round d values (1, 2, 5, 10, 20, 50, … Å),
    converts them to Q = 2π/d positions, and labels them.  Labels
    decrease from left to right because d ∝ 1/Q.
    """

    _NICE_MULTIPLIERS = (1, 2, 5)
    _MAX_TICKS = 8

    def tickValues(self, minVal, maxVal, size):
        import math
        TWO_PI = 2.0 * math.pi
        if minVal <= 0:
            minVal = 1e-9
        d_min = TWO_PI / maxVal   # smallest d visible (at largest Q)
        d_max = TWO_PI / minVal   # largest d visible (at smallest Q)
        if d_min <= 0 or d_max <= 0 or d_min >= d_max:
            return []
        decade_lo = math.floor(math.log10(d_min)) - 1
        decade_hi = math.ceil(math.log10(d_max)) + 1
        positions = []
        for exp in range(int(decade_lo), int(decade_hi) + 1):
            for mult in self._NICE_MULTIPLIERS:
                d = mult * (10.0 ** exp)
                if d_min <= d <= d_max:
                    q_pos = TWO_PI / d
                    if minVal <= q_pos <= maxVal:
                        positions.append(q_pos)
        if not positions:
            return []
        if len(positions) > self._MAX_TICKS:
            step = max(1, len(positions) // self._MAX_TICKS)
            positions = positions[::step]
        return [(1.0, positions)]

    def tickStrings(self, values, scale, spacing):
        import math
        TWO_PI = 2.0 * math.pi
        strings = []
        for v in values:
            if v > 0:
                d = TWO_PI / v
                if d >= 10:
                    strings.append(f'{d:.0f}')
                elif d >= 1:
                    strings.append(f'{d:.1f}')
                else:
                    strings.append(f'{d:.2f}')
            else:
                strings.append('')
        return strings


# ===========================================================================
# _LimitedAxisItem — caps tick-label density on log/linear axes
# ===========================================================================


class _LimitedAxisItem(pg.AxisItem):
    """AxisItem that caps the total number of returned tick values.

    Pyqtgraph's log-mode AxisItem labels every sub-decade value
    (1, 2, 3, …, 9 within each decade) once you zoom in, so ~3 visible
    decades produce ~30 cramped labels.  This subclass subsamples the
    finer tiers returned by ``super().tickValues()`` so the total
    count stays under ``max_ticks`` (default 12), keeping the major
    decade tier intact and stride-thinning minor tiers as needed.
    Works on linear axes too (residual Y).

    Also pins text-space allocation (``autoExpandTextSpace=False``).
    pyqtgraph's default starts every fresh axis at ``tickTextWidth=30``
    and expands once labels are drawn, so a plot rebuilt by
    ``init_plots()`` lands at a slightly different final axis width
    than the previous rebuild — making the central plot area "breathe"
    on every parameter scrub.  Pinning the width and height holds the
    frame stable.  Allocations are sized for typical log labels
    (e.g. "10⁻¹⁰", "0.0001") at 11 pt without clipping.
    """

    _PINNED_TICK_TEXT_WIDTH = 60   # left/right axes (Y label width)
    _PINNED_TICK_TEXT_HEIGHT = 22  # top/bottom axes (X label line height)

    def __init__(self, *args, max_ticks=12, **kwargs):
        super().__init__(*args, **kwargs)
        self.max_ticks = int(max_ticks)
        if self.orientation in ('left', 'right'):
            self.setStyle(
                autoExpandTextSpace=False,
                tickTextWidth=self._PINNED_TICK_TEXT_WIDTH,
            )
        else:
            self.setStyle(
                autoExpandTextSpace=False,
                tickTextHeight=self._PINNED_TICK_TEXT_HEIGHT,
            )

    def tickValues(self, minVal, maxVal, size):
        tiers = super().tickValues(minVal, maxVal, size)
        result = []
        total = 0
        budget = self.max_ticks
        for spacing, values in tiers:
            n = len(values)
            if n == 0:
                result.append((spacing, values))
                continue
            if total + n <= budget:
                result.append((spacing, values))
                total += n
                continue
            remaining = budget - total
            if remaining <= 0:
                break
            stride = max(1, int(np.ceil(n / remaining)))
            kept = list(values[::stride])
            result.append((spacing, kept))
            total += len(kept)
            break
        return result


# ===========================================================================
# _SafeInfiniteLine — prevents PySide6 segfaults on macOS ARM
# ===========================================================================

class _SafeInfiniteLine(pg.InfiniteLine):
    """pg.InfiniteLine subclass that prevents PySide6/Shiboken segfaults.

    On PySide6 6.x running on macOS ARM, if a Python exception escapes a
    ``QGraphicsItem`` virtual-method override (``mouseMoveEvent``,
    ``mouseDragEvent``), Shiboken calls ``PepException_GetArgs()`` on an
    already-invalid pointer and segfaults.  Wrapping those overrides in
    ``try/except`` ensures that no exception can reach the C++→Python
    boundary.

    It also widens the cursor's grab zone.  pyqtgraph derives the clickable
    area from the pen width — ``(_maxMarkerSize + pen.width()/2 + 1)`` pixels
    either side, which for pyIrena's 2-pixel cursors is a band about four
    pixels wide in total.  That is accurate but fiddly to hit, especially on a
    log axis where the two cursors can sit close together.  Widening the
    bounding rectangle widens the hit test without drawing a thicker line,
    because :class:`~pyqtgraph.InfiniteLine` does not override ``shape()`` and
    Qt therefore hit-tests against the bounding rectangle.
    """

    #: Extra grab margin either side of the line, in pixels.  Cursors are added
    #: with ``ignoreBounds=True`` so a wider rectangle cannot affect autoscaling.
    GRAB_MARGIN_PX = 7.0

    def boundingRect(self):
        rect = super().boundingRect()
        try:
            _, ortho = self.pixelVectors(direction=pg.Point(1, 0))
            if ortho is None:
                return rect
            margin = self.GRAB_MARGIN_PX * ortho.y()
            # Local y is across the line for any angle, which is how pyqtgraph
            # builds the rectangle in the first place.
            return rect.adjusted(0, -margin, 0, margin).normalized()
        except Exception:
            return rect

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


# ---------------------------------------------------------------------------
# Defensive monkey-patch for pyqtgraph GraphicsScene.sendDragEvent
# ---------------------------------------------------------------------------
# When a plot is rebuilt (e.g. via GraphicsLayoutWidget.clear()), Qt's
# parent-child cleanup destroys the C++ side of cursor (InfiniteLine) items.
# pyqtgraph's GraphicsScene caches ``lastHoverEvent`` which can still hold
# Python references to those now-deleted items.  When the user later starts
# a drag, ``sendDragEvent`` reads ``acceptedItem.scene()`` on the dead item
# and Qt raises ``RuntimeError: Internal C++ object already deleted``.
#
# The patch wraps the unsafe call in try/except so the dead reference is
# cleared and the drag falls back to the "find nearby item" path.
def _install_sendDragEvent_safeguard() -> None:
    # Locate the GraphicsScene class regardless of pyqtgraph build layout.
    # Some builds (e.g. macOS conda) compile the subpackage so the inner
    # GraphicsScene.py module is not importable by name; others (Windows)
    # expose it as a regular module.  Try both paths and skip silently if
    # the class cannot be found at all — the primary defence is _detach_cursors.
    Scene = None
    try:
        import pyqtgraph.GraphicsScene.GraphicsScene as _mod
        Scene = _mod.GraphicsScene
    except (ImportError, AttributeError):
        log.debug("suppressed exception", exc_info=True)
    if Scene is None:
        try:
            from pyqtgraph.GraphicsScene import GraphicsScene as Scene
            if not isinstance(Scene, type):
                Scene = None
        except (ImportError, AttributeError):
            log.debug("suppressed exception", exc_info=True)
    if Scene is None:
        return

    if getattr(Scene, '_pyirena_safe_sendDragEvent', False):
        return
    _orig = Scene.sendDragEvent

    def _safe_sendDragEvent(self, ev, init=False, final=False):
        try:
            if init and self.dragItem is None and self.lastHoverEvent is not None:
                for btn, item in list(self.lastHoverEvent.dragItems().items()):
                    try:
                        _ = item.scene()
                    except RuntimeError:
                        self.lastHoverEvent = None
                        break
        except Exception:
            self.lastHoverEvent = None
        try:
            return _orig(self, ev, init=init, final=final)
        except RuntimeError:
            self.dragItem = None
            self.lastHoverEvent = None
            return None

    Scene.sendDragEvent = _safe_sendDragEvent
    Scene._pyirena_safe_sendDragEvent = True


try:
    _install_sendDragEvent_safeguard()
except Exception:
    log.debug("suppressed exception", exc_info=True)


# ===========================================================================
# SlopeLine — draggable power-law slope guide line for log-log I(Q) plots
# ===========================================================================

class SlopeLine(pg.GraphicsObject):
    """Draggable power-law slope guide line for log-log I(Q) vs Q plots.

    In log-log ViewBox coordinates the power law I ∝ Q^n appears as a
    straight line  log10(I) = n · log10(Q) + b.  This item works entirely
    in ViewBox space (log10 on both axes), so it stays geometrically correct
    at every zoom level.

    Drag vertically to shift the line up/down (changes *b*).
    Right-click the line to change slope or remove it.
    """

    # Palette of distinguishable colours so multiple lines are easy to tell apart
    _COLORS = ['#e67e22', '#8e44ad', '#2980b9', '#27ae60', '#c0392b',
               '#16a085', '#f39c12', '#7f8c8d']
    _color_index = 0  # class-level counter; cycles through _COLORS

    def __init__(self, slope: float = -4.0, log10_offset: float = 0.0,
                 color: str | None = None):
        super().__init__()

        self.slope = float(slope)
        self.log10_offset = float(log10_offset)

        if color is None:
            color = SlopeLine._COLORS[SlopeLine._color_index % len(SlopeLine._COLORS)]
            SlopeLine._color_index += 1

        self._color = color
        self._pen = pg.mkPen(color, width=1.8, style=Qt.PenStyle.DashLine)
        self._hover_pen = pg.mkPen(color, width=3.0, style=Qt.PenStyle.DashLine)
        self._active_pen = self._pen
        self._drag_offset0 = None   # log10_offset at start of current drag

        # Label — a TextItem child so it always renders at screen pixel size
        # and follows the line during pan/zoom/drag automatically.
        self._label = pg.TextItem(
            text=f'n = {slope:g}',
            color=color,
            anchor=(0.5, 1),            # centre-bottom of text box at the set position
            fill=pg.mkBrush(255, 255, 255, 180),   # semi-transparent white backing
        )
        self._label.setFont(QFont('Arial', 9, QFont.Weight.Bold))
        self._label.setParentItem(self)
        # Temporary initial position; updated by viewRangeChanged() once added to a ViewBox.
        self._label.setPos(0.0, log10_offset)

        self.setAcceptHoverEvents(True)
        # Do NOT call setCursor() here — applying it in __init__ would affect
        # the full boundingRect() and permanently hijack the cursor everywhere.
        # We set/unset it inside hoverEvent() instead.
        self.setZValue(10)          # draw above data

    # ------------------------------------------------------------------
    # GraphicsObject protocol
    # ------------------------------------------------------------------

    def boundingRect(self) -> QRectF:
        """Return a rect covering the current ViewBox range.

        Returning the view rect (rather than an enormous fixed rect) keeps
        the cursor scope limited to the actual plot area.  viewRangeChanged()
        calls prepareGeometryChange() so Qt re-queries this when zoom changes.
        """
        vb = self.getViewBox()
        if vb is None or not hasattr(vb, 'viewRange'):
            return QRectF(-1e9, -1e9, 2e9, 2e9)
        [[x0, x1], [y0, y1]] = vb.viewRange()
        return QRectF(QPointF(x0, min(y0, y1)),
                      QPointF(x1, max(y0, y1))).normalized()

    def viewRangeChanged(self) -> None:
        """Called by pyqtgraph when the ViewBox is panned or zoomed."""
        self.prepareGeometryChange()
        self._reposition_label()
        self.update()

    def _reposition_label(self) -> None:
        """Place the TextItem label at the midpoint of the visible line segment.

        The line may enter/exit the view through the top or bottom edges.
        Computing the visible segment prevents the label from being placed
        outside the ViewBox clip region (where it would be invisible).
        """
        vb = self.getViewBox()
        if vb is None or not hasattr(vb, 'viewRange'):
            return
        [[x0, x1], [y0, y1]] = vb.viewRange()
        y_lo, y_hi = min(y0, y1), max(y0, y1)

        # Find the x range over which the line is within the visible y band.
        # y = slope*x + offset  →  x = (y - offset) / slope
        if abs(self.slope) > 1e-10:
            x_at_ylo = (y_lo - self.log10_offset) / self.slope
            x_at_yhi = (y_hi - self.log10_offset) / self.slope
            x_lo_clip = max(x0, min(x_at_ylo, x_at_yhi))
            x_hi_clip = min(x1, max(x_at_ylo, x_at_yhi))
        else:
            x_lo_clip, x_hi_clip = x0, x1

        if x_lo_clip >= x_hi_clip:
            return  # line is entirely outside the visible area

        xp = (x_lo_clip + x_hi_clip) / 2.0
        yp = self.slope * xp + self.log10_offset
        self._label.setPos(xp, yp)

    def shape(self) -> QPainterPath:
        """Hit-test path: a band of ~8 pixels around the line.

        Qt uses shape() (via contains()) for hover and cursor dispatch,
        so this restricts interactivity to a narrow strip around the line.
        """
        vb = self.getViewBox()
        if vb is None or not hasattr(vb, 'viewRange'):
            return QPainterPath()
        [[x0, x1], _] = vb.viewRange()
        ya = self.slope * x0 + self.log10_offset
        yb = self.slope * x1 + self.log10_offset
        _, py = vb.viewPixelSize() if hasattr(vb, 'viewPixelSize') else (0, 0)
        band = 8.0 * abs(py) if py else 0.05
        path = QPainterPath()
        path.moveTo(QPointF(x0, ya - band))
        path.lineTo(QPointF(x1, yb - band))
        path.lineTo(QPointF(x1, yb + band))
        path.lineTo(QPointF(x0, ya + band))
        path.closeSubpath()
        return path

    def paint(self, p, *args) -> None:
        vb = self.getViewBox()
        if vb is None or not hasattr(vb, 'viewRange'):
            return
        [[x0, x1], _] = vb.viewRange()
        ya = self.slope * x0 + self.log10_offset
        yb = self.slope * x1 + self.log10_offset
        p.setPen(self._active_pen)
        p.drawLine(QPointF(x0, ya), QPointF(x1, yb))
        # Label is drawn by the TextItem child — no label code here.

    # ------------------------------------------------------------------
    # Hover — use pyqtgraph's hoverEvent (has reliable isExit()) rather
    # than Qt's hoverEnterEvent / hoverLeaveEvent which can stay "stuck".
    # ------------------------------------------------------------------

    def hoverEvent(self, ev) -> None:
        if ev.isExit():
            self._active_pen = self._pen
            self.unsetCursor()
        else:
            self._active_pen = self._hover_pen
            self.setCursor(Qt.CursorShape.SizeVerCursor)
        self.update()

    # ------------------------------------------------------------------
    # Drag — use pyqtgraph's mouseDragEvent, NOT Qt's mouseMoveEvent.
    # pyqtgraph intercepts press+move and routes them through mouseDragEvent;
    # mouseMoveEvent is only called when no button is held.
    # ------------------------------------------------------------------

    def mouseDragEvent(self, ev) -> None:
        if ev.button() != Qt.MouseButton.LeftButton:
            ev.ignore()
            return
        ev.accept()
        if ev.isStart():
            self._drag_offset0 = self.log10_offset
        # ev.pos() and ev.buttonDownPos() are in item (= ViewBox) coordinates
        dy = ev.pos().y() - ev.buttonDownPos().y()
        self.log10_offset = self._drag_offset0 + dy
        self._reposition_label()
        self.prepareGeometryChange()
        self.update()

    # ------------------------------------------------------------------
    # Right-click — use pyqtgraph's getContextMenus() hook rather than
    # Qt's contextMenuEvent().  GraphicsScene calls getContextMenus() on
    # items found near the click and combines results; returning [] lets
    # the normal ViewBox menu show through unmodified.
    # ------------------------------------------------------------------

    def getContextMenus(self, ev):
        """Return slope-line actions when right-clicking near the line.

        Called by pyqtgraph's GraphicsScene.contextMenuEvent.  Returning []
        when the click is away from the line passes control to the ViewBox
        so the standard graph menu is unaffected.
        """
        if not self.shape().contains(ev.pos()):
            return []

        menu = QMenu()
        hdr = menu.addAction(f'Slope line  n = {self.slope:g}  — drag to reposition')
        hdr.setEnabled(False)
        menu.addSeparator()
        change_act = menu.addAction('Change slope…')
        remove_act = menu.addAction('Remove this slope line')

        def _change():
            val, ok = QInputDialog.getDouble(
                None, 'Change slope',
                'Power-law exponent  n  (e.g. −4 for Porod):',
                self.slope, -8.0, -0.5, 2,
            )
            if ok:
                self.slope = val
                self._label.setText(f'n = {val:g}')
                self._reposition_label()
                self.prepareGeometryChange()
                self.update()

        def _remove():
            vb = self.getViewBox()
            if vb is not None:
                vb.removeItem(self)

        change_act.triggered.connect(_change)
        remove_act.triggered.connect(_remove)
        return [menu]


# ---------------------------------------------------------------------------

def add_slope_line_menu(plot: pg.PlotItem, default_slope: float = -4.0) -> None:
    """Attach a 'Slope guide line' submenu to a PlotItem's ViewBox right-click menu.

    Slope lines are guide lines with a fixed power-law slope drawn in log-log
    ViewBox space.  They are geometrically correct at any zoom level and can be
    dragged vertically to align with the data.

    Parameters
    ----------
    plot : pg.PlotItem
        The target plot (must be in log-log mode for the lines to be meaningful).
    default_slope : float
        Slope inserted by the 'Custom slope…' dialog as the initial value.
    """
    vb = plot.getViewBox()
    menu = vb.menu

    def _add(slope: float) -> None:
        # Place the line so it passes through the visual centre of the
        # current view: offset = yc - slope * xc
        [[x0, x1], [y0, y1]] = vb.viewRange()
        xc = (x0 + x1) / 2.0
        yc = (y0 + y1) / 2.0
        offset = yc - slope * xc
        line = SlopeLine(slope=slope, log10_offset=offset)
        vb.addItem(line)

    def _remove_all() -> None:
        to_remove = [it for it in vb.addedItems if isinstance(it, SlopeLine)]
        for it in to_remove:
            vb.removeItem(it)

    def _custom() -> None:
        val, ok = QInputDialog.getDouble(
            None, 'Add slope line',
            'Power-law exponent  n  (e.g. −4 for Porod):',
            default_slope, -8.0, -0.5, 2,
        )
        if ok:
            _add(val)

    menu.addSeparator()
    slope_menu = menu.addMenu('Add slope guide line')
    presets = [(-2, 'n = −2'), (-3, 'n = −3'), (-4, 'n = −4  (Porod)'),
               (-5, 'n = −5'), (-6, 'n = −6')]
    for n, label in presets:
        act = slope_menu.addAction(label)
        act.triggered.connect(lambda checked=False, s=n: _add(s))
    slope_menu.addSeparator()
    slope_menu.addAction('Custom slope…').triggered.connect(_custom)

    menu.addAction('Remove all slope lines').triggered.connect(_remove_all)


# ===========================================================================
# Plot factory
# ===========================================================================

def make_sas_plot(
    graphics_layout: pg.GraphicsLayoutWidget,
    row: int,
    col: int,
    x_label: str = 'Q  (Å⁻¹)',
    y_label: str = 'I',
    title: str | None = None,
    x_link=None,
    log_x: bool = True,
    log_y: bool = True,
    d_spacing_axis: bool = False,
    parent_widget=None,
    jpeg_default_name: str = 'pyirena_graph',
    export_folder=None,
) -> pg.PlotItem:
    """Create a log-log (or semi-log) plot and configure it with pyIrena style.

    Parameters
    ----------
    graphics_layout : pg.GraphicsLayoutWidget
        The parent graphics layout.
    row, col : int
        Grid position within *graphics_layout*.
    x_label, y_label : str
        Axis labels (support Unicode, e.g. ``'Q  (Å⁻¹)'``).
    title : str or None
        Optional title shown above the plot.
    x_link : PlotItem or None
        If given, the x-axis is linked to this plot (shared pan/zoom).
    log_x, log_y : bool
        Whether to apply log10 to x / y axes.  Pass ``True`` for both for
        an I(Q) vs Q plot.  Pass ``log_x=True, log_y=False`` for residuals.
    parent_widget : QWidget or None
        Parent for file dialogs triggered by the export actions.
        Pass ``None`` to suppress the export menu entries entirely.
    jpeg_default_name : str
        Default file stem offered in the export dialogs.
    export_folder : str, Path, callable or None
        Folder the export dialogs should open in — pass the panel's data
        folder (or a callable returning it) so saved graphs land next to the
        data.  ``None`` falls back to the last export folder, then the last
        data folder, then home.

    Returns
    -------
    pg.PlotItem
        Configured plot item.  Pass **physical (linear)** values to all
        pyqtgraph items added to this plot — pyqtgraph applies the log10
        transform automatically when setLogMode is active.
    """
    axis_items = {}
    if log_x:
        axis_items['top'] = RadiusAxisItem(orientation='top')
    elif d_spacing_axis:
        axis_items['top'] = DSpacingAxisItem(orientation='top')
    plot = graphics_layout.addPlot(row=row, col=col, axisItems=axis_items)
    plot.setLogMode(x=log_x, y=log_y)
    plot.setLabel('left',   y_label)
    plot.setLabel('bottom', x_label)
    if log_x and 'top' in axis_items:
        plot.getAxis('top').setLabel('R = π/Q  (Å)', **{'color': '#888', 'font-size': '9pt'})
    elif d_spacing_axis and 'top' in axis_items:
        plot.getAxis('top').setLabel('d = 2π/Q  (Å)', **{'color': '#888', 'font-size': '9pt'})
    plot.showGrid(x=True, y=True, alpha=SASPlotStyle.GRID_ALPHA)
    plot.getAxis('left').enableAutoSIPrefix(False)
    plot.getAxis('bottom').enableAutoSIPrefix(False)
    if title:
        plot.setTitle(title)
    if x_link is not None:
        plot.setXLink(x_link)
    if parent_widget is not None:
        # Shared export block: clipboard, image, whole-window image, curve CSV,
        # ITX.  ``graphics_layout`` is the window capture target because it
        # holds exactly the stacked plots, without the surrounding controls.
        attach_plot_export(
            plot, parent_widget, jpeg_default_name,
            window=graphics_layout, folder=export_folder,
            x_label=x_label, y_label=y_label, title=title or '',
        )
    if log_x and log_y:
        add_slope_line_menu(plot)
    track_user_view(plot)
    return plot


# ===========================================================================
# User zoom preservation
# ===========================================================================
#
# Redraw paths (Graph model, autoupdate, fit done) call ``plot_iq_data`` /
# ``set_robust_y_range``, which reset the axes to the data range.  That is
# right for newly loaded data, but it throws away a view the user zoomed into
# to inspect the fit in a small Q region.  Each tracked plot remembers that
# the user zoomed (mouse pan / wheel / rubber band); while it does, those two
# helpers leave the axes alone.  Panels that set ranges themselves check
# ``user_view_active`` first.  The memory is cleared when the data change
# (``note_plotted_data``, called by ``plot_iq_data``), when a panel calls
# ``reset_user_view`` on loading a file, or when the user asks for the full
# view ("A" button or right-click "View All").  No extra controls needed.

def _flag_user_view(vb: pg.ViewBox) -> None:
    vb._pyirena_user_view = True
    # A mouse zoom in an x-linked plot (e.g. residuals) moves the plot it is
    # linked to without a manual-range signal there; flag it too, or its own
    # redraw would reset the shared x axis.
    for axis in (pg.ViewBox.XAxis, pg.ViewBox.YAxis):
        linked = vb.linkedView(axis)
        if linked is not None:
            linked._pyirena_user_view = True


def track_user_view(plot: pg.PlotItem) -> None:
    """Start remembering when the user pans or zooms *plot* with the mouse.

    Safe to call more than once.  ``make_sas_plot`` calls it for every plot
    it creates; plots built directly with ``addPlot`` must call it
    themselves, or :func:`user_view_active` stays False for them.
    """
    vb = plot.getViewBox()
    if vb is None or getattr(vb, '_pyirena_view_tracked', False):
        return
    vb._pyirena_view_tracked = True
    vb._pyirena_user_view = False
    vb.sigRangeChangedManually.connect(lambda *_: _flag_user_view(vb))
    # "A" (auto-range) button and right-click "View All" hand the axes back.
    auto_btn = getattr(plot, 'autoBtn', None)
    if auto_btn is not None:
        auto_btn.clicked.connect(lambda *_: reset_user_view(plot))
    menu = getattr(vb, 'menu', None)
    view_all = getattr(menu, 'viewAll', None)
    if view_all is not None:
        view_all.triggered.connect(lambda *_: reset_user_view(plot))


def reset_user_view(*plots) -> None:
    """Forget any user zoom on *plots* — call when new data are loaded."""
    for plot in plots:
        if plot is None:
            continue
        vb = plot.getViewBox()
        if vb is not None:
            vb._pyirena_user_view = False


def note_plotted_data(plot: pg.PlotItem, *arrays: np.ndarray) -> bool:
    """Clear the user zoom on *plot* if *arrays* differ from the last ones noted.

    Pass the arrays the axis range is computed from (typically the data
    q and I).  A redraw of unchanged data (model recalculation, fit done)
    keeps the zoom; new data get the full view.

    Returns:
        True if the data changed (the zoom was cleared), False otherwise.
    """
    vb = plot.getViewBox()
    if vb is None:
        return True
    key = hash(tuple(np.ascontiguousarray(a, dtype=float).tobytes() for a in arrays))
    if getattr(vb, '_pyirena_data_key', None) == key:
        return False
    vb._pyirena_data_key = key
    vb._pyirena_user_view = False
    return True


def user_view_active(plot: pg.PlotItem) -> bool:
    """Return True if the user has zoomed/panned *plot* since the last reset."""
    vb = plot.getViewBox() if plot is not None else None
    return bool(getattr(vb, '_pyirena_user_view', False))


# ===========================================================================
# Data plotting
# ===========================================================================

def plot_iq_data(
    plot: pg.PlotItem,
    q: np.ndarray,
    I: np.ndarray,
    dI: np.ndarray | None = None,
    label: str = 'Data',
) -> tuple:
    """Add a data scatter and optional error bars to *plot*.

    The plot must have been created with log mode active (via
    ``make_sas_plot``).  Pass **physical (linear)** values for *q* and *I* —
    pyqtgraph applies the log10 transform automatically.

    Parameters
    ----------
    plot : pg.PlotItem
        Target plot (log-log or log-x).
    q, I : array
        Scattering vector and intensity.  Only finite, positive values are
        plotted.
    dI : array or None
        Measurement uncertainties.  When provided, error bars are drawn as
        NaN-separated line segments (vertical bar + top/bottom end caps).
    label : str
        Legend label for the data scatter item.

    Returns
    -------
    (scatter_item, error_item)
        *error_item* is ``None`` when *dI* is ``None``.
    """
    q = np.asarray(q, dtype=float)
    I = np.asarray(I, dtype=float)
    mask = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
    q_, I_ = q[mask], I[mask]

    # Use plot.plot(symbol='o') — PlotDataItem — rather than ScatterPlotItem.
    # PlotDataItem pre-transforms data to log10 when setLogMode is active, giving
    # a correct bounding rect for auto-range.  Standalone ScatterPlotItem does NOT
    # pre-transform data; pyqtgraph's auto-range then uses raw linear Q values as
    # ViewBox (log10-space) coordinates, placing scatter entirely outside the visible
    # window and making it invisible.
    scatter = plot.plot(
        q_, I_,
        pen=None,
        symbol='o', symbolSize=SASPlotStyle.DATA_SIZE,
        symbolBrush=SASPlotStyle.DATA_BRUSH, symbolPen=pg.mkPen(None),
        name=label,
    )

    error_item = None
    if dI is not None:
        dI_ = np.asarray(dI, dtype=float)
        if dI_.shape == q.shape:
            dI_ = dI_[mask]
        elif dI_.shape == q_.shape:
            pass   # already masked
        else:
            dI_ = np.zeros_like(q_)
        # Stash linear dI on the scatter item so save_itx_from_plot can export a Yerr wave.
        scatter._itx_dI = dI_
        # Global cap: prevent error bar tops from exceeding 3 decades above the 99th
        # percentile of the data. Without this, a few extreme outlier data points
        # (e.g. uncalibrated WAXS or Bragg peaks with very large I) drive the error
        # bar caps to astronomically large values (10^38+) visible on extreme zoom-out.
        valid_I = I_[I_ > 0]
        if len(valid_I) >= 5:
            y_global_max = 10.0 ** (float(np.percentile(np.log10(valid_I), 99)) + 3)
        else:
            y_global_max = None
        error_item = _draw_error_bars(plot, q_, I_, dI_, y_global_max=y_global_max)

    # Redraw of the same data into a view the user zoomed: keep their view.
    note_plotted_data(plot, q_, I_)
    if user_view_active(plot):
        return scatter, error_item

    # Override auto-range with percentile-based bounds from the data only.
    # Without this, error bar segments are included in pyqtgraph's bounds
    # computation and, under log mode, the y-axis scales to the full
    # double-precision range (~1e-300 … 1e300).
    set_robust_y_range(plot, I_)

    # Constrain x zoom to nearest full decade beyond the data Q range, plus 1 decade slack.
    # e.g. data 0.003–0.8 → hard limits 0.0001–10 (log10 space: -4 to 1).
    # Also explicitly set the visible x range to the data Q span (log10 values = ViewBox
    # coordinates in log mode), matching the pattern used in GraphWindow (data_selector.py).
    valid_q = q_[q_ > 0]
    if len(valid_q) >= 2:
        q_lo = int(np.floor(np.log10(float(valid_q.min())))) - 1
        q_hi = int(np.ceil(np.log10(float(valid_q.max())))) + 1
        plot.getViewBox().setLimits(xMin=q_lo, xMax=q_hi)
        plot.setXRange(
            np.log10(float(valid_q.min())),
            np.log10(float(valid_q.max())),
            padding=0.05,
        )

    return scatter, error_item


#: Positive intensities that agree to this relative spread are a flat
#: placeholder (model-data template, I = 1 cm⁻¹ everywhere), not a measurement.
FLAT_INTENSITY_RTOL = 1e-6


def is_flat_intensity(I: np.ndarray) -> bool:
    """Return True if every finite, positive value of *I* is the same.

    Model-data templates (Irena "model input", :mod:`pyirena.io.model_data`)
    carry a constant placeholder intensity; a measurement never does.  The
    Y-range rules below use this to range on the model instead of the data.
    """
    I = np.asarray(I, dtype=float)
    valid = np.isfinite(I) & (I > 0)
    if np.count_nonzero(valid) < 3:
        return False
    v = I[valid]
    return bool(v.max() <= v.min() * (1.0 + FLAT_INTENSITY_RTOL))


def robust_y_bounds(
    I: np.ndarray,
    model: np.ndarray | None = None,
) -> tuple[float, float, float, float] | None:
    """Return the log10 Y view and hard zoom limits for a log-log I(Q) plot.

    Measured data (the rule every tool has used so far, unchanged): the view
    runs from the 2nd percentile of log10(I) minus half a decade to the
    maximum plus 0.2 decade, and the hard zoom limits sit 3 decades beyond
    that, so a cosmic ray, an uncalibrated detector or a runaway model cannot
    drag the axes to 1e±300.  *model* is ignored for measured data — a model
    far off the data stays clipped, which is the point of the guard.

    Flat placeholder data (see :func:`is_flat_intensity`): the data carry no
    information, so the model decides.  With a model, the view is the same
    percentile rule applied to the model, and the limits are 3 decades beyond
    the span of model and placeholder level together.  Without a model yet,
    the view is ±3 decades around the placeholder level and the limits ±10.

    Args:
        I: Linear intensity of the data (finite, positive values are used).
        model: Linear model intensity, used only when *I* is flat.

    Returns:
        ``(view_lo, view_hi, limit_lo, limit_hi)`` in log10 units (the
        ViewBox coordinates in pyqtgraph log mode), or ``None`` when *I* has
        fewer than three usable values.
    """
    I = np.asarray(I, dtype=float)
    valid = np.isfinite(I) & (I > 0)
    if np.count_nonzero(valid) < 3:
        return None
    log_i = np.log10(I[valid])

    if not is_flat_intensity(I):
        lo = float(np.percentile(log_i, 2)) - 0.5   # 2nd percentile minus half-decade
        hi = float(np.max(log_i)) + 0.2              # 100th percentile plus 0.2-decade
        return lo, hi, lo - 3.0, hi + 3.0

    level = float(np.median(log_i))
    if model is not None:
        m = np.asarray(model, dtype=float)
        m = m[np.isfinite(m) & (m > 0)]
        if m.size >= 3:
            log_m = np.log10(m)
            lo = float(np.percentile(log_m, 2)) - 0.5
            hi = float(np.max(log_m)) + 0.2
            return lo, hi, min(lo, level) - 3.0, max(hi, level) + 3.0
    return level - 3.0, level + 3.0, level - 10.0, level + 10.0


def set_robust_y_range(
    plot: pg.PlotItem,
    I: np.ndarray,
    model: np.ndarray | None = None,
) -> None:
    """Set the Y axis range from percentile-based bounds of the actual data.

    CRITICAL — call this after adding error bars.  Without it, pyqtgraph's
    auto-range algorithm includes the error bar line segments in the bounds
    calculation.  When ``setLogMode(y=True)`` is active this can cause the
    axis to scale to the full double-precision range (~1e-300 … 1e300).

    The bounds come from :func:`robust_y_bounds`: for measured data the
    *intensity* array alone decides; for flat model-data templates the
    *model* curve does, so the model stays in view as parameters change.
    In pyqtgraph log mode the ViewBox coordinate system is log10 space, so
    log10 values are passed directly.

    Does nothing while the user has a zoomed view (see
    :func:`track_user_view`), so a redraw keeps it.  ``plot_iq_data`` clears
    that state when it is given new data; panels that range from other
    arrays call :func:`reset_user_view` when they load new data.

    Parameters
    ----------
    plot : pg.PlotItem
        Target plot with ``setLogMode(y=True)`` active.
    I : array
        Linear intensity values (only finite, positive values are used).
    model : array, optional
        Linear model intensity drawn on the plot.  Used only when *I* is a
        flat placeholder; pass it from every model-redraw path.
    """
    if user_view_active(plot):
        return
    bounds = robust_y_bounds(I, model)
    if bounds is None:
        return
    lo, hi, y_min, y_max = bounds
    # Prevent zooming to extreme y values (e.g. from cosmic rays or uncalibrated data).
    # Limits first: the previous ones would clamp a view that moved (new data,
    # or a model on a model-data template).
    plot.getViewBox().setLimits(yMin=y_min, yMax=y_max)
    plot.setYRange(lo, hi, padding=0)


def _draw_error_bars(
    plot: pg.PlotItem,
    q: np.ndarray,
    I: np.ndarray,
    dI: np.ndarray,
    y_global_max: float | None = None,
) -> pg.PlotDataItem | None:
    """Draw I(Q) error bars as NaN-separated line segments.

    Each bar consists of:
    - a vertical line segment from ``I − dI`` to ``I + dI``
    - a top horizontal cap of width ±5 % of Q in log space
    - a bottom horizontal cap of the same width

    Negative lower bounds are clipped to 0.1 % of I to remain positive for
    log-y plots.

    IMPORTANT: Python lists (not numpy arrays) are passed to ``plot.plot()``.
    This matches the pattern from sizes_panel.py and avoids triggering an
    edge case in pyqtgraph's bounds computation with NaN-containing arrays
    under log mode.
    """
    cap = SASPlotStyle.ERROR_CAP_FRAC
    x_lines: list[float] = []
    y_lines: list[float] = []

    for qi, Ii, dIi in zip(q, I, dI):
        if not (np.isfinite(dIi) and dIi > 0):
            continue
        y_top = min(Ii + dIi, Ii * 1000)    # clip to 3 decades above local I
        if y_global_max is not None:
            y_top = min(y_top, y_global_max) # also cap at global 99th-percentile + 3 decades
        y_bot = max(Ii - dIi, Ii * 0.001)   # stay positive for log scale

        # Vertical bar
        x_lines.extend([qi, qi, np.nan])
        y_lines.extend([y_bot, y_top, np.nan])

        # End caps (symmetric in log space)
        xl, xr = qi / (1.0 + cap), qi * (1.0 + cap)
        x_lines.extend([xl, xr, np.nan])
        y_lines.extend([y_top, y_top, np.nan])
        x_lines.extend([xl, xr, np.nan])
        y_lines.extend([y_bot, y_bot, np.nan])

    if not x_lines:
        return None

    # Pass Python lists — NOT np.array() — to match sizes_panel pattern.
    return plot.plot(
        x_lines, y_lines,
        pen=SASPlotStyle.ERROR_PEN,
        connect='finite',
    )


def plot_iq_model(
    plot: pg.PlotItem,
    q: np.ndarray,
    I_model: np.ndarray,
    label: str = 'Model',
) -> pg.PlotDataItem | None:
    """Overlay a model/fit curve on *plot*.

    Parameters
    ----------
    plot : pg.PlotItem
        Target plot (log-log or log-x; must have setLogMode active).
    q, I_model : array
        Q values and corresponding model intensities in **linear** units.
    label : str
        Legend label.

    Returns
    -------
    pg.PlotDataItem or None
        The created item, or ``None`` if fewer than 2 valid points exist.
    """
    q = np.asarray(q, dtype=float)
    I_model = np.asarray(I_model, dtype=float)
    mask = np.isfinite(q) & np.isfinite(I_model) & (q > 0) & (I_model > 0)
    if mask.sum() < 2:
        return None
    return plot.plot(q[mask], I_model[mask],
                     pen=SASPlotStyle.FIT_PEN, name=label)


# ===========================================================================
# Cursor helpers
# ===========================================================================

def make_cursors(
    plot: pg.PlotItem,
    q_min: float,
    q_max: float,
) -> tuple[_SafeInfiniteLine, _SafeInfiniteLine]:
    """Create two movable vertical cursors on *plot*.

    Cursor positions are in **log10 space** because pyqtgraph ``InfiniteLine``
    positions are in ViewBox coordinates, which equal ``log10(data)`` when
    ``setLogMode(x=True)`` is active.

    Parameters
    ----------
    plot : pg.PlotItem
        Target plot.  Must have ``setLogMode(x=True)`` active.
    q_min, q_max : float
        Initial Q range boundaries in **linear** (physical) units.
        Cursors are placed 10 % inside each edge.

    Returns
    -------
    (cursor_a, cursor_b)
        Both are :class:`_SafeInfiniteLine` instances placed in log10 space.
        Use :func:`get_cursor_q_range` to read the current Q range.
    """
    log_min = np.log10(max(float(q_min), 1e-20))
    log_max = np.log10(max(float(q_max), 1e-20))
    span    = log_max - log_min

    cursor_a = _SafeInfiniteLine(
        pos=log_min + 0.1 * span, angle=90, movable=True,
        pen=SASPlotStyle.CURSOR_A_PEN,
        label='A',
        labelOpts={'position': 0.05, 'color': SASPlotStyle.CURSOR_A_COLOR},
    )
    cursor_b = _SafeInfiniteLine(
        pos=log_max - 0.1 * span, angle=90, movable=True,
        pen=SASPlotStyle.CURSOR_B_PEN,
        label='B',
        labelOpts={'position': 0.10, 'color': SASPlotStyle.CURSOR_B_COLOR},
    )
    plot.addItem(cursor_a, ignoreBounds=True)
    plot.addItem(cursor_b, ignoreBounds=True)
    return cursor_a, cursor_b


def place_log_cursor(line, q: float) -> None:
    """Put a cursor on a log-x plot at linear *q*, remembering *q* exactly.

    The line lives at ``log10(q)``; reading it back as ``10 ** pos`` need not
    give *q* again to the last bit (it does with macOS's libm, not
    necessarily elsewhere), so a cursor placed on a data point, as the
    default full range and a clamped saved range both are, could exclude
    that point from the fit (review 37). :func:`log_cursor_q` returns the
    remembered *q* for as long as the line has not moved.
    """
    pos = float(np.log10(q))
    line.setValue(pos)
    line._pyirena_exact_q = (pos, float(q))


def log_cursor_q(line) -> float:
    """Linear Q of a log-x cursor (see :func:`place_log_cursor`)."""
    pos = float(line.value())
    exact = getattr(line, "_pyirena_exact_q", None)
    if exact is not None and exact[0] == pos:
        return exact[1]
    return 10.0 ** pos


def get_cursor_q_range(
    cursor_a: _SafeInfiniteLine | None,
    cursor_b: _SafeInfiniteLine | None,
) -> tuple[float | None, float | None]:
    """Return ``(q_min, q_max)`` in **linear** units from cursor positions.

    Parameters
    ----------
    cursor_a, cursor_b : _SafeInfiniteLine or None
        The two cursor lines (as returned by :func:`make_cursors`).
        Returns ``(None, None)`` if either cursor is ``None``.

    Returns
    -------
    (q_min, q_max) : (float, float) or (None, None)
        Q range in linear (physical) units, with ``q_min ≤ q_max``.
    """
    if cursor_a is None or cursor_b is None:
        return None, None
    a = log_cursor_q(cursor_a)
    b = log_cursor_q(cursor_b)
    return (min(a, b), max(a, b))


def set_cursor_q_range(
    plot: pg.PlotItem,
    cursor_a: _SafeInfiniteLine | None,
    cursor_b: _SafeInfiniteLine | None,
    q_min: float,
    q_max: float,
) -> tuple[_SafeInfiniteLine, _SafeInfiniteLine]:
    """Position cursors at *q_min* and *q_max* (linear units).

    If *cursor_a* or *cursor_b* are ``None``, they are created via
    :func:`make_cursors` first and then moved onto the requested values —
    ``make_cursors`` alone would leave them 10 % inside the range.  The
    cursors (existing or new) are returned.

    Parameters
    ----------
    plot : pg.PlotItem
        Target plot.  Only used when cursors need to be created.
    cursor_a, cursor_b : _SafeInfiniteLine or None
    q_min, q_max : float
        Desired Q range in **linear** units.

    Returns
    -------
    (cursor_a, cursor_b)
    """
    if q_min is not None and q_max is not None and q_min > 0 and q_max > 0:
        if cursor_a is None or cursor_b is None:
            cursor_a, cursor_b = make_cursors(plot, q_min, q_max)
        # Set the positions even on the create path: ``make_cursors`` places
        # its two lines 10 % inside the range it is given, which is the right
        # default for a *new* pair but not what this function promises.  On a
        # five-decade Carbon model plot that inset is half a decade at each
        # end, enough to drop the (100) reflection out of the fit range.
        place_log_cursor(cursor_a, q_min)
        place_log_cursor(cursor_b, q_max)
    return cursor_a, cursor_b


# ===========================================================================
# Annotation helpers
# ===========================================================================

def add_plot_annotation(
    plot: pg.PlotItem,
    text: str,
    corner: str = 'lower_left',
) -> pg.TextItem:
    """Place a text annotation in a corner of *plot*'s visible area.

    Works correctly for plots with ``setLogMode`` active: positions are
    computed from ``viewRange()`` (which returns log10 values) and
    ``TextItem.setPos()`` is called with those log10 values directly (they
    map into the ViewBox coordinate system, which is log10 space).

    Parameters
    ----------
    plot : pg.PlotItem
        Target plot.
    text : str
        Multi-line annotation text.
    corner : {'lower_left', 'upper_left', 'lower_right', 'upper_right'}
        Which corner to anchor the annotation to.

    Returns
    -------
    pg.TextItem
        The added item.  Keep a reference so you can remove it later via
        ``plot.removeItem(item)``.
    """
    vr = plot.viewRange()   # log10 space when setLogMode is active
    dx = vr[0][1] - vr[0][0]
    dy = vr[1][1] - vr[1][0]
    margin_x = 0.02 * dx
    margin_y = 0.03 * dy

    if corner == 'lower_left':
        x = vr[0][0] + margin_x
        y = vr[1][0] + margin_y    # BOTTOM of visible range
        anchor = (0, 1)             # bottom-left of text → text extends upward
    elif corner == 'upper_left':
        x = vr[0][0] + margin_x
        y = vr[1][1] - margin_y    # TOP of visible range
        anchor = (0, 0)             # top-left of text → text extends downward
    elif corner == 'lower_right':
        x = vr[0][1] - margin_x
        y = vr[1][0] + margin_y
        anchor = (1, 1)
    else:  # upper_right
        x = vr[0][1] - margin_x
        y = vr[1][1] - margin_y
        anchor = (1, 0)

    item = pg.TextItem(text=text, color=SASPlotStyle.ANNOT_COLOR, anchor=anchor)
    item.setPos(x, y)    # ViewBox (log10) coordinates
    plot.addItem(item)
    return item
