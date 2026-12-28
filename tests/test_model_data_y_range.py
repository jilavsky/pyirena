"""
Y-axis range on model-data templates (flat I = 1 placeholder).

Measured data keep the old rule: view from the data percentiles, hard zoom
limits 3 decades beyond, a model far off the data stays clipped.  On a flat
template the data say nothing, so the model decides the view and the limits —
before, the limits were 10^-3.5 … 10^3.2 around I = 1 and a model outside
that could not be reached even by zooming out.

Skipped when no Qt binding is installed; the `test-gui` CI job runs them with
``QT_QPA_PLATFORM=offscreen``.
"""

import numpy as np
import pytest


def _require_qt() -> None:
    """Skip this module when no Qt binding is installed (see test_plot_export)."""
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6/PyQt6) not available", allow_module_level=True)


_require_qt()

pytest.importorskip("pyqtgraph")

import pyqtgraph as pg  # noqa: E402

from pyirena.core.model_data import ModelDataSpec  # noqa: E402
from pyirena.gui._qt import QApplication  # noqa: E402
from pyirena.gui.sas_plot import (  # noqa: E402
    is_flat_intensity,
    make_sas_plot,
    plot_iq_data,
    robust_y_bounds,
    set_robust_y_range,
)

_APP = None


@pytest.fixture(scope="session")
def qapp():
    global _APP
    _APP = QApplication.instance() or QApplication([])
    yield _APP


@pytest.fixture
def layout(qapp):
    widget = pg.GraphicsLayoutWidget()
    yield widget
    widget.clear()
    widget.close()
    widget.deleteLater()


@pytest.fixture
def measured():
    q = np.logspace(-3, -0.5, 200)
    I = 1e3 * np.exp(-((q * 100) ** 2) / 3) + 1e-3 * q**-4 + 0.01
    return q, I


@pytest.fixture
def template():
    spec = ModelDataSpec()
    return spec.q_grid(), spec.intensity()


def _model(q):
    """A sphere-like model spanning far more than the old ±3.5-decade window."""
    return 1e6 * np.exp(-((q * 300) ** 2) / 5) + 1e-6 * q**-4 + 1e-6


def _y_view(plot):
    return plot.getViewBox().viewRange()[1]


def _y_limits(plot):
    lim = plot.getViewBox().state["limits"]["yLimits"]
    return lim[0], lim[1]


# ── pure rule ────────────────────────────────────────────────────────────────

def test_is_flat_intensity(measured, template):
    assert is_flat_intensity(template[1])
    assert is_flat_intensity(np.full(50, 3.7e-2))
    assert not is_flat_intensity(measured[1])
    assert not is_flat_intensity(np.ones(2))            # too few points
    flat_with_junk = np.r_[np.ones(20), 0.0, -1.0, np.nan]
    assert is_flat_intensity(flat_with_junk)            # non-positive values ignored


def test_measured_bounds_unchanged_and_ignore_model(measured):
    q, I = measured
    log_i = np.log10(I)
    lo = np.percentile(log_i, 2) - 0.5
    hi = np.max(log_i) + 0.2
    expected = (lo, hi, lo - 3, hi + 3)
    assert np.allclose(robust_y_bounds(I), expected)
    # A model far off measured data stays clipped — the guard is kept.
    assert np.allclose(robust_y_bounds(I, model=_model(q)), expected)


def test_flat_bounds_without_model(template):
    lo, hi, y_min, y_max = robust_y_bounds(template[1])
    assert (lo, hi) == pytest.approx((-3.0, 3.0))
    assert (y_min, y_max) == pytest.approx((-10.0, 10.0))


def test_flat_bounds_follow_model(template):
    q, I = template
    M = _model(q)
    lo, hi, y_min, y_max = robust_y_bounds(I, model=M)
    log_m = np.log10(M)
    assert lo == pytest.approx(np.percentile(log_m, 2) - 0.5)
    assert hi == pytest.approx(log_m.max() + 0.2)
    assert (y_min, y_max) == pytest.approx((lo - 3, hi + 3))
    # A model entirely below the placeholder: limits still reach I = 1.
    lo, hi, y_min, y_max = robust_y_bounds(I, model=np.full(q.size, 1e-8))
    assert hi < 0 and y_max == pytest.approx(3.0)


def test_too_few_points():
    assert robust_y_bounds(np.array([1.0, 2.0])) is None


# ── shared plot helper (Modeling, Fractals, …) ──────────────────────────────

def test_set_robust_y_range_on_template_follows_model(layout, template):
    q, I = template
    M = _model(q)
    plot = make_sas_plot(layout, 0, 0)
    plot_iq_data(plot, q, I, 0.01 * I)
    set_robust_y_range(plot, I, model=M)
    lo, hi, y_min, y_max = robust_y_bounds(I, model=M)
    assert _y_view(plot) == pytest.approx([lo, hi])
    assert _y_limits(plot) == pytest.approx((y_min, y_max))
    assert y_max > 6 and y_min < -6           # the old limits were -3.5 … 3.2


def test_set_robust_y_range_measured_unchanged(layout, measured):
    q, I = measured
    plot = make_sas_plot(layout, 0, 0)
    plot_iq_data(plot, q, I, 0.05 * I)
    set_robust_y_range(plot, I, model=_model(q))
    lo, hi, y_min, y_max = robust_y_bounds(I)
    assert _y_view(plot) == pytest.approx([lo, hi])
    assert _y_limits(plot) == pytest.approx((y_min, y_max))


# ── Unified Fit graph window (own plot code) ────────────────────────────────

def test_unified_plot_fit_follows_model_on_template(qapp, template):
    from pyirena.gui.unified_fit import UnifiedFitGraphWindow

    q, I = template
    M = _model(q)
    win = UnifiedFitGraphWindow()
    try:
        win.init_plots()
        win.plot_data(q, I, 0.01 * I, 'template')
        assert _y_view(win.main_plot) == pytest.approx([-3.0, 3.0])
        assert win.is_own_y_range(_y_view(win.main_plot))

        win.plot_fit(q, M)
        lo, hi, y_min, y_max = robust_y_bounds(I, model=M)
        assert _y_view(win.main_plot) == pytest.approx([lo, hi])
        assert _y_limits(win.main_plot) == pytest.approx((y_min, y_max))
        assert win.is_own_y_range(_y_view(win.main_plot))
        assert not win.is_own_y_range([-1.0, 1.0])     # a user zoom is restored
    finally:
        win.close()
        win.deleteLater()


def test_unified_plot_fit_measured_unchanged(qapp, measured):
    from pyirena.gui.unified_fit import UnifiedFitGraphWindow

    q, I = measured
    win = UnifiedFitGraphWindow()
    try:
        win.init_plots()
        win.plot_data(q, I, 0.05 * I, 'measured')
        before = list(_y_view(win.main_plot))
        win.plot_fit(q, _model(q))
        assert _y_view(win.main_plot) == pytest.approx(before)
        lo, hi, y_min, y_max = robust_y_bounds(I)
        assert before == pytest.approx([lo, hi])
        assert _y_limits(win.main_plot) == pytest.approx((y_min, y_max))
    finally:
        win.close()
        win.deleteLater()
