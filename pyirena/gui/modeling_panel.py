"""
Modeling panel GUI for pyIrena.

Provides a combined left-panel (controls) + right-panel (graphs) window for
fitting multi-population size-distribution models to SAS data.

Up to 10 populations (P1 … P10) can be simultaneously active.  In Step 1
every population is a parametric size distribution; future steps add Unified
Fit levels and diffraction peaks.

Entry points
------------
ModelingPanel  — main QWidget (used as a tab in the Data Selector).
main()         — standalone CLI entry: python -m pyirena.gui.modeling_panel <file>
"""

from __future__ import annotations

import logging

log = logging.getLogger(__name__)


import os
import sys
from copy import deepcopy
from pathlib import Path
from typing import Optional

import numpy as np
import pyqtgraph as pg

from pyirena._docs import docs_url
from pyirena.core.distributions import DIST_DEFAULTS, DIST_LABELS, DIST_PARAM_NAMES
from pyirena.core.form_factors import (
    CONTRAST_FREE_FORM_FACTORS,
    form_factor_param_defaults,
    form_factor_params,
    list_form_factors,
)
from pyirena.core.modeling import (
    POPULATION_PANEL_BLOCKS,
    DiffractionPeakPopulation,
    GuinierPorodPopulation,
    MassFractalPopulation,
    ModelingConfig,
    ModelingEngine,
    ModelingResult,
    SizeDistPopulation,
    SurfaceFractalPopulation,
    UnifiedLevelPopulation,
    population_from_dict,
)
from pyirena.gui._qt import (
    QApplication,
    QCheckBox,
    QColor,
    QComboBox,
    QDesktopServices,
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
    QThread,
    QTimer,
    QUrl,
    QVBoxLayout,
    QWidget,
    Signal,
)
from pyirena.gui.data_loading import DataFileLoaderRow
from pyirena.gui.fit_stamp import FitStampMixin
from pyirena.gui.plot_export import attach_plot_export, save_plot_image
from pyirena.gui.q_range_ui import QRangeFields
from pyirena.gui.report_buttons import make_report_buttons
from pyirena.gui.sas_plot import (
    RadiusAxisItem,
    add_plot_annotation,
    add_slope_line_menu,
    log_cursor_q,
    place_log_cursor,
    plot_iq_data,
    reset_user_view,
    set_robust_y_range,
    track_user_view,
)
from pyirena.gui.series import SeriesHostMixin, attach_series_drawer
from pyirena.gui.shortcuts import install_standard_shortcuts
from pyirena.gui.slit_smearing_ui import SlitSmearingMixin
from pyirena.gui.theme import apply_theme, set_button_role
from pyirena.gui.unified_fit import ScrubbableLineEdit, _SafeInfiniteLine
from pyirena.gui.window_state import install_window_state
from pyirena.io.nxcansas_modeling import save_modeling_results
from pyirena.state import StateManager

# ──────────────────────────────────────────────────────────────────────────────
# Constants
# ──────────────────────────────────────────────────────────────────────────────

N_POPULATIONS = 10

# Colors for each population's curve (P1 … P10)
POP_COLORS = [
    '#2980b9',  # P1  blue
    '#e74c3c',  # P2  red
    '#27ae60',  # P3  green
    '#8e44ad',  # P4  purple
    '#e67e22',  # P5  orange
    '#16a085',  # P6  teal
    '#c0392b',  # P7  dark red
    '#2471a3',  # P8  dark blue
    '#1e8449',  # P9  dark green
    '#6c3483',  # P10 dark purple
]

# Structure-factor display labels and their sf_params keys
SF_LABELS = {
    'none':          ('None (dilute)', []),
    'interferences': ('Interferences', ['eta', 'pack']),
    'hard_sphere':   ('Hard Sphere (P-Y)', ['radius', 'volume_fraction']),
}
SF_PARAM_LABELS = {
    'eta': 'Correlation dist. η [Å]',
    'pack': 'Packing factor',
    'radius': 'HS radius [Å]',
    'volume_fraction': 'Volume fraction',
}

# Form-factor display labels.  The *parameter lists* come from
# pyirena.core.form_factors (one source of truth, shared with api/control,
# which may not import from gui/); only the human labels live here.
_FF_DISPLAY_NAMES = {
    'sphere':               'Sphere',
    'spheroid':             'Spheroid',
    'cylinder_ar':          'Cylinder (Aspect Ratio)',
    'cylinder_length':      'Cylinder (Length)',
    'cs_sphere_by_core':    'Core-Shell Sphere (by core R)',
    'cs_sphere_by_shell':   'Core-Shell Sphere (by shell t)',
    'cs_sphere_by_total':   'Core-Shell Sphere (by total R)',
    'css_sphere_by_core':   'Core-Shell-Shell Sphere (by core R)',
    'cs_spheroid_by_core':  'Core-Shell Spheroid (by core R)',
    'cs_spheroid_by_total': 'Core-Shell Spheroid (by total R)',
}
FF_LABELS = {
    key: (_FF_DISPLAY_NAMES.get(key, key), form_factor_params(key))
    for key in list_form_factors()
}
FF_PARAM_LABELS = {
    'aspect_ratio':  'Aspect ratio (L/R)',
    'length':        'Length H [Å]',
    'sld_core':      'SLD core [10⁻⁶ Å⁻²]',
    'sld_shell':     'SLD shell [10⁻⁶ Å⁻²]',
    'sld_shell1':    'SLD shell 1 [10⁻⁶ Å⁻²]',
    'sld_shell2':    'SLD shell 2 [10⁻⁶ Å⁻²]',
    'sld_solvent':   'SLD solvent [10⁻⁶ Å⁻²]',
    't_shell':       'Shell thickness t [Å]',
    't_shell1':      'Shell 1 thickness t₁ [Å]',
    't_shell2':      'Shell 2 thickness t₂ [Å]',
    'r_core_fixed':  'Core radius R_core [Å]',
}
# Form-factor keys that embed SLDs — contrast is fixed at 1.0 and hidden
_CS_FF_KEYS = CONTRAST_FREE_FORM_FACTORS

# Unified Fit Level parameter definitions: (key, display_label, default, lo, hi, fit_default)
UF_PARAMS = [
    ('G',    'G [cm⁻¹]',        1.0,   1e-10, 1e10,  True),
    ('Rg',   'Rg [Å]',         10.0,   0.1,   1e6,   True),
    ('B',    'B [cm⁻¹ Å⁻ᴾ]',  1e-4,  1e-20, 1e10,  True),
    ('P',    'Power P',          4.0,   0.0,   6.0,   False),
    ('RgCO', 'RgCO [Å]',        0.0,   0.0,   1e6,   False),
]
UF_CORR_PARAMS = [
    ('ETA',  'ETA [Å]',        10.0,   0.1,   1e6,   False),
    ('PACK', 'Packing factor',   0.0,   0.0,   16.0,  False),
]

# Diffraction Peak parameter definitions
PEAK_PARAMS = [
    ('position',  'Position Q₀ [Å⁻¹]', 0.1,  0.001, 10.0,  True),
    ('amplitude', 'Amplitude [cm⁻¹]',  1.0,  0.0,   1e10,  True),
    ('width',     'Width σ [Å⁻¹]',    0.01, 1e-6,  10.0,  True),
    ('eta_voigt', 'η (mixing)',         0.5,  0.0,   1.0,   False),
]

# Guinier-Porod Level parameter definitions: (key, display_label, default, lo, hi, fit_default)
GP_PARAMS = [
    ('G',    'G [cm⁻¹]',       1.0,  1e-10, 1e10,  True),
    ('Rg1',  'Rg1 [Å]',       10.0,  0.1,   1e6,   True),
    ('s1',   'Slope s1',        0.0,  0.0,   3.0,   False),
    ('P',    'Power P',         4.0,  0.0,   6.0,   False),
    ('Rg2',  'Rg2 [Å]',       1e10,  0.1,   1e12,  False),
    ('s2',   'Slope s2',        0.0,  0.0,   3.0,   False),
    ('RgCO', 'RgCO [Å]',       0.0,  0.0,   1e6,   False),
]
GP_CORR_PARAMS = [
    ('ETA',  'ETA [Å]',       10.0,  0.1,   1e6,   False),
    ('PACK', 'Packing factor',  0.0,  0.0,   16.0,  False),
]

# Mass Fractal parameter definitions
MF_PARAMS = [
    ('Phi',      'Phi (vol. frac.)',   0.001, 1e-8, 1.0,   True),
    ('Radius',   'Radius [Å]',        50.0,  0.1,  1e6,   True),
    ('Beta',     'Aspect ratio β',     1.0,  0.01, 100.0, False),
    ('Dv',       'Fractal dim. Dv',    2.5,  1.0,  3.0,   True),
    ('Ksi',      'Ksi [Å]',          500.0,  1.0,  1e7,   True),
    ('Eta',      'Eta (fill factor)',  0.5,  0.3,  0.8,   False),
    ('Contrast', 'Contrast',           1.0,  0.0,  1e10,  False),
]

# Surface Fractal parameter definitions
SF_PARAMS = [
    ('Surface',  'Surface [cm⁻¹]',    1e4,  1.0,  1e12,  True),
    ('Ds',       'Fractal dim. Ds',    2.5,  2.0,  3.0,   True),
    ('Ksi',      'Ksi [Å]',          500.0, 1.0,  1e7,   True),
    ('Contrast', 'Contrast',           1.0,  0.0,  1e10,  False),
]
SF_POROD_PARAMS = [
    ('Qc',      'Qc [Å⁻¹]',          0.1,  0.001, 10.0,  False),
    ('QcWidth', 'Qc width (frac.)',    0.1,  0.01,  1.0,   False),
]

# All possible derived-quantity rows (shown in Derived Results panel)
_ALL_DERIVED_ROWS = [
    ('vol_mean_r',      'Vol-mean radius (Å)'),
    ('num_mean_r',      'Num-mean radius (Å)'),
    ('volume_fraction', 'Volume fraction'),
    ('specific_surface','Specific surface (Å⁻¹)'),
    ('Rg',              'Rg (Å)'),
    ('G',               'G [cm⁻¹]'),
    ('B',               'B [cm⁻¹ Å⁻ᴾ]'),
    ('P',               'Power P'),
    ('position',        'Peak centre Q₀ [Å⁻¹]'),
    ('amplitude',       'Amplitude [cm⁻¹]'),
    ('width',           'Width σ [Å⁻¹]'),
    ('invariant',       'Invariant [cm⁻⁴]'),
    # GP
    ('Rg1',             'Rg1 [Å]'),
    ('s1',              'Slope s1'),
    # MF
    ('Phi',             'Phi (vol. frac.)'),
    ('Radius',          'Radius [Å]'),
    ('Dv',              'Fractal dim. Dv'),
    ('Ksi',             'Ksi [Å]'),
    # SF
    ('Surface',         'Surface [cm⁻¹]'),
    ('Ds',              'Fractal dim. Ds'),
]

# ──────────────────────────────────────────────────────────────────────────────
# Small helper widgets
# ──────────────────────────────────────────────────────────────────────────────

def _sep(orientation='h') -> QFrame:
    """Thin horizontal or vertical separator line."""
    f = QFrame()
    if orientation == 'h':
        f.setFrameShape(QFrame.Shape.HLine)
    else:
        f.setFrameShape(QFrame.Shape.VLine)
    f.setFrameShadow(QFrame.Shadow.Sunken)
    f.setStyleSheet('color: #cccccc;')
    return f


def _is_checked(state) -> bool:
    """True when a ``QCheckBox.stateChanged`` payload means "checked".

    PySide6 delivers an ``int``; PyQt6 can deliver a ``Qt.CheckState``.  Both
    compare equal to ``Qt.CheckState.Checked.value`` (2), so normalise here
    rather than repeating the dance at every call site.
    """
    try:
        return int(state) == int(Qt.CheckState.Checked.value)
    except (TypeError, ValueError):
        return bool(state)


def _fmt(v: float) -> str:
    """Format float for display in parameter fields."""
    from pyirena.gui.fmt_utils import eng_fmt_edit
    return eng_fmt_edit(v, sig=4)


def _parse(text: str, default: float = 0.0) -> float:
    try:
        return float(text)
    except (ValueError, TypeError):
        return default


# ──────────────────────────────────────────────────────────────────────────────
# Population tab widget
# ──────────────────────────────────────────────────────────────────────────────

class PopulationTab(QWidget):
    """Widget for one population's parameters, shown inside a QTabWidget tab."""

    changed = Signal()   # emitted whenever any parameter changes

    def __init__(self, pop_index: int, parent=None):
        super().__init__(parent)
        self.pop_index = pop_index
        self._building = True   # suppress signals during construction

        self._row_widgets: dict = {}  # {key: (label, value, fit_cb, lo, hi)}
        self._sf_rows: dict = {}
        self._ff_rows: dict = {}
        self._uf_rows: dict = {}
        self._uf_corr_rows: dict = {}
        self._peak_rows: dict = {}
        self._gp_rows: dict = {}
        self._gp_corr_rows: dict = {}
        self._mf_rows: dict = {}
        self._sf2_rows: dict = {}        # surface fractal main rows
        self._sf2_porod_rows: dict = {}  # surface fractal Porod transition rows
        # Hard physical bounds per limit-field, keyed by id(lo_edit). Used by
        # fix_limits() to clamp the 0.2×…5× bracket without depending on the
        # user's current editable limits.
        self._hard_bounds: dict = {}
        self._dist_param_cache: dict = {}   # {dist_type: {key: (val, fit, lo, hi)}}
        self._last_dist_type: str = 'lognormal'

        self._build_ui()
        self._building = False

    # ── UI construction ──────────────────────────────────────────────────────

    def _build_ui(self):
        outer = QVBoxLayout(self)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── Enable toggle + label ──────────────────────────────────────────
        top_row = QHBoxLayout()
        self.use_cb = QCheckBox(f'Use P{self.pop_index + 1}')
        self.use_cb.setChecked(self.pop_index == 0)
        self.use_cb.setStyleSheet('font-weight: bold;')
        self.use_cb.stateChanged.connect(self._on_use_changed)
        top_row.addWidget(self.use_cb)
        top_row.addWidget(QLabel('Label:'))
        self.label_edit = QLineEdit()
        self.label_edit.setPlaceholderText('(optional description)')
        self.label_edit.textChanged.connect(self._on_label_changed)
        top_row.addWidget(self.label_edit)
        outer.addLayout(top_row)

        # Container that gets enabled/disabled as a group
        self._content = QWidget()
        self._content.setEnabled(self.pop_index == 0)
        c = QVBoxLayout(self._content)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        # ── Population type selector ───────────────────────────────────────
        type_row = QHBoxLayout()
        type_row.addWidget(QLabel('Population type:'))
        self.pop_type_combo = QComboBox()
        for key, label in [('size_dist',       'Size Distribution'),
                            ('unified_level',   'Unified Fit Level'),
                            ('diffraction_peak','Diffraction Peak'),
                            ('guinier_porod',   'Guinier-Porod Level'),
                            ('mass_fractal',    'Mass Fractal'),
                            ('surface_fractal', 'Surface Fractal')]:
            self.pop_type_combo.addItem(label, key)
        self.pop_type_combo.currentIndexChanged.connect(self._on_pop_type_changed)
        type_row.addWidget(self.pop_type_combo)
        type_row.addStretch()
        c.addLayout(type_row)
        c.addWidget(_sep())

        # ── Size distribution panel (existing content) ─────────────────────
        self._size_dist_panel = QWidget()
        self._build_size_dist_panel()
        c.addWidget(self._size_dist_panel)

        # ── Unified Fit Level panel ────────────────────────────────────────
        self._uf_panel = QWidget()
        self._build_uf_panel()
        self._uf_panel.setVisible(False)
        c.addWidget(self._uf_panel)

        # ── Diffraction Peak panel ─────────────────────────────────────────
        self._peak_panel = QWidget()
        self._build_peak_panel()
        self._peak_panel.setVisible(False)
        c.addWidget(self._peak_panel)

        # ── Guinier-Porod Level panel ──────────────────────────────────────
        self._gp_panel = QWidget()
        self._build_gp_panel()
        self._gp_panel.setVisible(False)
        c.addWidget(self._gp_panel)

        # ── Mass Fractal panel ─────────────────────────────────────────────
        self._mf_panel = QWidget()
        self._build_mf_panel()
        self._mf_panel.setVisible(False)
        c.addWidget(self._mf_panel)

        # ── Surface Fractal panel ──────────────────────────────────────────
        self._sf2_panel = QWidget()
        self._build_sf2_panel()
        self._sf2_panel.setVisible(False)
        c.addWidget(self._sf2_panel)

        # ── Derived results (read-only, filled after fit) ───────────────────
        self._derived_group = QGroupBox('Derived Results')
        self._derived_group.setVisible(False)
        dg_lay = QGridLayout(self._derived_group)
        dg_lay.setSpacing(3)
        _dr_style = 'color: #555; background: #f5f5f5; padding: 1px 4px; border-radius: 2px;'
        self._dr_labels: dict[str, QLabel] = {}
        for row_i, (key, display) in enumerate(_ALL_DERIVED_ROWS):
            dg_lay.addWidget(QLabel(display + ':'), row_i, 0)
            lbl = QLabel('—')
            lbl.setStyleSheet(_dr_style)
            dg_lay.addWidget(lbl, row_i, 1)
            self._dr_labels[key] = lbl
        c.addWidget(self._derived_group)

        c.addStretch()

        outer.addWidget(self._content)

        # ── Build initial parameter rows ───────────────────────────────────
        self._rebuild_dist_params()
        self._rebuild_ff_params()
        self._toggle_contrast_visibility()
        self._rebuild_sf_params()

    def _build_size_dist_panel(self):
        """Build size-distribution controls inside self._size_dist_panel."""
        c = QVBoxLayout(self._size_dist_panel)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        # Distribution type + # Bins on same row
        row = QHBoxLayout()
        row.addWidget(QLabel('Distribution:'))
        self.dist_combo = QComboBox()
        for key, label in DIST_LABELS.items():
            self.dist_combo.addItem(label, key)
        self.dist_combo.currentIndexChanged.connect(self._on_dist_changed)
        row.addWidget(self.dist_combo)
        row.addStretch()
        row.addWidget(QLabel('# Bins:'))
        self.nbins_spin = QSpinBox()
        self.nbins_spin.setRange(20, 2000)
        self.nbins_spin.setValue(200)
        self.nbins_spin.setFixedWidth(65)
        self.nbins_spin.valueChanged.connect(self._emit_changed)
        row.addWidget(self.nbins_spin)
        c.addLayout(row)

        # Parameter table
        self._param_group = QGroupBox('Distribution Parameters')
        self._param_grid = QGridLayout(self._param_group)
        self._param_grid.setSpacing(2)
        self._build_param_header(self._param_grid, 0)
        c.addWidget(self._param_group)

        # Volume / Number distribution (mutually exclusive)
        dist_type_row = QHBoxLayout()
        self.vol_dist_rb = QCheckBox('Volume dist.')
        self.vol_dist_rb.setChecked(True)
        self.vol_dist_rb.stateChanged.connect(self._on_vol_dist_changed)
        dist_type_row.addWidget(self.vol_dist_rb)
        self.num_dist_rb = QCheckBox('Number dist.')
        self.num_dist_rb.setChecked(False)
        self.num_dist_rb.stateChanged.connect(self._on_num_dist_changed)
        dist_type_row.addWidget(self.num_dist_rb)
        dist_type_row.addStretch()
        c.addLayout(dist_type_row)

        c.addWidget(_sep())

        # Form factor
        ff_group = QGroupBox('Form Factor')
        ff_layout = QVBoxLayout(ff_group)
        ff_layout.setSpacing(2)

        ff_row = QHBoxLayout()
        ff_row.addWidget(QLabel('Shape:'))
        self.ff_combo = QComboBox()
        for key, (label, _) in FF_LABELS.items():
            self.ff_combo.addItem(label, key)
        self.ff_combo.currentIndexChanged.connect(self._on_ff_changed)
        ff_row.addWidget(self.ff_combo)
        ff_row.addStretch()
        ff_layout.addLayout(ff_row)

        self._ff_grid = QGridLayout()
        self._ff_grid.setSpacing(2)
        ff_layout.addLayout(self._ff_grid)
        c.addWidget(ff_group)

        # Structure factor
        sf_group = QGroupBox('Structure Factor')
        sf_layout = QVBoxLayout(sf_group)
        sf_layout.setSpacing(2)

        sf_row = QHBoxLayout()
        sf_row.addWidget(QLabel('Type:'))
        self.sf_combo = QComboBox()
        for key, (label, _) in SF_LABELS.items():
            self.sf_combo.addItem(label, key)
        self.sf_combo.currentIndexChanged.connect(self._on_sf_changed)
        sf_row.addWidget(self.sf_combo)
        sf_row.addStretch()
        sf_layout.addLayout(sf_row)

        self._sf_grid = QGridLayout()
        self._sf_grid.setSpacing(2)
        sf_layout.addLayout(self._sf_grid)
        c.addWidget(sf_group)

        c.addWidget(_sep())

        # Contrast / Scale / Volume fraction
        phys_group = QGroupBox('Physical Parameters')
        phys_lay = QGridLayout(phys_group)
        phys_lay.setSpacing(3)

        self._contrast_label = QLabel('Contrast (Δρ)² [10²⁰ cm⁻⁴]:')
        phys_lay.addWidget(self._contrast_label, 0, 0)
        self.contrast_edit = ScrubbableLineEdit()
        self.contrast_edit.setText('1.0')
        self.contrast_edit.setFixedWidth(90)
        self.contrast_edit.editingFinished.connect(self._emit_changed)
        self.contrast_edit.editingFinished.connect(
            lambda: self._update_single_row_limits(
                self.contrast_edit, self.contrast_lo_edit, self.contrast_hi_edit))
        phys_lay.addWidget(self.contrast_edit, 0, 1)
        self.contrast_fit_cb = QCheckBox('Fit')
        # Contrast and Scale are degenerate: I(q) enters the model only through
        # the product Contrast x Scale, so fitting both leaves the fit with an
        # unconstrained direction and the covariance matrix singular.  At most
        # one may be fitted — see _on_contrast_fit_changed.
        self.contrast_fit_cb.setToolTip(
            'Fit the contrast (Δρ)².\n'
            'Contrast and Scale have the same effect on the model, so only one\n'
            'of the two can be fitted — checking this unchecks Scale.')
        self.contrast_fit_cb.stateChanged.connect(self._on_contrast_fit_changed)
        phys_lay.addWidget(self.contrast_fit_cb, 0, 2)
        self.contrast_lo_edit = ScrubbableLineEdit()
        self.contrast_lo_edit.setText('0.0')
        self.contrast_lo_edit.setFixedWidth(70)
        self.contrast_lo_edit.editingFinished.connect(self._emit_changed)
        phys_lay.addWidget(self.contrast_lo_edit, 0, 3)
        self.contrast_hi_edit = ScrubbableLineEdit()
        self.contrast_hi_edit.setText('1e10')
        self.contrast_hi_edit.setFixedWidth(70)
        self.contrast_hi_edit.editingFinished.connect(self._emit_changed)
        phys_lay.addWidget(self.contrast_hi_edit, 0, 4)

        # The scale is the volume fraction φ (1.5.0; it was labelled
        # Vf(1−Vf) and a separate row showed the root). Year-end review 52.
        phys_lay.addWidget(QLabel('Volume fraction (Vf):'), 1, 0)
        self.scale_edit = ScrubbableLineEdit()
        self.scale_edit.setText('0.001')
        self.scale_edit.setFixedWidth(90)
        self.scale_edit.editingFinished.connect(self._on_scale_changed)
        phys_lay.addWidget(self.scale_edit, 1, 1)
        self.scale_fit_cb = QCheckBox('Fit')
        self.scale_fit_cb.setChecked(True)
        self.scale_fit_cb.setToolTip(
            'Fit the volume fraction Vf of this population.\n'
            'Vf and Contrast have the same effect on the model, so only one\n'
            'of the two can be fitted — checking this unchecks Contrast.')
        self.scale_fit_cb.stateChanged.connect(self._on_scale_fit_changed)
        phys_lay.addWidget(self.scale_fit_cb, 1, 2)
        self.scale_lo_edit = ScrubbableLineEdit()
        self.scale_lo_edit.setText('1e-8')
        self.scale_lo_edit.setFixedWidth(70)
        self.scale_lo_edit.editingFinished.connect(self._emit_changed)
        phys_lay.addWidget(self.scale_lo_edit, 1, 3)
        self.scale_hi_edit = ScrubbableLineEdit()
        self.scale_hi_edit.setText('1.0')
        self.scale_hi_edit.setFixedWidth(70)
        self.scale_hi_edit.editingFinished.connect(self._emit_changed)
        phys_lay.addWidget(self.scale_hi_edit, 1, 4)

        # Register hard bounds for contrast and scale so _update_single_row_limits
        # can clamp the auto-bracket when the user edits these custom fields.
        self._hard_bounds[id(self.contrast_lo_edit)] = (0.0, 1e10)
        self._hard_bounds[id(self.scale_lo_edit)]    = (1e-8, 1.0)


        c.addWidget(phys_group)

    def _build_uf_panel(self):
        """Build Unified Fit Level controls inside self._uf_panel."""
        c = QVBoxLayout(self._uf_panel)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        uf_group = QGroupBox('Unified Fit Level Parameters')
        uf_lay = QVBoxLayout(uf_group)
        uf_grid = QGridLayout()
        uf_grid.setSpacing(2)
        self._build_param_header(uf_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(UF_PARAMS, start=1):
            self._add_param_row(uf_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._uf_rows)
        uf_lay.addLayout(uf_grid)
        c.addWidget(uf_group)

        # When the user enters G=0 (or essentially 0), force Rg=1e10 and
        # uncheck both Fit? checkboxes — same behavior the Unified Fit
        # tool enforces (see unified_fit.py::_on_g_changed).  This keeps the
        # Guinier term `G·exp(-q²Rg²/3)` numerically inert and prevents the
        # fitter from drifting on a parameter that can't contribute.
        g_val_edit = self._uf_rows['G'][1]
        g_val_edit.editingFinished.connect(self._on_uf_g_changed)

        corr_row = QHBoxLayout()
        self.uf_corr_cb = QCheckBox('Correlations (Born-Green)')
        self.uf_corr_cb.stateChanged.connect(self._on_uf_corr_changed)
        corr_row.addWidget(self.uf_corr_cb)
        corr_row.addStretch()
        c.addLayout(corr_row)

        self._uf_corr_group = QGroupBox('Correlation Parameters')
        corr_lay = QVBoxLayout(self._uf_corr_group)
        corr_grid = QGridLayout()
        corr_grid.setSpacing(2)
        self._build_param_header(corr_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(UF_CORR_PARAMS, start=1):
            self._add_param_row(corr_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._uf_corr_rows)
        corr_lay.addLayout(corr_grid)
        self._uf_corr_group.setVisible(False)
        c.addWidget(self._uf_corr_group)
        c.addStretch()

    def _on_uf_g_changed(self):
        """
        If the user sets G = 0 (or below 1e-10) on a Unified Fit Level
        population, force Rg to 1e10 and uncheck both Fit? boxes.  Mirrors
        the same behavior in the standalone Unified Fit tool
        (`unified_fit.py::_on_g_changed`).  Without this, the fitter can
        oscillate on Rg when the Guinier amplitude is zero.
        """
        try:
            g_text = self._uf_rows['G'][1].text() or '0'
            g_value = float(g_text)
        except (ValueError, KeyError):
            return
        if g_value < 1e-10:
            # Force Rg = 1e10 (Guinier term decays instantly to zero)
            self._uf_rows['Rg'][1].setText(_fmt(1e10))
            # Uncheck Fit? for both G and Rg
            self._uf_rows['G'][2].setChecked(False)
            self._uf_rows['Rg'][2].setChecked(False)
            # Normalize the displayed G value to "0"
            self._uf_rows['G'][1].setText('0')
            self._emit_changed()

    def _build_peak_panel(self):
        """Build Diffraction Peak controls inside self._peak_panel."""
        c = QVBoxLayout(self._peak_panel)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        type_row = QHBoxLayout()
        type_row.addWidget(QLabel('Peak shape:'))
        self.peak_type_combo = QComboBox()
        for key, label in [('gaussian', 'Gaussian'),
                            ('lorentzian', 'Lorentzian'),
                            ('voigt', 'pseudo-Voigt')]:
            self.peak_type_combo.addItem(label, key)
        self.peak_type_combo.currentIndexChanged.connect(self._on_peak_type_changed)
        type_row.addWidget(self.peak_type_combo)
        type_row.addStretch()
        c.addLayout(type_row)

        peak_group = QGroupBox('Peak Parameters')
        peak_lay = QVBoxLayout(peak_group)
        peak_grid = QGridLayout()
        peak_grid.setSpacing(2)
        self._build_param_header(peak_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(PEAK_PARAMS, start=1):
            self._add_param_row(peak_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._peak_rows)
        peak_lay.addLayout(peak_grid)
        c.addWidget(peak_group)
        c.addStretch()

        # eta_voigt is hidden unless pseudo-Voigt
        self._update_peak_eta_visibility()

    def _build_gp_panel(self):
        """Build Guinier-Porod Level controls inside self._gp_panel."""
        c = QVBoxLayout(self._gp_panel)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        gp_group = QGroupBox('Guinier-Porod Level Parameters')
        gp_lay = QVBoxLayout(gp_group)
        gp_grid = QGridLayout()
        gp_grid.setSpacing(2)
        self._build_param_header(gp_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(GP_PARAMS, start=1):
            self._add_param_row(gp_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._gp_rows)
        gp_lay.addLayout(gp_grid)
        c.addWidget(gp_group)

        corr_row = QHBoxLayout()
        self.gp_corr_cb = QCheckBox('Correlations (Born-Green)')
        self.gp_corr_cb.stateChanged.connect(self._on_gp_corr_changed)
        corr_row.addWidget(self.gp_corr_cb)
        corr_row.addStretch()
        c.addLayout(corr_row)

        self._gp_corr_group = QGroupBox('Correlation Parameters')
        corr_lay = QVBoxLayout(self._gp_corr_group)
        corr_grid = QGridLayout()
        corr_grid.setSpacing(2)
        self._build_param_header(corr_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(GP_CORR_PARAMS, start=1):
            self._add_param_row(corr_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._gp_corr_rows)
        corr_lay.addLayout(corr_grid)
        self._gp_corr_group.setVisible(False)
        c.addWidget(self._gp_corr_group)
        c.addStretch()

    def _build_mf_panel(self):
        """Build Mass Fractal controls inside self._mf_panel."""
        c = QVBoxLayout(self._mf_panel)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        mf_group = QGroupBox('Mass Fractal Parameters')
        mf_lay = QVBoxLayout(mf_group)
        mf_grid = QGridLayout()
        mf_grid.setSpacing(2)
        self._build_param_header(mf_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(MF_PARAMS, start=1):
            self._add_param_row(mf_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._mf_rows)
        mf_lay.addLayout(mf_grid)
        c.addWidget(mf_group)
        c.addStretch()

    def _build_sf2_panel(self):
        """Build Surface Fractal controls inside self._sf2_panel."""
        c = QVBoxLayout(self._sf2_panel)
        c.setContentsMargins(0, 0, 0, 0)
        c.setSpacing(4)

        sf_group = QGroupBox('Surface Fractal Parameters')
        sf_lay = QVBoxLayout(sf_group)
        sf_grid = QGridLayout()
        sf_grid.setSpacing(2)
        self._build_param_header(sf_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(SF_PARAMS, start=1):
            self._add_param_row(sf_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._sf2_rows)
        sf_lay.addLayout(sf_grid)
        c.addWidget(sf_group)

        porod_row = QHBoxLayout()
        self.sf2_porod_cb = QCheckBox('Porod transition at Qc')
        self.sf2_porod_cb.stateChanged.connect(self._on_sf2_porod_changed)
        porod_row.addWidget(self.sf2_porod_cb)
        porod_row.addStretch()
        c.addLayout(porod_row)

        self._sf2_porod_group = QGroupBox('Porod Transition Parameters')
        porod_lay = QVBoxLayout(self._sf2_porod_group)
        porod_grid = QGridLayout()
        porod_grid.setSpacing(2)
        self._build_param_header(porod_grid, 0)
        for row_i, (key, label, default, lo, hi, fit_default) in enumerate(SF_POROD_PARAMS, start=1):
            self._add_param_row(porod_grid, row_i, key, label,
                                default, fit_default, lo, hi, self._sf2_porod_rows)
        porod_lay.addLayout(porod_grid)
        self._sf2_porod_group.setVisible(False)
        c.addWidget(self._sf2_porod_group)
        c.addStretch()

    def _build_param_header(self, grid: QGridLayout, start_row: int):
        hdr_style = 'font-weight: bold; font-size: 10px;'
        for col, text in enumerate(['Parameter', 'Value', 'Fit?', 'Min', 'Max']):
            lbl = QLabel(text)
            lbl.setStyleSheet(hdr_style)
            grid.addWidget(lbl, start_row, col)

    def _add_param_row(self, grid: QGridLayout, row: int, key: str, label: str,
                       value: float, fit: bool, lo: float, hi: float,
                       store: dict) -> dict:
        """Add a parameter row to *grid* and register widgets in *store*."""
        lbl = QLabel(label)
        val_edit = ScrubbableLineEdit(_fmt(value))
        val_edit.setFixedWidth(90)
        val_edit.editingFinished.connect(self._emit_changed)

        fit_cb = QCheckBox()
        fit_cb.setChecked(fit)
        fit_cb.stateChanged.connect(self._emit_changed)

        lo_edit = ScrubbableLineEdit(_fmt(lo))
        lo_edit.setFixedWidth(80)
        lo_edit.editingFinished.connect(self._emit_changed)

        hi_edit = ScrubbableLineEdit(_fmt(hi))
        hi_edit.setFixedWidth(80)
        hi_edit.editingFinished.connect(self._emit_changed)

        grid.addWidget(lbl,      row, 0)
        grid.addWidget(val_edit, row, 1)
        grid.addWidget(fit_cb,   row, 2)
        grid.addWidget(lo_edit,  row, 3)
        grid.addWidget(hi_edit,  row, 4)

        store[key] = (lbl, val_edit, fit_cb, lo_edit, hi_edit)
        # Remember the parameter's hard physical bounds (the lo/hi passed in
        # at construction, which come from the per-type default-limit tables).
        # "Fix limits?" clamps its 0.2×…5× bracket to these hard bounds — never
        # to the user's current editable limits, so the button always resets
        # the bracket even when the user has already narrowed the fields.
        self._hard_bounds[id(lo_edit)] = (lo, hi)
        # Auto-update limits when the value changes (scrub or Enter), matching
        # the Unified Fit tool's behaviour.  Uses the same bracket + hard-bound
        # clamping as fix_limits(), but for this single row only.
        val_edit.editingFinished.connect(
            lambda ve=val_edit, le=lo_edit, he=hi_edit:
                self._update_single_row_limits(ve, le, he)
        )
        return store

    # ── Dynamic parameter rebuilding ─────────────────────────────────────────

    def _clear_grid(self, grid: QGridLayout):
        while grid.count():
            item = grid.takeAt(0)
            if item.widget():
                item.widget().deleteLater()

    def _rebuild_dist_params(self):
        """Rebuild distribution parameter rows for the current dist_type."""
        self._clear_grid(self._param_grid)
        self._row_widgets.clear()
        dist_type = self.dist_combo.currentData() or 'lognormal'
        defaults = DIST_DEFAULTS.get(dist_type, {})
        param_names = DIST_PARAM_NAMES.get(dist_type, [])

        self._build_param_header(self._param_grid, 0)
        for row_i, pname in enumerate(param_names, start=1):
            dval = defaults.get(pname, 1.0)
            lo, hi = self._default_dist_limits(pname, dval)
            self._add_param_row(
                self._param_grid, row_i, pname, pname.replace('_', ' ').title(),
                dval, False, lo, hi, self._row_widgets,
            )

        # Restore cached values if available for this dist type
        if dist_type in self._dist_param_cache:
            cached = self._dist_param_cache[dist_type]
            for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._row_widgets.items():
                if key in cached:
                    v, fit, lo, hi = cached[key]
                    val_edit.setText(_fmt(v))
                    fit_cb.setChecked(fit)
                    lo_edit.setText(_fmt(lo))
                    hi_edit.setText(_fmt(hi))

    def _default_dist_limits(self, pname: str, val: float) -> tuple:
        default_limits = {
            'mean_size':  (1.0, 1e6),
            'width':      (0.01, 1e5),
            'min_size':   (0.0, 1e6),
            'sdeviation': (0.01, 5.0),
            'location':   (1.0, 1e6),
            'parameter':  (2.01, 2.99),
        }
        return default_limits.get(pname, (0.0, 1e10))

    def _rebuild_ff_params(self):
        self._clear_grid(self._ff_grid)
        self._ff_rows.clear()
        ff_key = self.ff_combo.currentData() or 'sphere'
        _, extra_keys = FF_LABELS.get(ff_key, ('', []))
        for row_i, pname in enumerate(extra_keys):
            label = FF_PARAM_LABELS.get(pname, pname)
            val, lo, hi = form_factor_param_defaults(pname)
            self._add_param_row(
                self._ff_grid, row_i, pname, label,
                val, False, lo, hi, self._ff_rows,
            )

    def _rebuild_sf_params(self):
        self._clear_grid(self._sf_grid)
        self._sf_rows.clear()
        sf_key = self.sf_combo.currentData() or 'none'
        _, sf_param_keys = SF_LABELS.get(sf_key, ('', []))
        defaults = {'eta': 100.0, 'pack': 0.1, 'radius': 50.0, 'volume_fraction': 0.1}
        limits = {
            'eta':             (1.0, 1e6),
            'pack':            (0.0, 16.0),
            'radius':          (1.0, 1e6),
            'volume_fraction': (0.0, 0.74),
        }
        for row_i, pname in enumerate(sf_param_keys):
            label = SF_PARAM_LABELS.get(pname, pname)
            dval = defaults.get(pname, 1.0)
            lo, hi = limits.get(pname, (0.0, 1e10))
            self._add_param_row(
                self._sf_grid, row_i, pname, label,
                dval, False, lo, hi, self._sf_rows,
            )

    # ── Signal handlers ──────────────────────────────────────────────────────

    def _on_pop_type_changed(self, _=None):
        if self._building:
            return
        pt = self.pop_type_combo.currentData() or 'size_dist'
        self._size_dist_panel.setVisible(pt == 'size_dist')
        self._uf_panel.setVisible(pt == 'unified_level')
        self._peak_panel.setVisible(pt == 'diffraction_peak')
        self._gp_panel.setVisible(pt == 'guinier_porod')
        self._mf_panel.setVisible(pt == 'mass_fractal')
        self._sf2_panel.setVisible(pt == 'surface_fractal')
        self._emit_changed()

    def _on_uf_corr_changed(self, _=None):
        if self._building:
            return
        self._uf_corr_group.setVisible(self.uf_corr_cb.isChecked())
        self._emit_changed()

    def _on_gp_corr_changed(self, _=None):
        if self._building:
            return
        self._gp_corr_group.setVisible(self.gp_corr_cb.isChecked())
        self._emit_changed()

    def _on_sf2_porod_changed(self, _=None):
        if self._building:
            return
        self._sf2_porod_group.setVisible(self.sf2_porod_cb.isChecked())
        self._emit_changed()

    def _on_peak_type_changed(self, _=None):
        if self._building:
            return
        self._update_peak_eta_visibility()
        self._emit_changed()

    def _update_peak_eta_visibility(self):
        is_voigt = (self.peak_type_combo.currentData() == 'voigt')
        if 'eta_voigt' in self._peak_rows:
            for w in self._peak_rows['eta_voigt']:
                w.setVisible(is_voigt)

    def _on_use_changed(self, state):
        enabled = (state == Qt.CheckState.Checked.value
                   if hasattr(Qt.CheckState, 'Checked')
                   else state == 2)
        self._content.setEnabled(enabled)
        self._emit_changed()

    def _on_label_changed(self, _=None):
        if not self._building:
            self.changed.emit()   # parent updates tab text

    def _on_dist_changed(self, _=None):
        if self._building:
            return
        # Save current params before the switch
        if self._row_widgets:
            cache = {}
            for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._row_widgets.items():
                cache[key] = (_parse(val_edit.text(), 1.0), fit_cb.isChecked(),
                              _parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10))
            self._dist_param_cache[self._last_dist_type] = cache
        self._last_dist_type = self.dist_combo.currentData() or 'lognormal'
        self._rebuild_dist_params()
        self._emit_changed()

    def _toggle_contrast_visibility(self):
        """Show or hide the contrast row depending on the selected form factor.

        Core-shell form factors embed SLDs directly, so contrast must be
        fixed at 1.0 and is not user-editable.  Hiding the row prevents
        confusion about which contrast parameter to set.
        """
        ff_key = self.ff_combo.currentData() or 'sphere'
        is_cs = ff_key in _CS_FF_KEYS
        visible = not is_cs
        self._contrast_label.setVisible(visible)
        self.contrast_edit.setVisible(visible)
        self.contrast_fit_cb.setVisible(visible)
        if is_cs:
            # Force contrast to 1.0 (SLDs carry the contrast)
            self.contrast_edit.setText('1.0')
            self.contrast_fit_cb.setChecked(False)

    def _on_ff_changed(self, _=None):
        if self._building:
            return
        self._rebuild_ff_params()
        self._toggle_contrast_visibility()
        self._emit_changed()

    def _on_sf_changed(self, _=None):
        if self._building:
            return
        self._rebuild_sf_params()
        self._emit_changed()

    def _on_vol_dist_changed(self, state):
        """Vol-dist and num-dist are mutually exclusive; always one must be on."""
        if self._building:
            return
        checked = _is_checked(state)
        self._building = True
        if checked:
            self.num_dist_rb.setChecked(False)
        else:
            # Unchecking vol → auto-check num so one is always on
            self.num_dist_rb.setChecked(True)
        self._building = False
        self._emit_changed()

    def _on_num_dist_changed(self, state):
        """Num-dist and vol-dist are mutually exclusive; always one must be on."""
        if self._building:
            return
        checked = _is_checked(state)
        self._building = True
        if checked:
            self.vol_dist_rb.setChecked(False)
        else:
            # Unchecking num → auto-check vol so one is always on
            self.vol_dist_rb.setChecked(True)
        self._building = False
        self._emit_changed()

    def _on_contrast_fit_changed(self, state):
        """Contrast and Scale are degenerate — fitting both is not allowed.

        The size-distribution model intensity scales as ``Contrast × Scale``,
        so the two parameters are perfectly correlated: a fit that frees both
        has a flat direction, and the least-squares solver either wanders or
        returns a singular covariance (meaningless uncertainties).  Neither
        fitted is fine — that is just a fixed prefactor — so the rule is "at
        most one", with the box the user just ticked winning.
        """
        if self._building:
            return
        if _is_checked(state):
            self._building = True
            self.scale_fit_cb.setChecked(False)
            self._building = False
        self._emit_changed()

    def _on_scale_fit_changed(self, state):
        """Mirror of :meth:`_on_contrast_fit_changed` — last box ticked wins."""
        if self._building:
            return
        if _is_checked(state):
            self._building = True
            self.contrast_fit_cb.setChecked(False)
            self._building = False
        self._emit_changed()

    def _enforce_contrast_scale_exclusive(self):
        """Normalise a loaded state that has both Fit boxes checked.

        Setups written before the exclusivity rule (or hand-edited JSON) can
        carry ``fit_contrast`` and ``fit_scale`` both true.  Keep Scale, which
        is what the panel defaults to fitting, and drop Contrast.
        """
        if self.contrast_fit_cb.isChecked() and self.scale_fit_cb.isChecked():
            was_building, self._building = self._building, True
            self.contrast_fit_cb.setChecked(False)
            self._building = was_building

    def _on_scale_changed(self):
        self._update_single_row_limits(
            self.scale_edit, self.scale_lo_edit, self.scale_hi_edit)
        self._emit_changed()

    def _emit_changed(self, *_):
        if not self._building:
            self.changed.emit()

    # ── Public accessors for background prefit (used by ModelingPanel) ─────────

    def current_pop_type(self) -> str:
        """Return the selected population type key (e.g. 'unified_level')."""
        return self.pop_type_combo.currentData() or 'size_dist'

    def is_unified_level(self) -> bool:
        """True when this tab is a Unified Fit Level population."""
        return self.current_pop_type() == 'unified_level'

    def uf_p_is_fit(self) -> bool:
        """True if the Unified-Level P parameter's 'Fit?' box is checked."""
        row = self._uf_rows.get('P')
        return bool(row[2].isChecked()) if row is not None else True

    def uf_current_p(self, default: float = 4.0) -> float:
        """Return the current Unified-Level P value from its edit field."""
        row = self._uf_rows.get('P')
        if row is None:
            return default
        try:
            return float(row[1].text())
        except (ValueError, TypeError):
            return default

    def set_uf_power_law(self, B: float, P: float | None = None):
        """Write prefit B (and optionally P) into the Unified-Level widgets."""
        b_row = self._uf_rows.get('B')
        if b_row is not None:
            b_row[1].setText(_fmt(B))
        if P is not None:
            p_row = self._uf_rows.get('P')
            if p_row is not None:
                p_row[1].setText(_fmt(P))
        self._emit_changed()

    def set_derived(self, derived: dict):
        """Populate the Derived Results panel with post-fit computed quantities."""
        if not derived:
            self._derived_group.setVisible(False)
            return
        from pyirena.gui.fmt_utils import eng_fmt
        for key, lbl in self._dr_labels.items():
            val = derived.get(key)
            lbl.setText(eng_fmt(val, sig=5) if val is not None else '—')
        self._derived_group.setVisible(True)

    def clear_derived(self):
        """Hide the Derived Results panel (e.g. after Revert)."""
        self._derived_group.setVisible(False)

    # ── No-limits mode ───────────────────────────────────────────────────────

    def set_no_limits(self, no_limits: bool):
        """Show/hide min/max columns based on global 'No limits' checkbox."""
        for store in (self._row_widgets, self._ff_rows, self._sf_rows,
                      self._uf_rows, self._uf_corr_rows, self._peak_rows,
                      self._gp_rows, self._gp_corr_rows,
                      self._mf_rows,
                      self._sf2_rows, self._sf2_porod_rows):
            for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in store.items():
                lo_edit.setVisible(not no_limits)
                hi_edit.setVisible(not no_limits)
        for lo_w, hi_w in ((self.scale_lo_edit, self.scale_hi_edit),
                           (self.contrast_lo_edit, self.contrast_hi_edit)):
            lo_w.setVisible(not no_limits)
            hi_w.setVisible(not no_limits)

    def _update_single_row_limits(self, val_edit, lo_edit, hi_edit):
        """Apply the 0.2×…5× bracket to one parameter row.

        Called automatically when the user changes a value (scrub or Enter)
        so that the fit limits track the current value, matching the Unified
        Fit tool's behaviour.  Uses the same hard-bound clamping as
        ``fix_limits()`` so naturally-restricted params stay in valid ranges.
        Skips zero values (limit stays wherever the user left it).
        """
        try:
            v = float(val_edit.text())
        except (ValueError, TypeError):
            return
        hard_lo, hard_hi = self._hard_bounds.get(id(lo_edit), (-np.inf, np.inf))
        if v > 0:
            b_lo, b_hi = v * 0.2, v * 5.0
        elif v < 0:
            b_lo, b_hi = v * 5.0, v * 0.2
        else:
            return  # zero: leave existing limits
        new_lo = max(b_lo, hard_lo)
        new_hi = min(b_hi, hard_hi)
        if not (new_lo < new_hi):
            new_lo, new_hi = hard_lo, hard_hi
        lo_edit.setText(_fmt(new_lo))
        hi_edit.setText(_fmt(new_hi))

    def fix_limits(self):
        """Set every parameter's fit limits to a ≈0.2× … 5× bracket around its
        current value.

        The bracket is clamped only to the parameter's *hard physical bounds*
        (the per-type default-limit tables captured at row construction) — never
        to the user's current editable limits.  This means the button always
        resets the bracket to 0.2×…5×, even when the user has previously
        narrowed the fields (the earlier behaviour clamped against the current
        limits, so a no-op resulted whenever they were already tighter than the
        bracket).  Clamping to hard bounds still keeps naturally-restricted
        params (power-law exponents, fractal dimensions, deviations) valid.
        """
        for store in (self._row_widgets, self._ff_rows, self._sf_rows,
                      self._uf_rows, self._uf_corr_rows, self._peak_rows,
                      self._gp_rows, self._gp_corr_rows,
                      self._mf_rows,
                      self._sf2_rows, self._sf2_porod_rows):
            for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in store.items():
                try:
                    v = float(val_edit.text())
                except (ValueError, TypeError):
                    continue

                hard_lo, hard_hi = self._hard_bounds.get(
                    id(lo_edit), (-np.inf, np.inf))

                if v > 0:
                    b_lo, b_hi = v * 0.2, v * 5.0
                elif v < 0:
                    b_lo, b_hi = v * 5.0, v * 0.2
                else:
                    continue  # zero: leave existing limits

                new_lo = max(b_lo, hard_lo)
                new_hi = min(b_hi, hard_hi)
                if not (new_lo < new_hi):
                    new_lo, new_hi = hard_lo, hard_hi

                lo_edit.setText(_fmt(new_lo))
                hi_edit.setText(_fmt(new_hi))

        # Also fix limits for scale and contrast (custom widgets, not in row
        # dicts). Same rule: bracket clamped to hard bounds only.
        for val_edit, lo_edit, hi_edit, hard_lo, hard_hi in (
            (self.scale_edit,    self.scale_lo_edit,    self.scale_hi_edit,    1e-8, 1.0),
            (self.contrast_edit, self.contrast_lo_edit, self.contrast_hi_edit, 0.0,  1e10),
        ):
            try:
                v = float(val_edit.text())
            except (ValueError, TypeError):
                continue
            if v <= 0:
                continue
            new_lo = max(v * 0.2, hard_lo)
            new_hi = min(v * 5.0, hard_hi)
            if not (new_lo < new_hi):
                new_lo, new_hi = hard_lo, hard_hi
            lo_edit.setText(_fmt(new_lo))
            hi_edit.setText(_fmt(new_hi))

    # ── Read/write population state ──────────────────────────────────────────

    def to_population(self):
        """Return the active population dataclass (dispatch on pop_type)."""
        pt = self.pop_type_combo.currentData() or 'size_dist'
        if pt == 'unified_level':
            return self._read_uf_population()
        if pt == 'diffraction_peak':
            return self._read_peak_population()
        if pt == 'guinier_porod':
            return self._read_gp_population()
        if pt == 'mass_fractal':
            return self._read_mf_population()
        if pt == 'surface_fractal':
            return self._read_sf2_population()
        return self._read_size_dist_population()

    def _read_size_dist_population(self) -> SizeDistPopulation:
        """Read size-distribution widgets → SizeDistPopulation dataclass."""
        pop = SizeDistPopulation()
        pop.enabled = self.use_cb.isChecked()
        pop.dist_type = self.dist_combo.currentData() or 'lognormal'

        # Distribution params
        pop.dist_params = {}
        pop.dist_params_fit = {}
        pop.dist_params_limits = {}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._row_widgets.items():
            pop.dist_params[key] = _parse(val_edit.text(), 1.0)
            pop.dist_params_fit[key] = fit_cb.isChecked()
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            pop.dist_params_limits[key] = (lo, hi)

        # Form factor
        pop.form_factor = self.ff_combo.currentData() or 'sphere'
        pop.ff_params = {}
        pop.ff_params_fit = {}
        pop.ff_params_limits = {}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._ff_rows.items():
            pop.ff_params[key] = _parse(val_edit.text(), 1.0)
            pop.ff_params_fit[key] = fit_cb.isChecked()
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            pop.ff_params_limits[key] = (lo, hi)

        # Structure factor
        pop.structure_factor = self.sf_combo.currentData() or 'none'
        pop.sf_params = {}
        pop.sf_params_fit = {}
        pop.sf_params_limits = {}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf_rows.items():
            pop.sf_params[key] = _parse(val_edit.text(), 1.0)
            pop.sf_params_fit[key] = fit_cb.isChecked()
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            pop.sf_params_limits[key] = (lo, hi)

        ff_key = self.ff_combo.currentData() or 'sphere'
        if ff_key in _CS_FF_KEYS:
            pop.contrast = 1.0
            pop.fit_contrast = False
            pop.contrast_limits = (0.0, 1e10)
        else:
            pop.contrast = _parse(self.contrast_edit.text(), 1.0)
            pop.fit_contrast = self.contrast_fit_cb.isChecked()
            pop.contrast_limits = (
                _parse(self.contrast_lo_edit.text(), 0.0),
                _parse(self.contrast_hi_edit.text(), 1e10),
            )
        pop.scale = _parse(self.scale_edit.text(), 0.001)
        pop.fit_scale = self.scale_fit_cb.isChecked()
        pop.scale_limits = (
            _parse(self.scale_lo_edit.text(), 1e-8),
            _parse(self.scale_hi_edit.text(), 1.0),
        )
        pop.use_number_dist = self.num_dist_rb.isChecked()
        pop.n_bins = self.nbins_spin.value()
        pop.label = self.label_edit.text().strip()
        return pop

    def _read_uf_population(self) -> UnifiedLevelPopulation:
        """Read Unified Fit Level widgets → UnifiedLevelPopulation dataclass."""
        pop = UnifiedLevelPopulation()
        pop.enabled = self.use_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.correlations = self.uf_corr_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_corr_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.label = self.label_edit.text().strip()
        return pop

    def _read_peak_population(self) -> DiffractionPeakPopulation:
        """Read Diffraction Peak widgets → DiffractionPeakPopulation dataclass."""
        pop = DiffractionPeakPopulation()
        pop.enabled = self.use_cb.isChecked()
        pop.peak_type = self.peak_type_combo.currentData() or 'gaussian'
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._peak_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.label = self.label_edit.text().strip()
        return pop

    def from_population(self, pop):
        """Load a population dataclass into the GUI (dispatches on pop_type)."""
        pt = getattr(pop, 'pop_type', 'size_dist')
        self._building = True
        try:
            # Switch the type combo
            for i in range(self.pop_type_combo.count()):
                if self.pop_type_combo.itemData(i) == pt:
                    self.pop_type_combo.setCurrentIndex(i)
                    break
            self._size_dist_panel.setVisible(pt == 'size_dist')
            self._uf_panel.setVisible(pt == 'unified_level')
            self._peak_panel.setVisible(pt == 'diffraction_peak')
            self._gp_panel.setVisible(pt == 'guinier_porod')
            self._mf_panel.setVisible(pt == 'mass_fractal')
            self._sf2_panel.setVisible(pt == 'surface_fractal')

            if pt == 'unified_level':
                self._load_uf_population(pop)
            elif pt == 'diffraction_peak':
                self._load_peak_population(pop)
            elif pt == 'guinier_porod':
                self._load_gp_population(pop)
            elif pt == 'mass_fractal':
                self._load_mf_population(pop)
            elif pt == 'surface_fractal':
                self._load_sf2_population(pop)
            else:
                self._load_size_dist_population(pop)
        finally:
            self._building = False

    def _load_size_dist_population(self, pop: SizeDistPopulation):
        """Load size-dist dataclass into widgets (caller manages _building)."""
        self.use_cb.setChecked(pop.enabled)
        self._content.setEnabled(pop.enabled)

        for i in range(self.dist_combo.count()):
            if self.dist_combo.itemData(i) == pop.dist_type:
                self.dist_combo.setCurrentIndex(i)
                break
        self._last_dist_type = pop.dist_type
        self._rebuild_dist_params()

        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._row_widgets.items():
            val_edit.setText(_fmt(pop.dist_params.get(key, 1.0)))
            fit_cb.setChecked(pop.dist_params_fit.get(key, False))
            lim = pop.dist_params_limits.get(key, (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

        for i in range(self.ff_combo.count()):
            if self.ff_combo.itemData(i) == pop.form_factor:
                self.ff_combo.setCurrentIndex(i)
                break
        self._rebuild_ff_params()
        self._toggle_contrast_visibility()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._ff_rows.items():
            val_edit.setText(_fmt(pop.ff_params.get(key, 1.0)))
            fit_cb.setChecked(pop.ff_params_fit.get(key, False))
            lim = pop.ff_params_limits.get(key, (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

        for i in range(self.sf_combo.count()):
            if self.sf_combo.itemData(i) == pop.structure_factor:
                self.sf_combo.setCurrentIndex(i)
                break
        self._rebuild_sf_params()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf_rows.items():
            val_edit.setText(_fmt(pop.sf_params.get(key, 1.0)))
            fit_cb.setChecked(pop.sf_params_fit.get(key, False))
            lim = pop.sf_params_limits.get(key, (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

        self.contrast_edit.setText(_fmt(pop.contrast))
        self.contrast_fit_cb.setChecked(pop.fit_contrast)
        self.contrast_lo_edit.setText(_fmt(pop.contrast_limits[0]))
        self.contrast_hi_edit.setText(_fmt(pop.contrast_limits[1]))
        self.scale_edit.setText(_fmt(pop.scale))
        self.scale_fit_cb.setChecked(pop.fit_scale)
        self.scale_lo_edit.setText(_fmt(pop.scale_limits[0]))
        self.scale_hi_edit.setText(_fmt(pop.scale_limits[1]))
        self.vol_dist_rb.setChecked(not pop.use_number_dist)
        self.num_dist_rb.setChecked(pop.use_number_dist)
        self.nbins_spin.setValue(pop.n_bins)
        self._enforce_contrast_scale_exclusive()
        self._on_scale_changed()
        self.label_edit.setText(pop.label)

    def _load_uf_population(self, pop: UnifiedLevelPopulation):
        """Load UF Level dataclass into widgets (caller manages _building)."""
        self.use_cb.setChecked(pop.enabled)
        self._content.setEnabled(pop.enabled)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', True))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.uf_corr_cb.setChecked(pop.correlations)
        self._uf_corr_group.setVisible(pop.correlations)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_corr_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', False))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.label_edit.setText(pop.label)

    def _load_peak_population(self, pop: DiffractionPeakPopulation):
        """Load Diffraction Peak dataclass into widgets (caller manages _building)."""
        self.use_cb.setChecked(pop.enabled)
        self._content.setEnabled(pop.enabled)
        for i in range(self.peak_type_combo.count()):
            if self.peak_type_combo.itemData(i) == pop.peak_type:
                self.peak_type_combo.setCurrentIndex(i)
                break
        self._update_peak_eta_visibility()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._peak_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', True))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.label_edit.setText(pop.label)

    # ── Guinier-Porod read/load ───────────────────────────────────────────────

    def _read_gp_population(self) -> GuinierPorodPopulation:
        """Read GP widgets → GuinierPorodPopulation dataclass."""
        pop = GuinierPorodPopulation()
        pop.enabled = self.use_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.correlations = self.gp_corr_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_corr_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.label = self.label_edit.text().strip()
        return pop

    def _load_gp_population(self, pop: GuinierPorodPopulation):
        """Load GP dataclass into widgets (caller manages _building)."""
        self.use_cb.setChecked(pop.enabled)
        self._content.setEnabled(pop.enabled)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', False))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.gp_corr_cb.setChecked(pop.correlations)
        self._gp_corr_group.setVisible(pop.correlations)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_corr_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', False))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.label_edit.setText(pop.label)

    # ── Mass Fractal read/load ────────────────────────────────────────────────

    def _read_mf_population(self) -> MassFractalPopulation:
        """Read MF widgets → MassFractalPopulation dataclass."""
        pop = MassFractalPopulation()
        pop.enabled = self.use_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._mf_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.label = self.label_edit.text().strip()
        return pop

    def _load_mf_population(self, pop: MassFractalPopulation):
        """Load MF dataclass into widgets (caller manages _building)."""
        self.use_cb.setChecked(pop.enabled)
        self._content.setEnabled(pop.enabled)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._mf_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', False))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.label_edit.setText(pop.label)

    # ── Surface Fractal read/load ─────────────────────────────────────────────

    def _read_sf2_population(self) -> SurfaceFractalPopulation:
        """Read surface fractal widgets → SurfaceFractalPopulation dataclass."""
        pop = SurfaceFractalPopulation()
        pop.enabled = self.use_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.use_porod_transition = self.sf2_porod_cb.isChecked()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_porod_rows.items():
            setattr(pop, key, _parse(val_edit.text(), getattr(pop, key)))
            setattr(pop, f'fit_{key}', fit_cb.isChecked())
            lo = _parse(lo_edit.text(), 0.0)
            hi = _parse(hi_edit.text(), 1e10)
            setattr(pop, f'{key}_limits', (lo, hi))
        pop.label = self.label_edit.text().strip()
        return pop

    def _load_sf2_population(self, pop: SurfaceFractalPopulation):
        """Load surface fractal dataclass into widgets (caller manages _building)."""
        self.use_cb.setChecked(pop.enabled)
        self._content.setEnabled(pop.enabled)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 1.0)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', False))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.sf2_porod_cb.setChecked(pop.use_porod_transition)
        self._sf2_porod_group.setVisible(pop.use_porod_transition)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_porod_rows.items():
            val_edit.setText(_fmt(getattr(pop, key, 0.1)))
            fit_cb.setChecked(getattr(pop, f'fit_{key}', False))
            lim = getattr(pop, f'{key}_limits', (0.0, 1e10))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        self.label_edit.setText(pop.label)

    # ── UF / Peak panel state dicts (for full state preservation) ────────────

    def _read_uf_state_dict(self) -> dict:
        """Read UF panel widgets → plain dict (for to_full_dict)."""
        _uf0 = UnifiedLevelPopulation()
        d = {'correlations': self.uf_corr_cb.isChecked()}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_uf0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_corr_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_uf0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        return d

    def _read_peak_state_dict(self) -> dict:
        """Read peak panel widgets → plain dict (for to_full_dict)."""
        _pk0 = DiffractionPeakPopulation()
        d = {'peak_type': self.peak_type_combo.currentData() or 'gaussian'}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._peak_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_pk0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        return d

    def _load_uf_state(self, d: dict):
        """Load UF panel from a dict without switching current pop_type."""
        _uf0 = UnifiedLevelPopulation()
        corr = d.get('correlations', False)
        self.uf_corr_cb.setChecked(corr)
        self._uf_corr_group.setVisible(corr)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_uf0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_uf0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_uf0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._uf_corr_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_uf0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_uf0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_uf0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

    def _load_peak_state(self, d: dict):
        """Load peak panel from a dict without switching current pop_type."""
        _pk0 = DiffractionPeakPopulation()
        peak_type = d.get('peak_type', 'gaussian')
        for i in range(self.peak_type_combo.count()):
            if self.peak_type_combo.itemData(i) == peak_type:
                self.peak_type_combo.setCurrentIndex(i)
                break
        self._update_peak_eta_visibility()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._peak_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_pk0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_pk0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_pk0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

    # ── GP / MF / SF panel state dicts ──────────────────────────────────────

    def _read_gp_state_dict(self) -> dict:
        _gp0 = GuinierPorodPopulation()
        d = {'correlations': self.gp_corr_cb.isChecked()}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_gp0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_corr_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_gp0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        return d

    def _load_gp_state(self, d: dict):
        _gp0 = GuinierPorodPopulation()
        corr = d.get('correlations', False)
        self.gp_corr_cb.setChecked(corr)
        self._gp_corr_group.setVisible(corr)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_gp0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_gp0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_gp0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._gp_corr_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_gp0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_gp0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_gp0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

    def _read_mf_state_dict(self) -> dict:
        _mf0 = MassFractalPopulation()
        d = {}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._mf_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_mf0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        return d

    def _load_mf_state(self, d: dict):
        _mf0 = MassFractalPopulation()
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._mf_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_mf0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_mf0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_mf0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

    def _read_sf2_state_dict(self) -> dict:
        _sf0 = SurfaceFractalPopulation()
        d = {'use_porod_transition': self.sf2_porod_cb.isChecked()}
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_sf0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_porod_rows.items():
            d[key] = _parse(val_edit.text(), getattr(_sf0, key))
            d[f'fit_{key}'] = fit_cb.isChecked()
            d[f'{key}_limits'] = [_parse(lo_edit.text(), 0.0), _parse(hi_edit.text(), 1e10)]
        return d

    def _load_sf2_state(self, d: dict):
        _sf0 = SurfaceFractalPopulation()
        porod = d.get('use_porod_transition', False)
        self.sf2_porod_cb.setChecked(porod)
        self._sf2_porod_group.setVisible(porod)
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_sf0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_sf0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_sf0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))
        for key, (lbl, val_edit, fit_cb, lo_edit, hi_edit) in self._sf2_porod_rows.items():
            val_edit.setText(_fmt(d.get(key, getattr(_sf0, key))))
            fit_cb.setChecked(d.get(f'fit_{key}', getattr(_sf0, f'fit_{key}')))
            lim = d.get(f'{key}_limits', list(getattr(_sf0, f'{key}_limits')))
            lo_edit.setText(_fmt(lim[0]))
            hi_edit.setText(_fmt(lim[1]))

    # ── Full state (all panels) for state persistence ─────────────────────────

    def to_full_dict(self) -> dict:
        """Serialize all three panels for state persistence (used by _save_state)."""
        pt = self.pop_type_combo.currentData() or 'size_dist'
        # Always capture size-dist state for backward compat & type-switching
        sd = self._read_size_dist_population()
        d = {
            'pop_type': pt,
            'enabled': self.use_cb.isChecked(),
            'dist_type': sd.dist_type,
            'dist_params': sd.dist_params,
            'dist_params_fit': sd.dist_params_fit,
            'dist_params_limits': {k: list(v) for k, v in sd.dist_params_limits.items()},
            'form_factor': sd.form_factor,
            'ff_params': sd.ff_params,
            'ff_params_fit': sd.ff_params_fit,
            'ff_params_limits': {k: list(v) for k, v in sd.ff_params_limits.items()},
            'structure_factor': sd.structure_factor,
            'sf_params': sd.sf_params,
            'sf_params_fit': sd.sf_params_fit,
            'sf_params_limits': {k: list(v) for k, v in sd.sf_params_limits.items()},
            'contrast': sd.contrast,
            'fit_contrast': sd.fit_contrast,
            'contrast_limits': list(sd.contrast_limits),
            'scale': sd.scale,
            'fit_scale': sd.fit_scale,
            'scale_limits': list(sd.scale_limits),
            'use_number_dist': sd.use_number_dist,
            'n_bins': sd.n_bins,
            'uf': self._read_uf_state_dict(),
            'peak': self._read_peak_state_dict(),
            'gp': self._read_gp_state_dict(),
            'mf': self._read_mf_state_dict(),
            'sf2': self._read_sf2_state_dict(),
            'label': self.label_edit.text().strip(),
        }
        # The active type's own fields also go in flat, in the core dialect,
        # so a reader that knows nothing of the blocks above still sees the
        # population this actually is — which is what the HDF5 attribute has
        # to show someone reading it in HDFView or h5dump, and what every
        # headless replay was getting wrong (planning/config-dialects/ §2.2).
        #
        # The blocks stay: they are how switching a population's type in the
        # GUI keeps the settings of the type you switched away from, and
        # dropping them to satisfy a consistency rule would remove a working
        # feature. population_from_dict prefers the block, and for the active
        # type the two are the same thing.
        block = POPULATION_PANEL_BLOCKS.get(pt)
        if block:
            d.update(d[block])
        return d

    def from_full_dict(self, d: dict):
        """Restore all three panels from a state dict (used by _load_state).

        Reads both dialects: the panel's own (type blocks ``uf``/``peak``/…)
        and the core one (``population.to_dict()``, the active type's fields
        flat), which batch and the control API embed with the fitted values.
        """
        pt = d.get('pop_type', 'size_dist')
        block_key = POPULATION_PANEL_BLOCKS.get(pt)
        if block_key and not isinstance(d.get(block_key), dict):
            # Core dialect: the block uses the same field names, flat.
            d = {**d, block_key: d}
        self._building = True
        try:
            enabled = d.get('enabled', self.pop_index == 0)
            self.use_cb.setChecked(enabled)
            self._content.setEnabled(enabled)

            # Switch type combo
            for i in range(self.pop_type_combo.count()):
                if self.pop_type_combo.itemData(i) == pt:
                    self.pop_type_combo.setCurrentIndex(i)
                    break
            self._size_dist_panel.setVisible(pt == 'size_dist')
            self._uf_panel.setVisible(pt == 'unified_level')
            self._peak_panel.setVisible(pt == 'diffraction_peak')
            self._gp_panel.setVisible(pt == 'guinier_porod')
            self._mf_panel.setVisible(pt == 'mass_fractal')
            self._sf2_panel.setVisible(pt == 'surface_fractal')

            # Always load size-dist state (for state preservation when switching types)
            sd_pop = _pop_from_dict_size_dist(d)
            self._load_size_dist_population(sd_pop)

            # Load all panel states (graceful no-op if key absent = old state file)
            if 'uf' in d:
                self._load_uf_state(d['uf'])
            if 'peak' in d:
                self._load_peak_state(d['peak'])
            if 'gp' in d:
                self._load_gp_state(d['gp'])
            if 'mf' in d:
                self._load_mf_state(d['mf'])
            if 'sf2' in d:
                self._load_sf2_state(d['sf2'])
            self.label_edit.setText(d.get('label', ''))
        finally:
            self._building = False


# ──────────────────────────────────────────────────────────────────────────────
# Graph window
# ──────────────────────────────────────────────────────────────────────────────

class ModelingGraphWindow(QWidget):
    """Right-side graph area: I(Q) log-log + Residuals + Size distribution."""

    # Emitted when user drags a Q cursor
    cursor_moved = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.q_data = None
        self.data_folder = str(Path.cwd())

        self._itx_technique = 'Modeling'   # ITX export → root:Modeling:<sample>
        self._itx_sample_label = None      # set by ModelingPanel.set_data

        self._cursor_left_line: Optional[_SafeInfiniteLine] = None
        self._cursor_right_line: Optional[_SafeInfiniteLine] = None
        self._cursor_updating = False

        self._data_items: list = []    # [scatter_item, error_item] from plot_iq_data
        self._pop_items: dict = {}     # {pop_index: PlotDataItem} for I(Q)
        self._total_item = None        # total model PlotDataItem
        self._dist_items: dict = {}    # {pop_index: PlotDataItem} for size dist
        self._annotation_items: list = []  # result annotation TextItems

        self._build_ui()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.gl = pg.GraphicsLayoutWidget()
        self.gl.setBackground('w')
        layout.addWidget(self.gl)

        # Status bar
        self.status_lbl = QLabel('')
        self.status_lbl.setWordWrap(True)
        self.status_lbl.setMaximumHeight(160)
        self.status_lbl.setStyleSheet(
            'padding: 6px; border: 1px solid #ccc; border-radius: 4px; font-size: 10pt;'
        )
        layout.addWidget(self.status_lbl)

        self._init_plots()

    def _init_plots(self):
        self.gl.clear()

        # ── I(Q) main plot ────────────────────────────────────────────────
        self.iq_plot = self.gl.addPlot(
            row=0, col=0,
            axisItems={'top': RadiusAxisItem(orientation='top')},
        )
        self.iq_plot.setLabel('bottom', 'Q (Å⁻¹)', **{'color': 'k', 'font-size': '11pt'})
        self.iq_plot.setLabel('left', 'Intensity (cm⁻¹)', **{'color': 'k', 'font-size': '11pt'})
        self.iq_plot.getAxis('top').setLabel('R = π/Q  (Å)', **{'color': '#888', 'font-size': '9pt'})
        self.iq_plot.setLogMode(x=True, y=True)
        self.iq_plot.showGrid(x=True, y=True, alpha=0.3)
        self.iq_plot.setTitle('Modeling — I(Q)', size='12pt', color='k')
        self.iq_plot.addLegend(offset=(-10, 10), labelTextSize='9pt', labelTextColor='k')
        self._style_axes(self.iq_plot, show_top_values=True)
        add_slope_line_menu(self.iq_plot)

        # ── Residuals plot ────────────────────────────────────────────────
        self.resid_plot = self.gl.addPlot(row=1, col=0)
        self.resid_plot.setLabel('bottom', 'Q (Å⁻¹)', **{'color': 'k', 'font-size': '10pt'})
        self.resid_plot.setLabel('left', "Residuals r' (rescaled)", **{'color': 'k', 'font-size': '10pt'})
        self.resid_plot.setLogMode(x=True, y=False)
        self.resid_plot.showGrid(x=True, y=True, alpha=0.3)
        self._style_axes(self.resid_plot)
        self.resid_plot.addLine(y=0, pen=pg.mkPen('k', style=Qt.PenStyle.DashLine))

        # ── Size distribution plot ────────────────────────────────────────
        self.dist_plot = self.gl.addPlot(row=2, col=0)
        self.dist_plot.setLabel('bottom', 'Radius (Å)', **{'color': 'k', 'font-size': '10pt'})
        self.dist_plot.setLabel('left', 'Distribution', **{'color': 'k', 'font-size': '10pt'})
        self.dist_plot.showGrid(x=True, y=True, alpha=0.3)
        self.dist_plot.setTitle('Size Distribution', size='10pt', color='k')
        self.dist_plot.addLegend(offset=(-10, 10), labelTextSize='9pt', labelTextColor='k')
        self._style_axes(self.dist_plot)
        # Number distributions [1/(cm³·Å)] are ~1e20 larger than volume
        # distributions [vol. frac./Å], so they get their own right-hand axis.
        self._num_vb = pg.ViewBox()
        self.dist_plot.scene().addItem(self._num_vb)
        self.dist_plot.showAxis('right')
        self.dist_plot.getAxis('right').linkToView(self._num_vb)
        self.dist_plot.getAxis('right').setStyle(showValues=True)
        self.dist_plot.getAxis('right').setLabel(
            'Number (cm⁻³ Å⁻¹), dotted', **{'color': 'k', 'font-size': '10pt'})
        self.dist_plot.getAxis('left').setLabel(
            'Volume (Å⁻¹), solid', **{'color': 'k', 'font-size': '10pt'})
        self._num_vb.setXLink(self.dist_plot.getViewBox())
        # Curves in the second ViewBox are invisible to listDataItems();
        # plot_export picks them up from here.
        self.dist_plot._extra_export_items = []

        def _follow_num_vb():
            self._num_vb.setGeometry(self.dist_plot.getViewBox().sceneBoundingRect())
            self._num_vb.linkedViewChanged(self.dist_plot.getViewBox(), self._num_vb.XAxis)

        self.dist_plot.getViewBox().sigResized.connect(lambda *_: _follow_num_vb())
        _follow_num_vb()

        # Height ratios: 5 : 2 : 3
        self.gl.ci.layout.setRowStretchFactor(0, 5)
        self.gl.ci.layout.setRowStretchFactor(1, 2)
        self.gl.ci.layout.setRowStretchFactor(2, 3)

        # Link X axes so Q range is synchronised
        self.resid_plot.setXLink(self.iq_plot)

        # Shared export menu (clipboard, image, whole window, curve CSV, ITX)
        for _plot, _stem in [
            (self.iq_plot,    'modeling_iq'),
            (self.resid_plot, 'modeling_residuals'),
            (self.dist_plot,  'modeling_dist'),
        ]:
            attach_plot_export(_plot, self, _stem, window=self.gl,
                               folder=self._export_folder)
            track_user_view(_plot)

    def view_plots(self):
        """Plots whose user zoom survives a model redraw."""
        return (self.iq_plot, self.resid_plot, self.dist_plot)

    @staticmethod
    def _style_axes(plot, show_top_values=False):
        for side in ('left', 'bottom', 'top', 'right'):
            ax = plot.getAxis(side)
            ax.setPen('k')
            ax.setTextPen('k')
            ax.enableAutoSIPrefix(False)
        plot.showAxis('top')
        plot.showAxis('right')
        if not show_top_values:
            plot.getAxis('top').setStyle(showValues=False)
        plot.getAxis('right').setStyle(showValues=False)

    # ── Cursors ──────────────────────────────────────────────────────────────

    def add_cursors(self, q_min_log: float, q_max_log: float):
        """Add Q-range cursors to the I(Q) plot."""
        if self._cursor_left_line is not None:
            try:
                self.iq_plot.removeItem(self._cursor_left_line)
                self.iq_plot.removeItem(self._cursor_right_line)
            except Exception:
                log.debug("suppressed exception", exc_info=True)

        self._cursor_left_line = _SafeInfiniteLine(
            pos=q_min_log, angle=90, movable=True,
            pen=pg.mkPen('#e74c3c', width=2),
            label='Qmin',
        )
        self._cursor_right_line = _SafeInfiniteLine(
            pos=q_max_log, angle=90, movable=True,
            pen=pg.mkPen('#2980b9', width=2),
            label='Qmax',
        )
        self._cursor_left_line.sigPositionChanged.connect(self._on_cursor_moved)
        self._cursor_right_line.sigPositionChanged.connect(self._on_cursor_moved)
        self.iq_plot.addItem(self._cursor_left_line)
        self.iq_plot.addItem(self._cursor_right_line)

    def _on_cursor_moved(self, _=None):
        if not self._cursor_updating:
            self._cursor_updating = True
            self.cursor_moved.emit()
            self._cursor_updating = False

    def get_q_range(self) -> tuple[float, float]:
        """Return current cursor Q range (linear Å⁻¹)."""
        if self._cursor_left_line is None:
            return (0.001, 1.0)
        lo = log_cursor_q(self._cursor_left_line)
        hi = log_cursor_q(self._cursor_right_line)
        return (min(lo, hi), max(lo, hi))

    def set_q_range(self, q_min: float, q_max: float):
        """Set cursor positions from linear Q values."""
        if self._cursor_left_line is not None and q_min > 0 and q_max > 0:
            place_log_cursor(self._cursor_left_line, q_min)
            place_log_cursor(self._cursor_right_line, q_max)

    # ── Data plotting ─────────────────────────────────────────────────────────

    def plot_data(self, q, I, dI=None):
        """Plot experimental SAS data, removing ALL previous plot items."""
        # Nuclear clear — removes everything (data, model, cursors, legend items)
        # Cursors are re-added by add_cursors() which is called after plot_data()
        self.iq_plot.clear()
        self._data_items.clear()
        self._pop_items.clear()
        self._total_item = None

        # Also clear distribution, residuals, and annotations
        self._clear_dist_plot()
        self._dist_items.clear()
        self.resid_plot.clear()
        self.resid_plot.addLine(y=0, pen=pg.mkPen('k', style=Qt.PenStyle.DashLine))
        self.clear_result_annotations()

        self.q_data = q
        scatter, errbar = plot_iq_data(self.iq_plot, q, I, dI, label='Data')
        self._data_items = [scatter, errbar]

    def plot_model(self, result: ModelingResult, highlight_pop: int = None):
        """Plot the combined model and optionally one population's individual curve.

        The combined (total) model is ALWAYS drawn. If ``highlight_pop`` is
        given (a 0-based population index, driven by the "Show individual?"
        checkbox), that population's I(Q) curve is overlaid on top so it can
        be compared against the data and the sum.
        """
        # Remove old model items
        self._clear_model_items()

        q = result.model_q
        I_total = result.model_I

        # ── Combined model (always shown) ──────────────────────────────────
        self._total_item = self.iq_plot.plot(
            q, I_total,
            pen=pg.mkPen('#000000', width=2),
            name='Total model',
        )

        # ── Individual curve of the active tab (only when requested) ───────
        if highlight_pop is not None:
            for k, pi in enumerate(result.pop_indices):
                if pi != highlight_pop:
                    continue
                color = POP_COLORS[pi % len(POP_COLORS)]
                I_pop = result.pop_model_I[k]
                self._pop_items[pi] = self.iq_plot.plot(
                    q, I_pop,
                    pen=pg.mkPen(color, width=2, style=Qt.PenStyle.DashLine),
                    name=f'P{pi+1}',
                )

        # ── Residuals ──────────────────────────────────────────────────────
        if self.q_data is not None and len(self.q_data) == len(q):
            # attempt residuals from cached data — may be out of sync
            pass  # residuals are computed in ModelingPanel.run_fit and passed explicitly

        # ── Size distributions (always all populations) ────────────────────
        self._clear_dist_plot()
        for k, pi in enumerate(result.pop_indices):
            color = POP_COLORS[pi % len(POP_COLORS)]
            rg = result.radius_grids[k]
            vd = result.volume_dists[k]
            nd = result.number_dists[k]
            if rg is None:
                continue   # Unified Fit Level or Diffraction Peak — no size distribution
            self._dist_items[pi] = self.dist_plot.plot(
                rg, vd,
                pen=pg.mkPen(color, width=2),
                name=f'P{pi+1} vol',
            )
            num_item = pg.PlotDataItem(
                rg, nd,
                pen=pg.mkPen(color, width=1.5, style=Qt.PenStyle.DotLine),
                name=f'P{pi+1} num',
            )
            self._num_vb.addItem(num_item)
            self.dist_plot.addLegend().addItem(num_item, f'P{pi+1} num')
            self.dist_plot._extra_export_items.append(num_item)

    def _clear_dist_plot(self):
        """Clear both distribution axes (volume left, number right)."""
        legend = self.dist_plot.legend
        for item in self.dist_plot._extra_export_items:
            if legend is not None:
                legend.removeItem(item)
        self.dist_plot.clear()
        self._num_vb.clear()
        self.dist_plot._extra_export_items.clear()

    def plot_residuals(self, q: np.ndarray, residuals: np.ndarray):
        """Plot normalised residuals on the residuals panel."""
        self.resid_plot.clear()
        self.resid_plot.addLine(y=0, pen=pg.mkPen('k', style=Qt.PenStyle.DashLine))
        # Named so CSV/ITX export can pick it up (no legend on this panel).
        self.resid_plot.plot(
            q, residuals,
            pen=None, symbol='o', symbolSize=4,
            symbolBrush='#2980b9', symbolPen=None,
            name='Residuals',
        )

    def _clear_model_items(self):
        """Remove all previously plotted model curves."""
        if self._total_item is not None:
            try:
                self.iq_plot.removeItem(self._total_item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
            self._total_item = None

        for pi, item in list(self._pop_items.items()):
            try:
                self.iq_plot.removeItem(item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
        self._pop_items.clear()

    def clear_result_annotations(self):
        """Remove all fit-result text annotations from the I(Q) plot."""
        for item in list(self._annotation_items):
            try:
                self.iq_plot.removeItem(item)
            except Exception:
                log.debug("suppressed exception", exc_info=True)
        self._annotation_items.clear()

    def add_result_annotation(self, text: str):
        """Add a fit-result annotation in the lower-left of the I(Q) plot."""
        item = add_plot_annotation(self.iq_plot, text, corner='lower_left')
        self._annotation_items.append(item)

    def set_status(self, msg: str, style: str = 'info'):
        colours = {
            'info':    ('', '#333333'),
            'working': ('#fff3cd', '#856404'),
            'success': ('#d4edda', '#155724'),
            'warning': ('#fff3cd', '#856404'),
            'error':   ('#f8d7da', '#721c24'),
        }
        bg, fg = colours.get(style, ('', '#333333'))
        bg_css = f'background-color: {bg};' if bg else ''
        self.status_lbl.setText(msg)
        self.status_lbl.setStyleSheet(
            f'padding: 6px; border: 1px solid #ccc; border-radius: 4px; '
            f'font-size: 10pt; color: {fg}; {bg_css}'
        )

    # ── Image exports ─────────────────────────────────────────────────────────

    def _export_folder(self):
        """Folder the export dialogs open in — next to the loaded data."""
        return getattr(self, 'data_folder', None)

    def _save_iq_jpeg(self):
        save_plot_image(self.iq_plot, self, 'modeling_iq',
                        folder=self._export_folder())

    def _save_dist_jpeg(self):
        save_plot_image(self.dist_plot, self, 'modeling_dist',
                        folder=self._export_folder())


# ──────────────────────────────────────────────────────────────────────────────
# Background worker threads
# ──────────────────────────────────────────────────────────────────────────────

class _FitCancelled(Exception):
    """Raised when the user cancels a fit in progress."""


class _FitWorker(QThread):
    """Runs ModelingEngine.fit() off the GUI thread."""
    finished = Signal(object)   # ModelingResult
    error    = Signal(str)

    def __init__(self, engine, config, q, I, dI, parent=None):
        super().__init__(parent)
        self._engine = engine
        self._config = config
        self._q, self._I, self._dI = q, I, dI
        self._cancelled = False

    def cancel(self):
        """Request cancellation — checked by the callback injected into the solver."""
        self._cancelled = True

    def run(self):
        try:
            # Inject a cancellation callback that raises on each function evaluation
            original_residuals = self._engine._residuals
            original_chi2 = self._engine._chi2
            worker = self

            def _checked_residuals(x, *args, **kwargs):
                if worker._cancelled:
                    raise _FitCancelled('Fit cancelled by user.')
                return original_residuals(x, *args, **kwargs)

            def _checked_chi2(x, *args, **kwargs):
                if worker._cancelled:
                    raise _FitCancelled('Fit cancelled by user.')
                return original_chi2(x, *args, **kwargs)

            self._engine._residuals = _checked_residuals
            self._engine._chi2 = _checked_chi2
            try:
                # cancel_cb lets the parallel global search (workers > 1) poll
                # for cancellation via the DE per-generation callback, since its
                # worker processes can't see the wrapped _chi2 above.
                result = self._engine.fit(
                    self._config, self._q, self._I, self._dI,
                    cancel_cb=lambda: worker._cancelled,
                )
                self.finished.emit(result)
            finally:
                # Restore original methods
                self._engine._residuals = original_residuals
                self._engine._chi2 = original_chi2
        except _FitCancelled:
            self.error.emit('Fit cancelled by user.')
        except Exception as exc:
            log.exception("Error traceback")
            self.error.emit(str(exc))


class _MCWorker(QThread):
    """Runs ModelingEngine.calculate_uncertainty_mc() off the GUI thread."""
    progress = Signal(int, int)  # (passes_done, total_runs)
    finished = Signal(dict)      # stds dict
    error    = Signal(str)

    def __init__(self, engine, config, q, I, dI, n_runs, workers=None, parent=None):
        super().__init__(parent)
        self._engine = engine
        self._config = config
        self._q, self._I, self._dI = q, I, dI
        self._n_runs = n_runs
        self._workers = workers
        self._cancelled = False

    def cancel(self):
        """Request cancellation — polled between MC passes.

        A pass already in flight is not interrupted, so this takes effect within
        roughly one pass; the uncertainties from completed passes are kept.
        """
        self._cancelled = True

    @property
    def cancelled(self) -> bool:
        return self._cancelled

    def run(self):
        try:
            worker = self
            stds = self._engine.calculate_uncertainty_mc(
                self._config, self._q, self._I, self._dI,
                n_runs=self._n_runs,
                progress_cb=lambda i, n: self.progress.emit(i, n),
                cancel_cb=lambda: worker._cancelled,
                workers=self._workers,
            )
            self.finished.emit(stds)
        except Exception as exc:
            log.exception("Error traceback")
            self.error.emit(str(exc))


# ──────────────────────────────────────────────────────────────────────────────
# Main panel
# ──────────────────────────────────────────────────────────────────────────────

class ModelingPanel(SeriesHostMixin, FitStampMixin, SlitSmearingMixin, QWidget):
    # Series drawer (gui/series/). Modeling runs its own fit thread, so it
    # reports "busy" itself (series_fit_busy below).
    _series_tool_key = "modeling"
    _series_fit_method = "run_fit"
    # Display, worker counts and MC run count are not fit inputs (#27).
    _FIT_STAMP_IGNORE = ("autoupdate", "show_individual", "de_workers", "mc_workers",
                         "n_mc_runs", "load_slit_smeared")
    _series_store_method = "save_results"
    _series_result_attr = "_last_result"

    """Main Modeling tool panel: left controls + right graph in a QSplitter."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle('pyIrena — Modeling')
        self.setMinimumSize(1300, 900)

        self._data_q: Optional[np.ndarray] = None
        self._data_I: Optional[np.ndarray] = None
        self._data_dI: Optional[np.ndarray] = None
        self._file_path: Optional[Path] = None
        self._last_result: Optional[ModelingResult] = None
        self._fit_pending = False     # fit started, result not yet delivered
        # Bumped on every set_data; a fit/MC that finishes under a different
        # generation ran on the previous data and is discarded (review #26).
        self._data_generation = 0
        self._job_generation = 0

        self._engine = ModelingEngine()
        self._state = StateManager()
        self._fit_worker: Optional[_FitWorker] = None
        self._mc_worker: Optional[_MCWorker] = None
        self._mc_progress: tuple = (0, 0)   # (passes done, total) for the status line
        self._pre_fit_state: Optional[dict] = None   # snapshot for Revert

        # Throttled autoupdate (ported from Unified Fit): single-shot timer,
        # 150 ms; only starts when not already running. Parameter changes set
        # a pending flag but never restart the timer, so the GUI stays
        # responsive and graph_model() always reads the latest values.
        self._auto_update_pending = False
        self._auto_update_timer = QTimer()
        self._auto_update_timer.setSingleShot(True)
        self._auto_update_timer.setInterval(150)
        self._auto_update_timer.timeout.connect(self._do_auto_update)

        self._build_ui()
        self.load_state()
        self._update_prefit_buttons_enabled()

    # ── UI construction ──────────────────────────────────────────────────────

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)

        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.addWidget(self._build_left_panel())
        self.graph = ModelingGraphWindow()
        splitter.addWidget(self.graph)
        splitter.setSizes([440, 860])
        splitter.setStretchFactor(0, 1)
        splitter.setStretchFactor(1, 2)
        layout.addWidget(splitter)

        self.graph.cursor_moved.connect(self._on_cursor_moved)

        # Reopen where the user left it (Shift while opening = defaults).
        install_window_state(self, 'modeling_panel',
                             splitters={'main': splitter})
        # ⌘W / Ctrl+W to close, F1 for help (GitHub issue #16).
        install_standard_shortcuts(self, on_help=self._help_btn)
        # Series drawer (hidden until its button on the loader row is pressed).
        attach_series_drawer(self, splitter)

    def _build_left_panel(self) -> QWidget:
        panel = QWidget()
        panel.setMinimumWidth(380)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)

        inner = QWidget()
        lay = QVBoxLayout(inner)
        lay.setContentsMargins(8, 8, 8, 8)
        lay.setSpacing(6)

        # ── Title + Help ─────────────────────────────────────────────────
        title_row = QHBoxLayout()
        title = QLabel('Modeling Input')
        title.setStyleSheet('font-size: 14px; font-weight: bold;')
        title_row.addWidget(title)
        title_row.addStretch()
        self._help_btn = QPushButton('? Help')
        self._help_btn.setFixedSize(60, 22)
        set_button_role(self._help_btn, 'help')
        self._help_btn.setToolTip("Open the pyIrena Modeling tool documentation in a browser.")
        self._help_btn.clicked.connect(self._open_help)
        title_row.addWidget(self._help_btn)
        lay.addLayout(title_row)

        # ── Data file ────────────────────────────────────────────────────
        lay.addWidget(_sep())
        self.data_loader = DataFileLoaderRow(state_manager=self._state)
        self.data_loader.data_loaded.connect(self._on_loader_data_loaded)
        lay.addWidget(self.data_loader)
        self._build_slit_row(lay)

        # ── Q fit range (cursors ↔ editable fields) + No limits ──────────
        # Was a pair of read-only labels; now the same editable QRangeFields
        # widget Simple Fits and Unified Fit use, so the Q window can be typed
        # exactly as in Irena and every tool behaves identically.
        q_row = QHBoxLayout()
        q_row.addWidget(QLabel('Q fit range:'))
        self.q_range_fields = QRangeFields(
            get_range=lambda: self.graph.get_q_range() if self.graph else None,
            set_range=lambda lo, hi: self.graph.set_q_range(lo, hi),
            get_data_range=self._data_q_range,
            hint=False,
        )
        self.q_range_fields.message.connect(
            lambda msg: self.graph.set_status(msg, 'info') if self.graph else None)
        self.q_range_fields.range_changed.connect(self._on_q_range_typed)
        q_row.addWidget(self.q_range_fields)
        q_row.addStretch()
        self.no_limits_cb = QCheckBox('No limits?')
        self.no_limits_cb.setToolTip('Unconstrained fit — remove all parameter bounds')
        self.no_limits_cb.stateChanged.connect(self._on_no_limits_changed)
        q_row.addWidget(self.no_limits_cb)
        lay.addLayout(q_row)

        lay.addWidget(_sep())

        # ── Population tabs ──────────────────────────────────────────────
        self.pop_tabs = QTabWidget()
        self.pop_tabs.setTabPosition(QTabWidget.TabPosition.North)
        self._pop_widgets: list[PopulationTab] = []

        for i in range(N_POPULATIONS):
            pw = PopulationTab(i)
            pw.changed.connect(self._on_pop_changed)
            pw.use_cb.stateChanged.connect(self._update_tab_labels)
            pw.label_edit.textChanged.connect(self._update_tab_labels)

            scroll_i = QScrollArea()
            scroll_i.setWidgetResizable(True)
            scroll_i.setWidget(pw)

            self.pop_tabs.addTab(scroll_i, f'P{i+1}')
            self._pop_widgets.append(pw)

        self.pop_tabs.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding
        )
        self.pop_tabs.currentChanged.connect(self._on_pop_tab_changed)
        lay.addWidget(self.pop_tabs, stretch=1)
        lay.addWidget(_sep())

        # ── Background (below the population tabs, matches Unified Fit) ──
        bg_row = QHBoxLayout()
        bg_row.addWidget(QLabel('Background:'))
        self.bg_edit = ScrubbableLineEdit('0.0')
        self.bg_edit.setFixedWidth(90)
        self.bg_edit.setToolTip("Flat SAS background added to the model intensity.")
        self.bg_edit.editingFinished.connect(self._on_pop_changed)
        bg_row.addWidget(self.bg_edit)
        self.bg_fit_cb = QCheckBox('Fit')
        self.bg_fit_cb.setChecked(True)
        self.bg_fit_cb.setToolTip("Vary the background during the fit.")
        bg_row.addWidget(self.bg_fit_cb)
        bg_row.addStretch()

        # Fit method selector — uses the empty space right of the Background
        # row (directly above the Fit button). Global is forced to Standard /
        # disabled while "No limits?" is on, because it needs finite bounds.
        bg_row.addWidget(QLabel('Fit:'))
        self.fit_method_combo = QComboBox()
        self.fit_method_combo.addItem('Standard (local)', 'local')
        self.fit_method_combo.addItem('Global (DE→local)', 'global')
        self.fit_method_combo.setToolTip(
            "Standard: fast local least-squares (TRF / Nelder-Mead).\n"
            "Global: differential-evolution search followed by a local polish —\n"
            "slow but robust for multimodal χ² surfaces (monodisperse core-shell /\n"
            "core-shell-shell with sharp form-factor oscillations).\n"
            "Global requires fit limits, so it is disabled in 'No limits?' mode.\n"
            "Tip: set limits and press 'Fix limits?' first for faster convergence."
        )
        self.fit_method_combo.currentIndexChanged.connect(
            self._sync_de_workers_enabled)
        bg_row.addWidget(self.fit_method_combo)

        # Parallel worker processes for the Global search. 1 = serial (default).
        # Only meaningful for Global; greyed out otherwise. Capped at CPU count.
        bg_row.addWidget(QLabel('cores:'))
        self.de_workers_spin = QSpinBox()
        self.de_workers_spin.setMinimum(1)
        self.de_workers_spin.setMaximum(max(1, os.cpu_count() or 1))
        self.de_workers_spin.setValue(1)
        self.de_workers_spin.setFixedWidth(48)
        self.de_workers_spin.setToolTip(
            "Worker processes for the Global (DE) search.\n"
            "1 = serial (default). Higher values evaluate the DE population in\n"
            "parallel across CPU cores — a large speedup for slow global fits.\n"
            "Only used by the Global method; ignored by Standard. If the host\n"
            "cannot start workers, the fit falls back to serial automatically."
        )
        bg_row.addWidget(self.de_workers_spin)
        lay.addLayout(bg_row)

        # ── Background prefit helpers (Unified-Level B/P + global flat) ────
        # Small helper buttons that prefit the power-law / flat background over
        # the cursor-selected Q window, mirroring the Unified Fit tool and the
        # Simple Fits complex-background prefit.  "Fit B/P" targets the active
        # population's Unified-Level B and P (respecting P's "Fit?" box); it is
        # only enabled when the current tab is a Unified Fit Level population.
        # "Fit Flat" targets the global Background field above.
        bg_prefit_row = QHBoxLayout()
        self.prefit_bp_btn = QPushButton('Fit B/P btwn cursors')
        self.prefit_bp_btn.setMaximumHeight(22)
        set_button_role(self.prefit_bp_btn, 'helper', size='small')
        self.prefit_bp_btn.setToolTip(
            'Prefit the active Unified-Level population’s power-law B·Q⁻ᴾ to the '
            'data between the two cursors.\nIf P’s "Fit?" box is unchecked, only '
            'B is fit at the current P.\nEnabled only for Unified Fit Level '
            'populations.'
        )
        self.prefit_bp_btn.clicked.connect(self._prefit_uf_power_law)
        bg_prefit_row.addWidget(self.prefit_bp_btn)

        self.prefit_flat_btn = QPushButton('Fit Flat btwn cursors')
        self.prefit_flat_btn.setMaximumHeight(22)
        set_button_role(self.prefit_flat_btn, 'helper', size='small')
        self.prefit_flat_btn.setToolTip(
            'Prefit the global flat Background to the data between the two cursors '
            '(median of I − model over the range, or median I if no model yet).'
        )
        self.prefit_flat_btn.clicked.connect(self._prefit_flat_background)
        bg_prefit_row.addWidget(self.prefit_flat_btn)
        bg_prefit_row.addStretch()
        lay.addLayout(bg_prefit_row)

        # ── Display options (autoupdate + individual population curve) ────
        opt_row = QHBoxLayout()
        self.autoupdate_cb = QCheckBox('Autoupdate?')
        self.autoupdate_cb.setChecked(False)
        self.autoupdate_cb.setToolTip(
            "Recompute and graph the model automatically when a parameter\n"
            "changes (throttled to stay responsive). Leave off for slow models\n"
            "and use 'Graph Model' manually."
        )
        self.autoupdate_cb.stateChanged.connect(self._on_autoupdate_changed)
        opt_row.addWidget(self.autoupdate_cb)

        self.show_individual_cb = QCheckBox('Show individual?')
        self.show_individual_cb.setToolTip(
            "Overlay the individual curve of the population in the currently\n"
            "selected tab on top of the combined model. Switch tabs to inspect\n"
            "another population."
        )
        self.show_individual_cb.stateChanged.connect(self._on_show_individual_changed)
        opt_row.addWidget(self.show_individual_cb)
        opt_row.addStretch()
        lay.addLayout(opt_row)

        # ── Action buttons (4-slot layout: Graph Model | (empty) | Fit | Fix limits?) ──
        # Three buttons get equal stretch so they are the same width (~25% of
        # the row each); slot 2 is an expanding spacer that fills the gap.
        btn_row1 = QHBoxLayout()
        btn_row1.setSpacing(6)

        self.btn_graph = QPushButton('Graph Model')
        self.btn_graph.setMinimumHeight(28)
        self.btn_graph.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        set_button_role(self.btn_graph, 'graph')
        self.btn_graph.setToolTip(
            "Compute and display the current model curve without fitting.\n"
            "Use this to preview the model before running a fit."
        )
        self.btn_graph.clicked.connect(self.graph_model)
        self.btn_graph.setEnabled(False)

        self.btn_fit = QPushButton('Fit')
        self.btn_fit.setMinimumHeight(28)
        self.btn_fit.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        set_button_role(self.btn_fit, 'primary')
        self.btn_fit.setToolTip(
            "Fit the population model to the loaded data using the current parameters.\n"
            "Checked parameters are varied; unchecked parameters are held fixed."
        )
        self.btn_fit.clicked.connect(self.run_fit)
        self.btn_fit.setEnabled(False)

        self.btn_fix_limits = QPushButton('Fix limits?')
        self.btn_fix_limits.setMinimumHeight(28)
        self.btn_fix_limits.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        set_button_role(self.btn_fix_limits, 'helper')
        self.btn_fix_limits.setToolTip(
            "Set all fit limits to roughly 0.2× … 5× the current parameter values.\n"
            "Convenient starting point before running a constrained fit."
        )
        self.btn_fix_limits.clicked.connect(self.fix_all_limits)
        self.btn_fix_limits.setEnabled(False)

        # "Revert" lives in the standard output section below, next to
        # "Results to graph" — matches the shared template used by the
        # other fit panels.
        btn_row1.addWidget(self.btn_graph, 1)
        btn_row1.addStretch(1)         # slot 2 left intentionally empty
        btn_row1.addWidget(self.btn_fit, 1)
        btn_row1.addWidget(self.btn_fix_limits, 1)
        lay.addLayout(btn_row1)

        lay.addWidget(_sep())

        # ── Results area ─────────────────────────────────────────────────
        res_group = QGroupBox('Fit Results')
        res_lay = QGridLayout(res_group)
        res_lay.addWidget(QLabel('χ²:'), 0, 0)
        self.chi2_lbl = QLabel('—')
        res_lay.addWidget(self.chi2_lbl, 0, 1)
        res_lay.addWidget(QLabel('χ²/dof:'), 0, 2)
        self.rchi2_lbl = QLabel('—')
        res_lay.addWidget(self.rchi2_lbl, 0, 3)
        res_lay.addWidget(QLabel('DOF:'), 1, 0)
        self.dof_lbl = QLabel('—')
        res_lay.addWidget(self.dof_lbl, 1, 1)
        lay.addWidget(res_group)

        # ── Output buttons (standard layout matching other tools) ─────────
        # Each button is coloured by its function via set_button_role(); the
        # theme supplies a uniform disabled look.
        def _mkbtn(text, role, handler, tooltip=''):
            b = QPushButton(text)
            b.setMinimumHeight(26)
            set_button_role(b, role)
            b.clicked.connect(handler)
            if tooltip:
                b.setToolTip(tooltip)
            return b

        lay.addWidget(_sep())

        # Output buttons — shared template (Row 1..5).
        # Row 1: Results to graph + Revert back
        out1 = QHBoxLayout()
        out1.addWidget(_mkbtn('Results to graph', 'graph', self._results_to_graph,
                              'Annotate the I(Q) plot with fitted parameter values.'))
        self.btn_revert = _mkbtn('Revert back', 'revert', self.revert_to_pre_fit,
                                 'Restore parameters to their values before the last fit.')
        self.btn_revert.setEnabled(False)
        out1.addWidget(self.btn_revert)
        lay.addLayout(out1)

        # Row 2: Store in File + Load Setup from File…
        # (State is saved automatically on close — see closeEvent — so an
        # explicit "Save State" button is no longer needed.)
        out2 = QHBoxLayout()
        self.btn_save = _mkbtn('Store in File', 'settings', self.save_results,
                               'Save fit results to the HDF5 (NXcanSAS) file.\n'
                               'The full GUI setup is embedded so "Load Setup from File…"\n'
                               'can later restore every control.')
        self.btn_save.setEnabled(False)
        out2.addWidget(self.btn_save)
        out2.addWidget(_mkbtn('Load Setup from File…', 'setup',
                              self._load_setup_from_file,
                              'Restore every Modeling control (populations, fit flags,\n'
                              'bounds, q-range, …) from a NXcanSAS file previously saved\n'
                              'by pyirena or by the pyirena-ai agent.  Use this to pick up\n'
                              'where an AI run left off.'))
        lay.addLayout(out2)

        # Row 3: Save params to JSON + Load params from JSON
        out3 = QHBoxLayout()
        out3.addWidget(_mkbtn('Save params to JSON', 'settings', self.export_json,
                              'Save current Modeling parameters to a pyIrena JSON file.\n'
                              "Use 'Load params from JSON' to restore them later."))
        out3.addWidget(_mkbtn('Load params from JSON', 'settings', self._import_parameters,
                              'Load Modeling parameters from a previously saved pyIrena JSON file.\n'
                              "Use 'Save params to JSON' to create a compatible file."))
        lay.addLayout(out3)

        # Row 3b: results as text — clipboard or a Markdown file
        lay.addLayout(make_report_buttons(
            self,
            self.results_for_report,
            tool_key='modeling_results',
            default_stem='modeling',
            file_path_provider=lambda: str(self._file_path or ''),
            data_info_provider=self._data_info_for_report,
            status_setter=lambda msg: self.graph.set_status(msg, 'success'),
            folder_provider=self._get_data_folder,
            # Ctrl/⌘-click also writes the graph beside the report.
            image_widget_provider=lambda: getattr(self.graph, 'gl', None),
        ))

        # Row 4: Reset to Defaults (full width)
        lay.addWidget(_mkbtn('Reset to Defaults', 'revert', self._reset_to_defaults,
                             'Reset all parameters to their default values.'))

        # Row 5: Passes + cores + Calc. Uncertainty (MC)
        out5 = QHBoxLayout()
        out5.addWidget(QLabel('Passes:'))
        self.n_runs_spin = QSpinBox()
        self.n_runs_spin.setRange(1, 500)
        self.n_runs_spin.setValue(10)
        self.n_runs_spin.setFixedWidth(60)
        out5.addWidget(self.n_runs_spin)

        # Worker processes for the MC passes. Unlike the Global search 'cores'
        # spinner this one is always enabled — MC passes are independent of the
        # fit method. 0 shows as 'auto'.
        out5.addWidget(QLabel('cores:'))
        self.mc_workers_spin = QSpinBox()
        self.mc_workers_spin.setRange(0, max(1, os.cpu_count() or 1))
        self.mc_workers_spin.setValue(0)
        self.mc_workers_spin.setSpecialValueText('auto')
        self.mc_workers_spin.setFixedWidth(56)
        self.mc_workers_spin.setToolTip(
            "Worker processes for the Monte-Carlo passes.\n"
            "auto = all cores but two (the default); 1 = serial.\n"
            "Each pass is an independent refit, so this scales nearly linearly\n"
            "for slow models (complex form factors, several populations).\n"
            "Short runs stay serial automatically — starting worker processes\n"
            "would cost more than it saves. If the host cannot start workers,\n"
            "the passes fall back to serial."
        )
        out5.addWidget(self.mc_workers_spin)

        self.btn_mc = QPushButton('Calc. Uncertainty (MC)')
        self.btn_mc.setMinimumHeight(26)
        set_button_role(self.btn_mc, 'analysis')
        self.btn_mc.setToolTip(
            "Estimate parameter uncertainties by repeating the fit on noise-perturbed data.\n"
            "Set 'Passes' to control how many Monte Carlo replicates are used, and\n"
            "'cores' to spread them over worker processes.\n"
            "Click again while running to cancel; completed passes are still used."
        )
        self.btn_mc.clicked.connect(self.calc_uncertainty_mc)
        self.btn_mc.setEnabled(False)
        out5.addWidget(self.btn_mc)
        lay.addLayout(out5)

        scroll.setWidget(inner)

        panel_lay = QVBoxLayout(panel)
        panel_lay.setContentsMargins(0, 0, 0, 0)
        panel_lay.addWidget(scroll)

        # Set initial tab label styles (after all tabs exist)
        QTimer.singleShot(0, self._update_tab_labels)
        return panel

    # ── State (load/save) ────────────────────────────────────────────────────

    def load_state(self):
        mod_state = self._state.get('modeling') or {}
        # Slit keys are saved; read them back too (review #31).
        self._apply_slit_state(mod_state)
        self.bg_edit.setText(_fmt(mod_state.get('background', 0.0)))
        self.bg_fit_cb.setChecked(mod_state.get('fit_background', True))
        nl = mod_state.get('no_limits', False)
        self.no_limits_cb.setChecked(nl)
        self.autoupdate_cb.setChecked(mod_state.get('autoupdate', False))
        self.show_individual_cb.setChecked(mod_state.get('show_individual', False))
        fm = mod_state.get('fit_method', 'local')
        fm_idx = self.fit_method_combo.findData(fm)
        self.fit_method_combo.setCurrentIndex(fm_idx if fm_idx >= 0 else 0)
        dw = int(mod_state.get('de_workers', 1))
        self.de_workers_spin.setValue(
            max(self.de_workers_spin.minimum(),
                min(dw, self.de_workers_spin.maximum())))
        self.n_runs_spin.setValue(mod_state.get('n_mc_runs', 10))
        mw = int(mod_state.get('mc_workers', 0))
        self.mc_workers_spin.setValue(
            max(self.mc_workers_spin.minimum(),
                min(mw, self.mc_workers_spin.maximum())))

        pops = mod_state.get('populations', [])
        for i, pw in enumerate(self._pop_widgets):
            if i < len(pops):
                pw.from_full_dict(pops[i])

        # Re-apply no-limits visibility after populations are fully loaded,
        # because from_full_dict() rebuilds parameter rows that reset visibility
        self._on_no_limits_changed(
            Qt.CheckState.Checked.value if nl else Qt.CheckState.Unchecked.value
            if hasattr(Qt.CheckState, 'Checked') else (2 if nl else 0)
        )

    def _collect_state(self) -> dict:
        """Return a snapshot of the current panel state.

        Same shape that ``_save_state()`` writes to StateManager and that
        ``_load_state()`` re-applies — so this dict can be embedded in an
        NXcanSAS file (``setup_state`` kwarg) and later restored verbatim
        via "Load Setup from File…".
        """
        state = {
            'background':    _parse(self.bg_edit.text(), 0.0),
            'fit_background': self.bg_fit_cb.isChecked(),
            'no_limits':     self.no_limits_cb.isChecked(),
            'autoupdate':    self.autoupdate_cb.isChecked(),
            'show_individual': self.show_individual_cb.isChecked(),
            # Persist the raw selection (not the no-limits-forced value) so the
            # user's choice survives toggling 'No limits?'.
            'fit_method':    self.fit_method_combo.currentData() or 'local',
            'de_workers':    self.de_workers_spin.value(),
            'n_mc_runs':     self.n_runs_spin.value(),
            'mc_workers':    self.mc_workers_spin.value(),
            'q_min':         None,
            'q_max':         None,
            'populations':   [pw.to_full_dict() for pw in self._pop_widgets],
            # Slit settings, so a replay fits the same data the GUI did
            # (issue #38); ModelingConfig.from_dict reads the first two.
            **self.slit_state_keys(),
        }
        if self._data_q is not None:
            q_lo, q_hi = self.graph.get_q_range()
            state['q_min'] = float(q_lo)
            state['q_max'] = float(q_hi)
        return state

    def save_state(self):
        self._state.update('modeling', self._collect_state())
        self._state.save()

    # ── Signal handlers ──────────────────────────────────────────────────────

    def _on_pop_changed(self):
        # Throttled autoupdate: only fires when "Autoupdate?" is checked.
        # The user presses "Graph Model" manually when autoupdate is off.
        # A population's type may have just changed, so keep the B/P prefit
        # button's enabled state in sync with the active tab.
        self._update_prefit_buttons_enabled()
        self._request_auto_update()

    def _request_auto_update(self):
        """Schedule a throttled model recompute if autoupdate is enabled.

        Single-shot timer, 150 ms — parameter changes set a pending flag but
        never restart a running timer, so the GUI stays responsive and
        graph_model() always reads the latest values when the timer fires.
        """
        if not self.autoupdate_cb.isChecked():
            return
        if self._data_q is None:
            return
        if self._fit_worker is not None and self._fit_worker.isRunning():
            return
        self._auto_update_pending = True
        if not self._auto_update_timer.isActive():
            self._auto_update_timer.start()

    def _do_auto_update(self):
        """Throttled auto-update: recompute with the latest values, then
        re-arm if more changes arrived during the (blocking) graph call."""
        self._auto_update_pending = False
        if (self.autoupdate_cb.isChecked() and self._data_q is not None
                and not (self._fit_worker is not None
                         and self._fit_worker.isRunning())):
            self.graph_model(silent=True)
        if self._auto_update_pending and not self._auto_update_timer.isActive():
            self._auto_update_timer.start()

    def _on_autoupdate_changed(self, _state):
        """When autoupdate is switched on, immediately refresh the model."""
        if self.autoupdate_cb.isChecked():
            self._request_auto_update()

    def _on_show_individual_changed(self, _state):
        """Refresh the plot when the individual-curve overlay is toggled."""
        if self._data_q is not None:
            self.graph_model(silent=True)

    def _on_pop_tab_changed(self, _index):
        """When the selected population tab changes, refresh the individual
        curve overlay if that display mode is active."""
        self._update_prefit_buttons_enabled()
        if self.show_individual_cb.isChecked() and self._data_q is not None:
            self.graph_model(silent=True)

    def _active_pop_tab(self) -> 'PopulationTab | None':
        """Return the currently selected PopulationTab, or None."""
        idx = self.pop_tabs.currentIndex()
        if 0 <= idx < len(self._pop_widgets):
            return self._pop_widgets[idx]
        return None

    def _update_prefit_buttons_enabled(self):
        """Enable 'Fit B/P' only when the active tab is a Unified Fit Level."""
        if not hasattr(self, 'prefit_bp_btn'):
            return
        tab = self._active_pop_tab()
        self.prefit_bp_btn.setEnabled(tab is not None and tab.is_unified_level())

    def _prefit_cursor_data(self):
        """Return (q, I, q_min, q_max) sliced to the cursor Q window, or None.

        Selects finite, positive-Q, positive-I points inside the current cursor
        range.  Shows a status message and returns None when unavailable.
        """
        if self._data_q is None:
            self.graph.set_status('Load data before prefitting the background.', 'warning')
            return None
        q_min, q_max = self.graph.get_q_range()
        q = self._data_q
        I = self._data_I
        mask = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
        mask &= (q >= q_min) & (q <= q_max)
        if mask.sum() < 1:
            self.graph.set_status('No data points between the cursors.', 'warning')
            return None
        return q[mask], I[mask], float(q[mask].min()), float(q[mask].max())

    def _prefit_uf_power_law(self):
        """Prefit the active Unified-Level population's B·Q⁻ᴾ over the cursors.

        Respects the population's P "Fit?" checkbox: unchecked → fit only B at
        the current P; checked → fit both B and P.  Writes starting values into
        the population widgets (does not run the full fit).
        """
        from pyirena.core.backgrounds import fit_power_law_bg, fit_power_law_bg_fixed_p

        tab = self._active_pop_tab()
        if tab is None or not tab.is_unified_level():
            self.graph.set_status(
                'Select a Unified Fit Level population tab first.', 'warning')
            return

        sliced = self._prefit_cursor_data()
        if sliced is None:
            return
        q, I, q_min, q_max = sliced
        if len(q) < 2:
            self.graph.set_status('Need ≥2 points between the cursors for B/P.', 'warning')
            return

        if tab.uf_p_is_fit():
            B, P = fit_power_law_bg(q, I, q_min, q_max)
            tab.set_uf_power_law(B, P)
        else:
            P = tab.uf_current_p()
            B = fit_power_law_bg_fixed_p(q, I, q_min, q_max, P)
            tab.set_uf_power_law(B)   # leave P as the user set it

        self.graph.set_status(f'Prefit power-law: B={B:.4g}  P={P:.4g}', 'success')
        if self._data_q is not None:
            self.graph_model(silent=True)

    def _prefit_flat_background(self):
        """Prefit the global flat Background as the median intensity over cursors.

        The user places the cursors over a high-Q window where the structural
        scattering has decayed to the flat noise floor; the median of I there is
        a robust estimate of the flat background.  (Median, not mean, because
        high-Q data is long-tailed.)  Writes a starting value into the global
        Background field; does not run the full fit.
        """
        sliced = self._prefit_cursor_data()
        if sliced is None:
            return
        q, I, q_min, q_max = sliced
        flat = float(np.median(I))
        self.bg_edit.setText(_fmt(flat))
        self._on_pop_changed()
        self.graph.set_status(
            f'Prefit flat background = {flat:.4g}  '
            f'(median I over {q_min:.3g}–{q_max:.3g} Å⁻¹)', 'success')
        if self._data_q is not None:
            self.graph_model(silent=True)

    def fix_all_limits(self):
        """Set fit limits for every population to a sensible bracket around
        the current values, mirroring Unified Fit's "Fix limits?" button."""
        if self.no_limits_cb.isChecked():
            return
        for pw in self._pop_widgets:
            pw.fix_limits()
        n = sum(1 for pw in self._pop_widgets if pw.use_cb.isChecked())
        self.graph.set_status(
            f'Fixed fit limits for {n} active population(s).', 'success'
        )

    def _on_no_limits_changed(self, state):
        no_lim = (state == Qt.CheckState.Checked.value
                  if hasattr(Qt.CheckState, 'Checked') else state == 2)
        for pw in self._pop_widgets:
            pw.set_no_limits(no_lim)
        if hasattr(self, 'btn_fix_limits'):
            self.btn_fix_limits.setEnabled(
                (not no_lim) and self._data_q is not None
            )
        # Global fit needs finite bounds. Grey out the selector while
        # unconstrained fitting is active (the fit itself is forced to local
        # via _current_fit_method); the selection is kept, not reset, so the
        # user's choice returns when 'No limits?' is switched back off.
        if hasattr(self, 'fit_method_combo'):
            self.fit_method_combo.setEnabled(not no_lim)
        self._sync_de_workers_enabled()

    def _data_q_range(self):
        """Return the loaded data's (q_lo, q_hi), or None — used to clamp typed Q."""
        if self._data_q is None or len(self._data_q) == 0:
            return None
        return float(np.nanmin(self._data_q)), float(np.nanmax(self._data_q))

    def _on_q_range_typed(self, q_lo: float, q_hi: float):
        """The user typed a Q range; cursors already moved. Refresh the model."""
        if self.autoupdate_cb.isChecked() and self._data_q is not None:
            self.graph_model(silent=True)

    def _on_cursor_moved(self):
        """Keep the editable Q min / Q max fields in step with cursor drags."""
        self.q_range_fields.refresh()

    def _open_help(self):
        QDesktopServices.openUrl(QUrl(docs_url("modeling")))

    def _update_tab_labels(self, *_):
        """Update tab text (with optional label) and color per-population."""
        bar = self.pop_tabs.tabBar()
        for i, pw in enumerate(self._pop_widgets):
            active = pw.use_cb.isChecked()
            color = POP_COLORS[i % len(POP_COLORS)]
            label = pw.label_edit.text().strip()
            tab_text = f'P{i+1}: {label[:14]}' if label else f'P{i+1}'
            self.pop_tabs.setTabText(i, tab_text)
            bar.setTabTextColor(i, QColor(color) if active else QColor('#999999'))

    # ── File I/O ─────────────────────────────────────────────────────────────

    def _generated_error(self, I):
        """σ for data without uncertainties: I × the Data Selector's
        "Generated uncertainty fraction" (Configure → Text File Options).

        That setting is the user's stated choice of σ, so it is what the fit
        weights by and what Monte-Carlo perturbs with. Until 1.2.1 Modeling
        hard-coded 5 % here regardless of the setting (issue #38).
        """
        from pyirena.state.state_manager import text_import_settings
        frac = text_import_settings(self._state)["error_fraction"]
        return np.abs(np.asarray(I, dtype=float)) * frac

    def _repaired_error(self, I, err, q=None):
        """σ for display and residuals, by the shared point rule.

        :func:`pyirena.core.fit_data.residual_sigma`: σ <= 0 or non-finite is
        repaired to |I| × the generated fraction; where that is still not
        positive (I = 0) σ is NaN, so the point shows no residual. Missing σ
        is estimated from the data (needs *q*), as batch and the API do; the
        panel's own rule floored such points at 1e-30 in the engine, giving
        them a weight of ~1e60 (consolidated 26-12-2026).
        """
        from pyirena.core.fit_data import residual_sigma
        from pyirena.state.state_manager import text_import_settings
        frac = text_import_settings(self._state)["error_fraction"]
        if err is None and q is None:
            return self._generated_error(I)
        return residual_sigma(np.asarray(I, dtype=float), err, frac, q=q)

    def _fit_arrays(self):
        """``(q, I, σ)`` the fit runs on: :func:`prepare_fit_arrays` of the data.

        The shared rule of every tool (fit_runner, batch, API): sorted by Q,
        equal Q merged, σ repaired, points without a usable σ dropped.
        """
        from pyirena.core.fit_data import prepare_fit_arrays
        from pyirena.state.state_manager import text_import_settings
        frac = text_import_settings(self._state)["error_fraction"]
        prep = prepare_fit_arrays(self._data_q, self._data_I, self._data_dI, frac)
        return prep.q, prep.intensity, prep.error

    def _on_loader_data_loaded(self, data, hdf5_path: str, display_name: str):
        """Slot wired to DataFileLoaderRow.data_loaded — calls set_data."""
        import numpy as _np
        q   = _np.asarray(data['Q'],        dtype=float)
        I   = _np.asarray(data['Intensity'], dtype=float)
        err = data.get('Error')
        dI  = self._repaired_error(I, err, q=q)
        self.set_data(q, I, dI,
                      filename=display_name,
                      filepath=hdf5_path,
                      is_nxcansas=True,
                      slit_length=float(data.get('slit_length', 0.0) or 0.0),
                      is_slit_smeared=bool(data.get('is_slit_smeared', False)))

    def _reload_data_with_smearing(self, prefer_slit_smeared):
        """Reload the current file's desmeared or slit-smeared dataset."""
        fp = self._file_path
        if not fp:
            return
        try:
            import numpy as _np

            from pyirena.io.hdf5 import readGenericNXcanSAS
            d = readGenericNXcanSAS(str(Path(fp).parent), Path(fp).name,
                                    prefer_slit_smeared=prefer_slit_smeared)
            if d is None:
                return
            I = _np.asarray(d['Intensity'], dtype=float)
            err = d.get('Error')
            dI = self._repaired_error(I, err, q=_np.asarray(d['Q'], dtype=float))
            self.set_data(_np.asarray(d['Q'], dtype=float), I, dI,
                          filename=Path(fp).name,
                          filepath=str(fp), is_nxcansas=True,
                          slit_length=float(d.get('slit_length', 0.0) or 0.0),
                          is_slit_smeared=bool(d.get('is_slit_smeared', False)))
        except Exception as exc:
            self.graph.set_status(f"Could not reload data: {exc}", 'error')

    def _replot_after_slit_change(self):
        if getattr(self, '_data_q', None) is not None:
            self.graph_model(silent=True)

    def set_data(
        self,
        q: np.ndarray,
        I: np.ndarray,
        dI,
        filename: str,
        filepath: str = '',
        is_nxcansas: bool = True,
        slit_length: float = 0.0,
        is_slit_smeared: bool = False,
    ):
        """Accept pre-loaded Q/I/dI arrays (called from Data Selector)."""
        q = np.asarray(q, dtype=float)
        I = np.asarray(I, dtype=float)
        # Generated fraction for missing σ (was a fixed 5 % on this entry
        # point), repaired σ <= 0 — one rule for every way data arrive.
        dI = self._repaired_error(I, dI, q=q)

        self._file_path = Path(filepath) if filepath else None
        self._data_q = q
        self._data_I = I
        self._data_dI = dI
        self._fit_data_arrays = None   # belongs to the previous data
        self._data_generation += 1
        self._fit_stamp = None   # no fit belongs to the new data (#27)

        # New data invalidate the previous fit. Without this, Store in File
        # after loading another file wrote the previous file's result (its
        # model curve, parameters and χ²) into the new file, silently. The
        # parameters stay in the tabs: the next fit starts from them.
        self._last_result = None
        self._last_quality_metrics = None
        self.btn_save.setEnabled(False)
        if self._mc_worker is None or not self._mc_worker.isRunning():
            self.btn_mc.setEnabled(False)

        self._refresh_slit_ui_from_data(slit_length, is_slit_smeared, filepath)

        self.data_loader.set_filename(filename)
        self.graph._itx_sample_label = filename   # route ITX export into this sample's folder
        if filepath:
            self.graph.data_folder = str(Path(filepath).parent)

        q_min = float(q.min())
        q_max = float(q.max())
        reset_user_view(*self.graph.view_plots())   # new data → full view
        self.graph.plot_data(q, I, dI)
        set_robust_y_range(self.graph.iq_plot, I)
        self.graph.add_cursors(np.log10(q_min), np.log10(q_max))
        self.graph.set_q_range(q_min, q_max)   # exact data ends (review 37)

        # Restore the saved Q range, each bound clamped to this file's data by
        # the shared rule (#32). It used to fall back to the full range when
        # the new grid ended slightly earlier than the saved range.
        mod_state = self._state.get('modeling') or {}
        saved_q_min = mod_state.get('q_min')
        saved_q_max = mod_state.get('q_max')
        if saved_q_min is not None or saved_q_max is not None:
            from pyirena.gui.q_range_ui import clamp_q_range
            rng = clamp_q_range(saved_q_min if saved_q_min is not None else q_min,
                                saved_q_max if saved_q_max is not None else q_max, q)
            if rng is not None:
                self.graph.set_q_range(*rng)

        self.graph.set_status(
            f'Loaded {filename}: {len(q)} points, '
            f'Q ∈ [{q_min:.4g}, {q_max:.4g}] Å⁻¹', 'success',
        )

        self.q_range_fields.refresh()

        self.btn_graph.setEnabled(True)
        self.btn_fit.setEnabled(True)
        self.btn_fix_limits.setEnabled(not self.no_limits_cb.isChecked())

    # ── Series drawer hooks (see gui/series/host.py) ─────────────────────────

    def series_fit_busy(self) -> bool:
        mc_running = self._mc_worker is not None and self._mc_worker.isRunning()
        return bool(self._fit_pending or mc_running)

    def series_has_data(self) -> bool:
        return self._data_q is not None

    def series_restore(self, state: dict) -> None:
        # Same path as Load Setup from File: load_state reads the manager.
        # The Q range in *state* is applied by set_data when the file loads.
        import copy as _copy
        self._state.update('modeling', _copy.deepcopy(state))
        self.load_state()

    def _series_status_text(self) -> str:
        # The status label belongs to the graph window; reading
        # ``self.status_lbl`` raised AttributeError on a failed Series fit.
        return self.graph.status_lbl.text()

    def _series_set_status(self, text: str) -> None:
        self.graph.set_status(text, 'error')

    def load_file(self, file_path: Path):
        """Load SAS data from a file (HDF5 or text). Used by __main__."""
        from pyirena.gui.data_loading import load_data_file
        res = load_data_file(self, str(file_path))
        if res is None:
            return
        data, hdf5_path, display_name = res
        self._on_loader_data_loaded(data, hdf5_path, display_name)

    # ── Build ModelingConfig from GUI ────────────────────────────────────────

    def _current_fit_method(self) -> str:
        """Selected fit method, forced to 'local' in no-limits mode (the
        global search needs finite bounds)."""
        if self.no_limits_cb.isChecked():
            return 'local'
        return self.fit_method_combo.currentData() or 'local'

    def _sync_de_workers_enabled(self, *_):
        """The 'cores' spinbox is only meaningful for the Global method with
        finite bounds; grey it out otherwise."""
        if not hasattr(self, 'de_workers_spin'):
            return
        is_global = (self.fit_method_combo.currentData() == 'global'
                     and not self.no_limits_cb.isChecked())
        self.de_workers_spin.setEnabled(is_global)

    def _build_config(self) -> ModelingConfig:
        populations = [pw.to_population() for pw in self._pop_widgets]
        q_lo, q_hi = self.graph.get_q_range()
        return ModelingConfig(
            populations=populations,
            background=_parse(self.bg_edit.text(), 0.0),
            fit_background=self.bg_fit_cb.isChecked(),
            background_limits=(0.0, 1e10),
            q_min=q_lo,
            q_max=q_hi,
            no_limits=self.no_limits_cb.isChecked(),
            n_mc_runs=self.n_runs_spin.value(),
            fit_method=self._current_fit_method(),
            de_workers=self.de_workers_spin.value(),
            mc_workers=self.mc_workers_spin.value(),
            use_slit_smearing=self.slit_active(),
            slit_length=self.current_slit_length(),
        )

    def _write_config_back(self, config: ModelingConfig):
        """Write fitted config back into GUI widgets."""
        self.bg_edit.setText(_fmt(config.background))
        for i, pop in enumerate(config.populations):
            if i < len(self._pop_widgets):
                self._pop_widgets[i].from_population(pop)

    # ── Graph Model ──────────────────────────────────────────────────────────

    def graph_model(self, silent: bool = False):
        """Calculate and display the model without fitting.

        When ``silent`` is True (autoupdate path), invalid states return
        quietly instead of raising modal dialogs.
        """
        if self._data_q is None:
            if not silent:
                QMessageBox.information(self, 'No data',
                                       'Please open an HDF5 file first.')
            return

        try:
            config = self._build_config()
            active = [p for p in config.populations if p.enabled]
            if not active:
                if not silent:
                    QMessageBox.information(self, 'No populations',
                                            'Enable at least one population tab.')
                return

            q_range = (config.q_min, config.q_max)
            mask = (self._data_q >= q_range[0]) & (self._data_q <= q_range[1])
            q = self._data_q[mask]
            if len(q) == 0:
                if not silent:
                    QMessageBox.warning(self, 'Empty range',
                                        'No data points in the selected Q range.')
                return

            self._engine.clear_cache()
            I_total, pop_idx, pop_I, pop_dist = self._engine.total_intensity_maybe_smeared(
                config, q, use_cache=True
            )

            # Build a mock ModelingResult for plotting
            r_grids, v_dists, n_dists = [], [], []
            derived = []
            for (rg, vd, nd), pi in zip(pop_dist, pop_idx):
                r_grids.append(rg)
                v_dists.append(vd)
                n_dists.append(nd)
                from pyirena.core.modeling import compute_derived
                derived.append(compute_derived(rg, vd, nd, config.populations[pi]))

            resid = None
            if self._data_dI is not None:
                resid = ((self._data_I[mask] - I_total)
                         / np.maximum(self._data_dI[mask], 1e-30))

            from datetime import datetime
            mock = ModelingResult(
                config=config,
                chi_squared=0.0, reduced_chi_squared=0.0, dof=0,
                timestamp=datetime.now().isoformat(timespec='seconds'),
                model_q=q, model_I=I_total,
                pop_indices=pop_idx, pop_model_I=pop_I,
                radius_grids=r_grids, volume_dists=v_dists,
                number_dists=n_dists, derived=derived,
                residuals=resid,
            )

            # Replot data then overlay model
            self.graph.iq_plot.clear()
            self.graph._pop_items.clear()
            self.graph._total_item = None
            self.graph.clear_result_annotations()
            if self.graph._cursor_left_line is not None:
                self.graph.iq_plot.addItem(self.graph._cursor_left_line)
                self.graph.iq_plot.addItem(self.graph._cursor_right_line)

            s, e = plot_iq_data(self.graph.iq_plot, self._data_q, self._data_I,
                                self._data_dI, label='Data')
            self.graph._data_items = [s, e]
            set_robust_y_range(self.graph.iq_plot, self._data_I)

            # The combined model is always drawn. "Show individual?" overlays
            # the active tab's population curve on top of the combined model.
            highlight = None
            not_enabled_msg = None
            if self.show_individual_cb.isChecked():
                sel = self.pop_tabs.currentIndex()
                if sel in pop_idx:
                    highlight = sel
                else:
                    not_enabled_msg = (
                        f'P{sel + 1} is not enabled — showing combined model only.'
                    )
            self.graph.plot_model(mock, highlight_pop=highlight)
            if highlight is not None:
                self.graph.set_status(
                    f'Combined model + individual P{highlight + 1}.', 'success'
                )
            elif not_enabled_msg:
                self.graph.set_status(not_enabled_msg, 'warning')
            else:
                self.graph.set_status('Model graphed successfully.', 'success')

        except Exception as e:
            self.graph.set_status(f'Error: {e}', 'error')
            log.exception("Error traceback")

    # ── Fit ──────────────────────────────────────────────────────────────────

    def run_fit(self):
        """Start a background fit and update GUI when done."""
        # If already fitting, treat click as a cancel request
        if self._fit_worker is not None and self._fit_worker.isRunning():
            self._fit_worker.cancel()
            self.btn_fit.setEnabled(False)
            self.graph.set_status('Cancelling fit …', 'working')
            return

        if self._data_q is None:
            self._tell_user('No data', 'Please open an HDF5 file first.', 'information')
            return

        config = self._build_config()
        active = [p for p in config.populations if p.enabled]
        if not active:
            self._tell_user('No populations', 'Enable at least one population tab.',
                            'information')
            return

        # Snapshot current parameters so user can revert if fit is poor
        self._pre_fit_state = {
            'bg': self.bg_edit.text(),
            'bg_fit': self.bg_fit_cb.isChecked(),
            'populations': [pw.to_full_dict() for pw in self._pop_widgets],
        }

        self._engine.clear_cache()
        self.btn_fit.setText('Cancel Fit')
        set_button_role(self.btn_fit, 'stop')
        self.btn_graph.setEnabled(False)
        self.btn_mc.setEnabled(False)
        self.btn_revert.setEnabled(False)
        self.graph.set_status('Fitting … please wait.', 'working')

        self._fit_data_arrays = self._fit_arrays()
        self._fit_worker = _FitWorker(
            self._engine, config, *self._fit_data_arrays,
            parent=self,
        )
        self._fit_worker.finished.connect(self._on_fit_done)
        self._fit_worker.error.connect(self._on_fit_error)
        self._fit_pending = True
        self._start_job()
        self._fit_worker.start()

    # ── Background-job bookkeeping (review #26) ──────────────────────────────

    def _start_job(self) -> None:
        """A fit or MC starts: no new file may be loaded until it ends."""
        self._job_generation = self._data_generation
        self.data_loader.setEnabled(False)

    def _end_job(self) -> bool:
        """A fit or MC ended. Returns False when it ran on the previous data."""
        self.data_loader.setEnabled(True)
        if self._job_generation == self._data_generation:
            return True
        self.graph.set_status(
            'The job started on the previous data finished after new data were '
            'loaded; its result was discarded. Fit again.', 'warning')
        return False

    def _restore_fit_button(self):
        """Restore the Fit button to its normal appearance after fitting/cancel."""
        self.btn_fit.setText('Fit')
        set_button_role(self.btn_fit, 'primary')

    def _on_fit_done(self, result):
        self._fit_pending = False
        self._restore_fit_button()
        if not self._end_job():
            self.btn_fit.setEnabled(True)
            self.btn_graph.setEnabled(True)
            return
        self._last_result = result

        try:
            # Update GUI with best-fit parameters
            self._write_config_back(result.config)
            self.bg_edit.setText(_fmt(result.config.background))

            # Chi² display
            self.chi2_lbl.setText(f'{result.chi_squared:.4f}')
            self.rchi2_lbl.setText(f'{result.reduced_chi_squared:.4f}')
            self.dof_lbl.setText(str(result.dof))

            # Replot
            self.graph.iq_plot.clear()
            self.graph._pop_items.clear()
            self.graph._total_item = None
            self.graph.clear_result_annotations()
            if self.graph._cursor_left_line is not None:
                self.graph.iq_plot.addItem(self.graph._cursor_left_line)
                self.graph.iq_plot.addItem(self.graph._cursor_right_line)

            s, e = plot_iq_data(self.graph.iq_plot, self._data_q, self._data_I,
                                self._data_dI, label='Data')
            self.graph._data_items = [s, e]
            set_robust_y_range(self.graph.iq_plot, self._data_I)
            # Honour "Show individual?" for the fitted result too.
            fit_highlight = None
            if self.show_individual_cb.isChecked():
                sel = self.pop_tabs.currentIndex()
                if sel in result.pop_indices:
                    fit_highlight = sel
            self.graph.plot_model(result, highlight_pop=fit_highlight)

            # Residuals over fitted Q range — rescaled (robust, MAD-based) +
            # quality summary, uniform across all fit tools.
            # On the arrays the fit ran on (_fit_arrays), so the model curve
            # lines up point for point.
            fq, fI, fdI = getattr(self, '_fit_data_arrays', None) or self._fit_arrays()
            mask = (fq >= result.config.q_min) & (fq <= result.config.q_max)
            q_fit  = fq[mask]
            dI_fit = fdI[mask]
            from pyirena.gui.quality_display import compute_quality_display
            n_free = max(1, len(q_fit) - int(result.dof))
            q_plot, r_prime, _q_suffix, _m = compute_quality_display(
                q_fit, fI[mask], result.model_I, dI_fit, n_params=n_free)
            self.graph.plot_residuals(q_plot, r_prime)
            self._last_quality_metrics = _m  # stashed for save → NeXus

            # Populate derived results on each active population tab
            for k, pi in enumerate(result.pop_indices):
                if pi < len(self._pop_widgets) and k < len(result.derived):
                    self._pop_widgets[pi].set_derived(result.derived[k])

            msg = (f'Fit done.  χ² = {result.chi_squared:.4f},  '
                   f'χ²/dof = {result.reduced_chi_squared:.4f},  '
                   f'DOF = {result.dof}{_q_suffix}')
            warns = getattr(result, 'fit_warnings', None) or []
            if warns:
                # Status line gets a compact summary; full text goes to the
                # log so nothing is lost on long warning lists.
                for w in warns:
                    log.warning(f'Modeling fit warning: {w}')
                msg += '  ⚠ ' + '  |  '.join(warns)
                self.graph.set_status(msg, 'warning')
            else:
                self.graph.set_status(msg, 'success')
        except Exception as exc:
            log.exception("Error traceback")
            self.graph.set_status(f'Fit completed but display error: {exc}', 'error')

        # Always re-enable buttons and save state, even if display code fails
        self.btn_fit.setEnabled(True)
        self.btn_graph.setEnabled(True)
        self.btn_mc.setEnabled(True)
        self.btn_save.setEnabled(True)
        self.btn_revert.setEnabled(self._pre_fit_state is not None)
        self.save_state()
        # Remember the setup this fit belongs to; Store refuses after any
        # change to it (review #27).
        self._stamp_fit()

    def _on_fit_error(self, msg: str):
        self._fit_pending = False
        self._restore_fit_button()
        if not self._end_job():
            self.btn_fit.setEnabled(True)
            self.btn_graph.setEnabled(True)
            return
        self.graph.set_status(f'Fit error: {msg}', 'error')
        self.btn_fit.setEnabled(True)
        self.btn_graph.setEnabled(True)
        self.btn_revert.setEnabled(self._pre_fit_state is not None)

    def revert_to_pre_fit(self):
        """Restore all parameters to the snapshot taken just before the last fit."""
        if self._pre_fit_state is None:
            QMessageBox.information(self, 'No snapshot', 'Run a fit first to create a snapshot.')
            return
        s = self._pre_fit_state
        self.bg_edit.setText(s['bg'])
        self.bg_fit_cb.setChecked(s['bg_fit'])
        for i, pw in enumerate(self._pop_widgets):
            if i < len(s['populations']):
                pw.from_full_dict(s['populations'][i])
        self.graph.set_status('Reverted to pre-fit parameters.', 'info')
        self._update_tab_labels()

    # ── MC uncertainty ────────────────────────────────────────────────────────

    def calc_uncertainty_mc(self):
        """Start Monte-Carlo uncertainty estimation in a background thread."""
        # If MC is already running, treat the click as a cancel request — same
        # pattern as the Fit button. Passes already in flight finish, so this
        # takes effect within roughly one pass.
        if self._mc_worker is not None and self._mc_worker.isRunning():
            self._mc_worker.cancel()
            self.btn_mc.setEnabled(False)
            self.graph.set_status(
                'Cancelling MC — waiting for passes in flight …', 'working')
            return

        if self._last_result is None or self._data_q is None:
            QMessageBox.information(self, 'No result', 'Run a fit first.')
            return

        n = self.n_runs_spin.value()
        self._mc_progress = (0, n)
        self.btn_mc.setText('Cancel MC')
        set_button_role(self.btn_mc, 'stop')
        self.btn_fit.setEnabled(False)
        self.graph.set_status(f'Starting MC — 0 / {n} passes …', 'working')

        self._mc_worker = _MCWorker(
            self._engine, deepcopy(self._last_result.config),
            *self._fit_arrays(), n_runs=n,
            workers=self.mc_workers_spin.value(),
            parent=self,
        )
        self._mc_worker.progress.connect(self._on_mc_progress)
        self._mc_worker.finished.connect(self._on_mc_done)
        self._mc_worker.error.connect(self._on_mc_error)
        self._start_job()
        self._mc_worker.start()

    def _restore_mc_button(self):
        """Restore the MC button to its normal appearance after a run/cancel."""
        self.btn_mc.setText('Calc. Uncertainty (MC)')
        set_button_role(self.btn_mc, 'analysis')
        self.btn_mc.setEnabled(True)

    def _on_mc_progress(self, done: int, total: int):
        # Passes complete out of order when running in parallel, so this is a
        # completion count rather than a pass index.
        self._mc_progress = (done, total)
        self.graph.set_status(f'MC uncertainty — {done} / {total} passes …', 'working')

    def _on_mc_done(self, stds: dict):
        if not self._end_job():
            self._restore_mc_button()
            self.btn_mc.setEnabled(self._last_result is not None)
            self.btn_fit.setEnabled(True)
            return
        if self._last_result is not None:
            self._last_result.params_std = stds

        cancelled = self._mc_worker is not None and self._mc_worker.cancelled
        done, total = getattr(self, '_mc_progress', (0, 0))
        self._restore_mc_button()
        self.btn_fit.setEnabled(True)

        if stds:
            from pyirena.gui.fmt_utils import eng_fmt
            header = ('MC uncertainties (±1σ, cancelled after '
                      f'{done} of {total} passes):' if cancelled
                      else 'MC uncertainties (±1σ):')
            lines = [header] + [
                f'  {k}: ± {eng_fmt(v)}' for k, v in sorted(stds.items())
            ]
            self.graph.set_status('\n'.join(lines), 'warning' if cancelled else 'success')
        elif cancelled:
            self.graph.set_status(
                f'MC cancelled after {done} of {total} passes — too few to '
                'estimate uncertainty (need at least 2).',
                'warning',
            )
        else:
            self.graph.set_status(
                'MC uncertainty: no fittable parameters or too few successful runs.',
                'warning',
            )

    def _on_mc_error(self, msg: str):
        if not self._end_job():
            self._restore_mc_button()
            self.btn_mc.setEnabled(self._last_result is not None)
            self.btn_fit.setEnabled(True)
            return
        self.graph.set_status(f'MC error: {msg}', 'error')
        self._restore_mc_button()
        self.btn_fit.setEnabled(True)

    # ── Save / Export ─────────────────────────────────────────────────────────

    def results_for_report(self):
        """Current fit in the dict shape :mod:`pyirena.core.reporting` takes.

        Delegates to :func:`pyirena.core.modeling.result_to_report_dict`, which
        is also what the saved-file shape looks like, so the text copied from
        the panel matches the Data Selector's report for the same fit.
        """
        if self._last_result is None:
            return None
        from pyirena.core.modeling import result_to_report_dict

        return result_to_report_dict(
            self._last_result,
            fit_quality=getattr(self, '_last_quality_metrics', None),
        )

    def _data_info_for_report(self):
        """Q/I/error arrays for the report's data-summary section.

        The panel keeps its data in ``_data_q`` / ``_data_I`` / ``_data_dI``;
        ``_q`` / ``_I`` / ``_dI`` exist only on the worker threads, so reading
        those left the report without its data summary (review 37).
        """
        q = self._data_q
        intensity = self._data_I
        if q is None or intensity is None:
            return None
        return {'Q': q, 'I': intensity, 'I_error': self._data_dI}

    def _fit_stamp_extra(self) -> dict:
        """The fit Q range, which the setup dict leaves empty (#27)."""
        try:
            lo, hi = self.graph.get_q_range()
            return {"q_range": [float(lo), float(hi)]}
        except Exception:
            return {"q_range": None}

    def save_results(self):
        """Save ModelingResult to the current HDF5 file."""
        if self._last_result is None:
            return False
        if self._store_blocked_by_edits():
            return False
        if self._file_path is None:
            self._file_path = Path(QFileDialog.getSaveFileName(
                self, 'Save HDF5', '', 'HDF5 (*.hdf5 *.h5);;All (*)'
            )[0])
            if not self._file_path.name:
                return False
        # Snapshot the full GUI state for round-trip restore via
        # "Load Setup from File…".  We rebuild the same dict that
        # _save_state() persists so the embedded setup matches what
        # the user sees right now.
        try:
            setup_state = self._collect_state()
        except Exception:
            setup_state = None
        try:
            save_modeling_results(self._file_path, self._last_result,
                                  setup_state=setup_state,
                                  fit_quality=getattr(self, '_last_quality_metrics', None))
            self.graph.set_status(f'Results saved to {self._file_path.name}', 'success')
            return True
        except Exception as e:
            self._tell_user('Save error', str(e), 'critical')
        return False

    def _get_data_folder(self) -> str:
        """Return folder of the currently loaded file, or home dir."""
        if self._file_path is not None:
            return str(self._file_path.parent)
        return str(Path.home())

    def export_json(self):
        """Export current population parameters as a JSON config file."""
        default_path = str(Path(self._get_data_folder()) / 'pyirena_config.json')
        try:
            _save_opts = QFileDialog.Option.DontConfirmOverwrite | QFileDialog.Option.DontUseNativeDialog
        except AttributeError:
            _save_opts = QFileDialog.DontConfirmOverwrite | QFileDialog.DontUseNativeDialog
        path, _ = QFileDialog.getSaveFileName(
            self, 'Export Modeling Parameters', default_path,
            'pyIrena Config (*.json);;All Files (*)',
            options=_save_opts,
        )
        if not path:
            return
        if not path.lower().endswith('.json'):
            path += '.json'
        config_path = Path(path)

        # Load existing config and merge so other tool sections are preserved
        import datetime
        import json as _json
        try:
            from pyirena import __version__ as _version
        except Exception:
            _version = 'unknown'
        existing: dict = {}
        if config_path.exists():
            try:
                with open(config_path, 'r', encoding='utf-8') as f:
                    existing = _json.load(f)
            except Exception:
                existing = {}
            if '_pyirena_config' not in existing:
                QMessageBox.warning(
                    self, 'Not a pyIrena File',
                    f'The selected file is not a pyIrena configuration file:\n{config_path}\n\n'
                    'Choose a different file or enter a new filename.',
                )
                return
            if 'modeling' in existing:
                reply = QMessageBox.question(
                    self, 'Update Modeling Section?',
                    f'This file already has a Modeling section. Only that section will be '
                    f'updated — all other tool settings in this file are preserved.\n\n'
                    f'{config_path}',
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.Yes,
                )
                if reply != QMessageBox.StandardButton.Yes:
                    return

        now = datetime.datetime.now().isoformat(timespec='seconds')
        if '_pyirena_config' not in existing:
            existing['_pyirena_config'] = {
                'file_type': 'pyIrena Configuration File',
                'version': _version,
                'created': now,
            }
        existing['_pyirena_config']['modified'] = now
        existing['_pyirena_config']['written_by'] = f'pyIrena {_version}'

        mc = self._build_config()
        existing['modeling'] = {
            'background':     mc.background,
            'fit_background': mc.fit_background,
            'no_limits':      mc.no_limits,
            'fit_method':     mc.fit_method,
            'de_workers':     mc.de_workers,
            'n_mc_runs':      mc.n_mc_runs,
            'mc_workers':     mc.mc_workers,
            'q_min':          mc.q_min,
            'q_max':          mc.q_max,
            'populations':    [_pop_to_dict(p) for p in mc.populations],
            **self.slit_state_keys(),
        }
        try:
            with open(config_path, 'w', encoding='utf-8') as f:
                _json.dump(existing, f, indent=2)
            self.graph.set_status(f'Parameters exported to {config_path.name}', 'success')
        except Exception as e:
            QMessageBox.critical(self, 'Export error', str(e))

    def _load_setup_from_file(self):
        """Restore the full Modeling setup from a NXcanSAS file.

        Reads the ``_pyirena_config`` attribute embedded by
        :func:`pyirena.io.nxcansas_modeling.save_modeling_results` (or by
        the pyirena-ai agent) and applies it by pushing the state into
        :class:`StateManager` and triggering :meth:`load_state`, the same
        path used by JSON import.
        """
        from pyirena.gui.setup_loader import prompt_and_load_setup

        if self._file_path is not None:
            default_folder = str(self._file_path.parent)
            suggested = str(self._file_path)
        else:
            default_folder = self._get_data_folder()
            suggested = None

        def _apply(state: dict) -> None:
            self._state.update("modeling", state)
            self.load_state()

        prompt_and_load_setup(
            parent=self,
            tool="modeling",
            default_folder=default_folder,
            apply_state=_apply,
            on_status=lambda msg: self.graph.set_status(msg, 'success'),
            suggested_path=suggested,
        )

    def _import_parameters(self):
        """Import parameters from a pyIrena JSON configuration file."""
        import json
        default_path = self._get_data_folder()
        path, _ = QFileDialog.getOpenFileName(
            self, 'Import Modeling Parameters', default_path,
            'pyIrena Config (*.json);;All Files (*)',
        )
        if not path:
            return
        try:
            with open(path, 'r', encoding='utf-8') as f:
                config = json.load(f)
        except Exception as exc:
            QMessageBox.warning(self, 'Import failed', f'Could not read file:\n{exc}')
            return
        if '_pyirena_config' not in config:
            QMessageBox.warning(
                self, 'Not a pyIrena file',
                f'The selected file is not a pyIrena configuration file:\n{path}',
            )
            return
        if 'modeling' not in config:
            QMessageBox.warning(
                self, 'No Modeling parameters',
                f'The file does not contain a Modeling parameter section:\n{path}',
            )
            return
        self._state.update('modeling', config['modeling'])
        self.load_state()
        self.graph.set_status(f'Parameters imported from {Path(path).name}', 'success')

    def _results_to_graph(self):
        """Annotate the I(Q) plot with the current fitted parameter values."""
        if self._last_result is None:
            QMessageBox.warning(self, 'No fit results',
                                'Run a fit first to generate results.')
            return
        from pyirena.gui.fmt_utils import eng_fmt
        result = self._last_result
        lines = [f'χ²/dof = {eng_fmt(result.reduced_chi_squared)}']
        stds = result.params_std or {}

        def _valid(s):
            return s is not None and np.isfinite(s) and s > 0

        for k, d in enumerate(result.derived):
            pi = result.pop_indices[k]
            pop = result.config.populations[pi]
            pop_label = getattr(pop, 'label', '') or f'P{pi+1}'

            # Build a {param_name: std} map for this population by stripping the
            # 'pop{n}_{group}_' prefix.  MC std keys use the fitted-parameter
            # group (dist/ff/sf/uf/gp/mf/peak/scale/contrast); the derived-dict
            # names (B, G, Rg, P, position, …) usually match the fitted name,
            # so a prefix-stripped lookup covers all population types.
            pop_tag = f'pop{pi+1}'
            pop_stds: dict[str, float] = {}
            for full_key, sval in stds.items():
                parts = full_key.split('_', 2)        # ['pop2', 'uf', 'B']
                if len(parts) != 3 or parts[0] != pop_tag:
                    continue
                param_name = parts[2]                 # 'B' or 'scale'
                if _valid(sval):
                    pop_stds[param_name] = float(sval)

            for name, val in d.items():
                if val is None:
                    continue
                std = pop_stds.get(name)
                # volume_fraction is the fitted 'scale' itself (1.5.0).
                if std is None and name == 'volume_fraction':
                    std = pop_stds.get('scale')
                if _valid(std):
                    lines.append(f'{pop_label}: {name} = {eng_fmt(val)} ± {eng_fmt(std, sig=3)}')
                else:
                    lines.append(f'{pop_label}: {name} = {eng_fmt(val)}')
        self.graph.clear_result_annotations()
        self.graph.add_result_annotation('\n'.join(lines))
        self.graph.set_status('Results annotated on graph.', 'success')

    def _reset_to_defaults(self):
        """Reset all modeling parameters to their default values."""
        reply = QMessageBox.question(
            self, 'Reset to Defaults',
            'Reset all modeling parameters to their default values?\n'
            'This cannot be undone.',
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        )
        if reply != QMessageBox.StandardButton.Yes:
            return
        self._state.reset('modeling')
        self.load_state()
        self.graph.set_status('Parameters reset to defaults.', 'success')

    def closeEvent(self, event):
        """Save state automatically when the window is closed."""
        self.save_state()
        super().closeEvent(event)


# ──────────────────────────────────────────────────────────────────────────────
# Serialisation helpers for populations ↔ state dicts
# ──────────────────────────────────────────────────────────────────────────────

def _pop_to_dict(pop) -> dict:
    """Serialize any population dataclass to a dict (for JSON export).

    Delegates to the dataclass's own :meth:`to_dict`, which walks its fields.
    The hand-written version this replaces produced exactly the same keys and
    values for all six population types — verified field by field — but had to
    be edited every time a population gained a parameter.
    """
    return pop.to_dict()


def _pop_from_dict(d: dict):
    """Deserialize a dict to a population dataclass (dispatches on pop_type).

    Delegates to :func:`pyirena.core.modeling.population_from_dict`; the panel
    used to carry its own copy of the six-branch rebuild, which is the sort of
    duplicate that quietly stops matching the dataclass it is rebuilding.
    """
    pop = population_from_dict(d)
    if (d or {}).get('pop_type', 'size_dist') == 'size_dist':
        # A size-distribution population saved without "enabled" has always
        # come back disabled here — kept so old state files open the way they
        # used to.
        pop.enabled = bool((d or {}).get('enabled', False))
    return pop


def _pop_from_dict_size_dist(d: dict) -> SizeDistPopulation:
    """Deserialize a dict → SizeDistPopulation (reads size-dist keys only).

    Used when the panel restores a population of another type: the size-dist
    controls are still filled in from whatever the dict carries, so switching
    the type back does not lose what the user had.
    """
    d = d or {}
    pop = SizeDistPopulation.from_dict(d)
    # Two defaults this path has always used, which differ from the
    # dataclass's: a population is off unless the state says otherwise, and a
    # missing distribution falls back to the log-normal defaults rather than to
    # an empty dict.
    pop.enabled = bool(d.get('enabled', False))
    if not d.get('dist_params'):
        pop.dist_params = dict(DIST_DEFAULTS['lognormal'])
    return pop


# ──────────────────────────────────────────────────────────────────────────────
# StateManager helper (get/set section)
# ──────────────────────────────────────────────────────────────────────────────
# StateManager does not expose get/set directly; patch via state dict attribute.

def _sm_get(sm: StateManager, section: str, default=None):
    return sm.state.get(section, default if default is not None else {})


def _sm_set(sm: StateManager, section: str, value):
    sm.state[section] = value


# Monkey-patch if not available (StateManager usually has these):
if not hasattr(StateManager, 'get'):
    StateManager.get = lambda self, k, d=None: self.state.get(k, d)
if not hasattr(StateManager, 'set'):
    StateManager.set = lambda self, k, v: self.state.update({k: v})


# ──────────────────────────────────────────────────────────────────────────────
# CLI entry
# ──────────────────────────────────────────────────────────────────────────────

def main():
    """Standalone entry: python -m pyirena.gui.modeling_panel [hdf5_file]"""
    from pyirena.logging_setup import install_excepthook, setup_logging
    setup_logging("gui")
    install_excepthook()
    app = QApplication.instance() or QApplication(sys.argv)
    apply_theme(app)
    panel = ModelingPanel()
    panel.show()

    if len(sys.argv) > 1:
        path = Path(sys.argv[1])
        if path.exists():
            panel.load_file(path)
        else:
            log.warning('File not found: %s', path)

    sys.exit(app.exec())


if __name__ == '__main__':
    main()
