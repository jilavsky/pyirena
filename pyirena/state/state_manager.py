"""
State manager for pyIrena application.

Handles saving and loading application state in a hierarchical JSON format.
The state file is human-readable and can be edited manually if needed.
"""

import json
import logging
import os
import tempfile
import threading
from copy import deepcopy
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Optional

log = logging.getLogger(__name__)

#: Serialises the read-merge-write in :meth:`StateManager.save` between the
#: managers of one process (each panel owns one).
_SAVE_LOCK = threading.Lock()

#: Marks a key this manager removed, in the change list :meth:`save` builds.
_DELETED = object()


#: Environment variable overriding where pyIrena keeps its settings.
#:
#: Everything user-specific lives in one directory — ``state.json``,
#: ``window_geometry.json``, the log folder — so one variable moves all of
#: it. The test suite sets it to a temporary directory: without that, simply
#: constructing a GUI panel in a test writes the developer's own saved
#: settings, and a panel that is never shown reports layout hints rather
#: than real pane widths, so running the tests left every control panel
#: remembering a nonsense width. It is also the switch a site needs to put
#: settings somewhere other than the home directory.
STATE_DIR_ENV_VAR = 'PYIRENA_STATE_DIR'


def get_state_dir() -> Path:
    """The directory holding every per-user pyIrena file.

    ``$PYIRENA_STATE_DIR`` when set, otherwise ``~/.pyirena``. Created if it
    does not exist.
    """
    import os

    override = os.environ.get(STATE_DIR_ENV_VAR)
    state_dir = Path(override).expanduser() if override else Path.home() / '.pyirena'
    state_dir.mkdir(parents=True, exist_ok=True)
    return state_dir


def get_default_state_file() -> Path:
    """
    Get the default state file path.

    Returns the path to ``<state dir>/state.json`` — see :func:`get_state_dir`.
    """
    return get_state_dir() / 'state.json'


def _default_unified_level() -> Dict[str, Any]:
    """One Unified Fit level's shipped defaults, in the core dialect.

    A function rather than five copies of the same literal: the list used to
    be 115 lines of hand-maintained JSON in which levels 2-5 had already
    drifted from level 1 (they were missing ``link_rgco``).
    """
    return {
        "G": 100.0, "Rg": 100.0, "B": 0.01, "P": 4.0, "ETA": 0.0, "PACK": 0.0,
        "RgCO": 0.0,
        "fit_G": False, "fit_Rg": False, "fit_B": False, "fit_P": False,
        "fit_ETA": False, "fit_PACK": False,
        "correlations": False, "link_B": False, "link_RGCO": False,
    }


class StateManager:
    """
    Manages application state for pyIrena.

    The state is stored in a hierarchical JSON structure:
    {
        "version": "1.0",
        "unified_fit": { ... },
        "other_tool": { ... }
    }

    Each tool can have its own section in the state file.
    """

    # Default state for the entire application
    DEFAULT_STATE = {
        "version": "1.0",
        "exports": {
            # Folder of the last graph/table export, so every save dialog opens
            # where the previous one left off (see gui/plot_export.py).
            "last_folder": "",
        },
        "data_selector": {
            "last_folder": "",
            # Fallback σ = I × error_fraction: for single points with σ <= 0, for
            # curves too short to estimate σ from, and for correlated noise when
            # chosen. Data without uncertainties get them estimated (1.5.0).
            "error_fraction": 0.05,
            # Estimated σ that looks correlated between neighbouring points
            # (rebinned/desmeared/smoothed data; σ probably too small):
            # "ask" (GUI asks; batch/api/scripts use the estimate), "estimate",
            # or "fraction" (I × error_fraction). New in 1.5.0.
            "correlated_noise": "ask",
            "q_unit": "1/A",   # assumed Q unit in .dat/.txt/.csv files; converted to 1/A on import
            "check_for_updates": True,   # weekly GitHub release check, see pyirena.version_check
            "last_update_check": "",     # ISO timestamp of last check attempt (success or failure)
            "latest_known_version": "",  # last version tag GitHub reported as latest stable
            # "Create Model Data…" dialog (pyirena.gui.data_selector.model_data_dialog):
            # Q grid in 1/Å, geometry pinhole|slit|both, slit length (dQl) in 1/Å.
            "model_data": {
                "q_min": 1e-4, "q_max": 1.0, "n_points": 300, "spacing": "log",
                "slit_length": 0.03, "geometry": "pinhole",   # 0.03: common USAXS
                "name": "model_data", "n_files": 1,
            },
        },
        "hdf5_viewer": {
            "last_folder": "",
            "sort_index": 6,      # Order number ↑ (same default as data_selector)
            "filter_text": "",
        },
        "contrast": {
            "comp1": {
                "name": "Water",
                "formula_str": "H2O",
                "composition_mode": "atomic_ratio",
                "density": 1.0,
                "isotope_overrides": {},
            },
            "comp2": {
                "name": "vacuum",
                "formula_str": "",
                "composition_mode": "atomic_ratio",
                "density": 0.0,
                "isotope_overrides": {},
            },
            "energy_keV": 12.0,
            "thickness_mm": 1.0,
            "vol_frac_comp1": 0.01,
            "e_start_keV": 5.0,
            "e_end_keV": 25.0,
            "n_points": 500,
            # Radiation dose (new in 1.5.0). _merge_state fills it into older
            # state files, so no schema bump. Keep in step with
            # gui/contrast_panel._DOSE_DEFAULTS (tests/test_contrast_dose_gui.py).
            "dose": {
                "flux_ph_s": 1e12,
                "flux_is_per_mm2": False,
                "beam_width_mm": 1.0,
                "beam_height_mm": 1.0,
                "exposure_s": 1.0,
                "dose_limit_Gy": 1000.0,
                "use_measured_transmission": False,
                "measured_transmission": 0.5,
                "fluorescence_escape": True,
            },
        },
        "simple_fits": {
            # schema_version 1: initial release
            "schema_version": 1,
            "model": "Guinier",
            "q_min": None,
            "q_max": None,
            "use_complex_bg": False,
            "no_limits": False,
            "params": {},        # {param_name: current_value, …}
            "param_limits": {},  # {param_name: [lo, hi], …}  (None entries = ±∞)
            "param_fixed": {},   # {param_name: True} for fixed (Fit? unchecked) params
            "n_mc_runs": 10,
        },
        "sizes": {
            # schema_version is bumped whenever a default value changes so that
            # old saved states can be migrated automatically on load.
            "schema_version": 6,
            "r_min": 10.0,
            "r_max": 1000.0,
            "n_bins": 200,           # was 50 in schema_version 1
            "log_spacing": True,     # was False in schema_version 1
            "shape": "sphere",
            "contrast": 1.0,
            "aspect_ratio": 1.0,           # used when shape == 'spheroid'
            "background": 0.0,
            "error_scale": 1.0,            # new in schema_version 2
            "fractional_error": False,     # new in schema_version 5; derived
                                           # from uncertainty_mode since 6
            "fractional_error_value": 0.03,  # |I| × this when mode is 'fraction'
            "uncertainty_mode": "data",    # 'data' | 'estimate' | 'fraction' (6)
            "method": "regularization",    # 'maxent' | 'regularization' | 'tnnls' | 'montecarlo'
            "maxent_sky_background": 1e-6,
            "maxent_stability": 0.01,
            "maxent_max_iter": 1000,
            "regularization_evalue": 1.0,
            "regularization_min_ratio": 1e-4,
            "tnnls_approach_param": 0.95,
            "tnnls_max_iter": 1000,
            # Monte Carlo parameters (new in schema_version 3; renamed mcsas_* → montecarlo_* in v4)
            "montecarlo_n_repetitions": 10,
            "montecarlo_convergence": 1.0,
            "montecarlo_max_iter": 100000,
            # Power-law background: B·q^(-P) + flat background
            "power_law_B": 0.0,
            "power_law_P": 4.0,
            "power_law_q_min": None,   # Q range for fitting B and/or P
            "power_law_q_max": None,
            "background_q_min": None,  # Q range for fitting flat background
            "background_q_max": None,
        },
        "unified_fit": {
            "schema_version": 3,
            "num_levels": 1,
            # The core dialect (UnifiedLevel.to_dict()) as of schema 3 — each
            # parameter a bare number beside its own fit_<name> flag, rather
            # than the panel's older {"value", "fit", "low_limit",
            # "high_limit"} block. The panel reads both; it writes only this.
            # See planning/config-dialects/ §4 rule 3.
            #
            # Bounds are deliberately absent rather than set to the model's
            # wide defaults: the level widget ships narrower, GUI-friendly
            # starting limits (G low "20", B low "0.002", P low "2"), and a
            # stated bound here would overwrite them on every launch.
            "levels": [_default_unified_level() for _ in range(5)],
            "background": 1e-6,
            "fit_background": False,
            "cursor_left": None,  # Will be set when data is loaded
            "cursor_right": None,  # Will be set when data is loaded
            "update_auto": False,
            "display_local": False,
            "no_limits": False,
            "skip_fit_check": False,
            "store_local": False,
            # Slit smearing (schema_version 2, added 2026-07-20).  Additive keys
            # with safe "off" defaults, so old state files load as pinhole via
            # _merge_state without an explicit migration.  use_slit_smearing is
            # auto-enabled when slit-smeared data (dQl) are loaded; slit_length
            # (1/Å) is file-derived but user-editable in the GUI.
            "use_slit_smearing": False,
            "slit_length": 0.0,
        },
        "waxs_peakfit": {
            "schema_version": 1,
            "q_min": None,
            "q_max": None,
            "no_limits": False,
            "bg_shape": "SNIP",
            "bg_params": {
                "half_width": {"value": 0.10}
            },
            "peaks": [],   # list of default_peak_params() dicts
            "weight_mode": "equal",  # "standard" | "equal" | "relative"
            "peak_find": {
                "prominence": 0.05,
                "min_fwhm": 0.001,
                "max_fwhm": 0.5,
                "min_distance": 0.005,
                "sg_window_frac": 0.15,
            },
            "presearch": {
                "cross_corr":    False,   # global Q-shift via FFT cross-correlation
                "per_peak_scan": False,   # independent Q0 grid scan per peak
                "search_window": 0.050,   # Å⁻¹, half-width for both methods
                "n_steps":       50,      # grid steps for per-peak scan
            },
        },
        # Carbon model.  The whole physics model lives under "model" as the
        # core object's own to_dict(), so a new model field needs no change
        # here; only genuinely panel-level settings are listed alongside it.
        "carbon_fit": {
            "schema_version": 1,
            "model": {},              # CarbonFitModel.to_dict(); {} = defaults
            "q_min": None,
            "q_max": None,
            "auto_update": True,      # redraw the model as controls change
            "show_components": True,  # overlay Porod / micropore / WAXS curves
            "waxs_zoom_visible": False,
            "active_tab": 0,
            "last_folder": "",
        },
        "diffraction_lines": {
            # schema_version 2: per-CIF d_scale (lattice/d-spacing strain ratio); old states default to 1.0
            "schema_version": 2,
            "wavelength_a": 1.5406,        # default Cu Kα; auto-replaced when file has /entry/instrument/wavelength
            "wavelength_auto": True,       # True = use file value when available
            "delta_L_mm": 0.0,             # sample-to-detector distance correction (mm); shifts overlay sticks
            "L_cal_mm": 100.0,             # calibration distance (mm); auto-replaced from NXcanSAS metadata when available
            "L_cal_auto": True,            # True = take L_cal from file when available
            "last_folder": None,           # remembered CIF folder for file picker
            "cif_files": [],               # list of dicts: {path, name, color, visible, scale, show_hkl, d_scale}
        },
        "data_merge": {
            # schema_version 1: initial release
            # schema_version 2: per-dataset sort_index (file browsers gained the
            #                   shared sort dropdown; 6 = Order number up, the
            #                   order this panel always used)
            "schema_version": 2,
            "folder1": None,
            "folder2": None,
            "file_type1": "HDF5 Nexus",
            "file_type2": "HDF5 Nexus",
            "filter1": "",
            "filter2": "",
            "sort_index1": 6,
            "sort_index2": 6,
            "output_folder": None,
            "q_overlap_min": None,
            "q_overlap_max": None,
            "scale_dataset": 2,            # 1 or 2 — which dataset to scale
            "fit_scale": True,
            "qshift_dataset": 0,           # 0=none, 1=DS1, 2=DS2
            "fit_qshift": False,
            "split_at_left_cursor": False,
            "plot_mode": "saxs",           # "saxs" (log-log) or "waxs" (lin-lin)
            "match_files": False,
        },
        "data_manipulation": {
            "schema_version": 2,
            "folder": None,
            "file_type": "HDF5 Nexus",
            "filter": "",
            "sort_index": 6,               # Order number up
            "output_folder": None,
            "active_tab": 0,               # 0=Scale, 1=Trim, 2=Rebin, 3=Avg, 4=Sub, 5=Div
            # Scale tab
            "scale_I": 1.0,
            "scale_background": 0.0,
            "scale_uncertainty": None,      # None → same as scale_I
            # Rebin tab
            "rebin_mode": "log",            # 'log' | 'linear' | 'reference'
            "rebin_n_points": 200,
            "rebin_q_min": None,
            "rebin_q_max": None,
            # Subtract tab
            "subtract_buffer_scale": 1.0,
            "subtract_auto_scale": False,
            # Divide tab
            "divide_denominator_scale": 1.0,
            "divide_denominator_background": 0.0,
            # Average tab — similarity analysis
            "similarity_method": "cormap",
            "similarity_reference": "first",   # 'first' | 'majority'
            "similarity_p_min": 0.01,
            "similarity_normalize_scale": True,
        },
        "modeling": {
            "schema_version": 5,
            "q_min": None,
            "q_max": None,
            "background": 0.0,
            "fit_background": True,
            "no_limits": False,
            "fit_method": "local",
            "de_workers": 1,
            "n_mc_runs": 10,
            # Worker processes for Monte-Carlo uncertainty passes (new in
            # schema_version 5). 0 = auto (cpu_count - 2), 1 = serial, N = explicit.
            "mc_workers": 0,
            "populations": [
                # Population 0 — enabled by default
                {
                    "pop_type": "size_dist",
                    "enabled": True,
                    "label": "",
                    "dist_type": "lognormal",
                    "dist_params": {"min_size": 10.0, "mean_size": 100.0, "sdeviation": 0.3},
                    "dist_params_fit": {"min_size": False, "mean_size": True, "sdeviation": True},
                    "dist_params_limits": {
                        "min_size": [0.0, 1e6],
                        "mean_size": [1.0, 1e6],
                        "sdeviation": [0.01, 5.0]
                    },
                    "form_factor": "sphere",
                    "ff_params": {"aspect_ratio": 1.0},
                    "ff_params_fit": {"aspect_ratio": False},
                    "ff_params_limits": {"aspect_ratio": [0.01, 100.0]},
                    "structure_factor": "none",
                    "sf_params": {
                        "eta": 100.0, "pack": 0.1,
                        "radius": 50.0, "volume_fraction": 0.1
                    },
                    "sf_params_fit": {
                        "eta": False, "pack": False,
                        "radius": False, "volume_fraction": False
                    },
                    "sf_params_limits": {
                        "eta": [1.0, 1e6], "pack": [0.0, 16.0],
                        "radius": [1.0, 1e6], "volume_fraction": [0.0, 0.74]
                    },
                    "contrast": 1.0,
                    "fit_contrast": False,
                    "contrast_limits": [0.0, 1e10],
                    "scale": 0.001,
                    "fit_scale": True,
                    "scale_limits": [1e-8, 1.0],
                    "use_number_dist": False,
                    "n_bins": 200,
                    "tail_precision": 0.01,
                    "uf": {
                        "G": 1.0,    "fit_G": True,    "G_limits": [1e-10, 1e10],
                        "Rg": 10.0,  "fit_Rg": True,   "Rg_limits": [0.1, 1e6],
                        "B": 1e-4,   "fit_B": True,    "B_limits": [1e-20, 1e10],
                        "P": 4.0,    "fit_P": False,   "P_limits": [0.0, 6.0],
                        "RgCO": 0.0, "fit_RgCO": False,"RgCO_limits": [0.0, 1e6],
                        "correlations": False,
                        "ETA": 10.0, "fit_ETA": False,  "ETA_limits": [0.1, 1e6],
                        "PACK": 0.0, "fit_PACK": False, "PACK_limits": [0.0, 16.0]
                    },
                    "peak": {
                        "peak_type": "gaussian",
                        "position": 0.1,  "fit_position": True,   "position_limits": [0.001, 10.0],
                        "amplitude": 1.0, "fit_amplitude": True,  "amplitude_limits": [0.0, 1e10],
                        "width": 0.01,    "fit_width": True,      "width_limits": [1e-6, 10.0],
                        "eta_voigt": 0.5, "fit_eta_voigt": False, "eta_voigt_limits": [0.0, 1.0]
                    },
                    "gp": {
                        "G": 1.0,    "fit_G": True,    "G_limits": [1e-10, 1e10],
                        "Rg1": 10.0, "fit_Rg1": True,  "Rg1_limits": [0.1, 1e6],
                        "s1": 0.0,   "fit_s1": False,  "s1_limits": [0.0, 3.0],
                        "P": 4.0,    "fit_P": False,   "P_limits": [0.0, 6.0],
                        "Rg2": 1e10, "fit_Rg2": False, "Rg2_limits": [0.1, 1e12],
                        "s2": 0.0,   "fit_s2": False,  "s2_limits": [0.0, 3.0],
                        "RgCO": 0.0, "fit_RgCO": False,"RgCO_limits": [0.0, 1e6],
                        "correlations": False,
                        "ETA": 10.0, "fit_ETA": False,  "ETA_limits": [0.1, 1e6],
                        "PACK": 0.0, "fit_PACK": False, "PACK_limits": [0.0, 16.0]
                    },
                    "mf": {
                        "Phi": 0.001,    "fit_Phi": True,     "Phi_limits": [1e-8, 1.0],
                        "Radius": 50.0,  "fit_Radius": True,  "Radius_limits": [0.1, 1e6],
                        "Beta": 1.0,     "fit_Beta": False,   "Beta_limits": [0.01, 100.0],
                        "Dv": 2.5,       "fit_Dv": True,      "Dv_limits": [1.0, 3.0],
                        "Ksi": 500.0,    "fit_Ksi": True,     "Ksi_limits": [1.0, 1e7],
                        "Eta": 0.5,      "fit_Eta": False,    "Eta_limits": [0.3, 0.8],
                        "Contrast": 1.0, "fit_Contrast": False,"Contrast_limits": [0.0, 1e10]
                    },
                    "sf2": {
                        "Surface": 1e4,  "fit_Surface": True, "Surface_limits": [1.0, 1e12],
                        "Ds": 2.5,       "fit_Ds": True,      "Ds_limits": [2.0, 3.0],
                        "Ksi": 500.0,    "fit_Ksi": True,     "Ksi_limits": [1.0, 1e7],
                        "Contrast": 1.0, "fit_Contrast": False,"Contrast_limits": [0.0, 1e10],
                        "use_porod_transition": False,
                        "Qc": 0.1,       "fit_Qc": False,     "Qc_limits": [0.001, 10.0],
                        "QcWidth": 0.1,  "fit_QcWidth": False,"QcWidth_limits": [0.01, 1.0]
                    }
                },
                # Populations 1-9 — disabled by default (same structure, enabled=False)
                *[
                    {
                        "pop_type": "size_dist",
                        "enabled": False,
                        "label": "",
                        "dist_type": "lognormal",
                        "dist_params": {"min_size": 10.0, "mean_size": 100.0, "sdeviation": 0.3},
                        "dist_params_fit": {"min_size": False, "mean_size": True, "sdeviation": True},
                        "dist_params_limits": {
                            "min_size": [0.0, 1e6],
                            "mean_size": [1.0, 1e6],
                            "sdeviation": [0.01, 5.0]
                        },
                        "form_factor": "sphere",
                        "ff_params": {"aspect_ratio": 1.0},
                        "ff_params_fit": {"aspect_ratio": False},
                        "ff_params_limits": {"aspect_ratio": [0.01, 100.0]},
                        "structure_factor": "none",
                        "sf_params": {
                            "eta": 100.0, "pack": 0.1,
                            "radius": 50.0, "volume_fraction": 0.1
                        },
                        "sf_params_fit": {
                            "eta": False, "pack": False,
                            "radius": False, "volume_fraction": False
                        },
                        "sf_params_limits": {
                            "eta": [1.0, 1e6], "pack": [0.0, 16.0],
                            "radius": [1.0, 1e6], "volume_fraction": [0.0, 0.74]
                        },
                        "contrast": 1.0,
                        "fit_contrast": False,
                        "contrast_limits": [0.0, 1e10],
                        "scale": 0.001,
                        "fit_scale": True,
                        "scale_limits": [1e-8, 1.0],
                        "use_number_dist": False,
                        "n_bins": 200,
                        "tail_precision": 0.01,
                        "uf": {
                            "G": 1.0,    "fit_G": True,    "G_limits": [1e-10, 1e10],
                            "Rg": 10.0,  "fit_Rg": True,   "Rg_limits": [0.1, 1e6],
                            "B": 1e-4,   "fit_B": True,    "B_limits": [1e-20, 1e10],
                            "P": 4.0,    "fit_P": False,   "P_limits": [0.0, 6.0],
                            "RgCO": 0.0, "fit_RgCO": False,"RgCO_limits": [0.0, 1e6],
                            "correlations": False,
                            "ETA": 10.0, "fit_ETA": False,  "ETA_limits": [0.1, 1e6],
                            "PACK": 0.0, "fit_PACK": False, "PACK_limits": [0.0, 16.0]
                        },
                        "peak": {
                            "peak_type": "gaussian",
                            "position": 0.1,  "fit_position": True,   "position_limits": [0.001, 10.0],
                            "amplitude": 1.0, "fit_amplitude": True,  "amplitude_limits": [0.0, 1e10],
                            "width": 0.01,    "fit_width": True,      "width_limits": [1e-6, 10.0],
                            "eta_voigt": 0.5, "fit_eta_voigt": False, "eta_voigt_limits": [0.0, 1.0]
                        },
                        "gp": {
                            "G": 1.0,    "fit_G": True,    "G_limits": [1e-10, 1e10],
                            "Rg1": 10.0, "fit_Rg1": True,  "Rg1_limits": [0.1, 1e6],
                            "s1": 0.0,   "fit_s1": False,  "s1_limits": [0.0, 3.0],
                            "P": 4.0,    "fit_P": False,   "P_limits": [0.0, 6.0],
                            "Rg2": 1e10, "fit_Rg2": False, "Rg2_limits": [0.1, 1e12],
                            "s2": 0.0,   "fit_s2": False,  "s2_limits": [0.0, 3.0],
                            "RgCO": 0.0, "fit_RgCO": False,"RgCO_limits": [0.0, 1e6],
                            "correlations": False,
                            "ETA": 10.0, "fit_ETA": False,  "ETA_limits": [0.1, 1e6],
                            "PACK": 0.0, "fit_PACK": False, "PACK_limits": [0.0, 16.0]
                        },
                        "mf": {
                            "Phi": 0.001,    "fit_Phi": True,     "Phi_limits": [1e-8, 1.0],
                            "Radius": 50.0,  "fit_Radius": True,  "Radius_limits": [0.1, 1e6],
                            "Dv": 2.5,       "fit_Dv": True,      "Dv_limits": [1.0, 3.0],
                            "Ksi": 500.0,    "fit_Ksi": True,     "Ksi_limits": [1.0, 1e7],
                            "Eta": 0.5,      "fit_Eta": False,    "Eta_limits": [0.3, 0.8],
                            "Contrast": 1.0, "fit_Contrast": False,"Contrast_limits": [0.0, 1e10]
                        },
                        "sf2": {
                            "Surface": 1e4,  "fit_Surface": True, "Surface_limits": [1.0, 1e12],
                            "Ds": 2.5,       "fit_Ds": True,      "Ds_limits": [2.0, 3.0],
                            "Ksi": 500.0,    "fit_Ksi": True,     "Ksi_limits": [1.0, 1e7],
                            "Contrast": 1.0, "fit_Contrast": False,"Contrast_limits": [0.0, 1e10],
                            "use_porod_transition": False,
                            "Qc": 0.1,       "fit_Qc": False,     "Qc_limits": [0.001, 10.0],
                            "QcWidth": 0.1,  "fit_QcWidth": False,"QcWidth_limits": [0.01, 1.0]
                        }
                    }
                    for _ in range(9)
                ],
            ],
        },
        "fractals": {
            "schema_version": 1,
            "last_growth_params": {
                "z": 250,
                "sticking_prob": 75.0,
                "num_test_paths": 2500,
                "rg_primary": 10.0,
                "allowed_near_dist": 3,
                "attraction": "Neutral",
                "seed": 0,
            },
            "q_range": {"q_min": 0.001, "q_max": 1.0, "n_points": 200},
            "optimizer": {
                "target_dmin": 2.0,
                "target_c": 1.2,
                "tolerance": 0.05,
                "max_iter": 10,
            },
            "grow_many_n": 5,
            "last_loaded_nexus_path": "",
        },
        "saxs_morph": {
            # schema_version 2: workflow rework — background pre-fits with their
            #                   own Q ranges + input_mode combo (no model fit).
            # schema_version 3: voxel_size_fit dropped. There is no fit loop to
            #                   size a grid for; see GitHub issue #29.
            "schema_version": 3,
            # Modelling Q range (driven by main I(Q) cursors)
            "q_min": None,
            "q_max": None,
            # Background pre-fit Q ranges (set via "Set from cursors" button)
            "power_law_q_min":  None,
            "power_law_q_max":  None,
            "background_q_min": None,
            "background_q_max": None,
            # Voxel grid
            "voxel_size_render": 256,
            "box_size_A":        1000.0,
            # Two-phase parameters
            "input_mode":      "phi",   # 'phi' | 'contrast' | 'both'
            "volume_fraction": 0.30,
            "contrast":        1.0,
            # Background values (populated by pre-fits)
            "power_law_B":  0.0,
            "power_law_P":  4.0,
            "background":   0.0,
            # Post-threshold Gaussian smoothing (in voxels) — knocks down
            # per-voxel numerical noise.  0 = no smoothing.
            "smooth_sigma": 1.0,
            # Misc
            "rng_seed": None,
        },
        "ai_advisor": {
            # schema_version 3: per-provider nested config (model + url per provider)
            "schema_version": 3,
            # Active provider: "anthropic" | "openai" | "local"
            "provider": "anthropic",
            # Per-provider settings (model + url); API keys live in OS keyring only
            "anthropic": {
                "model":    "claude-opus-4-7",
                "base_url": "",          # blank = SDK default api.anthropic.com
            },
            "openai": {
                "model":    "gpt-4o",
                "base_url": "https://api.openai.com/v1",
            },
            "local": {
                "model":    "gemma-3-27b-it",
                "endpoint": "http://localhost:1234/v1",
            },
            # User-editable instruction layers (API key is stored in OS keyring)
            "user_instructions": "",   # personal preferences for all fits
            "project_context":   "",   # sample/material-specific framing
        },
    }

    def __init__(self, state_file: Optional[Path] = None):
        """
        Initialize the state manager.

        Args:
            state_file: Path to state file. If None, uses default location.
        """
        self.state_file = state_file or get_default_state_file()
        self.state = deepcopy(self.DEFAULT_STATE)
        #: What this manager last read from, or wrote to, disk. ``save`` writes
        #: only what differs from it, so one tool cannot put its start-up copy
        #: of another tool's settings back over newer ones (review #39).
        self._baseline = deepcopy(self.state)
        #: Where a damaged state file was moved by ``load``, else None.
        self.damaged_file: Optional[Path] = None
        self.load()

    def load(self) -> bool:
        """
        Load state from file.

        A file that cannot be read is moved aside to
        ``state.json.damaged-<timestamp>`` (see :attr:`damaged_file`) before
        defaults are used, so the next save cannot overwrite the user's
        settings.

        Returns:
            True if state was loaded, False if using defaults
        """
        self._baseline = deepcopy(self.state)
        if not self.state_file.exists():
            log.info(f"State file not found: {self.state_file}; using default state")
            return False

        try:
            with open(self.state_file, 'r', encoding='utf-8') as f:
                loaded_state = json.load(f)
            if not isinstance(loaded_state, dict):
                raise ValueError("state file does not hold a JSON object")

            # Capture schema versions BEFORE merging so we can detect old files.
            # _merge_state gives loaded values priority over defaults, so after
            # merging the 'schema_version' key would reflect DEFAULT_STATE (not
            # the on-disk value) whenever the key is absent in the loaded file.
            loaded_sizes_version    = loaded_state.get('sizes',      {}).get('schema_version', 1)
            loaded_ai_advisor_version = loaded_state.get('ai_advisor', {}).get('schema_version', 1)
            loaded_modeling_version = loaded_state.get('modeling',   {}).get('schema_version', 1)

            # Merge loaded state with defaults (in case new fields were added)
            self.state = self._merge_state(self.DEFAULT_STATE, loaded_state)
            # Baseline before migrating, so the migrations count as changes
            # and reach disk on the next save, as they always have.
            self._baseline = deepcopy(self.state)
            # Apply any default-value migrations for changed schema versions
            self._migrate_state(loaded_sizes_version, loaded_ai_advisor_version,
                                loaded_modeling_version)
            log.info(f"Loaded state from: {self.state_file}")
            return True

        except Exception as e:
            self.damaged_file = self._move_damaged_file()
            where = (f"; the damaged file was kept as {self.damaged_file}"
                     if self.damaged_file else "")
            log.error(f"Error loading state file: {e}; using default state{where}",
                      exc_info=True)
            self.state = deepcopy(self.DEFAULT_STATE)
            self._baseline = deepcopy(self.state)
            return False

    def _move_damaged_file(self) -> Optional[Path]:
        """Rename an unreadable state file so defaults never overwrite it."""
        stamp = datetime.now().strftime('%Y%m%d-%H%M%S')
        target = self.state_file.with_name(f"{self.state_file.name}.damaged-{stamp}")
        n = 1
        while target.exists():
            target = self.state_file.with_name(
                f"{self.state_file.name}.damaged-{stamp}-{n}")
            n += 1
        try:
            os.replace(self.state_file, target)
            return target
        except OSError:
            log.warning("Could not move the damaged state file %s aside",
                        self.state_file, exc_info=True)
            return None

    def save(self) -> bool:
        """
        Save this manager's changes to the state file.

        Only the values changed since this manager last loaded or saved are
        written; everything else is taken from the file as it is now. Every
        panel owns a manager, and writing the whole dictionary used to put
        one tool's start-up copy of every other tool's settings back on disk
        (closing a fitting panel reverted the Q unit just chosen in the Data
        Selector, a factor of 10 in Q for the next text file).

        The file is written to a temporary file and renamed, so a failure
        leaves the previous file intact. numpy scalars and paths are
        converted as in setup records.

        Returns:
            True if successful, False otherwise
        """
        from pyirena.io.setup_config import _json_default

        try:
            with _SAVE_LOCK:
                self.state_file.parent.mkdir(parents=True, exist_ok=True)
                on_disk = self._read_disk_for_merge()
                if on_disk is None:
                    out = deepcopy(self.state)
                else:
                    out = on_disk
                    for path, value in self._changes(self._baseline, self.state):
                        _apply_change(out, path, value)
                # Serialise completely before touching the file.
                text = json.dumps(out, indent=2, default=_json_default)
                self._write_atomic(text)

                # Take in what other managers wrote, keeping our own objects
                # (panels hold references to their section dicts).
                _update_in_place(self.state, json.loads(text))
                self._baseline = deepcopy(self.state)

            log.debug(f"Saved state to: {self.state_file}")
            return True

        except Exception as e:
            log.error(f"Error saving state file: {e}", exc_info=True)
            return False

    def _read_disk_for_merge(self) -> Optional[Dict[str, Any]]:
        """The state file as it is now, or None when there is none to merge into."""
        if not self.state_file.exists():
            return None
        try:
            with open(self.state_file, 'r', encoding='utf-8') as f:
                data = json.load(f)
            if isinstance(data, dict):
                return data
            raise ValueError("state file does not hold a JSON object")
        except Exception:
            moved = self._move_damaged_file()
            log.error("State file %s became unreadable; kept as %s and rewritten "
                      "from this session's settings", self.state_file, moved)
            return None

    def _write_atomic(self, text: str) -> None:
        fd, tmp = tempfile.mkstemp(dir=str(self.state_file.parent),
                                   prefix=f".{self.state_file.name}.", suffix=".tmp")
        try:
            with os.fdopen(fd, 'w', encoding='utf-8') as f:
                f.write(text)
                f.flush()
                os.fsync(f.fileno())
            os.replace(tmp, self.state_file)
        except BaseException:
            try:
                os.unlink(tmp)
            except OSError:
                pass
            raise

    @staticmethod
    def _changes(base: Any, cur: Any, path: tuple = ()):
        """(path, new value) for every leaf that differs; ``_DELETED`` for removals."""
        if isinstance(base, dict) and isinstance(cur, dict):
            out = []
            for key, value in cur.items():
                if key in base:
                    out.extend(StateManager._changes(base[key], value, path + (key,)))
                else:
                    out.append((path + (key,), value))
            for key in base:
                if key not in cur:
                    out.append((path + (key,), _DELETED))
            return out
        if _canonical(base) != _canonical(cur):
            return [(path, cur)]
        return []

    def get(self, tool: str, key: Optional[str] = None, default: Any = None) -> Any:
        """
        Get state for a tool or specific key.

        Args:
            tool: Tool name (e.g., "unified_fit")
            key: Optional key within tool state
            default: Default value if not found

        Returns:
            State value or default
        """
        tool_state = self.state.get(tool, {})

        if key is None:
            return tool_state

        return tool_state.get(key, default)

    def set(self, tool: str, key: str, value: Any):
        """
        Set state for a tool.

        Args:
            tool: Tool name (e.g., "unified_fit")
            key: Key within tool state
            value: Value to set
        """
        if tool not in self.state:
            self.state[tool] = {}

        self.state[tool][key] = value

    def update(self, tool: str, state_dict: Dict[str, Any]):
        """
        Update multiple state values for a tool.

        Args:
            tool: Tool name (e.g., "unified_fit")
            state_dict: Dictionary of key-value pairs to update
        """
        if tool not in self.state:
            self.state[tool] = {}

        self.state[tool].update(state_dict)

    def reset(self, tool: Optional[str] = None):
        """
        Reset state to defaults.

        Args:
            tool: Tool to reset. If None, resets all tools.
        """
        if tool is None:
            self.state = deepcopy(self.DEFAULT_STATE)
        else:
            if tool in self.DEFAULT_STATE:
                self.state[tool] = deepcopy(self.DEFAULT_STATE[tool])

    def export_tool_state(self, tool: str, export_path: Path) -> bool:
        """
        Export tool state to a separate file.

        This is useful for sharing fit parameters or creating presets.

        Args:
            tool: Tool name (e.g., "unified_fit")
            export_path: Path to export file

        Returns:
            True if successful, False otherwise
        """
        try:
            from pyirena.io.setup_config import _json_default

            tool_state = self.state.get(tool, {})
            text = json.dumps(tool_state, indent=2, default=_json_default)
            with open(export_path, 'w', encoding='utf-8') as f:
                f.write(text)

            log.info(f"Exported {tool} state to: {export_path}")
            return True

        except Exception as e:
            log.error(f"Error exporting state: {e}", exc_info=True)
            return False

    def import_tool_state(self, tool: str, import_path: Path) -> bool:
        """
        Import tool state from a separate file.

        Args:
            tool: Tool name (e.g., "unified_fit")
            import_path: Path to import file

        Returns:
            True if successful, False otherwise
        """
        try:
            with open(import_path, 'r', encoding='utf-8') as f:
                tool_state = json.load(f)

            self.state[tool] = tool_state
            log.info(f"Imported {tool} state from: {import_path}")
            return True

        except Exception as e:
            log.error(f"Error importing state: {e}", exc_info=True)
            return False

    def _migrate_state(self, loaded_sizes_version: int = None,
                        loaded_ai_advisor_version: int = None,
                        loaded_modeling_version: int = None):
        """
        Upgrade saved state to current schema.

        When default values change (e.g. n_bins 50→200) we bump
        ``schema_version`` in DEFAULT_STATE and reset the affected fields
        here so that users automatically get the new defaults rather than
        having the old on-disk values silently persist.

        Args:
            loaded_sizes_version: The schema_version read from the on-disk file
                *before* merging with DEFAULT_STATE.  If None, falls back to
                reading schema_version from the (already-merged) state dict,
                which is only correct when called outside of load().
        """
        sizes = self.state.get('sizes', {})
        # Use the pre-merge version when available (passed from load()); otherwise
        # fall back to the merged state value (used when called standalone).
        stored_version = loaded_sizes_version if loaded_sizes_version is not None \
            else sizes.get('schema_version', 1)
        target_version = self.DEFAULT_STATE['sizes']['schema_version']

        if stored_version < 2 <= target_version:
            # schema_version 1 → 2: n_bins default 50→200, log_spacing False→True,
            # error_scale field added.
            sizes['n_bins']      = self.DEFAULT_STATE['sizes']['n_bins']
            sizes['log_spacing'] = self.DEFAULT_STATE['sizes']['log_spacing']
            sizes['error_scale'] = self.DEFAULT_STATE['sizes']['error_scale']
            sizes['schema_version'] = 2
            self.state['sizes'] = sizes

        if stored_version < 3 <= target_version:
            # schema_version 2 → 3: Monte Carlo parameters added.
            sizes['montecarlo_n_repetitions'] = self.DEFAULT_STATE['sizes']['montecarlo_n_repetitions']
            sizes['montecarlo_convergence']   = self.DEFAULT_STATE['sizes']['montecarlo_convergence']
            sizes['montecarlo_max_iter']      = self.DEFAULT_STATE['sizes']['montecarlo_max_iter']
            sizes['schema_version'] = 3
            self.state['sizes'] = sizes

        if stored_version < 4 <= target_version:
            # schema_version 3 → 4: mcsas_* keys renamed to montecarlo_*.
            # Preserve user-set values from old state if present.
            for old_k, new_k in (
                ('mcsas_n_repetitions', 'montecarlo_n_repetitions'),
                ('mcsas_convergence',   'montecarlo_convergence'),
                ('mcsas_max_iter',      'montecarlo_max_iter'),
            ):
                if old_k in sizes and new_k not in sizes:
                    sizes[new_k] = sizes.pop(old_k)
                elif old_k in sizes:
                    sizes.pop(old_k)
            if sizes.get('method') == 'mcsas':
                sizes['method'] = 'montecarlo'
            sizes['schema_version'] = 4
            self.state['sizes'] = sizes

        if stored_version < 5 <= target_version:
            # schema_version 4 → 5: fractional-error fields added.
            sizes['fractional_error'] = self.DEFAULT_STATE['sizes']['fractional_error']
            sizes['fractional_error_value'] = self.DEFAULT_STATE['sizes']['fractional_error_value']
            sizes['schema_version'] = 5
            self.state['sizes'] = sizes

        if stored_version < 6 <= target_version:
            # schema_version 5 → 6: the fractional-error switch becomes one
            # three-way uncertainty_mode ('data' | 'estimate' | 'fraction').
            sizes['uncertainty_mode'] = (
                'fraction' if sizes.get('fractional_error') else 'data')
            sizes['schema_version'] = 6
            self.state['sizes'] = sizes

        # ------------------------------------------------------------------
        # ai_advisor migrations
        # ------------------------------------------------------------------
        ai = self.state.get('ai_advisor', {})
        stored_ai_version = (
            loaded_ai_advisor_version if loaded_ai_advisor_version is not None
            else ai.get('schema_version', 1)
        )

        if stored_ai_version < 3:
            # schema_version 1/2 → 3: flat keys (model, anthropic_base_url,
            # local_endpoint, local_model) replaced by per-provider nested dicts.
            # Carry old flat values into the new structure so users don't lose
            # their configurations after the upgrade.
            anthropic_block = ai.setdefault('anthropic', {})
            if not anthropic_block.get('model') and ai.get('model'):
                anthropic_block['model'] = ai['model']
            if not anthropic_block.get('base_url') and ai.get('anthropic_base_url'):
                anthropic_block['base_url'] = ai['anthropic_base_url']

            local_block = ai.setdefault('local', {})
            if not local_block.get('model') and ai.get('local_model'):
                local_block['model'] = ai['local_model']
            if not local_block.get('endpoint') and ai.get('local_endpoint'):
                local_block['endpoint'] = ai['local_endpoint']

            ai['schema_version'] = 3
            self.state['ai_advisor'] = ai

        # ------------------------------------------------------------------
        # modeling migrations
        # ------------------------------------------------------------------
        modeling = self.state.get('modeling', {})
        stored_modeling_version = (
            loaded_modeling_version if loaded_modeling_version is not None
            else modeling.get('schema_version', 1)
        )
        target_modeling_version = self.DEFAULT_STATE['modeling']['schema_version']

        if stored_modeling_version < 3 <= target_modeling_version:
            # schema_version 2 → 3: fit_method added (Standard local vs Global
            # DE→local). Old states default to the existing local behaviour.
            modeling.setdefault('fit_method',
                                self.DEFAULT_STATE['modeling']['fit_method'])
            modeling['schema_version'] = 3
            self.state['modeling'] = modeling

        if stored_modeling_version < 4 <= target_modeling_version:
            # schema_version 3 → 4: de_workers added (parallel Global search).
            # Old states default to serial (1).
            modeling.setdefault('de_workers',
                                self.DEFAULT_STATE['modeling']['de_workers'])
            modeling['schema_version'] = 4
            self.state['modeling'] = modeling

        if stored_modeling_version < 5 <= target_modeling_version:
            # schema_version 4 → 5: mc_workers added (parallel Monte-Carlo
            # uncertainty passes). Old states pick up the auto default (0).
            modeling.setdefault('mc_workers',
                                self.DEFAULT_STATE['modeling']['mc_workers'])
            modeling['schema_version'] = 5
            self.state['modeling'] = modeling

        # --- saxs_morph -----------------------------------------------------
        # schema_version 2 → 3: voxel_size_fit removed. SAXS Morph has no fit
        # loop, so there is no fit-resolution grid to size; the knob was read
        # by the batch path and could not be set from the GUI at all.
        # _merge_state() copies every key it finds on disk straight through, so
        # an old state file would carry the orphan forever unless it is dropped
        # here. No version gate: popping a key that is already gone is a no-op,
        # which is what makes this safe to run on every load.
        saxs_morph = self.state.get('saxs_morph')
        if isinstance(saxs_morph, dict):
            saxs_morph.pop('voxel_size_fit', None)
            saxs_morph['schema_version'] = \
                self.DEFAULT_STATE['saxs_morph']['schema_version']
            self.state['saxs_morph'] = saxs_morph

    def _merge_state(self, default: Dict, loaded: Dict) -> Dict:
        """
        Merge loaded state with default state.

        This ensures that new fields in DEFAULT_STATE are present even
        if they weren't in the loaded state file.

        Args:
            default: Default state dictionary
            loaded: Loaded state dictionary

        Returns:
            Merged state dictionary
        """
        merged = deepcopy(default)

        for key, value in loaded.items():
            if key in merged and isinstance(merged[key], dict) and isinstance(value, dict):
                merged[key] = self._merge_state(merged[key], value)
            else:
                merged[key] = value

        return merged


def _canonical(value: Any) -> str:
    """A comparable form of a state value (numpy scalars compare as numbers)."""
    from pyirena.io.setup_config import _json_default
    try:
        return json.dumps(value, sort_keys=True, default=_json_default)
    except (TypeError, ValueError):
        return repr(value)


def _apply_change(target: Dict[str, Any], path: tuple, value: Any) -> None:
    """Write one change from :meth:`StateManager._changes` into *target*."""
    if not path:
        return
    node = target
    for key in path[:-1]:
        child = node.get(key)
        if not isinstance(child, dict):
            if value is _DELETED:
                return
            child = {}
            node[key] = child
        node = child
    if value is _DELETED:
        node.pop(path[-1], None)
    else:
        node[path[-1]] = deepcopy(value)


def _update_in_place(target: Dict[str, Any], source: Dict[str, Any]) -> None:
    """Copy *source* into *target*, reusing *target*'s nested dict objects."""
    for key, value in source.items():
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            _update_in_place(target[key], value)
        else:
            target[key] = value


def text_import_settings(state_manager: Optional["StateManager"] = None) -> Dict[str, Any]:
    """The Data Selector's text-import choices, as ``ensure_nxcansas_sibling`` kwargs.

    ``{"error_fraction": …, "q_unit": …, "correlated_noise": …}`` from
    *Configure → Text File Options*: the fraction of I used as the fallback
    uncertainty ("Generated uncertainty fraction"; data without uncertainties
    get them estimated from the data since 1.5.0), the Q unit assumed in text
    files, and what to do when the estimate looks correlated ("ask" counts as
    "estimate" wherever nobody can be asked).
    GUI, batch, api and plotting all convert text files through this, so a
    file gets the same uncertainties whichever path opens it (batch used to
    honour the Q unit but always generate 5 %).

    Args:
        state_manager: An existing StateManager; a fresh one (reading the
            saved state file) when None.
    """
    sm = state_manager if state_manager is not None else StateManager()
    try:
        frac = float(sm.get('data_selector', 'error_fraction', 0.05))
    except (TypeError, ValueError):
        frac = 0.05
    if not frac > 0:
        frac = 0.05
    corr = sm.get('data_selector', 'correlated_noise', 'ask')
    if corr not in ('ask', 'estimate', 'fraction'):
        corr = 'ask'
    return {
        "error_fraction": frac,
        "q_unit": sm.get('data_selector', 'q_unit', '1/A') or '1/A',
        "correlated_noise": corr,
    }


def generated_noise_sigma(intensity, error=None,
                          state_manager: Optional["StateManager"] = None, q=None):
    """σ for Monte-Carlo when the data have no uncertainties, else None.

    Estimated from the data when *q* is given (1.5.0, the same σ the fit
    uses); otherwise I × the Data Selector's "Generated uncertainty
    fraction" (issue #38). Returns None when *error* is given, so measured
    uncertainties always win. Data loaded through pyIrena's readers and
    ``core.fit_data.prepare_fit_arrays`` already carry an estimate, so this
    is a fallback for arrays that bypassed both.
    """
    if error is not None:
        return None
    import numpy as np
    frac = text_import_settings(state_manager)["error_fraction"]
    if q is not None:
        from pyirena.core.uncertainty_estimate import estimate_uncertainty
        return estimate_uncertainty(q, intensity, fallback_fraction=frac).sigma
    return np.abs(np.asarray(intensity, dtype=float)) * frac
