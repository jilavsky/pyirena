"""pyirena.api.control — bidirectional fitting control surface.

Version
-------
``__version__`` mirrors ``pyirena.__version__`` and is intended to be stamped
into audit JSON produced by pyirena-ai so that replays can verify the control
API version that was used.

    >>> import pyirena.api.control as ctrl
    >>> ctrl.__version__
    '0.8.2'


Extends the read-only pyirena.api facade with tools that allow an LLM agent
(or any automation script) to configure models, run fits, and evaluate results.

Quick start
-----------
>>> import pyirena.api.control as ctrl
>>> r = ctrl.open_dataset("/data/scan_007.h5")
>>> sid = r["session_id"]
>>> ctrl.select_model(sid, model_name="unified_fit", nlevels=1)
>>> ctrl.fix_all_unified_except(sid, ["Rg_1", "G_1", "background"])
>>> ctrl.run_fit(sid)
>>> print(ctrl.get_chi_squared(sid))
>>> ctrl.get_fit_image(sid)   # {"image_base64": "...", "image_path": "...", ...}
>>> ctrl.save_fit(sid)

All functions return plain dicts.  Errors are {"error": ..., "code": ...,
"suggestion": ...} dicts rather than exceptions.

JSON schemas for LLM tool-use
------------------------------
>>> from pyirena.api.control.schemas import TOOL_SCHEMAS
>>> # pass to client.messages.create(tools=TOOL_SCHEMAS, ...)
"""
from __future__ import annotations

from pyirena import __version__  # re-exported for audit-trail stamping

from pyirena.api.control.unified_fit import (
    # A — session lifecycle
    open_dataset,
    open_dataset_from_data,
    list_open_sessions,
    close_session,
    get_session_summary,
    # B — Unified Fit model
    select_unified_model,
    get_unified_parameters,
    get_unified_model_description,
    # C — Unified parameter control
    set_unified_parameter,
    set_unified_parameter_bounds,
    fix_unified_parameter,
    free_unified_parameter,
    fix_all_unified_except,
    reset_unified_parameters,
    # C' — level management
    add_unified_level,
    remove_unified_level,
    # C''' — per-level boolean options (correlations, mass_fractal, …)
    get_level_options,
    set_level_option,
    check_level_feasibility,
    # C'' — Q range
    get_data_q_range,
    get_fit_q_range,
    set_fit_q_range,
    reset_fit_q_range,
    # C'''' — local one-term estimators (Guinier / power law on a sub-range)
    fit_local_guinier,
    fit_local_power_law,
    detect_features,
    # D–F — Unified fit, image, persistence, report
    run_unified_fit,
    get_unified_fit_image,
    get_unified_residuals_image,
    get_parameter_uncertainties,
    save_unified_fit,
    export_unified_fit_report,
)

from pyirena.api.control.common import (
    # Shared by every model: dispatch on the session's model (1.5.0)
    list_available_models,
    select_model,
    run_fit,
    save_fit,
    get_fit_image,
    get_chi_squared,
    get_residuals,
    get_fit_quality,
    export_fit_report,
)

#: Names Unified Fit's tools had before 1.5.0, when they read as shared but
#: worked on Unified Fit only. They still work (here and in the dispatcher,
#: api/dispatch.py) but are not listed; use the new names.
LEGACY_ALIASES: dict[str, str] = {
    "get_model_parameters": "get_unified_parameters",
    "get_model_description": "get_unified_model_description",
    "set_parameter_value": "set_unified_parameter",
    "set_parameter_bounds": "set_unified_parameter_bounds",
    "fix_parameter": "fix_unified_parameter",
    "free_parameter": "free_unified_parameter",
    "fix_all_except": "fix_all_unified_except",
    "reset_parameters_to_defaults": "reset_unified_parameters",
    "get_residuals_image": "get_unified_residuals_image",
}
get_model_parameters = get_unified_parameters
get_model_description = get_unified_model_description
set_parameter_value = set_unified_parameter
set_parameter_bounds = set_unified_parameter_bounds
fix_parameter = fix_unified_parameter
free_parameter = free_unified_parameter
fix_all_except = fix_all_unified_except
reset_parameters_to_defaults = reset_unified_parameters
get_residuals_image = get_unified_residuals_image

from pyirena.api.control.analyze import (
    # One-shot: fit a curve with a saved config, no session to manage
    analyze,
)

from pyirena.api.control.export import (
    # Results — one JSON report for any of the six fitting tools
    export_results,
)

from pyirena.api.control.sizes import (
    # Sizes — model lifecycle
    select_sizes_model,
    get_sizes_config,
    # Sizes — grid & shape
    set_size_grid,
    set_shape,
    # Sizes — method & errors
    set_method,
    set_error_handling,
    # Sizes — complex background
    set_background,
    fit_power_law_background,
    fit_flat_background,
    get_background_preview_image,
    # Sizes — fit & results
    run_sizes_fit,
    get_sizes_distribution,
    get_sizes_results,
    get_sizes_fit_image,
    # Sizes — guidance & persistence
    suggest_sizes_setup,
    save_sizes_fit,
)

from pyirena.api.control.simple_fits import (
    # Simple Fits — model lifecycle
    list_simple_models,
    select_simple_model,
    get_simple_config,
    # Simple Fits — parameters
    get_simple_parameters,
    set_simple_parameter,
    set_simple_parameter_bounds,
    fix_simple_parameter,
    free_simple_parameter,
    reset_simple_parameters,
    set_simple_background,
    # Simple Fits — fit & results
    run_simple_fit,
    get_simple_results,
    get_simple_fit_image,
    get_simple_linearization_image,
    # Simple Fits — persistence
    save_simple_fit,
)

from pyirena.api.control.modeling import (
    # Modeling — model lifecycle
    select_modeling_model,
    get_modeling_config,
    list_population_types,
    # Modeling — populations
    add_population,
    remove_population,
    list_populations,
    set_population_enabled,
    # Modeling — population parameters
    get_population_parameters,
    set_population_parameter,
    set_population_parameter_fit,
    set_population_parameter_bounds,
    set_population_option,
    # Modeling — global settings
    set_modeling_background,
    set_modeling_q_range,
    # Modeling — fit, results, persistence
    run_modeling_fit,
    get_modeling_results,
    get_modeling_fit_image,
    save_modeling_fit,
)

from pyirena.api.control.waxs_peakfit import (
    # WAXS — model lifecycle & background
    list_waxs_options,
    select_waxs_model,
    get_waxs_config,
    set_waxs_background,
    set_waxs_background_parameter,
    # WAXS — peaks
    find_waxs_peaks,
    add_waxs_peak,
    remove_waxs_peak,
    list_waxs_peaks,
    get_waxs_peak_parameters,
    set_waxs_peak_shape,
    set_waxs_peak_parameter,
    set_waxs_peak_parameter_fit,
    set_waxs_peak_parameter_bounds,
    # WAXS — fit, results, persistence
    run_waxs_fit,
    get_waxs_results,
    get_waxs_fit_image,
    save_waxs_fit,
)
from pyirena.api.control.carbon_fit import (
    # Carbon model — shape of the model
    list_carbon_options,
    select_carbon_model,
    get_carbon_config,
    configure_carbon_model,
    # Carbon model — parameters, addressed by dotted key
    list_carbon_parameters,
    set_carbon_parameter,
    set_carbon_parameter_fit,
    set_carbon_parameter_bounds,
    # Carbon model — diffraction peaks and the material chain
    list_carbon_peaks,
    add_carbon_peak,
    remove_carbon_peak,
    set_carbon_material,
    # Carbon model — fit, results, persistence
    run_carbon_fit,
    get_carbon_results,
    get_carbon_fit_image,
    save_carbon_fit,
)

__all__ = [
    "__version__",
    # A
    "open_dataset", "open_dataset_from_data",
    "list_open_sessions", "close_session", "get_session_summary",
    # Shared (every model)
    "list_available_models", "select_model", "run_fit", "save_fit",
    "get_fit_image", "get_chi_squared", "get_residuals", "get_fit_quality",
    "export_fit_report", "get_parameter_uncertainties",
    # Unified Fit
    "select_unified_model", "get_unified_parameters", "get_unified_model_description",
    "set_unified_parameter", "set_unified_parameter_bounds",
    "fix_unified_parameter", "free_unified_parameter", "fix_all_unified_except",
    "reset_unified_parameters",
    "add_unified_level", "remove_unified_level",
    "get_level_options", "set_level_option", "check_level_feasibility",
    "run_unified_fit", "get_unified_fit_image", "get_unified_residuals_image",
    "save_unified_fit", "export_unified_fit_report",
    # Q range and local estimators (every model)
    "get_data_q_range", "get_fit_q_range", "set_fit_q_range", "reset_fit_q_range",
    "fit_local_guinier", "fit_local_power_law", "detect_features",
    # Results (all tools)
    "export_results",
    "analyze",
    # Sizes
    "select_sizes_model", "get_sizes_config",
    "set_size_grid", "set_shape",
    "set_method", "set_error_handling",
    "set_background", "fit_power_law_background", "fit_flat_background",
    "get_background_preview_image",
    "run_sizes_fit", "get_sizes_distribution", "get_sizes_results",
    "get_sizes_fit_image",
    "suggest_sizes_setup", "save_sizes_fit",
    # Simple Fits
    "list_simple_models", "select_simple_model", "get_simple_config",
    "get_simple_parameters", "set_simple_parameter",
    "set_simple_parameter_bounds",
    "fix_simple_parameter", "free_simple_parameter", "reset_simple_parameters",
    "set_simple_background",
    "run_simple_fit", "get_simple_results",
    "get_simple_fit_image", "get_simple_linearization_image",
    "save_simple_fit",
    # Modeling
    "select_modeling_model", "get_modeling_config", "list_population_types",
    "add_population", "remove_population", "list_populations",
    "set_population_enabled",
    "get_population_parameters", "set_population_parameter",
    "set_population_parameter_fit", "set_population_parameter_bounds",
    "set_population_option",
    "set_modeling_background", "set_modeling_q_range",
    "run_modeling_fit", "get_modeling_results", "get_modeling_fit_image",
    "save_modeling_fit",
    # WAXS Peak Fit
    "list_waxs_options", "select_waxs_model", "get_waxs_config",
    "set_waxs_background", "set_waxs_background_parameter",
    "find_waxs_peaks", "add_waxs_peak", "remove_waxs_peak", "list_waxs_peaks",
    "get_waxs_peak_parameters", "set_waxs_peak_shape",
    "set_waxs_peak_parameter", "set_waxs_peak_parameter_fit",
    "set_waxs_peak_parameter_bounds",
    "run_waxs_fit", "get_waxs_results", "get_waxs_fit_image", "save_waxs_fit",
    # Carbon model
    "list_carbon_options", "select_carbon_model", "get_carbon_config",
    "configure_carbon_model",
    "list_carbon_parameters", "set_carbon_parameter",
    "set_carbon_parameter_fit", "set_carbon_parameter_bounds",
    "list_carbon_peaks", "add_carbon_peak", "remove_carbon_peak",
    "set_carbon_material",
    "run_carbon_fit", "get_carbon_results", "get_carbon_fit_image",
    "save_carbon_fit",
]
