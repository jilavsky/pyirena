"""JSON schemas for pyirena.api.control tools in Anthropic tool-use format.

Each entry is a dict suitable for passing directly as a tool in the
Anthropic messages API (anthropic.types.Tool / the tools= list).

Usage
-----
from pyirena.api.control.schemas import TOOL_SCHEMAS
# pass to client.messages.create(tools=TOOL_SCHEMAS, ...)
"""
from __future__ import annotations

TOOL_SCHEMAS: list[dict] = [

    # -----------------------------------------------------------------------
    # Category A — Session lifecycle
    # -----------------------------------------------------------------------
    {
        "name": "open_dataset",
        "description": (
            "Load a NXcanSAS HDF5 file and create a fitting session. "
            "Returns a session_id you must pass to all other tools, plus a "
            "summary of the data (Q range, number of points)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "file_path": {
                    "type": "string",
                    "description": "Absolute or relative path to the NXcanSAS HDF5 file.",
                },
                "use_slit_smeared": {
                    "type": "boolean",
                    "description": (
                        "Load the file's slit-smeared (_SMR) dataset if present. "
                        "Model smearing is then enabled automatically at the "
                        "file-derived slit length. Default false (desmeared/pinhole)."
                    ),
                    "default": False,
                },
            },
            "required": ["file_path"],
        },
    },
    {
        "name": "open_dataset_from_data",
        "description": (
            "Create a fitting session from arrays you already have, with no "
            "file involved. Use this instead of open_dataset when the data "
            "is in the request rather than on the machine running pyIrena "
            "(a remote service, a notebook, a reduction pipeline). Returns a "
            "session_id that works with every other tool. Points with Q<=0 or "
            "a non-finite Q/I are removed; points with I<=0 are KEPT (real "
            "negative values of background-subtracted data); non-positive "
            "uncertainties are repaired to error_fraction x |I|. The counts "
            "come back in summary.cleaning. Sessions made this way have no source file, so "
            "save_* needs an explicit output_path."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "q": {
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "Q values in 1/Angstrom. Need not be sorted.",
                },
                "intensity": {
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "Intensity, 1/cm on an absolute scale.",
                },
                "error": {
                    "type": ["array", "null"],
                    "items": {"type": "number"},
                    "description": (
                        "Intensity uncertainty, one per point. When omitted, "
                        "none are stored on the session and every fit "
                        "estimates them from the point-to-point scatter of "
                        "the data (the fit notes say how), the same for every "
                        "tool. Non-positive values are repaired with "
                        "error_fraction x |I|."
                    ),
                },
                "dq": {
                    "type": ["array", "null"],
                    "items": {"type": "number"},
                    "description": "Q resolution. Stored for provenance; not yet used in fitting.",
                },
                "label": {
                    "type": "string",
                    "description": "Name for the curve, used in plots and reports.",
                    "default": "",
                },
                "is_slit_smeared": {
                    "type": "boolean",
                    "description": (
                        "Mark the data as slit-smeared; slit_length is then "
                        "applied to the model when one is created."
                    ),
                    "default": False,
                },
                "slit_length": {
                    "type": "number",
                    "description": "Slit length in 1/Angstrom, when is_slit_smeared is true.",
                    "default": 0.0,
                },
                "error_fraction": {
                    "type": "number",
                    "description": "Fraction of I used to repair non-positive uncertainties.",
                    "default": 0.05,
                },
            },
            "required": ["q", "intensity"],
        },
    },
    {
        "name": "list_open_sessions",
        "description": "List all currently open fitting sessions.",
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },
    {
        "name": "close_session",
        "description": "Close and discard a fitting session, freeing memory.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string", "description": "Session ID from open_dataset."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_session_summary",
        "description": "Return a summary of the current session state: file, model, Q range, fit status.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category B — Model selection
    # -----------------------------------------------------------------------
    {
        "name": "list_available_models",
        "description": ("List the fitting models (unified_fit, sizes, simple_fits, modeling, "
                        "waxs_peakfit, carbon_fit) and how to start each."),
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },
    {
        "name": "select_unified_model",
        "description": (
            "Start a Unified Fit model (also reached through the shared "
            "select_model(model_name='unified_fit')). nlevels sets the number of "
            "structural levels (1–5). "
            "Replaces any previously selected model and clears prior fit results. "
            "Returns the initial parameter table."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "nlevels": {
                    "type": "integer",
                    "minimum": 1,
                    "maximum": 5,
                    "description": "Number of Unified Fit levels. Start with 1.",
                    "default": 1,
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_unified_parameters",
        "description": (
            "Return the full parameter table for the current model. "
            "Each parameter has: name, value, fixed, lo (lower bound), "
            "hi (upper bound), units, description."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_unified_model_description",
        "description": (
            "Return a text description of the Unified Fit model and its parameters, "
            "including physical meaning and fitting tips. "
            "Useful before starting a new fit."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category C — Parameter control
    # -----------------------------------------------------------------------
    {
        "name": "set_unified_parameter",
        "description": (
            "Set the starting/current value of a named parameter. "
            "Use get_unified_parameters() to see valid parameter names "
            "(e.g. 'Rg_1', 'G_2', 'background')."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id":  {"type": "string"},
                "param_name":  {"type": "string", "description": "Parameter name, e.g. 'Rg_1'."},
                "value":       {"type": "number"},
            },
            "required": ["session_id", "param_name", "value"],
        },
    },
    {
        "name": "set_unified_parameter_bounds",
        "description": "Set lower and upper bounds for a parameter during fitting.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "param_name": {"type": "string"},
                "lo":         {"type": "number", "description": "Lower bound."},
                "hi":         {"type": "number", "description": "Upper bound."},
            },
            "required": ["session_id", "param_name", "lo", "hi"],
        },
    },
    {
        "name": "fix_unified_parameter",
        "description": "Hold a parameter fixed at its current value during fitting.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "param_name": {"type": "string"},
            },
            "required": ["session_id", "param_name"],
        },
    },
    {
        "name": "free_unified_parameter",
        "description": "Allow a parameter to vary during fitting.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "param_name": {"type": "string"},
            },
            "required": ["session_id", "param_name"],
        },
    },
    {
        "name": "fix_all_unified_except",
        "description": (
            "Fix every parameter except those in free_list. "
            "Useful for staged fitting: e.g. fix all, then free only 'Rg_1' and 'G_1'."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "free_list": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "Parameter names to leave free.",
                },
            },
            "required": ["session_id", "free_list"],
        },
    },
    {
        "name": "reset_unified_parameters",
        "description": (
            "Reset all parameters to their factory defaults. "
            "Equivalent to calling select_model() again with the same number of levels."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category C' — Unified Fit level management
    # -----------------------------------------------------------------------
    {
        "name": "add_unified_level",
        "description": (
            "Add a new structural level to the Unified Fit model. "
            "position=-1 appends; position=1 inserts before the first level. "
            "Returns the updated parameter table."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "position":   {
                    "type": "integer",
                    "description": "-1 = append (default); 1–n = insert before that level.",
                    "default": -1,
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "remove_unified_level",
        "description": (
            "Remove a structural level (1-based) from the Unified Fit model. "
            "Levels are renumbered from 1 after removal."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "level":      {
                    "type": "integer",
                    "minimum": 1,
                    "description": "1-based level number to remove.",
                },
            },
            "required": ["session_id", "level"],
        },
    },

    # -----------------------------------------------------------------------
    # Category C''' — Per-level boolean options (correlations, mass_fractal, …)
    # -----------------------------------------------------------------------
    {
        "name": "get_level_options",
        "description": (
            "Return per-level boolean flag state: correlations, mass_fractal, "
            "link_B, link_RGCO.  These flags switch entire features of the "
            "intensity formula on or off and are SEPARATE from numeric "
            "parameters (use set_unified_parameter for those, "
            "set_level_option for these).  Omit `level` to get all levels."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "level": {
                    "type": ["integer", "null"],
                    "minimum": 1,
                    "description": "1-based level number; omit for all levels.",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "set_level_option",
        "description": (
            "Toggle a per-level boolean flag.  Critical: setting numeric "
            "parameters ETA and PACK has NO EFFECT unless the level's "
            "`correlations` option is True — use this tool to enable it.  "
            "Other options: `mass_fractal` (auto-compute B), `link_B` (estimate "
            "B from Porod invariant), `link_RGCO` (link RgCO to previous "
            "level's Rg)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "level": {
                    "type": "integer",
                    "minimum": 1,
                    "description": "1-based level number.",
                },
                "option": {
                    "type": "string",
                    "enum": ["correlations", "mass_fractal", "link_B", "link_RGCO"],
                    "description": "Which boolean flag to toggle.",
                },
                "enabled": {
                    "type": "boolean",
                    "description": "True to turn on, False to turn off.",
                },
            },
            "required": ["session_id", "level", "option", "enabled"],
        },
    },
    {
        "name": "check_level_feasibility",
        "description": (
            "Check whether each level's parameters are physically meaningful. "
            "A level is feasible when its Guinier and power-law regions "
            "connect smoothly at the Hammouda rollover Q point.  Use this "
            "AFTER run_fit to catch combinations that converged mathematically "
            "but are not physically interpretable (e.g. B too small/large for "
            "the chosen P, or G inconsistent with B and Rg).  Omit `level` to "
            "check all levels."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "level": {
                    "type": ["integer", "null"],
                    "minimum": 1,
                    "description": "1-based level number; omit for all levels.",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category C'' — Q range
    # -----------------------------------------------------------------------
    {
        "name": "get_data_q_range",
        "description": "Return the Q range of the loaded dataset.",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_fit_q_range",
        "description": "Return the Q range currently used for fitting (may be narrower than the data).",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "set_fit_q_range",
        "description": (
            "Restrict the Q range used for fitting. "
            "Pass q_min and/or q_max; omit either to leave that end unchanged. "
            "Useful to exclude low-Q beam stop artefacts or high-Q noise."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q_min": {
                    "type": ["number", "null"],
                    "description": "Minimum Q to include in the fit.",
                },
                "q_max": {
                    "type": ["number", "null"],
                    "description": "Maximum Q to include in the fit.",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "reset_fit_q_range",
        "description": "Restore the fit Q range to the full data range.",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category C'''' — Local estimators (one-term fits over a Q sub-range)
    # -----------------------------------------------------------------------
    {
        "name": "fit_local_guinier",
        "description": (
            "Fit a single Guinier term I(q) = G·exp(-q²·Rg²/3) on the Q "
            "range [q_min, q_max] and return G and Rg.  Equivalent to the "
            "GUI's 'Fit Rg/G btwn cursors' button.  Useful for estimating "
            "good starting values for a level before run_fit.  Does NOT "
            "modify the model — call set_unified_parameter() afterwards if "
            "you want to apply the result."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q_min":      {"type": "number", "description": "Lower Q [Å⁻¹]."},
                "q_max":      {"type": "number", "description": "Upper Q [Å⁻¹]."},
            },
            "required": ["session_id", "q_min", "q_max"],
        },
    },
    {
        "name": "fit_local_power_law",
        "description": (
            "Fit a single power-law term I(q) = B·q⁻ᴾ on the Q range "
            "[q_min, q_max] and return P and B.  Equivalent to the GUI's "
            "'Fit P/B btwn cursors' button.  Pick a window over the linear "
            "power-law region of the log-log plot (beyond the Guinier knee). "
            "Does NOT modify the model — call set_unified_parameter() "
            "afterwards if you want to apply the result."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q_min":      {"type": "number", "description": "Lower Q [Å⁻¹]."},
                "q_max":      {"type": "number", "description": "Upper Q [Å⁻¹]."},
            },
            "required": ["session_id", "q_min", "q_max"],
        },
    },

    {
        "name": "detect_features",
        "description": (
            "Segment the loaded I(Q) curve in log-log space into regions of "
            "locally-constant power-law slope, and derive Guinier knees, "
            "recommended Guinier/power-law fitting windows, a high-Q "
            "background onset, and a suggested level count.  Read-only — does "
            "NOT modify the model or fit state.  Use as a STARTING POINT for "
            "choosing nlevels and fit_local_guinier / fit_local_power_law "
            "windows; cross-check against get_fit_image.  Cannot distinguish "
            "structure-factor peaks from knees, and recommended_nlevels "
            "over-counts (use len(guinier_knees) instead).  "
            "Each segment carries P (positive Porod exponent, I ∝ Q^-P) and "
            "P_std.  Each knee carries P_low_q, P_high_q, and delta_P (all "
            "positive); a knee is valid only when P_low_q < P_high_q."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id":       {"type": "string"},
                "q_min":            {"type": "number", "description": "Lower Q bound for analysis [Å⁻¹]. Default: full range."},
                "q_max":            {"type": "number", "description": "Upper Q bound for analysis [Å⁻¹]. Default: full range."},
                "q_max_clip":       {"type": "number", "description": "Drop Q above this before segmentation [Å⁻¹]. Default 0.6; pass null to disable."},
                "config_overrides": {"type": "object", "description": "Optional FeatureDetectConfig field overrides, e.g. {\"change_threshold_1\": 0.6}."},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category D — Fit execution
    # -----------------------------------------------------------------------
    {
        "name": "run_unified_fit",
        "description": (
            "Run the fitting algorithm. Uses the current parameter values as "
            "starting point and the current Q range restriction. "
            "Re-running uses the previous fitted values as the new starting point "
            "(re-calling after partial convergence is a valid strategy). "
            "Returns chi_squared, reduced_chi_squared, the updated parameter "
            "values, pinned_parameters (fitted parameters that ended at a "
            "bound) and warnings."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "n_mc_runs": {
                    "type": "integer",
                    "default": 0,
                    "description": (
                        "Monte-Carlo uncertainty refits after the fit; 0 = none. "
                        "Refits the fitted model (links, limits, slit smearing) to data perturbed by the measured sigma - the GUI's Analyze Results. random_seed makes it reproducible; each parameter then carries a std. Needs measured uncertainties. Each run is a "
                        "full refit, so this multiplies the call time - mind a "
                        "remote client's timeout. The reply's 'uncertainty' block "
                        "says how many refits succeeded; get_parameter_uncertainties "
                        "returns the values again later."
                    ),
                },
                "no_limits": {
                    "type": "boolean",
                    "description": (
                        "Fit without the bounds set on the model - the GUI's No limits? "
                        "check box. For Unified Fit that means the model's own wide "
                        "defaults instead of the limits you set; the bounds themselves "
                        "are untouched and come back after the fit. Implies "
                        "walk_limits=False. Use it when a fit is stuck against a limit "
                        "and you want to see where the parameter actually wants to go. "
                    ),
                    "default": False,
                },
                "session_id": {"type": "string"},
                "max_iter": {
                    "type": ["integer", "null"],
                    "description": "Maximum number of iterations. Default: 1000.",
                },
                "tolerance": {
                    "type": ["number", "null"],
                    "description": "Convergence tolerance. Default: scipy default.",
                },
                "random_seed": {
                    "type": ["integer", "null"],
                    "description": (
                        "Seed numpy RNG before the fit. Pass the same value to "
                        "reproduce a fit from an audit trail. Stored in the result "
                        "and in session.last_fit_result for stamping into audit JSON."
                    ),
                },
                "walk_limits": {
                    "type": "boolean",
                    "description": (
                        "Default true (same as the GUI Fit button): when a fitted "
                        "parameter ends pinned at a limit, recentre the limits on "
                        "the fitted value and refit, so an optimum far outside the "
                        "current limits window is reached in one call. Pass false "
                        "to keep bounds from set_unified_parameter_bounds as hard "
                        "constraints; pinned_parameters in the result then shows "
                        "which bound stopped the fit."
                    ),
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category E — Quality assessment
    # -----------------------------------------------------------------------
    {
        "name": "get_chi_squared",
        "description": "Return χ² and reduced χ² of the last fit, as the session's tool reported them (any model).",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_residuals",
        "description": (
            "Return residuals from the last fit of any model, over the fitted Q "
            "range. 'residuals' are the normalised "
            "residuals (I−M)/σ; rms close to 1 means the fit matches the error "
            "bars well. Also returns 'rescaled_residual' (r/robust_scale_s, "
            "compares scatter to the data's own robust noise floor instead of the "
            "reported σ) and 'frac_misfit_percent' ((I−M)/I in %, σ-independent). "
            "summary.robust_scale_s tells you how mis-scaled σ are (≈1 honest, "
            "≈3 means σ ~3× too small). For the full diagnostic set use "
            "get_fit_quality."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_fit_quality",
        "description": (
            "Return robust, σ-scale-independent fit-quality diagnostics for the "
            "last fit of any model — the "
            "preferred way to judge a SAXS fit when reported uncertainties σ may "
            "be mis-scaled (chasing reduced χ²≈1 is then misleading). Key fields: "
            "robust_scale_s (MAD-based; how many × the actual scatter exceeds "
            "reported σ — ≈1 σ honest, ≈3 σ ~3× too small so the realistic "
            "reduced-χ² floor is ~9, given as realistic_reduced_chi2_floor); "
            "max_abs_frac_misfit with q_at_max_frac_misfit (largest |(I−M)/I|, a "
            "σ-independent gross-misfit backstop — ≳0.3 is a real local misfit); "
            "n_outliers_3s (points beyond 3·robust_scale_s); longest_same_sign_run "
            "and sign_autocorr_lag1 (structure signalling a wrong functional form, "
            "distinct from a pure σ-scale problem); and per-Q-band 'bands' (an "
            "uneven per-band reduced_chi2 is itself a misfit signal). Returns facts "
            "only — no good/bad verdict."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "n_bands": {"type": "integer", "default": 4,
                            "description": "Number of log-spaced Q bands (reduced adaptively for sparse data)."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_unified_fit_image",
        "description": (
            "Capture the current fit as a base64-encoded PNG. "
            "Works before a fit (shows data + model at current parameter values) "
            "and after a fit (adds a residuals subplot below). "
            "Examine the image to assess fit quality visually."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width":  {"type": "integer", "default": 1024, "description": "Image width in pixels."},
                "height": {"type": "integer", "default": 768,  "description": "Image height in pixels."},
                "format": {"type": "string", "default": "png", "description": "Image format (e.g. 'png')."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_unified_residuals_image",
        "description": (
            "Capture the fit + residuals plot as a base64-encoded PNG. "
            "Requires a completed fit."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width":  {"type": "integer", "default": 1024},
                "height": {"type": "integer", "default": 768},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_parameter_uncertainties",
        "description": (
            "Return parameter uncertainties from the last fit, for any fitting "
            "tool. Monte-Carlo values when the last run_*_fit was called with "
            "n_mc_runs > 0 (method 'monte_carlo', with n_ok of n_runs); "
            "otherwise the covariance std for Simple Fits and WAXS Peak Fit "
            "(method 'covariance'), Carbon's own estimate, or available: false "
            "with how to get them."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "include_arrays": {
                    "type": "boolean",
                    "default": False,
                    "description": "Size Distribution only: also return the per-bin distribution_std.",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Category F — Persistence
    # -----------------------------------------------------------------------
    {
        "name": "save_unified_fit",
        "description": (
            "Save the fitted result back to NXcanSAS HDF5. "
            "Defaults to overwriting the original file. "
            "Pass output_path to save to a different location."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id":  {"type": "string"},
                "output_path": {
                    "type": ["string", "null"],
                    "description": "Output file path. Defaults to the input file.",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "export_unified_fit_report",
        "description": (
            "Export a human-readable fit report. "
            "format='json' for machine-readable; format='markdown' for human review."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "format": {
                    "type": "string",
                    "enum": ["json", "markdown"],
                    "default": "json",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Size Distribution (Sizes) — model lifecycle
    # -----------------------------------------------------------------------
    {
        "name": "analyze",
        "description": (
            "Fit one curve with a saved pyIrena configuration, in a single "
            "call. Use this when the fit is already known — a scientist set "
            "it up in the GUI and exported the parameters — and every new "
            "measurement should be fitted the same way. Opens its own "
            "session, applies the config (including its Q range and held "
            "parameters, which are part of the configuration and change the "
            "answer), runs the fit, returns the export_results payload, and "
            "closes the session, so nothing is left behind. The tool is "
            "inferred from the config when it holds one tool section. For "
            "exploring a fit step by step, use open_dataset_from_data and "
            "the per-tool tools instead."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "n_mc_runs": {
                    "type": "integer",
                    "default": 0,
                    "description": (
                        "Monte-Carlo uncertainty refits after the fit; 0 = none. "
                        "Passed to the tool's run_*_fit (Unified, Sizes, Simple Fits, Modeling; Carbon uses its own n_mc_runs). WAXS reports covariance uncertainties and ignores it, saying so in analyze.notes. Needs measured uncertainties. Each run is a "
                        "full refit, so this multiplies the call time - mind a "
                        "remote client's timeout. The reply's 'uncertainty' block "
                        "says how many refits succeeded; get_parameter_uncertainties "
                        "returns the values again later."
                    ),
                },
                "data": {
                    "type": "object",
                    "description": (
                        "The curve: {q, intensity, error?, dq?, label?, "
                        "is_slit_smeared?, slit_length?}. Q in 1/Angstrom."
                    ),
                },
                "config": {
                    "type": "object",
                    "description": (
                        "Any configuration pyIrena writes: the GUI's Export "
                        "Parameters sidecar, the _pyirena_config attribute "
                        "read out of a result .h5, or an export_results reply "
                        "handed straight back — that last one is how you "
                        "replay the fit you just ran on the next measurement, "
                        "and it carries the fitted Q range and slit settings "
                        "as well as the model. One tool's bare section works "
                        "too, with 'tool' given."
                    ),
                },
                "tool": {
                    "type": ["string", "null"],
                    "description": (
                        "Which tool to run. Inferred from the config when it "
                        "holds exactly one tool section."
                    ),
                    "enum": ["unified_fit", "sizes", "simple_fits", "modeling",
                             "waxs_peakfit", "carbon_fit", None],
                },
                "include_arrays": {"type": "boolean", "default": False},
                "max_points": {"type": ["integer", "null"], "default": 2000},
            },
            "required": ["data", "config"],
        },
    },
    {
        "name": "export_results",
        "description": (
            "Export a finished fit as one JSON document, whichever of the six "
            "fitting tools produced it. This is the machine-readable "
            "counterpart to save_*: nothing is written to disk and no path is "
            "involved, so it works when the caller is on another machine. "
            "Returns the tool name, the data's identity, a normalised quality "
            "block (chi-squared, reduced chi-squared, dof, fit-quality "
            "metrics), the tool's own results including per-parameter "
            "uncertainties where the fit computes them, and the model config "
            "(to_dict) needed to replay the same fit on another measurement. "
            "The whole reply can be passed back to analyze as its 'config' — "
            "that also restores the fitted Q range and slit settings, which "
            "are not model fields and are reported separately here. "
            "Set include_arrays to also get the data, model, residuals and "
            "per-component curves."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "include_arrays": {
                    "type": "boolean",
                    "description": (
                        "Also return the curves on the fitted Q grid. Off by "
                        "default: the arrays dominate the size of the reply."
                    ),
                    "default": False,
                },
                "max_points": {
                    "type": ["integer", "null"],
                    "description": (
                        "Cap on each returned array; longer ones are decimated "
                        "by a constant stride and flagged. null means no cap."
                    ),
                    "default": 2000,
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "select_sizes_model",
        "description": (
            "Create a Size Distribution model for the session. method: 'maxent' "
            "(recommended default), 'regularization', 'tnnls', or 'montecarlo'. "
            "Best for dilute samples with a single particle population. Replaces "
            "any existing model and clears prior fit results."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "method": {
                    "type": "string",
                    "enum": ["maxent", "regularization", "tnnls", "montecarlo"],
                    "default": "maxent",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_sizes_config",
        "description": (
            "Return the current Sizes configuration (grid, shape, method, error "
            "handling, complex background)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "suggest_sizes_setup",
        "description": (
            "Inspect the data and recommend a Sizes setup. Returns a 'suitable' "
            "flag, 'recommended' r-range / inversion Q-range / background windows, "
            "and 'warnings' (e.g. no size scale, multiple populations). Advisory "
            "only — apply values with the set_* / fit_* tools. Call before "
            "configuring the fit."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Sizes — grid & shape
    # -----------------------------------------------------------------------
    {
        "name": "set_size_grid",
        "description": (
            "Set the radius grid [Å] for the inversion. Heuristic: r ≈ π/Q over "
            "the inversion Q-range."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "r_min": {"type": ["number", "null"], "description": "Min radius [Å]."},
                "r_max": {"type": ["number", "null"], "description": "Max radius [Å]."},
                "n_bins": {"type": ["integer", "null"], "description": "Number of radius bins (>=5)."},
                "log_spacing": {"type": ["boolean", "null"], "description": "Log-spaced bins."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "set_shape",
        "description": (
            "Set the form factor: shape ('sphere' or 'spheroid'), contrast (Δρ)² "
            "in 10²⁰ cm⁻⁴ (use 1.0 if unknown), and aspect_ratio (spheroid only)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "shape": {"type": ["string", "null"], "enum": ["sphere", "spheroid", None]},
                "contrast": {"type": ["number", "null"]},
                "aspect_ratio": {"type": ["number", "null"]},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Sizes — method & error handling
    # -----------------------------------------------------------------------
    {
        "name": "set_method",
        "description": (
            "Choose the inversion method and optionally its tuning parameters. "
            "Only parameters relevant to the chosen method are applied. MaxEnt is "
            "the recommended default. Method params: maxent_* / regularization_* / "
            "tnnls_* / montecarlo_*."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "method": {
                    "type": "string",
                    "enum": ["maxent", "regularization", "tnnls", "montecarlo"],
                },
                "maxent_sky_background": {"type": ["number", "null"]},
                "maxent_max_iter": {"type": ["integer", "null"]},
                "regularization_evalue": {"type": ["number", "null"]},
                "regularization_min_ratio": {"type": ["number", "null"]},
                "tnnls_approach_param": {"type": ["number", "null"]},
                "tnnls_max_iter": {"type": ["integer", "null"]},
                "montecarlo_n_repetitions": {"type": ["integer", "null"]},
                "montecarlo_convergence": {"type": ["number", "null"]},
                "montecarlo_max_iter": {"type": ["integer", "null"]},
            },
            "required": ["session_id", "method"],
        },
    },
    {
        "name": "set_error_handling",
        "description": (
            "Configure uncertainty handling. uncertainty_mode: 'data' (file σ "
            "× error_scale; data without σ get it estimated), 'estimate' (ignore "
            "file σ, estimate it from the point-to-point scatter, × error_scale; "
            "random noise only) or 'fraction' (σ = fractional_error_value × |I|, "
            "e.g. 0.03 = 3%). fractional_error=true is the older form of "
            "uncertainty_mode='fraction'."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "error_scale": {"type": ["number", "null"]},
                "fractional_error": {"type": ["boolean", "null"]},
                "fractional_error_value": {"type": ["number", "null"]},
                "uncertainty_mode": {"type": ["string", "null"],
                                     "enum": ["data", "estimate", "fraction", None]},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Sizes — complex background (power-law + flat)
    # -----------------------------------------------------------------------
    {
        "name": "set_background",
        "description": (
            "Set complex-background terms directly (no fitting). Background "
            "subtracted before inversion is power_law_B·q^(-power_law_P) + "
            "background. Set power_law_B=0 for a flat background only."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "power_law_B": {"type": ["number", "null"]},
                "power_law_P": {"type": ["number", "null"]},
                "background": {"type": ["number", "null"]},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "fit_power_law_background",
        "description": (
            "Fit the power-law background B·q^(-P) over [q_min, q_max] (typically "
            "the low-Q steep-slope region). Updates power_law_B/P. fit_B/fit_P "
            "select which vary (at least one True)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q_min": {"type": "number"},
                "q_max": {"type": "number"},
                "fit_B": {"type": "boolean", "default": True},
                "fit_P": {"type": "boolean", "default": True},
            },
            "required": ["session_id", "q_min", "q_max"],
        },
    },
    {
        "name": "fit_flat_background",
        "description": (
            "Fit the flat background by averaging I − B·q^(-P) over [q_min, q_max] "
            "(typically the high-Q flat region). Updates background. Run after "
            "fit_power_law_background if both terms are present."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q_min": {"type": "number"},
                "q_max": {"type": "number"},
            },
            "required": ["session_id", "q_min", "q_max"],
        },
    },
    {
        "name": "get_background_preview_image",
        "description": (
            "Render the data with the current complex background overlaid "
            "(log-log). Use to visually confirm the background before inverting."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 1024},
                "height": {"type": "integer", "default": 768},
                "dpi": {"type": "integer", "default": 120, "description": "Figure resolution (dots per inch)."},
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Sizes — fit execution & results
    # -----------------------------------------------------------------------
    {
        "name": "run_sizes_fit",
        "description": (
            "Run the size-distribution inversion. The inversion Q-range "
            "(set_fit_q_range) and complex background are applied first. Returns "
            "success, chi_squared, volume_fraction, rg, peak_r, n_iterations, "
            "n_data."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "n_mc_runs": {
                    "type": "integer",
                    "default": 0,
                    "description": (
                        "Monte-Carlo uncertainty refits after the fit; 0 = none. "
                        "Perturbs with the sigma the fit weights by (fractional error / error scale honoured), the GUI's Calc. Uncertainty; returns rg_std, volume_fraction_std, peak_r_std. random_seed makes it reproducible. Needs measured uncertainties unless fractional error is on. Each run is a "
                        "full refit, so this multiplies the call time - mind a "
                        "remote client's timeout. The reply's 'uncertainty' block "
                        "says how many refits succeeded; get_parameter_uncertainties "
                        "returns the values again later."
                    ),
                },
                "session_id": {"type": "string"},
                "random_seed": {"type": ["integer", "null"]},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_sizes_distribution",
        "description": (
            "Return the fitted distribution arrays: r_grid [Å] and distribution "
            "P(r) [vol-frac/Å] (decimated), plus distribution_std when available."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "max_points": {"type": "integer", "default": 500},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_sizes_results",
        "description": (
            "Return the full scalar results + configuration for the last Sizes "
            "fit (chi_squared, volume_fraction, rg, peak_r, plus all setup "
            "parameters)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_sizes_fit_image",
        "description": (
            "Render the Sizes fit as a two-panel PNG: (top) log-log data + model "
            "(+ background), (bottom) the size distribution P(r) vs r."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 1024},
                "height": {"type": "integer", "default": 900},
                "dpi": {"type": "integer", "default": 120, "description": "Figure resolution (dots per inch)."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "save_sizes_fit",
        "description": (
            "Save the fitted size distribution to NXcanSAS HDF5. Defaults to "
            "overwriting the original file. Pass output_path to save elsewhere."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "output_path": {
                    "type": ["string", "null"],
                    "description": "Output file path. Defaults to the input file.",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Simple Fits — model lifecycle
    # -----------------------------------------------------------------------
    {
        "name": "list_simple_models",
        "description": (
            "List the Simple Fits analytical models (Guinier, Porod, Sphere, "
            "Debye-Bueche, Teubner-Strey, Invariant, ...) with each model's "
            "parameter names, whether it has a linearized form, and whether it "
            "supports the complex background. Needs no session."
        ),
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },
    {
        "name": "select_simple_model",
        "description": (
            "Create a Simple Fits model for the session. Switching model resets "
            "parameters to that model's defaults, frees all of them, and clears "
            "any previous fit. Call list_simple_models() first."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "model_name": {
                    "type": "string",
                    "description": "Model name from list_simple_models().",
                    "default": "Guinier",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_simple_config",
        "description": (
            "Return the Simple Fits configuration: selected model, every "
            "parameter with value/bounds/fixed state, and background settings."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    # -----------------------------------------------------------------------
    # Simple Fits — parameters
    # -----------------------------------------------------------------------
    {
        "name": "get_simple_parameters",
        "description": (
            "List the selected model's parameters with value, bounds and "
            "whether each is held fixed."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "set_simple_parameter",
        "description": "Set one parameter's value (its starting point for the fit).",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "name": {"type": "string", "description": "Parameter name."},
                "value": {"type": "number"},
            },
            "required": ["session_id", "name", "value"],
        },
    },
    {
        "name": "set_simple_parameter_bounds",
        "description": (
            "Set fitting bounds for one parameter. Pass null for either side to "
            "leave it unbounded. A current value outside the new bounds is "
            "clamped into range."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "name": {"type": "string"},
                "lo": {"type": ["number", "null"]},
                "hi": {"type": ["number", "null"]},
            },
            "required": ["session_id", "name"],
        },
    },
    {
        "name": "fix_simple_parameter",
        "description": "Hold one parameter fixed at its current value during the fit.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "name": {"type": "string"},
            },
            "required": ["session_id", "name"],
        },
    },
    {
        "name": "free_simple_parameter",
        "description": "Let one parameter vary during the fit (the default).",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "name": {"type": "string"},
            },
            "required": ["session_id", "name"],
        },
    },
    {
        "name": "reset_simple_parameters",
        "description": (
            "Reset every parameter to the model's registry defaults, free them "
            "all, and discard the current fit."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "set_simple_background",
        "description": (
            "Enable or disable the complex background (power law + flat) for "
            "the selected model. Enabling adds BG_B, BG_P and BG_flat to the "
            "parameter list. Models with their own Background parameter "
            "(Porod, Power Law) do not support it."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "enabled": {"type": "boolean", "default": True},
            },
            "required": ["session_id"],
        },
    },
    # -----------------------------------------------------------------------
    # Simple Fits — fit, results, persistence
    # -----------------------------------------------------------------------
    {
        "name": "run_simple_fit",
        "description": (
            "Fit the selected model to the data inside the current fit Q range "
            "(set_fit_q_range). Returns chi-squared, reduced chi-squared, dof, "
            "fitted parameters with 1-sigma uncertainties, and derived values. "
            "Calculation models (Invariant) are evaluated rather than fitted."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "n_mc_runs": {
                    "type": "integer",
                    "default": 0,
                    "description": (
                        "Monte-Carlo uncertainty refits after the fit; 0 = none. "
                        "Replaces the covariance std of each parameter with the Monte-Carlo one, as the GUI's uncertainty button does. Needs measured uncertainties. Each run is a "
                        "full refit, so this multiplies the call time - mind a "
                        "remote client's timeout. The reply's 'uncertainty' block "
                        "says how many refits succeeded; get_parameter_uncertainties "
                        "returns the values again later."
                    ),
                },
                "random_seed": {
                    "type": "integer",
                    "description": "Seed for the Monte-Carlo perturbations, for reproducible uncertainties.",
                },
                "session_id": {"type": "string"},
                "no_limits": {
                    "type": "boolean",
                    "description": (
                        "Fit without the per-parameter bounds - the panel's "
                        "No limits? check box. A genuinely unconstrained "
                        "solve. The bounds are untouched and are back "
                        "afterwards. "
                    ),
                    "default": False,
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_simple_results",
        "description": (
            "Return the last Simple Fits result: parameters with uncertainties, "
            "chi-squared, reduced chi-squared, dof and derived quantities."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_simple_fit_image",
        "description": (
            "Render the fit as a PNG: log-log data + model on top, residuals "
            "below. Returns image_base64 (inline) and image_path (on disk)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 1024},
                "height": {"type": "integer", "default": 800},
                "dpi": {"type": "integer", "default": 120},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_simple_linearization_image",
        "description": (
            "Render the model's linearized plot (Guinier plot, Porod plot, ...) "
            "as a PNG with the fitted line, slope, intercept and R-squared. A "
            "straight line is the visual test that the model applies over the "
            "chosen Q range. Errors for models with no linearized form."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 900},
                "height": {"type": "integer", "default": 700},
                "dpi": {"type": "integer", "default": 120},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "save_simple_fit",
        "description": (
            "Save the Simple Fits result to NXcanSAS HDF5 under "
            "entry/simple_fit_results, embedding the setup so the GUI panel can "
            "restore it. Defaults to overwriting the original file."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "output_path": {
                    "type": ["string", "null"],
                    "description": "Output file path. Defaults to the input file.",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Modeling — model lifecycle and populations
    # -----------------------------------------------------------------------
    {
        "name": "select_modeling_model",
        "description": (
            "Start a Modeling configuration (no populations yet). Modeling "
            "builds a curve from several populations: size distributions with "
            "a form factor, unified levels, Guinier-Porod levels, diffraction "
            "peaks, mass or surface fractals. Q range defaults to the full data."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_modeling_config",
        "description": (
            "Return the global Modeling settings (Q range, background, fit "
            "method, slit smearing) and a summary of every population."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "list_population_types",
        "description": (
            "Describe the six Modeling population types with their options, "
            "and — for size_dist — every distribution, form factor and "
            "structure factor with the parameters each brings. Needs no "
            "session; call before add_population."
        ),
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },
    {
        "name": "add_population",
        "description": (
            "Add a population to the Modeling model and return its index and "
            "parameters. Populations start from generic defaults — set the "
            "parameters that matter before fitting."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "pop_type": {
                    "type": "string",
                    "enum": ["size_dist", "unified_level", "guinier_porod",
                             "diffraction_peak", "mass_fractal",
                             "surface_fractal"],
                    "default": "size_dist",
                },
                "label": {
                    "type": "string",
                    "description": "Optional name shown in reports and plots.",
                    "default": "",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "remove_population",
        "description": "Remove the population at this index; later ones shift down.",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}, "index": {"type": "integer"}},
            "required": ["session_id", "index"],
        },
    },
    {
        "name": "list_populations",
        "description": (
            "List every population with its index, type, label, enabled state "
            "and number of free parameters."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "set_population_enabled",
        "description": (
            "Include or exclude a population from the model without deleting "
            "it — the way to test what a population contributes: fit with it "
            "off, compare chi-squared, turn it back on."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "index": {"type": "integer"},
                "enabled": {"type": "boolean", "default": True},
            },
            "required": ["session_id", "index"],
        },
    },
    # -----------------------------------------------------------------------
    # Modeling — population parameters
    # -----------------------------------------------------------------------
    {
        "name": "get_population_parameters",
        "description": (
            "List the parameters active for this population with value, fit "
            "flag and bounds. Nested parameters use a dotted prefix: "
            "'dist.mean_size', 'ff.sld_core', 'sf.eta'. Only parameters the "
            "current distribution/form factor/structure factor use are listed."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}, "index": {"type": "integer"}},
            "required": ["session_id", "index"],
        },
    },
    {
        "name": "set_population_parameter",
        "description": (
            "Set one population parameter's value. Use the dotted names from "
            "get_population_parameters ('dist.mean_size', 'ff.t_shell', 'scale')."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "index": {"type": "integer"},
                "name": {"type": "string"},
                "value": {"type": "number"},
            },
            "required": ["session_id", "index", "name", "value"],
        },
    },
    {
        "name": "set_population_parameter_fit",
        "description": (
            "Choose whether one parameter is fitted or held. Modeling has many "
            "parameters and few constraints — fit a handful at a time."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "index": {"type": "integer"},
                "name": {"type": "string"},
                "fit": {"type": "boolean", "default": True},
            },
            "required": ["session_id", "index", "name"],
        },
    },
    {
        "name": "set_population_parameter_bounds",
        "description": (
            "Set fitting bounds for one population parameter. Passing null "
            "keeps that side unchanged (the global fit method needs finite "
            "bounds). A value outside the new range is clamped in."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "index": {"type": "integer"},
                "name": {"type": "string"},
                "lo": {"type": ["number", "null"]},
                "hi": {"type": ["number", "null"]},
            },
            "required": ["session_id", "index", "name"],
        },
    },
    {
        "name": "set_population_option",
        "description": (
            "Set a non-numeric switch on a population: dist_type, form_factor, "
            "structure_factor, peak_type, correlations, use_porod_transition, "
            "use_number_dist, n_bins, tail_precision or label. Changing one "
            "re-derives the active parameters — switching to a core-shell form "
            "factor adds its SLD and thickness parameters with sensible "
            "defaults. tail_precision is the fraction of the distribution left "
            "out at each end of the radius grid (Igor's 'R dist neglect tails', "
            "default 0.01); for broad or number distributions, whose intensity "
            "is dominated by the upper tail, use 0.0001 with n_bins 1000."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "index": {"type": "integer"},
                "option": {"type": "string"},
                "value": {"type": "string"},
            },
            "required": ["session_id", "index", "option", "value"],
        },
    },
    # -----------------------------------------------------------------------
    # Modeling — global settings, fit, results, persistence
    # -----------------------------------------------------------------------
    {
        "name": "set_modeling_background",
        "description": "Set the flat background level and/or whether it is fitted.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "value": {"type": ["number", "null"]},
                "fit": {"type": ["boolean", "null"]},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "set_modeling_q_range",
        "description": (
            "Set the Q range the Modeling fit uses. The same range as the "
            "shared set_fit_q_range / reset_fit_q_range: whichever was called "
            "last wins, and export_results reports it as the fitted range. "
            "Pass null to leave one end unchanged."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q_min": {"type": ["number", "null"]},
                "q_max": {"type": ["number", "null"]},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "run_modeling_fit",
        "description": (
            "Fit the enabled populations over the model's Q range. "
            "fit_method='local' (default) refines from the current values; "
            "'global' runs differential evolution first, for core-shell models "
            "whose chi-squared surface has many minima (needs finite bounds). "
            "Returns quality and every population's fitted parameters."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "n_mc_runs": {
                    "type": "integer",
                    "default": 0,
                    "description": (
                        "Monte-Carlo uncertainty refits after the fit; 0 = none. "
                        "Local refits of the fitted model to perturbed data - the GUI's Calc. Uncertainty. Slow with many populations. Needs measured uncertainties. Each run is a "
                        "full refit, so this multiplies the call time - mind a "
                        "remote client's timeout. The reply's 'uncertainty' block "
                        "says how many refits succeeded; get_parameter_uncertainties "
                        "returns the values again later."
                    ),
                },
                "random_seed": {
                    "type": "integer",
                    "description": "Seed for the global search (fit_method=\"global\") and the Monte-Carlo perturbations, so both are reproducible.",
                },
                "no_limits": {
                    "type": "boolean",
                    "description": (
                        "Fit without the bounds set on the populations - the panel's No "
                        "limits? check box. An unconstrained Nelder-Mead solve, so it "
                        "forces fit_method='local': the global search needs finite "
                        "bounds. The bounds are untouched and are back afterwards. "
                    ),
                    "default": False,
                },
                "session_id": {"type": "string"},
                "fit_method": {
                    "type": "string",
                    "enum": ["local", "global"],
                    "default": "local",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_modeling_results",
        "description": (
            "Return the last Modeling fit: chi-squared, reduced chi-squared, "
            "dof, background and each population's parameters plus derived "
            "quantities (volume fraction, mean radius, Rg, specific surface)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_modeling_fit_image",
        "description": (
            "Render the fit as a PNG: log-log data, the total model, and each "
            "population as a dashed curve, with residuals below. The "
            "per-population curves show which population carries which part of "
            "the curve and whether one has collapsed to nothing."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 1024},
                "height": {"type": "integer", "default": 800},
                "dpi": {"type": "integer", "default": 120},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "save_modeling_fit",
        "description": (
            "Save the Modeling fit to NXcanSAS HDF5 under entry/modeling_results. "
            "Defaults to overwriting the original file."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "output_path": {
                    "type": ["string", "null"],
                    "description": "Output file path. Defaults to the input file.",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # WAXS Peak Fit — model lifecycle and background
    # -----------------------------------------------------------------------
    {
        "name": "list_waxs_options",
        "description": (
            "List WAXS peak shapes (Gauss, Lorentz, Pseudo-Voigt, LogNormal), "
            "background shapes with their parameters, and weighting modes. "
            "Adaptive backgrounds (SNIP, Rolling Quantile Spline, Rolling Ball) "
            "are estimated from the data rather than fitted. Needs no session."
        ),
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },
    {
        "name": "select_waxs_model",
        "description": (
            "Create a WAXS peak-fit model with no peaks yet. bg_shape 'SNIP' "
            "(default) estimates a smooth background from the data and suits "
            "most patterns; polynomial shapes are fitted with the peaks."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "bg_shape": {"type": "string", "default": "SNIP"},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_waxs_config",
        "description": "Return the background setup and the current peak list.",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "set_waxs_background",
        "description": (
            "Switch the background shape, resetting its parameters to defaults "
            "and keeping the peaks — the usual way to test whether a stubborn "
            "residual is a background artefact."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}, "bg_shape": {"type": "string"}},
            "required": ["session_id", "bg_shape"],
        },
    },
    {
        "name": "set_waxs_background_parameter",
        "description": (
            "Set a background parameter's value, fit flag or bounds. Adaptive "
            "backgrounds have a tuning value only — they are estimated, not "
            "fitted, so fit flag and bounds are ignored with a note."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "name": {"type": "string"},
                "value": {"type": ["number", "null"]},
                "fit": {"type": ["boolean", "null"]},
                "lo": {"type": ["number", "null"]},
                "hi": {"type": ["number", "null"]},
            },
            "required": ["session_id", "name"],
        },
    },
    # -----------------------------------------------------------------------
    # WAXS Peak Fit — peaks
    # -----------------------------------------------------------------------
    {
        "name": "find_waxs_peaks",
        "description": (
            "Detect peaks in the data and add them with starting positions, "
            "amplitudes and widths already close — the data-driven way to "
            "start instead of guessing. Raise prominence_frac for fewer, "
            "stronger peaks; lower it to pick up shoulders."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "prominence_frac": {"type": "number", "default": 0.05},
                "min_fwhm": {"type": "number", "default": 0.001},
                "max_fwhm": {"type": "number", "default": 0.5},
                "min_distance": {"type": "number", "default": 0.005},
                "shape": {"type": "string", "default": "Gauss"},
                "replace": {"type": "boolean", "default": True},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "add_waxs_peak",
        "description": (
            "Add one peak at position q0. Omit amplitude to take it from the "
            "measured intensity there, which starts far closer than a default."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "q0": {"type": "number"},
                "shape": {"type": "string", "default": "Gauss"},
                "amplitude": {"type": ["number", "null"]},
                "fwhm": {"type": "number", "default": 0.01},
            },
            "required": ["session_id", "q0"],
        },
    },
    {
        "name": "remove_waxs_peak",
        "description": "Remove the peak at this index; later peaks shift down.",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}, "index": {"type": "integer"}},
            "required": ["session_id", "index"],
        },
    },
    {
        "name": "list_waxs_peaks",
        "description": (
            "List every peak with its shape, parameters (A, Q0, FWHM, eta) and "
            "derived integrated area."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_waxs_peak_parameters",
        "description": "Return one peak's parameters, bounds, fit flags and area.",
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}, "index": {"type": "integer"}},
            "required": ["session_id", "index"],
        },
    },
    {
        "name": "set_waxs_peak_shape",
        "description": (
            "Change a peak's shape, keeping A, Q0 and FWHM. Pseudo-Voigt adds "
            "the eta mixing parameter (0 = Gaussian, 1 = Lorentzian)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}, "index": {"type": "integer"}, "shape": {"type": "string"}},
            "required": ["session_id", "index", "shape"],
        },
    },
    {
        "name": "set_waxs_peak_parameter",
        "description": "Set one peak parameter's value (A, Q0, FWHM or eta).",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"}, "index": {"type": "integer"},
                "name": {"type": "string"},
                "value": {"type": "number"},
            },
            "required": ["session_id", "index", "name", "value"],
        },
    },
    {
        "name": "set_waxs_peak_parameter_fit",
        "description": (
            "Choose whether one peak parameter is fitted or held. Holding Q0 "
            "at a known reflection position while fitting width and amplitude "
            "is the usual way to fit an identified phase."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"}, "index": {"type": "integer"},
                "name": {"type": "string"},
                "fit": {"type": "boolean", "default": True},
            },
            "required": ["session_id", "index", "name"],
        },
    },
    {
        "name": "set_waxs_peak_parameter_bounds",
        "description": (
            "Set bounds on one peak parameter; null leaves that side "
            "unbounded. A value outside the new range is clamped in."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"}, "index": {"type": "integer"},
                "name": {"type": "string"},
                "lo": {"type": ["number", "null"]},
                "hi": {"type": ["number", "null"]},
            },
            "required": ["session_id", "index", "name"],
        },
    },
    # -----------------------------------------------------------------------
    # WAXS Peak Fit — fit, results, persistence
    # -----------------------------------------------------------------------
    {
        "name": "run_waxs_fit",
        "description": (
            "Fit background and peaks inside the current fit Q range. "
            "weight_mode 'standard' uses 1/sigma^2; 'equal' stops a low-noise "
            "background dominating; 'relative' emphasises peaks. Returns "
            "quality plus each peak's values, uncertainties and area."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "presearch": {
                    "type": "object",
                    "description": (
                        "Optional Q0 pre-search before the fit, as the GUI's "
                        "Pre-search options: {cross_corr: bool, per_peak_scan: "
                        "bool, search_window: float (1/A, default 0.05), "
                        "n_steps: int (default 50)}. Runs on the fitted range. "
                        "Peaks whose Q0 lies outside the fit range are removed "
                        "before fitting either way (reported in warnings)."
                    ),
                },
                "no_limits": {
                    "type": "boolean",
                    "description": (
                        "Fit without the per-parameter bounds - the panel's No limits? "
                        "check box. A genuinely unconstrained solve. The bounds are "
                        "untouched and are back afterwards. "
                    ),
                    "default": False,
                },
                "session_id": {"type": "string"},
                "weight_mode": {
                    "type": "string",
                    "enum": ["standard", "equal", "relative"],
                    "default": "standard",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_waxs_results",
        "description": (
            "Return the last WAXS fit: chi-squared, reduced chi-squared, dof, "
            "background parameters and every peak with position, width, "
            "amplitude, 1-sigma uncertainties and integrated area."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_waxs_fit_image",
        "description": (
            "Render the fit as a PNG: data, total model, background and each "
            "peak drawn separately, with residuals below — how you spot a peak "
            "that drifted onto its neighbour or collapsed to zero amplitude."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 1024},
                "height": {"type": "integer", "default": 800},
                "dpi": {"type": "integer", "default": 120},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "save_waxs_fit",
        "description": (
            "Save the WAXS fit to NXcanSAS HDF5 under "
            "entry/waxs_peakfit_results. Defaults to overwriting the original."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "output_path": {
                    "type": ["string", "null"],
                    "description": "Output file path. Defaults to the input file.",
                },
            },
            "required": ["session_id"],
        },
    },
    # -----------------------------------------------------------------------
    # Carbon model — full-range SAXS+WAXS of disordered carbons
    #
    # Parameters are addressed by the model's own dotted key rather than by one
    # setter per control: the model has four sections, a variable peak list and
    # three optional links, so a setter each would be forty tools.  Which keys
    # exist depends on the model's shape, so list_carbon_parameters is the
    # discovery step after every configure_carbon_model call.
    # -----------------------------------------------------------------------
    {
        "name": "list_carbon_options",
        "description": (
            "List the choices that define a Carbon model's shape: the two "
            "SAXS-region models (pores+fractal, Teubner-Strey), the two WAXS "
            "envelopes (flat layers, crumpled layers), and what each switch "
            "and geometry link does. Needs no session."
        ),
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },
    {
        "name": "select_carbon_model",
        "description": (
            "Create a Carbon model on this session, with the usual carbon "
            "defaults: grain Porod background, dilute micropores, and (002) "
            "and (100) diffraction peaks at their graphite positions. Fits "
            "the whole measured range — grain surface, micropores and "
            "turbostratic stacking — as one model."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "formula": {
                    "type": "string",
                    "default": "C",
                    "description": "Chemical formula of the solid, e.g. C or C0.95N0.05.",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_carbon_config",
        "description": (
            "Return the Carbon model's current shape, its diffraction peaks "
            "with d-spacings, and the resolved material chain (structural and "
            "sample density, both SLDs, both contrasts)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "configure_carbon_model",
        "description": (
            "Set which terms the Carbon model contains and which are linked. "
            "Every argument is optional. Changing the shape changes which "
            "parameter keys are active, so follow this with "
            "list_carbon_parameters rather than assuming."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "saxs_mode": {
                    "type": "string",
                    "enum": ["fractal", "teubner_strey"],
                    "description": (
                        "Micropore model. 'fractal' = dilute pores of radius r, "
                        "optionally aggregated; 'teubner_strey' = two-phase, for "
                        "samples showing a broad correlation peak. Alternatives, "
                        "never summed."
                    ),
                },
                "waxs_envelope": {
                    "type": "string",
                    "enum": ["none", "crumpled"],
                    "description": (
                        "'crumpled' wraps the diffraction peaks in the "
                        "curved-layer envelope (eq. 16-17), for sp2 carbons "
                        "broadened by curvature rather than crystallite size."
                    ),
                },
                "background_enabled": {"type": "boolean"},
                "saxs_enabled": {"type": "boolean"},
                "waxs_enabled": {"type": "boolean"},
                "use_roughness": {
                    "type": "boolean",
                    "description": "Add the nanoscale surface-roughness Porod term.",
                },
                "use_fractal": {
                    "type": "boolean",
                    "description": "Aggregate the pores (fractal mode only).",
                },
                "use_orientation_factor": {
                    "type": "boolean",
                    "description": (
                        "Apply the 1/Q^2 powder average to the diffraction "
                        "term. Leave on: a fit without it looks fine and "
                        "reports a wrong amplitude."
                    ),
                },
                "link_R_to_pore": {"type": "boolean"},
                "link_D_to_saxs": {"type": "boolean"},
                "link_sigma_to_saxs": {
                    "type": "boolean",
                    "description": (
                        "The three links tie the crumpled-layer geometry to the "
                        "SAXS region's, for a sample where both signals come "
                        "from the same crumpling. A linked parameter leaves the "
                        "fit vector."
                    ),
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "list_carbon_parameters",
        "description": (
            "List every parameter of the Carbon model with its dotted key, "
            "value, bounds and Fit? flag. Keys look like background.S_macro, "
            "saxs.pore_radius, waxs.delta_z2, peak.002.Q0. Call this after "
            "any configure_carbon_model change — which keys exist depends on "
            "the model's shape."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "active_only": {
                    "type": "boolean",
                    "default": True,
                    "description": (
                        "False also lists the parameters the current shape "
                        "does not use, to see what a mode switch would expose."
                    ),
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "set_carbon_parameter",
        "description": "Set one Carbon model parameter's value, by its dotted key.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "key": {
                    "type": "string",
                    "description": "e.g. 'saxs.pore_radius' or 'peak.002.Q0'.",
                },
                "value": {"type": "number"},
            },
            "required": ["session_id", "key", "value"],
        },
    },
    {
        "name": "set_carbon_parameter_fit",
        "description": "Refine or hold one Carbon model parameter during the fit.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "key": {"type": "string"},
                "fit": {"type": "boolean"},
            },
            "required": ["session_id", "key", "fit"],
        },
    },
    {
        "name": "set_carbon_parameter_bounds",
        "description": (
            "Set one Carbon model parameter's fitting bounds. Omitted sides "
            "are left unchanged."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "key": {"type": "string"},
                "lo": {"type": ["number", "null"]},
                "hi": {"type": ["number", "null"]},
            },
            "required": ["session_id", "key"],
        },
    },
    {
        "name": "list_carbon_peaks",
        "description": (
            "List the Carbon model's diffraction peaks with label, position, "
            "d-spacing, amplitude and both Voigt widths. The (002) and (100) "
            "labels are the ones the density calculation reads."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "add_carbon_peak",
        "description": (
            "Add a reflection to the Carbon model. The Gaussian width is "
            "crystallite-size broadening, the Lorentzian width is layer "
            "curvature; they are separate because they mean different things."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "label": {
                    "type": "string",
                    "description": "Miller index, e.g. '004'. Must be unique.",
                },
                "Q0": {"type": "number", "description": "Peak centre in 1/Angstrom."},
                "K": {"type": "number", "default": 1.0},
                "FWHM_G": {"type": "number", "default": 0.3},
                "FWHM_L": {"type": "number", "default": 0.15},
            },
            "required": ["session_id", "label", "Q0"],
        },
    },
    {
        "name": "remove_carbon_peak",
        "description": "Remove a Carbon model diffraction peak by its index.",
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "index": {"type": "integer"},
            },
            "required": ["session_id", "index"],
        },
    },
    {
        "name": "set_carbon_material",
        "description": (
            "Set the Carbon model's composition -> density -> contrast chain, "
            "or override a stage of it. Normally every stage is computed: the "
            "fitted (002) and (100) positions give the structural density, the "
            "SAXS porosity gives the sample density, and each density gives an "
            "SLD and a contrast. Override when the data cannot supply a stage "
            "- no usable (100) peak, or the Teubner-Strey branch, whose "
            "porosity is derived from the contrast it would otherwise feed."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "formula": {"type": "string"},
                "rho_struc_mode": {
                    "type": "string",
                    "enum": ["from_peaks", "manual"],
                },
                "rho_struc": {
                    "type": "number",
                    "description": "Structural density in g/cm^3, manual mode.",
                },
                "porosity_mode": {"type": "string", "enum": ["auto", "manual"]},
                "porosity": {"type": "number"},
                "contrast_mode": {"type": "string", "enum": ["auto", "manual"]},
                "contrast_porod": {
                    "type": "number",
                    "description": "Grain-vs-vacuum contrast in 1e20 cm^-4.",
                },
                "contrast_micropore": {
                    "type": "number",
                    "description": "Pore-vs-matrix contrast in 1e20 cm^-4.",
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "run_carbon_fit",
        "description": (
            "Refine every ticked Carbon model parameter across the whole Q "
            "range at once. There is no per-region fit: the contrast that "
            "scales the background and the micropore term is computed from the "
            "fitted peak positions and the porosity, so fitting the regions in "
            "sequence converges somewhere else."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "no_limits": {
                    "type": "boolean",
                    "description": (
                        "Fit without the bounds set on the model - the panel's No "
                        "limits? check box - using each parameter's declared default "
                        "instead. The fractal-dimension safety clamp still applies, "
                        "because outside it the model has no gradient at all. "
                    ),
                    "default": False,
                },
                "session_id": {"type": "string"},
                "weighting": {
                    "type": ["string", "null"],
                    "enum": ["auto", "sigma", "relative", None],
                    "default": None,
                    "description": (
                        "Omit (null) to keep the model's own weighting: "
                        "'auto' for a new session, or what a restored "
                        "config set. "
                        "'auto' uses the measured uncertainties when usable, "
                        "relative weighting otherwise. Relative is usually "
                        "right here: the fit spans five decades in Q, and "
                        "absolute weighting lets the low-Q region set every "
                        "parameter."
                    ),
                },
                "n_mc_runs": {
                    "type": "integer",
                    "default": 0,
                    "description": (
                        "Monte-Carlo passes for the uncertainty estimate. More "
                        "honest than the covariance estimate here, because "
                        "contrast correlates the regions."
                    ),
                },
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_carbon_results",
        "description": (
            "Return the last Carbon model fit. The derived block is the answer "
            "to most carbon questions - BET-comparable specific surface areas, "
            "pore and wall widths, stack height L_c, layer count, layer extent "
            "L_a, lattice spacings and densities - rather than the fit "
            "coefficients that produced them."
        ),
        "input_schema": {
            "type": "object",
            "properties": {"session_id": {"type": "string"}},
            "required": ["session_id"],
        },
    },
    {
        "name": "get_carbon_fit_image",
        "description": (
            "Render the Carbon model fit as a PNG: data, total model, and the "
            "grain Porod, micropore and diffraction components drawn "
            "separately, with residuals below. Seeing which component owns "
            "which decade is how you spot the failure this model has - the "
            "background creeping up under the micropore region, or a peak "
            "absorbing the high-Q background."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "default": 1100},
                "height": {"type": "integer", "default": 850},
                "dpi": {"type": "integer", "default": 120},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "save_carbon_fit",
        "description": (
            "Save the Carbon model fit to NXcanSAS HDF5 under "
            "entry/carbon_fit_results, with the model settings embedded so the "
            "file reopens in the GUI panel unchanged. Defaults to overwriting "
            "the original."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "output_path": {
                    "type": ["string", "null"],
                    "description": "Output file path. Defaults to the input file.",
                },
            },
            "required": ["session_id"],
        },
    },

    # -----------------------------------------------------------------------
    # Shared — one verb per action, dispatching on the session's model (1.5.0)
    # -----------------------------------------------------------------------
    {
        "name": "select_model",
        "description": (
            "Start a fitting model on the session; replaces any previous model "
            "and fit. model_name: unified_fit, sizes, simple_fits, modeling, "
            "waxs_peakfit or carbon_fit. nlevels applies to unified_fit; other "
            "settings go in options and are passed to the tool's own select "
            "tool (select_sizes_model: method; select_simple_model: model_name; "
            "select_waxs_model: bg_shape; select_carbon_model: formula)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "model_name": {
                    "type": "string",
                    "enum": ["unified_fit", "sizes", "simple_fits", "modeling",
                             "waxs_peakfit", "carbon_fit"],
                    "default": "unified_fit",
                },
                "nlevels": {"type": "integer", "minimum": 1, "maximum": 5, "default": 1,
                            "description": "Unified Fit only: number of levels."},
                "options": {"type": "object",
                            "description": "Passed to the tool's own select function."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "run_fit",
        "description": (
            "Run the fit of whatever model the session holds, from the current "
            "parameter values and Q range. options are passed to that tool's own "
            "run tool (run_unified_fit, run_sizes_fit, run_simple_fit, "
            "run_modeling_fit, run_waxs_fit, run_carbon_fit), e.g. "
            "{\"n_mc_runs\": 20} for Monte-Carlo uncertainties. Returns that "
            "tool's reply."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "options": {"type": "object",
                            "description": "Options of the tool's own run function."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "get_fit_image",
        "description": (
            "PNG of the data and the current model (and residuals after a fit), "
            "for whatever model the session holds."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "width": {"type": "integer", "description": "Pixels; the tool's default when omitted."},
                "height": {"type": "integer", "description": "Pixels; the tool's default when omitted."},
                "options": {"type": "object",
                            "description": "Other options of the tool's image function (e.g. dpi)."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "save_fit",
        "description": (
            "Save the last fit of the session's model into NXcanSAS HDF5: the "
            "input file by default, or output_path."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "output_path": {"type": ["string", "null"],
                                "description": "Output file path. Defaults to the input file."},
            },
            "required": ["session_id"],
        },
    },
    {
        "name": "export_fit_report",
        "description": (
            "Report of the last fit of any model. format='json': model, Q range, "
            "χ², fit-quality scalars and the tool's results. format='markdown': "
            "the same report as the GUI's Copy results and the Data Selector."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "session_id": {"type": "string"},
                "format": {"type": "string", "enum": ["json", "markdown"], "default": "json"},
            },
            "required": ["session_id"],
        },
    },
]

# Convenience: look up a schema by name
TOOL_SCHEMA_BY_NAME: dict[str, dict] = {t["name"]: t for t in TOOL_SCHEMAS}
