"""Shared control tools: one verb per action, whichever model the session holds.

``select_model``, ``run_fit``, ``save_fit``, ``get_fit_image``,
``get_chi_squared``, ``get_residuals``, ``get_fit_quality`` and
``export_fit_report`` read as tools for every model, but until 1.5.0 they
worked on Unified Fit only (and answered ``WRONG_MODEL`` elsewhere, review
#48). They now dispatch on ``session.model_name`` to the tool's own code
(``run_sizes_fit``, ``save_modeling_fit``, …), or, for χ², residuals and the
fit-quality metrics, compute them the same way for every model from the
arrays the fit ran on (decided 26-12-2026). Unified Fit's own tools carry
``unified`` in their names (``run_unified_fit``, ``set_unified_parameter``,
…); the pre-1.5.0 names of the tools that did not become shared stay
callable as aliases (``api/control/__init__.py``, ``api/dispatch.py``).
"""
from __future__ import annotations

import os
from typing import Any, Callable, Optional

import numpy as np

from pyirena.api._json import decimate_for_json as _decimated
from pyirena.api._json import json_float as _json_float
from pyirena.api.control._quality import _quality_scalars, _serialize_quality
from pyirena.api.control.errors import make_error, no_fit, no_model, no_session
from pyirena.api.control.session import get_session
from pyirena.core.fit_metrics import fit_quality_metrics

#: Model name → (label, module, select, run, save, image, results) function names.
_TOOLS: dict[str, dict[str, str]] = {
    "unified_fit": {"label": "Unified Fit", "module": "unified_fit",
                    "select": "select_unified_model", "run": "run_unified_fit",
                    "save": "save_unified_fit", "image": "get_unified_fit_image",
                    "results": "get_unified_parameters"},
    "sizes": {"label": "Size Distribution", "module": "sizes",
              "select": "select_sizes_model", "run": "run_sizes_fit",
              "save": "save_sizes_fit", "image": "get_sizes_fit_image",
              "results": "get_sizes_results"},
    "simple_fits": {"label": "Simple Fits", "module": "simple_fits",
                    "select": "select_simple_model", "run": "run_simple_fit",
                    "save": "save_simple_fit", "image": "get_simple_fit_image",
                    "results": "get_simple_results"},
    "modeling": {"label": "Modeling", "module": "modeling",
                 "select": "select_modeling_model", "run": "run_modeling_fit",
                 "save": "save_modeling_fit", "image": "get_modeling_fit_image",
                 "results": "get_modeling_results"},
    "waxs_peakfit": {"label": "WAXS Peak Fit", "module": "waxs_peakfit",
                     "select": "select_waxs_model", "run": "run_waxs_fit",
                     "save": "save_waxs_fit", "image": "get_waxs_fit_image",
                     "results": "get_waxs_results"},
    "carbon_fit": {"label": "Carbon model", "module": "carbon_fit",
                   "select": "select_carbon_model", "run": "run_carbon_fit",
                   "save": "save_carbon_fit", "image": "get_carbon_fit_image",
                   "results": "get_carbon_results"},
}

AVAILABLE_MODELS = list(_TOOLS)


def _tool_function(model_name: str, role: str) -> Callable:
    """The tool module's function for *role* (looked up at call time)."""
    import importlib

    spec = _TOOLS[model_name]
    module = importlib.import_module(f"pyirena.api.control.{spec['module']}")
    return getattr(module, spec[role])


def _session_tool(session_id: str, need_fit: bool = False):
    """(session, model_name, None) or (None, None, error)."""
    s = get_session(session_id)
    if s is None:
        return None, None, no_session(session_id)
    if s.model is None or s.model_name not in _TOOLS:
        return None, None, no_model(session_id)
    if need_fit and s.last_fit_result is None:
        return None, None, no_fit(session_id)
    return s, s.model_name, None


def _options(options: Optional[dict], kwargs: dict) -> dict:
    out = dict(options or {})
    out.update(kwargs)
    return out


def _call(fn: Callable, session_id: str, opts: dict) -> dict:
    """Call a tool function with *opts*, or say which options it does not take."""
    import inspect

    try:
        inspect.signature(fn).bind(session_id, **opts)
    except TypeError as exc:
        return make_error(
            f"{fn.__name__}() does not accept these options: {exc}",
            suggestion=f"Call describe_tool('{fn.__name__}') for the options it takes.",
            code="BAD_ARGUMENTS",
        )
    return fn(session_id, **opts)


# ---------------------------------------------------------------------------
# Model choice
# ---------------------------------------------------------------------------

def list_available_models() -> dict:
    """List the fitting models and the tool that starts each one."""
    return {
        "models": AVAILABLE_MODELS,
        "details": {
            name: (f"{spec['label']}: select_model(model_name='{name}', …) or "
                   f"{spec['select']}(); then the shared run_fit / save_fit / "
                   f"get_fit_image / get_chi_squared / get_residuals / "
                   f"get_fit_quality / export_fit_report, or {spec['run']} etc.")
            for name, spec in _TOOLS.items()
        },
    }


def select_model(session_id: str, model_name: str = "unified_fit", nlevels: int = 1,
                 options: Optional[dict] = None, **kwargs: Any) -> dict:
    """Start a model on the session; replaces any previous model and fit.

    Parameters
    ----------
    model_name : one of :data:`AVAILABLE_MODELS`.
    nlevels : Unified Fit only, number of levels (1-5).
    options : passed to the tool's own select function, e.g.
        ``{"method": "maxent"}`` for sizes, ``{"model_name": "Guinier"}`` for
        simple_fits, ``{"bg_shape": "SNIP"}`` for waxs_peakfit,
        ``{"formula": "C"}`` for carbon_fit.
    """
    if model_name not in _TOOLS:
        return make_error(
            f"Unknown model '{model_name}'.",
            suggestion=f"Available models: {AVAILABLE_MODELS}",
            code="UNKNOWN_MODEL",
        )
    opts = _options(options, kwargs)
    if model_name == "unified_fit":
        opts.setdefault("nlevels", nlevels)
    return _call(_tool_function(model_name, "select"), session_id, opts)


# ---------------------------------------------------------------------------
# Fit, save, image
# ---------------------------------------------------------------------------

def run_fit(session_id: str, options: Optional[dict] = None, **kwargs: Any) -> dict:
    """Run the fit of whatever model the session holds.

    *options* (or keyword arguments) go to the tool's own run function:
    run_unified_fit (max_iter, tolerance, random_seed, walk_limits, no_limits,
    n_mc_runs), run_sizes_fit, run_simple_fit, run_modeling_fit, run_waxs_fit,
    run_carbon_fit — see each for its options.
    """
    s, tool, err = _session_tool(session_id)
    if err:
        return err
    return _call(_tool_function(tool, "run"), session_id, _options(options, kwargs))


def save_fit(session_id: str, output_path: Optional[str] = None) -> dict:
    """Save the last fit of the session's model into NXcanSAS HDF5.

    On a model-data file (Modeling, Unified Fit) no fit is needed: the model
    calculated from the current parameters is saved, ``result_kind =
    "calculated"`` and χ² NaN.
    """
    s, tool, err = _session_tool(session_id)
    if err:
        return err
    return _tool_function(tool, "save")(session_id, output_path=output_path)


def get_fit_image(session_id: str, width: Optional[int] = None,
                  height: Optional[int] = None, options: Optional[dict] = None,
                  **kwargs: Any) -> dict:
    """PNG of the data and current model, from the session's tool.

    *width* / *height* default to the tool's own defaults; other *options*
    (e.g. ``dpi``) go to the tool's image function.
    """
    s, tool, err = _session_tool(session_id)
    if err:
        return err
    opts = _options(options, kwargs)
    if width is not None:
        opts["width"] = int(width)
    if height is not None:
        opts["height"] = int(height)
    return _call(_tool_function(tool, "image"), session_id, opts)


# ---------------------------------------------------------------------------
# The fitted curves, the same way for every model
# ---------------------------------------------------------------------------

def _arr(x) -> Optional[np.ndarray]:
    return None if x is None else np.asarray(x, dtype=float)


def fit_curves(session) -> Optional[dict]:
    """``q``, ``intensity``, ``model``, ``sigma``, ``n_params`` of the last fit.

    The data as fitted and the model on the same points (background
    included), over the fitted Q range. None when the session has no
    current fit, or when the arrays do not line up.
    """
    res = session.last_fit_result
    if res is None:
        return None
    tool = session.model_name
    data = session.last_fit_data
    try:
        if tool == "sizes":
            q = _arr(res["q"])
            intensity = _arr(res["I_data"])
            sigma = _arr(res.get("err"))
            model = _arr(res["model_intensity"]) + session.model.compute_complex_background(q)
            n_params = 1
        elif tool == "carbon_fit":
            q, intensity = _arr(res.q), _arr(res.I_data)
            sigma, model = _arr(res.I_error), _arr(res.I_model)
            n_params = int(res.n_params)
        elif tool == "modeling":
            # The arrays the fit ran on (prepare_fit_arrays may have dropped
            # or merged points), else the session's data.
            if data is not None:
                q_all, I_all, s_all = _arr(data.q), _arr(data.intensity), _arr(data.error)
            else:
                q_all = np.asarray(session.q, dtype=float)
                I_all = np.asarray(session.intensity, dtype=float)
                s_all = (np.asarray(session.error, dtype=float)
                         if session.error is not None else None)
            mask = (q_all >= res.config.q_min) & (q_all <= res.config.q_max)
            q, intensity = q_all[mask], I_all[mask]
            sigma = s_all[mask] if s_all is not None else None
            model = _arr(res.model_I)
            n_params = max(1, int(np.count_nonzero(mask)) - int(res.dof))
        else:
            if data is None:
                return None
            q, intensity, sigma = _arr(data.q), _arr(data.intensity), _arr(data.error)
            if tool == "unified_fit":
                model = _arr(res.get("fit_intensity"))
                n_params = int(getattr(session.model, "n_fit_params", 0)
                               or res.get("n_params") or 1)
            elif tool == "simple_fits":
                model = _arr(res.get("I_model"))
                n_params = max(1, len(res.get("params") or {}))
            elif tool == "waxs_peakfit":
                model = _arr(res.get("I_model"))
                lo = session.fit_q_min if session.fit_q_min is not None else -np.inf
                hi = session.fit_q_max if session.fit_q_max is not None else np.inf
                window = (q >= lo) & (q <= hi)
                if model is not None and model.shape == q.shape:
                    q, intensity, model = q[window], intensity[window], model[window]
                    sigma = sigma[window] if sigma is not None else None
                n_params = max(1, int(q.size) - int(res.get("dof", q.size - 1)))
            else:
                return None
    except (KeyError, AttributeError, TypeError, ValueError):
        return None
    if model is None or q is None or model.shape != q.shape or intensity.shape != q.shape:
        return None
    if sigma is not None and sigma.shape != q.shape:
        sigma = None
    return {"q": q, "intensity": intensity, "model": model, "sigma": sigma,
            "n_params": int(n_params)}


def _no_curves(session_id: str) -> dict:
    return make_error(
        f"The last fit of session '{session_id}' did not leave arrays to compare.",
        suggestion="Run the fit again (run_fit).",
        code="NO_FIT_ARRAYS",
    )


def _chi2_pair(session) -> tuple:
    """(χ², reduced χ²) as the tool itself reported them."""
    res = session.last_fit_result
    if isinstance(res, dict):
        chi = res.get("chi_squared", res.get("chi2"))
        red = res.get("reduced_chi_squared", res.get("reduced_chi2"))
        if red is None and chi is not None and res.get("n_data"):
            red = float(chi) / float(res["n_data"])      # Sizes: target χ² = M
    else:
        chi = getattr(res, "chi_squared", None)
        red = getattr(res, "reduced_chi_squared", None)
    return chi, red


def get_chi_squared(session_id: str) -> dict:
    """χ² and reduced χ² of the last fit, as the session's tool reported them."""
    s, tool, err = _session_tool(session_id, need_fit=True)
    if err:
        return err
    chi, red = _chi2_pair(s)
    return {
        "model": tool,
        "chi_squared": _json_float(chi),
        "reduced_chi_squared": _json_float(red),
    }


def get_residuals(session_id: str) -> dict:
    """Normalised residuals of the last fit and their summary statistics.

    ``residuals`` are (I − model)/σ (or I − model when there is no σ) over
    the fitted Q range; ``rescaled_residual`` divides them by the robust
    scale of :func:`get_fit_quality`; ``frac_misfit_percent`` is (I − M)/I.
    """
    s, tool, err = _session_tool(session_id, need_fit=True)
    if err:
        return err
    c = fit_curves(s)
    if c is None:
        return _no_curves(session_id)
    q, intensity, model, sigma = c["q"], c["intensity"], c["model"], c["sigma"]
    resid = intensity - model
    normalised = sigma is not None and bool(np.any(sigma > 0))
    with np.errstate(divide="ignore", invalid="ignore"):
        norm_resid = np.where(sigma > 0, resid / sigma, np.nan) if normalised else resid
    metrics = fit_quality_metrics(q, intensity, model, sigma, n_params=c["n_params"])
    scale = metrics["robust_scale_s"] if metrics else None
    has_s = scale is not None and np.isfinite(scale) and scale > 0
    rescaled = norm_resid / scale if has_s else None
    with np.errstate(divide="ignore", invalid="ignore"):
        frac_pct = np.where(np.abs(intensity) > 0, resid / intensity * 100.0, np.nan)
    finite = norm_resid[np.isfinite(norm_resid)]
    max_pts = int(os.environ.get("PYIRENA_MAX_ARRAY_POINTS", 500))
    return {
        "model": tool,
        "q": _decimated(q, max_pts),
        "residuals": _decimated(norm_resid, max_pts),
        "rescaled_residual": None if rescaled is None else _decimated(rescaled, max_pts),
        "frac_misfit_percent": _decimated(frac_pct, max_pts),
        "summary": {
            "rms": float(np.sqrt(np.mean(finite ** 2))) if finite.size else None,
            "max_abs": float(np.max(np.abs(finite))) if finite.size else None,
            "mean": float(np.mean(finite)) if finite.size else None,
            "robust_scale_s": float(scale) if has_s else None,
        },
        "normalised": normalised,
    }


def get_fit_quality(session_id: str, n_bands: int = 4) -> dict:
    """Robust, σ-scale-independent fit-quality diagnostics of the last fit.

    Facts only, no verdict. Key fields: ``robust_scale_s`` (how many times the
    actual scatter exceeds the reported σ), ``realistic_reduced_chi2_floor``,
    ``max_abs_frac_misfit`` (+ ``q_at_max_frac_misfit``), ``n_outliers_3s``,
    ``longest_same_sign_run`` / ``sign_autocorr_lag1`` (systematic misfit), and
    ``bands`` (the same per Q band). Computed by ``core.fit_metrics`` from the
    data and model over the fitted range, the same for every model.
    """
    s, tool, err = _session_tool(session_id, need_fit=True)
    if err:
        return err
    c = fit_curves(s)
    if c is None:
        return _no_curves(session_id)
    metrics = fit_quality_metrics(c["q"], c["intensity"], c["model"], c["sigma"],
                                  n_params=c["n_params"], n_bands=int(n_bands))
    out = _serialize_quality(metrics, int(os.environ.get("PYIRENA_MAX_ARRAY_POINTS", 500)))
    if isinstance(out, dict):
        out["model"] = tool
    return out


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def _report_section(s, tool: str, metrics: Optional[dict]) -> tuple[str, Optional[dict]]:
    """``(build_report keyword, results dict)`` from each tool's core builder.

    The same ``result_to_report_dict`` the tool's panel uses, so the API's
    Markdown report and the GUI's *Copy results* cannot differ.
    """
    res = s.last_fit_result
    if tool == "sizes":
        from pyirena.api.control.sizes import _config_dict
        from pyirena.core.sizes import result_to_report_dict
        return "sizes_results", result_to_report_dict(
            res, _config_dict(s.model), fit_quality=metrics,
            cursor_q_range=(s.fit_q_min, s.fit_q_max))
    if tool == "simple_fits":
        from pyirena.core.simple_fits import result_to_report_dict
        return "simple_fit_results", result_to_report_dict(
            res, bool(getattr(s.model, "use_complex_bg", False)), fit_quality=metrics)
    if tool == "waxs_peakfit":
        from pyirena.core.waxs_peakfit import result_to_report_dict
        return "waxs_peakfit_results", result_to_report_dict(
            res.get("peaks") or [], res, peaks_std=res.get("peaks_std"),
            bg_shape=str(getattr(s.model, "bg_shape", "")),
            q_range=(s.fit_q_min, s.fit_q_max), fit_quality=metrics)
    if tool == "modeling":
        from pyirena.core.modeling import result_to_report_dict
        return "modeling_results", result_to_report_dict(res, fit_quality=metrics)
    if tool == "carbon_fit":
        from pyirena.core.carbon_fit import result_to_report_dict
        return "carbon_fit_results", result_to_report_dict(s.model, res)
    raise ValueError(tool)


def export_fit_report(session_id: str, format: str = "json") -> dict:
    """A report of the last fit, for any model.

    ``format="json"``: file, model, Q range, reduced χ², fit-quality scalars
    and the tool's own results reply. ``format="markdown"``: the same report
    as the GUI's *Copy results* and the Data Selector, built by the tool's
    core ``result_to_report_dict`` and ``core.reporting``.
    """
    s, tool, err = _session_tool(session_id, need_fit=True)
    if err:
        return err
    if format not in ("json", "markdown"):
        return make_error(f"Unknown format '{format}'.", suggestion="Use 'json' or 'markdown'.",
                          code="BAD_FORMAT")
    if tool == "unified_fit":
        from pyirena.api.control.unified_fit import export_unified_fit_report
        return export_unified_fit_report(session_id, format=format)

    chi, red = _chi2_pair(s)
    c = fit_curves(s)
    metrics = (fit_quality_metrics(c["q"], c["intensity"], c["model"], c["sigma"],
                                   n_params=c["n_params"]) if c is not None else None)
    quality = _quality_scalars(metrics)
    results = _tool_function(tool, "results")(session_id)

    if format == "json":
        import json
        report = {
            "file": s.file_path,
            "model": tool,
            "fit_q_min": s.fit_q_min,
            "fit_q_max": s.fit_q_max,
            "chi_squared": _json_float(chi),
            "reduced_chi_squared": _json_float(red),
            "quality": quality,
            "results": results,
        }
        return {"format": "json", "content": json.dumps(report, indent=2, default=str)}

    from pyirena.core.reporting import build_report
    section, report_dict = _report_section(s, tool, metrics)
    content = build_report(
        s.file_path or "results",
        data_info={"Q": s.q, "I": s.intensity, "I_error": s.error},
        **{section: report_dict},
    )
    return {"format": "markdown", "content": content}
