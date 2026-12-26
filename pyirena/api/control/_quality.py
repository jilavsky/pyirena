"""Fit-quality serialisation shared by the control tools.

``fit_quality_metrics`` (core) returns numpy arrays and NaNs; these helpers
turn it into JSON-safe dicts. Used by the shared ``get_fit_quality`` /
``get_residuals`` / ``export_fit_report`` (``api/control/common.py``) and by
``run_unified_fit``, which embeds the scalar subset in its reply.
"""
from __future__ import annotations

from typing import Optional

import numpy as np

from pyirena.api._json import decimate_for_json as _decimated


def _quality_scalars(metrics: Optional[dict]) -> dict:
    """The decision-relevant scalar subset, JSON-safe, for embedding in run_fit.

    Returns an empty dict if metrics could not be computed. None values are kept
    (they carry meaning: e.g. robust_scale_s is None when sigma is unavailable).
    """
    if not metrics:
        return {}

    def _f(x):
        return float(x) if x is not None and np.isfinite(x) else None

    return {
        "sigma_available":              bool(metrics["sigma_available"]),
        "robust_scale_s":               _f(metrics["robust_scale_s"]),
        "realistic_reduced_chi2_floor": _f(metrics["realistic_reduced_chi2_floor"]),
        "max_abs_frac_misfit":          _f(metrics["max_abs_frac_misfit"]),
        "q_at_max_frac_misfit":         _f(metrics["q_at_max_frac_misfit"]),
        "median_frac_uncertainty":      _f(metrics["median_frac_uncertainty"]),
        "n_outliers_3s":                metrics["n_outliers_3s"],
        "longest_same_sign_run":        int(metrics["longest_same_sign_run"]),
        "sign_autocorr_lag1":           _f(metrics["sign_autocorr_lag1"]),
    }


def _serialize_quality(metrics: Optional[dict], max_pts: int) -> Optional[dict]:
    """Convert a fit_quality_metrics dict to a fully JSON-serialisable form.

    Arrays are decimated to max_pts (NaN/inf -> None). Scalar None values are
    preserved. Returns None if metrics is None.
    """
    if metrics is None:
        return None

    def _f(x):
        return float(x) if x is not None and np.isfinite(x) else None

    def _arr(a):
        return None if a is None else _decimated(np.asarray(a, dtype=float), max_pts)

    bands = [
        {
            "q_lo":                float(b["q_lo"]),
            "q_hi":                float(b["q_hi"]),
            "n":                   int(b["n"]),
            "reduced_chi2":        _f(b["reduced_chi2"]),
            "robust_scale_s":      _f(b["robust_scale_s"]),
            "max_abs_frac_misfit": _f(b["max_abs_frac_misfit"]),
        }
        for b in metrics["bands"]
    ]

    return {
        "sigma_available":              bool(metrics["sigma_available"]),
        "n_valid":                      int(metrics["n_valid"]),
        "n_params":                     int(metrics["n_params"]),
        "dof":                          metrics["dof"],
        # per-point arrays (aligned to q_valid)
        "q":                            _arr(metrics["q_valid"]),
        "norm_residual":                _arr(metrics["norm_residual"]),
        "frac_residual":                _arr(metrics["frac_residual"]),
        "frac_uncertainty":             _arr(metrics["frac_uncertainty"]),
        # global scalars
        "reduced_chi2":                 _f(metrics["reduced_chi2"]),
        "robust_scale_s":               _f(metrics["robust_scale_s"]),
        "sigma_misscale_factor":        _f(metrics["sigma_misscale_factor"]),
        "realistic_reduced_chi2_floor": _f(metrics["realistic_reduced_chi2_floor"]),
        "median_frac_uncertainty":      _f(metrics["median_frac_uncertainty"]),
        "max_abs_frac_misfit":          _f(metrics["max_abs_frac_misfit"]),
        "q_at_max_frac_misfit":         _f(metrics["q_at_max_frac_misfit"]),
        "n_outliers_3s":                metrics["n_outliers_3s"],
        "frac_outliers_3s":             _f(metrics["frac_outliers_3s"]),
        # structure scalars
        "longest_same_sign_run":        int(metrics["longest_same_sign_run"]),
        "sign_autocorr_lag1":           _f(metrics["sign_autocorr_lag1"]),
        # per-band
        "n_bands_used":                 int(metrics["n_bands_used"]),
        "bands":                        bands,
    }
