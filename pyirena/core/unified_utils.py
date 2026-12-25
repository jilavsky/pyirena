"""Analysis helpers for the Unified Fit model (no plotting, no file I/O).

Moved from ``pyirena.plotting.unified_plots`` in December 2026 (review
section F): they do not plot, and core code should not have to import the
plotting package to reach them. ``pyirena.plotting.unified_plots`` still
re-exports them.
"""

from typing import Dict

import numpy as np


def calculate_size_distribution_moments(model, level_idx: int = 0) -> Dict[str, float]:
    """
    Calculate size distribution moments from Unified fit parameters.

    For spherical particles:
        R_avg = Rg * sqrt(5/3)
        Volume = 4/3 * π * R_avg³
        Surface = 4 * π * R_avg²

    Args:
        level_idx: Level index to analyze

    Returns:
        Dictionary with size parameters
    """
    level = model.levels[level_idx]

    # Average radius assuming spherical particles
    R_avg = level.Rg * np.sqrt(5.0 / 3.0)

    # Volume and surface
    volume = (4.0 / 3.0) * np.pi * R_avg ** 3
    surface = 4.0 * np.pi * R_avg ** 2

    # Number density (if G is available and assuming two-phase system)
    # G ≈ N * V² * Δρ² (for dilute systems)
    # This requires contrast information which we don't have, so it's qualitative

    return {
        'Rg': level.Rg,
        'R_avg_sphere': R_avg,
        'volume_sphere': volume,
        'surface_sphere': surface,
        'G': level.G,
        'B': level.B,
        'P': level.P
    }


def estimate_initial_parameters(q: np.ndarray, intensity: np.ndarray,
                               num_levels: int = 1) -> Dict:
    """
    Estimate initial parameters from data for fitting.

    Args:
        q: Scattering vector
        intensity: Measured intensity
        num_levels: Number of levels to estimate

    Returns:
        Dictionary with estimated parameters
    """
    params = {'levels': []}

    # Find low-Q and high-Q regions
    low_q_idx = np.argmin(q)
    high_q_idx = np.argmax(q)

    # Estimate background from high-Q plateau
    high_q_region = intensity[high_q_idx - 5:high_q_idx + 1]
    background = np.median(high_q_region)

    params['background'] = max(background, 0.0)

    # For single level
    if num_levels == 1:
        # Estimate G from low-Q intensity
        G = intensity[low_q_idx]

        # Estimate Rg from Guinier region
        # Try to find where ln(I) vs Q² is linear
        mask = (q < 0.1) & (intensity > background * 2)
        if np.sum(mask) > 3:
            q_guinier = q[mask]
            I_guinier = intensity[mask]

            # Fit ln(I) = ln(G) - q²Rg²/3
            ln_I = np.log(I_guinier)
            q_squared = q_guinier ** 2

            # Linear regression
            coeffs = np.polyfit(q_squared, ln_I, 1)
            Rg = np.sqrt(-3.0 * coeffs[0]) if coeffs[0] < 0 else 10.0
        else:
            Rg = 10.0

        # Estimate B from high-Q power law
        high_q_mask = q > 0.1
        if np.sum(high_q_mask) > 3:
            q_high = q[high_q_mask]
            I_high = intensity[high_q_mask] - background

            # Fit log(I) = log(B) - P*log(Q)
            log_I = np.log(I_high + 1e-10)
            log_q = np.log(q_high)

            coeffs = np.polyfit(log_q, log_I, 1)
            P = -coeffs[0]
            B = np.exp(coeffs[1])
        else:
            P = 4.0
            B = 1e-4

        params['levels'].append({
            'Rg': Rg,
            'G': G,
            'P': P,
            'B': B,
            'RgCO': 0.0,
            'ETA': Rg,
            'PACK': 0.0
        })

    return params


def apply_parameters_from_dict(model, params_dict: Dict):
    """
    Apply parameters from a dictionary to a model.

    Args:
        model: UnifiedFitModel instance
        params_dict: Dictionary with parameters (from estimate_initial_parameters)
    """
    if 'background' in params_dict:
        model.background = params_dict['background']

    if 'levels' in params_dict:
        for i, level_params in enumerate(params_dict['levels']):
            if i < len(model.levels):
                for key, value in level_params.items():
                    if hasattr(model.levels[i], key):
                        setattr(model.levels[i], key, value)
