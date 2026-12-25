"""
Headless matplotlib plots for the Unified Fit model.

The analysis helpers that used to live here moved to
:mod:`pyirena.core.unified_utils` and the text export to
:mod:`pyirena.io.unified_text_export`; they are re-exported below so existing
scripts keep working.
"""

import logging
from typing import Optional

import numpy as np

from pyirena.core.unified_utils import (  # noqa: F401  (re-exported)
    apply_parameters_from_dict,
    calculate_size_distribution_moments,
    estimate_initial_parameters,
)
from pyirena.io.unified_text_export import export_fit_results  # noqa: F401

log = logging.getLogger(__name__)

try:
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False
    log.debug("matplotlib not available; Unified Fit plotting functions disabled.")


def plot_fit_results(model, show_residuals: bool = True,
                     log_scale: bool = True,
                     save_path: Optional[str] = None):
    """
    Plot the fit results with data, model, and individual levels.

    Args:
        model: UnifiedFitModel instance with fit results
        show_residuals: Show residuals subplot
        log_scale: Use log-log scale
        save_path: Path to save the figure (if None, display only)
    """
    if not HAS_MATPLOTLIB:
        log.warning("matplotlib not available; cannot plot.")
        return

    if model.q_data is None or model.fit_intensity is None:
        log.warning("No fit data available. Run fit() first.")
        return

    # Create figure
    if show_residuals:
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8),
                                        gridspec_kw={'height_ratios': [3, 1]})
    else:
        fig, ax1 = plt.subplots(1, 1, figsize=(10, 6))

    # Plot data with error bars
    if model.error_data is not None:
        ax1.errorbar(model.q_data, model.I_data, yerr=model.error_data,
                    fmt='o', markersize=4, capsize=2, alpha=0.6,
                    label='Data', color='blue')
    else:
        ax1.plot(model.q_data, model.I_data, 'o', markersize=4,
                alpha=0.6, label='Data', color='blue')

    # Plot total fit
    ax1.plot(model.q_data, model.fit_intensity, '-', linewidth=2,
            label='Total Fit', color='red')

    # Plot individual levels
    colors = ['green', 'orange', 'purple', 'brown', 'pink']
    prev_Rg = 0.0
    for i in range(model.num_levels):
        level_intensity = model.calculate_level_intensity(model.q_data, i, prev_Rg)
        level_intensity += model.background / model.num_levels  # Distribute background
        ax1.plot(model.q_data, level_intensity, '--', linewidth=1.5,
                label=f'Level {i+1}', color=colors[i % len(colors)], alpha=0.7)
        prev_Rg = model.levels[i].Rg

    # Formatting
    if log_scale:
        ax1.set_xscale('log')
        ax1.set_yscale('log')

    ax1.set_xlabel('Q (Å⁻¹)', fontsize=12)
    ax1.set_ylabel('Intensity (cm⁻¹)', fontsize=12)
    ax1.set_title('Unified Fit Results', fontsize=14, fontweight='bold')
    ax1.legend(loc='best', fontsize=10)
    ax1.grid(True, alpha=0.3)

    # Plot residuals: display rescaled residuals (r' = r/s) by default
    # which are more robust when σ are mis-scaled. Set _USE_RESCALED=False to revert.
    if show_residuals:
        _USE_RESCALED = True
        residuals = model.I_data - model.fit_intensity
        if model.error_data is not None:
            norm_residuals = residuals / model.error_data
        else:
            norm_residuals = residuals

        if _USE_RESCALED:
            # Rescale by robust MAD-based noise floor (shared helper, same as GUI)
            from pyirena.core.fit_metrics import rescale_residuals
            plot_residuals, _s = rescale_residuals(norm_residuals)
            ylabel = 'Rescaled Residuals r\' = r/σ(robust)'
        else:
            plot_residuals = norm_residuals
            ylabel = 'Normalized Residuals' if model.error_data is not None else 'Residuals (cm⁻¹)'

        ax2.plot(model.q_data, plot_residuals, 'o', markersize=3, color='black')
        ax2.axhline(0, color='red', linestyle='--', linewidth=1)
        ax2.set_xlabel('Q (Å⁻¹)', fontsize=12)
        ax2.set_ylabel(ylabel, fontsize=12)
        ax2.grid(True, alpha=0.3)

        if log_scale:
            ax2.set_xscale('log')

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        log.info(f"Figure saved to {save_path}")

    plt.show()


def plot_guinier_analysis(model, level_idx: int = 0):
    """
    Plot Guinier analysis (ln(I) vs Q²) for a specific level.

    Args:
        model: UnifiedFitModel instance
        level_idx: Level index to analyze
    """
    if not HAS_MATPLOTLIB:
        log.warning("matplotlib not available; cannot plot.")
        return

    if model.q_data is None:
        log.warning("No data available.")
        return

    level = model.levels[level_idx]

    # Calculate Guinier region (typically Rg*Q < 1.3)
    q_max_guinier = 1.3 / level.Rg
    mask = model.q_data < q_max_guinier

    fig, ax = plt.subplots(figsize=(8, 6))

    # Plot ln(I) vs Q²
    q_squared = model.q_data[mask] ** 2
    ln_I = np.log(model.I_data[mask])

    ax.plot(q_squared, ln_I, 'o', markersize=6, label='Data')

    # Plot model
    model_intensity = model.calculate_level_intensity(model.q_data[mask], level_idx)
    ln_I_model = np.log(model_intensity + model.background)
    ax.plot(q_squared, ln_I_model, '-', linewidth=2, color='red', label='Model')

    # Theoretical Guinier line
    guinier_theory = np.log(level.G) - q_squared * level.Rg ** 2 / 3.0
    ax.plot(q_squared, guinier_theory, '--', linewidth=1.5,
            color='green', label=f'Guinier: Rg={level.Rg:.2f} Å')

    ax.set_xlabel('Q² (Å⁻²)', fontsize=12)
    ax.set_ylabel('ln(I)', fontsize=12)
    ax.set_title(f'Guinier Analysis - Level {level_idx + 1}', fontsize=14, fontweight='bold')
    ax.legend(loc='best')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.show()


def plot_porod_analysis(model, level_idx: int = 0):
    """
    Plot Porod analysis (I*Q⁴ vs Q) for a specific level.

    Args:
        model: UnifiedFitModel instance
        level_idx: Level index to analyze
    """
    if not HAS_MATPLOTLIB:
        log.warning("matplotlib not available; cannot plot.")
        return

    if model.q_data is None:
        log.warning("No data available.")
        return

    level = model.levels[level_idx]

    fig, ax = plt.subplots(figsize=(8, 6))

    # Calculate I*Q⁴ (Porod representation)
    I_Q4_data = model.I_data * model.q_data ** 4
    I_Q4_model = model.fit_intensity * model.q_data ** 4

    ax.plot(model.q_data, I_Q4_data, 'o', markersize=4, alpha=0.6, label='Data')
    ax.plot(model.q_data, I_Q4_model, '-', linewidth=2, color='red', label='Model')

    # If P ≈ 4, show Porod plateau
    if abs(level.P - 4.0) < 0.1:
        ax.axhline(level.B, color='green', linestyle='--', linewidth=1.5,
                  label=f'Porod B={level.B:.4e}')

    ax.set_xlabel('Q (Å⁻¹)', fontsize=12)
    ax.set_ylabel('I·Q⁴ (cm⁻¹·Å⁴)', fontsize=12)
    ax.set_title(f'Porod Analysis - Level {level_idx + 1}', fontsize=14, fontweight='bold')
    ax.set_xscale('log')
    ax.legend(loc='best')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.show()
