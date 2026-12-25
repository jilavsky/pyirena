"""Plain-text export of a Unified Fit model and its data.

Moved from ``pyirena.plotting.unified_plots`` in December 2026 (review
section F); ``pyirena.plotting.unified_plots`` still re-exports it.
"""

import logging

import numpy as np

log = logging.getLogger(__name__)


def export_fit_results(model, filename: str, include_levels: bool = True):
    """
    Export fit results to a text file.

    Args:
        model: UnifiedFitModel instance with fit results
        filename: Output file path
        include_levels: Include individual level contributions
    """
    # Å and cm⁻¹ go into this file, so the encoding cannot be left to the
    # platform default — that is cp1252 on Windows and raises.
    with open(filename, 'w', encoding='utf-8') as f:
        # Header
        f.write("=" * 70 + "\n")
        f.write("UNIFIED FIT MODEL - FIT RESULTS\n")
        f.write("=" * 70 + "\n\n")

        # Parameters
        f.write(model.get_parameter_summary())
        f.write("\n\n")

        # Data table
        f.write("=" * 70 + "\n")
        f.write("DATA TABLE\n")
        f.write("=" * 70 + "\n")

        # Column headers
        headers = ["Q (1/Å)", "I_data (cm⁻¹)", "I_model (cm⁻¹)", "Residual"]
        if model.error_data is not None:
            headers.insert(2, "Error (cm⁻¹)")

        if include_levels:
            for i in range(model.num_levels):
                headers.append(f"Level_{i+1}")

        # Write headers
        f.write("\t".join(headers) + "\n")

        # Write data
        for i in range(len(model.q_data)):
            row = [
                f"{model.q_data[i]:.6e}",
                f"{model.I_data[i]:.6e}",
            ]

            if model.error_data is not None:
                row.append(f"{model.error_data[i]:.6e}")

            row.extend([
                f"{model.fit_intensity[i]:.6e}",
                f"{model.I_data[i] - model.fit_intensity[i]:.6e}"
            ])

            if include_levels:
                prev_Rg = 0.0
                for j in range(model.num_levels):
                    level_I = model.calculate_level_intensity(
                        np.array([model.q_data[i]]), j, prev_Rg
                    )[0]
                    row.append(f"{level_I:.6e}")
                    prev_Rg = model.levels[j].Rg

            f.write("\t".join(row) + "\n")

    log.info(f"Results exported to {filename}")
