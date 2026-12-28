"""Model-data templates: a Q grid to calculate a model on, with no measurement.

This is pyIrena's version of the Irena "model input" option. Igor Irena tools
let the user make a Q scale (Qmin to Qmax, number of points, linear or log
spacing) with intensity set to 1, so a theoretical system — for example
"3 vol% of 50 nm Au particles in water" — can be calculated on absolute scale
when planning an experiment, before any data exist.

pyIrena puts that template into an ordinary NXcanSAS file (see
:mod:`pyirena.io.model_data`), so every tool can open it and save its model
there like any other dataset. A slit-smeared template carries the slit length
as ``dQl``, and every tool then slit-smears its model exactly as it does for
measured USAXS data.

The intensity of the template is a placeholder of 1 cm⁻¹, and the
uncertainty is a fixed fraction of it. Neither is a measurement: fitting a
template is meaningless; calculate the model with your parameters instead.

Units: Q and slit length in 1/Å, intensity in 1/cm.

numpy only — no h5py, no Qt.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = [
    "DEFAULT_SLIT_LENGTH",
    "GEOMETRIES",
    "MODEL_DATA_ERROR_FRACTION",
    "MODEL_DATA_INTENSITY",
    "SPACINGS",
    "ModelDataSpec",
]

#: How the Q points are spaced between q_min and q_max.
SPACINGS: tuple[str, ...] = ("log", "linear")

#: Which files to make: pinhole only, slit smeared only, or one of each.
GEOMETRIES: tuple[str, ...] = ("pinhole", "slit", "both")

#: Slit length offered for slit-smeared templates, 1/Å: a common APS USAXS
#: value. The real one depends on geometry and energy — a measured file's dQl
#: is better when there is one. ModelDataSpec itself defaults to 0 (pinhole).
DEFAULT_SLIT_LENGTH = 0.03

#: Placeholder intensity of a template, in 1/cm (Irena uses 1 as well).
MODEL_DATA_INTENSITY = 1.0

#: Template uncertainty as a fraction of the intensity. It is written so that
#: readers do not try to estimate σ from a flat line; it means nothing.
MODEL_DATA_ERROR_FRACTION = 0.05

#: Upper limit on points, to catch a typo (3e6 for 300) before it writes a
#: very large file. Far above any real SAS curve.
_MAX_POINTS = 100_000


@dataclass
class ModelDataSpec:
    """The Q grid and geometry of one model-data template.

    Attributes:
        q_min: Lowest Q, 1/Å. Must be > 0 for log spacing.
        q_max: Highest Q, 1/Å. Must be > q_min.
        n_points: Number of Q points, at least 2.
        spacing: ``"log"`` (geometric, the usual choice for SAS) or
            ``"linear"``.
        slit_length: Slit (half-)length in 1/Å, the NXcanSAS ``dQl``.
            0 means pinhole data; > 0 makes the template slit smeared.
    """

    q_min: float = 1e-4
    q_max: float = 1.0
    n_points: int = 300
    spacing: str = "log"
    slit_length: float = 0.0

    # -- checks -------------------------------------------------------------

    def validate(self) -> None:
        """Raise ``ValueError`` with a user-readable message if the spec is unusable."""
        for name in ("q_min", "q_max", "slit_length"):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be a finite number (got {value}).")
        if self.spacing not in SPACINGS:
            raise ValueError(
                f"spacing must be one of {', '.join(SPACINGS)} (got '{self.spacing}')."
            )
        if self.q_min <= 0:
            raise ValueError(f"Qmin must be greater than 0 (got {self.q_min:g} 1/Å).")
        if self.q_max <= self.q_min:
            raise ValueError(
                f"Qmax ({self.q_max:g} 1/Å) must be greater than Qmin ({self.q_min:g} 1/Å)."
            )
        if not 2 <= self.n_points <= _MAX_POINTS:
            raise ValueError(
                f"Number of points must be between 2 and {_MAX_POINTS} (got {self.n_points})."
            )
        if self.slit_length < 0:
            raise ValueError(
                f"Slit length must be 0 (pinhole) or positive (got {self.slit_length:g} 1/Å)."
            )

    @property
    def is_slit_smeared(self) -> bool:
        """True when the template carries a slit length (``dQl`` > 0)."""
        return self.slit_length > 0

    # -- arrays -------------------------------------------------------------

    def q_grid(self) -> np.ndarray:
        """Q points in 1/Å, strictly increasing, end points included."""
        self.validate()
        if self.spacing == "log":
            q = np.geomspace(self.q_min, self.q_max, self.n_points)
        else:
            q = np.linspace(self.q_min, self.q_max, self.n_points)
        # geomspace/linspace hit the end points only to rounding; make them exact.
        q[0], q[-1] = self.q_min, self.q_max
        return q

    def intensity(self) -> np.ndarray:
        """Placeholder intensity, :data:`MODEL_DATA_INTENSITY` 1/cm at every Q."""
        return np.full(self.n_points, MODEL_DATA_INTENSITY, dtype=float)

    def uncertainty(self) -> np.ndarray:
        """Placeholder σ, :data:`MODEL_DATA_ERROR_FRACTION` × intensity."""
        return self.intensity() * MODEL_DATA_ERROR_FRACTION

    def describe(self) -> str:
        """One line for a file title, a note or a status message."""
        text = (f"{self.n_points} {self.spacing} points, "
                f"Q {self.q_min:g}–{self.q_max:g} 1/Å")
        if self.is_slit_smeared:
            text += f", slit smeared (slit length {self.slit_length:g} 1/Å)"
        else:
            text += ", pinhole"
        return text

    # -- serialisation ------------------------------------------------------

    def to_dict(self) -> dict[str, Any]:
        """Plain JSON-safe dict of every field."""
        return {
            "q_min": float(self.q_min),
            "q_max": float(self.q_max),
            "n_points": int(self.n_points),
            "spacing": str(self.spacing),
            "slit_length": float(self.slit_length),
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any] | None) -> ModelDataSpec:
        """Build from a dict; every missing or unreadable field takes its default.

        Unknown keys are ignored, so a newer dict still loads here. The result
        is not validated — call :meth:`validate` before using it.
        """
        d = d or {}
        default = cls()

        def _num(key, kind):
            try:
                return kind(d.get(key, getattr(default, key)))
            except (TypeError, ValueError):
                return getattr(default, key)

        spacing = str(d.get("spacing", default.spacing)).lower()
        return cls(
            q_min=_num("q_min", float),
            q_max=_num("q_max", float),
            n_points=_num("n_points", int),
            spacing=spacing if spacing in SPACINGS else default.spacing,
            slit_length=_num("slit_length", float),
        )
