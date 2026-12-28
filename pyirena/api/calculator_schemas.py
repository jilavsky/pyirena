"""JSON schemas for pyirena.api.calculators in Anthropic tool-use format.

Mirrors pyirena/api/control/schemas.py, but kept as a separate registry:
calculators are stateless (no session_id) and are not part of the control
surface, so they must not inflate TOOL_SCHEMA_BY_NAME.

pyirena/mcp/dispatch.py merges this registry with the control one to expose
the "calculators" category over MCP.

Usage
-----
from pyirena.api.calculator_schemas import CALCULATOR_TOOL_SCHEMAS
# pass to client.messages.create(tools=CALCULATOR_TOOL_SCHEMAS, ...)
"""
from __future__ import annotations

from pyirena.api.calculators import COMPOSITION_MODES

_MODE_PROPERTY = {
    "type": "string",
    "enum": list(COMPOSITION_MODES),
    "description": (
        "How to read the formula. 'atomic_ratio' is standard chemical "
        "notation ('Ti2O3'). 'weight_fraction_elements' reads the numbers as "
        "weight fractions summing to 1 ('Au0.35Ag0.65'). "
        "'weight_fraction_compounds' takes space-separated 'formula:fraction' "
        "tokens ('Y2O3:0.10 ZrO2:0.90'). In the two weight-fraction modes the "
        "per-formula-unit quantities are basis-dependent; the SLDs and "
        "contrasts are still correct."
    ),
    "default": "atomic_ratio",
}

_ISOTOPES_PROPERTY_DESC = (
    "Optional isotope overrides as {element_symbol: mass_number_string}, "
    "e.g. {\"H\": \"2\"} for deuterium. Affects the molar mass and the "
    "neutron scattering length, not the electron count. Use lookup_element "
    "to see which isotopes have neutron data."
)


CALCULATOR_TOOL_SCHEMAS: list[dict] = [

    # -----------------------------------------------------------------------
    # Scattering contrast
    # -----------------------------------------------------------------------
    {
        "name": "calc_contrast",
        "description": (
            "Compute the X-ray and neutron scattering contrast between two "
            "compounds from their chemical formulas and mass densities. No "
            "dataset needed. The returned 'xray_contrast' is (delta-rho)^2 in "
            "10^20 cm^-4 — exactly the units and convention the 'contrast' "
            "parameter of a Sizes set_shape() or a Modeling population "
            "expects, so the result can be used directly in a fit. Leave one "
            "formula empty (or its density 0) to get the contrast against "
            "vacuum. Pass energy_keV to also get the anomalous "
            "(Chantler-corrected) contrast, absorption and transmission, "
            "which you need near an absorption edge where the free-electron "
            "approximation fails."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "formula_1": {
                    "type": "string",
                    "description": (
                        "Chemical formula of the first compound, e.g. 'TiO'. "
                        "Empty string means vacuum."
                    ),
                },
                "density_1": {
                    "type": "number",
                    "description": "Mass density of the first compound in g/cm^3.",
                },
                "formula_2": {
                    "type": "string",
                    "description": (
                        "Chemical formula of the second compound, e.g. "
                        "'Ti2O3'. Empty string means vacuum."
                    ),
                },
                "density_2": {
                    "type": "number",
                    "description": "Mass density of the second compound in g/cm^3.",
                },
                "name_1": {
                    "type": "string",
                    "description": "Optional display name for compound 1.",
                    "default": "",
                },
                "name_2": {
                    "type": "string",
                    "description": "Optional display name for compound 2.",
                    "default": "",
                },
                "mode": _MODE_PROPERTY,
                "isotopes_1": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "isotopes_2": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "energy_keV": {
                    "type": ["number", "null"],
                    "description": (
                        "X-ray energy in keV. Omit for the free-electron "
                        "approximation (fine away from edges); supply it for "
                        "anomalous contrast, absorption and transmission."
                    ),
                },
                "thickness_mm": {
                    "type": "number",
                    "description": (
                        "Sample thickness in mm, used only for the "
                        "transmission calculation."
                    ),
                    "default": 1.0,
                },
                "vol_frac_1": {
                    "type": "number",
                    "minimum": 0.0,
                    "maximum": 1.0,
                    "description": (
                        "Volume fraction of compound 1 in the sample, used "
                        "only to combine the two absorptions into "
                        "'transmission_sample'."
                    ),
                    "default": 0.01,
                },
            },
            "required": ["formula_1", "density_1", "formula_2", "density_2"],
        },
    },

    {
        "name": "calc_compound",
        "description": (
            "Compute the X-ray and neutron scattering length densities of a "
            "single compound from its chemical formula and mass density, plus "
            "molar mass, electron density and molar volume. Use this when you "
            "need one material's SLD rather than a contrast between two. "
            "SLDs are in 10^10 cm^-2. Pass energy_keV to add the anomalous "
            "SLD, the linear absorption coefficient and the transmission."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "formula": {
                    "type": "string",
                    "description": (
                        "Chemical formula, e.g. 'SiO2'. Empty string means "
                        "vacuum."
                    ),
                },
                "density": {
                    "type": "number",
                    "description": "Mass density in g/cm^3.",
                },
                "mode": _MODE_PROPERTY,
                "name": {
                    "type": "string",
                    "description": "Optional display name. Defaults to the formula.",
                    "default": "",
                },
                "isotopes": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "energy_keV": {
                    "type": ["number", "null"],
                    "description": (
                        "X-ray energy in keV. Omit for the free-electron "
                        "approximation; supply it for the anomalous SLD, "
                        "absorption and transmission."
                    ),
                },
                "thickness_mm": {
                    "type": "number",
                    "description": "Sample thickness in mm, for the transmission.",
                    "default": 1.0,
                },
            },
            "required": ["formula", "density"],
        },
    },

    {
        "name": "calc_contrast_energy_scan",
        "description": (
            "Scan the anomalous X-ray contrast, absorption and transmission "
            "between two compounds across an energy range. Use this to plan "
            "an anomalous SAXS experiment: it answers 'which energy maximises "
            "the contrast' and shows where an absorption edge sits. Returns "
            "the arrays plus a 'best' summary giving the energy of maximum "
            "absolute contrast — always check 'transmission_sample' there, "
            "since the highest contrast is often at an unusably absorbing "
            "energy. Also returns 'dose_per_fluence' (Gy per ph/mm^2 of the "
            "sample; ×1e12 gives Gy per 10^12 ph/mm^2), so you can see how the "
            "radiation dose changes with energy; for an actual exposure use "
            "calc_radiation_dose. Cost is linear in n_points; start with the "
            "default 200 over a wide range, then rescan a narrow range around "
            "the edge."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "formula_1": {
                    "type": "string",
                    "description": "Chemical formula of the first compound.",
                },
                "density_1": {
                    "type": "number",
                    "description": "Mass density of the first compound in g/cm^3.",
                },
                "formula_2": {
                    "type": "string",
                    "description": "Chemical formula of the second compound.",
                },
                "density_2": {
                    "type": "number",
                    "description": "Mass density of the second compound in g/cm^3.",
                },
                "e_start_keV": {
                    "type": "number",
                    "description": "Start of the energy range in keV.",
                },
                "e_end_keV": {
                    "type": "number",
                    "description": (
                        "End of the energy range in keV; must be greater than "
                        "e_start_keV."
                    ),
                },
                "n_points": {
                    "type": "integer",
                    "minimum": 2,
                    "maximum": 2000,
                    "description": "Number of energies to evaluate.",
                    "default": 200,
                },
                "name_1": {
                    "type": "string",
                    "description": "Optional display name for compound 1.",
                    "default": "",
                },
                "name_2": {
                    "type": "string",
                    "description": "Optional display name for compound 2.",
                    "default": "",
                },
                "mode": _MODE_PROPERTY,
                "isotopes_1": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "isotopes_2": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "thickness_mm": {
                    "type": "number",
                    "description": "Sample thickness in mm, for the transmission.",
                    "default": 1.0,
                },
                "vol_frac_1": {
                    "type": "number",
                    "minimum": 0.0,
                    "maximum": 1.0,
                    "description": (
                        "Volume fraction of compound 1, for the combined "
                        "sample transmission."
                    ),
                    "default": 0.01,
                },
                "max_points": {
                    "type": ["integer", "null"],
                    "description": (
                        "Decimation cap for the returned arrays (default 500). "
                        "The 'best' summary is computed before decimation, so "
                        "lowering this does not degrade it."
                    ),
                },
                "fluorescence_escape": {
                    "type": "boolean",
                    "description": (
                        "Subtract fluorescence escaping the sample from the "
                        "dose_per_fluence array (default true)."
                    ),
                    "default": True,
                },
            },
            "required": [
                "formula_1", "density_1", "formula_2", "density_2",
                "e_start_keV", "e_end_keV",
            ],
        },
    },

    # -----------------------------------------------------------------------
    # Radiation dose
    # -----------------------------------------------------------------------
    {
        "name": "calc_radiation_dose",
        "description": (
            "Estimate the radiation dose (Gy) an X-ray beam delivers to a sample, "
            "to check whether a SAXS/USAXS/WAXS exposure risks radiation damage "
            "and how long the sample can be exposed. Uses Möller et al. 2019 "
            "Eq. 10 with (1 − T) corrected by mu_en/mu_tot (scattered photons "
            "leave the sample): 'dose_Gy' is the headline, 'dose_upper_Gy' the "
            "literal Eq. 10 upper bound, 'energy_density_J_cm3' the energy per "
            "irradiated volume. "
            "Rules for advising the user: (1) This is a PHYSICAL dose, not a "
            "damage prediction. (2) Reference critical doses for proteins in "
            "solution at room temperature are about 0.3 kGy (RNase) to 7–10 kGy "
            "(BSA) (Möller et al. 2019 and the work it cites); other materials "
            "differ widely. (3) flux_ph_s and the beam size must come from the "
            "user or the beamline; never invent them. (4) If 'reported_as' is "
            "'upper_bound' (only dose_upper_Gy), give it as an upper bound and "
            "ask the user for the sample composition (formula) to tighten it. "
            "(5) If 'reported_as' is 'energy_per_volume' (no density), report "
            "energy_density_J_cm3 as is and ask for the density; dividing by "
            "the density in g/cm^3 gives kGy. Do NOT assume water density "
            "yourself. (6) Mention any 'warnings'. "
            "Two ways to describe the sample: calculated transmission (formula, "
            "density, thickness_mm; optionally formula_2/density_2/vol_frac_1 "
            "for particles in a solvent), or measured_transmission + thickness_mm "
            "with whatever is known (formula and/or density optional)."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "energy_keV": {
                    "type": "number",
                    "description": "Photon energy in keV.",
                },
                "flux_ph_s": {
                    "type": "number",
                    "description": (
                        "Photon flux on the sample in ph/s (ph/s/mm^2 when "
                        "flux_is_per_mm2 is true). Required: ask the user, never "
                        "guess."
                    ),
                },
                "beam_width_mm": {
                    "type": ["number", "null"],
                    "description": (
                        "Illuminated beam width on the sample in mm. For a "
                        "Gaussian beam use 1.065·FWHM; the dose is then the peak "
                        "dose."
                    ),
                },
                "beam_height_mm": {
                    "type": ["number", "null"],
                    "description": "Illuminated beam height on the sample in mm.",
                },
                "beam_area_mm2": {
                    "type": ["number", "null"],
                    "description": "Illuminated area in mm^2, instead of width × height.",
                },
                "flux_is_per_mm2": {
                    "type": "boolean",
                    "description": (
                        "True if flux_ph_s is a flux density in ph/s/mm^2; then "
                        "no beam size is needed."
                    ),
                    "default": False,
                },
                "exposure_s": {
                    "type": "number",
                    "description": "Total exposure time in s.",
                    "default": 1.0,
                },
                "dose_limit_Gy": {
                    "type": ["number", "null"],
                    "description": (
                        "Optional dose limit in Gy; adds 'time_to_limit_s', the "
                        "exposure that reaches it (frames = this / frame time)."
                    ),
                },
                "formula": {
                    "type": "string",
                    "description": (
                        "Chemical formula of the sample (compound 1), e.g. "
                        "'C5H8N1O2' or 'SiO2'. Empty if unknown."
                    ),
                    "default": "",
                },
                "density": {
                    "type": ["number", "null"],
                    "description": "Mass density of compound 1 in g/cm^3.",
                },
                "mode": _MODE_PROPERTY,
                "isotopes": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "thickness_mm": {
                    "type": "number",
                    "description": "Sample thickness (beam path length) in mm.",
                },
                "formula_2": {
                    "type": "string",
                    "description": (
                        "Optional second compound (solvent or matrix), e.g. 'H2O'. "
                        "Needs density_2 and vol_frac_1."
                    ),
                    "default": "",
                },
                "density_2": {
                    "type": ["number", "null"],
                    "description": "Mass density of compound 2 in g/cm^3.",
                },
                "isotopes_2": {
                    "type": ["object", "null"],
                    "description": _ISOTOPES_PROPERTY_DESC,
                },
                "vol_frac_1": {
                    "type": ["number", "null"],
                    "minimum": 0.0,
                    "maximum": 1.0,
                    "description": (
                        "Volume fraction of compound 1 in compound 2. Required "
                        "with formula_2."
                    ),
                },
                "measured_transmission": {
                    "type": ["number", "null"],
                    "description": (
                        "Measured sample transmission (0-1]. When given, the mass "
                        "in the beam comes from the measurement, which is right "
                        "for powders; formula and density become optional."
                    ),
                },
                "fluorescence_escape": {
                    "type": "boolean",
                    "description": (
                        "Subtract the fluorescence that escapes the sample "
                        "(default true). Matters only for heavy elements above "
                        "an absorption edge (e.g. ZrO2 at 21 keV); "
                        "'fluorescence_escape_share' reports how much."
                    ),
                    "default": True,
                },
            },
            "required": ["energy_keV", "flux_ph_s", "thickness_mm"],
        },
    },

    {
        "name": "lookup_element",
        "description": (
            "Look up an element's atomic number, atomic mass, neutron "
            "coherent scattering length b_c (in fm) and the list of isotopes "
            "that have neutron data. Use it to sanity-check a formula, or to "
            "find the isotope label to pass in an isotopes override for a "
            "neutron contrast-variation calculation."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "symbol": {
                    "type": "string",
                    "description": (
                        "Element symbol with a capitalised first letter, "
                        "e.g. 'Ti'."
                    ),
                },
            },
            "required": ["symbol"],
        },
    },

    {
        "name": "list_compound_library",
        "description": (
            "List the compounds the user has saved in their Scattering "
            "Contrast compound library. Read-only. Use it to reuse a "
            "material the user already defined in the GUI instead of asking "
            "them for the formula and density again. The library starts "
            "empty, so an empty list is normal."
        ),
        "input_schema": {"type": "object", "properties": {}, "required": []},
    },

    {
        "name": "load_compound",
        "description": (
            "Load one saved compound definition from the user's Scattering "
            "Contrast library. Read-only — saving and deleting are not "
            "exposed. The returned formula_str, density, composition_mode and "
            "isotope_overrides can be passed straight into calc_compound or "
            "calc_contrast."
        ),
        "input_schema": {
            "type": "object",
            "properties": {
                "name": {
                    "type": "string",
                    "description": (
                        "Compound name as returned by list_compound_library."
                    ),
                },
            },
            "required": ["name"],
        },
    },
]

# Convenience: look up a schema by name
CALCULATOR_SCHEMA_BY_NAME: dict[str, dict] = {
    t["name"]: t for t in CALCULATOR_TOOL_SCHEMAS
}
