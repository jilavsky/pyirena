"""
Scattering Contrast Calculator — core engine.

Computes X-ray and neutron scattering length densities (SLDs) and contrast
for two user-defined compounds.  No GUI/IO dependencies.

Physics:
  X-ray SLD (free electron):
      rho = (density * N_A / M_mol) * Z_total * r_e     [cm⁻²]
  X-ray SLD (anomalous, Chantler tables via xraydb):
      rho_anom = (density * N_A / M_mol) * f1_total * r_e
      f1_total = Σ n_i * f1_chantler(element_i, E_eV)   (includes Z)
  Neutron SLD:
      rho_n = B_total / V_molecule
      B_total = Σ n_i * b_c_i * 1e-13  [cm]   (b_c in fm from periodictable)
      V_molecule = M_mol / (density * N_A)      [cm³/molecule]

Units returned:
  SLD in 10¹⁰ cm⁻²   (common SAXS/SANS convention)
  SLD per gram in 10¹⁰ cm/g
  contrast (Δρ)² in 10²⁰ cm⁻⁴
  mu (linear absorption) in cm⁻¹
  transmission dimensionless [0, 1]

Energy absorption (for the radiation dose, see core/radiation_dose.py):
  mu_en/rho = Σ w_i [ mu_photo,i/rho + mu_incoh,i/rho · f_KN(E) ]   (Elam tables)
  f_KN = mean Klein–Nishina energy-transfer fraction to the Compton electron.
  Matches NIST mu_en/rho for water within ~1 % from 8 to 80 keV.  The
  transmission above stays Chantler; only the ratio mu_en/mu_tot (both Elam)
  is used for the dose, so it is self-consistent.
"""

from __future__ import annotations

import functools
import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

log = logging.getLogger(__name__)

# Physical constants
_R_E = 2.8179403227e-13   # classical electron radius [cm]
_N_A = 6.02214076e23      # Avogadro's number [mol⁻¹]
_FM_TO_CM = 1.0e-13       # 1 fm = 1e-13 cm


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class CompoundProperties:
    """All computed properties for one compound (or vacuum)."""
    name: str = ""
    formula_str: str = ""
    composition_mode: str = "atomic_ratio"
    density: float = 0.0          # g/cm³

    # Molecular / formula-unit properties
    mol_weight: float = 0.0       # g/mol (per formula unit)
    weight_1mol: float = 0.0      # g per molecule/formula-unit
    n_mol_per_cm3: float = 0.0    # formula-units / cm³
    n_electrons_per_mol: float = 0.0   # electrons per formula-unit
    n_electrons_per_cm3: float = 0.0   # electrons / cm³
    volume_1mol: float = 0.0      # cm³ per formula-unit

    # X-ray (free electron approximation)
    xray_sld: float = 0.0         # 10¹⁰ cm⁻²
    xray_sld_per_gram: float = 0.0  # 10¹⁰ cm/g

    # Neutron
    neutron_total_b: float = 0.0  # cm per formula-unit
    neutron_sld: float = 0.0      # 10¹⁰ cm⁻²
    neutron_sld_per_gram: float = 0.0  # 10¹⁰ cm/g

    # Parsed element counts (stored for anomalous calculations)
    _element_counts: Dict[str, float] = field(default_factory=dict, repr=False)
    _isotope_overrides: Dict[str, str] = field(default_factory=dict, repr=False)


@dataclass
class AnomalousResult:
    """Anomalous X-ray results at a single energy for one compound."""
    energy_keV: float = 0.0
    xray_sld_anom: float = 0.0   # 10¹⁰ cm⁻²  (Chantler-corrected)
    mu_linear: float = 0.0       # cm⁻¹
    transmission: float = 1.0    # dimensionless
    # Energy absorption (Elam + Klein–Nishina), for the radiation dose.
    # NaN when the energy is outside the Elam tables (0.1–800 keV).
    mu_en: float = 0.0           # cm⁻¹, energy-absorption coefficient
    mu_tot_elam: float = 0.0     # cm⁻¹, Elam total attenuation (for μ_en/μ_tot)


@dataclass
class ContrastResult:
    """Contrast between two compounds."""
    xray_contrast: float = 0.0       # 10²⁰ cm⁻⁴ (free electron)
    neutron_contrast: float = 0.0    # 10²⁰ cm⁻⁴
    ratio_xn: float = float('nan')   # X-ray / neutron contrast ratio
    # Anomalous (filled by compute_contrast_anomalous)
    xray_sld_anom_1: float = 0.0     # comp1 anomalous SLD
    xray_sld_anom_2: float = 0.0     # comp2 anomalous SLD
    xray_contrast_anom: float = 0.0  # 10²⁰ cm⁻⁴ (Chantler-corrected)
    mu_1: float = 0.0                # comp1 linear absorption [cm⁻¹]
    mu_2: float = 0.0                # comp2 linear absorption [cm⁻¹]
    transmission_1: float = 1.0      # comp1 transmission
    transmission_2: float = 1.0      # comp2 transmission
    transmission_sample: float = 1.0 # combined sample transmission
    # Energy absorption (Elam + Klein–Nishina), for the radiation dose
    mu_en_1: float = 0.0             # comp1 energy-absorption coefficient [cm⁻¹]
    mu_en_2: float = 0.0             # comp2 energy-absorption coefficient [cm⁻¹]
    mu_en_sample: float = 0.0        # volume-fraction weighted [cm⁻¹]
    mu_tot_elam_sample: float = 0.0  # Elam total, volume-fraction weighted [cm⁻¹]


# Vacuum singleton (all zeros)
VACUUM = CompoundProperties(name="vacuum", formula_str="vacuum",
                             composition_mode="atomic_ratio", density=0.0)


# ---------------------------------------------------------------------------
# Formula parsing helpers
# ---------------------------------------------------------------------------

def get_isotopes_for_element(element_symbol: str) -> List[Tuple[str, float]]:
    """
    Return list of (label, b_c_fm) for all isotopes of an element that have
    neutron scattering data.  First entry is 'natural'.
    """
    import periodictable as pt
    try:
        el = pt.elements.symbol(element_symbol)
    except Exception:
        return []
    result = []
    # Natural
    if el.neutron is not None and el.neutron.b_c is not None:
        result.append(('natural', el.neutron.b_c))
    # Specific isotopes
    for iso in el:
        try:
            if iso.neutron is not None and iso.neutron.b_c is not None:
                result.append((str(iso.isotope), iso.neutron.b_c))
        except Exception:
            log.debug("Skipping isotope %s (no neutron data)", iso, exc_info=True)
    return result


def parse_formula(formula_str: str, mode: str = "atomic_ratio") -> Dict[str, float]:
    """
    Parse a compound formula string into a dict {element_symbol: molar_count}.

    Parameters
    ----------
    formula_str : str
        The compound specification.
        - atomic_ratio: standard formula, e.g. 'H2O', 'Fe3O4', 'SiO2'
        - weight_fraction_elements: numbers are weight fractions of elements,
          e.g. 'Au0.35Ag0.65'  (35 wt% Au, 65 wt% Ag)
        - weight_fraction_compounds: space-separated 'formula:frac' tokens,
          e.g. 'Y2O3:0.10 ZrO2:0.90'  (10 wt% Y2O3, 90 wt% ZrO2)
          Fractions can also be in percent, e.g. 'Y2O3:10% ZrO2:90%'

    mode : str
        One of 'atomic_ratio', 'weight_fraction_elements',
        'weight_fraction_compounds'.

    Returns
    -------
    dict[str, float]
        Molar counts per formula unit (may be un-normalized).

    Raises
    ------
    ValueError
        If the formula cannot be parsed or weights don't sum to ~1.
    """
    import periodictable as pt

    formula_str = formula_str.strip()
    if not formula_str:
        raise ValueError("Formula string is empty.")

    if mode == "atomic_ratio":
        try:
            f = pt.formula(formula_str)
        except Exception as e:
            raise ValueError(f"Cannot parse formula '{formula_str}': {e}") from e
        return {str(el): float(cnt) for el, cnt in f.atoms.items()}

    elif mode == "weight_fraction_elements":
        # Numbers in the formula are weight fractions, not atom counts.
        # Parse the raw formula to get the "atoms" dict, then convert.
        try:
            f = pt.formula(formula_str)
        except Exception as e:
            raise ValueError(f"Cannot parse formula '{formula_str}': {e}") from e
        raw = {str(el): float(cnt) for el, cnt in f.atoms.items()}
        # Validate that fractions sum to ~1
        total = sum(raw.values())
        if not (0.99 <= total <= 1.01):
            raise ValueError(
                f"Weight fractions sum to {total:.4f}, expected ~1.0. "
                "Use values that sum to 1 (e.g. 'Au0.35Ag0.65')."
            )
        # Convert wt_frac → molar count: n_i = wt_frac_i / M_i
        element_counts: Dict[str, float] = {}
        for sym, wf in raw.items():
            try:
                M_i = pt.elements.symbol(sym).mass
            except Exception as exc:
                raise ValueError(f"Unknown element '{sym}'.") from exc
            element_counts[sym] = wf / M_i
        return element_counts

    elif mode == "weight_fraction_compounds":
        return _parse_weight_fraction_compounds(formula_str)

    else:
        raise ValueError(f"Unknown composition mode: '{mode}'")


def _parse_weight_fraction_compounds(formula_str: str) -> Dict[str, float]:
    """
    Parse 'Compound1:frac1 Compound2:frac2 ...' into element molar counts.

    Fractions can be decimals (0.10) or percentages (10%).
    """
    import periodictable as pt

    tokens = formula_str.split()
    if not tokens:
        raise ValueError("No compound:fraction tokens found.")

    element_counts: Dict[str, float] = {}
    total_frac = 0.0

    for token in tokens:
        token = token.strip()
        if not token:
            continue
        # Split at last ':' to handle formulas like 'Ca3(PO4)2:0.5'
        if ':' not in token:
            raise ValueError(
                f"Token '{token}' missing ':fraction'. "
                "Expected format: 'formula:fraction', e.g. 'Y2O3:0.10 ZrO2:0.90'"
            )
        colon_idx = token.rfind(':')
        comp_str = token[:colon_idx].strip()
        frac_str = token[colon_idx + 1:].strip()

        # Parse fraction (accept 0.10 or 10%)
        frac_str = frac_str.rstrip('%').strip()
        try:
            frac = float(frac_str)
        except ValueError as exc:
            raise ValueError(
                f"Cannot parse fraction '{frac_str}' in token '{token}'.") from exc
        if frac_str.endswith('%') or (frac > 1.0 and not token.endswith('%')):
            # If fraction looks like a percent value (>1), convert
            if frac > 1.0:
                frac = frac / 100.0
        # Re-check after potential %-normalization
        # (if user wrote '10%' we already stripped %, so frac=10 → 0.10)
        # Actually we need to re-check the original frac_str before stripping
        orig_frac_str = token[colon_idx + 1:].strip()
        if '%' in orig_frac_str:
            frac = float(orig_frac_str.rstrip('%')) / 100.0

        total_frac += frac

        # Parse compound formula
        try:
            f = pt.formula(comp_str)
        except Exception as e:
            raise ValueError(f"Cannot parse compound formula '{comp_str}': {e}") from e

        M_compound = f.mass  # g/mol of this compound

        # Contribution: frac [g compound / g total] / M_compound [g/mol]
        # = moles of compound per gram of mixture
        moles_per_gram = frac / M_compound
        for el, cnt in f.atoms.items():
            sym = str(el)
            element_counts[sym] = element_counts.get(sym, 0.0) + cnt * moles_per_gram

    # Validate total fraction
    if not (0.98 <= total_frac <= 1.02):
        raise ValueError(
            f"Weight fractions sum to {total_frac:.4f}, expected ~1.0."
        )

    return element_counts


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------

def compute_compound(
    formula_str: str,
    density: float,
    mode: str = "atomic_ratio",
    isotope_overrides: Optional[Dict[str, str]] = None,
    name: str = "",
) -> CompoundProperties:
    """
    Compute all scattering properties for one compound.

    Parameters
    ----------
    formula_str : str   Chemical formula / composition string.
    density : float     Density in g/cm³.
    mode : str          'atomic_ratio', 'weight_fraction_elements', or
                        'weight_fraction_compounds'.
    isotope_overrides : dict, optional
        Map element symbol → isotope mass number string, e.g. {'H': '2'}.
        Used only for neutron b_c lookup.
    name : str          Optional display name for the compound.

    Returns
    -------
    CompoundProperties
    """

    if isotope_overrides is None:
        isotope_overrides = {}
    density = float(density)
    if not np.isfinite(density) or density < 0:
        # NaN used to fall through every "density > 0" test and return
        # all-zero SLDs as if it were a valid answer.
        raise ValueError(f"Density must be a finite, non-negative number (got {density}).")

    element_counts = parse_formula(formula_str, mode)

    # --- Molecular weight ---
    # Use isotope mass if an override is specified (e.g. H→2 means use D mass).
    M_mol = 0.0
    n_electrons_per_mol = 0.0
    for sym, cnt in element_counts.items():
        atom = _resolve_atom(sym)        # isotope keys keep the isotope's mass
        if sym in isotope_overrides:
            mass_i = _isotope(atom, sym, isotope_overrides[sym]).mass
        else:
            mass_i = atom.mass
        M_mol += cnt * mass_i
        n_electrons_per_mol += cnt * atom.number   # Z = number of electrons

    if M_mol <= 0:
        raise ValueError("Computed molecular weight is zero — check formula.")

    weight_1mol = M_mol / _N_A                    # g per formula-unit
    n_mol_per_cm3 = density * _N_A / M_mol if density > 0 else 0.0
    n_electrons_per_cm3 = n_electrons_per_mol * n_mol_per_cm3
    volume_1mol = 1.0 / n_mol_per_cm3 if n_mol_per_cm3 > 0 else 0.0

    # --- X-ray SLD (free electron approximation) ---
    xray_sld_cm2 = n_electrons_per_cm3 * _R_E        # [cm⁻²]
    xray_sld = xray_sld_cm2 / 1e10                   # [10¹⁰ cm⁻²]
    xray_sld_per_gram = xray_sld / density if density > 0 else 0.0

    # --- Neutron SLD ---
    neutron_total_b_fm = 0.0
    for sym, cnt in element_counts.items():
        bc = _get_neutron_b_c(sym, isotope_overrides)
        if bc is not None:
            neutron_total_b_fm += cnt * bc
        else:
            log.warning("Element '%s' has no coherent neutron scattering length; "
                        "its contribution to the neutron SLD is OMITTED", sym)

    neutron_total_b_cm = neutron_total_b_fm * _FM_TO_CM   # [cm per formula-unit]
    neutron_sld_cm2 = neutron_total_b_cm / volume_1mol if volume_1mol > 0 else 0.0
    neutron_sld = neutron_sld_cm2 / 1e10                  # [10¹⁰ cm⁻²]
    neutron_sld_per_gram = neutron_sld / density if density > 0 else 0.0

    return CompoundProperties(
        name=name or formula_str,
        formula_str=formula_str,
        composition_mode=mode,
        density=density,
        mol_weight=M_mol,
        weight_1mol=weight_1mol,
        n_mol_per_cm3=n_mol_per_cm3,
        n_electrons_per_mol=n_electrons_per_mol,
        n_electrons_per_cm3=n_electrons_per_cm3,
        volume_1mol=volume_1mol,
        xray_sld=xray_sld,
        xray_sld_per_gram=xray_sld_per_gram,
        neutron_total_b=neutron_total_b_cm,
        neutron_sld=neutron_sld,
        neutron_sld_per_gram=neutron_sld_per_gram,
        _element_counts=element_counts,
        _isotope_overrides=isotope_overrides,
    )


def _resolve_atom(symbol: str):
    """The periodictable atom an element-count key names, or ValueError.

    Keys come from ``str(atom)`` of a parsed formula: ``'Fe'`` for an
    element, ``'D'``/``'T'`` for hydrogen isotopes, ``'13-C'`` for other
    isotopes. The isotope object carries the isotope's mass and neutron
    scattering length; its ``.element`` is the parent element.
    """
    import periodictable as pt
    try:
        return pt.elements.symbol(symbol)
    except ValueError:
        pass
    mass_no, sep, elem = symbol.partition('-')
    if sep and mass_no.isdigit():
        try:
            return pt.elements.symbol(elem)[int(mass_no)]
        except (ValueError, KeyError) as exc:
            raise ValueError(f"Unknown isotope '{symbol}'.") from exc
    raise ValueError(f"Unknown element symbol '{symbol}'.")


def _parent_element(symbol: str):
    """The chemical element of a key — D and T are hydrogen, 13-C is carbon."""
    atom = _resolve_atom(symbol)
    return getattr(atom, 'element', atom)


def _xray_symbol(symbol: str) -> str:
    """Symbol for X-ray table lookups (xraydb knows elements, not isotopes).

    X-ray scattering and photo-absorption come from the electrons, so an
    isotope uses its parent element's tables. Deuterium used to be dropped
    from the anomalous SLD and the absorption with only a log line.
    """
    return _parent_element(symbol).symbol


def _chantler_range_eV(xsym: str) -> Tuple[float, float]:
    """Energy span [eV] of the Chantler tables for an element, or ValueError."""
    import xraydb
    try:
        e = np.asarray(xraydb.chantler_energies(xsym), dtype=float)
    except Exception as exc:
        raise ValueError(
            f"Element '{xsym}' has no Chantler X-ray table (xraydb covers "
            f"Z = 1–92); anomalous SLD and absorption cannot be computed.") from exc
    return float(e.min()), float(e.max())


def _check_energies_eV(xsym: str, energies_eV) -> None:
    """Raise unless every energy lies inside the element's Chantler table.

    Outside the table xraydb either raises an unhelpful error (low end) or
    silently returns the last tabulated value (high end).
    """
    e = np.atleast_1d(np.asarray(energies_eV, dtype=float))
    if not np.all(np.isfinite(e)):
        raise ValueError("X-ray energy must be finite.")
    lo, hi = _chantler_range_eV(xsym)
    bad = (e < lo) | (e > hi)
    if np.any(bad):
        raise ValueError(
            f"Energy {e[bad][0] / 1000.0:.6g} keV is outside the Chantler table "
            f"for {xsym} ({lo / 1000.0:.4g}–{hi / 1000.0:.6g} keV).")


#: Energy span of the Elam tables [eV]; xraydb warns, rather than raises, outside it.
_ELAM_RANGE_EV = (100.0, 800.0e3)


def _check_elam_energies_eV(energies_eV) -> None:
    """Raise unless every energy lies inside the Elam tables (0.1–800 keV)."""
    e = np.atleast_1d(np.asarray(energies_eV, dtype=float))
    if not np.all(np.isfinite(e)):
        raise ValueError("X-ray energy must be finite.")
    lo, hi = _ELAM_RANGE_EV
    bad = (e < lo) | (e > hi)
    if np.any(bad):
        raise ValueError(
            f"Energy {e[bad][0] / 1000.0:.6g} keV is outside the Elam tables "
            f"({lo / 1000.0:g}–{hi / 1000.0:g} keV); the energy-absorption "
            f"coefficient cannot be computed.")


def _weight_fraction(comp: CompoundProperties, sym: str, cnt: float) -> float:
    """Weight fraction of element key ``sym`` in ``comp``; isotopes use their own mass."""
    M_i = _resolve_atom(sym).mass
    if sym in comp._isotope_overrides:
        M_i = _isotope(_resolve_atom(sym), sym, comp._isotope_overrides[sym]).mass
    return cnt * M_i / comp.mol_weight


def compute_mu_energy_absorption(comp: CompoundProperties, energy_keV):
    """Linear energy-absorption and Elam total attenuation coefficients.

    μ_en/ρ = Σ wᵢ [μ_photo,i/ρ + μ_incoh,i/ρ · f_KN(E)], with Elam
    photoabsorption and incoherent tables (xraydb) and the Klein–Nishina mean
    energy-transfer fraction f_KN. This matches NIST μ_en/ρ for water within
    ~1 % from 8 to 80 keV; Chantler photoabsorption alone is 4–5 % low.
    Fluorescence is counted as absorbed. Weight fractions are computed as in
    :func:`compute_anomalous` (isotopes use the parent element's X-ray tables
    and their own mass).

    μ_tot is from the same Elam tables (photo + coherent + incoherent), so the
    ratio μ_en/μ_tot used for the dose is self-consistent. The Chantler
    absorption and transmission reported elsewhere are unchanged.

    Args:
        comp: Pre-computed compound (needs ``_element_counts``).
        energy_keV: X-ray energy [keV], scalar or array.

    Returns:
        ``(mu_en_linear, mu_tot_elam_linear)`` in cm⁻¹ — floats for a scalar
        energy, arrays otherwise. Zeros for vacuum or zero density.

    Raises:
        ValueError: Energy outside 0.1–800 keV, or an element the tables do
            not cover.
    """
    import xraydb

    from pyirena.core.radiation_dose import klein_nishina_energy_transfer_fraction

    E_keV = np.asarray(energy_keV, dtype=float)
    scalar = E_keV.ndim == 0
    e_eV = np.atleast_1d(E_keV) * 1000.0
    _check_elam_energies_eV(e_eV)

    mu_en = np.zeros(e_eV.shape)
    mu_tot = np.zeros(e_eV.shape)
    if comp._element_counts and comp.density > 0 and comp.mol_weight > 0:
        f_kn = klein_nishina_energy_transfer_fraction(e_eV / 1000.0)
        for sym, cnt in comp._element_counts.items():
            xsym = _xray_symbol(sym)
            try:
                photo = np.asarray(xraydb.mu_elam(xsym, e_eV, kind='photo'), dtype=float)
                incoh = np.asarray(xraydb.mu_elam(xsym, e_eV, kind='incoh'), dtype=float)
                coh = np.asarray(xraydb.mu_elam(xsym, e_eV, kind='coh'), dtype=float)
            except Exception as exc:
                raise ValueError(
                    f"Element '{xsym}' has no Elam X-ray table; the energy-absorption "
                    f"coefficient cannot be computed.") from exc
            rho_w = comp.density * _weight_fraction(comp, sym, cnt)
            mu_en += rho_w * (photo + incoh * f_kn)
            mu_tot += rho_w * (photo + coh + incoh)
    if scalar:
        return float(mu_en[0]), float(mu_tot[0])
    return mu_en.reshape(E_keV.shape), mu_tot.reshape(E_keV.shape)


def _isotope(el, element_symbol: str, iso_str):
    """The isotope a user override names, or ValueError.

    An override is an explicit choice (H→2 for deuterium); an isotope that
    cannot be found must not quietly become the natural element, which
    changes the molecular weight and, for neutrons, the sign of b_c.
    """
    try:
        return el[int(iso_str)]
    except (ValueError, KeyError, TypeError) as exc:
        raise ValueError(
            f"Isotope override {element_symbol}→{iso_str!r} is not a known "
            f"isotope of {element_symbol}.") from exc


def _get_neutron_b_c(element_symbol: str,
                     isotope_overrides: Dict[str, str]) -> Optional[float]:
    """Return coherent neutron scattering length b_c in fm for an element."""
    el = _resolve_atom(element_symbol)
    if element_symbol in isotope_overrides:
        iso = _isotope(el, element_symbol, isotope_overrides[element_symbol])
        b_c = getattr(getattr(iso, 'neutron', None), 'b_c', None)
        if b_c is None:
            # Falling back to the natural element here would silently swap,
            # e.g., D (+6.67 fm) for H (−3.74 fm) and flip the contrast.
            raise ValueError(
                f"No coherent neutron scattering length is tabulated for "
                f"{element_symbol}-{isotope_overrides[element_symbol]}.")
        return b_c
    # Natural element
    if el.neutron is not None and el.neutron.b_c is not None:
        return el.neutron.b_c
    return None


# ---------------------------------------------------------------------------
# Contrast calculation
# ---------------------------------------------------------------------------

def compute_contrast(
    comp1: CompoundProperties,
    comp2: CompoundProperties,
) -> ContrastResult:
    """
    Compute free-electron X-ray and neutron contrast between two compounds.

    Returns ContrastResult (anomalous fields left at 0.0 — call
    compute_contrast_anomalous to fill them).
    """
    drho_xray = comp1.xray_sld - comp2.xray_sld       # 10¹⁰ cm⁻²
    drho_neut = comp1.neutron_sld - comp2.neutron_sld  # 10¹⁰ cm⁻²

    xray_contrast = drho_xray ** 2    # 10²⁰ cm⁻⁴
    neut_contrast = drho_neut ** 2    # 10²⁰ cm⁻⁴

    if neut_contrast > 0:
        ratio = xray_contrast / neut_contrast
    else:
        ratio = float('nan')

    return ContrastResult(
        xray_contrast=xray_contrast,
        neutron_contrast=neut_contrast,
        ratio_xn=ratio,
    )


# ---------------------------------------------------------------------------
# Anomalous X-ray calculations
# ---------------------------------------------------------------------------

def compute_anomalous(
    comp: CompoundProperties,
    energy_keV: float,
    thickness_mm: float = 1.0,
) -> AnomalousResult:
    """
    Compute anomalous X-ray SLD and linear absorption at one energy.

    Parameters
    ----------
    comp : CompoundProperties   Pre-computed compound (needs _element_counts).
    energy_keV : float          X-ray energy in keV.
    thickness_mm : float        Sample thickness in mm (for transmission).

    Returns
    -------
    AnomalousResult
    """
    import xraydb

    energy_eV = float(energy_keV) * 1000.0
    element_counts = comp._element_counts
    if not np.isfinite(energy_eV):
        raise ValueError("X-ray energy must be finite.")

    if not element_counts or comp.density <= 0 or comp.mol_weight <= 0:
        return AnomalousResult(energy_keV=energy_keV)

    # Anomalous SLD: sum count_i * (Z_i + f1_i) and linear absorption
    # mu = density * Σ(w_i * mu_mass_i).  Isotopes use their parent element's
    # X-ray tables and their own mass (weight fraction).  An element or an
    # energy the tables do not cover raises: omitting a contribution, as this
    # used to, returned a plausible but wrong SLD and transmission.
    f1_total = 0.0
    mu_linear = 0.0
    for sym, cnt in element_counts.items():
        xsym = _xray_symbol(sym)
        _check_energies_eV(xsym, energy_eV)
        z = xraydb.atomic_number(xsym)
        f1_total += cnt * (z + float(xraydb.f1_chantler(xsym, energy_eV)))
        mu_mass = float(xraydb.mu_chantler(xsym, energy_eV))   # [cm²/g]
        w_i = _weight_fraction(comp, sym, cnt)   # weight fraction of element i
        mu_linear += comp.density * w_i * mu_mass   # [cm⁻¹]

    n_mol_per_cm3 = comp.density * _N_A / comp.mol_weight
    xray_sld_anom_cm2 = n_mol_per_cm3 * f1_total * _R_E   # [cm⁻²]
    xray_sld_anom = xray_sld_anom_cm2 / 1e10               # [10¹⁰ cm⁻²]

    thickness_cm = thickness_mm / 10.0
    transmission = float(np.exp(-mu_linear * thickness_cm))

    # Energy absorption for the dose. Chantler reaches below the Elam tables
    # (0.1 keV); there the SLD and transmission are still valid, so μ_en is
    # NaN ("not available") rather than an error for the whole calculation.
    lo, hi = _ELAM_RANGE_EV
    if lo <= energy_eV <= hi:
        mu_en, mu_tot_elam = compute_mu_energy_absorption(comp, energy_keV)
    else:
        log.info("Energy %.4g keV outside the Elam tables; mu_en not computed",
                 energy_keV)
        mu_en = mu_tot_elam = float('nan')

    return AnomalousResult(
        energy_keV=energy_keV,
        xray_sld_anom=xray_sld_anom,
        mu_linear=mu_linear,
        transmission=transmission,
        mu_en=mu_en,
        mu_tot_elam=mu_tot_elam,
    )


def compute_contrast_anomalous(
    comp1: CompoundProperties,
    comp2: CompoundProperties,
    energy_keV: float,
    thickness_mm: float = 1.0,
    vol_frac_comp1: float = 0.01,
) -> ContrastResult:
    """
    Compute full contrast including anomalous X-ray correction.

    Parameters
    ----------
    comp1, comp2 : CompoundProperties
    energy_keV : float   X-ray energy in keV.
    thickness_mm : float Sample thickness in mm.
    vol_frac_comp1 : float  Volume fraction of comp1 in sample (for combined T).

    Returns
    -------
    ContrastResult with all fields populated.
    """
    base = compute_contrast(comp1, comp2)

    anom1 = compute_anomalous(comp1, energy_keV, thickness_mm)
    anom2 = compute_anomalous(comp2, energy_keV, thickness_mm)

    drho_anom = anom1.xray_sld_anom - anom2.xray_sld_anom
    xray_contrast_anom = drho_anom ** 2

    # Combined sample transmission: T_sample = T1^vf * T2^(1-vf)
    # (assuming Beer-Lambert law for mixed phases)
    vf2 = 1.0 - vol_frac_comp1
    if anom1.mu_linear > 0 or anom2.mu_linear > 0:
        mu_combined = (vol_frac_comp1 * anom1.mu_linear +
                       vf2 * anom2.mu_linear)
        t_cm = thickness_mm / 10.0
        transmission_sample = float(np.exp(-mu_combined * t_cm))
    else:
        transmission_sample = 1.0

    base.xray_sld_anom_1 = anom1.xray_sld_anom
    base.xray_sld_anom_2 = anom2.xray_sld_anom
    base.xray_contrast_anom = xray_contrast_anom
    base.mu_1 = anom1.mu_linear
    base.mu_2 = anom2.mu_linear
    base.transmission_1 = anom1.transmission
    base.transmission_2 = anom2.transmission
    base.transmission_sample = transmission_sample
    # Same mixing rule as the transmission: linear coefficients add by volume.
    base.mu_en_1 = anom1.mu_en
    base.mu_en_2 = anom2.mu_en
    base.mu_en_sample = vol_frac_comp1 * anom1.mu_en + vf2 * anom2.mu_en
    base.mu_tot_elam_sample = (vol_frac_comp1 * anom1.mu_tot_elam
                               + vf2 * anom2.mu_tot_elam)

    return base


# ---------------------------------------------------------------------------
# Fluorescence escape and absorbed share (for the radiation dose)
# ---------------------------------------------------------------------------

#: Fluorescence lines below this energy [eV] are left out (counted as
#: absorbed): they are reabsorbed within micrometres and lie below the Elam
#: tables used for their attenuation.
_MIN_LINE_EV = 100.0


@functools.lru_cache(maxsize=None)
def _shell_lines(xsym: str):
    """Shells of an element for the fluorescence correction, from xraydb.

    Returns a tuple of ``(edge_eV, jump_ratio, fluorescence_yield,
    line_energies_eV, line_weights)`` sorted by decreasing edge energy. The
    line weights are each line's share of its shell's emission (intensities
    normalised over all lines of the shell, so dropped low-energy lines just
    count as absorbed).
    """
    import xraydb
    shells = []
    for name, edge in xraydb.xray_edges(xsym).items():
        jump = float(edge.jump_ratio or 0.0)
        if jump <= 1.0:
            continue          # takes no share of the photoabsorption
        fyield = float(edge.fyield or 0.0)
        energies = np.zeros(0)
        weights = np.zeros(0)
        if fyield > 0:
            lines = xraydb.xray_lines(xsym, initial_level=name)
            if lines:
                en = np.array([ln.energy for ln in lines.values()], dtype=float)
                inten = np.array([ln.intensity for ln in lines.values()], dtype=float)
                if inten.sum() > 0:
                    keep = en >= _MIN_LINE_EV
                    energies, weights = en[keep], inten[keep] / inten.sum()
        shells.append((float(edge.energy), jump, fyield, energies, weights))
    shells.sort(key=lambda sh: -sh[0])
    return tuple(shells)


def fluorescence_emission(comp: CompoundProperties, energy_keV):
    """Fluorescence emitted by a compound, as attenuation-like coefficients.

    For every emission line l: ``c_l(E) = Σ ρ wᵢ τᵢ(E) p_s(E) ω_s I_l E_l / E``
    [cm⁻¹], the rate at which absorbed beam energy is re-emitted in that line,
    in the same units as μ_en. τᵢ is the Elam photoabsorption of element i;
    the share p_s of it taken by shell s follows from the edge jump ratios,
    outermost-last (the standard jump-ratio approximation); ω_s is the
    fluorescence yield. Cascades (the L vacancy left after a K line) and
    Coster–Kronig transitions are ignored. With every line escaping, μ_en − Σc
    reproduces NIST μ_en/ρ within 1.4 % for Fe and Cu and 2–4 % for Zr and
    Pb below their K edges (7.5 % for Pb at 100 keV, above its K edge).

    Args:
        comp: Compound (zero density or vacuum gives no lines).
        energy_keV: Energy [keV], scalar or 1-D array, inside 0.1–800 keV.

    Returns:
        ``(coef, line_keV)``: coef of shape (n_lines, n_E) [cm⁻¹], line_keV of
        shape (n_lines,).
    """
    import xraydb

    e_eV = np.atleast_1d(np.asarray(energy_keV, dtype=float)) * 1000.0
    _check_elam_energies_eV(e_eV)
    coefs: List[np.ndarray] = []
    line_keV: List[float] = []
    if not comp._element_counts or comp.density <= 0 or comp.mol_weight <= 0:
        return np.zeros((0, e_eV.size)), np.zeros(0)
    for sym, cnt in comp._element_counts.items():
        xsym = _xray_symbol(sym)
        tau = np.asarray(xraydb.mu_elam(xsym, e_eV, kind='photo'), dtype=float)
        rho_tau = comp.density * _weight_fraction(comp, sym, cnt) * tau
        remaining = np.ones_like(e_eV)
        for edge_eV, jump, fyield, energies, weights in _shell_lines(xsym):
            above = e_eV > edge_eV
            share = np.where(above, remaining * (1.0 - 1.0 / jump), 0.0)
            remaining = np.where(above, remaining / jump, remaining)
            if fyield <= 0 or energies.size == 0 or not above.any():
                continue
            for E_l, w_l in zip(energies, weights, strict=True):
                coefs.append(rho_tau * share * fyield * w_l * E_l / e_eV)
                line_keV.append(E_l / 1000.0)
    if not coefs:
        return np.zeros((0, e_eV.size)), np.zeros(0)
    return np.vstack(coefs), np.asarray(line_keV)


def compute_absorbed_share(
    phases,
    energy_keV,
    optical_depth_in=None,
    fluorescence_escape: bool = True,
):
    """Absorbed share of the attenuation μ_en/μ_tot for a sample.

    Args:
        phases: ``[(compound, volume_fraction), ...]``; densities and linear
            coefficients add by volume fraction. Compounds evaluated at
            ρ = 1 give the same share (it does not depend on density).
        energy_keV: Energy [keV], scalar or 1-D array.
        optical_depth_in: Beam optical depth through the sample, μd = −ln T
            (same shape as the energy), needed for the escape correction.
        fluorescence_escape: Subtract the fluorescence that escapes through
            the sample faces (:func:`radiation_dose.slab_escape_probability`).

    Returns:
        ``(share, escape_share)``. ``share`` = (μ_en − μ_esc)/μ_tot;
        ``escape_share`` = μ_esc/μ_en, or None when not corrected. Both are
        NaN (arrays) or None (scalars) outside the Elam tables (0.1–800 keV)
        or for a sample with no material.
    """
    from pyirena.core.radiation_dose import slab_escape_probability

    E = np.asarray(energy_keV, dtype=float)
    scalar = E.ndim == 0
    E1 = np.atleast_1d(E)
    share = np.full(E1.shape, np.nan)
    esc_share = np.full(E1.shape, np.nan)
    lo, hi = _ELAM_RANGE_EV
    ok = np.isfinite(E1) & (E1 * 1000.0 >= lo) & (E1 * 1000.0 <= hi)
    phases = [(c, float(vf)) for c, vf in phases if vf > 0 and c.density > 0
              and c._element_counts]
    correct = fluorescence_escape and optical_depth_in is not None
    if ok.any() and phases:
        Ek = E1[ok]
        mu_en = np.zeros(Ek.shape)
        mu_tot = np.zeros(Ek.shape)
        for comp, vf in phases:
            en, tot = compute_mu_energy_absorption(comp, Ek)
            mu_en += vf * en
            mu_tot += vf * tot
        mu_esc = np.zeros(Ek.shape)
        if correct:
            tau_in = np.broadcast_to(np.atleast_1d(
                np.asarray(optical_depth_in, dtype=float)), E1.shape)[ok]
            for comp, vf in phases:
                coef, line_keV = fluorescence_emission(comp, Ek)
                if line_keV.size == 0:
                    continue
                mu_f = np.zeros(line_keV.shape)            # sample attenuation at the lines
                for c2, vf2 in phases:
                    mu_f += vf2 * compute_mu_energy_absorption(c2, line_keV)[1]
                with np.errstate(divide='ignore', invalid='ignore'):
                    tau_f = tau_in[None, :] * mu_f[:, None] / mu_tot[None, :]
                p_esc = slab_escape_probability(tau_in[None, :], tau_f)
                mu_esc += vf * (coef * p_esc).sum(axis=0)
        with np.errstate(divide='ignore', invalid='ignore'):
            share[ok] = np.where(mu_tot > 0, (mu_en - mu_esc) / mu_tot, np.nan)
            esc_share[ok] = np.where(mu_en > 0, mu_esc / mu_en, np.nan)
    if scalar:
        s0, e0 = float(share[0]), float(esc_share[0])
        return ((s0 if np.isfinite(s0) else None),
                (e0 if (correct and np.isfinite(e0)) else None))
    return share, (esc_share if correct else None)


def compute_sample_dose(
    comp1: CompoundProperties,
    comp2: CompoundProperties,
    energy_keV: float,
    thickness_mm: float,
    vol_frac_comp1: float,
    *,
    flux_ph_s: float,
    area_mm2: Optional[float],
    exposure_s: float = 1.0,
    flux_is_per_mm2: bool = False,
    measured_transmission: Optional[float] = None,
    dose_limit_Gy: Optional[float] = None,
    fluorescence_escape: bool = True,
):
    """Radiation dose for a two-phase sample (compound 1 in compound 2).

    Builds the inputs of :mod:`pyirena.core.radiation_dose` from the compounds,
    with the same mixing rule as :func:`compute_contrast_anomalous`: density and
    linear coefficients add by volume fraction. Set compound 2 to
    :data:`VACUUM` and ``vol_frac_comp1=1`` for a single material.

    Calculated transmission (``measured_transmission=None``)::

        T = exp(−μ_chantler · d),  mass per area = ρ_mix · d,
        absorbed share = (μ_en − μ_esc) / μ_tot  (Elam, volume weighted)

    Measured transmission: :func:`radiation_dose.dose_from_measurement` with
    ρ_mix, μ_chantler/ρ_mix and the absorbed share from the composition; the
    mass per area is then −ln T_meas / (μ/ρ), independent of packing. If both
    compounds are vacuum, the result is the energy per volume only.

    Args:
        comp1, comp2: Compounds (either may be :data:`VACUUM`).
        energy_keV: X-ray energy [keV].
        thickness_mm: Sample thickness [mm].
        vol_frac_comp1: Volume fraction of compound 1.
        flux_ph_s: Flux on the sample [ph/s] (or [ph/s/mm²]).
        area_mm2: Illuminated area [mm²]; ignored when ``flux_is_per_mm2``.
        exposure_s: Exposure time [s].
        flux_is_per_mm2: The flux is per mm² of beam.
        measured_transmission: Measured sample transmission, or None to
            calculate it.
        dose_limit_Gy: Optional dose limit for ``time_to_limit_s``.
        fluorescence_escape: Subtract fluorescence escaping through the
            sample faces (default). False counts all fluorescence as absorbed.

    Returns:
        :class:`pyirena.core.radiation_dose.DoseResult`.
    """
    from pyirena.core import radiation_dose as rd

    vf1 = float(vol_frac_comp1)
    vf2 = 1.0 - vf1
    rho = vf1 * comp1.density + vf2 * comp2.density
    a1 = compute_anomalous(comp1, energy_keV, thickness_mm)
    a2 = compute_anomalous(comp2, energy_keV, thickness_mm)
    mu = vf1 * a1.mu_linear + vf2 * a2.mu_linear              # Chantler [cm⁻¹]
    d_cm = float(thickness_mm) * 0.1
    phases = [(comp1, vf1), (comp2, vf2)]

    # Beam optical depth for the escape correction: measured when available.
    T_meas = measured_transmission
    if T_meas is not None and 0.0 < float(T_meas) < 1.0:
        tau_in = -float(np.log(float(T_meas)))
    else:
        tau_in = mu * d_cm if np.isfinite(d_cm) and d_cm > 0 else None
    ratio, esc_share = compute_absorbed_share(
        phases, float(energy_keV), tau_in, fluorescence_escape=fluorescence_escape)

    beam = dict(flux_ph_s=flux_ph_s, energy_keV=energy_keV, exposure_s=exposure_s,
                area_mm2=area_mm2, flux_is_per_mm2=flux_is_per_mm2,
                dose_limit_Gy=dose_limit_Gy, fluorescence_escape_share=esc_share)

    if measured_transmission is None:
        if not rho > 0 or not mu > 0:
            return rd.DoseResult(
                computed=False, method="theory", transmission=1.0,
                reason="No sample material: both compounds are vacuum (or the volume "
                       "fraction leaves only vacuum), so nothing absorbs.")
        if not (np.isfinite(d_cm) and d_cm > 0):
            return rd.DoseResult(
                computed=False, method="theory",
                reason=f"Sample thickness must be positive (got {thickness_mm!r} mm).")
        res = rd.dose_from_attenuation(
            transmission=float(np.exp(-mu * d_cm)),
            mass_per_area_g_cm2=rho * d_cm, mu_en_over_mu_tot=ratio,
            thickness_mm=thickness_mm, method="theory", **beam)
    else:
        have = rho > 0 and mu > 0
        res = rd.dose_from_measurement(
            transmission_measured=measured_transmission, thickness_mm=thickness_mm,
            density=rho if have else None,
            mu_tot_over_rho=mu / rho if have else None,
            mu_en_over_mu_tot=ratio if have else None, **beam)

    if res.computed:
        if ratio is not None and rho > 0:
            res.assumptions.append(
                "μ_en/μ_tot from Elam photoabsorption + incoherent × Klein–Nishina "
                "energy-transfer fraction; "
                + ("transmission calculated from Chantler tables." if measured_transmission
                   is None else "μ_tot/ρ for the mass per area from Chantler tables."))
        elif rho > 0:
            res.warnings.append(
                f"μ_en is not available at {float(energy_keV):g} keV (Elam tables cover "
                f"0.1–800 keV): only the Eq. 10 upper bound is reported.")
        if 0 < vf1 < 1 and comp1.density > 0 and comp2.density > 0:
            res.assumptions.append(
                "Two-phase sample: density and absorption coefficients weighted by "
                "volume fraction.")
    return res


def compute_anomalous_scan(
    comp1: CompoundProperties,
    comp2: CompoundProperties,
    e_start_keV: float,
    e_end_keV: float,
    n_points: int = 500,
    thickness_mm: float = 1.0,
    vol_frac_comp1: float = 0.01,
    fluorescence_escape: bool = True,
) -> Dict[str, np.ndarray]:
    """
    Compute anomalous X-ray quantities over an energy range.

    Returns
    -------
    dict with keys:
      'energy'            [keV]  shape (n_points,)
      'xray_contrast_anom'       [10²⁰ cm⁻⁴]
      'xray_sld_anom_1'          [10¹⁰ cm⁻²]
      'xray_sld_anom_2'          [10¹⁰ cm⁻²]
      'mu_1'                     [cm⁻¹]
      'mu_2'                     [cm⁻¹]
      'transmission_1'
      'transmission_2'
      'transmission_sample'
      'mu_en_1', 'mu_en_2'       [cm⁻¹] energy absorption (Elam + Klein–Nishina,
                                 fluorescence counted as absorbed)
      'absorbed_share_sample'    (μ_en − μ_esc)/μ_tot of the sample
      'dose_per_fluence'         [Gy per ph/mm²] dose of the sample per
                                 incident fluence (× 10¹² = Gy per 10¹² ph/mm²)
      'dose_per_fluence_upper'   [Gy per ph/mm²] the Eq. 10 upper bound
    The μ_en-based arrays are NaN outside the Elam tables (0.1–800 keV); the
    dose arrays are NaN for a sample of vacuum only. ``fluorescence_escape`` subtracts the fluorescence
    escaping the sample faces from the absorbed share (see
    :func:`compute_absorbed_share`).
    """
    import xraydb

    energies = np.linspace(e_start_keV, e_end_keV, n_points)
    energies_eV = energies * 1000.0

    def _sld_scan(comp: CompoundProperties) -> Tuple[np.ndarray, np.ndarray]:
        """Return (xray_sld_anom, mu_linear) arrays over energies_eV."""
        if not comp._element_counts or comp.density <= 0 or comp.mol_weight <= 0:
            return np.zeros(n_points), np.zeros(n_points)

        n_mol = comp.density * _N_A / comp.mol_weight

        # Pre-fetch per-element arrays.  Isotopes use the parent element's
        # X-ray tables and their own mass; an element or energy the tables do
        # not cover raises (it used to zero that element's absorption for the
        # whole scan).
        elem_data = []
        for sym, cnt in comp._element_counts.items():
            xsym = _xray_symbol(sym)
            _check_energies_eV(xsym, energies_eV)
            z = xraydb.atomic_number(xsym)
            f_total_arr = z + np.asarray(xraydb.f1_chantler(xsym, energies_eV), dtype=float)
            mu_arr = np.asarray(xraydb.mu_chantler(xsym, energies_eV), dtype=float)
            w_i = _weight_fraction(comp, sym, cnt)
            elem_data.append((cnt, f_total_arr, mu_arr, w_i))

        sld_arr = np.zeros(n_points)
        mu_arr_total = np.zeros(n_points)
        for cnt, f_arr, mu_arr, w_i in elem_data:
            sld_arr += cnt * f_arr
            mu_arr_total += comp.density * w_i * mu_arr

        sld_arr = n_mol * sld_arr * _R_E / 1e10   # [10¹⁰ cm⁻²]
        return sld_arr, mu_arr_total

    sld1, mu1 = _sld_scan(comp1)
    sld2, mu2 = _sld_scan(comp2)

    contrast_anom = (sld1 - sld2) ** 2

    t_cm = thickness_mm / 10.0
    T1 = np.exp(-mu1 * t_cm)
    T2 = np.exp(-mu2 * t_cm)

    vf2 = 1.0 - vol_frac_comp1
    mu_sample = vol_frac_comp1 * mu1 + vf2 * mu2
    T_sample = np.exp(-mu_sample * t_cm)

    # Radiation dose per incident fluence (core/radiation_dose.py)
    from pyirena.core.radiation_dose import dose_per_fluence
    lo, hi = _ELAM_RANGE_EV
    in_elam = (energies_eV >= lo) & (energies_eV <= hi)

    def _mu_en_scan(comp: CompoundProperties) -> np.ndarray:
        out = np.full(n_points, np.nan)
        if in_elam.any():
            out[in_elam] = compute_mu_energy_absorption(comp, energies[in_elam])[0]
        return out

    mu_en1 = _mu_en_scan(comp1)
    mu_en2 = _mu_en_scan(comp2)
    share, _esc = compute_absorbed_share(
        [(comp1, vol_frac_comp1), (comp2, vf2)], energies,
        optical_depth_in=mu_sample * t_cm, fluorescence_escape=fluorescence_escape)
    mass_per_area = (vol_frac_comp1 * comp1.density + vf2 * comp2.density) * t_cm
    dpf = dose_per_fluence(energies, T_sample, mass_per_area, share)
    dpf_upper = dose_per_fluence(energies, T_sample, mass_per_area)   # needs no μ_en

    return {
        'energy': energies,
        'xray_contrast_anom': contrast_anom,
        'xray_sld_anom_1': sld1,
        'xray_sld_anom_2': sld2,
        'mu_1': mu1,
        'mu_2': mu2,
        'transmission_1': T1,
        'transmission_2': T2,
        'transmission_sample': T_sample,
        'mu_en_1': mu_en1,
        'mu_en_2': mu_en2,
        'absorbed_share_sample': share,
        'dose_per_fluence': dpf,
        'dose_per_fluence_upper': dpf_upper,
    }


# ---------------------------------------------------------------------------
# Utility: element Z lookup (for display)
# ---------------------------------------------------------------------------

def get_element_info(symbol: str) -> Dict[str, object]:
    """Return basic element info dict for display purposes."""
    import periodictable as pt
    try:
        el = pt.elements.symbol(symbol)
    except Exception as exc:
        # Used to set Z = 0 and then fail on an unbound `el`.
        raise ValueError(f"Unknown element symbol '{symbol}'.") from exc
    z = el.number
    mass = el.mass
    result = {'symbol': symbol, 'Z': z, 'mass': mass, 'neutron_b_c': None}
    if el.neutron is not None:
        result['neutron_b_c'] = el.neutron.b_c
    return result
