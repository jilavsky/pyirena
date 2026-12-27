"""
Tabulated X-ray coefficients for the radiation dose — numpy + xraydb only.

Companion of :mod:`radiation_dose` (numpy only). Together the two files are
the whole dose method, and Matilda carries byte-identical copies of both in
``matilda/dose/``. **Edit only pyIrena's copy**, bump ``__version__``, then run
``python scripts/sync_dose_modules.py --write`` from the pyIrena checkout.
The import of :mod:`radiation_dose` is relative, so the pair works in any
package that holds both side by side.

A material is described by its **partial densities** ``{element: ρ·wᵢ}``
[g/cm³], so linear coefficients are plain sums and mixtures are a merge of
dicts. Mass coefficients follow from weight fractions (ρ = 1). xraydb is
imported inside the functions: without it this module still imports, and a
caller that only needs the energy per volume never touches the tables.

Tables:

- μ_en (energy absorption): Elam photoabsorption + Elam incoherent ×
  Klein–Nishina mean energy-transfer fraction. Matches NIST μ_en/ρ for water
  within 1.3 % from 8 to 80 keV (Chantler photoabsorption alone is 4–5 % low).
- μ_tot for the absorbed share μ_en/μ_tot: Elam (photo + coherent +
  incoherent), the same tables as μ_en, so the ratio is self-consistent.
- μ for the transmission and for the mass per area −ln T/(μ/ρ): Chantler.
- Fluorescence: shell shares from edge jump ratios, yields and line energies
  from xraydb; escape through the faces of a flat sample from
  :func:`radiation_dose.slab_escape_probability`.

Design record: pyIrena ``planning/radiation-dose/PLAN.md`` (§10 fluorescence,
§11 the split into this module).
"""

from __future__ import annotations

import functools
import re

import numpy as np

from .radiation_dose import klein_nishina_energy_transfer_fraction, slab_escape_probability

__version__ = "1.0.0"

#: Energy span of the Elam tables [eV]; xraydb warns, rather than raises, outside it.
ELAM_RANGE_EV = (100.0, 800.0e3)

#: Fluorescence lines below this energy [eV] are left out (counted as
#: absorbed): they are reabsorbed within micrometres and lie below the Elam
#: tables used for their attenuation.
MIN_LINE_EV = 100.0

#: Hydrogen isotopes, which xraydb does not know: (symbol, mass [u]).
#: X-ray tables are the electrons', so both use hydrogen's; only the mass differs.
_H_ISOTOPES = (("D", 2.01410177784), ("T", 3.01604928132))
#: Placeholder symbols that stand in for D and T while xraydb parses a formula.
_PLACEHOLDERS = ("Md", "No", "Lr", "Fm")


# ---------------------------------------------------------------------------
# Energy ranges
# ---------------------------------------------------------------------------

def check_elam_energies_eV(energies_eV) -> None:
    """Raise ValueError unless every energy lies inside the Elam tables (0.1–800 keV)."""
    e = np.atleast_1d(np.asarray(energies_eV, dtype=float))
    if not np.all(np.isfinite(e)):
        raise ValueError("X-ray energy must be finite.")
    lo, hi = ELAM_RANGE_EV
    bad = (e < lo) | (e > hi)
    if np.any(bad):
        raise ValueError(
            f"Energy {e[bad][0] / 1000.0:.6g} keV is outside the Elam tables "
            f"({lo / 1000.0:g}–{hi / 1000.0:g} keV); the energy-absorption "
            f"coefficient cannot be computed.")


def chantler_range_eV(symbol: str) -> tuple[float, float]:
    """Energy span [eV] of the Chantler tables for an element, or ValueError."""
    import xraydb
    try:
        e = np.asarray(xraydb.chantler_energies(symbol), dtype=float)
    except Exception as exc:
        raise ValueError(
            f"Element '{symbol}' has no Chantler X-ray table (xraydb covers "
            f"Z = 1–92); anomalous SLD and absorption cannot be computed.") from exc
    return float(e.min()), float(e.max())


def check_chantler_energies_eV(symbol: str, energies_eV) -> None:
    """Raise ValueError unless every energy lies inside the element's Chantler table.

    Outside the table xraydb either raises an unhelpful error (low end) or
    silently returns the last tabulated value (high end).
    """
    e = np.atleast_1d(np.asarray(energies_eV, dtype=float))
    if not np.all(np.isfinite(e)):
        raise ValueError("X-ray energy must be finite.")
    lo, hi = chantler_range_eV(symbol)
    bad = (e < lo) | (e > hi)
    if np.any(bad):
        raise ValueError(
            f"Energy {e[bad][0] / 1000.0:.6g} keV is outside the Chantler table "
            f"for {symbol} ({lo / 1000.0:.4g}–{hi / 1000.0:.6g} keV).")


# ---------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------

def formula_weight_fractions(formula: str) -> dict[str, float]:
    """Weight fractions of the elements in a chemical formula.

    Parsed by ``xraydb.chemparse`` (parentheses and fractional counts allowed,
    e.g. ``"Ca10(PO4)6(OH)2"``, ``"Fe2O3.5"``); masses from
    ``xraydb.atomic_mass``. ``D`` and ``T`` are hydrogen with their own mass,
    merged into ``"H"`` (the X-ray tables are the electrons'). Element symbols
    are case-sensitive.

    Args:
        formula: Chemical formula.

    Returns:
        ``{element_symbol: weight_fraction}``, fractions summing to 1.

    Raises:
        ValueError: Empty or unparsable formula, or an unknown element.
    """
    import xraydb

    text = str(formula).strip()
    if not text:
        raise ValueError("Empty chemical formula.")
    swaps: dict[str, tuple[str, float]] = {}
    free = [p for p in _PLACEHOLDERS if p not in text]
    for (iso, mass) in _H_ISOTOPES:
        pattern = rf"{iso}(?![a-z])"
        if re.search(pattern, text):
            stand_in = free.pop(0)
            text = re.sub(pattern, stand_in, text)
            swaps[stand_in] = (iso, mass)
    try:
        counts = xraydb.chemparse(text)
    except ValueError as exc:
        raise ValueError(f"Cannot parse chemical formula '{formula}': "
                         f"{str(exc).splitlines()[0]}") from exc
    if not counts:
        raise ValueError(f"Cannot parse chemical formula '{formula}'.")
    masses: dict[str, float] = {}
    for sym, n in counts.items():
        n = float(n)
        if n < 0 or not np.isfinite(n):
            raise ValueError(f"Bad count {n!r} for '{sym}' in '{formula}'.")
        if sym in swaps:
            key, m = "H", swaps[sym][1]
        else:
            key, m = sym, float(xraydb.atomic_mass(sym))
        masses[key] = masses.get(key, 0.0) + n * m
    total = sum(masses.values())
    if not total > 0:
        raise ValueError(f"Chemical formula '{formula}' has no mass.")
    return {sym: m / total for sym, m in masses.items()}


def resolve_material(formula_or_name: str) -> tuple[dict[str, float], float | None, str]:
    """Weight fractions for a formula, or for an xraydb material name.

    A valid chemical formula wins (``"H2O"`` is the formula, with no density).
    Otherwise the name is looked up with ``xraydb.find_material``
    (case-insensitive, e.g. ``"kapton"``, ``"water"``), which also supplies
    the tabulated density of the bulk material. It is the caller's choice
    whether to use that density: for a powder or a porous sample it is wrong.

    Returns:
        ``(weight_fractions, tabulated_density_or_None, formula)``.

    Raises:
        ValueError: Neither a valid formula nor a known material name.
    """
    import xraydb

    try:
        return formula_weight_fractions(formula_or_name), None, str(formula_or_name).strip()
    except ValueError as formula_error:
        material = xraydb.find_material(str(formula_or_name).strip())
        if material is None:
            raise ValueError(f"'{formula_or_name}' is neither a chemical formula nor an "
                             f"xraydb material name ({formula_error}).") from formula_error
        return (formula_weight_fractions(material.formula), float(material.density),
                material.formula)


def partial_densities(weight_fractions: dict[str, float], density: float = 1.0) -> dict[str, float]:
    """``{element: density · wᵢ}`` [g/cm³]; density 1 gives mass coefficients."""
    return {sym: float(density) * float(w) for sym, w in weight_fractions.items()}


def _clean(partial: dict[str, float]) -> dict[str, float]:
    """Drop non-positive entries (vacuum, zero fractions)."""
    return {s: float(r) for s, r in partial.items() if float(r) > 0}


# ---------------------------------------------------------------------------
# Attenuation and energy absorption
# ---------------------------------------------------------------------------

def mu_energy_absorption(partial: dict[str, float], energy_keV):
    """Linear energy-absorption and Elam total attenuation coefficients.

    μ_en = Σ ρwᵢ [μ_photo,i/ρ + μ_incoh,i/ρ · f_KN(E)] and μ_tot = Σ ρwᵢ
    [photo + coherent + incoherent], all from the Elam tables. Fluorescence is
    counted as absorbed here (see :func:`absorbed_share` for the escape).

    Args:
        partial: Partial densities ``{element: ρwᵢ}`` [g/cm³].
        energy_keV: X-ray energy [keV], scalar or array.

    Returns:
        ``(mu_en, mu_tot_elam)`` [cm⁻¹], floats for a scalar energy, arrays
        otherwise. Zeros for an empty material.

    Raises:
        ValueError: Energy outside 0.1–800 keV, or an element the tables do
            not cover.
    """
    import xraydb

    E_keV = np.asarray(energy_keV, dtype=float)
    scalar = E_keV.ndim == 0
    e_eV = np.atleast_1d(E_keV) * 1000.0
    check_elam_energies_eV(e_eV)

    mu_en = np.zeros(e_eV.shape)
    mu_tot = np.zeros(e_eV.shape)
    partial = _clean(partial)
    if partial:
        f_kn = klein_nishina_energy_transfer_fraction(e_eV / 1000.0)
        for sym, rho_w in partial.items():
            try:
                photo = np.asarray(xraydb.mu_elam(sym, e_eV, kind='photo'), dtype=float)
                incoh = np.asarray(xraydb.mu_elam(sym, e_eV, kind='incoh'), dtype=float)
                coh = np.asarray(xraydb.mu_elam(sym, e_eV, kind='coh'), dtype=float)
            except Exception as exc:
                raise ValueError(
                    f"Element '{sym}' has no Elam X-ray table; the energy-absorption "
                    f"coefficient cannot be computed.") from exc
            mu_en += rho_w * (photo + incoh * f_kn)
            mu_tot += rho_w * (photo + coh + incoh)
    if scalar:
        return float(mu_en[0]), float(mu_tot[0])
    return mu_en.reshape(E_keV.shape), mu_tot.reshape(E_keV.shape)


def mu_chantler(partial: dict[str, float], energy_keV):
    """Linear attenuation coefficient from the Chantler tables [cm⁻¹].

    The coefficient used for the transmission T = exp(−μd) and, at ρ = 1,
    the μ/ρ for the mass per area −ln T/(μ/ρ).

    Raises:
        ValueError: An energy outside an element's Chantler table.
    """
    import xraydb

    E_keV = np.asarray(energy_keV, dtype=float)
    scalar = E_keV.ndim == 0
    e_eV = np.atleast_1d(E_keV) * 1000.0
    mu = np.zeros(e_eV.shape)
    for sym, rho_w in _clean(partial).items():
        check_chantler_energies_eV(sym, e_eV)
        mu += rho_w * np.asarray(xraydb.mu_chantler(sym, e_eV), dtype=float)
    if scalar:
        return float(mu[0])
    return mu.reshape(E_keV.shape)


# ---------------------------------------------------------------------------
# Fluorescence
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def shell_lines(symbol: str):
    """Shells of an element for the fluorescence correction, from xraydb.

    Returns a tuple of ``(edge_eV, jump_ratio, fluorescence_yield,
    line_energies_eV, line_weights)`` sorted by decreasing edge energy. The
    line weights are each line's share of its shell's emission (intensities
    normalised over all lines of the shell, so dropped low-energy lines just
    count as absorbed).
    """
    import xraydb
    shells = []
    for name, edge in xraydb.xray_edges(symbol).items():
        jump = float(edge.jump_ratio or 0.0)
        if jump <= 1.0:
            continue          # takes no share of the photoabsorption
        fyield = float(edge.fyield or 0.0)
        energies = np.zeros(0)
        weights = np.zeros(0)
        if fyield > 0:
            lines = xraydb.xray_lines(symbol, initial_level=name)
            if lines:
                en = np.array([ln.energy for ln in lines.values()], dtype=float)
                inten = np.array([ln.intensity for ln in lines.values()], dtype=float)
                if inten.sum() > 0:
                    keep = en >= MIN_LINE_EV
                    energies, weights = en[keep], inten[keep] / inten.sum()
        shells.append((float(edge.energy), jump, fyield, energies, weights))
    shells.sort(key=lambda sh: -sh[0])
    return tuple(shells)


def fluorescence_emission(partial: dict[str, float], energy_keV):
    """Fluorescence emitted by a material, as attenuation-like coefficients.

    For every emission line l: ``c_l(E) = Σ ρwᵢ τᵢ(E) p_s(E) ω_s I_l E_l / E``
    [cm⁻¹], the rate at which absorbed beam energy is re-emitted in that line,
    in the same units as μ_en. τᵢ is the Elam photoabsorption of element i;
    the share p_s of it taken by shell s follows from the edge jump ratios,
    outermost-last (the standard jump-ratio approximation); ω_s is the
    fluorescence yield. Cascades (the L vacancy left after a K line) and
    Coster–Kronig transitions are ignored. With every line escaping, μ_en − Σc
    reproduces NIST μ_en/ρ within 1.4 % for Fe and Cu and 2–4 % for Zr and
    Pb below their K edges (7.5 % for Pb at 100 keV, above its K edge).

    Args:
        partial: Partial densities ``{element: ρwᵢ}`` [g/cm³].
        energy_keV: Energy [keV], scalar or 1-D array, inside 0.1–800 keV.

    Returns:
        ``(coef, line_keV)``: coef of shape (n_lines, n_E) [cm⁻¹], line_keV of
        shape (n_lines,).
    """
    import xraydb

    e_eV = np.atleast_1d(np.asarray(energy_keV, dtype=float)) * 1000.0
    check_elam_energies_eV(e_eV)
    coefs: list[np.ndarray] = []
    line_keV: list[float] = []
    for sym, rho_w in _clean(partial).items():
        tau = np.asarray(xraydb.mu_elam(sym, e_eV, kind='photo'), dtype=float)
        rho_tau = rho_w * tau
        remaining = np.ones_like(e_eV)
        for edge_eV, jump, fyield, energies, weights in shell_lines(sym):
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


def absorbed_share(partial: dict[str, float], energy_keV, optical_depth_in=None,
                   fluorescence_escape: bool = True):
    """Absorbed share of the attenuation, (μ_en − μ_esc)/μ_tot, for a flat sample.

    Args:
        partial: Partial densities ``{element: ρwᵢ}`` [g/cm³] of the whole
            sample (merge the phases' dicts weighted by volume fraction). The
            share does not depend on the density, so weight fractions do.
        energy_keV: Energy [keV], scalar or 1-D array.
        optical_depth_in: Beam optical depth through the sample, μd = −ln T
            (same shape as the energy), needed for the escape correction.
        fluorescence_escape: Subtract the fluorescence that escapes through
            the sample faces (:func:`radiation_dose.slab_escape_probability`).

    Returns:
        ``(share, escape_share)``. ``share`` = (μ_en − μ_esc)/μ_tot;
        ``escape_share`` = μ_esc/μ_en, or None when not corrected. Both are
        NaN (arrays) or None (scalars) outside the Elam tables (0.1–800 keV)
        or for an empty material.
    """
    E = np.asarray(energy_keV, dtype=float)
    scalar = E.ndim == 0
    E1 = np.atleast_1d(E)
    share = np.full(E1.shape, np.nan)
    esc_share = np.full(E1.shape, np.nan)
    lo, hi = ELAM_RANGE_EV
    ok = np.isfinite(E1) & (E1 * 1000.0 >= lo) & (E1 * 1000.0 <= hi)
    partial = _clean(partial)
    correct = fluorescence_escape and optical_depth_in is not None
    if ok.any() and partial:
        Ek = E1[ok]
        mu_en, mu_tot = mu_energy_absorption(partial, Ek)
        mu_esc = np.zeros(Ek.shape)
        if correct:
            tau_in = np.broadcast_to(np.atleast_1d(
                np.asarray(optical_depth_in, dtype=float)), E1.shape)[ok]
            coef, line_keV = fluorescence_emission(partial, Ek)
            if line_keV.size:
                mu_f = mu_energy_absorption(partial, line_keV)[1]   # attenuation at the lines
                with np.errstate(divide='ignore', invalid='ignore'):
                    tau_f = tau_in[None, :] * mu_f[:, None] / mu_tot[None, :]
                p_esc = slab_escape_probability(tau_in[None, :], tau_f)
                mu_esc = (coef * p_esc).sum(axis=0)
        with np.errstate(divide='ignore', invalid='ignore'):
            share[ok] = np.where(mu_tot > 0, (mu_en - mu_esc) / mu_tot, np.nan)
            esc_share[ok] = np.where(mu_en > 0, mu_esc / mu_en, np.nan)
    if scalar:
        s0, e0 = float(share[0]), float(esc_share[0])
        return ((s0 if np.isfinite(s0) else None),
                (e0 if (correct and np.isfinite(e0)) else None))
    return share, (esc_share if correct else None)


# ---------------------------------------------------------------------------
# One call for a measured transmission
# ---------------------------------------------------------------------------

def measured_dose_inputs(formula: str, energy_keV: float, transmission: float | None,
                         fluorescence_escape: bool = True) -> dict:
    """Composition-dependent inputs of :func:`radiation_dose.dose_from_measurement`.

    Everything the measured-transmission dose needs from the tables, from a
    formula (or an xraydb material name) alone: no density, because the mass
    per area is −ln T/(μ/ρ) and the shares are density-independent.

    Args:
        formula: Chemical formula or xraydb material name (:func:`resolve_material`).
        energy_keV: X-ray energy [keV].
        transmission: Measured transmission; its −ln T is the optical depth for
            the fluorescence escape. None (or T outside (0, 1)) skips the
            escape correction.
        fluorescence_escape: Subtract the escaping fluorescence (default).

    Returns:
        dict with ``mu_tot_over_rho`` [cm²/g, Chantler], ``mu_en_over_mu_tot``
        (the absorbed share, None outside the Elam tables),
        ``fluorescence_escape_share`` (None when not corrected), ``formula``,
        ``weight_fractions`` and ``tabulated_density`` (material names only,
        else None). Pass the first three straight to ``dose_from_measurement``.

    Raises:
        ValueError: Bad formula, or an energy outside the Chantler tables.
    """
    weights, tab_density, used_formula = resolve_material(formula)
    E = float(energy_keV)
    mu_over_rho = mu_chantler(weights, E)
    T = None if transmission is None else float(transmission)
    tau_in = -float(np.log(T)) if (T is not None and 0.0 < T < 1.0) else None
    share, esc = absorbed_share(weights, E, tau_in, fluorescence_escape=fluorescence_escape)
    return {
        "mu_tot_over_rho": mu_over_rho,
        "mu_en_over_mu_tot": share,
        "fluorescence_escape_share": esc,
        "formula": used_formula,
        "weight_fractions": weights,
        "tabulated_density": tab_density,
    }
