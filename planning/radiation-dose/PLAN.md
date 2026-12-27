# Radiation dose calculator (Scattering Contrast tool + MCP)

Planning, 26-12-2026. Status: **phases 1–4 done 27-12-2026** (core module,
`mu_en` in `scattering_contrast.py`, GUI, state, CSV, docs, API/MCP
`calc_radiation_dose`, dose-vs-energy plot, fluorescence-escape correction).
Phase 5 step P0 (pyIrena side of the Matilda port) done 27-12-2026; the
Matilda side (M1–M5) is in `~/GitHub/Matilda/plans/radiation_dose.md`.
Port to Matilda later; pyIrena is where the method is developed and validated.

Source: Möller et al., *IUCrJ* 6, 794–803 (2019), Eq. 10, which cites
Meisburger et al. (2013). Probe: `probe_mu_en.py` in this folder.

## 1. Physics

Eq. 10, the mean absorbed dose over the irradiated volume:

    D = Φ · E · (1 − T) · t / (ρ · d · A)          [Gy = J/kg]

| Symbol | Meaning | Unit used in code |
|---|---|---|
| Φ | photon flux on sample | ph/s |
| E | photon energy | keV → J: × 1.602176634e-16 |
| T | sample transmission | – |
| t | exposure time | s |
| ρ | sample density | g/cm³ |
| d | thickness | mm → cm |
| A | illuminated area (W × H) | mm² → cm² |

Mass in g → kg: × 1e-3 in the denominator.

### 1.1 Correction: (1 − T) is attenuation, not absorption

Elastic and Compton photons mostly leave the sample, so (1 − T) overstates the
absorbed energy. The absorbed fraction is

    f_abs = (1 − T) · μ_en / μ_tot

μ_en/μ_tot for water: 0.95 at 8 keV, 0.88 at 12, **0.64 at 21**, 0.50 at 25, 0.20 at 40.
So at 12-ID USAXS energies, the literal Eq. 10 overstates the dose about 1.6×.

**Decided:** the headline number is the corrected dose. The literal Eq. 10 is
reported next to it as the upper bound.

### 1.2 How μ_en is obtained

The probe tried two combinations. Only the second matches NIST:

- **Chantler photoabsorption alone:** 4–5 % below NIST μ_en/ρ for water at 8–20 keV.
- **Elam photoabsorption + Elam incoherent × Klein–Nishina mean energy-transfer
  fraction:** matches NIST μ_en/ρ for water within **1.2 % from 8 to 80 keV**
  (20 keV: 0.5503 vs 0.5503).

Both tables already ship with xraydb (`material_mu(kind="photo"|"incoh")`, or
per element via `mu_elam`). The Klein–Nishina fraction is pure numpy.

    μ_en/ρ = Σ wᵢ [ μ_photo,i/ρ + μ_incoh,i/ρ · ⟨T_e⟩/E(E) ]        (Elam tables)
    μ_tot/ρ from the same Elam tables, for the ratio only

The existing Chantler μ, and therefore the transmission the tool already
reports, stays exactly as it is. Changing it would shift numbers users have.
The dose uses `(1 − T_chantler) × (μ_en/μ_tot)_Elam`. Taking the ratio from one
table set keeps it self-consistent.

### 1.3 Known limitations (to go in the docs and in the API `assumptions`)

- **Fluorescence.** It is counted as absorbed. For samples with heavy elements
  above their edge, thin samples let fluorescence escape, so the dose is a
  modest overestimate. A possible phase 3 would subtract fluorescence
  (xraydb has fluorescence yields).
- **Mean vs peak dose.** For a top-hat (slit-defined) beam the result is the
  mean dose. For a Gaussian beam, A = 1.133 · FWHMx · FWHMy gives the
  **peak** dose.
- **Container walls** are ignored, as in the paper. Their absorption is not
  sample dose.
- **Beam larger than sample** is not handled. A is the illuminated sample area.
- Dose-rate effects, temperature and convection in liquids are not modelled.
  The result is a physical dose, not a damage prediction.

## 2. Two ways to get the mass per area and T

### 2a. From theory: the pyIrena calculator (composition known)

T = exp(−μ_tot · d) from the tables, ρ from the compound, and d from the
thickness field. For a two-compound sample:
- ρ_mix = vf·ρ₁ + (1−vf)·ρ₂
- μ_mix = vf·μ₁ + (1−vf)·μ₂, both for μ_tot and μ_en (same rule as the
  existing `transmission_sample`).

Thin-sample check: as d → 0, D → (Φ/A)·E·(μ_en/ρ)·t, independent of thickness.

### 2b. From measurement: Matilda, or "use measured T" in pyIrena

Matilda always has T_meas, d, E, Φ (ph/s) and the beam size, so A is known.
Composition and density are optional. **Measured thickness is not a problem;
it is better than theory.** What the dose still needs is the mass in the beam
(ρ·d·A) and the absorbed share of the attenuation (μ_en/μ_tot).

The probe shows why the obvious shortcut (water-equivalent μ_en/ρ) is
dangerous. At 21 keV, μ_en/ρ ranges from 0.34× water (polyethylene) to 140×
water (PbS). The ratio μ_en/μ_tot ranges only from 0.40 to 0.97. So the tiers
are built on measured T and ρ·d, with the composition only supplying the ratio:

| User provides | Mass per area | Absorbed fraction | Reported as |
|---|---|---|---|
| chemistry (+ density or not) | −ln T_meas / (μ_tot/ρ) — packing-independent, right for powders | (1 − T_meas)·μ_en/μ_tot | **dose** |
| density only (or μ + density) | ρ·d | (1 − T_meas) | **upper bound**; dose not reported |
| nothing | — (volume d·A only) | (1 − T_meas) | **attenuated energy per volume, J/cm³**; no Gy |

**Energy per volume (added 26-12-2026, Jan's suggestion).** Without density we
still know the irradiated volume V = d·A. So we report

    w = Φ · E · t · (1 − T) · [μ_en/μ_tot] / (d · A)      [J/cm³]

Then D[kGy] = w[J/cm³] / ρ[g/cm³], and the user converts once they have ρ.
Numerically, w in J/cm³ equals kGy at ρ = 1 g/cm³ (equivalently, J/L equals Gy
at water density). So the number is the same as the old "assume water
density" tier, but it is stated without any assumption. There is no invented
density and no "assumed" flag.

- Without chemistry, (1 − T) is attenuation, so w is the *attenuated* energy
  per volume. That quantity is exact, built from measured inputs only
  (Φ, E, t, T, d, A), and it is an upper bound on the *absorbed* energy per
  volume. With chemistry it becomes the absorbed energy per volume.
- For powders, V is the volume of the cell contents (grains plus voids). That
  is well defined. It is just not per gram of solid.
- w is reported in **every** tier, alongside Gy where ρ is known. It is the
  natural quantity for Matilda metadata.

- If T_meas > 0.98, (1 − T_meas) is noisy because it is dominated by the
  transmission error. Warn. With chemistry known, fall back to 2a with the
  measured d.
- The upper bound overestimates by at most 1/0.40 = 2.5× for light polymers at
  21 keV, and by about 1.1× for inorganics. It never underestimates. A water
  default for μ_en/ρ could be wrong by 100×, which is why there is none.
- Matilda has no xraydb today. The chemistry tier needs either xraydb in
  Matilda (a dependency decision for the Matilda port) or a user-entered
  μ_en/ρ. Decide at port time.
- USAXS T is measured against the blank, so the cell windows mostly cancel.
- Whether Matilda records a running total dose per sample across USAXS, SAXS
  and WAXS is a Matilda decision.

pyIrena gets the same entry point: an optional "Use measured transmission"
box in the GUI, and `measured_transmission` in the API. Matilda can then copy
the core module unchanged, and the measured path is tested here first.

## 3. Implementation

### 3.1 Core: `pyirena/core/radiation_dose.py` (new, numpy only)

This is a separate small module, not part of `scattering_contrast.py`, so
Matilda can vendor it without periodictable or xraydb.
`scattering_contrast.py` supplies the tabulated μ values.

- `klein_nishina_energy_transfer_fraction(E_keV)` — analytic or quadrature,
  numpy only.
- `beam_area_mm2(width_mm, height_mm)`.
- `dose_from_attenuation(flux_ph_s, energy_keV, exposure_s, area_mm2,
  transmission, mass_per_area_g_cm2, mu_en_over_mu_tot=None) -> DoseResult`.
  This is the single formula; everything else builds its inputs.
- `dose_from_measurement(..., transmission_measured, thickness_mm,
  density=None, mu_tot_over_rho=None, mu_en_over_mu_tot=None) -> DoseResult`.
  Implements the tier table in §2b, so Matilda calls exactly this.
- `time_to_dose(dose_rate_Gy_s, dose_limit_Gy)`. This is the Eq. 11 analogue:
  the number of frames is this time divided by the frame time.
- `DoseResult` dataclass:
  - `dose_rate_Gy_s`, `dose_Gy` (None when only the bound is available)
  - `dose_rate_upper_Gy_s`, `dose_upper_Gy` (None when ρ is unknown)
  - `energy_density_J_cm3` (absorbed when μ_en/μ_tot is known, otherwise
    attenuated), `energy_density_is_absorbed: bool`, `energy_density_rate_J_cm3_s`
  - `absorbed_fraction`, `attenuated_fraction`, `mass_per_area_g_cm2`,
    `absorbed_power_W`, `flux_density_ph_s_mm2`
  - `method` (`"theory"` | `"measured_chemistry"` | `"measured_density"` |
    `"measured_volume_only"`), `assumptions: list[str]`, `warnings: list[str]`
  - `to_dict()` / `from_dict()` with a default for every field.
- Flux ≤ 0, area ≤ 0 or mass ≤ 0 returns "not computed" (None plus a reason),
  never 0 Gy.

### 3.2 Core: `pyirena/core/scattering_contrast.py`

- `compute_mu_energy_absorption(comp, energy_keV) -> (mu_en_linear, mu_tot_elam_linear)`.
  Uses Elam photo + incoh × KN, with weight fractions computed exactly as
  `compute_anomalous` does (including isotopes → parent element).
- `AnomalousResult` gains `mu_en`. `ContrastResult` gains `mu_en_1`, `mu_en_2`
  and `mu_en_sample`. Defaults are 0.0, so existing `from_dict` and CSV readers
  are unaffected.
- `compute_anomalous_scan`: add a `mu_en` array (phase 3, for a dose-vs-energy plot).

### 3.3 GUI: `pyirena/gui/contrast_panel.py`

New "Radiation Dose" group under Calculation Parameters:
- Flux on sample, ph/s (default **1e12**). A "Flux is per mm²" checkbox swaps
  the beam fields for nothing and relabels the unit to ph/s/mm².
- Beam W × H in mm (default **1 × 1**). Tooltip carries the Gaussian
  1.133·FWHM² note.
- Exposure time, s (default **1**).
- "Use measured transmission" checkbox with a T field (§2b).

With the defaults, the output reads as "dose per 10¹² ph/mm²", which is always
meaningful.

New results-table header "── Radiation dose ──" with these rows:
- Absorbed fraction and attenuated fraction (1−T)
- μ_en, cm⁻¹
- Irradiated mass, mg
- Dose rate, Gy/s
- **Dose for exposure, Gy**
- Eq. 10 upper bound, Gy
- Energy per volume, J/cm³
- Time to 1 kGy, s (or drop this row; see §5)

Status line: append the dose. Follow the existing raised-button and role rules;
no new buttons are expected.

### 3.4 State, export

- `state_manager.py` `contrast` block: add a `dose` sub-dict (flux,
  flux_per_area, beam_w, beam_h, exposure, use_measured_T, T_measured).
  `_merge_state` fills defaults; bump `STATE_SCHEMA_VERSION` only if a
  migration is actually needed. Check this when implementing.
- `io/contrast_io.py` `export_results_csv`: add the dose rows.

### 3.5 MCP / API (agents must be able to check dose and advise users)

New `calc_radiation_dose` in `pyirena/api/calculators.py`. Also add:
- a schema in `api/calculator_schemas.py` (category "calculators", picked up
  by the dispatcher automatically);
- the export in `api/__init__.py`;
- a sentence in the CALCULATORS blurb of `mcp/server.py`;
- an update to any locked tool counts in tests.

**Inputs**

| Group | Parameters |
|---|---|
| Required | `energy_keV`, `flux_ph_s` (no default: an agent must not invent flux) |
| Beam | `beam_width_mm` + `beam_height_mm`, or `beam_area_mm2`, or `flux_is_per_mm2=true` |
| Exposure | `exposure_s` (default 1); optional `dose_limit_Gy` → `time_to_limit_s` |
| Sample, theory | `formula`, `density`, `mode`, `isotopes`, `thickness_mm` (as `calc_compound`); optional `formula2`, `density2`, `vol_frac_comp1` for a solute in solvent; or a mixture via `mode="weight_fraction_compounds"` |
| Sample, measured | `measured_transmission` + `thickness_mm`, with formula and/or density optional (§2b tiers) |

**Output:** the `DoseResult` dict plus `units`, `method`, `assumptions` and
`warnings`, and `transmission` with `transmission_source` (calculated or
measured). Errors use the existing `_error(..., code=...)` style:
`DOSE_MISSING_BEAM`, `DOSE_NO_MASS` and `ANOMALOUS_UNAVAILABLE`.

The schema description tells the agent three things:
- pyIrena reports physical dose, not damage.
- Reference critical doses for proteins in solution at room temperature
  are 0.3 kGy (RNase) to 7–10 kGy (BSA), from Möller et al. 2019 and the
  sources it cites.
- When only `dose_upper_Gy` comes back, ask the user for the sample
  composition to tighten it.
- When only `energy_density_J_cm3` comes back (no density), give it as is and
  ask for the density. Dividing by ρ in g/cm³ gives kGy. The agent must not
  assume water density on its own.

Also add `"mu_en"` to `calc_compound`'s anomalous sub-dict.

### 3.6 Docs, changelog

- `docs/tools/scattering-contrast.md`: a new "Radiation dose" section covering
  the formula, why (1 − T) is corrected (the table above), the tiers,
  limitations and the Gaussian note.
- MCP tool docs, if the calculators are listed there.
- CHANGELOG.

## 4. Tests

- **Core.** A hand-calculated case: 1 mm water, 21 keV, 1e13 ph/s,
  0.8 × 0.8 mm. Literal Eq. 10 gives 3.66 kGy/s; with Chantler photo/tot
  it was 2.26 kGy/s, and with the Elam μ_en ratio expect about 2.3–2.4 kGy/s.
  Freeze the number from the implementation after a hand check.
- **Physics.** μ_en/ρ for water vs NIST (8, 10, 15, 20, 30, 40, 50, 80 keV)
  within 2 %. The KN fraction is checked against a reference value (about
  0.036 at 20 keV, 0.117 at 80 keV).
- **Limits.** The thin-sample limit. Theory path ≡ measured path when
  T_meas = T_theory. The upper bound is ≥ the dose. Flux 0 gives "not
  computed".
- **Tiers.** Each tier's `method` and `warnings`, plus the T_meas > 0.98 warning.
- **Energy per volume.** energy_density / ρ = dose in kGy in every tier. In
  the volume-only tier, `dose_Gy` and `dose_upper_Gy` are None.
- **Persistence.** Old state and old CSV still load. `from_dict({})` works.
- **API.** Missing beam → error code. The dispatcher lists `calc_radiation_dose`.
- **External cross-check (optional).** One case against RADDOSE-3D SAXS mode
  (Brooks-Bartlett et al., *J. Synchrotron Rad.* 2017); confirm that reference.

## 5. Decisions

Decided 26-12-2026:
- Corrected dose is the headline; Eq. 10 is the upper bound.
- GUI defaults: 1e12 ph/s, 1 × 1 mm, 1 s.
- Expose it fully over MCP.
- Matilda tiers as in §2b.
- No density means energy per volume (J/cm³) is reported, not Gy at an
  assumed density. Energy per volume is reported in every tier.

Open, minor (default in brackets):
- μ_en from Elam + KN, with transmission staying Chantler [yes].
- The "Time to 1 kGy" row in the GUI, or a user-set dose limit [user-set
  field, default 1 kGy].
- A solute+solvent pair in the API, as well as the weight-fraction mixture
  mode [both].

## 6. Phases

1. Core module + `mu_en` in `scattering_contrast.py` + tests (physics first).
2. GUI group + results rows + state + CSV + docs.
3. API/MCP `calc_radiation_dose` + schema + server blurb + tests.
4. Later: dose-rate-per-flux-density vs energy curve in the energy-scan
   window, and fluorescence-escape correction.
5. Matilda port: vendor `core/radiation_dose.py`, call
   `dose_from_measurement`, write the dose to metadata.

## 7. Phase 1 as built (27-12-2026)

Where the code differs from, or adds to, §3.1–3.2:

- `dose_from_attenuation` takes optional `thickness_mm` (needed for the
  energy per volume), `flux_is_per_mm2` (area set to 1; power and mass are
  then per mm²) and `dose_limit_Gy`. `mass_per_area_g_cm2` is optional, so
  the volume-only tier goes through the same single formula.
- `DoseResult` adds `computed` + `reason` (the "not computed" state), echoes
  the inputs (energy, flux, area, exposure, T, thickness — for Matilda
  metadata), and adds `attenuated_power_W`, `irradiated_mass_mg`,
  `dose_limit_Gy` / `time_to_limit_s` / `time_to_limit_basis` (`"dose"` or
  `"upper_bound"`) and `entrance_to_mean_dose_ratio` = μd/(1 − T), with a
  warning above 1.5 (thick sample, dose not uniform through the depth).
- Measured tiers: mass per area is −ln T/(μ_tot/ρ) whenever μ_tot/ρ is
  given, else ρ·d. μ_en/μ_tot without μ_tot/ρ but with ρ still gives a dose
  (mass ρ·d). The T > 0.98 fallback to theory (and T_meas > 1) needs
  μ_tot/ρ, μ_en/μ_tot, ρ and d; the result's `method` is then `"theory"` with
  a warning saying so.
- `AnomalousResult` gains `mu_tot_elam` as well as `mu_en`, and
  `ContrastResult` gains `mu_tot_elam_sample`, because the absorbed share of
  a mixture is μ_en,sample/μ_tot,sample — both are needed, not only the ratio.
  Outside the Elam range (0.1–800 keV; Chantler here spans 0.001–966 keV)
  `compute_anomalous` sets both to NaN instead of failing the SLD;
  `compute_mu_energy_absorption` raises.
- KN fraction: 64-point Gauss–Legendre over cos θ (matches the closed form to
  1e-8; the closed form loses digits below a few keV).
- Hand case frozen: 1 mm water, 21 keV, 1e13 ph/s, 0.8 × 0.8 mm →
  3660 Gy/s (Eq. 10), **2378 Gy/s** corrected (μ_en/μ_tot = 0.650).
- Not done yet: `mu_en` array in `compute_anomalous_scan` (phase 4 plot).

## 8. Phase 2 as built (27-12-2026)

- `scattering_contrast.compute_sample_dose(comp1, comp2, E, d, vf, *, flux,
  area, exposure, flux_is_per_mm2, measured_transmission, dose_limit_Gy)` builds
  the dose inputs for a two-phase sample (ρ, μ_chantler, μ_en, μ_tot_elam all
  volume weighted, as `transmission_sample`). The panel calls only this; the
  API's solute-in-solvent case (phase 3) should call it too. Both compounds
  vacuum: not computed (theory) or energy per volume only (measured).
- GUI: "Radiation Dose" group between Calculation Parameters and Energy Scan
  Range. The dose limit is a user field (default 1000 Gy), not a fixed
  "time to 1 kGy" row (§5 open item, default taken). Extra rows beyond §3.3:
  "Transmission used" (note: calculated/measured) and "Entrance / mean dose".
  The Compound 2 column of the dose rows holds notes. Assumptions and
  warnings are the tooltip of the section header (⚠ when there are warnings).
- State keys are named like the API parameters (§3.5), not as listed in §3.4:
  `contrast.dose = {flux_ph_s, flux_is_per_mm2, beam_width_mm,
  beam_height_mm, exposure_s, dose_limit_Gy, use_measured_transmission,
  measured_transmission}`. `_merge_state` fills it into old files; no schema
  bump. `gui/contrast_panel._DOSE_DEFAULTS` must equal
  `DEFAULT_STATE["contrast"]["dose"]` (tested).
- CSV: a "--- Radiation dose ---" section with the inputs, results, warnings
  and assumptions; omitted when the caller passes no `dose`.
- Docs screenshots: `scattering-contrast-01-window` regenerated (callout 6 =
  dose group, window 1120×1380); new `scattering-contrast-04-dose`.

## 9. Phase 3 as built (27-12-2026)

- `api.calc_radiation_dose(energy_keV, flux_ph_s, thickness_mm, ...)`.
  `thickness_mm` is positional and required: every tier needs it, and
  `tests/api/test_calculators.py` requires the schema's `required` list to
  equal the parameters without defaults.
- Second compound named as in `calc_contrast` (`formula_2`, `density_2`,
  `isotopes_2`, `vol_frac_1`), not `formula2` / `vol_frac_comp1` as in §3.5,
  so the two tools read alike. `vol_frac_1` has no default and is required
  with `formula_2` (`DOSE_MISSING_VOL_FRAC`); both densities are required
  for two compounds.
- Calculated T needs formula + density (`DOSE_NO_MASS` otherwise). Measured
  T with a formula but no density evaluates μ/ρ and μ_en/μ_tot at ρ = 1
  (they do not depend on ρ), so the packing-independent dose needs no
  density.
- Extra error codes beyond §3.5: `DOSE_MISSING_THICKNESS`,
  `DOSE_MISSING_VOL_FRAC`, `DOSE_NOT_COMPUTED` (core returned not computed,
  e.g. flux ≤ 0; the reason is in the message), `BAD_VALUE`. A beam area
  that disagrees with W × H is `DOSE_MISSING_BEAM`.
- Output adds `reported_as` and `sample` (echo of the sample inputs).
- No locked tool counts needed updating: the dispatcher builds the
  `calculators` category from `CALCULATOR_SCHEMA_BY_NAME`. The tool touches
  no files, so the path-free ZMQ profile serves it too.

## 10. Phase 4 as built (27-12-2026)

**Fluorescence escape (on by default).** §1.3 listed fluorescence as a
known overestimate; it turned out to be large for heavy elements: ZrO₂ at
21 keV, 1.8× (1 µm) to 1.14× (1 mm). Water and organics: < 10⁻⁵.

- Emission (`scattering_contrast.fluorescence_emission`): per element,
  Elam photoabsorption τ shared over shells by jump ratios (outermost last),
  × fluorescence yield ω_s × line energy / E, lines and intensities from
  `xraydb.xray_lines` (normalised per shell; lines < 100 eV dropped =
  counted absorbed). No cascades, no Coster–Kronig.
- Check: with every photon escaping, μ_en − Σc must equal NIST μ_en/ρ
  (NIST counts all fluorescence as leaving). Fe 10–60 keV and Cu: within
  1.4 %; Zr 20–80 keV: +1.4 to +4 %; Pb 15–80 keV: +0.1 to +4.3 %; Pb
  100 keV (above K): +7.5 %. Always high (missing cascades), so the dose
  stays an overestimate. Without escape: Zr 20 keV 2.0×, Pb 100 keV 2.7×.
  NIST values in `tests/test_radiation_dose_fluorescence.py`.
- Escape (`radiation_dose.slab_escape_probability(τ_in, τ_f)`, numpy):
  infinite slab, normal incidence, isotropic emission, either face;
  depth integral analytic, direction cosine by 128-point Gauss–Legendre.
  Only optical depths, so it works from a measured T without density
  (τ_f = τ_in·μ_f/μ_in from mass coefficients). Tests: semi-infinite
  formula ½[1 − r ln(1 + 1/r)], uniform-source formula [1 − 2E₃(τ)]/(2τ),
  brute-force double integral.
- Fluorescence reabsorbed outside the beam footprint is counted (infinite
  slab), so the correction is conservative.
- `compute_absorbed_share(phases, E, τ_in, fluorescence_escape)` is the one
  place the share is computed (panel, API, scan). `DoseResult` gains
  `fluorescence_escape_share` (None when not corrected); the core dose
  functions take it as an argument only to record it and pick the
  assumption text; the share itself is already in `mu_en_over_mu_tot`.
- For Matilda (phase 5): `slab_escape_probability` is numpy only; the
  emission lines need xraydb (same decision as μ_en).

**Dose vs energy.** `compute_anomalous_scan` adds `mu_en_1/2`,
`absorbed_share_sample`, `dose_per_fluence`, `dose_per_fluence_upper`
[Gy per ph/mm²] (`radiation_dose.dose_per_fluence`); NaN outside Elam for
the μ_en-based ones, the upper bound stays. The graph window's fourth plot
shows ×10¹² (Gy per 10¹² ph/mm², = the panel's default beam), log Y by
default. The scan matches the single-energy dose to 1e-10. Scan CSV and
HDF5 (write-only export, no reader in pyIrena) gain the arrays.

## 11. Phase 5 — Matilda port (planned 27-12-2026)

JIL decided xraydb becomes a Matilda dependency. Plan:
`~/GitHub/Matilda/plans/radiation_dose.md` (implemented by an agent in the
Matilda repo). Prerequisite **P0 is pyIrena-side**: move the xraydb code the
dose needs out of `scattering_contrast.py` (which also needs periodictable)
into `pyirena/core/radiation_dose_tables.py` (numpy + xraydb, works on
element weight fractions, imports `radiation_dose` relatively), make
`scattering_contrast.py` delegate with unchanged numbers, and add a sync
script for the two vendored files (`Matilda/matilda/dose/`). Facts found in
Matilda: no flux in ph/s (only I0 counts/gains) → first version records the
dose per 10¹² ph/mm²; slit gaps are in the raw metadata; no formula field.

### 11.1 P0 as built (27-12-2026)

- `pyirena/core/radiation_dose_tables.py` (`__version__` 1.0.0), numpy +
  xraydb, xraydb imported inside functions. Materials are partial densities
  `{element: ρ·wᵢ}`, so mixtures are dict merges. Public: `ELAM_RANGE_EV`,
  `MIN_LINE_EV`, `check_elam_energies_eV`, `chantler_range_eV`,
  `check_chantler_energies_eV`, `formula_weight_fractions` (xraydb
  `chemparse`; D/T as hydrogen with their own mass, via placeholder
  symbols), `resolve_material` (formula first, then `xraydb.find_material`,
  which also returns the tabulated density), `partial_densities`,
  `mu_energy_absorption`, `mu_chantler`, `shell_lines`,
  `fluorescence_emission`, `absorbed_share`, and `measured_dose_inputs`
  (formula, E, T) → `mu_tot_over_rho`, `mu_en_over_mu_tot`,
  `fluorescence_escape_share` (what `dose_from_measurement` takes).
- `radiation_dose.py` gains `__version__` 1.0.0 and a note on how it is vendored.
- `scattering_contrast.py`: `compute_mu_energy_absorption`,
  `fluorescence_emission` and `compute_absorbed_share` keep their signatures
  and call the tables through `_partial_densities(comp, scale)`. The phases
  merge into one partial-density dict, which is the same sum, so the numbers
  agree to rounding: 6e-16 relative over 145 results, covering single- and
  two-phase samples, the energy scan, measured T and the API calls.
  `_shell_lines` and `_MIN_LINE_EV` are gone from there.
- Atomic masses: the pyIrena compound path still uses periodictable; the
  tables' own formula parser uses xraydb masses. The two differ by < 1e-4 in
  every coefficient (tested), and Matilda reproduces the golden numbers
  within 2e-4.
- `scripts/sync_dose_modules.py`: status / `--write` / `--write --add` for
  `Matilda/matilda/dose/`, the `sync_raised_buttons.py` pattern.
- Matilda's flux (decided 27-12-2026, Matilda plan §4a) comes from the FX4 I0
  ion-chamber current through the Igor `IonChamber3.3.ipf` model, ported into
  Matilda as its own module. pyIrena is not involved; no change here.
