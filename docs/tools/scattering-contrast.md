(scattering-contrast)=
# Scattering Contrast Calculator

:::{admonition} At a glance
:class: tip

**Launch:** `pyirena-gui` → **Tools → Scattering Contrast**, or the **Scattering Contrast
Calculator** button. Standalone: `pyirena-contrast`. \
**Python:** `pyirena.api.calc_contrast(...)`, `calc_compound(...)`,
`calc_contrast_energy_scan(...)`, `calc_radiation_dose(...)`. \
**MCP:** `pyirena_call` with the category `"calculators"` tools (`calc_contrast`,
`calc_compound`, `calc_contrast_energy_scan`, `calc_radiation_dose`, `lookup_element`,
`list_compound_library`, `load_compound`). \
**Igor equivalent:** {doc}`Irena Scattering contrast calculator <igor:Irena/ScatteringContrastCalculator>`
:::

The **Scattering Contrast Calculator** computes X-ray and neutron scattering length
densities (SLDs) and the contrast between two user-defined compounds (a phase and a
matrix/solvent). It is a **support / experiment-planning tool** — it does not analyse
measured data, but helps you predict whether a measurement will produce detectable
signal and at which X-ray energy anomalous contrast matching or enhancement is useful.
It also estimates the [radiation dose](#scattering-contrast-dose) the beam delivers to the
sample. No loaded dataset is required — the tool is always available.

This tool is ported from the Igor Pro `IR1K_ScattContrast.ipf` module of the Irena package.

(scattering-contrast-window)=
## The window

```{figure} img/scattering-contrast/scattering-contrast-01-window.png
:alt: Scattering Contrast Calculator with magnetite (Fe3O4, 5.17 g/cm³) as compound 1 and water as compound 2 after Calculate. Compound editors, calculation parameters and energy scan range on the left; the results table with molecular properties, SLDs and contrasts on the right. Numbered circles mark the parts described in the legend.

The calculator after **Calculate** for magnetite particles in water at 12 keV, with the
default beam (10¹² ph/s on 1 × 1 mm for 1 s). The window is shown taller than its default
size so that no control is scrolled out of view.
```

The left scroll panel defines both compounds and controls all calculations. The right
panel shows the results table. A separate floating **Graph Window** (opened by the
Energy Scan button or the *Show Graphs* button) shows energy-dependent plots.

1. **Compound 1 (Phase)**: Name, Formula (**Parse ▸**), Mode, Density and **Set Vacuum**.
2. **Neutron Isotope Selection** for compound 1.
3. **Saved Compounds Library** and **Export to File… / Import from File…**.
4. **Compound 2 (Matrix / Solvent)**: the same controls as compound 1.
5. **Calculation Parameters**: X-ray energy, sample thickness, volume fraction of compound 1.
6. **Radiation Dose**: flux, beam size, exposure time, dose limit, measured transmission.
7. **Energy Scan Range**: start, end, number of points.
8. **Calculate** and **Energy Scan**.
9. **Results table** (read-only, right-click to copy).
10. **Status line**: the energy, the two contrasts and the dose of the last calculation.
11. **Export Results CSV**, **Export Scan CSV**, **Save Scan HDF5**.
12. **Show Graphs**: brings the energy-scan graph window to the front.

(scattering-contrast-workflow)=
## Typical workflow

The steps compute the contrast of magnetite (Fe₃O₄, 5.17 g/cm³) nanoparticles in water, then
scan the energy across the Fe K edge (7.11 keV).

1. **Open the tool** from the Data Selector or with `pyirena-contrast`. No data are needed.
2. **Define compound 1.** Name `magnetite`, Formula `Fe3O4`, Mode *Atomic formula*, Density
   `5.17`. Click **Parse ▸** to fill the **Neutron Isotope Selection** table.
3. **Define compound 2.** Name `water`, Formula `H2O`, Density `1.0`. (Click **Set Vacuum**
   instead when you only care about the SLD of a single material.)
4. **Set the calculation parameters.** X-ray energy 12 keV, sample thickness 1 mm, volume
   fraction 0.01 (the defaults).
5. **Click Calculate.** The results table fills with SLDs, contrasts and the anomalous values
   at 12 keV; the status line repeats the two contrasts. The X-ray contrast (Δρ)² in
   10²⁰ cm⁻⁴ is exactly what the **Size Distribution** and **Modeling** tools want for their
   `contrast` parameter.
6. **Scan the energy.** Set the Energy Scan Range to 6.5–8.0 keV with 300 points and click
   **Energy Scan**. The graph window shows the dip of the anomalous contrast and the jump of
   magnetite's absorption at the Fe K edge.

   ```{figure} img/scattering-contrast/scattering-contrast-02-energy-scan.png
   :alt: Graph window after an energy scan from 6.5 to 8.0 keV for magnetite in water: anomalous X-ray contrast with a sharp dip at 7.11 keV, magnetite linear absorption jumping at the edge, and the transmissions of both compounds and of the sample.

   Energy scan across the Fe K edge for magnetite in water.
   ```

7. **Keep the result.** **Export Results CSV** saves the table; **Save** in the Saved
   Compounds Library stores a compound for next time. See
   [Results and outputs](#scattering-contrast-results).

(scattering-contrast-controls)=
## Controls

(scattering-contrast-compounds)=
### Compound definition

Each compound is defined by four fields:

| Control | Meaning | Default | Tips |
|---|---|---|---|
| **Name** | Human-readable label (appears in the results table header) | empty | |
| **Formula** | Chemical formula or composition string (see modes below) | `H2O` (compound 1), empty (compound 2) | |
| **Parse ▸** | Populate the **Isotope Selection** table from the current formula without running a full calculation | | Useful to set isotope choices before clicking Calculate |
| **Mode** | How the formula is interpreted | Atomic formula | |
| **Density** | Bulk density in g/cm³ | 1.0 (compound 1), 0 (compound 2) | |
| **Set Vacuum** | Set the compound to empty space (zero SLD) — useful when you only care about the SLD of a single material | | Empty formula, density = 0 |

#### Atomic formula  *(e.g. H2O, Fe3O4, SiO2, Ca5(PO4)3OH)*

Enter a standard chemical formula. Element symbols are capitalised; numbers give the
count of each atom per formula unit. Parentheses are supported. The formula is parsed
by the `periodictable` library.

Examples:
```
H2O          → water
SiO2         → silica
Fe3O4        → magnetite
Ca5(PO4)3OH  → hydroxyapatite
```

#### Wt-fractions of elements  *(e.g. Au0.35Ag0.65)*

Numbers immediately after element symbols are interpreted as **mass fractions** (not
counts). All fractions must sum to 1. The tool converts them to molar ratios
internally.

Examples:
```
Au0.35Ag0.65          → 35 wt% gold, 65 wt% silver alloy
Pb0.5Sn0.3Cu0.2       → Pb/Sn/Cu alloy by weight
```

#### Wt-fractions of compounds  *(e.g. Y2O3:0.10 ZrO2:0.90)*

Tokens are `CompoundFormula:fraction` separated by spaces. Each token contributes
proportionally to the composite. Useful for oxide mixtures, glasses, and ceramics.

Examples:
```
Y2O3:0.10 ZrO2:0.90     → 10 wt% yttria-stabilised zirconia
SiO2:0.72 Al2O3:0.28    → silica-alumina mix
```

(scattering-contrast-isotopes)=
### Isotope selection (neutrons)

The **Neutron Isotope Selection** table (collapsible) lists every element found in the
formula. Each element has a drop-down with:

- **natural (default)** — uses the natural-abundance coherent scattering length b_c
- Named isotopes — e.g. `2  [b_c = −3.739 fm]` for deuterium

Selecting an isotope affects only neutron calculations (SLD, contrast, neutron b).
X-ray calculations always use the natural atomic number Z.

**Common use case:** switch H → ²H (deuterium) to model D₂O solvent or deuterated
polymers.

(scattering-contrast-parameters)=
### Calculation parameters and energy scan

| Control | Meaning | Default | Tips |
|---|---|---|---|
| **X-ray energy** | Energy for anomalous X-ray calculations (keV). Does not affect free-electron SLD. | 12.000 keV | |
| **Sample thickness** | Thickness in mm used to compute transmission T = exp(−μ·d). | 1.000 mm | |
| **Vol. frac. compound 1** | Volume fraction of Compound 1 in the mixed sample. Used to compute the *combined* sample transmission. | 0.0100 | |
| **Start energy / End energy / Number of points** | The **Energy Scan Range** | 5.00 keV / 25.00 keV / 500 | |
| **Calculate** | Compute SLDs, contrast, and anomalous corrections at the specified X-ray energy | | Fills the results table |
| **Energy Scan** | Compute anomalous contrast and transmission across the full range | | Opens the graph window |

(scattering-contrast-dose-controls)=
### Radiation dose

The dose is computed with every **Calculate**, for the sample defined above: compound 1 at
its volume fraction in compound 2, with the thickness and energy of *Calculation
Parameters*. See [Radiation dose](#scattering-contrast-dose) for what the numbers mean.

| Control | Meaning | Default | Tips |
|---|---|---|---|
| **Flux on sample** | Photons per second on the sample, e.g. `1e12` or `3.5e13` | 1e12 ph/s | Take it from the beamline (ion chamber or diode); it cannot be guessed |
| **Flux is per mm²** | The flux is a flux density in ph/s/mm²; the beam size is not needed | off | The dose does not depend on the beam size then; the irradiated mass is per mm² |
| **Beam W × H** | Illuminated sample area, width × height | 1 × 1 mm | Slit-defined beam: mean dose over the area. Gaussian beam: enter 1.065·FWHM for each size (area 1.133·FWHMx·FWHMy) and the result is the **peak** dose |
| **Exposure time** | Total exposure of this sample spot | 1 s | 0 gives rates only |
| **Dose limit** | A dose you do not want to exceed; the table shows the time to reach it | 1000 Gy | Proteins in solution at room temperature: about 0.3 kGy (RNase) to 7–10 kGy (BSA) |
| **Use measured transmission T =** | Use a measured sample transmission instead of the calculated one | off, 0.5 | The mass in the beam then comes from the measurement (right for powders); see [measured transmission](#scattering-contrast-dose-measured) |
| **Subtract escaping fluorescence** | Fluorescence that leaves the sample is not counted as dose | on | Matters only for heavy elements above an absorption edge; see [fluorescence escape](#scattering-contrast-dose-fluorescence) |

With the defaults the dose reads as "dose per 10¹² photons per mm² per second".

(scattering-contrast-library)=
### Compound library

Each compound editor has a **Saved Compounds Library** section backed by a single HDF5
file at `~/.pyirena/contrast_compounds.h5`.

| Button | Action |
|--------|--------|
| **↻** | Refresh the drop-down from the library file |
| **Load** | Load the selected compound into this slot |
| **Save** | Save the current compound definition to the library (prompts for name) |
| **Del** | Delete the selected compound from the library |

The library file is shared between both compound slots and persists between sessions.

(scattering-contrast-file-exchange)=
### File-based export / import of compounds

These buttons let you share compound definitions between computers or with colleagues.

**Export to File…** saves the current compound definition to a portable HDF5 file you choose.

- If the file **does not exist** it is created.
- If the file **already contains compounds**, a dialog asks whether to
  **Append** the new compound to the file or **Replace** the entire file.
- The status bar reports how many compounds are in the file after saving.

You can build up a shared library by exporting multiple compounds to the same file.

**Import from File…** loads a compound from a shared HDF5 file into this slot.

- If the file contains **one compound**, it is loaded immediately (no dialog).
- If the file contains **multiple compounds**, a dialog lets you either:
  - **Load Selected into Slot** — loads the highlighted compound into this compound slot.
  - **Add All to Local Library** — copies every compound from the file into the local
    library (`~/.pyirena/contrast_compounds.h5`) without loading into a slot.
- After loading into a slot, you are offered the option to also add the compound to
  the local library.

% SCREENSHOT scattering-contrast-03-import-dialog: Import from File… on a file holding several
% compounds — the "Load Selected into Slot / Add All to Local Library" dialog (needs a prepared
% compounds file and a modal dialog; take by hand).

(scattering-contrast-graphs)=
### Energy-scan graph window

A floating **Graph Window** opens automatically after **Energy Scan**, showing four plots:

| Plot | Content |
|------|---------|
| X-ray Contrast (Δρ)² | Anomalous contrast vs energy [keV] |
| Linear absorption μ | μ [cm⁻¹] for Compound 1 (red) and Compound 2 (blue) |
| Transmission | T for Compound 1, Compound 2, and Sample |
| Dose per 10¹² ph/mm² | [Radiation dose](#scattering-contrast-dose) of the sample (solid) and the Eq. 10 upper bound (dashed) for a fluence of 10¹² ph/mm², i.e. the panel's default beam (10¹² ph/s on 1 mm² for 1 s). Scale it by your fluence. Log Y by default |

**Crosshair cursor** — move the mouse over any plot to see the energy and Y value in
the readout at the bottom of the window. All three plots share the same X axis; the
vertical crosshair line moves across all plots simultaneously.

**Log Y axis** — the two top checkboxes toggle a logarithmic Y scale on the contrast plot
and on the dose plot.

**Export** — right-click on any of the three plots for the standard menu:
*Copy graph to clipboard*, *Save graph as image…* (PNG/JPEG/SVG), *Save whole
window as image…*, *Save curve data as CSV…* and *Save as Igor Pro ITX…*. The
energy-scan curves previously could only be saved as JPEG or via the *Export
Scan CSV* button.

Click **Show Graphs** at any time to bring the graph window back to the front.

% CHECK(Jan): the linear-absorption axis in the graph window is labelled "(kcm⁻¹)"
% (pyqtgraph SI prefix on cm⁻¹), while this table says μ [cm⁻¹].

(scattering-contrast-results)=
## Results and outputs

Nothing is written into a data file: the results are the table, the scan and the files you
export. Click **Calculate** to fill the right-hand results table with:

### Molecular properties

| Row | Units | Notes |
|-----|-------|-------|
| Molecular weight | g/mol | Sum of atomic masses for one formula unit |
| Weight / formula unit | g | M / N_A |
| Formula units / cm³ | cm⁻³ | ρ N_A / M |
| Electrons / formula unit | — | Σ n_i Z_i |
| Electrons / cm³ | cm⁻³ | electrons per formula unit × formula units/cm³ |
| Volume / formula unit | cm³ | M / (ρ N_A) |

### X-ray SLD (free electron)

Computed from the number of electrons per unit volume using the classical electron
radius r_e = 2.818 fm. Independent of energy.

| Row | Units |
|-----|-------|
| X-ray SLD | 10¹⁰ cm⁻² |
| X-ray SLD / gram | 10¹⁰ cm/g |

### Neutron SLD

Computed from coherent scattering lengths b_c (using your isotope selections).

| Row | Units |
|-----|-------|
| Total neutron b | cm (per formula unit) |
| Neutron SLD | 10¹⁰ cm⁻² |
| Neutron SLD / gram | 10¹⁰ cm/g |

### Contrast

| Row | Units | Notes |
|-----|-------|-------|
| X-ray contrast (Δρ)² | 10²⁰ cm⁻⁴ | Free-electron X-ray, energy-independent |
| Neutron contrast (Δρ)² | 10²⁰ cm⁻⁴ | |
| X-ray / Neutron ratio | — | Useful for SAXS vs SANS comparison |

### Anomalous X-ray (Chantler tables)

These rows use `xraydb` Chantler tables at the specified energy.

| Row | Units | Notes |
|-----|-------|-------|
| X-ray SLD (anomalous) | 10¹⁰ cm⁻² | One value per compound |
| Linear absorption μ | cm⁻¹ | One value per compound |
| Transmission (compound) | — | T = exp(−μ · d) for the pure compound |
| Sample transmission | — | Combined T using the volume fraction setting |
| X-ray contrast (anomalous) (Δρ)² | 10²⁰ cm⁻⁴ | Using anomalous SLDs |

### Radiation dose

The sample value is in the Compound 1 column; the Compound 2 column holds a note.
Hover over the section header for the assumptions and warnings of this calculation
(a ⚠ in the header means there are warnings).

| Row | Units | Notes |
|-----|-------|-------|
| Energy absorption μ_en | cm⁻¹ | One value per compound (Elam tables + Klein–Nishina) |
| Transmission used | — | *calculated* (Chantler, as in the row above) or *measured* |
| Attenuated fraction (1 − T) | — | Fraction of the beam removed by the sample |
| Absorbed share μ_en/μ_tot | — | Part of the attenuation that stays in the sample |
| Absorbed fraction | — | (1 − T)·μ_en/μ_tot |
| Fluorescence escape share | — | Part of the absorbed energy that leaves as fluorescence and was subtracted (*not corrected* when the box is off) |
| Irradiated mass | mg | Mass in the beam |
| Dose rate | Gy/s | |
| **Dose for exposure** | Gy | The headline result |
| Eq. 10 upper bound | Gy | Literal Eq. 10 of Möller et al. (2019), with (1 − T) |
| Energy per volume | J/cm³ | Divided by the density in g/cm³ it gives kGy |
| Time to dose limit | s | Exposure that reaches the *Dose limit* |
| Entrance / mean dose | — | μd/(1 − T); how much more dose the entrance face gets |

```{figure} img/scattering-contrast/scattering-contrast-04-dose.png
:alt: Radiation dose rows of the results table for 1 mm of water at 21 keV with 1e13 photons per second on 0.8 by 0.8 mm for 1 s: transmission 0.9304, absorbed share 0.65, dose 2378 Gy, Eq. 10 upper bound 3660 Gy, energy per volume 2.378 J/cm³.

Dose rows for 1 mm of water at 21 keV, 10¹³ ph/s on 0.8 × 0.8 mm, 1 s.
```

### Copying values from the tables

Both the results table and the **Neutron Isotope Selection** table use the
standard pyIrena table behaviour:

- Click any cell to select it; Ctrl+click or Shift+click for several.
- **Ctrl+C** copies the selection as tab-separated text (pastes into Excel,
  Igor Pro, Origin). **Ctrl+Shift+C**, or right-click → *Copy with Column
  Headers*, includes the headers.
- With nothing selected, Ctrl+C (or right-click → *Copy Whole Table*) copies
  the entire table — for the isotope table this includes the isotope chosen in
  each drop-down.
- Right-click → **Save as CSV…** is the same export as the *Export Results CSV*
  button.

Column sorting is intentionally not enabled here: the results rows are grouped
under section headers, which a sort would scramble.

### Exporting results

| Button | Output |
|--------|--------|
| **Export Results CSV** | Compound properties, contrast values and the radiation dose (with its assumptions and warnings) in a readable CSV table |
| **Export Scan CSV** | Energy scan arrays (E, SLD, μ, T) as a CSV spreadsheet |
| **Save Scan HDF5** | Energy scan arrays plus compound definitions in an HDF5 file |

(scattering-contrast-scripting)=
## From Python or AIDA

The same calculations are available headlessly through `pyirena.api`, and
over MCP through the dispatcher's `calculators` category — so an AI agent
can compute a contrast without you opening this panel. The physics is
identical; this panel and the api call the same
`pyirena/core/scattering_contrast.py` functions.

::::{tab-set}
:::{tab-item} Python
```python
from pyirena import api

api.calc_contrast("TiO", 4.95, "Ti2O3", 4.49)
# -> {"xray_contrast": 11.63, "neutron_contrast": 0.76,
#     "compound_1": {"xray_sld": 39.46, ...},
#     "compound_2": {"xray_sld": 36.05, ...}, ...}

api.calc_compound("SiO2", 2.2, energy_keV=12.0)   # one material, anomalous
api.calc_contrast_energy_scan("TiO", 4.95, "Ti2O3", 4.49,
                              e_start_keV=4.5, e_end_keV=5.5)
api.lookup_element("Ti")

# Radiation dose: 1 mm water, 21 keV, 1e13 ph/s on 0.8 × 0.8 mm, 10 s
api.calc_radiation_dose(21.0, 1e13, beam_width_mm=0.8, beam_height_mm=0.8,
                        exposure_s=10, formula="H2O", density=1.0,
                        thickness_mm=1.0, dose_limit_Gy=1000)
# -> {"dose_Gy": 23784, "dose_upper_Gy": 36600, "time_to_limit_s": 0.42,
#     "reported_as": "dose", "warnings": [], "assumptions": [...], ...}

# With a measured transmission; formula and density are optional
api.calc_radiation_dose(21.0, 1e13, beam_area_mm2=0.64, thickness_mm=1.0,
                        measured_transmission=0.93, formula="H2O")
```

Compounds you save in the [compound library](#scattering-contrast-library) are
readable from there too, via `api.list_compound_library()` and
`api.load_compound(name)`. Saving and deleting stay panel-only — the api
surface is deliberately read-only so an agent cannot alter your library.

The returned `xray_contrast` is (Δρ)² in 10²⁰ cm⁻⁴, which is exactly what
the **Size Distribution** and **Modeling** tools want for their `contrast`
parameter, so the value transfers directly into a fit.
:::
:::{tab-item} AIDA / MCP
Ask in plain language, for example *"What is the X-ray and neutron contrast of magnetite
(5.17 g/cm³) in water?"* The agent calls `pyirena_call` with `calc_contrast`; for one material
`calc_compound`, for an energy dependence `calc_contrast_energy_scan`. *"What dose does
1 mm of water get at 21 keV with 10¹³ ph/s on 0.8 × 0.8 mm for 10 s?"* calls
`calc_radiation_dose`; the agent asks for the flux and beam size if you do not give
them. See
[ai_tools_reference.md](../reference/ai-tools-reference.md) for the agent-facing tool
descriptions.
:::
::::

This group needs the `pyirena[contrast]` extra (`periodictable` +
`xraydb`); it is included in both `pyirena[gui]` and `pyirena[mcp]`. See the
[Physics reference](#scattering-contrast-physics) below for the equations behind these
numbers.

(scattering-contrast-physics)=
## Method notes

### X-ray SLD — free electron approximation

```
r_e = 2.8179 × 10⁻¹³ cm        (classical electron radius)
N_A = 6.0221 × 10²³ mol⁻¹

N_e = Σ nᵢ Zᵢ                   electrons per formula unit
n   = ρ N_A / M                  formula units / cm³

ρ_xray = N_e × n × r_e          [cm⁻²]  → divide by 10¹⁰ → [10¹⁰ cm⁻²]
```

Energy-independent; uses atomic number Z (not anomalous factors).

### X-ray SLD — anomalous (Chantler)

```
f1ᵢ(E) = xraydb.f1_chantler(element, E_eV)   (includes Z)
ρ_anom = n × r_e × Σ nᵢ f1ᵢ(E)
```

### Neutron SLD

```
bᵢ = periodictable[element].neutron.b_c       [fm = 10⁻¹³ cm]
     (isotope: e.g. periodictable.H[2].neutron.b_c)
B_total = Σ nᵢ bᵢ × 10⁻¹³                    [cm/formula unit]
V = M / (ρ N_A)                               [cm³/formula unit]

ρ_neutron = B_total / V                       [cm⁻²]
```

### Contrast

```
(Δρ)²_xray   = (ρ₁_xray  − ρ₂_xray )²       [10²⁰ cm⁻⁴]
(Δρ)²_neut   = (ρ₁_neut  − ρ₂_neut )²       [10²⁰ cm⁻⁴]
(Δρ)²_anom   = (ρ₁_anom  − ρ₂_anom )²       [10²⁰ cm⁻⁴]
```

### Linear absorption and transmission

```
μ_mass,i = xraydb.mu_chantler(element, E_eV)   [cm²/g]
w_i      = nᵢ Mᵢ / M                           weight fraction
μ_linear = ρ × Σ w_i μ_mass,i                  [cm⁻¹]
T        = exp(−μ_linear × d_cm)               [dimensionless]
```

`d_cm` = sample thickness in cm (convert from the *Sample thickness* field in mm).

(scattering-contrast-dose)=
## Radiation dose

The dose is the energy the sample absorbs per unit mass, in gray (Gy = J/kg). It is the
mean over the irradiated volume, from Möller et al. (2019), Eq. 10:

```
D = Φ · E · (1 − T) · t / (ρ · d · A)          [Gy]

Φ  flux on the sample [ph/s]       E  photon energy [J]
T  sample transmission             t  exposure time [s]
ρ  density [g/cm³ → kg]            d  thickness       A  illuminated area
```

### Why (1 − T) is corrected

(1 − T) is the fraction of the beam the sample *removes*, not the fraction it *absorbs*.
Elastically scattered photons leave the sample, and so do Compton photons with most of
their energy. The absorbed fraction is

```
f_abs = (1 − T) · μ_en / μ_tot
```

where μ_en is the energy-absorption coefficient. For water μ_en/μ_tot is 0.95 at 8 keV,
0.88 at 12 keV, 0.65 at 21 keV and 0.20 at 40 keV, so at 21 keV the literal Eq. 10
overstates the dose about 1.6×. pyIrena reports the corrected dose as the headline and
the literal Eq. 10 as the upper bound; the bound never underestimates.

μ_en comes from the Elam tables in `xraydb`: photoabsorption plus incoherent scattering
times the mean fraction of the photon energy the Compton electron receives
(Klein–Nishina). This reproduces the NIST μ_en/ρ of water within 1.3 % from 8 to 80 keV.
For samples with heavy elements, see the fluorescence correction below.
μ_tot for the ratio is from the same tables, so the ratio is self-consistent. The
transmission itself stays the Chantler value shown in the *Anomalous X-ray* rows. For a
two-phase sample, the density and both coefficients are weighted by volume fraction, like
the sample transmission.

The **energy per volume** w = Φ·E·t·f/(d·A) [J/cm³] needs no density. Divided by ρ in
g/cm³ it gives the dose in kGy; numerically, J/cm³ equals kGy for ρ = 1 g/cm³.

(scattering-contrast-dose-fluorescence)=
### Fluorescence escape

Above an absorption edge of a heavy element, part of the absorbed energy is re-emitted as
fluorescence, and part of that leaves the sample. That energy is not dose. For ZrO₂ at
21 keV, Zr K fluorescence carries about half of the absorbed energy. Counting it as
absorbed overstates the dose 1.8× for a 1 µm sample, 1.4× for 50 µm and 1.14× for 1 mm
(a thick sample reabsorbs more of it). With **Subtract escaping fluorescence** on (the
default), pyIrena subtracts what escapes:

- **Emission.** For each element, the photoabsorption is shared between the K, L and M
  shells by their edge jump ratios. Each shell emits with its fluorescence yield, at its
  line energies (from `xraydb`). With every photon escaping, this reproduces the NIST
  μ_en/ρ within 1.4 % for Fe and Cu, and within 2–4 % for Zr and Pb below the Pb K edge.
  Without the correction it is up to 2× too high for Zr at 20 keV.
- **Escape.** The sample is treated as a flat slab with the beam at normal incidence.
  Each fluorescence photon is emitted in a random direction where the beam was absorbed,
  and it escapes through the front or back face unless the sample reabsorbs it on the way.
  Only the optical depths μd enter, so no density is needed and a measured transmission
  can be used.

The **Fluorescence escape share** row gives the subtracted part. Water, proteins and
polymers are not affected (shares below 10⁻⁵). What the model leaves out: fluorescence
reabsorbed in the sample *outside* the beam footprint is still counted, and cascades
(an L vacancy left by a K line) and Coster–Kronig transitions are ignored. All of
these keep the dose an overestimate, never an underestimate.

(scattering-contrast-dose-measured)=
### Using a measured transmission

With **Use measured transmission**, the mass per area in the beam is −ln T / (μ/ρ) from the
composition instead of ρ·d. That does not depend on how densely the sample is packed, so it
is right for powders and porous samples. The absorbed share μ_en/μ_tot still comes from the
composition. What is reported depends on what is known:

| Known | Reported |
|---|---|
| Composition (formula), with or without density | Dose, plus the Eq. 10 upper bound |
| Density only | Eq. 10 upper bound only (in the API; the panel always has a formula) |
| Nothing (both compounds vacuum) | Energy per volume only, no Gy |

If the measured T is above 0.98, (1 − T) is dominated by the error of the transmission
measurement. With composition and density known, pyIrena then calculates T from them and
the thickness instead, and says so in the warnings.

### Limitations

- **Fluorescence** escaping through the sample faces is subtracted (unless switched off);
  fluorescence reabsorbed outside the beam footprint is still counted, so the dose remains
  a modest overestimate. See [fluorescence escape](#scattering-contrast-dose-fluorescence).
- **Mean vs peak dose.** For a slit-defined (top-hat) beam the result is the mean dose
  over the area. For a Gaussian beam, A = 1.133·FWHMx·FWHMy gives the **peak** dose.
- **Thick samples** get more dose at the entrance face than the mean: μd/(1 − T) times,
  shown as *Entrance / mean dose* (warning above 1.5).
- **Container walls** are ignored; their absorption is not sample dose. A beam larger than
  the sample is not handled: A is the illuminated sample area.
- This is a **physical dose**, not a damage prediction. Dose-rate effects, heating and
  convection in liquids are not modelled. Critical doses depend on the sample; for
  proteins in solution at room temperature they range from about 0.3 kGy (RNase) to
  7–10 kGy (BSA) (Möller et al. 2019 and the work it cites).

## References

- X-ray anomalous factors and absorption: Chantler tables, through the `xraydb` package.
- Neutron coherent scattering lengths: the `periodictable` package.
- Radiation dose: Möller et al., *IUCrJ* **6**, 794–803 (2019), Eq. 10, after Meisburger
  et al. (2013). Fluorescence yields, edge jump ratios and line energies: `xraydb`.
  Energy absorption: Elam tables (W. T. Elam, B. D. Ravel, J. R. Sieber,
  *Radiat. Phys. Chem.* **63**, 121 (2002)) via `xraydb`; NIST X-ray mass
  energy-absorption coefficients (J. H. Hubbell and S. M. Seltzer) for the check.
