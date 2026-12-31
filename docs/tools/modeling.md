(modeling)=
# Modeling

:::{admonition} At a glance
:class: tip

**Launch:** `pyirena-gui` → **Models → Modeling**, or select one or more HDF5 files in the Data
Selector and click **Modeling (GUI)** (orange button, row 4). Standalone: `pyirena-modeling`, or
`python -m pyirena.gui.modeling_panel path/to/file.h5`. \
**Python:** `pyirena.batch.fit_modeling(data_file, config_file)`, or `pyirena.api.control`
(`select_modeling_model`, `add_population`, `run_modeling_fit`, …). \
**MCP:** `pyirena_ctrl_open_dataset`, then the category `"modeling"` tools through
`pyirena_call`; `pyirena_read_modeling` reads stored results. \
**Igor equivalent:** {doc}`Irena Modeling <igor:Irena/Modeling>` and
{doc}`its model description <igor:Irena/ModelingModels>`
:::

The Modeling tool performs parametric forward-modeling of small-angle scattering data.
It sums contributions from up to 10 independent **populations**, each of which can be a
Size Distribution, a Unified Fit Level (Beaucage equation), a Diffraction Peak,
a Guinier-Porod Level, a Mass Fractal, or a Surface Fractal.
The total model I(Q) is fitted to experimental data using non-linear least squares.

Unlike the Sizes tool (which inverts the scattering matrix to recover a size distribution),
the Modeling tool works **forward**: you define a parametric model and fit its parameters
to the data. This gives you full control over the physical model and meaningful uncertainties
for each parameter.

Typical use cases:
- Multi-population systems (e.g., small primary particles + large agglomerates)
- Systems where a power-law or Guinier term is needed alongside a size distribution
- Fitting diffraction peaks on top of a smooth scattering background
- Mixed morphologies (e.g., spheres + cylinders modeled as two populations)

(modeling-window)=
## The window

```{figure} img/modeling/modeling-01-window.png
:alt: Modeling window after a two-population fit of modeling_sizedist_plus_unified.h5. Controls on the left with the P1 tab showing a log-normal sphere population; on the right the I versus Q graph with data and total model, the residuals, and the size distribution of P1 by volume and by number. Numbered circles mark the parts described in the legend.

The Modeling window after a fit of `validationData/modeling/modeling_sizedist_plus_unified.h5`:
P1 log-normal spheres, P2 a Unified Fit Level, flat background.
```

1. **Data file**: the loaded file; **Open…** picks another (or drop a file on the panel).
   **« Series** opens the [Series drawer](../guides/series.md) to step through a folder of files.
2. **Slit smeared** and slit length **SL**: see [Slit smearing](#modeling-slit-smearing).
3. **Q fit range**: Q min and Q max, the same values as the two cursors in the graph.
4. **No limits?**: unconstrained fitting.
5. **Population tabs P1–P10**: one population per tab (see [Population tabs](#modeling-population-tabs)).
6. **Background** and its **Fit** box, with **Fit B/P btwn cursors** and **Fit Flat btwn cursors** below.
7. **Fit** method (Standard or Global) and **cores** for the global search.
8. **Graph Model**, **Fit** and **Fix limits?**.
9. **Fit Results**: χ², χ²/dof and DOF.
10. **Result buttons**: annotate the graph, revert, store, save and load setups, reports, reset.
11. **Passes**, **cores** and **Calc. Uncertainty (MC)**.
12. **I(Q) plot**: data, total model, individual populations, cursors.
13. **Residuals plot** (rescaled, see [Fit quality](#modeling-fit-quality)).
14. **Size Distribution plot**: volume (solid) and number (dotted) distributions of size-distribution populations.
15. **Status bar**: the result of the last fit, with the fit-quality metrics.

The tool opens with the last-used file pre-loaded and all settings restored from the
previous session.

(modeling-workflow)=
## Typical workflow

The steps use `validationData/modeling/modeling_sizedist_plus_unified.h5`: log-normal spheres
(median 30 Å, sdeviation 0.3, scale 0.005, contrast 100) plus a Unified level (G = 20 000 cm⁻¹,
Rg = 4000 Å, P = 3.5) on a background of 0.01 cm⁻¹ (see `validationData/README.md`).

1. **Load data** and open Modeling.
2. **Set up P1**: **Population type** Size Distribution, **Distribution** Log-Normal, **Shape**
   Sphere, **Contrast** 100; start values Mean Size 40, Sdeviation 0.3, Volume fraction 0.002. **Graph
   Model** shows how far the start is from the data.

   ```{figure} img/modeling/modeling-02-population-tab.png
   :alt: Modeling window with the P1 tab set to a log-normal sphere population with Mean Size 40, after Graph Model; the total model lies below the data at low Q and is shifted at high Q.

   P1 and P2 set up with rough start values, after **Graph Model**.
   ```

3. **Set up P2**: tick **Use P2**, **Population type** Unified Fit Level, G 1e4, Rg 3000,
   B 1e-8, P 3.5 (P held fixed).
4. **Set the background** to 0.01 and tick its **Fit** box.
5. **Fit** with the Standard (local) method. Unchecked "Fit?" parameters are held fixed.
6. **Check the result**: flat residuals, χ²/dof near 1, then **Show individual?** to see one
   population at a time and **Results to graph** for the derived values.

   ```{figure} img/modeling/modeling-03-fit-result.png
   :alt: Graph area after the fit with Results to graph and Show individual for P2: total model through the data, the P2 Unified level as a red dashed curve, a text box of derived values, flat residuals, and the P1 size distribution.

   After **Fit**: χ²/dof = 1.04, P1 mean size 30.0 Å, volume fraction 0.0050, P2 Rg ≈ 4000 Å.
   ```

7. **Estimate uncertainties** with **Calc. Uncertainty (MC)**, then **Store in File**.

% SCREENSHOT modeling-04-real-data: a multi-population fit (e.g. size distribution + Unified
% level, or with a diffraction peak) on real data from testData/ (Jan picks), Show individual on.

(modeling-controls)=
## Controls

(modeling-fitting-controls)=
### Fitting controls

| Control | Meaning | Default | Tips |
|---|---|---|---|
| **Background** | Flat additive background [cm⁻¹]; check **Fit** to optimize it | 0.0 | |
| **Fit** (method) | Selector to the right of Background: **Standard (local)** or **Global (DE→local)** — see [Fit method](#modeling-fit-method) | Standard (local) | |
| **cores** | Worker processes for the global search | 1 | Enabled only for Global with finite limits |
| **Fit B/P btwn cursors** | Prefit the active Unified-Level population's power-law B·Q⁻ᴾ between the cursors | | Only for Unified Fit Level populations; with P's "Fit?" unchecked only B is fitted |
| **Fit Flat btwn cursors** | Prefit the flat Background between the cursors (median of I − model, or median I if no model yet) | | |
| **No limits?** | When checked, fitting is unconstrained (Nelder-Mead); unchecked uses TRF with bounds | off | |
| **Q min / Q max** | Q range for fitting. Type a value and press Return, or drag the vertical cursor lines in the graph — the two stay in sync. Entries are validated (positive, distinct), swapped if reversed, and clamped to the data's Q range. | | |
| **Autoupdate?** | Recompute and graph the model when a parameter changes | off | Leave off for slow models |
| **Show individual?** | Overlay the curve of the population in the selected tab | off | Switch tabs to inspect another population |
| **Graph Model** | Compute and display the forward model without fitting | | |
| **Fix limits?** | Set every fit limit to ≈0.2×…5× the current value (clamped to valid ranges) — a quick way to bound a constrained or global fit | | |
| **Fit** | Run optimization and update all parameters | | |
| **Revert back** | Restore all parameters to the state they were in just before the last **Fit** run | | |
| **Reset to Defaults** | Reset all parameters to factory defaults | | |

**Fit parameters:** Each population has "Fit?" checkboxes per parameter. Unchecked
parameters are held fixed during optimization. This lets you fix physically known
quantities (e.g. P=4 for Porod scattering) while fitting others.

**Fitting algorithm:**
- With limits: `scipy.optimize.least_squares` with Trust Region Reflective (TRF)
- No limits: `scipy.optimize.minimize` with Nelder-Mead

(modeling-population-tabs)=
### Population tabs

Each population tab has a **Population type** combo at the top with six options:

| Type | Description |
|------|-------------|
| **Size Distribution** | Parametric size distribution convolved with a form factor G-matrix |
| **Unified Fit Level** | Single Beaucage level: Guinier + power-law (+ optional Born-Green correlations) |
| **Diffraction Peak** | Gaussian, Lorentzian, or pseudo-Voigt peak at a chosen Q₀ |
| **Guinier-Porod Level** | Piecewise Guinier-Porod model for non-spherical / non-dilute systems |
| **Mass Fractal** | Fractal aggregate scattering (sphere primary particles + fractal S(Q)) |
| **Surface Fractal** | Scattering from a surface with fractal roughness |

Switching population type preserves the parameters of all six types independently —
switching back restores the values from before. The parameters of each type are listed under
[Model reference](#modeling-model-reference).

Each population tab can have an optional **label** (text field in the tab header area).
The label appears in the tab as `P1: label_text` (truncated to 14 characters).

Population colors are fixed per index:

| Pop | Color |
|-----|-------|
| P1  | Blue (#2980b9) |
| P2  | Red (#e74c3c) |
| P3  | Green (#27ae60) |
| P4  | Purple (#8e44ad) |
| P5  | Orange (#e67e22) |
| P6–P10 | Additional colors |

(modeling-results)=
## Results and outputs

The Derived Results panel (below the graph) shows post-fit quantities:

| Quantity | Populations |
|----------|-------------|
| Volume fraction | Size Distribution |
| Vol. mean radius [Å] | Size Distribution |
| Num. mean radius [Å] | Size Distribution |
| Specific surface [Å⁻¹] | Size Distribution |
| G, Rg, B, P | Unified Fit Level |
| Position, Amplitude, Width | Diffraction Peak |

% CHECK(Jan): no "Derived Results panel" below the graph was found in the current window;
% derived values appear in the "Results to graph" annotation and the reports.

- **Revert back** restores all parameters to the state they were in just before the last
  **Fit** run. This lets you undo a bad fit without manually resetting values.
- Parameters, population settings, background, and Q-range cursors are automatically
  saved to the pyIrena state file and restored the next time the tool is opened
  (even if the application is closed).
- **Save params to JSON / Load params from JSON** exports/imports all population parameters to
  a portable JSON file for sharing or archiving.
- **Copy results / Save report…** render the current fit as Markdown text —
  χ², background, Q range and every enabled population with its parameters and
  derived quantities (volume fraction, mean radius) — for the clipboard or a
  `.md` file. The same text the Data Selector's *Create Report* produces from
  the saved file, without the save-and-reload round-trip.
  **Ctrl-click** (⌘-click on macOS) *Save report…* also writes the graph as a
  PNG beside the report and embeds it as a figure.
- **Store in File** saves the results into the data file (only while the controls still hold the setup the fit was computed with; after a change it refuses and names what changed). With no fit it asks whether to store the model calculated from the current parameters instead; on a model-data file ({doc}`../guides/model-data`) it does that without asking. A calculated model is stored with `result_kind = "calculated"` and χ² = NaN. **Load Setup from File…** restores
  the controls from it.

(modeling-hdf5)=
### HDF5 output format

Modeling results are saved under `entry/modeling_results/` in the same HDF5 file as the
experimental data (NXcanSAS format), with the panel setup embedded as `_pyirena_config` (see
{ref}`hdf5-results-groups`). The schema:

```
entry/modeling_results/
├── @result_kind             attribute: 'fitted' | 'calculated' (no fit; χ² NaN)
├── chi_squared              scalar
├── reduced_chi_squared      scalar
├── dof                      scalar (int)
├── background               scalar [cm⁻¹]
├── q_min, q_max             scalars [Å⁻¹]
├── model_q                  array [Å⁻¹]
├── model_I                  array [cm⁻¹]   (total model)
├── background_err           scalar (if MC was run)
│
├── pop_01/                  (first population)
│   ├── @pop_type            attribute: 'size_dist' | 'unified_level' | 'diffraction_peak'
│   ├── @label               attribute: user-defined label string
│   ├── @enabled             attribute: bool
│   ├── @population_index    attribute: 1
│   ├── model_I              array [cm⁻¹]   (this population's contribution)
│   │
│   │   [unified_level only]
│   ├── G, Rg, B, P, RgCO, ETA, PACK   scalars
│   │
│   │   [diffraction_peak only]
│   ├── @peak_type           attribute
│   ├── position, amplitude, width, eta_voigt   scalars
│   │
│   │   [size_dist only]
│   ├── @dist_type, @form_factor, @structure_factor   attributes
│   ├── scale, contrast      scalars
│   ├── dist_params/         sub-group (distribution parameters)
│   ├── ff_params/           sub-group (form factor parameters)
│   ├── sf_params/           sub-group (structure factor parameters)
│   ├── radius_grid          array [Å]
│   ├── volume_dist          array
│   └── number_dist          array
│
├── pop_02/, pop_03/, …      (additional populations)
```

% CHECK(Jan): @pop_type lists three types; Guinier-Porod, Mass Fractal and Surface Fractal
% populations exist too.

(modeling-integration)=
### Integration with other tools

**Data Explorer.** Files containing Modeling results are automatically detected. In the **1D
Graph** tab:
- Check **Modeling model** to overlay the total I(Q) model curve
- Right-click the `modeling_results` group in the browser tree → **Plot Modeling model**

In the **Collect Values** tab:
- Set Type = **Modeling**
- Choose Population (1–10) and Item (chi2, background, Rg, G, B, P, position, vol_fraction, …)
- Collect from all selected files into a single graph

**Data Selector.** In the "Show in graph/reports:" section, check **Modeling** to include
modeling results in:
- **Create Graph** — overlays total model I(Q) curves for all selected files
- **Create Report** — adds a Modeling section to the Markdown report, with chi², background,
  and per-population parameters (type-specific)
- **Tabulate Results** — adds `MOD_` columns to the CSV table (chi², background, Q range,
  per-population type/label/parameters)

`pyirena_read_modeling(path)` returns stored results to an AI agent.

(modeling-scripting)=
## From Python or AIDA

::::{tab-set}
:::{tab-item} Python
Headless / batch fitting with `pyirena.batch.fit_modeling`. Run from the repository root:

```python
import json

from pyirena.batch import fit_modeling
from pyirena.core.modeling import ModelingConfig, SizeDistPopulation, UnifiedLevelPopulation

# The config JSON is the same format produced by "Save params to JSON" in the GUI;
# here it is generated programmatically from a ModelingConfig object.
config = ModelingConfig(
    populations=[
        SizeDistPopulation(                                        # small spheres
            enabled=True,
            dist_type='lognormal',
            dist_params={'min_size': 0.0, 'mean_size': 40.0, 'sdeviation': 0.3},
            scale=0.002,
            contrast=100.0,
            form_factor='sphere',
        ),
        UnifiedLevelPopulation(G=1e4, Rg=3000.0, B=1e-8, P=3.5),   # large aggregates
    ],
    background=0.01,
    fit_background=True,
    q_min=5e-5,                          # the whole curve; the default q_min is 0.001
    q_max=0.5,
)
with open('modeling_config.json', 'w') as f:
    json.dump({'_pyirena_config': {'tool': 'modeling'}, 'modeling': config.to_dict()}, f)

result = fit_modeling(
    data_file='validationData/modeling/modeling_sizedist_plus_unified.h5',
    config_file='modeling_config.json',
    save_to_nexus=False,                 # True saves results back into the data file
)

if result['success']:
    mod_result = result['result']
    print(f"chi² = {mod_result.chi_squared:.4f}")   # about 493.5
    spheres, level = mod_result.config.populations
    print(spheres.dist_params)           # mean_size ≈ 30 Å, sdeviation ≈ 0.32
    print(level.G, level.Rg)             # ≈ 2.0e4 cm⁻¹, ≈ 4000 Å
```

`fit_modeling` also takes `with_uncertainty=True` and `n_mc_runs` for MC uncertainty
estimation. See [Batch API](../guides/batch-api.md).
:::
:::{tab-item} AIDA / MCP
Ask in plain language, for example *"Fit validationData/modeling/modeling_sizedist_plus_unified.h5
with log-normal spheres (contrast 100) plus a Unified level for the large aggregates."* The agent
calls `pyirena_ctrl_open_dataset`, then `pyirena_call` with `select_modeling_model`,
`add_population`, `set_population_parameter`, `run_modeling_fit` and `save_modeling_fit`. See the
[AI tools reference](../reference/ai-tools-reference.md#control-tools-reference--modeling-dispatcher-category-modeling).
:::
::::

(modeling-method)=
## Method notes

The equations and parameters of every population type, distribution, form factor and structure
factor are listed under [Model reference](#modeling-model-reference) below.

(modeling-fit-method)=
### Fit method: Standard vs Global

The **Fit** method selector (right of the Background field) chooses how the
optimizer searches parameter space:

- **Standard (local)** — the default; behaves exactly as before. Fast,
  gradient/Gauss-Newton search (TRF, or Nelder-Mead in *No limits* mode). It
  converges to the nearest minimum of the starting guess.
- **Global (DE→local)** — `scipy.optimize.differential_evolution` (a genetic /
  evolutionary global search) locates the correct basin, then a local TRF step
  polishes it to the exact minimum and produces the Jacobian used for
  uncertainties.

**When to use Global.** Monodisperse and near-monodisperse form factors — in
particular **core-shell** and **core-shell-shell spheres** — produce sharp
Bessel-function oscillations and a highly multimodal χ² surface with many local
minima (one per oscillation lobe). A local fit started from the wrong radius
gets trapped in the wrong lobe. The global search reliably finds the true
minimum at the cost of being substantially slower. Use it when a Standard fit
visibly sticks at a poor solution; use Standard for routine, well-behaved
(e.g. polydisperse) models.

**Notes / requirements:**
- Global needs finite fit limits, so the selector is **disabled and forced to
  Standard when "No limits?" is checked**.
- Set sensible limits and press **Fix limits?** first — tighter bounds make the
  global search converge much faster.
- Parameters whose limits span many decades (scale, background, amplitudes) are
  searched internally in log space so the search samples small and large values
  evenly. This is automatic and does not change the stored values or units.
- **Cancel Fit** works during the (slow) global stage.
- Monte-Carlo uncertainty always uses the fast local refinement, even when the
  main fit used Global.

**Parallel global fits (`cores`).** The **cores** spinbox next to the method
selector sets how many worker processes evaluate the DE population in parallel.
It is enabled only for Global with finite limits. `1` (default) runs serially;
higher values give a large speedup on multi-core machines for slow fits — e.g.
a core-shell global fit that takes ~60 s serially drops to ~17 s on 6 cores.
Notes:
- The result is independent of the worker count (same minimum, same χ²).
- **Setting `cores` above ~10 buys essentially nothing.** See
  [Why more cores stop helping](#why-more-cores-stop-helping) below.
- Speedup only helps when each model evaluation is non-trivial (core-shell,
  spheroidal, large Q arrays / many bins). For cheap models the process
  overhead can make parallel *no faster* — leave `cores` at 1 there.
- If the host cannot start worker processes, the fit **falls back to serial
  automatically** (a warning is logged); it never fails for this reason. The
  usual cause in a script is a missing `if __name__ == "__main__":` guard —
  worker processes re-import the driver module, so without the guard they
  re-run the whole script. The warning says so when that is the cause. Watch
  for it: the fallback is several times slower and the result is otherwise
  identical, so nothing else tells you it happened.
- Workers are pinned to single-threaded BLAS to avoid CPU oversubscription.

(modeling-sphere-not-spheroid)=
### Pick Sphere, not Spheroid with AR = 1

If the particles are spheres, choose the **Sphere** form factor. A **Spheroid**
with the aspect ratio pinned to 1 is the same particle and gives the same
answer, and pyIrena now recognises AR = 1 and takes the sphere path, so the two
cost the same.

Aspect ratios *near* 1 are also cheap now — the orientation average uses fewer
quadrature points the closer the particle is to spherical, with no change to
the numbers. The cost rises with |AR − 1| and is at its full value beyond
AR = 1.2 (or 0.8), which is a genuine orientation average and genuinely slower
than a sphere. A Core-Shell Spheroid always pays full cost unless AR is
exactly 1.

(modeling-fit-quality)=
### Fit quality

Residuals are displayed **rescaled** as r' = r / σ(robust): the normalized
residual divided by a robust (MAD-based) estimate of the actual noise scale, so
the scatter is judged against the data's own noise floor rather than the (often
mis-scaled) reported σ. The fit status line also reports **σ-scale** (how many ×
the actual scatter exceeds the reported σ), the realistic reduced-χ² floor, and
the largest fractional misfit **max|(I−M)/I|** — a σ-independent gross-misfit
backstop.

See the **[Fit Quality Metrics guide](../methods/fit-quality-metrics.md)** for full
interpretation of these numbers.

(modeling-slit-smearing)=
### Slit smearing (USAXS)

When slit-smeared USAXS data are loaded (an NXcanSAS `dQl`, e.g. from Matilda),
a **"Slit smeared"** control row appears and the total model — all populations,
structure factors, and background — is smeared before comparison with the data,
so fitted parameters remain ideal-space (pinhole-equivalent). The saved HDF5
records both the smeared model and the ideal (`model_I_ideal`) curve. See
**[Slit smearing](../methods/slit-smearing.md)** for the full reference and scripting
contract.

## References

- Hammouda, B. "A new Guinier-Porod model" *J. Appl. Cryst.* (2010) **43**, 716–719
  (Guinier-Porod Level)
- Teixeira, J. "Small-angle scattering by fractal systems" *J. Appl. Cryst.* (1988) **21**,
  781–785 (Mass Fractal, Surface Fractal)
- Ardell, A. J. (1966) *Acta Metall.* **14**, 1573 (Ardell distribution)

% CHECK(Jan): the reference titles above were added from the citations in the text (Hammouda
% 2010, Teixeira 1988, Ardell 1966); please confirm.

## MC Uncertainty

Click **Calc. Uncertainty (MC)** to estimate parameter uncertainties by Monte Carlo:

1. The last fit result is used as the starting point
2. `N` refit runs with Gaussian noise added to I(Q) (scaled by dI)
3. Standard deviations of the fitted parameters are reported in the Derived panel

**Data without uncertainties.** When the file has no uncertainty dataset,
dI is estimated from the point-to-point scatter of the data (since 1.5.0; see
[Data without uncertainties](../guides/uncertainty-estimate.md)). Before 1.5.0
it was I × the *Generated uncertainty fraction* set in *Data Selector
→ Configure → Text File Options* (default 5 %) — for the fit weights and for
the Monte-Carlo noise alike. Now the fit, its Monte-Carlo noise and its
notes all use the estimate, over the API/MCP/ZMQ too.

Set the number of passes with the **Passes:** spin box (1–500, default 10).
More passes give better uncertainty estimates at the cost of longer compute time.

**Parallel passes (`cores`).** Each pass is an independent refit, so passes are
spread over worker processes. The **cores** spin box next to **Passes:** sets how
many:

- **auto** (default, shown for the value 0) — all cores but two, leaving headroom
  for the GUI and the OS.
- **1** — serial, the pre-1.1.0b4 behaviour.
- **N** — an explicit count, capped at the core count.

This is the setting that matters for slow models. A complex form factor
(core-shell, core-shell-shell) or several populations can take minutes per pass,
which made a 20-pass estimate impractical; the same estimate now finishes in
roughly `1/cores` of the time. Simple models see little or no benefit, so short
runs stay serial automatically: the first pass is timed, and the worker pool is
only started when the remaining passes are projected to take more than a few
seconds. If the host cannot start worker processes, the passes fall back to
serial with a warning rather than failing.

Uncertainties do not depend on how many cores you use — a given run produces the
same numbers serially and in parallel. As with the global fit, **more than ~10
cores is not worth setting** — see below.

### Why more cores stop helping

Both `cores` settings saturate well below the core count, and it is worth knowing
where, because a large value costs memory and GUI responsiveness for no speed.

Measured on an 18-core machine, with the same core-shell model (1406 Q-points,
199 radius bins, 10 free parameters):

| cores | Global fit | MC, 50 passes |
|---|---|---|
| 1  | 130 s | 62 s |
| 4  | —     | 20 s |
| 6  | 21 s  | —    |
| 8  | —     | 14 s |
| 10 | 15 s  | 14 s |
| 15 | 15 s  | 12 s |
| 18 | 14 s  | 12 s |

The curve flattens near 8–10 workers and is flat after that. The reason is that
a model evaluation is dominated by elementwise NumPy arithmetic over the
(Q × radius-bin) G matrix — a few megabytes per evaluation — so the workers
compete for memory bandwidth rather than for CPU. Adding processes past that
point adds traffic, not throughput.

Practical guidance: **10 is a sensible maximum for both settings.** Going higher
is not wrong, just pointless; going *lower* (say 6–8) costs little and leaves the
machine usable while a long fit runs.

**Cancelling.** While MC is running the button becomes **Cancel MC**. Cancelling
does not interrupt passes already in flight, so it takes effect within roughly
one pass, and the uncertainties from the passes that did finish are still
reported (the status line says how many were used). At least two passes must
complete for a standard deviation to exist.

% CHECK(Jan): "a core-shell global fit that takes ~60 s serially drops to ~17 s on 6 cores"
% (Fit method section) and this table (130 s serial, 21 s on 6 cores) quote different timings.

(modeling-model-reference)=
## Model reference

(modeling-pop-size-distribution)=
### Size Distribution population

The Size Distribution population uses a **parametric distribution** (see
[Distributions](#modeling-distributions)) to describe particle sizes, a **form factor** to
compute scattering per unit volume fraction, and an optional **structure factor** for
inter-particle correlations.

**Parameters:**

| Parameter | Description |
|-----------|-------------|
| Distribution | Choice of size distribution shape |
| Distribution params | Shape-specific parameters (see Distributions table) |
| Volume fraction (Vf) | Volume fraction φ of the population: the volume distribution integrates to it. The intensity is the dilute-limit φ·Δρ²·V·F², as in Size Distribution and Igor Modeling II. Stored as `scale` in files and scripts. Before 1.5.0 the panel labelled it Vf(1−Vf) and showed a separate Vf solved from that. |
| Contrast | (Δρ)² in units of 10²⁰ cm⁻⁴ |

> **Volume fraction and Contrast cannot both be fitted.** The model intensity depends on
> them only through their product, so freeing both leaves the fit with a flat
> direction: the solver drifts and the reported uncertainties are meaningless.
> Checking either **Fit** box therefore clears the other — the box you tick
> last is the one that is fitted.  Leaving both unchecked is fine; that just
> holds the prefactor at the value you entered.  Fit **Volume fraction** when you want a
> volume fraction from a known contrast (the usual case), and **Contrast** when
> the volume fraction is known independently.

| Parameter | Description |
|-----------|-------------|
| Form factor | Particle shape (see Form Factors table) |
| FF params | Extra form factor parameters (e.g. aspect ratio for spheroids) |
| Structure factor | Inter-particle structure factor |
| SF params | Structure factor parameters |
| Use number dist. | Fit a number-weighted distribution instead of volume-weighted |
| # Bins | Number of radius points in the population's grid (default 200) |
| Neglect tails | Fraction of the distribution left out at each end of the radius grid (default 0.01, Igor's "R dist neglect tails") |

> **Radius grid and broad or number distributions.** The radius grid is spaced in
> equal steps of the distribution's cumulative probability, as in Igor, and leaves
> out the *Neglect tails* fraction at each end. The intensity, however, weights
> large particles by about R³ for a volume distribution and about R⁶ for a number
> distribution, so the cut upper tail can carry a noticeable part of the
> scattering. With the defaults, a log-normal of width 0.25 comes out about 3 %
> low at low Q as a volume distribution and about 14 % as a number distribution;
> at width 0.4 about 10 % and 40 %. A fit compensates by shifting the distribution
> parameters. For broad or number distributions set *Neglect tails* to 0.0001
> and *# Bins* to 1000: that brings the curve within about 1 % at width 0.25 and
> 2–4 % for number distributions of width 0.4. Going further (1e-5, 2000 bins)
> makes it worse again, because the end bins of this grid become very wide. A
> better default grid is being looked at.

% CHECK(Jan): the second table above was a continuation of the first one in the old page (the
% quote block split it); it is shown as its own table now.

**Derived quantities** (shown in the Derived panel after Graph Model or Fit):

| Quantity | Description |
|----------|-------------|
| Volume fraction | Total particle volume fraction (equals the population's Volume fraction) |
| Rg | Guinier radius of gyration of the population: per-particle Rg² weighted by each size's forward intensity, i.e. what a Guinier fit to the population's curve gives. Dominated by the largest particles. |
| Rg_volume | Volume-weighted mean of the per-particle Rg², which was reported as Rg before 1.5.0 |
| Vol. mean radius | Volume-weighted mean radius [Å] |
| Num. mean radius | Number-weighted mean radius [Å] |
| Specific surface | Specific surface area [Å⁻¹] |

(modeling-pop-unified-level)=
### Unified Fit Level population

Implements a single level of the Beaucage Unified model:

```
I(Q) = G · exp(−Q²Rg²/3) + B · Q*⁻ᴾ · exp(−Q²RgCO²/3)

where  Q* = Q / [erf(K·Q·Rg/√6)]³
```

**Parameters:**

| Parameter | Description | Fitted by default |
|-----------|-------------|-------------------|
| G | Guinier pre-factor [cm⁻¹] | Yes |
| Rg | Radius of gyration [Å] | Yes |
| B | Power-law pre-factor | Yes |
| P | Power-law exponent | No |
| RgCO | Low-Q cutoff radius of gyration (0 = no cutoff) | No |

**Correlations (Born-Green):** When enabled, the Unified Fit Level intensity is divided
by a Born-Green structure factor S(Q) = 1 / (1 + PACK × F(Q, ETA)):

| Parameter | Description |
|-----------|-------------|
| ETA [Å] | Correlation length |
| PACK | Packing factor |

(modeling-pop-diffraction-peak)=
### Diffraction Peak population

Models a single scattering peak at position Q₀.

**Peak shape:**

| Shape | Formula |
|-------|---------|
| Gaussian | A · exp[−(Q−Q₀)² / (2σ²)] |
| Lorentzian | A / [1 + ((Q−Q₀)/σ)²] |
| Pseudo-Voigt | A · [η·Lorentzian + (1−η)·Gaussian] |

**Parameters:**

| Parameter | Description | Fitted by default |
|-----------|-------------|-------------------|
| Position Q₀ [Å⁻¹] | Peak centre | Yes |
| Amplitude [cm⁻¹] | Peak height | Yes |
| Width σ [Å⁻¹] | Gaussian/Lorentzian width | Yes |
| η (mixing) | Voigt mixing ratio (0=Gaussian, 1=Lorentzian) | No |

(modeling-pop-guinier-porod)=
### Guinier-Porod Level population

Implements the Guinier-Porod piecewise scattering model
(Hammouda 2010, *J. Appl. Cryst.* **43**, 716–719).
Suitable for non-spherical or elongated scatterers, and for systems where the low-Q
slope deviates from the Guinier-regime flat behaviour.

**Formula:** Three regimes joined at crossover Q values:
```
Q1 = sqrt((P − s1)(3 − s1)/2) / Rg1
D  = G · exp(−(P−s1)/2) · ((3−s1)(P−s1)/2)^((P−s1)/2) / Rg1^(P−s1)
Q2 = sqrt((1 − s2) / (2Rg2²/(3−s2) − 2Rg1²/(3−s1)))  [0 if non-finite]
G2 = G · exp(−Q2²·(Rg1²/(3−s1) − Rg2²/(3−s2))) · Q2^(s2−s1)

I(Q) = G2/Q^s2 · exp(−Q²Rg2²/(3−s2))   Q < Q2  (active only if Q2 > 0)
I(Q) = G/Q^s1 · exp(−Q²Rg1²/(3−s1))    Q2 ≤ Q < Q1
I(Q) = D/Q^P                             Q ≥ Q1
```
Setting Rg2 = 1e10 (default) collapses Q2 to zero — single-level behaviour.

Optional: `I *= exp(−RgCO²·Q²/3)` (RgCO > 0).
Optional Born-Green correlations: `I /= (1 + PACK · F(Q, ETA))`.

**Parameters:**

| Parameter | Default | Limits | Fitted | Description |
|-----------|---------|--------|--------|-------------|
| G [cm⁻¹] | 1.0 | 1e-10 … 1e10 | Yes | Guinier amplitude |
| Rg1 [Å] | 10.0 | 0.1 … 1e6 | Yes | Radius of gyration (high-Q level) |
| Slope s1 | 0.0 | 0 … 3 | No | Low-Q slope (0=sphere, 1=rod, 2=lamella) |
| Power P | 4.0 | 0 … 6 | No | Porod exponent at high Q |
| Rg2 [Å] | 1e10 | 0.1 … 1e12 | No | Rg of second (lower-Q) level; 1e10=inactive |
| Slope s2 | 0.0 | 0 … 3 | No | Low-Q slope of second level |
| RgCO [Å] | 0.0 | 0 … 1e6 | No | Cutoff Rg (0 = no cutoff) |
| ETA [Å] | 10.0 | 0.1 … 1e6 | No | Born-Green correlation length |
| PACK | 0.0 | 0 … 16 | No | Born-Green packing factor |

(modeling-pop-mass-fractal)=
### Mass Fractal population

Implements the Teixeira (1988) mass fractal aggregate scattering model
(*J. Appl. Cryst.* **21**, 781–785).
Primary particles are spheroids with aspect ratio β; the fractal aggregate structure is described analytically.
β = 1 gives the monodisperse sphere form factor (Bessel function oscillations in the Porod region);
β ≠ 1 uses the orientation-averaged spheroid form factor which eliminates those oscillations.
A modest β ≈ 0.5–2 is often sufficient to obtain a physically smooth I(Q).

**Formula:**
```
V  = (4/3)·π·Radius³
P(Q) = (3·(sin(qR) − qR·cos(qR)) / (qR)³)²        sphere form factor

Bracket = Eta · 8 · (Ksi / (2·Radius))^Dv

I(Q) = Phi · Contrast · 1e-4 · V
       · [Bracket · sin((Dv−1)·atan(Q·Ksi)) / ((Dv−1)·Q·Ksi·(1+(Q·Ksi)²)^((Dv−1)/2))
          + (1−Eta)²]
       · P(Q)
```
The factor `1e-4` is the Igor-convention contrast unit conversion
(contrast in Å⁻⁴ units → cm⁻⁴ scale). Eta (volume filling factor) is typically 0.3–0.8.

**Parameters:**

| Parameter | Default | Limits | Fitted | Description |
|-----------|---------|--------|--------|-------------|
| Phi | 0.001 | 1e-8 … 1 | Yes | Volume fraction of primary particles |
| Radius [Å] | 50.0 | 0.1 … 1e6 | Yes | Primary particle equatorial radius |
| Aspect ratio β | 1.0 | 0.01 … 100 | No | Spheroid aspect ratio (1 = sphere, < 1 = oblate, > 1 = prolate) |
| Fractal dim. Dv | 2.5 | 1 … 3 | Yes | Mass fractal dimension |
| Ksi [Å] | 500.0 | 1 … 1e7 | Yes | Fractal correlation length (aggregate size) |
| Eta | 0.5 | 0.3 … 0.8 | No | Volume filling factor within the aggregate |
| Contrast | 1.0 | 0 … 1e10 | No | Scattering contrast (Δρ)² |

(modeling-pop-surface-fractal)=
### Surface Fractal population

Implements the Teixeira (1988) surface fractal scattering model
(*J. Appl. Cryst.* **21**, 781–785).
Describes scattering from a surface with fractal roughness (2 ≤ Ds ≤ 3).

**Formula:**
```
I(Q) = π · Contrast · 1e20 · Ksi⁴ · 1e-32 · Surface · Γ(5−Ds)
       · sin((3−Ds)·atan(Q·Ksi))
       / ((1+(Q·Ksi)²)^((5−Ds)/2) · Q·Ksi)
```
Limiting slopes: `I(Q) ~ Q^(Ds−6)` for Q·Ksi >> 1 (fractal regime, slope −3 to −4).

**Optional Porod transition:** Above Qc, smoothly blends to `A·Q⁻⁴` using an error-function
step, with continuity condition `A = I(Qc)·Qc⁴`.

**Parameters:**

| Parameter | Default | Limits | Fitted | Description |
|-----------|---------|--------|--------|-------------|
| Surface [cm⁻¹] | 1e4 | 1 … 1e12 | Yes | Surface area per unit volume |
| Fractal dim. Ds | 2.5 | 2 … 3 | Yes | Surface fractal dimension |
| Ksi [Å] | 500.0 | 1 … 1e7 | Yes | Correlation length (upper cutoff of fractal regime) |
| Contrast | 1.0 | 0 … 1e10 | No | Scattering contrast |
| Qc [Å⁻¹] | 0.1 | 0.001 … 10 | No | Crossover to Porod Q⁻⁴ (enabled by checkbox) |
| QcWidth | 0.1 | 0.01 … 1 | No | Width of erf blending as fraction of Qc |

(modeling-distributions)=
### Distributions

Available for Size Distribution populations:

| Distribution | Parameters | Shape |
|-------------|-----------|-------|
| **Log-Normal** | Median [Å], σ (width), Shift [Å] | Asymmetric, right-tailed |
| **Gaussian** | Mean [Å], σ (width) | Symmetric bell curve |
| **LSW** | Location [Å] | Fixed shape (Lifshitz-Slyozov-Wagner coarsening) |
| **Schulz-Zimm** | Mean [Å], Z (sharpness) | Gamma-like, narrow for large Z |
| **Ardell** | Location [Å], m (≥ 2) | Asymmetric, hard cutoff at m/(m−1) × location |

% CHECK(Jan): the window labels the Log-Normal parameters Min Size, Mean Size and Sdeviation
% (core keys min_size, mean_size, sdeviation), not Median, σ and Shift.

**Note on Ardell distribution:** The location parameter is **not** the mean or mode.
The distribution has a hard upper cutoff at `r_max = m/(m−1) × location` and peaks
at approximately 1.35× location for typical m values. The formula follows
Ardell (1966) Acta Metall. 14, 1573.

(modeling-form-factors)=
### Form Factors

| Form Factor | Key | Extra parameters | Description |
|------------|-----|-----------------|-------------|
| Sphere | `sphere` | — | Solid sphere, F = 3[sin(Qr)−Qr·cos(Qr)]/(Qr)³ |
| Spheroid | `spheroid` | Aspect ratio AR (dimensionless) | Oblate (AR<1) or prolate (AR>1) ellipsoid of revolution; orientation-averaged via 50-point Gauss-Legendre quadrature |
| Cylinder (Aspect Ratio) | `cylinder_ar` | Aspect ratio AR = L/R (dimensionless) | Finite cylinder; "size" R is the radius, half-length L = AR·R. Disk-like for AR≪1, rod-like for AR≫1. Orientation-averaged. |
| Cylinder (Length) | `cylinder_length` | Length H [Å] (total height) | Finite cylinder; "size" R is the radius, total height H is a fixed (or fitted) parameter independent of R. V = πR²·H scales as R². |

The G-matrix element is `G[i,j] = V(r_j) × F²(Q_i, r_j) × (Δρ)² × 10⁻⁴` in cm⁻¹.

#### Cylinder form factor details

Both cylinder entries use the same orientationally-averaged form factor:

```
⟨F²(Q)⟩ = ∫₀¹ [2J₁(QR√(1−u²)) / (QR√(1−u²))]² · [sin(QL·u) / (QL·u)]² du
```

where u = cos(α), α is the angle between Q and the cylinder axis, R is the equatorial
radius, and L is the half-length. The integral is evaluated by 50-point Gauss-Legendre
quadrature (same as spheroid).

**Derived quantities for cylinder populations:**

| Quantity | Cylinder formula |
|----------|-----------------|
| Rg | √(R²/2 + L²/3), volume-weighted over distribution |
| Specific surface Sv | 2/R + 1/L = 2/R + 2/H (side plus two end caps; H = 2L the total height), volume-weighted |

For `cylinder_ar`: L = AR·R (varies with R), so Rg = R·√(1/2 + AR²/3).  
For `cylinder_length`: L = H/2 is constant, so Rg² = ⟨R²⟩/2 + H²/12.

**Parameterisation guide:**

- **Disk-like particles** (platelets, lamellae): use `cylinder_ar` with AR < 0.5, or `cylinder_length` with H ≪ ⟨R⟩.
- **Rod-like particles** (fibres, elongated): use `cylinder_ar` with AR > 2, or `cylinder_length` with H ≫ ⟨R⟩.
- Use `cylinder_ar` when the aspect ratio is physically meaningful and expected to be correlated with particle size.
- Use `cylinder_length` when the thickness/length is a fixed structural parameter (e.g., bilayer thickness, layer period).

#### Core-Shell form factor details

Core-shell form factors embed the scattering length densities (SLDs) directly into the form factor calculation. The **Contrast** field is automatically locked to 1.0 when a core-shell form factor is selected — do not change it; contrast is encoded by the SLD difference parameters.

**Available core-shell entries:**

| Key | Combo label | "Size" axis | Extra FF parameters |
|-----|-------------|-------------|---------------------|
| `cs_sphere_by_core` | Core-Shell Sphere (by core R) | R_core | sld_core, sld_shell, sld_solvent, t_shell |
| `cs_sphere_by_shell` | Core-Shell Sphere (by shell t) | t_shell | sld_core, sld_shell, sld_solvent, r_core_fixed |
| `cs_sphere_by_total` | Core-Shell Sphere (by total R) | R_total | sld_core, sld_shell, sld_solvent, t_shell |
| `cs_spheroid_by_core` | Core-Shell Spheroid (by core R) | R_core | sld_core, sld_shell, sld_solvent, t_shell, aspect_ratio |
| `cs_spheroid_by_total` | Core-Shell Spheroid (by total R) | R_total | sld_core, sld_shell, sld_solvent, t_shell, aspect_ratio |

**SLD parameters** are in units of **10⁻⁶ Å⁻²** (standard SLD units). Typical values:

| Material | SLD (10⁻⁶ Å⁻²) | Notes |
|----------|----------------|-------|
| H₂O | 9.46 | X-ray solvent default |
| D₂O | 6.36 | Neutron solvent default |
| Silica SiO₂ | 18.85 | X-ray |
| Gold Au | 121 | X-ray |
| Polystyrene | 9.5 | X-ray |

**Scattering amplitude:**
```
F_cs(Q, R_core, R_total) =
    (ρ_core − ρ_shell)   · V_core  · f_sph(Q·R_core)  +
    (ρ_shell − ρ_solvent) · V_total · f_sph(Q·R_total)
```
where `f_sph(x) = 3(sin x − x·cos x)/x³` (normalised sphere amplitude) and V = (4/3)πR³.

**Polydispersity mode guide:**
- **by_core** — polydisperse core radius (most common; shell thickness uniform). R_total = R_core + t_shell.
- **by_shell** — polydisperse shell thickness (core radius fixed). R_total = r_core_fixed + t_shell.
- **by_total** — polydisperse outer radius (shell thickness uniform). R_core = R_total − t_shell.

**Derived quantities for core-shell populations:**

| Quantity | Description |
|----------|-------------|
| vol_mean_r | Volume-weighted mean of the distributed dimension (R_core, t_shell, or R_total) |
| r_total_mean | Volume-weighted mean total (outer) radius [Å] |
| volume_fraction | Derived from `scale` parameter (based on total particle volume) |
| Rg | SLD-contrast-weighted radius of gyration, Rg² = Σ Δρₖ Vₖ g Rₖ² / Σ Δρₖ Vₖ over the interfaces (Δρₖ the SLD step at radius Rₖ, g = 3/5 for spheres, (2 + AR²)/5 for spheroids); matches the Guinier slope of the form factor |
| specific_surface | Based on outer surface: Sv = 3/R_total for spheres, the spheroid surface-to-volume ratio of the outer surface for spheroids (Porod law, outer interface) |

> **Volume convention (important):** The `scale` parameter and `volume_fraction`
> derived quantity are based on the **total particle volume** V_total = (4/3)π R_total³
> (× AR for spheroids; core + all shells together, also for core-shell-shell), **not** the core volume alone.  This means: if a sample
> contains 1% by volume of core-shell particles, `scale` (Volume fraction) = 0.01.
> The same convention applies to the number↔volume distribution conversion
> when "Number distribution" is selected: the volume used is V_total, not V_core.
>
> The G-matrix is normalised as G = |F_cs|²/V_total × 1e-4, so that
> `I(Q) = G × vol_dist × dr` gives the correct cm⁻¹ intensity when vol_dist
> integrates to the total-particle volume fraction.
>
> This is the only volume definition, deliberately. Igor Irena lets you declare
> another particle volume (for example the shell alone when the core matches the
> solvent); pyIrena does not. To get a shell-only or core-only volume fraction,
> multiply `scale` by V_shell/V_total or V_core/V_total, averaged over the
> volume distribution (for a narrow distribution, the ratio at the mean size).

(modeling-structure-factors)=
### Structure Factors

| Structure Factor | Key | Parameters | Description |
|----------------|-----|-----------|-------------|
| None | `none` | — | S(Q) = 1 |
| Interferences (Born-Green) | `interferences` | ETA [Å], PACK | S(Q) = 1/(1 + PACK·F(Q,ETA)) |
| Hard Sphere (Percus-Yevick) | `hard_sphere` | Radius [Å], Vol. frac. | Analytical hard-sphere S(Q) |
