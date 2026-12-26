# pyIrena Batch Fitting API

`pyirena.batch` provides a headless (no GUI required) fitting API for scripting,
automation, and integration with other analysis packages.  It reads the same
configuration files produced by the GUI's **Export Parameters** button, so there
is no need to write configuration code by hand.

---

## Contents

1. [Quick start](#quick-start)
2. [Configuration file format](#configuration-file-format)
3. [API reference — `fit_unified`](#fit_unified)
4. [API reference — `fit_sizes`](#fit_sizes)
5. [API reference — `fit_simple`](#fit_simple)
6. [API reference — `fit_waxs`](#fit_waxs)
7. [API reference — `fit_modeling`](#fit_modeling)
8. [API reference — `fit_saxs_morph`](#fit_saxs_morph)
9. [API reference — `merge_data`](#merge_data)
10. [API reference — `average_data`](#average_data)
11. [API reference — `igor_to_nexus`](#igor_to_nexus)
12. [API reference — `fit_pyirena`](#fit_pyirena)
13. [Return structures](#return-structures)
14. [Error handling](#error-handling)
15. [Batch processing patterns](#batch-processing-patterns)
16. [Extending with new tools](#extending-with-new-tools)

---

## Quick start

(on-failure)=
**On failure.** Every batch function returns a dict, never `None` (since 1.5.0).
When a file cannot be processed at all — unreadable config or data, an
exception — the dict is `{'success': False, 'message': ..., 'stage': ...,
'output_file': None}`: `message` says why, `stage` says where (`input`,
`config`, `load`, `fit`, `save` or `result`). A fit that ran but did not
converge also has `success=False`, with its partial results. So a loop over many
files can log the reason and carry on:

```python
result = fit_unified(path, config)
if not result['success']:
    print(f"{path}: {result['message']} ({result.get('stage', 'fit')})")
```

`if result and result['success']:` still works; `if result is None:` no longer
detects a failure.

**Where results go.** Every fitting function writes into the file the data were
read from: the HDF5 file itself, or for text input (`.dat`, `.txt`, `.csv`) the
converted NXcanSAS sibling (`<name>.h5` or `<name>_NX.h5`). Each returns that
path as `output_file` (None when nothing was written: `save_to_nexus=False`, a
failed fit, or a save error, which is logged). Any extension other than the
three text ones is handed to the HDF5 reader, so `.nxs`, `.nx` and `.hdf` work
too. (Up to 1.3.1 Simple Fits, WAXS, Modeling and SAXS Morph checked the
caller's extension instead, so text input — and some HDF5 extensions —
reported success and saved nothing.)

**Note on text-file Q units:** `.dat`/`.txt`/`.csv` inputs are assumed to be in 1/Å
unless the Data Selector's *Configure → Text File Options → Q unit in text
files* setting says otherwise — every batch function converts Q (and dQ) to
1/Å per that same setting before fitting, so a script and the GUI behave
identically for the same file. See
[Q units](data-import-and-cleaning.md#q-units) for details.

```python
from pyirena.batch import fit_unified, fit_sizes, fit_simple, fit_waxs, fit_modeling, fit_saxs_morph, fit_pyirena

# Fit one file with Unified Fit, save results to NXcanSAS
result = fit_unified("sample.h5", "pyirena_config.json")
if result and result['success']:
    p = result['parameters']
    print(f"chi² = {p['chi_squared']:.4g}")
    print(f"Level 1 Rg = {p['levels'][0]['Rg']:.2f} Å")

# Fit a size distribution (reads 'sizes' section from config)
result = fit_sizes("sample.h5", "pyirena_config.json")
if result and result['success']:
    print(f"Volume fraction = {result['volume_fraction']:.4g}")

# Fit a simple analytical model (no config file needed)
result = fit_simple("sample.h5",
                    config={'model': 'Guinier', 'params': {'I0': 1.0, 'Rg': 50.0}})
if result and result['success']:
    print(f"Rg = {result['params']['Rg']:.2f} ± {result['params_std']['Rg']:.2f} Å")

# Fit WAXS diffraction peaks (reads 'waxs_peakfit' section from config)
result = fit_waxs("waxs_data.h5", "pyirena_config.json")
if result and result['success']:
    for pk in result['peaks']:
        print(f"Q0={pk['Q0']['value']:.4f}  FWHM={pk['FWHM']['value']:.4f}")

# Fit a parametric size-distribution / modeling model (reads 'modeling' section from config)
result = fit_modeling("sample.h5", "pyirena_config.json")
if result and result['success']:
    print(f"χ²/dof = {result['result'].reduced_chi_squared:.4g}")

# Generate a 3D voxelgram from SAXS data (reads 'saxs_morph' section from config)
result = fit_saxs_morph("sample.h5", "pyirena_config.json")
if result and result['success']:
    r = result['result']
    print(f"χ²/dof = {r.reduced_chi_squared:.4g},  φ_actual = {r.phi_actual:.4f}")
    voxelgram = r.voxelgram   # uint8 ndarray, shape (N, N, N), values 0 or 1

# Run ALL configured tools on one file (one function call)
results = fit_pyirena("sample.h5", "pyirena_config.json")

# Fit many files, collect summaries
from pathlib import Path
data_files = sorted(Path("data/").glob("*.h5"))
config = "pyirena_config.json"

summaries = []
for f in data_files:
    r = fit_unified(f, config, save_to_nexus=True)
    if r and r['success']:
        summaries.append({
            'file': f.name,
            'Rg_1': r['parameters']['levels'][0]['Rg'],
            'chi2': r['parameters']['chi_squared'],
        })
```

---

## Configuration file format

Configuration files are plain JSON, written by the GUI's **Export Parameters**
button (or by hand).  The structure is designed to grow as new tools are added:
each tool occupies its own top-level key alongside the required `_pyirena_config`
header.

### Two dialects: one current, one accepted forever

A tool's settings blob has been written in two vocabularies, and **both are
read**:

* **Core (current).** What `model.to_dict()` produces. Each parameter is a
  bare number beside its own `fit_<name>` flag and `<name>_limits` pair. This
  is what every tool writes from pyIrena 1.2 on, and the only dialect written.
* **Panel (legacy, read-only).** Unified Fit's older shape, in which each
  parameter is a `{"value", "fit", "low_limit", "high_limit"}` block and four
  fields carry different names (`RgCutoff` for `RgCO`, `correlated` for
  `correlations`, `estimate_B` for `link_B`, `link_rgco` for `link_RGCO`).

**Nothing you already have stops working.** Every config file, every
`state.json` and every saved `.h5` in the panel dialect still loads, in the
GUI and in `pyirena.batch` alike; it is simply rewritten in the core dialect
when next saved. The reader tells the two apart by shape — a parameter that is
an object rather than a number is the panel dialect — and setups written from
1.2 on also state `schema_version` so a reader need not guess.

Field *names* are deliberately the ones in the maths and in Irena: `RgCO`,
`correlations`, `link_B`. They were not renamed to the panel's names, which
are the historical accident.

### Four envelopes, one reader

pyIrena writes a tool's settings inside four different wrappers.
`pyirena.core.tool_config.build_setup()` accepts all of them, so a setup can
be replayed from wherever you happen to be holding it:

| Wrapper | Written by |
|---|---|
| `{"_pyirena_config": …, "<tool>": {…}}` | **Export Parameters** — the JSON sidecar this page documents |
| `{"_pyirena_config": …, "state": {…}}` | the `_pyirena_config` attribute on every results group in a saved `.h5` |
| `{"ok": …, "tool": …, "config": {…}, "fit_q_range": …, "data": …}` | every `export_results()` reply over MCP and the ZMQ service |
| `{"tool": …, "model": {…}}` | the minimal form, for a caller assembling one by hand |

A bare tool section works too, when you name the tool — in `analyze()`.
The batch functions read a config *file*, and every one of the four wrappers
above is accepted there, including an `export_results()` reply saved as JSON
(up to 1.3.1 batch refused it for lacking the `_pyirena_config` header). A
file holding only a bare section is refused by batch, because any JSON object
would otherwise be fitted as an all-defaults model. `fit_pyirena` runs the one
tool a single-tool wrapper names. So this round trip holds:

```python
from pyirena.api.control import analyze, export_results

report = export_results(session_id)          # fit it once
again  = analyze(new_data, report)           # replay it on the next measurement
```

### Where the fitted Q range lives

The Q range a fit was restricted to is **not** part of `to_dict()` for four of
the six tools, and is for the other two. One rule resolves it: the envelope's
`fit_q_range` wins when it has one, and the tool's own section key is the
fallback. Those keys differ per tool for historical reasons, and are read but
never renamed:

| Tool | Key in the tool's section |
|---|---|
| Unified Fit | `cursor_left` / `cursor_right` |
| Size Distribution | `cursor_q_min` / `cursor_q_max` |
| Simple Fits, WAXS Peak Fit, SAXS Morph | `q_min` / `q_max` |
| Modeling, Carbon model | `q_min` / `q_max`, *inside* `to_dict()` |
| Fractals | `q_range`, a nested `{q_min, q_max, n_points}` object |

### How a parameter's fit flag and bounds are spelled

Five encodings of the same idea, all read. Only the first is written:

| Encoding | Used by |
|---|---|
| `X: 1000.0`, `fit_X: true`, `X_limits: [lo, hi]` | **the core dialect** — Unified, Carbon, Modeling's Unified-level populations |
| `X: {value, fit, low_limit, high_limit}` | the Unified panel dialect, and Modeling's `uf`/`peak`/`gp` blocks |
| `X: {value, fit, lo, hi}` | WAXS peaks and background |
| `params: {}`, `limits: {}`, `param_fixed: {}` | Simple Fits |
| `dist_params: {}`, `dist_params_fit: {}`, `dist_params_limits: {}` | Modeling size-distribution populations |

⚠️ **Simple Fits inverts the sense of the flag as well as the name.**
`param_fixed[name] = true` means the parameter is **held**, where every other
tool's `fit_X = true` means it is **free**. A config that gets this backwards
refits everything you pinned, and returns a plausible number rather than an
error.

Because the held choices are not model state, they travel beside the model
and three places spell them differently. All three are read:

| Spelling | Written by |
|---|---|
| `param_fixed: {"Rg": true}` | *Export Parameters* — the GUI's "Fit?" checkboxes |
| `fixed_params: ["Rg"]` | `save_simple_fit()`, into the setup attribute of a result `.h5`, and `export_results()` |
| `fixed_params: {"Rg": 12.0}` | the resolved form `SimpleFitModel.fit()` itself takes |

The held *value* always comes from the model's own `params`; a name with no
parameter behind it is dropped rather than invented.

### Slit smearing comes from the measurement too

A config exported from a pinhole run says nothing about slit smearing, but the
curve you replay it on may be slit smeared — and comparing slit-smeared data
against an unsmeared model gives a wrong answer, not an error. So either side
can switch smearing on and neither switches it off: the config's
`use_slit_smearing`, or the data's own `is_slit_smeared`. Whichever asks for
it names the slit length, falling back to the other when it states none. This
is what `select_simple_model()` and its siblings have always done; `analyze()`
and `pyirena.batch` now do the same, for all four tools that can smear
(Unified Fit, Size Distribution, Simple Fits, Modeling).

### Annotated example

```json
{
  "_pyirena_config": {
    "file_type": "pyIrena Configuration File",
    "version": "1.2.0",
    "created": "2026-02-17T10:30:00",
    "modified": "2026-02-17T14:22:05",
    "written_by": "pyIrena 1.2.0"
  },

  "unified_fit": {
    "schema_version": 3,
    "num_levels": 2,
    "cursor_left": 0.003,
    "cursor_right": 0.45,
    "no_limits": false,

    "background": 1e-6,
    "fit_background": false,
    "background_limits": [0.0, 1e10],

    "use_slit_smearing": false,
    "slit_length": 0.0,

    "levels": [
      {
        "G": 1e10, "fit_G": true,  "G_limits":  [1e8, 1e12],
        "Rg": 100, "fit_Rg": true, "Rg_limits": [10, 1000],
        "B": 1e6,  "fit_B": true,  "B_limits":  [1e4, 1e8],
        "P": 4.0,  "fit_P": false, "P_limits":  [0, 6],
        "ETA": 0,  "fit_ETA": false,  "ETA_limits":  [0.1, 1e6],
        "PACK": 0, "fit_PACK": false, "PACK_limits": [0, 16],
        "RgCO": 0.0, "fit_RgCO": false, "RgCO_limits": [0.0, 1e6],
        "K": 1.0,
        "correlations": false,
        "mass_fractal": false,
        "link_B": false,
        "link_RGCO": false
      },
      {
        "G": 1e8,  "fit_G": true,  "G_limits":  [1e6, 1e10],
        "Rg": 10,  "fit_Rg": true, "Rg_limits": [1, 100],
        "B": 1e4,  "fit_B": true,  "B_limits":  [1e2, 1e6],
        "P": 3.5,  "fit_P": false, "P_limits":  [0, 6],
        "ETA": 0,  "fit_ETA": false,  "ETA_limits":  [0.1, 1e6],
        "PACK": 0, "fit_PACK": false, "PACK_limits": [0, 16],
        "RgCO": 100.0, "fit_RgCO": false, "RgCO_limits": [0.0, 1e6],
        "K": 1.0,
        "correlations": false,
        "mass_fractal": false,
        "link_B": false,
        "link_RGCO": true
      }
    ]
  }
}
```

### `_pyirena_config` header fields

| Field | Type | Description |
|-------|------|-------------|
| `file_type` | str | Always `"pyIrena Configuration File"` — used to validate the file |
| `version` | str | pyIrena version that originally created the file |
| `written_by` | str | `"pyIrena <version>"` — version that last wrote to this file |
| `created` | str | ISO-8601 timestamp of file creation |
| `modified` | str | ISO-8601 timestamp of last write |
| `tool` | str | Which tool the section is for; present on the embedded-setup envelope |
| `_note` | str | One line saying what the blob is and how to replay it, for whoever finds it in HDFView |

**View-only keys are not written.** A remembered folder (`last_folder`), a tab
index, a zoom toggle — these describe the exporting machine's GUI, not the
fit, and *Export Parameters* strips them
(`tool_config.VIEW_ONLY_CONFIG_KEYS`). They are kept in the state file, where
a user's view preferences belong. `last_folder` in particular used to carry an
absolute path from the author's disk into every shared config.

### `unified_fit` fields

| Field | Type | Description |
|-------|------|-------------|
| `schema_version` | int | 3 = the core dialect. Absent or 1–2 = the panel dialect |
| `num_levels` | int | Number of active structural levels (1–5) |
| `cursor_left` | float | Lower Q bound used for fitting (Å⁻¹) |
| `cursor_right` | float | Upper Q bound used for fitting (Å⁻¹) |
| `no_limits` | bool | If true, ignore user limits and use wide defaults |
| `background` | float | Flat background value (cm⁻¹) |
| `fit_background` | bool | Whether to fit the background |
| `background_limits` | [float, float] | Bounds for the background |
| `use_slit_smearing` | bool | Smear the model before comparison with slit-smeared data |
| `slit_length` | float | Slit length (Å⁻¹); file-derived unless overridden |
| `levels` | list | One entry per level (see below) |

### Per-level fields

Each entry in `levels` describes one structural level.

| Field | Type | Description |
|-------|------|-------------|
| `G` | float | Guinier prefactor (cm⁻¹) |
| `fit_G` | bool | Fit G? |
| `G_limits` | [float, float] | Bounds for G during fitting |
| `Rg` | float | Radius of gyration (Å) |
| `fit_Rg` / `Rg_limits` | bool / pair | Fit flag and bounds for Rg |
| `B` | float | Porod/power-law prefactor |
| `fit_B` / `B_limits` | bool / pair | Fit flag and bounds for B |
| `P` | float | Power-law slope |
| `fit_P` / `P_limits` | bool / pair | Fit flag and bounds for P |
| `ETA` | float | Correlation distance (Å) — used when `correlations=true` |
| `fit_ETA` / `ETA_limits` | bool / pair | Fit flag and bounds for ETA |
| `PACK` | float | Packing factor — used when `correlations=true` |
| `fit_PACK` / `PACK_limits` | bool / pair | Fit flag and bounds for PACK |
| `RgCO` | float | Cutoff radius linking to the smaller level (Å); always 0 for level 1 |
| `fit_RgCO` / `RgCO_limits` | bool / pair | Fit flag and bounds for the cutoff |
| `K` | float | Beaucage correction factor (1.0 when P > 3, else 1.06); derived from P |
| `correlations` | bool | Enable the Born-Green correlation function for this level |
| `mass_fractal` | bool | Mass-fractal mode: derive B from G, Rg and P accordingly |
| `link_B` | bool | Estimate B from G, Rg and P (Hammouda) rather than fitting it |
| `link_RGCO` | bool | Link this level's cutoff to the Rg of the level below |

<details>
<summary>The legacy panel spelling of the same level (still read)</summary>

```json
{
  "level": 1,
  "G":    { "value": 1e10, "fit": true,  "low_limit": 1e8, "high_limit": 1e12 },
  "Rg":   { "value": 100,  "fit": true,  "low_limit": 10,  "high_limit": 1000 },
  "B":    { "value": 1e6,  "fit": true,  "low_limit": 1e4, "high_limit": 1e8  },
  "P":    { "value": 4.0,  "fit": false, "low_limit": 0,   "high_limit": 6    },
  "ETA":  { "value": 0,    "fit": false, "low_limit": 0.1, "high_limit": 1e6  },
  "PACK": { "value": 0,    "fit": false, "low_limit": 0,   "high_limit": 16   },
  "RgCutoff": 0.0,
  "correlated": false,
  "estimate_B": false,
  "link_rgco": false
}
```

`RgCutoff` → `RgCO`, `correlated` → `correlations`, `estimate_B` → `link_B`,
`link_rgco` → `link_RGCO`. The panel vocabulary has no room for `K`,
`mass_fractal`, or `RgCO`'s own flag and bounds, which is one reason it is no
longer written.

</details>

---

## `fit_unified`

```python
from pyirena.batch import fit_unified

result = fit_unified(
    data_file,          # str or Path — input SAS data file
    config_file,        # str or Path — pyIrena JSON config file
    save_to_nexus=True  # bool — write results to NXcanSAS HDF5 file
)
```

### What it does, step by step

1. **Loads the config file** — any of the four wrappers (see
   [Four envelopes, one reader](#four-envelopes-one-reader)) — and reads the
   `unified_fit` settings.
2. **Loads data** — detects format by file extension:
   - `.dat` / `.txt` / `.csv` → column-delimited text (Q, Intensity, Error),
     converted to an NXcanSAS sibling first
   - anything else → NXcanSAS HDF5 via `readGenericNXcanSAS`
3. **Applies Q range** — masks data to `[cursor_left, cursor_right]` from config.
   If either cursor is absent, the full Q range is used.
4. **Builds `UnifiedFitModel`** — constructs `UnifiedLevel` objects from config
   values, fit flags, and limits.  Respects `no_limits` flag.
5. **Runs the fit** — calls `model.fit(q, intensity, error)`. With
   `with_uncertainty=True` it then calls
   `UnifiedFitModel.calculate_uncertainty_mc`, the same code as the GUI's
   *Analyze Results*: the fitted model (links, limits, slit smearing) is
   refitted `n_mc_runs` times to data perturbed by the measured σ. Data
   without measured uncertainties get σ estimated from the data, for the fit
   and the perturbations alike (since 1.5.0; see
   [Data without uncertainties](uncertainty-estimate.md)).
6. **Saves results** *(if `save_to_nexus=True`)* — writes to NXcanSAS HDF5:
   - NXcanSAS input → results appended to the same file
   - Text input → the converted `<stem>.h5` next to the text file (or the
     next free name, see `guides/data-import-and-cleaning.md`)
7. **Returns** a result dict (see [Return structures](#return-structures)).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_file` | `str` or `Path` | required | Path to SAS data file |
| `config_file` | `str` or `Path` | required | Path to pyIrena JSON config |
| `save_to_nexus` | `bool` | `True` | Save fit results to NXcanSAS HDF5 |
| `with_uncertainty` | `bool` | `False` | Monte-Carlo uncertainties after the fit (step 5) |
| `n_mc_runs` | `int` | `10` | Number of Monte-Carlo refits |

### Returns

`dict` (see [Return structures](#return-structures)). A fatal error before fitting
(file not found, invalid config, data unreadable) gives a dict with `success=False`, `message` (why), `stage` (`input`, `config`, `load`, `fit`, `save` or `result`) and `output_file=None` ([On failure](#on-failure); `None` before 1.5.0).
A failed fit (optimizer did not converge) returns the full dict with `success=False`.

---

## `fit_sizes`

```python
from pyirena.batch import fit_sizes

result = fit_sizes(
    data_file,           # str or Path — input SAS data file
    config_file,         # str or Path — pyIrena JSON config with 'sizes' section
    save_to_nexus=True,  # bool — write results to NXcanSAS HDF5 file
    with_uncertainty=False,
    n_mc_runs=10,
)
```

### What it does

Reads the `sizes` section from the config file and runs the size-distribution
inversion (same four methods as the GUI: Regularization, MaxEnt, TNNLS, Monte Carlo).
Saves the volume size distribution, number size distribution, cumulative
distributions (volume and number), residuals, and all scalar parameters to
`entry/sizes_results` in the HDF5 file.

With `with_uncertainty=True` the per-bin σ of the distribution is computed by
`SizesDistribution.calculate_uncertainty_mc` — the GUI's *Calc. Uncertainty
(MC)*: the data are perturbed with the σ the fit weights by, so fractional
error and error scaling are honoured (up to 1.2.1 batch used the raw file
error). Without measured uncertainties, or with `uncertainty_mode:
"estimate"`, σ is estimated from the data and the refits reuse that estimate
(since 1.5.0). `n_mc_runs=None` takes
the config's `unc_n_runs`. The file then also carries `distribution_std` and
the σ of the scalars — `rg_std`, `volume_fraction_std`, `peak_r_std` (scalar
datasets next to `rg`, so Collect Values and Tabulate Results pick them up) —
with `mc_n_runs` / `mc_n_ok` / `mc_sigma_source` attributes. The GUI's
*Store in File* and the API's `save_sizes_fit` write the same keys after an
uncertainty run; files without them read back as `None`.

### Returns

`dict` with keys `success`, `message`, `input_file`, `config_file`, `output_file`,
and all the scalar values produced by the inversion (same as `load_sizes_results()`).

---

## `fit_simple`

```python
from pyirena.batch import fit_simple

result = fit_simple(
    data_file,            # str or Path — input SAS data file
    config,               # dict or SimpleFitModel
    with_uncertainty=False,
    n_mc_runs=50,
    q_min=None,           # float or None — lower Q bound (Å⁻¹)
    q_max=None,           # float or None — upper Q bound (Å⁻¹)
    verbose=True,
)
```

### What it does

Fits a single analytical model to one SAS file and saves the results to
`entry/simple_fit_results` of the file the data were read from (the NXcanSAS
sibling for text input). `load_slit_smeared=True` (or the config key
`"load_slit_smeared"`) loads the file's slit-smeared copy and fits it with a
smeared model, as Unified, Size Distribution and Modeling do; up to 1.3.1
`fit_simple_from_config` dropped the key and fitted the desmeared copy as
pinhole.  The `config` argument accepts
either a `SimpleFitModel` instance or a plain dict:

```python
# Minimal dict config
result = fit_simple("sample.h5",
                    {'model': 'Guinier', 'params': {'I0': 1.0, 'Rg': 50.0}})

# With bounds and complex background
result = fit_simple("sample.h5", {
    'model':          'Sphere',
    'params':         {'Scale': 1e6, 'R': 100.0},
    'limits':         {'Scale': [1e3, 1e9], 'R': [10.0, 1000.0]},
    'use_complex_bg': True,
})

# With Monte Carlo uncertainty
result = fit_simple("sample.h5",
                    {'model': 'Guinier'},
                    with_uncertainty=True,
                    n_mc_runs=100,
                    q_min=0.005, q_max=0.1)
```

### Supported models

| Model | Key parameters |
|-------|---------------|
| `Guinier` | I0, Rg |
| `Guinier Rod` | I0, Rc |
| `Guinier Sheet` | I0, Rg |
| `Porod` | Kp, Background |
| `Power Law` | P, Exponent, Background |
| `Sphere` | Scale, R |
| `Spheroid` | Scale, R, Beta |
| `Debye-Bueche` | Prefactor, Eta, CorrLength |
| `Teubner-Strey` | I0, CorrLength, RepeatDist (Prefactor, A, C1, C2 before 1.5.0; converted when read) |
| `Benedetti-Ciccariello` | SolidSLD, VoidSLD, LayerSLD, Sp, t |
| `Hermans` | B, AmorphThick, AmorphSigma, LamThick, LamSigma |
| `Hybrid Hermans` | Hermans params + G2, Rg2, G3, Rg3, B3, P3 |
| `Unified Born Green` | Rg1, B1, Pack, CorrDist, StackIrreg, kI |

Use `from pyirena import MODEL_NAMES` for the full list at runtime.

### Returns

`dict` with keys `success`, `model`, `params`, `params_std`, `I_model`, `q`,
`residuals`, `chi2`, `reduced_chi2`, `dof`, `derived`, `output_file`.  On failure: `success=False`
and `error` message.  If the data file cannot be loaded: a dict with `success=False`, `message` (why), `stage` (`input`, `config`, `load`, `fit`, `save` or `result`) and `output_file=None` ([On failure](#on-failure); `None` before 1.5.0).

---

## `fit_waxs`

```python
from pyirena.batch import fit_waxs

result = fit_waxs(
    data_file,          # str or Path — input WAXS data file (HDF5 or text)
    config_file,        # str or Path — pyIrena JSON config with 'waxs_peakfit' section
    save_to_nexus=True, # bool — write results to entry/waxs_peakfit_results in HDF5
)
```

`fit_waxs` is a short alias for `fit_waxs_peaks_from_config`.  It reads the
`waxs_peakfit` section from a `pyirena_config.json` produced by the **WAXS Peak
Fit** GUI panel's **Export Parameters** button, fits all configured peaks plus
background, and (if `save_to_nexus=True`) writes results back to the HDF5 file.

### What it does, step by step

1. **Loads the config file** — reads the `'waxs_peakfit'` settings from any of
   the four wrappers.
2. **Loads data** — same format detection as `fit_unified` (`.dat`/`.txt`/`.csv`
   via the text reader into an NXcanSAS sibling, anything else as HDF5).
3. **Applies Q range** — masks data to `[q_min, q_max]` stored in the config
   (set by the GUI cursors at Export time).
4. **Auto-finds peaks** *(if config has `peak_find` section and no explicit
   peaks)*  — Savitzky-Golay background subtraction + `scipy.signal.find_peaks`.
5. **Fits peaks + background** — `scipy.optimize.curve_fit` with the peak
   shapes and background polynomial specified in the config; bounds are applied
   unless `no_limits=true`.
6. **Saves results** *(if `save_to_nexus=True`)* — writes
   `entry/waxs_peakfit_results` (NXprocess group) to the HDF5 file the data
   were read from (the NXcanSAS sibling for text input), including
   per-peak parameter arrays, fit curve, background curve, and residuals.
7. **Returns** a result dict (see below).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_file` | `str` or `Path` | required | Path to WAXS data file |
| `config_file` | `str` or `Path` | required | Path to pyIrena JSON config |
| `save_to_nexus` | `bool` | `True` | Save fit results to NXcanSAS HDF5 |
| `with_uncertainty`, `n_mc_runs` | | | Accepted because `fit_pyirena` passes them to every tool, but WAXS has no Monte-Carlo estimate: every fit returns the `curve_fit` covariance σ, and the result says so (`uncertainty_method: "covariance"`) |

### Returns

`dict` with keys:

| Key | Type | Description |
|-----|------|-------------|
| `success` | bool | True if `curve_fit` converged |
| `message` | str | Human-readable status |
| `n_peaks` | int | Number of peaks fitted |
| `bg_shape` | str | Background shape used (e.g. `"Cubic"`) |
| `chi2` | float | χ² (sum of squared weighted residuals) |
| `reduced_chi2` | float | χ² / degrees of freedom |
| `dof` | int | Degrees of freedom |
| `q_min` | float | Lower Q bound used (Å⁻¹) |
| `q_max` | float | Upper Q bound used (Å⁻¹) |
| `q` | ndarray | Q array in fit range (Å⁻¹) |
| `I_fit` | ndarray | Total model intensity over `q` |
| `I_bg` | ndarray | Background-only curve over `q` |
| `residuals` | ndarray | Normalized residuals `(I − fit) / σ` |
| `bg_params` | dict | Fitted background coefficients with uncertainties |
| `peaks` | list | Per-peak dicts: `shape`, `Q0`, `A`, `FWHM`, (`eta`) each with `value` and `std` |
| `output_file` | Path or None | HDF5 file the result was written to; None when nothing was written |

Fatal pre-fit errors (file not found, data unreadable) give a dict with `success=False`, `message` (why), `stage` (`input`, `config`, `load`, `fit`, `save` or `result`) and `output_file=None` ([On failure](#on-failure); `None` before 1.5.0).

### Peak profile shapes

| Shape | Parameters | Notes |
|-------|-----------|-------|
| `Gauss` | A, Q0, FWHM | Symmetric Gaussian; A = peak height |
| `Lorentz` | A, Q0, FWHM | Symmetric Lorentzian; A = peak height |
| `Pseudo-Voigt` | A, Q0, FWHM, eta | η·Lorentz + (1−η)·Gauss; eta ∈ [0, 1] |
| `LogNormal` | A, Q0, FWHM | Asymmetric; mode at Q0, width from FWHM |

### Background shapes

| Shape | Parameters |
|-------|-----------|
| `Constant` | bg0 |
| `Linear` | bg0, bg1 |
| `Cubic` | bg0, bg1, bg2, bg3 |
| `5th Polynomial` | bg0 … bg5 |

### Example

```python
from pyirena.batch import fit_waxs

# Fit one file
result = fit_waxs("NaHCO3_sample.h5", "pyirena_config.json")
if result and result['success']:
    print(f"Fitted {result['n_peaks']} peak(s),  "
          f"reduced-χ² = {result['reduced_chi2']:.4g}")
    for i, pk in enumerate(result['peaks']):
        q0   = pk['Q0']['value']
        fwhm = pk['FWHM']['value']
        A    = pk['A']['value']
        print(f"  Peak {i+1}: Q0={q0:.4f}  FWHM={fwhm:.4f}  A={A:.4g}")

# Batch over many files
from pathlib import Path
data_files = sorted(Path("data/").glob("*_waxs.h5"))
for f in data_files:
    r = fit_waxs(f, "pyirena_config.json")
    if r and r['success']:
        print(f"{f.name}: {r['n_peaks']} peaks, χ²r={r['reduced_chi2']:.3g}")
```

---

## `fit_modeling`

```python
from pyirena.batch import fit_modeling

result = fit_modeling(
    data_file,              # str or Path — input SAS data file
    config_file,            # str or Path — pyIrena JSON config with 'modeling' section
    save_to_nexus=True,     # bool — write results to NXcanSAS HDF5 file
    with_uncertainty=False, # bool — run MC uncertainty estimation after the main fit
    n_mc_runs=10,           # int — number of MC runs (used when with_uncertainty=True)
    mc_workers=None,        # int — worker processes for the MC passes; None = use the config
    random_seed=None,       # int — seeds the global (DE) search and the MC perturbations
)
```

### What it does, step by step

1. **Loads the config file** — reads
   the `modeling` section (written by the **Modeling** GUI panel's **Export Parameters**
   button).
2. **Loads data** — same format detection as `fit_unified` (`.dat`/`.txt`/`.csv`
   via the text reader into an NXcanSAS sibling, anything else as HDF5).
3. **Builds populations** — deserializes each population dict from the config into
   the appropriate dataclass based on the `pop_type` field.
4. **Runs the fit** — `ModelingEngine.fit()` using `scipy.optimize.least_squares`
   (TRF with bounds) or Nelder-Mead when `no_limits=True`. If the config's
   `modeling` section sets `"fit_method": "global"`, a `differential_evolution`
   global search runs first to locate the basin, followed by a local TRF polish
   (recommended for multimodal monodisperse core-shell / core-shell-shell fits).
   `fit_method` is ignored — forced to local — when `no_limits` is true, since
   the global search needs finite bounds. The `"de_workers"` key (int, default
   `1`) sets the number of worker processes for the global search; `>1` or `-1`
   (all cores) parallelizes the DE population evaluation, with automatic
   fallback to serial if the host cannot start workers.
5. **MC uncertainty** *(if `with_uncertainty=True`)* — re-fits `n_mc_runs` noise-perturbed
   copies of the data and accumulates per-parameter standard deviations (always
   using the fast local refinement, even when `fit_method` is `global`). Passes
   are independent, so they are spread over worker processes: the `mc_workers`
   argument, or failing that the config's `"mc_workers"` key, sets how many —
   `0` = auto (`cpu_count - 2`, the default), `1` = serial, `N > 1` = explicit.
   Short runs stay serial automatically, and the passes fall back to serial with
   a warning if the host cannot start workers. Results do not depend on the
   worker count.
6. **Saves results** *(if `save_to_nexus=True` and input is HDF5)* — writes
   `entry/modeling_results` to the HDF5 file.
7. **Returns** a result dict (see below).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_file` | `str` or `Path` | required | Path to SAS data file |
| `config_file` | `str` or `Path` | required | Path to pyIrena JSON config containing a `modeling` section |
| `save_to_nexus` | `bool` | `True` | Save fit results to NXcanSAS HDF5; ignored for text-file inputs |
| `with_uncertainty` | `bool` | `False` | Run Monte Carlo uncertainty estimation |
| `n_mc_runs` | `int` | `10` | Number of MC passes for uncertainty estimation |
| `mc_workers` | `int` or `None` | `None` | Worker processes for the MC passes, overriding the config's `mc_workers`. `0` = auto (`cpu_count - 2`), `1` = serial, `N > 1` = explicit. Keep at `1` when parallelising over files instead — nest one level of parallelism, not two |
| `random_seed` | `int` or `None` | `None` | Seeds the global search (config `fit_method: "global"`) and the Monte-Carlo perturbations, so both are reproducible. `None` leaves them unseeded |

### Population types

The Modeling tool supports six population types, each stored in the config with
a `pop_type` field:

| `pop_type` | Dataclass | Description |
|------------|-----------|-------------|
| `size_dist` | `SizeDistPopulation` | Parametric size distribution (Gauss, LogNormal, LSW, Schulz-Zimm, Ardell) convolved with a form factor and optional structure factor |
| `unified_level` | `UnifiedLevelPopulation` | Beaucage Unified Fit level: G·exp(−q²Rg²/3) + B·Q*⁻ᴾ + optional Born-Green correlations |
| `diffraction_peak` | `DiffractionPeakPopulation` | Gaussian, Lorentzian, or pseudo-Voigt peak at Q₀ |
| `guinier_porod` | `GuinierPorodPopulation` | Piecewise Guinier-Porod model (Hammouda 2010); 6 shape params G, Rg1, s1, P, Rg2, s2 + optional RgCO and Born-Green correlations |
| `mass_fractal` | `MassFractalPopulation` | Mass fractal aggregate (Teixeira 1988); sphere primary particles; params Phi, Radius, Dv, Ksi, Eta, Contrast |
| `surface_fractal` | `SurfaceFractalPopulation` | Surface fractal (Teixeira 1988); params Surface, Ds, Ksi, Contrast + optional Porod transition at Qc |

Up to 10 populations of any type can be combined in a single fit.

### Returns

```python
{
    'success':     bool,            # True if the optimizer converged
    'message':     str,             # human-readable status line, e.g.
                                    # "Modeling fit complete — χ²/dof=1.23, 2 active population(s)"
    'result':      ModelingResult,  # fully populated result object; see below
    'output_file': Path | None,     # HDF5 file written, or None
}
```

`result` is a `ModelingResult` dataclass with fields:

| Field | Type | Description |
|-------|------|-------------|
| `success` | bool | Whether the optimizer converged |
| `message` | str | Status message from the engine |
| `chi_squared` | float | χ² (weighted sum of squared residuals) |
| `reduced_chi_squared` | float | χ² / degrees of freedom |
| `n_active_pops` | int | Number of enabled populations |
| `pop_indices` | list[int] | 0-based indices of enabled populations |
| `params_std` | dict | Per-parameter standard deviations (populated after MC uncertainty) |
| `q` | ndarray | Q array used for fitting (Å⁻¹) |
| `I_total` | ndarray | Total model intensity over `q` |
| `I_per_pop` | list[ndarray] | Per-population intensity contributions |

Fatal pre-fit errors (file not found, config unreadable, data load failure) give
a dict with `success=False`, `message` (why), `stage` (`input`, `config`, `load`, `fit`, `save` or `result`) and `output_file=None` ([On failure](#on-failure); `None` before 1.5.0).  A non-converging optimizer returns the full dict with `success=False`.

### Example

```python
from pyirena.batch import fit_modeling

# Single file
result = fit_modeling("sample.h5", "pyirena_config.json")
if result and result['success']:
    r = result['result']
    print(f"χ²/dof = {r.reduced_chi_squared:.4g}")
    print(f"Active populations: {r.n_active_pops}")

# With MC uncertainty
result = fit_modeling(
    "sample.h5", "pyirena_config.json",
    with_uncertainty=True, n_mc_runs=50,
)

# Batch over many files
from pathlib import Path
for f in sorted(Path("data/").glob("*.h5")):
    r = fit_modeling(f, "pyirena_config.json")
    status = "OK" if r and r['success'] else "FAIL"
    chi2 = f"{r['result'].reduced_chi_squared:.4g}" if r and r['success'] else "—"
    print(f"{status}  {f.name}  χ²/dof={chi2}")
```

---

## `fit_saxs_morph`

```python
from pyirena.batch import fit_saxs_morph

result = fit_saxs_morph(
    data_file,              # str or Path — input SAS data file
    config_file,            # str or Path — pyIrena JSON config with 'saxs_morph' section
    save_to_nexus=True,     # bool — write voxelgram + metadata to NXcanSAS HDF5 file
    with_uncertainty=False, # bool — reserved for API symmetry; ignored (no fittable parameters)
    n_mc_runs=10,           # int — reserved for API symmetry; ignored
)
```

SAXS Morph reconstructs a three-dimensional two-phase voxelgram whose simulated
I(Q) matches your measured SAXS curve.  The algorithm uses the measured scattering
curve to derive the spectral density function F(k), then draws a random Gaussian
field in reciprocal space, band-limits it at the data's q_max to suppress ringing,
thresholds it at the volume fraction that produces the requested φ, and evaluates
χ² against the experimental data.  No iterative parameter fitting takes place;
the volume fraction and contrast (or scattering length density difference) are set
by the user — this is a direct inversion, not an optimisation.

See the [SAXS Morph GUI documentation](../tools/saxs-morph.md) for background theory
and a description of all GUI controls.

### What it does, step by step

1. **Loads the config file** — reads
   the `saxs_morph` section (written by the **SAXS Morph** panel's **Export
   Parameters** button).
2. **Loads data** — same format detection as `fit_unified` (`.dat`/`.txt`/`.csv`
   via the text reader into an NXcanSAS sibling, anything else as HDF5).
3. **Applies Q range** — masks data to `[q_min, q_max]` from config.
4. **Pre-fits background** *(if windows are configured)*:
   - **Power-law pre-fit** over `[power_law_q_min, power_law_q_max]` → resolves
     `B` and `P` in I_bg(Q) = B·Q⁻ᴾ.
   - **Flat-background pre-fit** over `[background_q_min, background_q_max]` →
     resolves the flat background level.
5. **Subtracts background** from the data; derives contrast Δρ² from the Porod
   invariant if `input_mode='phi'`, or derives φ if `input_mode='contrast'`.
6. **Computes voxelgram** at `voxel_size_render` — builds the
   autocorrelation γ(r), Fourier-transforms to the spectral density F(k),
   band-limits at q_max, generates a Gaussian random field, and thresholds to
   obtain a binary {0, 1} voxelgram.
7. **Re-renders at render resolution** (`voxel_size_render`) using the same RNG
   seed for the final high-resolution voxelgram.
8. **Evaluates χ²** — simulates I(Q) from the voxelgram and compares to data.
9. **Computes topology metrics** — Euler characteristic, genus, connectivity, and
   specific surface area S/V.
10. **Saves results** *(if `save_to_nexus=True` and input is HDF5)* — writes the
    voxelgram array and all scalar results to `entry/saxs_morph_results` in the HDF5 file.
11. **Returns** a result dict (see below).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_file` | `str` or `Path` | required | Path to SAS data file |
| `config_file` | `str` or `Path` | required | Path to pyIrena JSON config containing a `saxs_morph` section |
| `save_to_nexus` | `bool` | `True` | Save voxelgram and metrics to NXcanSAS HDF5; ignored for text-file inputs |

Unlike the other five `fit_*` functions this one takes no `with_uncertainty` /
`n_mc_runs`: SAXS Morph has no fittable model parameters, so there is nothing
for Monte Carlo to perturb. The two arguments used to be accepted and silently
ignored; they were removed in issue #29.

### `saxs_morph` config section fields

| Field | Type | Description |
|-------|------|-------------|
| `q_min` | float or null | Lower Q bound of the fitting window (Å⁻¹) |
| `q_max` | float or null | Upper Q bound of the fitting window (Å⁻¹) |
| `power_law_q_min` | float or null | Lower Q bound for power-law background pre-fit (Å⁻¹); null = skip |
| `power_law_q_max` | float or null | Upper Q bound for power-law background pre-fit (Å⁻¹); null = skip |
| `background_q_min` | float or null | Lower Q bound for flat-background pre-fit (Å⁻¹); null = skip |
| `background_q_max` | float or null | Upper Q bound for flat-background pre-fit (Å⁻¹); null = skip |
| `voxel_size_render` | int | Cube side length (voxels) for the final high-resolution voxelgram (e.g. `256` or `512`) |
| `box_size_A` | float | Physical edge length of the voxel cube (Å); sets the real-space scale |
| `input_mode` | str | `"phi"` — φ given, Δρ² derived; `"contrast"` — Δρ² given, φ derived; `"both"` — both given (no invariant derivation) |
| `volume_fraction` | float | Target solid-phase volume fraction φ ∈ (0, 1) |
| `contrast` | float | Scattering contrast Δρ² (cm⁻⁴) |
| `power_law_B` | float | Power-law prefactor B (cm⁻¹·Å⁻ᴾ); 0 = no power-law background |
| `power_law_P` | float | Power-law exponent P; used with `power_law_B` |
| `background` | float | Flat background level (cm⁻¹); 0 = no flat background |
| `smooth_sigma` | float | Gaussian smoothing σ applied after thresholding (voxels); 0 = disabled |
| `rng_seed` | int or null | RNG seed for reproducible voxelgram generation; null = random |

### Returns

`dict`; on a fatal error (file not found, config missing, data unreadable) a dict with `success=False`, `message` (why), `stage` (`input`, `config`, `load`, `fit`, `save` or `result`) and `output_file=None` ([On failure](#on-failure); `None` before 1.5.0).

```python
{
    'success':     bool,             # True if voxelgram was computed without error
    'message':     str,              # e.g. "SAXS Morph complete — χ²/dof=1.07, φ=0.312, pitch=3.91 Å"
    'result':      SaxsMorphResult,  # complete result object (see below)
    'output_file': Path | None,      # HDF5 file written, or None
}
```

`result` is a `SaxsMorphResult` dataclass with the following key attributes:

| Attribute | Type | Description |
|-----------|------|-------------|
| `chi_squared` | float | χ² (weighted sum of squared residuals) |
| `reduced_chi_squared` | float | χ² / degrees of freedom |
| `dof` | int | Degrees of freedom |
| `voxelgram` | ndarray | `uint8`, shape `(N, N, N)`, values 0 (void) or 1 (solid) |
| `voxel_size` | int | Cube side length N (voxels) |
| `box_size_A` | float | Physical box size (Å) |
| `voxel_pitch_A` | float | Physical voxel edge length (Å) = `box_size_A / voxel_size` |
| `phi_actual` | float | Realized solid-phase volume fraction after thresholding |
| `rg_A` | float | Radius of gyration estimated from the model I(Q) (Å) |
| `q_max_model_A` | float | Voxel Nyquist limit π / voxel_pitch_A (Å⁻¹) |
| `porod_K_struct` | float | Porod prefactor extracted from the structural I(Q) |
| `specific_surface_area_inv_A` | float | Specific surface area S/V (Å⁻¹) |
| `morphology_metrics` | `MorphologyMetrics` or `None` | Topology metrics: Euler characteristic, genus, connected components |
| `data_q` | ndarray | Q array over the fit window (Å⁻¹) |
| `data_I` | ndarray | Measured intensity over the fit window (cm⁻¹) |
| `data_I_corr` | ndarray | Background-subtracted intensity (cm⁻¹) |
| `model_I` | ndarray | Model intensity over the fit window (cm⁻¹) |
| `gamma_r` | ndarray | Autocorrelation function γ(r) |
| `r_grid` | ndarray | Real-space distance grid for γ(r) (Å) |
| `spectral_F` | ndarray | Spectral density F(k) used to generate the random field |
| `spectral_k` | ndarray | Wavenumber grid for F(k) (Å⁻¹) |
| `config` | `SaxsMorphConfig` | Full configuration used for this run |

### Example

```python
from pyirena.batch import fit_saxs_morph

# Single file — uses all settings from the exported config
result = fit_saxs_morph("sample.h5", "pyirena_config.json")
if result and result['success']:
    r = result['result']
    print(f"χ²/dof          = {r.reduced_chi_squared:.4g}")
    print(f"φ_actual        = {r.phi_actual:.4f}")
    print(f"voxel pitch     = {r.voxel_pitch_A:.2f} Å")
    print(f"Rg              = {r.rg_A:.1f} Å")
    print(f"S/V             = {r.specific_surface_area_inv_A:.4g} Å⁻¹")
    print(f"voxelgram shape = {r.voxelgram.shape}")   # (N, N, N)

# In-memory only — no file written
result = fit_saxs_morph("sample.h5", "pyirena_config.json", save_to_nexus=False)
voxelgram = result['result'].voxelgram   # uint8 ndarray ready for VTK, numpy, etc.

# Access topology metrics
m = result['result'].morphology_metrics
if m is not None:
    print(f"Euler number = {m.euler_number},  genus = {m.genus}")

# Visualise I(Q) fit with matplotlib
import matplotlib.pyplot as plt
r = result['result']
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
ax = axes[0]
ax.loglog(r.data_q, r.data_I, 'k.', ms=3, label='data')
ax.loglog(r.data_q, r.model_I, 'r-', lw=1.5, label='model')
ax.set_xlabel('Q (Å⁻¹)'); ax.set_ylabel('I(Q) (cm⁻¹)'); ax.legend()
ax = axes[1]
ax.imshow(r.voxelgram[r.voxel_size // 2], cmap='gray', origin='lower')
ax.set_title(f"Central slice  φ={r.phi_actual:.3f}")
plt.tight_layout(); plt.show()

# Batch over many files
from pathlib import Path
for f in sorted(Path("data/").glob("*.h5")):
    r = fit_saxs_morph(f, "pyirena_config.json")
    if r and r['success']:
        res = r['result']
        print(f"{f.name}: χ²/dof={res.reduced_chi_squared:.3g}  φ={res.phi_actual:.4f}")
```

### Lower-level engine API

For scripting workflows that bypass the config file entirely:

```python
from pyirena.core.saxs_morph import SaxsMorphConfig, SaxsMorphEngine
import numpy as np

cfg = SaxsMorphConfig(
    q_min=0.001, q_max=0.30,
    power_law_q_min=0.001, power_law_q_max=0.005,
    background_q_min=0.25,  background_q_max=0.30,
    voxel_size_render=256,
    box_size_A=1000.0,
    input_mode='phi',        # derive contrast from invariant
    volume_fraction=0.30,
    smooth_sigma=1.0,
    rng_seed=42,
)

engine = SaxsMorphEngine()
result = engine.compute_voxelgram(cfg, q, I, dI)   # numpy arrays
print(f"χ²/dof = {result.reduced_chi_squared:.4g}")
print(f"φ_actual = {result.phi_actual:.4f}")
```

---

## `merge_data`

```python
from pyirena.batch import merge_data

result = merge_data(
    file1,                  # str or Path — DS1 file (lower-Q, absolute scale)
    file2,                  # str or Path — DS2 file (higher-Q)
    config_file=None,       # str or Path or None — JSON merge config file
    save_to_nexus=True,     # bool — write merged file to disk
    output_folder=None,     # str or Path or None — where to write the file
    verbose=True,           # bool — print progress to stdout
)
```

Unlike the fitting functions, `merge_data` uses its own **merge config file**
(produced by the GUI's **Save JSON Config** button) rather than the shared
`pyirena_config.json` format.  See the [Data Merge tool documentation](../tools/data-merge.md)
for the full config file reference.

### What it does, step by step

1. **Loads data** from both files — detects format by extension:
   - `.h5` / `.hdf5` / `.hdf` → NXcanSAS or generic HDF5
   - `.dat` / `.txt` → column-delimited text (Q, I, dI)
2. **Reads the merge config** *(if provided)* — sets Q overlap range and
   optimisation options (scale, Q shift, split mode, etc.).
   If no config is given, the overlap is auto-detected as the central 80 % of
   the Q intersection and all default options are used.
3. **Optimises** — Nelder-Mead minimisation (or a closed-form WLS solve for
   the default `scale_dataset=2`) of weighted χ² in the overlap region to
   find the best scale factor and/or constant background (each independently
   optional via `fit_scale`/`fit_background` — at least one must stay
   enabled), and optional Q shift.
4. **Merges** — assembles the combined Q/I/dI/dQ arrays, trimming DS1 at the
   right cursor and DS2 at the left cursor (or splitting hard at the left
   cursor when `split_at_left_cursor=True`).
5. **Saves** *(if `save_to_nexus=True`)* — copies DS1 (if NXcanSAS) to the
   output folder, replaces the Q/I/Idev/Qdev arrays with the merged data, and
   appends an `entry/data_merge_results` provenance group.  For non-NXcanSAS
   DS1 files a fresh NXcanSAS file is created.
6. **Returns** a result dict (see below).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `file1` | `str` or `Path` | required | DS1 file (lower-Q, absolute intensity scale cm⁻¹) |
| `file2` | `str` or `Path` | required | DS2 file (higher-Q, any scale) |
| `config_file` | `str`, `Path`, or `None` | `None` | Merge JSON config (see [Config file format](../tools/data-merge.md#config-file-format)).  All keys optional; missing keys use defaults |
| `save_to_nexus` | `bool` | `True` | Write merged data to a NXcanSAS HDF5 file |
| `output_folder` | `str`, `Path`, or `None` | `None` | Output directory.  If `None`, a folder `{DS1_folder}_merged/` is created next to DS1's parent |
| `verbose` | `bool` | `True` | Print scale / BG / χ² results to stdout |

### Returns

`dict` on success, `None` on fatal error (file not found, no Q overlap, etc.).
A non-converged optimisation still returns a dict with `success=False`.

```python
{
    'q':           np.ndarray,        # merged Q array (Å⁻¹), sorted ascending
    'I':           np.ndarray,        # merged intensity (cm⁻¹)
    'dI':          np.ndarray,        # merged uncertainty (cm⁻¹)
    'dQ':          np.ndarray | None, # merged Q-resolution, or None
    'scale':       float,             # optimised (or fixed) scale factor
    'q_shift':     float,             # optimised (or fixed) Q shift (Å⁻¹)
    'background':  float,             # optimised background subtracted from DS1 (cm⁻¹)
    'chi_squared': float,             # weighted χ² in the overlap region
    'success':     bool,              # True if the optimiser converged
    'output_path': str | None,        # full path to the written file, or None
}
```

### Examples

```python
from pyirena.batch import merge_data

# Merge two files — auto-detect overlap, save to default folder
result = merge_data("saxs/sample_001.h5", "waxs/sample_001.h5")
if result and result['success']:
    print(f"scale={result['scale']:.4g}  BG={result['background']:.4g}")
    print(f"Saved to: {result['output_path']}")

# Use a saved config file
result = merge_data(
    "saxs/sample_001.h5",
    "waxs/sample_001.h5",
    config_file="merge_config.json",
    output_folder="merged/",
)

# In-memory only — no file written
result = merge_data(
    "saxs/sample_001.h5",
    "waxs/sample_001.h5",
    config_file="merge_config.json",
    save_to_nexus=False,
)
q, I, dI = result['q'], result['I'], result['dI']

# Batch over matched pairs
from pathlib import Path
saxs_files = sorted(Path("saxs/").glob("*.h5"))
waxs_files = sorted(Path("waxs/").glob("*.h5"))

for f1, f2 in zip(saxs_files, waxs_files):
    r = merge_data(f1, f2, config_file="merge_config.json", output_folder="merged/")
    status = "OK" if r and r['success'] else "FAIL"
    print(f"{status}  {f1.name} + {f2.name}")
```

### Command-line script

For folder-level batch processing from the shell, use the included helper script:

```bash
python scripts/batch_merge.py \
    --folder1 saxs/ \
    --folder2 waxs/ \
    --config merge_config.json \
    --output merged/
```

Run `python scripts/batch_merge.py --help` for full option reference.

---

## `average_data`

```python
from pyirena.batch import average_data

result = average_data(
    data_files,                         # list[str | Path] — files to average
    output_folder=None,                 # str | Path | None — where to save
    verbose=True,                       # bool — print progress to stdout
    similarity_check=False,             # bool — run similarity filter first
    similarity_p_min=0.01,              # float — rejection threshold (0–1)
    similarity_method='cormap',         # str — test algorithm (see below)
    similarity_reference='first',       # str — 'first' or 'majority'
    similarity_normalize_scale=True,    # bool — normalise amplitude before comparing
)
```

`average_data` does **not** use a JSON config file.  All parameters are
passed directly.  The GUI saves its similarity settings to pyIrena's internal
state file (auto-restored on next launch) but those settings are not read
by the batch function — pipeline scripts should hard-code or compute the
values they want, or read them from a user-defined config dict.

### What it does, step by step

1. **Loads** each file in `data_files` — accepts `.h5`/`.hdf5`/`.hdf`
   (NXcanSAS or generic HDF5) and `.dat`/`.txt` (column-delimited text).
   Files that fail to load are skipped with a warning.
2. **Similarity filter** *(if `similarity_check=True`)* — runs the CorMap
   test (or another registered method) on all loaded datasets and marks
   frames with `p_value < similarity_p_min` as rejected.  Rejected frames
   are logged (when `verbose=True`) and excluded before averaging.
   If fewer than 2 frames remain, the result has `success=False` and says so in `message`.
3. **Averages** — interpolates every dataset onto the first accepted frame's
   Q grid (log-log), then computes:
   ```
   I_avg   = mean(I_i)
   dI_avg  = max( sqrt(sum(dI_i^2)) / N,  std(I_i) )  per Q point
   ```
   Only Q points valid in **all** datasets contribute to the result.
4. **Saves** to a NXcanSAS HDF5 file in `output_folder` (created if absent).
   The file includes an `entry/data_manipulation_results` NXprocess provenance
   group recording the operation, number of datasets, and timestamp.
5. **Returns** a result dict (see below).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_files` | `list[str \| Path]` | required | Ordered list of files to average.  Order matters only when `similarity_reference='first'`. |
| `output_folder` | `str`, `Path`, or `None` | `None` | Output directory.  If `None`, a folder `{first_file_folder}_manip/` is created next to the first input file. |
| `verbose` | `bool` | `True` | Print per-frame similarity results and final summary to stdout. |
| `similarity_check` | `bool` | `False` | Enable similarity filtering.  When `True`, frames with p < `similarity_p_min` are excluded before averaging. |
| `similarity_p_min` | `float` | `0.01` | P-value rejection threshold.  Frames with p below this are discarded.  Typical range: 0.001 (strict) – 0.05 (loose). |
| `similarity_method` | `str` | `'cormap'` | Test algorithm.  Currently only `'cormap'` (Franke et al., 2015) is registered.  Additional methods can be added to `pyirena/core/similarity.py`. |
| `similarity_reference` | `str` | `'first'` | `'first'` — compare each frame vs. frame #1, which is always kept.  Standard bioSAXS approach when the first exposure is known clean.  `'majority'` — compare each frame vs. the **median** of all frames; more robust when the first frame may also be damaged or when damage is not monotonically increasing. |
| `similarity_normalize_scale` | `bool` | `True` | Recommended: `True`.  Before comparing, rescales each frame to match the reference amplitude using the geometric-median intensity ratio.  This removes flux-drift and absorption differences so that CorMap detects *shape* changes only — the relevant signature of radiation damage.  Set `False` only when data are on a perfectly calibrated absolute scale and you want amplitude changes to count as damage. |

### Returns

`dict` on success, `None` on fatal error (no files loaded, fewer than 2
frames survive similarity filtering, save error, etc.).

```python
{
    'success':    bool,              # True when result was saved
    'operation':  'avg',
    'output_file': Path,            # full path to the written NXcanSAS file
    'message':    str,              # human-readable summary line
    'n_datasets': int,              # number of frames that were averaged
    'rejected':   list[tuple],      # [(filename, p_value), ...] — frames
                                    # discarded by similarity filter; [] when
                                    # similarity_check=False
}
```

### Examples

#### Simple average, no filtering

```python
from pathlib import Path
from pyirena.batch import average_data

files = sorted(Path("frames/").glob("sample_*.h5"))
result = average_data(files, output_folder="averaged/")
if result['success']:
    print(f"Averaged {result['n_datasets']} frames → {result['output_file'].name}")
```

#### Automatic radiation-damage rejection

```python
from pathlib import Path
from pyirena.batch import average_data

files = sorted(Path("frames/").glob("sample_*.h5"))

result = average_data(
    files,
    output_folder="averaged/",
    similarity_check=True,
    similarity_p_min=0.01,
    similarity_reference='first',   # first frame known clean
    similarity_normalize_scale=True,
    verbose=True,                   # prints [OK] / [REJECT] per frame
)

if result['success']:
    print(f"Averaged {result['n_datasets']} of {len(files)} frames")
    for fname, p in result['rejected']:
        print(f"  REJECTED  {fname}  (p={p:.4f})")
```

#### Majority-vote reference (robust when first frame may be damaged)

```python
result = average_data(
    files,
    output_folder="averaged/",
    similarity_check=True,
    similarity_p_min=0.01,
    similarity_reference='majority',  # compare each vs. median of all
    similarity_normalize_scale=True,
)
```

#### Pipeline: process many sample folders

```python
from pathlib import Path
from pyirena.batch import average_data

# Each sub-folder contains sequential exposures for one sample
data_root = Path("raw/")
out_root  = Path("averaged/")

# Similarity settings determined empirically on test data
SIM_PARAMS = dict(
    similarity_check=True,
    similarity_p_min=0.01,
    similarity_reference='first',
    similarity_normalize_scale=True,
)

for sample_dir in sorted(data_root.iterdir()):
    if not sample_dir.is_dir():
        continue
    frames = sorted(sample_dir.glob("*.h5"))
    if len(frames) < 2:
        continue

    out_dir = out_root / sample_dir.name
    result = average_data(frames, output_folder=out_dir, **SIM_PARAMS)

    if not result['success']:
        print(f"FAILED  {sample_dir.name}: {result['message']}")
    else:
        n_kept = result['n_datasets']
        n_total = len(frames)
        n_rej = len(result['rejected'])
        print(f"OK  {sample_dir.name}: {n_kept}/{n_total} frames "
              f"({n_rej} rejected)")
```

#### In-memory usage (no file written, just get the averaged arrays)

```python
from pyirena.batch import _load_data
from pyirena.core.data_manipulation import DataManipulation
from pyirena.core.similarity import check_similarity
from pathlib import Path

files = sorted(Path("frames/").glob("*.h5"))

# Load data
datasets, names = [], []
for fp in files:
    d = _load_data(fp)
    if d is None:
        continue
    datasets.append((d['Q'], d['Intensity'], d.get('Error', d['Intensity']*0.05), d.get('dQ')))
    names.append(fp.name)

# Check similarity
results = check_similarity(datasets, filenames=names,
                           reference='first', p_min=0.01)
accepted = [datasets[r.idx] for r in results if r.accepted]

# Average accepted frames
avg = DataManipulation.average(accepted, reference_index=0)
q, I, dI = avg.q, avg.I, avg.dI
```

### Choosing a p-value threshold

The p-value is the probability that two truly identical curves would
produce a run of same-sign residuals at least as long as the observed one
by random chance alone.  Low p → curves differ → likely damaged.

| Threshold | Effect |
|-----------|--------|
| 0.001 | Strict: only reject severe outliers (large, obvious damage) |
| 0.010 | Moderate: good default starting point |
| 0.050 | Loose: rejects borderline frames; cleaner average but fewer frames used |

**Recommended calibration workflow:**

1. Run with `verbose=True` on a clean sample (known undamaged exposures).
   Note the lowest p-value observed.  Set `similarity_p_min` just below that.
2. Run on a sample known to contain damaged frames.  Raise the threshold
   until the damaged frames appear in `result['rejected']`.
3. Fix the threshold in your pipeline configuration.

---

## `igor_to_nexus`  *(formerly `pxp_to_nexus`)*

```python
from pyirena.batch import igor_to_nexus

result = igor_to_nexus(
    igor_file,                   # str or Path — input .pxp OR .h5xp
    output_folder=None,          # str/Path/None — default: <stem>_data
    techniques=None,             # list[str]/None — e.g. ["USAXS", "SAXS"]
    overwrite=False,             # bool — append _2,_3,… if False
    verbose=False,               # bool — print per-file summary
)
```

Import an Igor Pro packed experiment and export each reduced USAXS /
SAXS / WAXS sample as a stand-alone NXcanSAS HDF5 file. Accepts both
`.pxp` (legacy binary) and `.h5xp` (modern HDF5) — the format is
auto-detected from the file extension. This is the headless counterpart
of the GUI's **Import Igor Experiment…** button.

> `pxp_to_nexus(...)` remains as a deprecated alias for back-compat.

### What it does

1. Walks the experiment's folder tree (`root:USAXS:...`, `root:SAXS:...`,
   `root:WAXS:...`).
2. For each sample folder, picks the documented wave triple
   (`DSM_*` for USAXS, `R_*` for SAXS/WAXS).
3. Parses the wave note — including APS USAXS's `NXSampleStart`/`End`
   and `NXInstrumentStart`/`End` sentinel blocks — into NXcanSAS
   sample/instrument metadata.
4. Writes one `.h5` per sample into
   `<output_folder>/<technique>/<sample>.h5`.

### Returns

```python
{
    'success': True,
    'output_folder': str,
    'n_written': int,
    'n_skipped': int,
    'n_errors':  int,
    'n_unparseable_records': int,
    'files': [
        {
            'source':    str,   # Igor folder path, e.g. "root:SAXS:Sample01"
            'output':    str,   # absolute path to the .h5 file (or None)
            'technique': str,   # "USAXS" | "SAXS" | "WAXS"
            'n_points':  int,
            'status':    str,   # "ok" | "skipped" | "error"
            'message':   str,   # explanation for skipped/error rows
        },
        ...
    ],
}
```

If the input `.pxp` cannot be found the result has `success=False` and the reason in `message` ([On failure](#on-failure)).

### Example

```python
from pyirena.batch import igor_to_nexus, fit_pyirena
from pathlib import Path

# 1. Bring legacy Igor data into NeXus.
imported = igor_to_nexus("2020_beamtime.pxp", techniques=["USAXS"])
print(f"Got {imported['n_written']} USAXS files")

# 2. Fit each one with the standard pyirena config.
out_dir = Path(imported['output_folder']) / "USAXS"
for h5 in sorted(out_dir.glob("*.h5")):
    fit_pyirena(str(h5), "pyirena_config.json")
```

See the [Import Igor Experiment guide](igor-pxp-import.md) for the
wave-name and folder-name conventions, and how to extend them for
non-standard reduction pipelines.

---

## `fit_pyirena`

```python
from pyirena.batch import fit_pyirena

results = fit_pyirena(
    data_file,              # str or Path — input SAS data file
    config_file,            # str or Path — pyIrena JSON config file
    save_to_nexus=True,     # bool — passed to each tool's fitting function
    with_uncertainty=False,
    n_mc_runs=10,
    tools=None,             # list[str] or None — limit which tools run (see below)
)
```

### What it does

Reads the config file, discovers which tool sections are present, and dispatches
to the appropriate fitting function for each. A single-tool wrapper without a
named section (an `export_results()` reply, or the `_pyirena_config` attribute
of a results group) runs the tool it names.  Recognised tool sections:

| Config key | Function called |
|------------|----------------|
| `unified_fit` | `fit_unified()` |
| `sizes` | `fit_sizes()` |
| `simple_fits` | `fit_simple_from_config()` |
| `waxs_peakfit` | `fit_waxs()` |
| `modeling` | `fit_modeling()` |
| `saxs_morph` | `fit_saxs_morph()` |

Unknown sections in the config file are silently skipped.  This means a config
file created today will still work correctly when new tools are added to pyIrena,
and vice-versa.

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_file` | `str` or `Path` | required | Input SAS data file |
| `config_file` | `str` or `Path` | required | pyIrena JSON config file |
| `save_to_nexus` | `bool` | `True` | Passed to each tool's fitting function |
| `with_uncertainty` | `bool` | `False` | Run MC uncertainty estimation |
| `n_mc_runs` | `int` | `10` | Number of MC passes (when `with_uncertainty=True`) |
| `tools` | `list[str]` or `None` | `None` | If given, only the listed tool names are run, even if other sections exist in the config. When `None` (default), every recognised section is executed — identical to behaviour before this parameter was added, so existing callers are unaffected. |

**Tip — limiting tools at the scripting level:**

```python
# Run only unified_fit and sizes, skip simple_fits / modeling even if present
results = fit_pyirena("sample.h5", "pyirena_config.json",
                      tools=["unified_fit", "sizes"])
```

**Tip — removing stale sections from the config file:**

If you have accumulated tool sections in `pyirena_config.json` that you no longer
want to run, use the **Manage Config...** button in the Data Selector utility row.
It opens a dialog that lists all tool sections as checkboxes; uncheck a section and
click Save to remove it from the file permanently.

### Returns

`dict`, with `success` True when every tool succeeded and `message` naming the ones that failed. If the config file cannot be loaded, or names no known tool: `success=False` with the reason ([On failure](#on-failure)).

```python
{
    'input_file':  Path,               # data file that was processed
    'config_file': Path,               # config file used
    'tools_run':   ['unified_fit'],    # list of tool names that were executed
    'results': {
        'unified_fit': { ... },        # fit_unified() return dict (success False if it failed)
        # future tools will appear here automatically
    }
}
```

---

## Return structures

### `fit_unified` return dict

```python
{
    # --- Status ---
    'success':     bool,    # True if the optimizer converged
    'tool':        str,     # always 'unified_fit'
    'message':     str,     # human-readable one-liner, e.g.
                            # "Unified Fit: 2 level(s), chi²=1.23, success=True"

    # --- File paths ---
    'input_file':  Path,    # data file that was fitted
    'config_file': Path,    # config file used
    'output_file': Path,    # NXcanSAS output file, or None if save_to_nexus=False
                            # or if the save failed (non-fatal)

    # --- Model object ---
    'model': UnifiedFitModel,   # fully configured & fitted model object;
                                # call model.calculate_intensity(q) for any Q array

    # --- Raw fit result from model.fit() ---
    'fit_result': {
        'success':             bool,
        'message':             str,
        'chi_squared':         float,
        'reduced_chi_squared': float,
        'n_iterations':        int,
        'levels':              list,    # list of UnifiedLevel objects (fitted values)
        'background':          float,
        'fit_intensity':       np.ndarray,
        'residuals':           np.ndarray,
    },

    # --- Structured parameter summary (most useful for downstream code) ---
    'parameters': {
        'num_levels':          int,
        'background':          float,   # fitted background (cm⁻¹)
        'chi_squared':         float,
        'reduced_chi_squared': float,
        'n_iterations':        int,
        'levels': [
            {
                'level':      int,      # 1-based
                'G':          float,    # Guinier prefactor (cm⁻¹)
                'Rg':         float,    # radius of gyration (Å)
                'B':          float,    # Porod prefactor
                'P':          float,    # power-law slope
                'RgCutoff':   float,    # cutoff radius (Å); 0 for level 1
                'ETA':        float,    # correlation distance (Å)
                'PACK':       float,    # packing factor
                'correlated': bool,     # Born-Green correlation active
            },
            # ... one entry per fitted level
        ],
    },

    # --- Data arrays ---
    'data': {
        'Q':               np.ndarray,  # full Q array from file (Å⁻¹)
        'Intensity':       np.ndarray,  # full experimental intensity (cm⁻¹)
        'Error':           np.ndarray | None,  # experimental uncertainty
        'Q_fit':           np.ndarray,  # Q sub-range actually used for fitting
                                        # (after cursor masking; may equal Q)
        'intensity_model': np.ndarray,  # model evaluated on full Q
        'residuals':       np.ndarray,  # (I_data - I_model) / Error (or / I_data)
                                        # evaluated on full Q
    },
}
```

### Accessing results

```python
result = fit_unified("sample.h5", "pyirena_config.json")

# Guard against failure: nothing to read (stage says where), or no convergence
if not result['success']:
    print(f"Failed ({result.get('stage', 'fit')}): {result['message']}")
    if 'parameters' not in result:
        sys.exit(1)

# Scalar parameters
p = result['parameters']
print(p['chi_squared'])
print(p['background'])

# Per-level parameters
for lv in p['levels']:
    print(f"Level {lv['level']}: Rg={lv['Rg']:.1f} Å, G={lv['G']:.3g}")

# Plot with matplotlib
import matplotlib.pyplot as plt
d = result['data']
plt.loglog(d['Q'], d['Intensity'], 'k.', label='data')
plt.loglog(d['Q'], d['intensity_model'], 'r-', label='fit')
plt.legend(); plt.show()

# Further model evaluation at arbitrary Q
import numpy as np
q_dense = np.logspace(-3, 0, 500)
i_dense = result['model'].calculate_intensity(q_dense)
```

---

## Error handling

The batch functions are designed to be safe inside automated pipelines.
No exception will propagate out of `fit_unified` or `fit_pyirena`.

| Situation | Return value | Printed message |
|-----------|-------------|-----------------|
| Config file not found / unreadable | `None` | Yes |
| File is not a pyIrena config | `None` | Yes |
| `unified_fit` section missing from config | `None` | Yes |
| Data file not found | `None` | Yes |
| Data file unreadable | `None` | Yes |
| Model construction error | `None` | Yes (with traceback) |
| Optimizer did not converge | `dict` with `success=False` | Yes |
| NXcanSAS save failed | `dict` with `output_file=None` | Yes (non-fatal) |
| Any other unexpected exception | `None` | Yes (with traceback) |

### Recommended pattern for automated processing

```python
from pathlib import Path
from pyirena.batch import fit_unified

config = "pyirena_config.json"
data_files = sorted(Path("data/").glob("*.h5"))

results = []
failed = []

for f in data_files:
    r = fit_unified(f, config, save_to_nexus=True)
    if r is None:
        failed.append({'file': f.name, 'reason': 'fatal error'})
    elif not r['success']:
        failed.append({'file': f.name, 'reason': r['message']})
    else:
        results.append(r)

print(f"Fitted {len(results)}/{len(data_files)} files successfully.")
if failed:
    print("Failed files:")
    for item in failed:
        print(f"  {item['file']}: {item['reason']}")
```

---

## Batch processing patterns

### Collect results into a table

```python
import pandas as pd
from pyirena.batch import fit_unified

config = "pyirena_config.json"
rows = []

for f in data_files:
    r = fit_unified(f, config)
    if not r or not r['success']:
        continue
    p = r['parameters']
    row = {
        'file':    r['input_file'].name,
        'chi2':    p['chi_squared'],
        'rchi2':   p['reduced_chi_squared'],
        'bg':      p['background'],
    }
    for lv in p['levels']:
        n = lv['level']
        row[f'Rg_{n}']  = lv['Rg']
        row[f'G_{n}']   = lv['G']
        row[f'B_{n}']   = lv['B']
        row[f'P_{n}']   = lv['P']
    rows.append(row)

df = pd.DataFrame(rows)
df.to_csv("fit_results.csv", index=False)
```

### Use without saving to NXcanSAS (library mode)

```python
# Call from another package that manages its own data storage
result = fit_unified(data_file, config_file, save_to_nexus=False)

if result and result['success']:
    model      = result['model']
    parameters = result['parameters']
    q_model    = result['data']['Q']
    i_model    = result['data']['intensity_model']
    # hand off to your own code ...
```

### Parallel batch fitting

```python
from concurrent.futures import ProcessPoolExecutor, as_completed
from pyirena.batch import fit_unified

def _fit_one(args):
    return fit_unified(*args)

jobs = [(f, "pyirena_config.json") for f in data_files]
results = []

with ProcessPoolExecutor() as pool:
    futures = {pool.submit(_fit_one, job): job[0] for job in jobs}
    for future in as_completed(futures):
        r = future.result()
        if r and r['success']:
            results.append(r)
```

---

## Extending with new tools

When a new analysis tool is added to pyIrena, three things happen:

1. A fitting function `fit_<toolname>(data_file, config_file, save_to_nexus)` is
   added, following the same conventions as `fit_unified`.

2. The GUI's **Export Parameters** writes the tool's config into a new top-level
   key in the JSON file (e.g. `"size_distribution": { ... }`).

3. The tool is registered in `fit_pyirena`'s `_TOOL_REGISTRY` dict in
   [pyirena/batch/pipeline.py](https://github.com/jilavsky/pyirena/blob/main/pyirena/batch/pipeline.py):

```python
_TOOL_REGISTRY = {
    'unified_fit':  lambda: fit_unified(data_file, config_file, save_to_nexus, ...),
    'sizes':        lambda: fit_sizes(data_file, config_file, save_to_nexus, ...),
    'simple_fits':  lambda: fit_simple_from_config(data_file, config_file, save_to_nexus, ...),
    'waxs_peakfit': lambda: fit_waxs(data_file, config_file, save_to_nexus, ...),
    'modeling':     lambda: fit_modeling(data_file, config_file, save_to_nexus, ...),
    'saxs_morph':   lambda: fit_saxs_morph(data_file, config_file, save_to_nexus, ...),
    # add new tools here
}
```

That is all.  Existing config files that do not contain the new key are unaffected.
Config files that do contain it will automatically have the new tool run when
`fit_pyirena` is called.
