# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed
- Docs: Anisa added to the family navbar.

## [1.5.0] - 2027-01-01

New: model data for calculating a model on absolute scale without a
measurement (*Create Model Data…*), storing a calculated model without a fit,
and the radiation dose in Scattering Contrast, the API and MCP.

**Read this first: changes that affect your results or scripts.** Files stored
by older versions still load (converted when read). But these change numbers
or behaviour on purpose; details are under *Changed* and *Fixed* below:

- **Reported values:** Rg in Size Distribution and Modeling is now the true
  radius of gyration. Modeling's population scale is the volume fraction Vf.
  Teubner-Strey fits I0, ξ and d. Hybrid Hermans follows the published model.
  Rebin averages each bin. The Fractals Monte Carlo intensity with
  polydispersity changed. Igor `.h5xp` export writes diameters where the wave
  names say diameter.
- **Data without uncertainties** get σ estimated from the data instead of
  5 % of I. This changes fit weights, χ² and Monte-Carlo error bars for
  two-column text files and other inputs without σ.
- **Environment:** Python 3.11 or newer; PySide6 only (no PyQt6 fallback).
- **Scripts:** batch functions return a dict on failure instead of `None`.
- **WAXS Peak Fit** keeps the current setup when you open a file with stored
  peaks, after asking.

### Added

- **Model data (Irena "model input").** **Create Model Data…** in the Data Selector writes NXcanSAS files with a Q grid of your choice (Qmin, Qmax, number of points, log or linear spacing) and intensity = 1 cm⁻¹, with no measurement. Open one in any tool and calculate a model on absolute scale, e.g. to see how 3 vol% of 50 nm Au in water would scatter before an experiment. Files are pinhole, slit smeared (the slit length is written as `dQl`, so every tool slit-smears its model; default 0.03 1/Å, a common APS USAXS value, and **From file…** copies the slit length from a measured file), or one of each. Several files can be made at once, one per system to model, and the new files are selected in the file list. Idev is a fixed 5 % placeholder, marked as such, so pyIrena does not estimate σ from a flat line. Model-data files carry a `pyirena_model_data` root attribute and a *MODEL DATA* title. A measured file is never overwritten; an existing model-data file is replaced only after you confirm. The dialog settings are kept in `data_selector.model_data` of the state file. Scripting: `core/model_data.ModelDataSpec`, `io/model_data.create_model_data_files`; agents: `api.create_model_data` (MCP dispatcher category `data`). Docs: `docs/guides/model-data.md`. Test: `tests/test_model_data.py`.
- **Store a calculated model without fitting (Modeling, Unified Fit).** On a model-data file, **Store in File** now stores the model calculated from the parameters in the panel, with no fit and no question, so the model can be loaded into Matilda's scattering simulator and compared with the instrument background. A fit to the I = 1 placeholder means nothing, but Modeling used to store only after a fit. On measured data with no fit, Modeling now asks whether to store the calculated model, as Unified Fit already did. When the file already holds a stored fit, the question says it will be replaced and defaults to No (`io/result_kind.stored_result_kind`). A calculated model is marked with a new `result_kind = "calculated"` attribute on `entry/modeling_results` / `entry/unified_fit_results`; fits get `"fitted"`, and files without the attribute are read as fits. χ² is stored as NaN for a calculated model. Unified Fit used to write 0, which looks like a perfect fit. Residuals are kept. The writers never store fit-quality metrics, the fit Q range or Monte-Carlo σ with a calculated model, whatever the caller passes. Modeling also stores the pinhole model (`model_I_ideal`) beside the smeared one for slit-smeared templates. The loaders return `result_kind`. Scripting: `io/result_kind.py`, and a `result_kind=` argument to `save_modeling_results` and `save_unified_fit_results`. Agents: `save_fit` (`save_modeling_fit`, `save_unified_fit`) on a model-data file stores the calculated model the same way, with no fit needed, and returns `result_kind`; on measured data it still needs a fit. The calculation is `core/modeling.ModelingEngine.calculate_result`, shared with the panel's *Graph Model*. `result_kind` is shown everywhere a stored result is read: `api.read_modeling` / `api.read_unified_fit`, the results table (`UF_result_kind`, `MOD_result_kind`, appended so the other columns keep their place) and the Markdown report (*Calculated model (not fitted)*, χ² "N/A (not fitted)"). The Unified report with no fit (*Copy results*, `export_fit_report`) gave χ² = 0.0; it now says calculated, with no Monte-Carlo σ. A `result_kind` this version does not know is passed through, never read as a fit (`io/result_kind.is_fitted`). Tests: `tests/test_store_calculated_model.py`, `tests/api/test_api_calculated_model.py`, `tests/test_nxcansas_roundtrips.py` (`TestResultKindRoundTrip`).
- **Model-data files set their own slit geometry in every tool.** A pinhole template (no `dQl`) is now always calculated without smearing, and a slit-smeared one with its own slit length. Before, a slit length typed in earlier was kept for a pinhole template, as for any file without slit information, so its "pinhole" model was slit smeared on the graph and in the stored result. The typed-in slit length is still remembered for the next measured file without slit information. The slit status reads *model data, pinhole* or *model data, slit smeared*. On every file load, the slit-length field is now editable only while the checkbox is ticked, as after clicking it; an edit with the box unticked used to forget the remembered slit length. Test: `tests/test_store_calculated_model.py`.
- **Radiation dose: tables split out for Matilda.** The xraydb part of the dose method (μ_en, Chantler μ, fluorescence emission and escape, the absorbed share) moved from `scattering_contrast.py` into `core/radiation_dose_tables.py`, which needs only numpy and xraydb. It describes a material by its partial densities, parses formulas with xraydb (D and T included; xraydb material names such as `kapton` too), and has one call for a measured transmission, `measured_dose_inputs`. `scattering_contrast.py` now calls it; outputs are unchanged (largest relative difference 6 × 10⁻¹⁶ over 145 checked results). Matilda carries byte-identical copies of `radiation_dose.py` and `radiation_dose_tables.py`; `scripts/sync_dose_modules.py` checks them and, with `--write`, refreshes them. Test: `tests/test_radiation_dose_tables.py`, which also imports the two files on their own, as Matilda will.
- **Scattering Contrast: radiation dose.** A new *Radiation Dose* group (flux on sample, beam W × H or "flux is per mm²", exposure time, dose limit, optional measured transmission) and a *Radiation dose* section in the results table: μ_en per compound, transmission used, attenuated and absorbed fractions, irradiated mass, dose rate, **dose for the exposure**, the Eq. 10 upper bound, energy per volume, time to the dose limit and the entrance-to-mean dose ratio. Assumptions and warnings are in the section header's tooltip and in *Export Results CSV*; the status line shows the dose. Defaults 10¹² ph/s, 1 × 1 mm, 1 s, so the dose reads as "per 10¹² ph/mm²". For a two-phase sample, density and absorption coefficients are weighted by volume fraction, as for the sample transmission (`scattering_contrast.compute_sample_dose`). The settings are kept in the `contrast.dose` block of the state file; older state files get the defaults. Docs: `docs/tools/scattering-contrast.md` → *Radiation dose*. Test: `tests/test_contrast_dose_gui.py`.
- **Radiation dose: fluorescence escaping the sample is subtracted**, on by default ("Subtract escaping fluorescence" in the panel, `fluorescence_escape` in the core and API). Above an absorption edge of a heavy element, part of the absorbed energy leaves as fluorescence. Counting it as absorbed overstated the dose of ZrO₂ at 21 keV 1.8× (1 µm) to 1.14× (1 mm); water, proteins and polymers are not affected (< 10⁻⁵). Emission: photoabsorption shared between K, L, M shells by edge jump ratios, fluorescence yields and lines from `xraydb` (`scattering_contrast.fluorescence_emission`); with every photon escaping this reproduces NIST μ_en/ρ within 1.4 % (Fe, Cu) and 2–4 % (Zr, Pb). Escape: flat slab, normal incidence, either face (`radiation_dose.slab_escape_probability`, numpy only; checked against the semi-infinite escape formula and brute-force integration). New result field and table row `fluorescence_escape_share`. Tests: `tests/test_radiation_dose_fluorescence.py`, `tests/test_radiation_dose.py`.
- **Energy scan: dose vs energy.** The graph window has a fourth plot, the sample's dose per 10¹² ph/mm² and its Eq. 10 upper bound against energy (log Y by default), e.g. to choose an energy that lowers the dose. `compute_anomalous_scan`, *Export Scan CSV*, *Save Scan HDF5* and `api.calc_contrast_energy_scan` add `mu_en_1`, `mu_en_2`, `absorbed_share_sample`, `dose_per_fluence` and `dose_per_fluence_upper` (Gy per ph/mm²). The HDF5 scan file only gains datasets.
- **API / MCP: `calc_radiation_dose`** (dispatcher category `calculators`), so an agent can check the dose of an exposure and advise on radiation damage. Takes energy, flux (required, never defaulted), thickness, the beam size (W × H, area, or flux per mm²), exposure, an optional dose limit, and the sample: formula + density (optionally a second compound with `vol_frac_1` for particles in a solvent), or a measured transmission with whatever is known. Returns the dose result with `reported_as` (`dose`, `upper_bound`, `energy_per_volume`), `transmission_source`, `assumptions`, `warnings` and `units`. The tool description tells the agent that this is a physical dose, gives reference critical doses for proteins, and says to ask for the composition or density rather than assume water. Errors: `DOSE_MISSING_BEAM`, `DOSE_MISSING_THICKNESS`, `DOSE_NO_MASS`, `DOSE_MISSING_VOL_FRAC`, `DOSE_NOT_COMPUTED`. `calc_compound`'s anomalous block adds `mu_en`. Test: `tests/api/test_calc_radiation_dose.py`.
- **Radiation dose engine.** `core/radiation_dose.py`, numpy only so Matilda can vendor it, computes the mean absorbed dose of Möller et al. 2019 (Eq. 10) with (1 − T) corrected by μ_en/μ_tot: elastic and Compton photons leave the sample, so the literal Eq. 10 overstates the dose about 1.6× for water at 21 keV. The literal value is reported beside it as an upper bound, and the energy per irradiated volume (J/cm³, = kGy·ρ) in every case, so no density is ever assumed. `dose_from_measurement` takes a measured transmission and uses whatever is known of the sample (composition → dose; density only → upper bound; nothing → energy per volume). `scattering_contrast.compute_mu_energy_absorption` gives μ_en from Elam photoabsorption plus Elam incoherent × the Klein–Nishina energy-transfer fraction, within 1.3 % of NIST for water from 8 to 80 keV; `AnomalousResult` and `ContrastResult` carry it (`mu_en`, `mu_tot_elam`, `mu_en_1/2/sample`, `mu_tot_elam_sample`). Calculated transmissions are unchanged (Chantler). Design: `planning/radiation-dose/PLAN.md`. Tests: `tests/test_radiation_dose.py`, `tests/test_radiation_dose_mu_en.py`.

### Changed

- **Modeling and SAXS Morph run their background jobs through the shared runner** (`gui/fit_worker.FitJobRunner`), like the other fit tools. Modeling had its own fit and Monte-Carlo threads, with *Cancel Fit* done by patching engine methods at run time; the engine now polls `cancel_cb` itself (`core/modeling.FitCancelled`). SAXS Morph had its own *Calculate 3D* thread. Same buttons, locking and "dropped because new data arrived" handling in every tool. Closing the window while a job runs no longer waits and no longer risks destroying a running thread: the job is cancelled and let go (`FitJobRunner.abandon`). Modeling's panel previously left its threads running unparented at close. A cancelled job is logged as information, not as an error. Test: `tests/test_modeling_jobs.py`.
- **The Unified level formula is written once** (`core/unified.py`: `unified_level_terms`, `unified_level_intensity`, `unified_K`). The fit's forward model, its analytic derivatives, the invariant/Sv calculation and Modeling's Unified-level population had their own copies. Each caller keeps its input handling (linked B and RgCO in Unified, Rg clamp and RgCO ≤ 0 in Modeling). Results are bit-for-bit identical on 360 parameter sets. Simple Fits' Q* takes the same K (see Hybrid Hermans below).
- **Peak shapes are defined once** (`core/peak_shapes.py`: unit-height Gaussian and Lorentzian with their derivatives). WAXS Peak Fit, and through it the Carbon model, and Modeling's diffraction peaks call them with their own widths: WAXS a common FWHM, Modeling σ = HWHM = width, the convention decided to be kept. Results unchanged (WAXS identical; Modeling within 3×10⁻¹³ relative in the far tails). Test: `tests/test_peak_shapes.py`.
- **One log-log interpolation for the data tools** (`core/interpolation.py`), used by Data Manipulation, Data Merge, the CorMap similarity check (Average) and the ASCII export. Coinciding Q gives the measured value; between positive points the value is log-log linear; outside the range, or next to an I ≤ 0 point, there is no value — gaps are never bridged. Data Merge used to remove I ≤ 0 points and interpolate across them; it now skips overlap targets next to a measured I ≤ 0 point, which changes the fitted scale and background only for curves with such points in the overlap. (The optimiser judges this on the measured curve, not on the curve minus the trial background, so it cannot lower χ² by dropping points.) The similarity check gave a near-zero value instead of none next to a negative point. The ASCII export now carries the relative error log-log for dI, as the other tools do. Merge also handles unsorted input correctly. Test: `tests/test_interpolation.py`.
- **Data Selector *Tabulate Results*: each tool defines its own columns**, in `results_table()` beside its loader (`io/nxcansas_<tool>.py`); `io/results_table.py` lists the tools and puts the groups side by side. The ~480 lines of column lists in the Data Selector, whose empty-cell padding was counted by hand, are gone. The table is unchanged (checked cell by cell on stored results of every tool) except for two additions: the Carbon model is now tabulated (`CF_` columns: fit scalars, every parameter with its σ, every derived quantity), and Size Distribution adds `SD_r_rms_volume` after its other columns. Test: `tests/test_results_table.py`.
- **Fit reports are defined once per tool, in its core module.** `result_to_report_dict` in `core/unified.py`, `sizes.py`, `simple_fits.py`, `waxs_peakfit.py`, `carbon_fit.py` and (already) `modeling.py` builds the dict `core.reporting` renders. The panels' *Copy results*, the Data Selector's report and the control API's `export_fit_report(format="markdown")` all go through it, so a change to what a report holds is made in one place. Each panel had its own builder, and the API had a second copy for Unified Fit. That copy put the reduced χ² under the label χ²; fixed. Test: `tests/test_reporting.py`.
- **Batch API: every function returns a dict, never `None`.** A failure that leaves no result (unreadable config or data, an exception) now returns `{'success': False, 'message': ..., 'stage': ..., 'output_file': None}`. `message` says why and `stage` says where (`input`, `config`, `load`, `fit`, `save`, `result`), so a script looping over many files can log the reason and carry on. Before, Unified, Sizes, Modeling, SAXS Morph, Data Manipulation, Merge, the Igor converter and the pipeline returned `None` and the reason was only in the log, while Simple Fits, WAXS and Carbon returned a dict. `fit_pyirena` now has `success` (all tools succeeded) and `message`, and `merge_data` adds `output_file` beside `output_path`. **Scripts that test `if result is None:` no longer see failures; use `if not result['success']:`.** `if result and result['success']:` works as before. Helper: `pyirena.batch._common.batch_failure`. Test: `tests/test_config_one_reader.py`.
- **Python 3.11 or newer is required** (was 3.10), the same floor as Aida, Bernardyn and Anisa. Python 3.10 reached end of life in October 2026, and NumPy ≥ 2.3 and SciPy ≥ 1.16 need 3.11. `requires-python` has no upper bound; `environment.yml` still caps conda environments below 3.14. CI tests 3.11–3.13.
- **PySide6 only: the PyQt6 fallback is removed** from `pyirena/gui/_qt.py`. It was never tested and the house rule is PySide6 only. `pyirena-doctor` no longer lists PyQt6 as a fallback binding but still warns when a PyQt6 is installed next to PySide6, because pyqtgraph would pick it.
- **Control API / MCP: `select_model`, `run_fit`, `save_fit`, `get_fit_image`, `get_chi_squared`, `get_residuals`, `get_fit_quality` and `export_fit_report` work for every model** (new dispatcher category `shared`, `pyirena/api/control/common.py`). They read as shared tools but worked on Unified Fit only, returning `WRONG_MODEL` elsewhere. They now dispatch to the tool's own function (`run_sizes_fit`, `save_modeling_fit`, …; `options` are passed through and checked). χ², residuals and the fit-quality metrics are computed the same way for every model from the arrays the fit ran on. `export_fit_report(format="markdown")` gives the same report as the GUI's *Copy results*, for every tool. Unified Fit's own tools are renamed: `select_unified_model`, `get_unified_parameters`, `set_unified_parameter`, `set_unified_parameter_bounds`, `fix_unified_parameter`, `free_unified_parameter`, `fix_all_unified_except`, `reset_unified_parameters`, `run_unified_fit`, `get_unified_fit_image`, `get_unified_residuals_image`, `save_unified_fit`, `export_unified_fit_report`. The old names (`set_parameter_value`, `fix_all_except`, `get_model_parameters`, …) still work in Python and through the dispatcher, but are no longer listed. Tests: `tests/api/test_api_unified_guard.py`.
- **The test suite moved from `pyirena/tests/` to a top-level `tests/`** (house layout). It was never shipped in the wheel; `pytest` finds it through `testpaths`, and the conda recipe's `source_files` follow.
- **Carbon model: missing contrast libraries now raise `ImportError`** naming the fix (`pip install 'pyirena[contrast]'`, or `contrast_mode='manual'`). The automatic contrasts need `periodictable` and `xraydb`, which are in the `contrast` extra (pulled in by `gui`, `mcp` and `zmq`) but not in a bare `pip install pyirena`. Without them the model quietly used its manual contrasts, 3–20 % off on the default model. Manual contrasts still work without the libraries. Test: `tests/test_carbon_fit.py`.

Scientific conventions settled against Igor Irena (year-end review finding 52, decided 26-12-2026). These change reported numbers on purpose. Tests: `tests/test_review52_conventions.py`.

- **Rg in Size Distribution and Modeling is now the true radius of gyration.** Size Distribution reported the volume-weighted RMS radius √(∫r²P dr / ∫P dr) as "Rg", like Igor Irena (whose `IR2L_CalculateRg` notes it is valid for spheres only, and even then misses the 3/5 factor). Modeling weighted each particle's Rg² by volume. Rg is now the Guinier radius of gyration of the fitted particles for the chosen shape: each size's Rg² weighted by its forward scattering (`form_factors.ensemble_rg`, every shape including core-shell). This is what a Guinier fit to the model curve extended to Q → 0 gives, and it was checked against that slope. For lognormal spheres the new value is √0.6·exp(3σ²) times the old: 0.93 at σ = 0.25, 1.64 at σ = 0.5. It weights the largest particles strongly. The old values are kept as `r_rms_volume` (Size Distribution; also in the Rg tooltip, reports and the Igor export note) and `Rg_volume` (Modeling). Files stored before 1.5.0 are converted when read: the old `rg` moves to `r_rms_volume` (Modeling: `Rg` to `Rg_volume`) and Rg is recomputed from the stored distribution. Their Monte-Carlo `rg_std` belonged to the old quantity and is dropped. New files carry `rg_definition` (Size Distribution) or `derived_definition` (Modeling) attributes. The HDF5 viewer's Collect Values and `api.aggregate` (tabulate) read old files the same way (`nxcansas_sizes.read_sizes_scalar`).
- **Modeling: the population scale is the volume fraction Vf.** The panel labelled it Vf(1−Vf) and showed a Vf solved from that, while the volume and number distributions already integrated to the scale itself, i.e. treated it as Vf. The intensity was and is the dilute-limit φ·Δρ²·V·F², as in Size Distribution and Igor Modeling II ("Fraction"). Now the field is labelled **Volume fraction (Vf)** and the derived volume fraction equals it. A scale of 0.2 used to report Vf = 0.276. Fitted curves and distributions do not change. The key in files and scripts is still `scale`.
- **Rebin (Data Manipulation, batch, API): Log-spaced and Linear grids average the data in each bin** instead of interpolating log-log at the grid points. The new point is at the mean Q of its points, with their mean intensity and σ = √Σσᵢ²/n, as in Igor's `IN2G_RebinLogData`; dQ includes the spread of Q in the bin. Bins without data are left out. On 5000 → 200 points, interpolation lost 14–29 % of the area of peaks 2 % wide and 99–100 % of peaks 0.5 % wide; averaging keeps it within 1 %, and the scatter on smooth data drops from 1.7 % to 0.4 % with σ to match. *From reference file* still interpolates. An unknown mode now raises instead of acting as Linear.
- **Simple Fits *Teubner-Strey* fits I0, CorrLength ξ and RepeatDist d** instead of Prefactor, A, C1 and C2 (Igor's form). Multiplying the four coefficients by one factor leaves I(Q) unchanged, so a fit could stop anywhere along that line and reported small, meaningless uncertainties on A, C1 and C2. ξ and d, the results that matter, were the same everywhere on it. Now the three parameters the data determine are fitted directly, with real uncertainties, and shown in the parameter table instead of only on the status line. Any positive ξ and d give a valid Teubner-Strey structure. The old coefficients could describe none (4·A·C2 ≤ C1²), and the derived ξ was then still reported, from an absolute value. Same curves (to 4×10⁻¹²) and same ξ and d. Derived values: the amphiphilicity factor f_a and C1/A, C2/A (`AmphiphilicityFactor`, `C1_norm`, `C2_norm`). Saved panel state, JSON configs and stored results with the old parameters are converted when read; held-parameter choices for A, C1, C2 are dropped. Scripts that set `A`, `C1` or `C2` by name must use `I0`, `CorrLength`, `RepeatDist`. The Carbon model's Teubner-Strey branch (I₀, C1, C2 with A = 1, no free direction) is unchanged. Docs: the ξ formula given there was wrong; citations added (Teubner & Strey 1987; Schubert et al. 1994). Test: `tests/test_teubner_strey.py`.
- **Simple Fits *Hybrid Hermans* now follows the published model**, eq. (3) of Camara, Rishi, Beaucage & Sukumaran, *Polymer* 237 (2021) 124281 ([doi:10.1016/j.polymer.2021.124281](https://doi.org/10.1016/j.polymer.2021.124281)), which is also what Irena's `IR3S_HybridHermans` computes (with its "Link RgCO" cut-off on). pyIrena evaluated the Hermans term at Q instead of Q2* = Q/erf(1.06·Q·Rg2/√6)³, so its B/Q⁴ factor diverged at low Q instead of ending at the lamellar size Rg2. It also built the level-3 power law on Q* from Rg2 with K = 1, instead of from Rg3 with K = 1.06 (K = 1 for P3 > 3, the Unified rule). At the old defaults it gave 6970 cm⁻¹ at Q = 0.002 Å⁻¹ where the paper's formula gives 1.09. It now matches a line-by-line port of the Igor function to 4×10⁻¹² over 300 random parameter sets. The defaults for G2 and Rg2 are now Irena's (20 and 120 Å, from the paper's Table 2; were 1 and 50 Å, which cut off the long-period peak). **Hybrid Hermans fits made with earlier versions are not comparable; refit.** Hermans and Hybrid Hermans docstrings and the Simple Fits docs cite the paper and Hermans/Hosemann. New validation dataset `simple_hybrid_hermans` (Table 2 lamellar values plus a mass-fractal level 3, from an independent implementation of eq. (1) and (3)); all nine fitted parameters within 2.1 % of the truth. Test: `tests/test_hybrid_hermans.py`.
- **Fractals Monte Carlo intensity with polydispersity: each primary sphere gets points ∝ R³**, so the scattering density is the same in all spheres. Every sphere had the same number of points, so a small sphere scattered as much as a large one. The mean number per sphere is unchanged; monodisperse aggregates are unchanged.

- **Data without uncertainties get σ estimated from the data, instead of 5 % of I.** This affects two-column text files, Igor waves without an error wave, NXcanSAS files without `Idev`, and arrays passed to scripts or the API without an error. Each point is compared with the line through its neighbours (pseudo-residuals, Gasser et al. 1986, in asinh(I) against ln Q), and the scatter is fitted with σ² = c0 + c1·I + c2·I². Where that model does not fit (noise steps at gain changes), a 21-point local estimate is used. On synthetic data with known noise the estimate is within a few per cent. Size Distribution recovers a volume fraction of 0.0199 where 5 % gave 0.0074–0.0155 (true 0.02). Data *with* uncertainties are unchanged.
  - **Recorded where you would look for it.** Attributes on the `Idev` dataset of the converted file (`uncertainty_source`, `uncertainty_note`, `uncertainty_method`, `noise_model_coefficients`, `noise_lag1_correlation`, `noise_correlated`, `uncertainty_warnings`, `uncertainty_estimator_version`). Also the file-root `pyirena_uncertainty_source`, the conversion notes, and `readGenericNXcanSAS(...)["uncertainty"]`. Size Distribution results add `uncertainty_mode`, `uncertainty_source` and `uncertainty_note` (also on `intensity_error`) and the report shows them. The notes of script and API fits say so. Data Manipulation and Merge outputs record `uncertainty_note`. Text files with an uncertainty column get `uncertainty_source = "file"`.
  - **Correlated noise** (rebinned by interpolation, desmeared, smoothed, fly-scanned) makes the estimate too small, typically 2–3×. It is detected from the neighbour correlation of the pseudo-residuals. The GUI asks: **Use estimate** or **Use 0.05 x I**, with *Remember my choice*. Batch, scripts, the API, ZMQ and plotting follow the stored setting and never stop. *Ask* means *estimate* there, with the flag and a warning written to the file and the log. New setting: *Data Selector → Configure → Text File Options → If estimated noise is correlated* (`data_selector.correlated_noise`).
  - **Fallbacks:** fewer than 20 points, or no measurable random noise (calculated model curves), give σ = I × the *Fallback uncertainty fraction*, formerly *Generated uncertainty fraction*. It is recorded as `uncertainty_source = "fraction"`. The fraction is still used for single points with σ ≤ 0.
  - **Earlier conversions:** a text file converted before 1.5.0 whose whole σ column was generated is converted again when it is next opened. This uses the same rules as a changed Q unit: silently without stored results, otherwise **Recreate / Keep existing** (batch: backup + recreate).
  - **Same σ everywhere.** `core.fit_data.prepare_fit_arrays` estimates σ when given none. Unified Fit, WAXS and the Carbon model no longer fit such data unweighted or relative-weighted, and Monte-Carlo perturbs with the estimate instead of refusing (`sigma_source = "estimated"`). That includes API/ZMQ sessions. Sizes MC refits reuse the main fit's estimate rather than re-estimating from perturbed data.
  - Guide: `docs/guides/uncertainty-estimate.md`. Design and test numbers: `planning/sigma-estimate/README.md`. Tests: `tests/test_uncertainty_estimate.py`. Decision: was the second question in `planning/TODO.md`.
- **Size Distribution: the *Fractional error* checkbox is now an *Uncertainty* selector.** The choices are **Data σ** (the data's own, estimated when missing, × Error scale), **Estimated from data** (ignore the data's σ and estimate it from the fitted points, × Error scale) and **Fraction of I**. The selector is one key, `uncertainty_mode` (`"data"` / `"estimate"` / `"fraction"`), in configs, state (Sizes schema 6) and `set_error_handling(uncertainty_mode=…)` in the API. Configs and files with `fractional_error: true` load as *Fraction of I*. `fractional_error` is still written, derived from the mode, for older readers.

- **WAXS Peak Fit: the current setup wins over peaks stored in a file.** Until now, opening a file that already held `entry/waxs_peakfit_results` replaced the peaks and Q range in the tool with the stored ones, so re-analysing a set of files with a different peak set or Q range meant re-entering the setup after every file. Scripts (`fit_waxs_peaks`, `fit_waxs_peaks_from_config`), the control API and Series runs already always fitted with the current setup, and still do. An interactive load (Open…, drag-and-drop, Data Selector) of a file with stored peaks now asks **Use stored peaks / Keep current setup** when the tool already has peaks. The default and Esc are Keep. With no peaks set up, the stored ones are loaded without a question. The Q range follows the same choice. It is also now kept across files (clamped to the new data), as in the other tools, instead of jumping to the full data range on every load, and the Q range from the saved settings is used for the first file. Decision: was the first question in `planning/TODO.md`. Tests: `tests/test_waxs_stored_peaks_on_load.py`.
- **WAXS Peak Fit: the Fit button is easier to find and harder to miss.** It was the smallest button in the row and sat right next to *Fix Limits*. It is now large, like Fit in Unified Fit, Size Distribution and Simple Fits, at least as big as *Graph Model*, and sits next to *Graph Model*, with the free space between it and *Fix Limits*.
- **New validation dataset `unified_slitsmeared_lowq` for the low-Q slit-smearing fix** (review #14, fixed in 1.4.0). The one slit-smeared dataset started at Q = 5e-4 Å⁻¹ on a flat Guinier plateau, where the old smearing grid was already right, so nothing in the validation table would catch that bug coming back. The new curve is a two-level Unified model whose level 2 is a Q⁻⁴ power law still steep at Qmin = 1e-4 Å⁻¹ (SL/300), smeared with SL = 0.03 Å⁻¹. pyIrena recovers every fitted parameter, with B₂ within 0.8 % (tolerance 5 %; it scatters under 2 % across noise draws). With the pre-1.4.0 evenly spaced slit grid the same fit gives B₂ +26 % and reduced χ² 3.0, so the row fails. Irena (Unified, slit-smeared, SL = 0.03) agrees with pyIrena within 0.7 % on B₂ and 1.1 % or better on every parameter.
- **Modeling: *Neglect tails* setting per size-distribution population** (`SizeDistPopulation.tail_precision`, Igor Modeling II's "R dist neglect tails"), next to *# Bins*. It is the fraction of the distribution left out at each end of the radius grid; it was fixed at 0.01. The default is unchanged, so are all results. It is in the GUI, the control API (`set_population_option(..., "tail_precision", ...)`), saved state, configs and result files (older files read as 0.01). Why it matters: the grid is spaced in equal steps of the distribution's probability, but the intensity weights large particles by ~R³ (volume distribution) or ~R⁶ (number distribution), so the cut upper tail carries part of the scattering. With the defaults a log-normal of width 0.25 is ~3 % low at low Q as a volume distribution and ~14 % as a number distribution (width 0.4: ~10 % and ~40 %); a fit compensates by shifting the distribution. 1e-4 with 1000 bins brings it within ~1 % (2–4 % for number distributions of width 0.4). Igor has the same grid and default. Whether to change the default is open (`planning/TODO.md`, "Modeling radius grid"). Docs: Modeling, AI tools reference. Test: `tests/test_modeling_tail_precision.py`.
- **New validation dataset `modeling_coreshellshell_number` for the core-shell-shell fix** (review #18, fixed in 1.4.0): core-shell-shell spheres with a log-normal number distribution of core radius, from an independent implementation of the concentric-shell amplitude. pyIrena recovers the distribution, volume fraction, number density, number-mean radius and Guinier Rg within 0.5 % (fitted with 1000 bins and neglect tails 1e-4). With the pre-1.4.0 particle volume the number density comes out +196 % and the median −5.4 %, so the row fails. Irena (Modeling II, 1000 points, neglect tails 1e-4) agrees: median 60.10 against pyIrena's 60.09, volume fraction within 0.07 %. Irena's log-normal *Min size* cannot go below ~2 Å, so its *Mean* is the median of r − min size; that row carries Mean + Min size, and `validationData/irena_notes.md` and the README now explain this (the README said Irena was run with min size 0).

### Fixed

- **Model data: the I(Q) axes follow the model.** The Y range and zoom limits were computed from the data alone (view from the data percentiles, hard limits 3 decades beyond), so on a model-data file (I = 1 everywhere) they were stuck at about 3×10⁻⁴ … 1.6×10³ and a model outside that could not be reached even by zooming out. Now, when the data intensity is flat, the model decides: Modeling and Unified Fit range the plot on the model curve each time it is graphed (limits 3 decades beyond model and placeholder together), and before any model is drawn the view is 10⁻³ … 10³ with limits 10⁻¹⁰ … 10¹⁰. Measured data keep the old rule exactly, including the clipping of a model far off the data. A zoom you made is still kept on redraw. Unified Fit now uses the shared rule (`gui/sas_plot.robust_y_bounds`, `is_flat_intensity`) instead of its own copy. The zoom limits are now set before the view, so limits left from earlier data cannot clamp a new view. Sizes, the Unified Porod tab, Fractals and SAXS Morph still range from the data when a model is drawn. Test: `tests/test_model_data_y_range.py`.
- **The API's image functions no longer switch the matplotlib backend of your Python session.** `pyirena.api.plot_iq`, `plot_parameter_trend` and the control API's image functions (`get_unified_fit_image`, `get_sizes_fit_image`, `get_simple_fit_image`, `get_modeling_fit_image`, `get_waxs_fit_image`, `get_carbon_fit_image`, …) called `matplotlib.use("Agg", force=True)`, which changes the backend for the whole process: in a Jupyter notebook, Spyder or a script, your own plots stopped showing after one pyIrena image call (`plt.show()` only warned "FigureCanvasAgg is non-interactive"). They now draw on plain `matplotlib.figure.Figure` objects (`api.control._images.new_figure`), as `plot_saxs` already did, so the session's backend and open figures are left alone; this is also safe in the worker threads of the MCP and ZMQ servers, which pyplot is not. The PNGs are byte-identical to before (checked on all twelve image types). Tests: `tests/api/test_plotting_keeps_backend.py`.
- **Data Explorer's *Open as matplotlib figure…* opens a normal pyIrena window.** It called `matplotlib.use("TkAgg")` and `plt.show()` from inside the Qt application. That switched the matplotlib backend for the whole process and mixed a Tk event loop into the PySide6 app. On a running Qt app matplotlib refuses the switch ("Cannot load backend 'TkAgg' … as 'qt' is currently running"), and where Tk did start, the graph window froze until the figure was closed. The figure is now a matplotlib `Figure` in a `FigureCanvasQTAgg` with the usual navigation toolbar (zoom, pan, save), in a non-modal window owned by the graph window (`gui/hdf5viewer/export.open_matplotlib`). It does not block, uses no pyplot and does not change the backend. The figure contents are unchanged: curves, log axes, labels, title, legend and grid. Test: `tests/test_data_explorer_matplotlib_window.py`, which also checks that nothing in `pyirena.gui` calls `matplotlib.use` or imports pyplot.
- **Series runs no longer stop on a message box when storing or loading.** Finding 37 moved the boxes of Simple Fits, Carbon and Modeling to the status line during a run (`SeriesHostMixin._tell_user`); four remained modal. The shared store check "Settings changed since the fit" (`gui/fit_stamp.py`, used by all six fit panels), Unified Fit's "No fit results — calculate the model first?" question, WAXS's "No data file is open", and the data loader's "Load Error" boxes now go to the panel's status line and the log during a run, where the walker reads the reason a file failed, and the run moves on. A text file loaded by a run is converted without the two questions, with the answers batch and the API already use: an out-of-date conversion that holds results is recreated (the old file kept as a backup), and correlated-looking uncertainty estimates follow the Data Selector setting ("ask" counts as "estimate"). Interactive use is unchanged. WAXS's status line also receives these messages now (it had no `_series_set_status`, so they were lost). Test: `tests/test_series_no_modal_store.py`.
- **Data Merge: a setup saved from the GUI replays exactly in batch.** *Save JSON Config…* left out the fixed scale, Q shift and background and the method, so batch used 1.0 / 0 / 0 whenever a value was fixed at something else. The config is now written and read by one pair, `MergeConfig.to_dict()` / `from_dict()` in `core/data_merge.py` (file version 1.1; older files load with defaults, and *Load JSON Config…* restores the new values). Preview, Optimize, the GUI's batch run, Python batch and the API build their settings the same way. The automatic overlap range (10–90 % of the Q intersection) is one function (`auto_overlap_range`); batch now fills a single missing bound instead of failing. Each file's slit length stays out of the config: it is that file's own provenance. Test: `tests/test_interpolation.py`.

- **Simple Fits and the Carbon model clamp the Q range to a new file's data**, by the shared rule the other tools use (`gui/q_range_ui.clamp_q_range`). Their cursors stayed where they were, so with a narrower new file the cursors, the fields and the stored `q_min`/`q_max` lay outside the data, and with no overlap the fit failed. Fitted values are unchanged when the ranges overlap. `clamp_q_range` itself now returns the tool's default when the ranges do not overlap, as documented, instead of the whole data range. Test: `tests/test_gui_q_range_rule.py`.

- **Modeling (GUI) and SAXS Morph use the shared σ rule** (`fit_data.prepare_fit_arrays` / `residual_sigma`), as batch, the API and the other tools do. Their own rules gave a point with I = 0 and an invalid σ a σ of 1e-30, i.e. a weight of ~1e60 in the fit (the issue #38 bug class); such points are now left out. The Modeling panel also estimates σ for data without uncertainties, as batch does, instead of using the generated fraction, and fits sorted, duplicate-merged arrays. Results change only for data with such points. Test: `tests/test_fit_runner.py`.
- **Simple Fits, WAXS Peak Fit and the Carbon model apply the shared σ rule inside their core `fit()`**, so a script calling `SimpleFitModel.fit`, `WAXSPeakFitModel.fit` or `CarbonFitModel.fit` directly gets what the GUI, batch and API give: σ ≤ 0 repaired to |I| × 0.05, missing σ estimated from the data, I ≤ 0 kept, unsorted or duplicated Q sorted and merged. Each tool had its own fallback that only such direct calls reached. For data without σ, Simple Fits used |I| × 5 % as relative weights, WAXS fitted unweighted, and Carbon used relative weighting and refused Monte-Carlo. For σ ≤ 0 points, WAXS dropped them, and Carbon either set σ = |I| (*sigma*) or switched the whole curve to relative weighting (*auto*). GUI, batch and API results are unchanged, bit for bit on 26 runner-path cases, because the rule changes nothing on arrays it already prepared. The WAXS `chi2_weighting` text for *standard* now says the uncertainty may be estimated. Tests: `tests/test_fit_runner.py`, `tests/test_waxs_lognormal_and_weighting.py`, `tests/test_carbon_mc_noise.py`.

- **Data Explorer lists folders in the background.** Opening a folder used to check every subfolder for HDF5 files, recursively, on the GUI thread; on an SSHFS drive at the beamline that froze the window for seconds or minutes. The listing now runs on a worker thread (`gui/hdf5viewer/folder_scan.py`): the folder's own files appear as soon as its listing is back, subfolders appear as their check finishes, and expanding a subfolder shows "Loading…" meanwhile. Changing the sort order re-orders the listed rows instead of scanning the whole tree again. A new folder or refresh drops the results of the scan it replaces; closing the window mid-scan stops the scan without waiting for it. Test: `tests/test_data_explorer_background_scan.py`.

- **Igor export (.h5xp): size distributions are written per diameter, as Igor's wave names say.** `SizesDistDiameter`, `CumulativeDistDiameters` and `ModelingDia_Pop{n}` received the radius, so in Igor the sizes were half the true diameter and the distributions twice too large per Å of diameter. The export now writes D = 2r with the volume and number distributions halved, so their area (the volume fraction) is unchanged; cumulative values are unchanged. pyIrena's own HDF5 files still store radius. Year-end review 52. Test: `tests/test_h5xp_export_alignment.py`.

Smaller GUI items from the 2026 year-end review (finding 37). Tests: `tests/test_gui_review37.py`.

- **SAXS Morph no longer crashes Python when closed during *Calculate 3D*.** The window waited 2 s and was then deleted with the calculation still running, which aborts the process. The calculation cannot be interrupted, so the window now closes at once and the calculation finishes in the background and is discarded (`gui.fit_worker.detach_thread`).
- **Size Distribution *Fit Cmplx. Bckg. & Sizes* stops when a background pre-fit fails.** It judged the power-law and flat-background steps by looking for "Error" or "failed" in the status line, which a failed step did not always write. The size fit then ran on the old background values. Each step now returns whether it succeeded. Series runs this button for Size Distribution.
- **Reports keep their data summary (Modeling) and fit-quality metrics (Simple Fits).** Modeling read its data from attributes that exist only on its worker threads. Simple Fits computed the metrics and threw them away. Store in File now writes the same metrics the panel shows.
- **A Q cursor placed on a data point keeps that point in the fit range.** Cursors live at log10(Q). Reading them back as 10^x need not return the same Q to the last bit (it does with macOS's maths library, not necessarily on Windows or Linux), which could drop the first or last point. This affects the default full range and a saved range clamped to the data. A cursor now remembers the exact Q it was placed at until it is dragged. Size Distribution, Modeling, SAXS Morph, Simple Fits and the Carbon model.
- **Data Manipulation reads a file again when it changed.** Its cache was keyed on the path alone, so a file was never re-read after Refresh, a change of file type, a rewrite on disk or a change of text-import options.
- **AI advisor (Unified Fit).** Closing the answer window during a request no longer freezes the GUI for up to 3 s. The prompt reports the *Fit Bckg?* box instead of always "Fixed: No". A χ² from a fit whose parameters were edited since is labelled as such. Clearing the key field and pressing OK now removes the stored key, and the field shows only the stored key: the environment's key used to be shown there and copied into the keyring on OK.
- **`plot_saxs` no longer switches matplotlib to the Agg backend for the whole process**, which stopped later figures from showing in Jupyter. Figures written to files use the object API, which needs no backend. `show=True` uses the session's backend (with Agg forced it showed nothing).
- **Window geometry.** An infinite coordinate in the saved file no longer raises. A saved window larger than the whole desktop is shrunk to fit instead of being restored with its edges off-screen. Windows spanning two screens are still left alone.
- **Contrast calculator keeps gas densities.** The density field had 4 decimals, so helium (0.000166 g/cm³) became 0.0002 and densities below 0.00005 became zero, which the panel treats as vacuum. It now keeps 10 decimals and shows the shortest exact value.
- **Series runs are no longer stopped by message boxes.** Simple Fits, the Carbon model and Modeling showed modal boxes in their fit and store paths, such as "Load data first", "Fit failed" or "Could not save", which halted an unattended run until clicked. During a run the message goes to the status line and the Series list. A failed Modeling fit in a Series run raised AttributeError instead of reporting why; fixed.
- **Series marks fits that did not converge.** A fit that was accepted (`success`) but where the optimiser did not report convergence (`converged` False, usually its evaluation budget) is still kept and stored, as the Fit button would. The Series list now shows "— not converged" after its χ², and the run summary counts these fits.

## [1.4.0] - 2026-12-25

### Added

- **Series drawer: step a fitting tool through a folder of files while you watch every fit.** pyIrena's version of Irena's Scripting Tool, in Unified Fit, Size Distribution, Modeling, Simple Fits, WAXS Peak Fit and the Carbon model. Press **« Series** on the tool's *Data file* row and a drawer opens at the left of the window. It lists a folder with the Data Selector's filter and sort rules. Clicking a file loads it, and optionally fits it and stores the result (**Load / Load + Fit / Load + Fit + Store**). **Prev / Next** step through the list. **Run selected** works through a selection with an adjustable delay and pauses at the first failure unless told to continue. Each fit starts from the previous result or from a remembered starting setup. A Series run calls the tool's own Fit and Store in File, so it stores exactly what doing it by hand stores. Opening a tool from the Data Selector with several files selected opens the drawer with that selection listed. WAXS Peak Fit refits every file with the current peaks and Q range, ignoring peaks stored in the files. Guide: `docs/guides/series.md`. Design: `planning/series-walker/README.md`.

- **pyIrena has its own icon in the Dock, taskbar and window title bars.** Until now every pyIrena tool showed the generic Python icon. The icon (a scattering curve with a Guinier knee) is part of one family with pyIrena, Matilda, Anisa, Bernardyn and AIDA: the same tile shape and line weight, a colour per tool. It is set in `theme.apply_theme`, which every GUI entry point already calls, so all tools get it, including with `PYIRENA_NATIVE_THEME=1`. Files: `pyirena/gui/icon.py`, `pyirena/gui/assets/app_icon.png`; the source SVG, `.icns`, `.ico` and the generator for all five icons (`icons/build_icons.py`) are in `icons/`. `pyIrena.icns` at the repo root is replaced with the new design.

### Changed

Code-structure clean-up from section F of the 2026 year-end code review. No numerical result changes; the moved Fractals functions were compared with the old panel code on 300 random cases and agree exactly.

- **Removed unused code.** From `pyirena.io.hdf5`: Matilda's `saveNXcanSAS`, `readMyNXcanSAS`, `save_dict_to_hdf5`, `load_dict_from_hdf5`, `filter_nested_dict` (pyIrena never called them; Matilda keeps its own copy). `UnifiedFitModel.apply_slit_smearing` (use `calculate_intensity_smeared`). An unreachable branch in `DataMerge.optimize`.
- **Moved, with the old import paths still working.** `estimate_initial_parameters`, `apply_parameters_from_dict` and `calculate_size_distribution_moments` to `pyirena.core.unified_utils`; `export_fit_results` to `pyirena.io.unified_text_export` (both were in `plotting/unified_plots.py`). The Unified scripting guide now imports from the package instead of the long-gone `unified` / `unified_utils` modules.
- **Maths out of the panels.** Fractals target parameters and the fractal-regime invariant scaling are `core.fractals.derive_fractal_targets` and `invariant_rescale`; the WAXS drawn model is `core.waxs_peakfit.eval_model_components`.
- **Core modules no longer import another tool's private names.** New `core.serialisable.SerialisableDataclass` (shared by Modeling, Carbon and Fractals) and `core.backgrounds` (background fitters used by SAXS Morph and Simple Fits); `simple_fits.teubner_strey` and `modeling.unified_level_intensity` are public. The old names remain as aliases.
- **GUI.** Status messages during a Data Merge optimisation or batch, a contrast energy scan and an Igor import are painted directly instead of through `processEvents()`, so a click can no longer start a second operation in the middle of the first. Error tracebacks go to the log file instead of the console.
- **Folder listings** test the extension before touching the file system, so folders full of other files cost no stat calls (slow on SSHFS drives).
- **`.csv` text files** are recognised by the API data operations, the merge pairing listing and `plot_saxs`, through the shared `core.file_types` list.
- **Packaging.** `setup.py` and `requirements.txt` are removed; `pyproject.toml` is the only package definition. `environment.yml` asks for matplotlib ≥ 3.5, as `pyproject.toml` does.

### Fixed

Findings 1–14, 17–51 of the 2026 year-end code review (`planning/2026-year-end-code-review.md`):

- **Text conversion could reuse another measurement's file, or wipe an unrelated HDF5 file** (review #1). `x.txt` and `x.dat` both converted to `x.h5`, so the second one silently got the first one's data. The cache check looked for pyIrena's marker but never read which text file the marker named. Separately, when `x.h5` was someone else's file, the fallback `x_NX.h5` was used without any ownership check and opened in truncating mode. An unrelated file at that name was emptied, for example during an implicit import from the Data Selector. A converted file is now reused or rebuilt only by a conversion of the text file it names. Any other file takes the next free name (`x.h5`, `x_NX.h5`, `x_dat_NX.h5`, `x_dat_NX_2.h5`, …), and a conversion already sitting at one of these names is found first, so stored results are kept. A rebuild is written to a temporary file and replaces the old conversion only when it is complete. A failed conversion leaves the previous file as it was. Tests: `TestSourceIdentity` in `pyirena/tests/test_text_import.py`.
- **Data Manipulation and Data Merge could change the wrong curve in a multi-curve file** (review #2). The reader follows the NXcanSAS `@default` chain and the `@signal`/`@I_axes` pointers. The writer that puts the new arrays into the copied file took the *first* SASdata group and wrote literal `Q`/`I`/`Idev` names. Scaling a file whose default sample was not first changed the other sample. A file whose intensity dataset was called `intensity` got a new `I` beside it, and the curve that was read back still held the unscaled values. Both reported success. The writer now selects the curve with the reader's own rule and writes under the names that group declares. `dQl` and `Qdev` go to the same group, and other curves in the file are left untouched. The intensity keeps the units it had in the source instead of being relabelled absolute `1/cm`. Original input files were never affected, only the derived `_scaled`/`_merged`/… files. Tests: `pyirena/tests/test_curve_selection_and_units.py`.
- **Q stored in 1/nm (or any unit other than 1/Å) in an HDF5 file was analysed as if it were 1/Å** (review #3). This affected every tool, GUI and batch alike, because the shared reader ignored the `units` attribute. A fitted length came out ten times off for 1/nm data. A Data Manipulation save then relabelled the unconverted numbers `1/angstrom`. The reader now converts Q, the Q resolution and the slit length from their own `units` attributes to 1/Å. A resolution or slit length without its own units takes Q's. `1/nm`, `nm^-1`, `1/m`, `1/um`, `1/mm` and `1/pm` are recognised, along with spellings of 1/Å. A Q unit that is not an inverse length is refused with a message naming it. **Data without any units attribute are read as 1/Å, as before.** Results change only for files that label Q in another unit, and those were wrong. Text files are unaffected and still use the *Q unit in text files* setting. Tests: `TestQUnits` in `pyirena/tests/test_curve_selection_and_units.py`.
- **Control API / MCP / ZMQ: `save_*` with an `output_path` naming another existing file attached the fit to that file's data** (review #4). This affected all six tools. A fit of sample A saved into existing file B was written beside B's reduced curve and reported success. Saving to a different existing file is now accepted only when that file holds the same curve (Q, I, uncertainties, slit length, and dQ for array sessions), read the way the session's data were read. That keeps accumulating several analyses of one curve in one file possible. Otherwise the save returns `TARGET_DATA_MISMATCH` and the file is not touched. In-place saves and saves to a new file are unchanged. Tests: `pyirena/tests/api/test_control_save.py`.
- **Control API / MCP / ZMQ: editing a session after a fit could save or export a result that was never fitted** (review #5). For example: fit, set the Unified background to 123, save. The file paired the new background and recomputed curve with the old χ², and the first normalised residual alone exceeded that χ². Or: fit the first 50 points, move the Q range to the last 50, export arrays. The exported data rows came from the new window and the model from the old one. A stored fit is now stamped with a fingerprint of the settings it was computed with: the model's `to_dict()`, the points inside the fit range, the error fraction and the Simple Fits held parameters. After any change it reads as absent, for all six tools. Results, quality, uncertainties, `save_*` and `export_results` then return the new error code `FIT_STALE` until the fit is run again. A failed refit that changed the parameters also leaves no stale result to save. Tests: `pyirena/tests/api/test_fit_staleness.py`.

- **A slit-smeared curve saved from arrays reopened as pinhole, and averaging inherited the first file's slit geometry** (review #6). A control-API session opened from arrays with `is_slit_smeared=True` and saved to a new file recorded the slit length only in the results group. The reduced data had no scalar `dQl`, so reopening the file, or building a new model from it, gave a pinhole curve. The new file now carries `dQl`. Averaging a pinhole file with a smeared one succeeded in both orders, and the output's slit length depended only on which file came first. The core `average()` now checks every input against the reference with the rule subtraction and division already use, and records the common slit length. GUI, batch and API all refuse mixed geometry or differing slit lengths. Tests: `pyirena/tests/test_average_slit_geometry.py`, `test_control_save.py`.
- **A saved Unified fit reported different fit statistics from the live fit** (review #7). The writer recomputed `fit_quality` from every stored point and counted every numeric level entry as a free parameter, fixed ones and derived invariants included. A 4-parameter fit over 100 points was saved with 8 parameters, 92 degrees of freedom and reduced χ² 12.89 instead of 12.35. Batch and GUI also stored residuals divided by I for data without uncertainties, although the fit used unit weights. They also used the original σ where the fit had repaired a σ ≤ 0. The statistics are now computed once, from the points the fit used, with the optimiser's parameter count (`UnifiedFitModel.fit_quality()`), and GUI, batch and API pass them to the writer. Residuals use the fit's weighting. The fit range is stored as `fit_q_min` / `fit_q_max`, and the residuals' `long_name` states their convention. Tests: `pyirena/tests/test_unified_saved_fit_quality.py`.
- **A failed fit or a failed save could cost the file its last accepted result** (review #8). Every result writer deleted the old group before writing the new one. An error partway through, such as an invalid value or a full disk, left an empty group. Writers now build the new group under a temporary name and swap it in only when it is complete (`pyirena/io/_group_swap.py`). An interrupted swap is completed or rolled back on the next write. Batch Carbon, WAXS and Unified wrote results that did not converge; they now write only fits that succeeded and still return the failed attempt for inspection. The Series walker treats a result whose own `success` flag is false as a failed file and never stores it. Carbon *Store in File* asks before storing a fit that did not converge. Tests: `pyirena/tests/test_result_group_replacement.py`.
- **Batch and API data tools failed on text input and on HDF5 files without uncertainties** (review #9). Scaling `sample.dat` created its HDF5 sibling and then tried to copy the *text* file as HDF5. It returned None and left `sample_scaled.dat` in the output folder. Average and Merge, and the API's data tools, had the same mix-up. A valid HDF5 file without `Idev` crashed scaling and averaging, because `Error` was present but None. The tools now copy the HDF5 file actually read and name the output after the file you gave. Data without uncertainties get your *Generated uncertainty fraction*, recorded in the output as `generated_uncertainty_fraction`; the API used a fixed 5 % before. A save that fails partway deletes its partial output. Tests: `pyirena/tests/test_batch_manipulation_inputs.py`.
- **Division reported zero uncertainty where the numerator is zero, and averaging could change identical inputs** (review #10). σ(A/B) is now `hypot(σA/B, A·σB/B²)`, which equals the old relative formula wherever A ≠ 0. Averaging two identical curves with I = [1, −1, 1] returned [1, 0, 1], because interpolating the second copy skipped the negative point. Every data tool now follows one rule. A target Q equal to a measured Q keeps the measured value, including a negative one, so identical curves average to themselves and negative buffer points are subtracted. Between measured points, values are interpolated log-log only when both neighbours are positive. Otherwise the point is NaN instead of being bridged. Positive data interpolate exactly as before. Tests: `pyirena/tests/test_manipulation_uncertainty_and_grids.py`.
- **A saved setup or result could miss what a replay needs** (review #11). Unified results saved through the control API had no `correlated` flag, and its setup always recorded `no_limits = false`. The writer silently dropped boolean level fields for every interface. Batch Unified patched fitted values into the incoming config in that config's dialect. Batch Modeling embedded the *input* section; the control API embedded nothing. One builder (`core.unified.unified_setup_state`) and one level-field mapping (`io.nxcansas_unified.unified_level_result_fields`) now serve the control API and batch. Boolean level fields are stored as attributes. Batch and API Modeling embed the fitted config, and the Modeling panel reads that dialect. Tests: `pyirena/tests/test_saved_setup_replay.py`.
- **"Success" and "converged" are now reported separately in every tool** (review #12, and Sizes in #25). Unified results and the API reply carry `converged`, the optimiser's own verdict, beside `success`, an accepted finite result, together with the termination message. `ModelingResult` gains `success`, `converged` and `message`; batch and the API had returned a constant `True`. Modeling Monte Carlo reports attempted and accepted refits (`n_done`, `n_ok`) instead of an unknown count. Size Distribution said "Fit converged" for every fit, including a MaxEnt run stopped after 5 iterations at χ²/M ≈ 2000. Each method now reports whether it reached its χ² target. Tests: `pyirena/tests/test_fit_runner.py`.
- **Size Distribution: a filled edge bin reported half its volume and no surface** (review #13). The total volume used the trapezoid rule, which gives edge bins half weight. The cumulative number and surface curves used backward steps, which give the first bin no weight, so the last cumulative value differed from the reported volume fraction. All totals, Rg and the cumulative curves now sum the solver's own per-bin amounts (density × Igor bin width, `core.sizes.bin_integrals`): an empty bin adds nothing and a filled one counts in full. On the four validation datasets the volume fraction moves by at most 0.03 % and the RMS radius by at most 0.06 %. Tests: `pyirena/tests/test_sizes_bin_integrals.py`.
- **Slit smearing overestimated the model at the lowest Q** (review #14). This affected every tool that smears: Unified, Size Distribution (including its smeared power-law background), Modeling, Simple Fits and the validation smearing of tabulated curves. The slit integral used 200 evenly spaced points from 0 to the slit length. For a model still steep at Q ≪ SL the integrand changes on a scale of Q, so the smeared intensity came out too high below about SL/130: +16.5 % for Q⁻⁴ at Q = 1e-4 with SL = 0.03, +4 % at 1.4e-4, nothing above about 5e-4. The 200 points are now packed towards zero (l = SL·u³), which agrees with exact quadrature within 0.13 % at every Q for Q⁻⁴, Q⁻³, Q⁻² and a Guinier knee at Rg = 30 000 Å. Igor's `IR1B_SmearData` packs its points the same way, by copying the data's logarithmic spacing. On 39 measured USAXS files in `testData`, smearing the desmeared curve now agrees with a transcription of the Igor routine within about 1 % in the lowest 15 points, where the old grid differed by up to 60 %. It reproduces the measured slit-smeared curve as well as the Igor method does. **Fits of slit-smeared USAXS data whose curve is still steep at Qmin change at the lowest points:** a low-Q power-law prefactor (B, Porod constant) can drop by several percent, and smeared Size Distribution backgrounds are no longer over-subtracted there. Curves that level off inside the data (Guinier Rg up to about 5000 Å) do not change. The slit-smeared validation dataset moved by at most 0.01 % (G 99.856 → 99.850). Tests: `pyirena/tests/test_smearing_low_q.py`.
- **Carbon model: Monte-Carlo uncertainties were about 100× too large under relative weighting** (review #17). The perturbations used the fit weights, which under relative weighting are |I|, as the noise. They now use the measured uncertainty, or the generated-uncertainty fraction for data without one; direct core use with neither is refused with a warning. Monte Carlo now uses the main fit's bounds, drops passes that did not converge, and does not run after a main fit that did not converge. It reports the attempted and accepted passes and the seed (`result.mc`). On 1 % synthetic data σ(S_macro) is now 0.1 %, as from the covariance; it was 15 %. Tests: `pyirena/tests/test_carbon_mc_noise.py`.
- **Modeling: wrong particle volume, Rg and surface for several shapes** (review #18). Volume, Rg² and S/V now come from one geometry function beside the G builders (`form_factors.particle_geometry`). The convention is unchanged: `scale` is the volume fraction of the whole particle, core plus shells. Corrections:
  - Core-shell-shell fell through to a sphere of the core radius. Its number density was 8× too high, and its intensity in number-distribution mode was off by 0.55–2.03×.
  - Spheroid volumes now include the aspect ratio.
  - Core-shell Rg no longer mixes contrast decompositions. A homogeneous 120 Å sphere reported 71.9 Å; it now reports 92.95 Å.
  - Spheroid Rg and surface are no longer those of a sphere.
  - Cylinder specific surface no longer counts the end caps twice (r = 100 Å, AR = 2: 0.025 Å⁻¹, was 0.030).

  Tests: `pyirena/tests/test_form_factor_geometry.py`.
- **Scattering contrast dropped deuterium and tritium from the energy-dependent X-ray calculation** (review #19). D₂O at 12 keV gave an anomalous SLD of 7.476 instead of 9.34 ×10¹⁰ cm⁻², two of its ten electrons missing. Isotopes now use their parent element's X-ray tables and their own mass, so D₂O and H₂O with H→2 agree. An energy outside the tables, an element without tables or a NaN density now raises an error. Before, these returned transmission 1.0, a zeroed absorption scan or all-zero SLDs. Tests: `pyirena/tests/test_contrast_isotopes_and_ranges.py`.
- **Data Merge clipped the scale to 0.001–1000 and reported success** (review #20). The search window is now centred on the median intensity ratio. A merge whose scale, background or Q shift ends on a search bound is reported as failed. Scales from 1e-6 to 1e6 are recovered within 1 %. Tests: `pyirena/tests/test_data_merge_scale_range.py`.
- **WAXS Peak Fit: a LogNormal peak was normalised to its largest value on the evaluated grid** (review #21). A peak whose mode lay outside the window was scaled up to full height, and the curve disagreed with the reported area. The height is now set analytically at the mode. From #25: a NaN intensity no longer aborts fits with an adaptive background. The result states which weighting its χ² comes from (`weight_mode`, `chi2_weighting`); the same fit gives χ²/dof of 0.83, 0.033 or 162 in the three modes. The saved results group records both as attributes, so a stored χ² can be read correctly later; *Store in File* in the panel, which recomputes χ² with σ weights, says so there. Older files load with both as None. Tests: `pyirena/tests/test_waxs_lognormal_and_weighting.py`.
- **Modeling accepted a model that evaluates to NaN as a perfect fit** (review #22). Such a model scored χ² = 0; it is now a failed trial. A degenerate distribution raises instead of being silently replaced by a flat one. The display G-matrix cache no longer returns another grid's curve when two grids share their first points, and `fit()` clears it. Guinier-Porod with s ≥ 3 reports a clear error instead of aborting the fit. The surface-fractal Porod transition is computed analytically; a 12-point and a 400-point grid differed by 2.2×. Tests: `pyirena/tests/test_modeling_invalid_models.py`.
- **Fit-quality metrics ignored the weak end of a curve** (review #23). The fractional-misfit guard excluded every point below 0.1 % of the global median, so on a curve spanning more than three decades the high-Q part did not count. It now tests each point against its own σ, or against its neighbours when there is no σ. A model 10× too high above Q = 0.05 used to report a maximum fractional misfit of 0.0; it now reports 9.0. Per-band reduced χ² charges each band its share of the degrees of freedom. **Saved `fit_quality` values change for such curves.** Tests in `pyirena/tests/test_fit_metrics.py`.
- **Unified Fit raised when a fit ended with P below 1 or above 5** (review #24). The automatic limit window could put the lower bound above the upper one. The window now always contains the current value, and derived B is not walked. A start value outside its limits is clipped with a note, and inverted limits give an error that names the parameter. Tests in `pyirena/tests/__pycache__/test_unified_limit_walking.cpython-313-pytest-9.1.1.pyc`.
- **Smaller numerical items** (review #25):
  - Unified Monte Carlo keeps perturbed points that go negative, as the main fit does.
  - `UnifiedFitModel.calculate_invariant`, which set a linked RgCO to zero, is removed; use `compute_invariant_sv`.
  - Simple Fits called directly repairs σ ≤ 0 the way the GUI, batch and API do. One such point moved a Guinier Rg from 59.4 to 14.8 Å.
  - The shared point rule sorts descending Q and merges equal-Q points (weighted mean), so slit-smeared fits no longer fail on such data.
  - Modeling's Unified-level invariant is empty for P ≤ 3 without a cutoff, as its documentation says.
  - The fractal aggregate uses G₂ = z − 1, as Igor's `IR3_3DModels.ipf` does, so I(0) = z instead of z + 1.

- **A fit started on file A could be applied to, and stored in, file B** (review #26). While a fit or Monte Carlo ran, Open, drag-and-drop and the Series file list stayed enabled. Loading B cleared the result, then A's job finished and wrote A's parameters and χ² into B's panel; through the Series drawer they were stored in B. The data-loader row is now locked while a job runs in every fitting tool. The Series drawer refuses to start while the tool is busy. A job that finishes after new data arrived anyway (the Data Selector pushes data in directly) is discarded, and the status line says so. Tests: `pyirena/tests/test_gui_job_and_new_data.py`.
- **Store in File wrote the last fit next to whatever the controls held at that moment** (review #27). Examples: Unified after *Revert* stored the pre-fit Rg with the fit's χ²; Size Distribution after a new contrast stored a pair off by 10⁴; Simple Fits after moving the cursors stored model and data arrays of different lengths. Each fitting tool now remembers the setup its fit was computed with, and *Store in File* refuses, saying what changed, after any change to it. Fitting again or undoing the change clears this. Display switches and Monte Carlo run counts do not count. Unified stores its fitted values, background, Sv and Invariant at full precision instead of the 3 digits the fields show. Simple Fits keeps fitted values in its model; for models without a linearisation (Sphere, Spheroid, …) the model, the saved state and the embedded setup used to keep the starting values. Tests: `pyirena/tests/test_gui_store_after_edits.py`.
- **WAXS Peak Fit: Store in File now saves the last successful fit exactly as fitted** (review #28). Sorting peaks no longer swaps their uncertainties; each peak row carries its own. χ², degrees of freedom and weighting are the fit's own; they used to be recomputed over the whole data range with σ weights, so a reduced χ² of 544.9 was stored as 17.4. An adaptive background is no longer re-evaluated on the full data, where it differed by up to 6.5 % at the edges, either in the file or on screen. Model, background and residuals are stored over the fitted range, as batch and the API already did; older GUI files held the full range. Store is refused, with a message, when there is no fit or the peaks or background changed since it. Tests: `pyirena/tests/test_waxs_store_matches_fit.py`.
- **Data Merge, Data Manipulation and SAXS Morph could save the previous file's result under the new file's name** (review #29). Loading or selecting another file left the last merged curve, preview or 3D model in place, with Save still enabled. Every change of input now drops the old result and disables Save. Data Manipulation also saves under the file the result was computed from. SAXS Morph discards a 3D calculation that finishes after new data were loaded. Tests: `pyirena/tests/test_gui_data_tools_stale_results.py`.
- **Data Manipulation: the Subtract and Divide previews dropped the slit-smearing marker and skipped the compatibility check** (review #30). Saving a smeared sample minus a smeared buffer from the preview produced a file marked pinhole, and a smeared sample minus a pinhole buffer was accepted, while *Batch Run* on the same pair behaved correctly. The previews now make the same call as *Batch Run*.
- **A slit length you entered was dropped on every file load** (review #31). For text files and other data without slit metadata, ticking slit smearing and typing the length lasted one file; a Series run fitted every later file as pinhole. Files without slit information now keep your setting, and the slit status label says so. A file with its own slit length still wins, and unticking the box ends it. Size Distribution, Simple Fits and Modeling now also read back the slit settings they save. Tests: `pyirena/tests/test_gui_manual_slit_kept.py`.
- **The fit Q range was lost or invisible in several tools** (review #32). Modeling and SAXS Morph fell back to the full range when the next file's grid ended slightly earlier than the saved range, so in a Series run that file was fitted over everything. Unified *Load Setup* with data loaded changed the range without moving the cursors. Size Distribution *Load Setup* held the range back for the next file. SAXS Morph never read the saved range. One rule (`gui.q_range_ui.clamp_q_range`, the one Unified used) now serves all four: each saved bound is clamped to the new data, and the whole range is used only if the bounds cross. Tests: `pyirena/tests/test_gui_q_range_rule.py`.
- **Data Selector and Data Explorer acted on files hidden by the filter, and in click order** (review #33). Select all, then type a filter: Plot, Tabulate, Report, export and batch fit still processed the hidden files, and batch fit could replace results in files you could not see. Filtering now deselects hidden files. Every Data Selector action reads the selection through one helper that returns the visible files in list order. The Data Explorer file tree returns its selection in display order, so actions agree on which files and in what order, including the "File order" X axis. Tests: `pyirena/tests/test_data_selector_visible_selection.py`.
- **Data Merge batch saved failed merges as successes and paired files by a weak key** (review #34). A pair whose optimisation failed is reported as failed and not saved. Files now pair on the whole name apart from the order number, compared as a number, and apart from instrument words such as `usaxs`, `saxs` and `waxs`. So `S1_0001` pairs with `S1_001`, and `Al_alloyA_0007` no longer pairs with `Al_alloyB_0007`. Unequal hand selections are refused instead of truncated, and the pair list is shown for confirmation before a batch run.
- **Trend plots put files with no X value at their row number** (review #35). With temperature, time, pressure, order number or a metadata path as X, a file without that value was plotted at its row number on that axis and written to the CSV under its header. Such a file now has no X: its cell is blank, it is not plotted, and the status line counts it. "File order" is unchanged.
- **Tabulate Results placed Modeling populations by position and left out three population types** (review #36). Only active populations are stored, each with its own index, so a file fitted with populations 1 and 3 put population 3 under the P2 columns, unlike the Data Explorer. Populations now go under their own index. Guinier-Porod, mass-fractal and surface-fractal parameters get columns (`gp_`, `mf_`, `sf2_`), named from the same table the Modeling loader uses.
- **The Igor export Results table listed values against the wrong sample** (review #38). Values were appended only for files that had the result, so when the first of three files had no fit, the Rg wave read B, C, NaN beside sample names A, B, C. Every results wave now has one row per file, aligned with `SampleNames`. Levels, peaks and populations are found as they exist, so a Modeling file with only population 2 exports it. A file set without results but with a temperature token no longer raises. Files sharing a stem get `_2`, `_3`, … (compared case-insensitively, as Igor does) instead of overwriting each other, and quotes, semicolons, colons and slashes in names become `_`. Temperature, time and pressure waves go into every tool's Results folder, not only the last one. I(Q) is taken from the file's default curve with the main reader, not from the alphabetically first group. Tests: `pyirena/tests/test_h5xp_export_alignment.py`.
- **Closing one tool could revert settings saved by another, and a damaged settings file was replaced by defaults** (review #39). Every panel saved its whole start-up copy of `state.json`, so closing a fitting panel put back the Data Selector's old text-import Q unit — a factor of 10 in Q for the next text file. A save now writes only the values that panel changed and takes everything else from the file as it is. The file is written to a temporary file and renamed, numpy values are converted instead of leaving a truncated file, and an unreadable file is kept as `state.json.damaged-<timestamp>` before defaults are used. The contrast compound library, the log folder and AI skill overrides now follow `PYIRENA_STATE_DIR` like the rest of the settings. Tests: `pyirena/tests/test_state_save_merge.py`.
- **ASCII export paired a slit-smeared fit with desmeared data, invented uncertainties, and rejected valid files** (review #40). The data columns beside a Modeling model always came from the desmeared curve (model 30.28 beside "data" 10.09). They now follow the fit: smeared data for a smeared fit, desmeared for a pinhole fit, the fit's own data when stored with it, and empty with a note when the file lacks the right curve. The header states the slit length and whether data were interpolated onto the model Q. The primary curve is now read by the main reader, so measured uncertainties are no longer replaced by 5 % of I when the `Idev` pointer attribute is missing, Igor-style files with bytes attributes load, and Q labelled 1/nm is written in 1/Å as the header says. Non-ASCII sample names are transliterated (`25°C` → `25degC`) instead of raising, and each file is written atomically. Tests: `pyirena/tests/test_ascii_export_reader.py`.
- **Saved Monte Carlo uncertainties were never read back** (review #41). The Unified loader now returns the background uncertainty, which fills the existing Tabulate column, ASCII header and API field. The Modeling loader returns parameter and background uncertainties (`params_std`, and per population `uncertainties`); the API Modeling result gained `background_err` and per-population `uncertainties`. Old files load with these empty. Tests: `pyirena/tests/test_saved_uncertainties_read_back.py`.
- **Batch reported success on text input but saved nothing for Simple Fits, WAXS and Modeling** (review #42). The save step tested the original file's extension although the data came from its converted HDF5 sibling. Simple Fits, WAXS, Modeling and SAXS Morph now save into the file the data were read from, as Unified, Size Distribution and Carbon did; `.nxs`, `.hdf` and `.H5` inputs are saved too. One text-extension list (`core/file_types.TEXT_EXTENSIONS`: `.dat`, `.txt`, `.csv`) replaces three, so `.csv` works in batch. Every tool returns `output_file` (None when nothing was written) and logs a skipped save. Tests: `pyirena/tests/test_batch_text_input_saves.py`.
- **Text reader took its delimiter and data start from header lines, and kept Q in file order** (review #43). The separator and first data line are now chosen from the data: the layout that reads the longest consistent block of numeric lines wins. A header with a comma no longer makes a whitespace file comma-delimited, and headers that start with a number are skipped. Semicolons, decimal commas, Fortran exponents (`1.0D-03`), trailing commas, `!`/`%` comment lines and trailing text lines are accepted; ragged rows, text between data lines and mixed decimal marks are still refused. Rows are sorted to increasing Q; repeated Q values are kept and counted (fits merge them with the shared point rule). The conversion note records layout, skipped lines, sorting and repeats. Well-formed files read bit for bit as before. Tests: `pyirena/tests/test_text_reader_tolerant.py`.
- **Igor experiment import wrote one folder three times and skipped folders without an error wave** (review #44). Each curve is now written once: generic q/r/s names outside a technique folder go to SAXS (as "Imported" and "SAS" folders already did), DSM/SMR names to USAXS. A folder with no error wave is imported with σ = |I| × the Data Selector's "Generated uncertainty fraction", recorded in the file and on the summary row. Points with non-finite Q or I, or Q ≤ 0, are dropped and σ ≤ 0 is repaired as in the fits; points with I ≤ 0 are kept (background-subtracted Igor data would otherwise lose most of their points). Tests: `pyirena/tests/test_pxp_import_generic_folder.py`.
- **Smaller file items** (review #45). Merged and manipulated outputs no longer carry the source's "converted from text file" marker (the history note stays). The WAXS writer saves peaks without uncertainties with NaN σ instead of raising or dropping them, and refuses a σ list of the wrong length. The Unified writer keeps numpy-scalar level values (`np.float32`, `np.int32`), which it used to drop. `print_sizes_results` prints N/A for a missing value instead of raising. Saved Simple Fits results record the Monte Carlo run count behind the stored σ (0 when none ran), not the model's setting. Tests: `pyirena/tests/test_io_writer_small_items.py`.
- **A ZMQ request queued behind a timed-out fit was answered TIMEOUT and then executed anyway** (review #46). While a request that overran its budget still holds the worker, every other request is answered `BUSY` at once (with `retry_after_s`) and is never run, so a caller that retries cannot make an action happen twice. `ping` still answers, with `busy: true`. Only the session whose request had started is marked stale. The socket limit is now above the protocol limit, so an oversized request gets `MESSAGE_TOO_LARGE` instead of silence. The reference client raises `PyIrenaBusy`, a subclass of `PyIrenaError`. Tests: `pyirena/tests/zmq/test_busy_reply.py`.
- **API: Modeling ignored the session fit range, and the export reported it as the fitted range** (review #47). Setting the session range to 0.01–0.1 reported 75 points, the fit used all 150, and the export recorded 0.01–0.1. `set_modeling_q_range`, `set_fit_q_range` and `reset_fit_q_range` now set one range (the last call wins), `select_modeling_model` takes over a range set before it, and the fit, `get_fit_q_range` and `export_results` report the same points. Tests: `pyirena/tests/api/test_api_modeling_session_range.py`.
- **API: Unified-only tools raised on a session holding another model** (review #48). After a Size Distribution, Simple Fits, Modeling, WAXS or Carbon fit, `get_residuals`, `get_fit_quality`, `save_fit`, `fix_parameter` and eleven more raised `AttributeError`. They now return a `WRONG_MODEL` error naming the right tools. `get_chi_squared` returns null instead of NaN, which is not valid JSON. The dispatcher no longer raises: wrong arguments or a NaN number give `BAD_ARGUMENTS`, an exception inside a tool gives `TOOL_EXCEPTION` and is logged. A Carbon peak at Q0 ≤ 0 lists its d-spacing as null instead of invalid JSON. Tests: `pyirena/tests/api/test_api_unified_guard.py`.
- **Batch and `analyze` read the same configuration differently** (review #49). Batch's own header check is gone, so an `export_results()` reply saved as JSON runs in batch as it does in `analyze`; the shared reader still refuses a JSON object that is no pyIrena configuration. Simple Fits batch now honours `load_slit_smeared`, as Unified does (and no longer treats "slit smearing on" as a request to load the `_SMR` copy). `analyze` drops out-of-range WAXS peaks and auto-finds peaks from the `peak_find` block through the same step batch uses, and no longer reruns a fit with defaults after any `TypeError`: unsupported settings are listed in its notes, and a failure comes back as `FIT_EXCEPTION`. Tests: `pyirena/tests/test_config_one_reader.py`.
- **ZMQ service: `--data-root` did not override an inherited root, and path-free profiles leaked server paths** (review #50). The command-line root now replaces `PYIRENA_DATA_ROOT` (an inherited root alone stays enforced and is now reported), and the input-point limit is applied from the options too, so what `server_info` reports is what is enforced. In the `json_only` and `json_images` profiles every reply has its path fields removed, including image paths and the compound-library location. Tests: `pyirena/tests/zmq/test_service_paths.py`.
- **Smaller API items** (review #51). `set_fit_q_range`, `set_size_grid`, `set_modeling_background` and `set_modeling_q_range` refuse NaN and Inf (`BAD_VALUE`) and leave the settings unchanged. Unified `export_results` reports `dof` and `n_parameters`; the Modeling control save writes the `fit_quality` group, as batch does. The `run_carbon_fit.weighting` schema default is null, matching the function. A data operation checks its output folder before reading any input, so a refused call leaves no converted copy behind; a second input with the same file name sent to one folder is refused with `OUTPUT_EXISTS` instead of overwriting the first. The `open_dataset_from_data` description now states what each tool does without uncertainties (5 % of I for Size Distribution, Simple Fits and Modeling; unweighted for Unified and WAXS; relative weighting for Carbon); choosing one rule is the σ question in `planning/TODO.md`. Tests: `pyirena/tests/api/test_api_small_items.py`.

Other fixes:

- **Importing Igor `.pxp` experiments failed with igor2 0.5.17 ("The 'igor2' package is required").** igor2 was installed. Our `.pxp` loader imported private names from `igor2.packed`, and 0.5.17, released 2026-12-13, removed one of them (`_byte_order`). The loader now uses only igor2's public API, and an incompatible igor2 is reported as such instead of as missing. The same change fixes a byte-order bug copied from igor2, which igor2 also fixed in 0.5.17: a big-endian (old Mac) experiment whose record headers carry a version number was re-read as little-endian on a PC, and its folders and waves were lost. Output for the example experiments in `SAXS_IgorCode` is identical before and after, with igor2 0.5.16 and 0.5.17. Tests in `pyirena/tests/test_pxp_to_nexus.py`, including a guard against private igor2 imports.
- **pyIrena could not open anything on the beamline's FUSE data drive (Windows, `WinError 1005`).** The `Z:` drive is an SSHFS mount through WinFsp. Its driver does not support the Windows call that `Path.resolve()` and `os.path.realpath()` use, so they fail on every path there, while reading files works. The MCP tools (`list_files`, `summarize_folder`, `inspect_file`, `read_metadata`), the scattering-data discovery API and drag-and-drop into the GUI all resolved paths and failed. They now go through `pyirena.io.paths.resolve_path`, which falls back to the absolute path when the drive cannot resolve. With `PYIRENA_DATA_ROOT` set, `..` escapes are still rejected on such a drive, but a symlink there is not followed. Test: `pyirena/tests/test_fuse_drive_paths.py`.
- **Modeling: Store in File could write the previous file's fit into a newly loaded file.** After you fitted file A and then loaded file B, *Store in File* stayed enabled and wrote A's model curve, parameters and χ² into B. Loading data now clears the previous result and disables *Store in File* and *Calc. Uncertainty (MC)* until B is fitted. The parameters stay in the tabs, so the next fit still starts from them.
- **Unified Fit: Store in File could write the previous file's χ² and Monte-Carlo uncertainties into a newly loaded file.** Loading data now clears the previous fit result, the MC uncertainties and the fit-quality metrics. Store before fitting asks "no fit yet, calculate the model first?" again, as it does for the first file. The level parameters are kept.
- **WAXS Peak Fit: Store in File could write the previous file's peak and background uncertainties into a newly loaded file.** Store takes the σ values from the last fit, which survived loading new data. Loading data now clears it.
- **Modeling: parallel Monte-Carlo uncertainties could differ from the serial ones in the last digit.** The worker pool finishes passes in any order, and the σ were computed from the values in completion order, so summation order varied. Results are now combined in pass order, making a parallel run bit-identical to a serial run with the same seed, as documented. The size of the effect was one unit in the last place (seen once in CI). Test: `test_completion_order_does_not_change_sigmas` in `pyirena/tests/test_modeling_mc_parallel.py`.

## [1.3.1] - 2026-11-23

### Changed

- **Buttons look like buttons again.** Every push button is now drawn raised:
  gradient face, bevelled edge, rounded corners, sunken when pressed, and
  flat grey when disabled. The colours mean the same thing in every tool:
  green for the main action (Fit), mint for "show on graph", orange for
  revert/reset, red for cancel, and so on. A few buttons whose colour did
  not match the same button in other tools were brought into line. The main
  window keeps its per-tool launcher colours.
  Developers: colour a button with `theme.set_button_role(btn, "<function>")`;
  the colours live in one table in `pyirena/gui/theme.py`
  (`BUTTON_FUNCTIONS`). The look comes from `pyirena/gui/raised_buttons.py`,
  which is shared with Jan's other Qt packages.
  `theme.accent_button_css`, `soft_button_css`, `chip_button_css` and
  `CHIP_BUTTON_CSS` are removed; use `set_button_role` instead.

- **Data Merge: the Porod view is now log I·Q⁴ vs log Q.** On linear axes it
  showed little; on log-log the Q⁴ factor stretches the y axis over the overlap
  region, which is what makes a mismatch visible. The saved mode key (`porod`)
  is unchanged.

### Fixed

- **Data Merge: cursors read the wrong Q after switching an axis from the
  right-click menu** (Plot options → Transforms). The cursor positions were
  decoded with the mode's assumed axis scale rather than the plot's actual
  one, so Optimize and Save ran on the wrong overlap range. The cursors now
  follow the axis scale and keep their Q.
- **Data Merge: recovery from invisible cursors.** A state file written by
  the bug above could hold log10(Q) as the overlap range, which restored as
  NaN cursors (invisible, Q min / Q max reading `nan`). Saved and loaded
  overlap ranges are now checked (finite, positive, ordered, inside the data's
  Q span) and replaced by the default if not; cursors that cannot be decoded
  to a Q are replaced automatically and never reach the merge or the state
  file. A new **Reset cursors** button puts them back at the default overlap
  on demand. Also fixed: the Q min / Q max boxes stopped following the
  cursors after a mode switch.

## [1.3.0] - 2026-11-18

### Added

- **Monte-Carlo uncertainties over the API, MCP and ZMQ** (#28, #38).
  `run_fit`, `run_sizes_fit`, `run_simple_fit` and `run_modeling_fit` take
  `n_mc_runs` (0 = off, the default, because Monte-Carlo can outrun a remote
  client's timeout) and run the same estimate as the GUI and
  `pyirena.batch`, seeded by `random_seed`. `get_parameter_uncertainties` is
  no longer a Unified Fit placeholder: it returns the last fit's
  uncertainties for every tool, saying whether they are Monte-Carlo (with how
  many refits succeeded) or covariance values. `export_results` carries the
  same `uncertainty` block, `analyze()` takes `n_mc_runs`, and
  `save_fit` stores Unified Fit's Monte-Carlo uncertainties as the GUI does.
- **Fits no longer freeze the window** (#38). Unified Fit, Size Distribution,
  Simple Fits, the Carbon model and WAXS Peak Fit now run their fit — and
  Monte-Carlo uncertainties — on a background thread, as Modeling already
  did. While one runs, the other action buttons are disabled, so a second
  click can no longer start a second fit inside the first (possible before in
  Unified Fit and WAXS). The Monte-Carlo uncertainty buttons show progress
  and become **Cancel MC** while running; cancelling keeps the refits that
  finished. The Carbon model's Stop button keeps working. A single fit cannot
  be interrupted (scipy's optimisers have no cancel hook), but it no longer
  blocks the window.
- **Reproducible Modeling global fits.** `run_modeling_fit(random_seed=…)`
  (API/MCP/ZMQ) and the new `batch.fit_modeling(random_seed=…)` now also
  seed the global (differential evolution) search, so a
  `fit_method="global"` fit lands in the same basin on a re-run; before,
  the seed reached only the Monte-Carlo refits. The default stays unseeded,
  and local fits are unaffected (they were already deterministic).
- WAXS batch results say their uncertainties are covariance values
  (`uncertainty_method: "covariance"`); `with_uncertainty=True` is logged
  rather than silently ignored.
- **Igor USAXS import writes slit-smeared data the way Matilda does.**
  When a folder holds both desmeared (`DSM_*`) and slit-smeared (`SMR_*`)
  waves, the file now also gets a `<sample>_SMR` entry with `dQw` and the
  slit length `dQl`, so the "Slit smeared data" selector can load either.
  Applies to `.pxp` and `.h5xp`.
- **Nika's `w_<folder>` Q-resolution wave is imported** as the sample's
  per-point Q resolution (stored for other consumers; pyIrena fits do not
  use it yet).

### Fixed

- **Igor `.pxp` import reads folder and wave names longer than 31
  characters.** Igor Pro 8+ writes long folder names in a record type
  `igor2` could read only from 0.5.15 (AFM-analysis/igor2#30), and
  long-named waves in the binary-wave v7 format it could read only from
  0.5.16 (#33). With older `igor2`, long-named samples were missing, or
  their waves were written out under the wrong sample or technique, and
  every long-named wave in a folder shared the placeholder name
  `:wave name too long:` and overwrote the others (so Nika QRS data in any
  SAXS/WAXS folder longer than 29 characters was skipped). The minimum is
  now `igor2>=0.5.16` (pip and conda). pyIrena's own v7 workaround (patch
  the wave version to 5 and recover the name from the record) is removed.
  If an older `igor2` is still installed, `.pxp` import stops with an
  upgrade message instead of silently losing samples;
  `pyirena.batch.igor_to_nexus` raises that `ImportError` rather than
  returning None, so the Data Selector shows the message.
  Tested on Igor experiments with long and liberal (quoted) folder and
  wave names in USAXS and SAXS.
- **Nika "Use QRS Names" SAXS/WAXS data imports from `.pxp` regardless of
  case.** Nika writes lowercase `q_/r_/s_` waves, but the importer only
  matched uppercase names, so those folders were skipped entirely. Wave
  names are now matched case-insensitively, as in Igor.
- **Slit-smeared-only USAXS folders import from `.pxp`.** Folders where
  desmearing was not run (only `SMR_*` waves) were skipped. They now
  import, and both `.pxp` and `.h5xp` imports write the slit length
  (`SlitLength` from the wave note) as `dQl`, so fits smear the model.
  Previously the `.h5xp` path wrote SMR data without `dQl`, which made
  fits treat it as pinhole data. SMR data with no `SlitLength` is now
  refused, not written.
- **No more false "long names" warning on Igor 8 experiments.** The
  importer counted record types 26 and 33 as long-name markers, but they
  appear in every Igor 8 experiment, so it warned about missing samples
  even when nothing was missing. That check is removed; the `igor2>=0.5.16`
  minimum makes it unnecessary.

- **Unified Fit stored a stale RgCutoff for linked levels.** With **Link
  RgCutoff** on, the fit used RgCutoff = the fitted Rg of the level below, but
  the panel synced the field only before the fit. So **Results to graphs**
  showed the pre-fit value, and **Store in File** saved it. The field is now
  synced after a fit and after a local Guinier fit. The fitted parameters were
  never affected.
- **The Unified Fit "Level feasible / not feasible" banner** was recalculated
  only when a value was typed in. After a fit, a local fit, Revert back or a
  level copy, it kept describing the previous values, and could say "not
  feasible" for a good fit. It now follows every change.
- **Fits saved through `pyirena.api.control.save_fit` (scripts, MCP, AI
  agents) wrote the cutoff radius as `RgCO`.** The saved-results name, used by
  the GUI and `pyirena.batch`, is `RgCutoff`. Every results reader therefore
  lost the cutoff for those files: Fractals target detection, Data Selector
  tabulation, Igor export, and MCP tabulation and reading. `save_fit` now
  writes `RgCutoff`, and the readers accept `RgCO` too, so files already saved
  that way read correctly.
- **Reading HDF5 files from a network drive (SSHFS-Win) could return another
  file's values with no error.** Collect Values / Multi-Collect in the Data
  Explorer showed, for every selected file, the value from the file being
  displayed in the browser. HDF5 recognises an open file by the ID the
  filesystem reports, not by its name, and SSHFS-Win reports the same ID (0)
  for every file. So whenever one HDF5 file was open, opening any other file
  silently gave back the open one. Saving results while another file was open
  had the same exposure. pyIrena now opens every HDF5 file through one helper
  (`pyirena.io.h5open.open_h5`) that detects this and opens such a file
  independently. Local disks are unaffected and keep the normal, equally fast
  path. Files written are unchanged.
- The Data Explorer's browser no longer keeps the displayed file open between
  actions, so it no longer blocks other programs from replacing that file on
  Windows.
- Collect Values and Multi-Collect open each file once instead of once for the
  X value and again for the Y value(s), which halves the opens over a slow
  network drive.
- **SAXS Morph reported an Euler-Poincaré characteristic of 0 for every
  structure unless scikit-image happened to be installed** (#38). scikit-image
  is in no pyIrena extra, so on a standard install the missing package was
  reported as χ = 0, which is a real topology (a torus) rather than an error.
  χ is now computed directly with numpy (6-connected, the same convention as
  before); it agrees exactly with scikit-image on 300 random test volumes.
  Morphology results saved by earlier versions without scikit-image carry
  χ = 0 regardless of the structure.

- **Unified Fit "Analyze Results" (Monte-Carlo uncertainties) refitted
  slit-smeared data with a pinhole model, and without the links the fit
  used** (#38). The error bars therefore described a different model from the
  one whose parameters they were quoted against. The Monte-Carlo refits now
  use exactly the model Fit uses: same fit flags and limits, links on, and the
  data's slit smearing. Uncertainties change for slit-smeared data and for
  setups with linked B / RgCO.
- **Size Distribution "Calculate uncertainty" results were lost on Store in
  File.** The per-bin σ of the distribution was shown as error bars but not
  written, so a reloaded file had none. It is now stored as
  `distribution_std`, as `batch.fit_sizes(with_uncertainty=True)` already
  did. The σ of Rg, volume fraction and peak r are now stored too — new
  scalar datasets `rg_std`, `volume_fraction_std`, `peak_r_std` in
  `entry/sizes_results`, plus `mc_n_runs` / `mc_n_ok` / `mc_sigma_source`
  attributes — by the GUI, `batch.fit_sizes(with_uncertainty=True)` and the
  API's `save_sizes_fit` (which also now stores the Monte-Carlo
  `distribution_std` rather than the inversion's own). Tabulate Results gains
  `SD_volume_fraction_std`, `SD_rg_std`, `SD_peak_r_std` columns, and
  `read_size_distribution` returns them. Additive: older files load
  unchanged and read these as None.
- `run_sizes_fit(random_seed=…)` (api/MCP/ZMQ) did not make the Monte Carlo
  inversion reproducible: it seeded NumPy's global generator, which that
  method does not use. The seed now reaches the inversion.

- **Scattering Contrast: an isotope override that could not be honoured was
  silently replaced by the natural element** (#38). For a deuterated compound
  that used H's molecular weight and b_c (−3.74 fm instead of +6.67 fm), so
  the neutron contrast came out with the wrong sign and no warning. An
  unknown isotope, or one with no tabulated b_c, is now an error. Elements
  with no neutron b_c or no Chantler X-ray data are still left out of those
  sums, but now with a warning in the log; the absorption sum used to skip
  them silently, overestimating the transmission. `get_element_info()` raises
  a clear `ValueError` for an unknown symbol instead of crashing on an
  unbound variable.

### Changed

- **Documentation moved to Read the Docs, and the Help buttons open it.** The
  pages in `docs/` are now a Sphinx site at
  <https://jilavsky-docs.readthedocs.io/projects/pyirena/>, regrouped into
  getting started, one page per tool window, guides, methods, reference and
  developer sections. The thirteen Help buttons open the matching page there:
  the `stable` version for releases, `latest` for development and pre-release
  installs. The old GitHub paths that released copies link to stay as
  one-line "Moved to" pages.
- **Monte-Carlo uncertainties for Unified Fit, Size Distribution and Simple
  Fits are computed by one implementation per tool in core** (#38), used by
  the GUI and by `pyirena.batch`. The GUI and batch copies had drifted apart;
  where they disagreed, this is what they now share, and the numbers that
  move:
  - *Size Distribution perturbs the data with the error the fit weights by*:
    fractional error and error scaling are honoured, as the GUI already did.
    `batch.fit_sizes(with_uncertainty=True)` used the raw file error, so its
    error bars change for configs with fractional error or `error_scale ≠ 1`.
  - *No σ is invented; the user's is used.* For data without measured
    uncertainties, Monte-Carlo perturbs with I × the Data Selector's
    "Generated uncertainty fraction" (Configure → Text File Options) — the
    σ the user chose for such data — instead of a hard-coded 5 % of I. The
    refits keep the main fit's weighting, so fitted values do not move; the
    MC error bars scale with the chosen fraction, and every result says
    whether σ was measured or generated. Unified Fit GUI, which refused MC on
    such data, now runs it. Over the API/MCP/ZMQ, where there is no such
    setting, MC is refused for data sent without uncertainties.
  - At least two refits must succeed; Size Distribution previously quoted a
    zero uncertainty from a single successful refit.
  - Every result reports how many refits succeeded, and the core functions
    take a `seed` for reproducible uncertainties (MC values are therefore not
    bit-identical with earlier runs, only statistically equivalent).
- **The Data Selector's "Generated uncertainty fraction" is honoured
  everywhere** (#38). It is the user's chosen σ for data without
  uncertainties. `pyirena.batch`, the API, plotting, Data Merge and Data
  Manipulation converted text files with a fixed 5 % regardless of the
  setting; they now use it. Modeling (GUI and batch) used a fixed 5 % for an
  NXcanSAS file with no uncertainty dataset; it now uses the setting too, for
  the fit weights and for Monte-Carlo, so Modeling MC error bars on such data
  scale with the chosen fraction (fitted values are unchanged, since a
  constant fraction only rescales the weights). Converted text files now
  record the fraction they were made with; a later change of the setting is
  logged rather than silently ignored (the cached file is not rewritten,
  because results are stored in it). The conversion note also now counts
  generated uncertainties correctly for two-column files (it said 0).
  Data Manipulation (scale, trim, rebin, average, subtract, divide and their
  previews) and SAXS Morph (GUI and batch) used a fixed 5 % for data without
  uncertainties; they now use the setting too, and the σ is |I| × fraction
  (negative intensities used to get a negative or floored σ). SAXS Morph
  also gives σ ≤ 0 points that σ instead of a 1e-30 floor, which let one
  point dominate its χ² (the shared rule of `core/fit_data.py`). Output
  uncertainties and χ² on such data shift whenever the setting is not 5 %.
- `pyirena.api.control`: the session lifecycle, fit-Q-range, local
  Guinier / power-law and feature-detection tools moved from `unified_fit.py`
  to `data_session.py` (#38). Every name is still importable from
  `pyirena.api.control` and from `unified_fit`, and MCP/ZMQ list the same
  tools under the same categories. The per-module copies of the JSON-float and
  array-thinning helpers became one each in `pyirena.api._json`; arrays the
  control tools thin "to at most N points" now really stay at or below N
  (lengths between N and 2N came back unthinned before).
- Errors that were swallowed silently in the api, batch and core layers are
  now logged (#38): an unreadable data file in `read_reduced_data` /
  `inspect_file`, unreadable result parameters, skipped fit-quality metrics
  in batch Sizes/Modeling saves, and the Modeling fallback from the analytic
  to the finite-difference Jacobian. Return values are unchanged.
- **Re-converting a text file no longer wipes the results stored in its
  `.h5`** (#38). A converted file is rebuilt when the Q-unit setting changed
  or the text file is newer; the rebuild used to overwrite it, silently
  discarding every result saved into it. Now, when it holds results, the GUI
  asks — Recreate (old file kept as `….h5.bak`), Keep existing, or Cancel —
  and batch, API and plotting back it up and recreate, with a warning.
- **One fit runner per tool, shared by `pyirena.batch` and the API**
  (`pyirena/core/fit_runner.py`, #38; design and decisions in
  `planning/fit-runner/README.md`). An audit of all six fitting tools found
  ~35 places where the GUI, batch, API and `analyze()` copies of the fit
  orchestration disagreed. All six tools now run through it:
  - *Points and σ, one rule everywhere* (`core/fit_data.py`): I ≤ 0 points
    are kept (array sessions / `analyze()` used to drop them); σ ≤ 0 is
    repaired to |I| × the generated-uncertainty fraction instead of being
    clamped to 1e-30, which gave one point a dominant weight.
  - *Unified Fit batch walks limits* like the GUI and the API, uses the
    shared slit-smearing rule and reads the config through the one envelope
    reader (so `export_results` replies and the envelope's `fit_q_range` work
    in batch too). Fits that reached a bound in batch now walk past it.
  - *Size Distribution*: API sessions now slit-smear slit-smeared data (they
    never did) and run one Monte Carlo inversion repetition like the GUI
    (the core default of 10 made the session result a 10-run average). An
    empty power-law Q window in a replayed config falls back to the cursor
    range like the GUI, not the whole curve. Configs' `montecarlo_convergence`
    / `montecarlo_max_iter` and the old `mcsas` method name are read again;
    missing MaxEnt/TNNLS iteration limits default to 1000 like the GUI (was
    300). Batch saves its fit-quality metrics with the smeared background
    when smearing is on.
  - *Simple Fits*: batch honours `no_limits` (it was ignored, so a config
    exported with "No limits?" was fitted bounded), reads the config through
    the envelope reader, and keeps σ ≤ 0 points (repaired) instead of
    dropping them. The Invariant's background pre-fit is replayed on every
    path, including API sessions.
  - *Modeling*: batch builds its configuration with the one shared
    translator (it had its own copy) and reads the envelope; slit settings
    follow the shared rule. A config without a Q range is fitted over the
    data's own range everywhere (the API replay cropped to 0.001–1 Å⁻¹, and
    batch failed on a `null` range). `batch.fit_modeling(n_mc_runs=None)`
    now takes the config's `n_mc_runs` — the argument's 10 used to win.
  - *WAXS Peak Fit*: every path removes peaks whose Q0 lies outside the
    fitted range before fitting (only the GUI did; reported), and the API
    session fit can run the Q0 pre-search (`run_waxs_fit(presearch=…)`) — it
    never did. Batch no longer crashes on files without uncertainties and
    reads the envelope's Q range.
  - *Carbon model*: batch honours `no_limits` (ignored before) and runs
    Monte-Carlo only when asked for (a config's stored `n_mc_runs` used to
    switch it on); API sessions keep the model's weighting unless told
    otherwise (it was overwritten with `auto`), and report MC results as
    Monte-Carlo rather than covariance; a one-sided Q range in a bare model
    dict (`q_max = 0` meaning "none") is no longer lost.
  - A config file that has the pyIrena header but no section for the tool
    being run is refused with an error; batch used to fit an all-defaults
    model from it.
  - *GUI*: the six fitting panels apply the same point rule (σ ≤ 0
    repaired, I ≤ 0 kept — Simple Fits used to drop them); Unified Fit's
    residual plot no longer fails on a zero-σ point. Data handed to Modeling
    by the Data Selector without uncertainties get the generated fraction
    (it was a fixed 5 %). Saved and exported setups record
    `load_slit_smeared` when the file's slit-smeared copy is loaded, so a
    batch replay fits the same data instead of smearing the model against
    the desmeared copy; Simple Fits and Modeling setups carry the slit
    settings at all for the first time.
- **Carbon model: the `log` weighting is removed.** It was accepted
  (`run_carbon_fit(weighting="log")`, configs) but never implemented — it ran
  as `relative`, which near a good fit gives the same answer, since
  ln(I/M) ≈ (I − M)/I. Configs and saved results that say `log` load as
  `relative` (logged), so their numbers do not change; the API now refuses
  `log` with a pointer to `relative`. Modes: `auto`, `sigma`, `relative`.
- Dependency floors corrected (#38): `scipy>=1.13` (the first SciPy built for
  NumPy 2, which pyIrena already required) and `PySide6>=6.6`. The `six`
  dependency is removed; it wrapped two strings in a no-op. Saved files are
  unchanged.
- The broken `pyirena/examples/basic_demo.py` (it imported modules that no
  longer exist) is replaced by `pyirena/examples/unified_fit_demo.py`, which
  is the demo formerly at the bottom of `core/unified.py`.
- README: the entry-point table lists all ten console scripts, and the Simple
  Fits (15) and form-factor (10) counts match the code.

## [1.2.1] - 2026-11-01

A maintenance release on top of 1.2.0. Graphs in the fitting tools now keep a
zoomed view across recalculations, Unified Fit "Store in File" works again
after an uncertainty evaluation, and file browsers gain an "Order + frame"
sort for multi-frame series (#37). Modeling residuals and Carbon model results
are now readable over the API/MCP. Saved-file compatibility is unchanged;
files written by 1.1.x and 1.2.0 load as before.

### Added

- **"Order + frame" sort mode** in every file browser (Data Selector, Data
  Explorer, Data Manipulation, Data Merge) for files named
  `SampleName_Order_Frame.ext`, where several detector frames are written per
  measurement. Sorts by the order number, then by frame within it, so a series
  no longer comes up as every frame 0, then every frame 1, … (#37). Frames
  stay in acquisition order in both directions. Existing sort selections saved
  in `state.json` are unaffected.
- **`pyirena_read_carbon_fit` MCP tool.** Carbon model result files could be
  fitted and saved over MCP but not read back: `pyirena.api.read_carbon_fit`
  existed with no MCP wrapper, unlike every other tool's reader. The server
  now registers 28 tools (19 read tools).

### Fixed

- **Graphs no longer throw away a zoomed view on recalculation.** Zooming
  into a Q region to check the fit there was undone by every Graph model,
  autoupdate and fit, because each redraw reset the axes to the full data
  range. A view the user pans or zooms with the mouse is now kept across
  redraws of the same data in Modeling, Sizes, Simple Fits (including the
  linearization panel), WAXS Peak Fit (residuals), Carbon model (WAXS
  panel), Fractals, SAXS Morph and Data Manipulation previews; Unified Fit
  and Data Merge already behaved this way. Loading new data, the "A" button
  or right-click "View All" returns to the full view. No new controls. The
  shared logic is in `pyirena/gui/sas_plot.py` (`track_user_view`,
  `user_view_active`, `note_plotted_data`, `reset_user_view`).
- **Modeling: typing a Q range with autoupdate on raised an AttributeError**
  (`_graph_model` did not exist), so the model was not redrawn.
- **Unified Fit "Store in File" failed after an uncertainty evaluation**
  with "Unable to synchronously create dataset (name already exists)", and
  nothing was saved. Since 1.1.0 the panel's level parameters also carry the
  `<param>_err` values, so `save_unified_fit_results` wrote `G_err`,
  `Rg_err`, … once from them and then tried again from `uncertainties`. The
  `uncertainties` values now replace the earlier ones. Fits saved without an
  uncertainty run were not affected.
- **Modeling residuals did not reach agents.** 1.2.0 started saving
  `modeling_results/residuals`, but `pyirena.api.read_modeling` (and so
  `pyirena_read_modeling`) dropped them, and `export_results` left them out
  of a Modeling session's `arrays`, unlike the other tools. Both now return
  them; `read_modeling` gives `None` for files written before 1.2.0.
- **MCP descriptions trailed 1.2.0.** The server's connect-time instructions
  said "five fitting models" and never mentioned the Carbon model or the
  `results` category (`analyze`, `export_results`); they now cover both, with
  a Carbon workflow like the other tools'. The Sizes and Modeling read tools
  now state their array units, including number distributions in
  1/(cm³·Å) (the 1.2.0 Irena units), and `pyirena_read_saxs_morph` says that
  SAXS Morph fitting was removed and the reader is for older files.
- **AI docs caught up with 1.2.0.** `docs/ai_tools_reference.md`,
  `docs/ai_integration.md` and `pyirena/api/README.md` had not changed since
  1.1.1. They now cover the Carbon model category, the `results` category
  (`analyze`, `export_results`), `open_dataset_from_data`, the Unified
  level-option and feasibility tools, `no_limits` on every fit, the Voigt
  peak shape, and array units. One statement was wrong, not just missing:
  the reference said `merge_datasets` always fits a background, but
  `fit_background=false` has been able to hold it fixed since 1.2.0b1. A new
  check in `test_tool_registration.py` fails when a tool has an api reader
  but no `pyirena_read_<tool>` MCP wrapper.
- Data Explorer: *Collect values* with the X axis taken from a filename value
  (temperature, time, order number, pressure) failed with an `ImportError`
  left over from the sort-key consolidation.

## [1.2.0] - 2026-10-15

First stable release of the 1.2 line. This entry summarises what 1.2.0 brings
over **1.1.1**; per-change detail lives in the `1.2.0b1` – `1.2.0b3` entries
below. The Added / Changed / Fixed sections that follow are the changes since
`1.2.0b3`.

Saved-file compatibility is preserved: result files, config files and
`state.json` written by 1.1.x load unchanged. Files whose number distributions
were written in the old units are rescaled on load (see *Changed*).

### Highlights

- **Carbon model** (b1) — a new tool that fits the whole measured range of a
  disordered carbon (USAXS → SAXS → WAXS) as one model: grain Porod
  scattering, micropores and turbostratic peaks.
- **ZMQ service** (b1, optional `[zmq]` extra) and the API calls behind it:
  `analyze()` fits a curve with a saved configuration in one call,
  `open_dataset_from_data()` starts a session from arrays, and
  `export_results()` writes one JSON report for every fitting tool.
- **A saved setup replays faithfully** (b2). Fit flags, links, shapes, slit
  settings and execution settings now survive `pyirena.batch`, `analyze()` and
  every wrapper pyIrena writes; configs are written in one vocabulary.
- **Data Merge** (b3): a Porod view (I·Q⁴ vs Q) for judging whether two
  segments agree, hand tuning of scale, Q-shift and background, a right-hand
  axis, and merged files that keep their DS2 metadata (#21).
- **True Voigt peak shape** in WAXS Peak Fit (b1).
- **Number distributions in Irena units**, 1/(cm³·Å), and Modeling saves its
  residuals (this release).

### Compatibility notes since 1.1.1

- SAXS Morph fitting was removed (#29); `batch.fit_saxs_morph` no longer takes
  `with_uncertainty` / `n_mc_runs`, and the GUI state schema went 2 → 3.
- The panel dialect of Unified Fit configs is read but no longer written;
  setups now carry `schema_version`.
- Modeling and Sizes number distributions are 1e24 larger than in 1.1.x files
  (the unit changed, not the physics); pyIrena's loaders rescale old files.

### Added

- **Modeling saves its residuals.** `modeling_results/residuals` holds
  (I_data − I_model)/σ on `model_q` (units `dimensionless`), as Unified, Sizes
  and Simple Fits already did. `load_modeling_results()` returns it under
  `residuals` (`None` for older files). Graph Model results carry them too.

### Changed

- **Modeling: a "Spheroid" population with aspect ratio 1 is no longer ~40x
  slower than "Sphere" for the same answer.** The spheroid orientation average
  ran 50 Gauss-Legendre points regardless of aspect ratio. At AR = 1 all 50
  carry the identical value, so picking Spheroid and pinning AR = 1 — which is
  easy to do, since the GUI offers both — cost 50 ms per model evaluation
  against 1.4 ms for Sphere. With a Global fit making ~10,000 evaluations that
  is the difference between a 4-second fit and a 100-second one. AR = 1 now
  returns the sphere result directly (identical to 6e-16), and the quadrature
  order elsewhere follows |AR − 1|, since a nearly-spherical particle cannot
  resolve 50 orientations: 4 points for |AR − 1| ≤ 0.02, 8 up to 0.1, 16 up to
  0.2, and all 50 beyond that. Every reduced order matches the 50-point Igor
  reference to better than 1e-8 relative, and AR outside the last tier is
  bit-for-bit unchanged. The core-shell spheroid keeps all 50 points for
  AR ≠ 1 — it carries two length scales and oscillates faster, so the same
  tiers are not accurate enough for it.
- **The Modeling global fit says when it has fallen back to one core.** When
  the differential-evolution worker pool cannot start, the fit still runs, just
  serially — several times slower for the same result. The warning now names
  `de_workers` and the slowdown, and when the cause is a driver script with no
  `if __name__ == "__main__":` guard it says so instead of quoting
  multiprocessing's 600-character traceback. That case is easy to miss: every
  spawned worker re-imports and re-runs the unguarded script before failing, so
  the machine looks fully loaded while no parallel search is happening.
- **Number distributions are in Irena units, 1/(cm³·Å).** Modeling
  `pop_NN/number_dist` and Sizes `number_dist` were particles per Å³ of sample
  per Å — 1e24 smaller — and either unlabelled (Modeling) or labelled
  `1/angstrom` (Sizes, wrong). Sizes `cumul_num_dist` is now 1/cm³ (was 1/Å³,
  labelled `dimensionless`). Both datasets now carry a correct `units`
  attribute, and the loaders (and the Igor `.h5xp` export) rescale files written
  before this change, recognised by the old/missing `units`, so every reader
  sees one unit. Derived quantities (mean radii) are ratios and do not change.
  The Modeling size-distribution graph draws number distributions on a
  right-hand axis.
- **Sizes `surface_dist` is labelled 1/Å².** S(r) = sv(r)·P(r) is Å² of surface
  per Å³ of sample per Å of radius; it was labelled `1/angstrom`. Values are
  unchanged (`cumul_surf_dist` and `specific_surface` were already correctly 1/Å).

### Fixed

- **Unified Fit: a linked RgCO was reported and saved at its starting value.**
  With "Link RgCutoff" on, the model always computed the upper level with the
  lower level's current Rg, but never wrote that value back to the level. The
  GUI hid this by syncing the field after each fit; batch scripting, the
  control API and MCP did not, so a config whose level 2 started at
  RgCutoff = 13.1 saved 13.1 for every dataset whatever level 1's Rg fitted
  to. Fitted G, Rg, B, P were always right; the saved `RgCutoff`, and the
  level's Invariant and Sv computed from it, were not. The linked value is now
  stored on the level at every evaluation, as `link_B` already did for B.
  Files fitted before this fix can be corrected by replacing level 2's RgCO
  with level 1's Rg and recomputing Invariant/Sv.

## [1.2.0b3] - 2026-10-01

### Added

- **Data Merge: a Porod view, hand tuning, and a right-hand axis** (#35). The
  complaint behind this was that a merge can look right on a log-log plot and
  still be wrong, and that when Optimize fails there is nothing to do about it
  — Igor lets you turn the knobs by hand and pyIrena did not.
  - **Porod display mode** (I·Q⁴ vs Q, both axes linear) alongside SAXS and
    WAXS. Multiplying by Q⁴ flattens a Q⁻⁴ tail, so a residual background or
    leftover beam-stop scattering shows as a slope or a step off that flat
    line — a few-percent error log-log scaling hides. The x axis is plain Q:
    plotting against Q⁴ crushes everything below the overlap against the left
    edge, and was tried and rejected. **The mode is a display transform and
    nothing else:** Optimize and merge always see the original Q and I, and
    the overlap cursors keep their physical Q across a switch.
  - **The scale, Q-shift and background fields are now always editable**, and
    editing one redraws the merged preview without running the optimiser.
    Mouse wheel, ↑/↓ and new ▲▼ buttons all step by 1% of the current value
    (Shift 10%, Ctrl/Cmd 0.1%), throttled to ~150 ms like the fit panels. The
    preview is computed exactly as the saved file is, including trimming per
    **Split at left cursor**, so what you see is what Save writes.
  - The three **Fit** checkboxes no longer lock their field read-only. They
    now mean one thing: whether Optimize may vary that parameter. Previously
    an optimised value could not be touched at all, which is the gap this
    issue is about.
  - **A right-hand Y axis**, mirroring the left by default. A new **DS2 on
    right axis** option gives DS2 its own scale for datasets decades apart in
    intensity; the docs say plainly that it is for finding a feature, not for
    judging a match, since two scales make any scale factor look aligned.
  - New `gui/nudge_field.py` (`NudgeField`, `make_nudge_buttons`). Four panels
    already had their own wheel-editable line edit; none had arrow buttons or
    handled a value of exactly zero, where a percentage step does nothing and
    a background usually starts. Migrating those four is a behaviour change in
    the fitting panels and was left out of this issue.

### Added

- **⌘W / Ctrl+W closes any pyIrena window, and F1 opens its documentation**
  (#16). Tool windows are independent top-level widgets with no common base
  class, so none of them answered the first shortcut a Mac user tries. All 26
  windows now do, through one new helper, `gui/shortcuts.py`.
  - The binding comes from `QKeySequence.StandardKey`, not from a literal:
    that is ⌘W on macOS and Ctrl+W (plus Ctrl+F4) on Windows and Linux, which
    is the point — hard-coding `"Ctrl+W"` would have given Mac users
    Control+W, a different key from the one they press.
  - **F1** presses the **? Help** button a window already shows, so it opens
    exactly the page that button opens and there is no second code path to
    keep in step. Windows without a Help button do not get F1.
  - Each shortcut is scoped to its own window, so two open tools do not
    compete for ⌘W, and ⌘C in tables is untouched.
  - `pyirena/tests/test_window_shortcuts.py` keeps this true: every Qt widget
    class under `gui/` must be declared either a window (and then it must
    install the shortcuts) or an embedded pane (with a written reason). A new
    window that forgets fails the build rather than silently not answering ⌘W.

  **⌘S was evaluated and deliberately left out.** There is no single "save the
  result" action across the tools — the candidates are "Save Merged Data",
  "Apply && Save", "Save params to JSON", "Save CSV…" and "Save JPEG",
  which are different operations. One key that means a different thing in
  each window is worse than no key. The helper supports `on_save` for when a
  consistent action exists.

### Removed

- **SAXS Morph: the fitting that was planned and never arrived** (#29). SAXS
  Morph is a visualisation tool. It takes the autocorrelation from the data,
  builds a Gaussian Random Field realisation of it, and measures structural
  parameters off the resulting voxelgram; the only true fits are the two
  background pre-fits. An early plan treated it as a Modeling-like fitting
  tool and left half of that plan in the tree, where it read as unfinished
  work rather than as a decision. It is now a decision, and the remnants are
  gone:
  - `SaxsMorphEngine.fit()` (deprecated in its own docstring, called by
    nothing but `calculate_uncertainty_mc`), `calculate_uncertainty_mc()`,
    their `_pack_params`/`_unpack_params` helpers, and the `_cancel_check`
    hook that existed so a GUI worker could interrupt a fit.
  - `MAX_FIT_VOXEL_SIZE` and `voxel_size_fit`. There is no fit loop, so there
    is no fit-resolution grid to size. `compute_voxelgram` now falls back to
    `voxel_size_render`. The knob was readable by the batch path and not
    settable from the GUI at all.
  - The `fit_*`, `*_limits`, `no_limits` and `n_mc_runs` fields of
    `SaxsMorphConfig`. `link_phi_contrast` stays: it is written into saved
    HDF5 and older files read back through it.
  - `_FitWorker`, `_MCWorker` and the never-instantiated `ParamRow` in
    `gui/saxs_morph_panel.py`.
  - The per-parameter `fit` / `limit_lo` / `limit_hi` attributes and
    `<param>_err` MC scalars are no longer written into saved results.
    **Files written before this still read** — those entries are simply
    ignored, and `result_from_loaded_dict()` supplies defaults as always.

- **`batch.fit_saxs_morph` no longer takes `with_uncertainty` / `n_mc_runs`.**
  It accepted both and silently ignored them. A signature that accepts a
  parameter and does nothing with it is worse than one that omits it, so they
  are gone, along with the comment in `gui/data_selector/workers.py` that
  claimed SAXS Morph supported MC. **This is a breaking change** for any
  script passing those two arguments positionally or by keyword; passing them
  never had an effect. The function keeps its name for symmetry with the other
  five `fit_*` functions and for the `fit_pyirena` dispatcher, and its
  docstring now says plainly that only steps 1 and 2 are fits.

### Changed

- **SAXS Morph GUI state schema 2 → 3**: `voxel_size_fit` is dropped from a
  loaded `state.json` on migration. Every other saved value is preserved.
- `("saxs_morph", "viewer")` in `test_tool_registration.py` was the one
  registration gap labelled "open gap rather than a decision". It is now a
  written decision: SAXS Morph visualises one structure at a time and has no
  fit quality to trend across files.

### Fixed

- **Merging threw away everything recorded about DS2** (#21). A merged file is
  seeded by copying DS1, so DS1's metadata came across for free and DS2's was
  dropped entirely — merge USAXS with SAXS and the result remembered the USAXS
  measurement and nothing at all about the SAXS one. DS2's `metadata`,
  `instrument` and `sample` groups are now carried into the output under a
  technique suffix, so a USAXS + SAXS + WAXS chain ends up with `metadata`
  (USAXS, from DS1), `metadata_saxs` and `metadata_waxs` side by side; the
  second merge carries the first's suffixed groups along with the rest of DS1.
  Three things worth knowing:
  - The technique is read out of the file, never out of its name, using the
    same marker Matilda uses to pick a detector geometry — `pin_ccd_tilt_x`
    means SAXS, `waxs_ccd_tilt_x` means WAXS, a `flyScan` group means USAXS.
    A file with none of these is carried under `_ds2` rather than guessed at.
  - Beamline files disagree on capitalisation (`entry/metadata` from a USAXS
    reduction, `entry/Metadata` from SAXS/WAXS), so the lookup is
    case-insensitive. The output is always lower case.
  - Raw 2-D detector images are **not** carried. A SAXS/WAXS `instrument`
    group holds the detector frame — ~10 MB on a current Pilatus/Eiger — which
    has no business in a merged 1-D curve file. Datasets of 1 MB or more are
    skipped and listed in the destination group's `pyirena_skipped` attribute,
    so a pruned group never passes for a complete one. On a real USAXS + SAXS
    merge this is the difference between a 0.83 MB output and a 10.7 MB one.

  Applies to every merge path — GUI single and batch, `pyirena.batch.merge_data`,
  and the `merge` data op — since all four go through `save_merged_data`.

  Where DS1 is not NXcanSAS the output is built from scratch and so began with
  no metadata at all; DS1's groups are now copied in explicitly there too.

- **Stale "Phase 1/2/3/4" wording in strings that ship to users** (#31). The
  phase numbers were internal planning vocabulary and meant nothing to anyone
  reading them from the MCP/ZMQ surface or a module docstring. They now say
  what is true instead:
  - `get_parameter_uncertainties` (control function and its MCP schema) said
    uncertainties were "not available in Phase 1" and that "a future phase"
    would add them. It now says the tool does not compute them and points at
    the two places that do — `pyirena.batch.fit_unified(with_uncertainty=True)`
    and the Unified Fit GUI's Monte-Carlo run.
  - The SAXS Morph panel docstring described a Phase 2 state of the world:
    a "placeholder" below the I(Q) plot that is in fact the 2D slice and 3D
    voxel viewers, and Fit/Cancel/MC-uncertainty buttons "constructed but
    disabled" that are not constructed at all. It now describes the panel as
    it is — model evaluation only, with the morphology fit living in
    `pyirena.batch.saxs_morph.fit_saxs_morph` — and points at #29 for the
    unwired `_FitWorker`/`_MCWorker` classes.
  - The AI advisor docstring's "Phase 1 supports:" is now "Supported
    providers:".

### Changed

- **`saveNXcanSAS` now writes the NXcanSAS `Q_indices` attribute** on both the
  desmeared and slit-smeared `SASdata` groups, as `[0]` — the 0-based index of
  the dimension of `I` that `Q` spans, which for 1-D data is 0. It had been
  commented out with a `# TODO not sure what this means`, and with the wrong
  value (`[1]`). Purely additive: readers that ignore the attribute, including
  pyIrena's own, are unaffected; files written before this change still read.

## [1.2.0b2] - 2026-10-01

Config serialisation, and the replay path that depends on it. Everything a
saved setup carries now survives being replayed — through `pyirena.batch`,
through `analyze()`, and through every wrapper pyIrena writes.

### Config serialisation: one vocabulary, not four

A tool's settings have been written in two vocabularies inside four different
wrappers, and only one wrapper could be read back. The consequence was not
errors — it was replayed fits that kept every number and lost the decisions
about them. See `planning/config-dialects/` for the full inventory.

**Nothing you already have stops working.** Every config file, every
`state.json` and every saved `.h5` still loads; they are simply rewritten in
the current dialect when next saved.

### Fixed

- **A Unified Fit config exported from the GUI replayed with every fit flag
  and bound lost.** This is the documented ZMQ and `analyze()` workflow — set
  the fit up once, replay it on each new measurement — and it silently freed
  the parameters the scientist had pinned and dropped the bounds that kept
  the fit physical. The values were all correct, so the result looked
  plausible. The reader handled a bare number as a value and skipped the
  `fit_Rg` and `Rg_limits` keys sitting beside it.

- **Modeling replayed every non-size-distribution population at its dataclass
  defaults**, from any saved `.h5` — five of the six population types. The
  panel nests those types' settings under `uf`/`peak`/`gp`/`mf`/`sf2` so that
  switching a population's type in the GUI does not lose the settings of the
  type you switched away from; nothing headless knew to look there. In
  `testData/Scripting/Modeling_PP15.h5` the affected population is a pure
  power law (G = 0, Rg = 1e10, B = 7.45e-6, P = 3.707) and came back as
  G = 1, Rg = 10, P = 4 — a different curve entirely.

  ⚠️ **This changes results for existing Modeling setups, correctly.** If you
  have been replaying a saved Modeling setup with a Unified-level,
  diffraction-peak, Guinier-Porod, mass-fractal or surface-fractal
  population, you were getting default parameters and will now get yours.
  Pipeline output will move.

- **Size Distribution replayed a spheroid as a sphere.** The aspect ratio was
  read from the panel's flat key and only fell back to `shape_params` when
  the shape was *not* a spheroid — the one case where it matters.

- **Size Distribution lost the slit settings on a round trip.** A slit-smeared
  setup, saved and reloaded, came back as a pinhole fit: a different,
  plausible answer. `use_slit_smearing` and `slit_length` are now in
  `to_dict()` and in the panel state.

- **The config's own `unc_n_runs` was read by nothing** on the replay path, so
  `pyirena.batch.fit_sizes` ignored the uncertainty-run count the user set in
  the GUI. An explicit `n_mc_runs` argument still wins.

- **`build_setup()` rejected two of the four envelopes pyIrena writes** — and
  they were the two a remote caller actually holds: the `_pyirena_config`
  attribute inside a result file, and an `export_results()` reply. Both
  failed with `Config has no '<tool>' section`. A fourth branch, for
  `{"tool": …, "model": …}`, was unreachable and, when reached, built an
  all-defaults model without saying so. All four are now read, and the
  `export_results() → analyze()` round trip works.

- **An accepted wrapper still lost the execution settings.** `build_setup()`
  unwrapped all four envelopes, but `analyze()` then re-read the config with
  a shallow lookup to decide what to pass the runner — so for three of them
  it handed the runner the *wrapper* and found nothing in it. `no_limits`,
  the Modeling fit method and the WAXS weight mode were invisible: a fit told
  to ignore its bounds stopped dead at one and reported success. The resolved
  section now travels on `ToolSetup`, so there is only one reader.

- **Simple Fits' held parameters were lost in two directions.**
  `export_results()` reported only `model.to_dict()`, which has no room for
  them, so the documented *replay the reply on the next measurement* loop
  freed on the second pass whatever the scientist had pinned on the first.
  Separately, `save_simple_fit()` wrote a `fixed_params` list into the HDF5
  setup while the reader understood only a `param_fixed` dict, so a saved
  agent run lost them too. The report now states `fixed_params`, and all
  three spellings read — including the files already on disk.

- **A replayed config ignored the curve's own slit smearing**, for every tool
  but Size Distribution. `select_simple_model()`, `select_modeling()` and
  `select_unified_model()` all smear the model when the data say they are
  slit smeared; `analyze()` installed the model directly and skipped that, so
  a pinhole-exported config replayed on a USAXS curve fitted it unsmeared —
  about 10% low in I0, with nothing to show for it. Slit settings are now
  resolved once, in the shared setup builder, for all four tools that smear.
  Whichever source asks for the smearing names the length: a config that asks
  wins, a stale length beside an unticked box does not.

- **The Invariant replayed without its background pre-fit.** `pyirena.batch`
  re-determined the complex background from the saved windows before
  integrating; the `analyze()` path did not, and an integration never
  refines its background afterwards. On a curve with a flat background of 2
  the invariant came back **232× too large**, reporting success. Both paths
  now call the same pre-fit, and it obeys the held-parameter choices.

- **Carbon's saved weighting was overwritten with `auto`.** The panel keeps
  `weighting` inside its nested `model` block, where the runner mapping was
  not looking, so a config saved with relative weighting was refitted with
  the default — a different background on any curve where the two disagree.

- **A one-sided Q range off the end of the curve raised `TypeError`.** The
  warning explaining the nonoverlap formatted both bounds, and a config may
  legitimately state only one; absent bounds are now rendered as `open`.

### Changed

- **The panel dialect is now read-only.** Unified Fit's older shape — each
  parameter a `{"value", "fit", "low_limit", "high_limit"}` block, with
  `RgCutoff`/`correlated`/`estimate_B` for `RgCO`/`correlations`/`link_B` —
  is still read everywhere and no longer written anywhere. What is written is
  `model.to_dict()`, the same shape the other five tools already used, which
  also carries `K`, `mass_fractal` and `RgCO`'s own flag and bounds that the
  panel vocabulary had no room for. Setups now state `schema_version` (3 for
  Unified Fit) so a reader is told the dialect instead of inferring it.

- **The embedded setup in an HDF5 file says what it is.** A `_note` in the
  header — *"pyIrena tool setup. Replay it with pyirena.batch, or with
  pyirena.api.control.analyze(data, config)."* — for whoever opens the
  attribute in HDFView, Igor or `h5dump` and has to guess otherwise.

- **Modeling writes the active population's fields flat as well**, in the
  current dialect, while keeping the per-type blocks the GUI needs for type
  switching. A reader that knows nothing of the blocks now sees the
  population the file actually describes.

- ***Export Parameters* no longer writes view-only keys.** `last_folder` in
  particular was an absolute path from whichever machine exported the file,
  travelling into every shared config and result file. These stay in the
  state file, where a user's view preferences belong.

- **Fractals' `GrowthConfig` and `OptimizerConfig` serialise themselves**
  rather than having the panel enumerate the same fields a second time.

### Added

- **"No limits?" is reachable from the agent API, for every tool that has
  bounds.** The check box has been in the GUI for four of the fitting tools
  and callable from the API for exactly one (Simple Fits), so a scientist
  could release a fit stuck against a bound and an agent driving the same
  session could not. `run_fit`, `run_modeling_fit`, `run_waxs_fit` and
  `run_carbon_fit` all take `no_limits` now, `analyze` honours it from a
  saved config, and the MCP schemas describe it.

  What it means differs by tool, and that is deliberate — Unified Fit and the
  Carbon model release the user's bounds back to each parameter's declared
  default (what those panels have always done, so no number changes),
  Simple Fits and WAXS solve genuinely unconstrained, Modeling switches to an
  unconstrained Nelder-Mead. The contract is the same everywhere: ignore the
  bounds I set, and put them back afterwards — they belong to the setup, not
  to one run of it. Size Distribution has none, being an inversion.

  For Unified Fit, values landing outside the bounds that are still on the
  model are reported as exactly that, rather than as "pinned at a limit":
  nothing was pinned, because the fit never used those limits, and where the
  parameter went is the answer that was asked for.

- **The Carbon model gains "No limits?"**, in the panel and through the API,
  for parity with the other tools — a full-range fit with fifteen-plus free
  parameters is the one most easily trapped against a bound that was only
  ever a guess. The fractal-dimension safety clamp still applies: outside it
  the model has no gradient at all, so the fit would spend its whole budget
  without moving. "No limits" must not mean "no gradient".

- **`pyirena/tests/test_config_contract.py`** — a completeness contract over
  all six tools rather than one test per tool. Every scalar setting is either
  in `to_dict()` or named in the class's `_NOT_SERIALISED` allowlist with a
  reason; a model rebuilt from its own dict has to run a fit, not merely
  compare equal; and a model with **every fit flag inverted and every bound
  narrowed** has to survive `to_dict() → build_setup() → to_dict()` in all
  four envelopes. That last one is the test every bug above fails and a
  values-only comparison passes. It covers all five encodings of "a parameter
  with a fit flag and bounds", including Simple Fits' `param_fixed`, whose
  boolean means the opposite of everyone else's. The real exported configs
  and result files in `testData/Scripting/` are replayed too.

- **`pyirena/tests/test_unified_state_dialects.py`** — a live panel driven
  through both dialects: a pre-1.2 state file restores every control, comes
  back out in the current dialect, and the agent API's embedded setup is a
  shape the GUI can open.

- **`$PYIRENA_STATE_DIR`** — overrides where pyIrena keeps `state.json`,
  `window_geometry.json` and its logs. The test suite points it at a
  temporary directory, which it needed to: constructing a GUI panel in a
  test wrote the developer's own saved settings.

- `docs/batch_api.md` gains the two dialects, the four envelopes, the rule for
  where a fitted Q range lives, and the mapping tables for the four spellings
  of that Q range and the five encodings of a fit flag. The worked examples
  in it are now checked by the test suite. `docs/HDF5_NxcanSAS_structure.md`
  § 5.1 records why the embedded setup stays hand-readable.

## [1.2.0b1] - 2026-09-29

First beta of the 1.2 line: the **Carbon model** tool and the **ZMQ service**.
Install with `pip install --pre pyirena[gui]`.

### Added

- **ZMQ service** (`pyirena-zmq`, optional `[zmq]` extra) — serves pyIrena's
  fitting tools to a caller on another machine as JSON in / JSON out over a
  plain REQ/REP socket, port 9865 by default. Built for an experiment
  orchestrator that drives instrument and analysis services and **shares no
  filesystem** with the analysis workstation, so the data travels inside the
  request and the results inside the reply. One UTF-8 JSON document per
  message, no multipart, so `send_string` / `recv_string` is a complete
  client. See `docs/zmq_service.md`.

  The service is synchronous, and it never goes quiet: each request gets a
  55-second budget, and work that overruns returns a `TIMEOUT` reply rather
  than leaving the caller's REQ socket to die. The session it abandoned is
  marked stale, because a half-fitted model must not be read as a result.

  Server options are a designed surface rather than a pile of flags: a config
  file, CLI flags and per-request overrides, in that order of precedence,
  with a rule that a request may narrow what the operator allowed and never
  widen it. `server_info` reports the effective values so a caller discovers
  what a deployment permits instead of guessing.

  `pyirena/zmq/client.py` is a reference client that handles the ZMQ detail
  that catches everyone: a REQ socket that has timed out is unusable and must
  be rebuilt, not reused.

- **`docs/zmq_service_testing.md`** — a tickable deployment and test
  procedure for the ZMQ service, and `scripts/zmq_smoke_test.py`, a
  standalone client-side checker that needs only pyzmq (no pyIrena, numpy or
  h5py) so it runs on a bare orchestrator machine.

- **`analyze()`** — fit a curve with a saved pyIrena configuration in one
  call. The coarse counterpart to the session tools, for the common case
  where the fit is already known: a scientist set it up in the GUI, exported
  the parameters, and every new measurement should be fitted the same way.
  One request instead of six, and it opens and closes its own session so it
  cannot leak one. The tool is inferred from the config, which holds exactly
  one tool section as the GUI writes it. Available over MCP and the ZMQ
  service alike.

  It applies the *whole* configuration, not just the model: the fitted Q
  range, the held parameters, and the per-tool preparatory steps (the Size
  Distribution's power-law and flat-background pre-fits, the WAXS peak Q0
  presearch). Those change the result, so omitting them would return a
  plausible wrong number rather than an error. Anything adjusted — a Q range
  clipped to the curve, a pre-fit that failed — is reported back in the
  reply rather than swallowed.

- **`pyirena/core/tool_config.py`** — one implementation of "config section →
  configured model", now shared by `pyirena.batch` and `analyze` instead of
  living inline in each `batch/<tool>.py`. The test suite fits all six tools
  through both paths on real exported configs and requires identical numbers,
  so the two cannot drift the way the batch and GUI paths did before.

- **`open_dataset_from_data()`** — create a fitting session from q/I/dI arrays
  with no file involved, for callers that hold the data rather than a path the
  server can read. Cleaning reuses the text-import rules, so a curve behaves
  the same whichever way it arrived, and the counts are reported in
  `summary.cleaning` rather than applied silently. Available over MCP too.

- **`export_results()`** — one JSON report for all six fitting tools:
  identity, a quality block normalised across tools that spell chi-squared
  differently, the tool's own results, and the model's `to_dict()` config, so
  a fit set up once can be replayed on the next measurement. Optionally the
  data, model, residuals and per-component curves. The machine-readable
  counterpart to `save_*`, and available over MCP as well.

- **Dispatcher profiles.** Every tool now carries `touches_files` /
  `returns_image` flags, and a transport can ask for only what it can honestly
  serve. A JSON-only transport never sees a tool that would hand it a path on
  the server's disk. MCP is unaffected and keeps the full set.

- **Carbon model** — a new analysis tool that fits the whole measured range of
  a disordered carbonaceous material (USAXS → SAXS → WAXS, often five decades
  in Q) as one model: grain Porod scattering with optional surface roughness,
  micropore scattering, and turbostratic diffraction peaks. Following
  Saurel et al., *Energy Storage Materials* **21** (2019) 162–173 and its 2020
  corrigendum.

  All three contributions are refined together, because the contrast that
  scales them is computed from the fitted WAXS peak positions and the porosity
  — fitting the regions in sequence converges somewhere else.

  Beyond the formulas, the tool wires the materials-science layer: a chemical
  formula and the fitted lattice spacings give the structural density, the
  porosity gives the sample density, and each density gives an SLD and a
  contrast — yielding about twenty derived quantities (BET-comparable specific
  surface areas, pore and wall widths, stack height, layers per stack,
  d-spacings) rather than just fit coefficients.

  Micropores are described either as dilute pores with optional fractal
  aggregation or by the Teubner-Strey two-phase model (a mode toggle, never
  summed); diffraction peaks can optionally carry the crumpled-layer envelope
  of eq. (16)–(17), whose geometry can be linked to the SAXS region's.

  Wired into every surface: GUI panel, Data Browser launcher and results
  graph, `entry/carbon_fit_results` in NXcanSAS, `fit_carbon` batch path,
  `pyirena.api.read_carbon_fit`, the `carbon` MCP control category (16 tools),
  HDF5 Data Explorer trend plots, Igor export, and
  `docs/carbon_fit_gui.md`.
- **Carbon model: "Revert back".** One level of undo, snapshotted at the start
  of every fit, matching the button Unified Fit has. A full-range model with
  fifteen-plus free parameters will sometimes run to a wrong solution, and
  rebuilding the starting point by hand is the expensive part. Restores the
  whole model — values, bounds, Fit? flags and the peak list — but not the Q
  range, which belongs to the user's cursors rather than to the fit.
- **True Voigt peak shape in WAXS Peak Fit.** The real Lorentzian⊗Gaussian
  convolution via the Faddeeva function, not the existing linear pseudo-Voigt
  mix. Added for the Carbon model, where crystallite size (Gaussian) and layer
  curvature (Lorentzian) broaden independently, but available to WAXS Peak Fit
  too: choose `Voigt` and the Lorentzian component appears as `FWHM_L`
  alongside the Gaussian `FWHM`. Wired through the panel, the HDF5 schema,
  reporting and both export paths.

- **Tool-registration contract test** (`pyirena/tests/test_tool_registration.py`).
  Adding an analysis tool means touching ~45 files, about a dozen of which are a
  key in a hand-maintained registry — and missing one fails silently. The test
  holds the canonical tool table (one row per tool, one column per surface,
  either the registering key or a written reason for its absence) and checks all
  of them. Adding a tool is now: add the row, run the test, work the failures.
  Documented in `docs/developer_adding_features.md` § "Adding a whole new tool".
- **`docs/module_map.md`** — one line per module across all ~120 modules, so a
  shared helper can be found without grepping 113,000 lines.
- **`AGENTS.md`** — the repository orientation file, previously `CLAUDE.md`,
  under the name every coding agent looks for. `CLAUDE.md` now points to it.

### Changed

- The tool dispatcher moved from `pyirena/mcp/dispatch.py` to
  `pyirena/api/dispatch.py` now that two transports use it. The old path is a
  re-export shim, so existing imports keep working.

- `Session.file_path` is now optional, and the six near-identical save-target
  blocks in the `save_*` tools became one `api/control/_save.py`. Saving a
  session that came from arrays needs an explicit `output_path` (otherwise
  `NO_SOURCE_FILE`), and writes a complete, re-openable NXcanSAS file built
  from the session's own arrays.


- Unified Fit: the "Fit" button is now noticeably larger than "Fix limits?"
  so the primary action is easier to hit; "Fix limits?" is slightly shorter.
- Data Selector: right-clicking a file in the file list now offers "Show
  file in Finder/Explorer..." to reveal it in the OS file browser.

### Fixed

- **`save_to_nexus=False` was ignored by `fit_simple_from_config()`**, which
  wrote fit results into the input file regardless. The parameter was in the
  signature and the docstring but never passed on, and `fit_simple()` had no
  such parameter at all — it always wrote when handed an HDF5 file. Both now
  honour it. Anything that ran a Simple Fits config over someone's data
  while asking not to modify it was modifying it.

- **`pyirena.batch.fit_simple_from_config()` failed for every real model.**
  `SimpleFitModel.from_dict()` rebuilds its object with `cls.__new__` and
  assigns fields by hand, so `use_analytic_jacobian` — set in `__init__`,
  absent from `to_dict()` — was missing entirely from any model loaded from a
  config file, and `fit()` raised `AttributeError` on it. The field is now
  serialised and restored. The regression went unnoticed because the only
  tests on that path use the `Invariant` model, which returns before reaching
  the Jacobian branch; the new tests rebuild a model from its dict and then
  run a real fit.

- `get_session_summary()` raised `AttributeError` on any Modeling or Carbon
  model session. It assumed `last_fit_result` was a dict; those two tools
  store a result dataclass.

- **Check boxes were invisible on Windows and Linux.** Every "Fit?" check box
  in Unified Fit, and every other check box and radio button in the GUI, drew
  no box at all — at best a tick floating in empty space. The shipped theme set
  `background-color: transparent` on `QCheckBox`/`QRadioButton`, which looks
  harmless, but Qt copies a stylesheet background into the `QPalette` it hands
  the base style (both `Window` and `Base`), and Fusion derives the indicator's
  outline from `palette.window()` and its interior from `palette.base()`. Both
  became fully transparent, so the box was painted in a transparent pen. macOS
  happened to still show something; Windows and Linux showed nothing.

  The indicator is now drawn explicitly by the theme — a 12 px box with a
  4.5:1 outline (new `BORDER_STRONG` token), filled with the accent blue and a
  white tick (or dot, for radio buttons) when checked. Fusion's own outline was
  `palette.window().darker(140)`, a 1.6:1 hairline that a 125% or 150% display
  scale rounds away even when it *is* painted, so this also fixes the faintness
  the outline had wherever it did survive. The two glyphs ship as SVG in
  `pyirena/gui/assets/` and are rasterised at device resolution, so they stay
  crisp on Retina and on fractionally scaled displays.

  Also: a checkable `QPushButton`/`QToolButton` (the graph window's X/Y log
  toggles) now shows its checked state, which the theme's button rules had
  overridden into looking identical to unchecked.

- **Carbon model: a fitted fractal dimension could be silently unfittable.**
  `teixeira_structure_factor` clamps D into (1.001, 2.999) because Γ(D−1)
  diverges at one end and the formula degenerates at the other — and outside
  the clamp the function is *flat*, so the finite-difference gradient is
  exactly zero. A D parked there burns the whole evaluation budget without
  moving, which is indistinguishable from a parameter that was never wired up.
  Widening the bounds to the physical (1, 3), which is the natural thing to
  type, put D in exactly that dead zone. Fit bounds are now narrowed into the
  differentiable range automatically and the fit reports that it did so.
- **Carbon model: the fit did not scale its parameters.** They span five orders
  of magnitude (a specific surface area ~1e4 cm²/cm³ beside a fractal dimension
  ~2.5), so an unscaled trust region is sized by the largest and the small ones
  barely move. With `x_scale='jac'` a far-from-solution fit drops from ~3000
  evaluations to ~560, and a case with a large Σ/r ratio now recovers the
  fractal dimension it previously missed by 5 % (χ² better by 14×).
- **Carbon model: a parameter pinned at a bound is now reported.** It is the
  one failure that looks like success — the fit runs, a value is reported, and
  it came from the limit. The panel highlights the field, the status line and
  the report say so, and the agent API returns `pinned_parameters`. A parameter
  resting on a zero floor is reported separately, because "widen the bound" is
  the wrong advice for it.
- **Carbon model: the WAXS zoom panel went blank after a fit.** The cached
  curves shared one Q array between the measured data (full range) and the
  model (the fit range only), so a fit over a restricted range paired a
  284-point model with a 400-point data array; the redraw raised part-way
  through, leaving an empty panel — and the exception escaped the fit itself.
  Data and model are now cached on separate grids and the redraw can no longer
  propagate.
- **Carbon model: the WAXS zoom panel was almost unusable to frame.** It took
  its Q window from the peak *starting guesses* (graphite positions, before a
  fit possibly nowhere near the sample) and left Y to autoscale over the whole
  curve, whose low-Q end is orders of magnitude above the diffraction peaks —
  so the peaks sat flat on the baseline and the only way to see them was typing
  limits into the axis dialog. It now opens on Q ≥ 1 Å⁻¹ out to the highest
  measured Q with the Y axis scaled to that window, re-frames after a fit, and
  has a ⟲ button to restore the view by hand.
- **Carbon model: the filename field read "(no file selected)" when the panel
  was opened from the Data Browser.** `set_data` did not call the loader row's
  `set_filename`, so the field only ever tracked this panel's own Open… button.
- **Cursors were fiddly to grab.** pyqtgraph derives an `InfiniteLine`'s hit
  area from its pen width, giving pyIrena's 2-pixel cursors a band about four
  pixels wide — accurate, and hard to hit, especially where two cursors sit
  close together on a log axis. `_SafeInfiniteLine` now widens the bounding
  rectangle (which is what Qt hit-tests against) to an 18-pixel band without
  drawing a thicker line. Applies to every tool that uses the shared cursors.
- **Carbon model: peak parameters scrubbed far too fast.** The shared
  wheel-scrub step is 10 % of the value's leading decade, which moves a peak
  centre at Q₀ ≈ 1.9 Å⁻¹ by 0.1 Å⁻¹ per notch — about a third of a carbon
  peak's width, so it jumps straight past the target. Peak positions and both
  Voigt widths now scrub ten times finer (0.01 Å⁻¹ and 0.001 Å⁻¹ per notch).
  The amplitude keeps the coarse step, being the one peak parameter you want to
  move in large relative jumps.
- **Carbon model: the fit progress callback was repainting too often.** It
  pumped the Qt event loop every tenth residual evaluation; on a
  badly-conditioned model that is thousands of repaints and made the fit
  several times slower than the arithmetic it was reporting on. Now throttled
  to ten updates a second. Fit tolerances also relaxed from 1e-10 to 1e-8 —
  precision no SAS measurement carries, and worth roughly 2× on a degenerate
  model for results that agree to four significant figures.
- **`set_cursor_q_range()` did not place the cursors where it was asked to.**
  On the path where the cursors do not exist yet it created them with
  `make_cursors()`, which insets them by 10 % of the log span, and then
  returned without moving them — so a restored Q range came back 10 % narrow
  at both ends. Harmless for a single-region fit; for the Carbon model, 10 % of
  five decades is half a decade, and the top half-decade holds the (100)
  reflection whose position the contrast calculation reads.
- **`fit_pyirena` silently skipped `saxs_morph` config sections.**
  `batch.saxs_morph.fit_saxs_morph()` existed with the right signature but was
  never registered in the pipeline's tool registry, so a `saxs_morph` block in
  a `pyirena_config.json` did nothing. Found by the new registration test.
- **`test_window_state.py` was intermittently failing on developer machines.**
  Its live-window tests went through the real `restore_window_state`, which
  asks `screen_rects()` where the monitors are and declines to place a window
  it cannot see — so the tests depended on the ambient display configuration.
  When `screen_rects()` came back empty (macOS under load, display sleep, fast
  user switching) every restore became a no-op and a window asserted at
  (70, 55) arrived at (0, 0). The module now pins the screen layout with an
  autouse fixture; the placement policy itself is pure and was already tested
  with explicit screen rectangles, so no coverage is lost.
- **SAXS Morph and Fractals results leaked into derived data files.**
  `PYIRENA_RESULT_GROUPS` — the list of result groups stripped when a tool
  seeds a new output file from a source file — was maintained by hand and had
  fallen two tools behind, so Data Merge, Data Manipulation and the control
  API's `output_path` carried stale SAXS Morph and Fractals results into the
  new file. The list is now derived from `io/schema.py::TOOL_REGISTRY`.

- **Running the test suite left every control panel opening at two-thirds of
  the window width.** Two faults, one symptom. The tests wrote to the real
  `~/.pyirena` rather than a temporary directory; and geometry was recorded
  for windows that had been constructed and thrown away without ever being
  shown, where a splitter reports size *hints* — the graph pane sitting at
  its minimum — instead of pane widths. Rescaling on the next launch then
  reproduced that ratio faithfully. Tests are now isolated via
  `$PYIRENA_STATE_DIR`, and `save_window_state` ignores a window the user
  never saw. Unified Fit, Size Distribution, Modeling and Simple Fits were
  affected; Carbon and SAXS Morph were not, because no test opened them.
  Users were never affected — the GUI shows every panel as it creates it —
  but anyone who had run the suite was.

- Fixed a `QSplitter.setSizes()` quirk that could make the Modeling and
  Unified Fit control panel balloon to a large, unusable fraction of the
  window width when the saved pane-width state was stale or corrupted
  (values much smaller than the window's actual width). Saved splitter sizes
  are now rescaled to the panel's current width before being applied.

## [1.1.1] - 2026-09-12

A maintenance release on top of 1.1.0. It completes the AI/scripting surface
for the three tools that had stopped at the GUI (Scattering Contrast, Data
Manipulation, Data Merge), keeps the MCP tool count inside provider-side
caps, and fixes a data-corrupting misread of slit-smeared NXcanSAS files.
Saved-file compatibility is unchanged; files written by 1.0.x and 1.1.0 load
as before.

### Added

- Data Manipulation and Data Merge are now reachable from scripts and AI
  agents. A new `pyirena.api.data_ops` group adds `average_data`,
  `subtract_data`, `divide_data`, `scale_data`, `trim_data`, `rebin_data`,
  `merge_datasets` and the read-only `match_merge_files` pairing helper,
  exposed over MCP as the dispatcher's `data` category (again no new
  top-level MCP tools — the count stays at 26). Previously an agent asked
  to average or subtract data had no tool for it: only the two read-only
  provenance readers existed, and those return `{"found": false}` on a raw
  file, so the agent would retry and then sweep the whole tool list.
  Output naming is unchanged from the GUI and batch layers — a sibling
  `_manip` / `_merged` folder plus the per-operation filename suffix
  (`_avg`, `_sub`, `_div`, `_scaled`, `_trimmed`, `_rebinned`, `_merged`).
  These wrap `core` + `io` directly rather than `pyirena.batch`, which
  attaches a stdout log handler that would corrupt MCP's stdio transport
  and returns a bare `None` on every failure. The api layer adds guards
  core does not have: mismatched slit smearing is refused for averaging
  (not only for subtract/divide), an empty trim window is an error rather
  than a silent zero-length result, `auto_scale` without both Q bounds is
  rejected instead of silently ignored, swapped merge inputs are caught,
  and every call reports `n_points_in` / `n_points_written` /
  `n_dropped_nonpositive` so an over-subtraction is visible.

- Scattering Contrast is now reachable from scripts and AI agents. A new
  stateless `pyirena.api.calculators` group wraps
  `pyirena/core/scattering_contrast.py`: `calc_contrast` (X-ray and neutron
  contrast between two compounds from formulas + densities, optionally
  anomalous at a given energy), `calc_compound` (one material's SLDs),
  `calc_contrast_energy_scan` (contrast vs energy, for anomalous SAXS
  planning), `lookup_element`, and read-only access to the saved compound
  library (`list_compound_library`, `load_compound`). Previously the tool
  stopped at the core/io/gui layers, so `pyirena-mcp` — a pure wrapper over
  `pyirena.api` — could not see it and agents derived contrasts by hand.
  `calc_contrast` returns (Δρ)² in 10²⁰ cm⁻⁴, the same units the Sizes and
  Modeling `contrast` parameter expects, so results feed straight into a fit.
- `pyirena-mcp` exposes these as a sixth dispatcher category,
  `calculators`, alongside the five fitting categories. The dispatcher
  (`pyirena/mcp/dispatch.py`) now serves several schema registries rather
  than only `pyirena.api.control`, so the group adds **no** top-level MCP
  tools — the registered count stays at 26, and future calculators are free.
- New `contrast` extra (`periodictable`, `xraydb`), referenced from `gui`,
  `mcp` and `all`. `pip install pyirena[mcp]` now gets working calculators
  without pulling in Qt; previously these two packages were reachable only
  through the `gui` extra. `pyirena-doctor` reports them against the new
  extra.

### Changed

- `pyirena-mcp` collapsed ~90 `pyirena_ctrl_*` control tools (Sizes, Simple
  Fits, Modeling, WAXS Peak Fit, and most of Unified Fit) into a fixed
  4-tool dispatcher (`pyirena_list_categories`, `pyirena_list_tools`,
  `pyirena_describe_tool`, `pyirena_call`), reusing the existing
  `pyirena.api.control.schemas.TOOL_SCHEMA_BY_NAME` registry
  (`pyirena/mcp/dispatch.py`). The server's registered tool count drops
  from ~110 to ~26. This was needed because a large combined MCP tool
  count from clients with several active servers can exceed provider-side
  caps on the number of tools in a single request (observed via a gateway
  proxy's 128-tool limit). Session-lifecycle tools (`pyirena_ctrl_
  open_dataset`, `list_open_sessions`, `close_session`,
  `get_session_summary`) are unchanged and still top-level. See
  `docs/ai_tools_reference.md` for the new calling convention.

### Fixed

- **Slit-smeared data with no per-point Q resolution was read incorrectly,
  crashing or corrupting every manipulation.** NXcanSAS lets such data
  declare `Q@resolutions='dQl'` — the scalar slit length as the only
  resolution contribution — and `readGenericNXcanSAS` took the first
  `resolutions` token as the per-point resolution dataset, so `dQ` came
  back as a 0-d scalar. Every consumer that indexes `dQ` then raised
  `IndexError: invalid index to scalar variable` (trim, rebin, average,
  subtract, divide — in the GUI panels as well as batch), while `scale`
  quietly copied the scalar through and the saver wrote the slit length out
  as a 0-d `Qdev`, corrupting the file's resolution metadata in a way that
  read back as a scalar again next time. The file was standards-correct;
  the reader was not. Fixed at three levels: `readGenericNXcanSAS` never
  selects `dQl` as the per-point resolution and validates the shape of
  whatever it does select; `DataManipulation` and `DataMerge` treat a `dQ`
  that is not parallel to `Q` as absent; and `create_nxcansas_file` ignores
  a non-conforming `dq` with a warning instead of writing a malformed
  `Qdev`. Files already carrying a 0-d `Qdev` now read cleanly, and shed it
  the next time any pyirena operation rewrites them. No resolution
  information is lost — for slit-smeared data the resolution is the slit
  length, carried separately as `slit_length` / `dQl`.
- `pyirena.batch.average_data` did not pass `slit_length` to the saver, so
  averaging a slit-smeared series silently produced a pinhole file with no
  `dQl` — corrupting any later desmearing or smeared fit. `manipulate_data`
  already did this correctly.
- Windows: pyqtgraph could fail with `DLL load failed while importing QtCore`
  in an environment that carries both PySide6 and PyQt6. pyqtgraph tries
  PyQt6 *before* PySide6, so a half-installed PyQt6 broke it even though
  PySide6 loaded fine. `pyirena/gui/_qt.py` now pins `PYQTGRAPH_QT_LIB` to
  the binding pyIrena actually imported.
- `pyirena-doctor` reported a broken PyQt6 as `ok (version unknown)` — it
  only imported the (nearly empty) top-level package. It now imports
  `<binding>.QtCore`, warns when both bindings are installed, and no longer
  blames the Visual C++ redistributable for what is a mixed-bindings
  collision.
- Declared `six` as a core runtime dependency. PyIrena's public HDF5 reader
  uses it for metadata handling, so clean installations can now import the
  scattering-data API without an undeclared dependency.

## [1.1.0] - 2026-09-08

First stable release of the 1.1 line. The code is identical to `1.1.0b12`;
this entry summarises what 1.1.0 brings over **1.0.1**. Per-change detail,
including every fix, lives in the `1.1.0b1` – `1.1.0b12` entries below.

Saved-file compatibility is preserved: NXcanSAS result files written by 1.0.x
load unchanged, and `from_dict()` supplies a default for every field added
during the 1.1 cycle.

### Highlights

- **Slit smearing across all fitting tools** (b1). Unified Fit, Sizes,
  Modeling, Simple Fits and WAXS Peak Fit can fit slit-smeared USAXS/Matilda
  data directly, with the smearing geometry carried through result files and
  merge provenance.
- **Fits are substantially faster, with the same numbers.** Analytic Jacobians
  replaced finite differences in the four gradient-based tools — 1.7–2.1× on
  Unified Fit, 1.4–2.2× on Modeling, up to 2× on Simple Fits, ~1.8× on large
  WAXS fits (b11) — on top of a ~3× vectorisation of the Modeling hot path
  (b9) and parallel Monte-Carlo uncertainty (b4). An exact gradient also fixes
  fits finite differences could not do at all, such as a Debye chain over a
  USAXS Q range.
- **pyIrena is agent-drivable.** `pyirena/api/control/` exposes interactive
  fitting sessions for all five fitting tools, wrapped by an MCP server
  (b5–b7), with the control/MCP write surface confined to `PYIRENA_DATA_ROOT`
  (b2).
- **A validation suite with exactly known answers** (`validationData/`, b10):
  synthetic data generated from known parameters, refitted end-to-end into
  `VALIDATION_RESULTS.md`, with **Igor Pro Irena results tabulated alongside**
  for 98 of the quantities. Current status: **195 of 195 scored comparisons
  within tolerance**; median deviation from truth 0.185 % for pyIrena versus
  0.308 % for Igor Irena, and 0.040 % between the two packages.
- **A uniform UX contract across every panel** (b7): clipboard copy, column
  sorting and CSV export on every table; graph copy/PNG/SVG/CSV export
  everywhere; "Copy results" and "Save report…" on the fit panels; regex file
  filters; shared filename sorting; drag-and-drop file opening; windows that
  reopen where you left them.
- **Readable on every desktop** (b10): pyIrena ships its own light theme, so
  controls no longer become unreadable under a dark OS appearance.
- **Core model objects serialise themselves** (b7). `to_dict`/`from_dict` on
  Unified Fit, Sizes, Modeling, Simple Fits and WAXS Peak Fit make panel
  state, batch configs and HDF5 contents one shape rather than three.
- **A stable, Qt-independent scattering I/O boundary** for companion tools
  (b12): `discover_scattering()` / `load_scattering()` plus the minimal
  `pyirena[qtplot]` extra.
- **Tested on Linux, macOS and Windows** (b10), with Windows-specific
  encoding, path-separator and BOM bugs fixed.
- **Installation troubleshooting**: `pyirena-doctor` diagnoses wrong-environment
  and missing-extra installs instead of reporting "GUI dependencies not
  installed" (b4).

### Changed (compatibility notes since 1.0.1)

- **Minimum Python is now 3.10** (was 3.9); tested on 3.10, 3.11 and 3.13.
- **NumPy floor raised to ≥ 2.0**, matching the `numpy.trapezoid` calls the
  core already made.
- **`pyirena[mcp]` pins `mcp<2`** — pyIrena has not been migrated to the
  mcp 2.x API.
- **The Simple Fits model formerly misspelled "Treubner-Strey" is now
  "Teubner-Strey"**; old result files still load.


## [1.1.0b12] - 2026-09-04

### Added

- Added a stable, Qt-independent scattering I/O boundary for companion tools:
  `ScatteringLocation`, `ScatteringRecord`, `discover_scattering()`, and
  `load_scattering()`. Discovery includes all NXcanSAS entries, slit-smeared
  variants, conventional simple-HDF5 Q/I groups, and read-only text imports.
- Exposed `create_h5xp()` and `write_iq_data()` through `pyirena.io` for
  supported Igor data export without importing an implementation module.
- Added the minimal `pyirena[qtplot]` extra containing only PySide6 and
  PyQtGraph for plotting companion applications such as Bernardyn.

### Fixed

- Copied HDF5 dataset attributes before closing their source file, so units and
  metadata returned from `readGenericNXcanSAS()` remain usable by callers.

## [1.1.0b11] - 2026-09-04

### Changed

- **The four gradient-based fitting tools now use analytic Jacobians.** Unified
  Fit, WAXS Peak Fit, Simple Fits and Modeling hand
  `scipy.optimize.least_squares` / `curve_fit` a closed-form Jacobian instead of
  letting it approximate one by finite differences. The finite-difference path
  spent `N_params + 1` model evaluations per iteration purely probing gradients;
  on a two-level Unified fit that is 418 of 478 model evaluations (87 %), which
  the analytic path removes outright — 60 evaluations for the same
  χ² = 3.80967e4. Wall-clock gain is smaller than the evaluation-count gain,
  because scipy's own trust-region linear algebra is unchanged: measured
  **1.7–2.1× on Unified Fit**, **1.4–2.2× on Modeling** with unified-level or
  diffraction-peak populations, **1.0–2.0× on Simple Fits** depending on model,
  and **~1.8× on large many-peak WAXS Peak Fit** (see the tolerance note
  below).

  Each tool keeps the analytic path on by default and falls back to finite
  differences automatically — both for sub-models where a closed form is
  impractical (LogNormal WAXS peaks; the size-distribution shape parameters in
  Modeling, whose radius grid comes from a numerical CDF inversion) and for any
  unexpected failure, so a fit can never fail because of the Jacobian. Modeling
  is a hybrid: closed-form columns for unified-level, diffraction-peak and
  background parameters, finite differences for the rest, assembled into one
  matrix. The toggle is an implementation detail and is not serialised. Size
  Distribution is unaffected — it solves a regularised linear inverse problem
  and already uses exact gradients.

  Every derivative is verified against high-accuracy central differences, and
  the full `validationData/` suite refits identically: **195/195 checks still
  PASS with no status change**. Two caveats on "results are unchanged":
  Debye-Bueche's `Prefactor` and `Eta` shift by a few percent because only their
  product `Prefactor·Eta²` is determined by the data (that product is conserved
  to 7 significant figures, and `CorrLength` is unchanged); and a Modeling fit
  containing a size-distribution population can land in a different local
  minimum, because an exact gradient traverses a multimodal landscape by a
  different route — neither path is reliably better.

  An exact gradient also fixes fits that finite differences could not do at all.
  A Debye polymer chain fitted over a USAXS range (q from 1e-4 Å⁻¹) previously
  stalled at its starting Rg — the forward model's small-`q²Rg²` cancellation
  noise swamps scipy's default `sqrt(eps)` difference step, so the gradient was
  pure noise. It now converges: Rg = 10.05 against a true 10.0, reduced
  χ² = 1.01 instead of 205.

- **WAXS Peak Fit convergence tolerances stay at 1e-5 — a deliberate decision.**
  The analytic-Jacobian work initially tightened `ftol`/`xtol`/`gtol` to 1e-8 on
  the grounds that exact gradients had made iterations cheap. That is reverted.
  WAXS data with real counting statistics does not support convergence criteria
  far below its own uncertainties — 1e-8 is well past the point where the fit is
  describing noise rather than structure — and Igor Irena has always fitted
  these peaks with comparably loose settings without trouble. Keeping 1e-5 is
  the scientifically honest setting, not a performance compromise.

  Tightening also turned out to be actively unsafe at scale, because tolerance
  and iteration budget are coupled and only one was changed. With
  `maxfev = 10_000` unchanged, a large many-peak fit at 1e-8 exhausts its
  evaluation budget before meeting the criterion; `curve_fit` then raises and
  the handler returns the user's **starting** parameters with
  `success = False`. Measured on 15 Gaussians / 4000 points / 47 free
  parameters: 1e-5 converges in 27 s, while 1e-8 spent 268 s and then failed
  outright. The comment in `fit()` records this so the tolerances are not
  tightened again without also raising `maxfev`.

  With tolerances equal on both paths, the analytic Jacobian's benefit in WAXS
  is a clean speed-up on the same answer: the 15-peak fit above takes 28.7 s
  against 52.7 s on finite differences, and a 20-Gaussian / 8000-point fit
  takes 23.4 s against 61.2 s — both converging to the same reduced χ² as the
  finite-difference path (459.55 on the 20-peak fit, matching to five
  significant figures).

### Fixed

- **`ruff check pyirena` failed CI.** Five lint errors had accumulated in the
  GUI layer as fallout from the b10 theme work: four unsorted import blocks
  (`data_selector/panel.py`, `modeling_panel.py`, `saxs_morph_panel.py`,
  `unified_fit.py`, all from `pyirena.gui.theme` imports being appended rather
  than merged in order) and one unused import (`READONLY_FIELD_CSS` in
  `simple_fits_panel.py`). All are import-ordering only, with no change in
  behaviour. Verified clean under both ruff 0.15 and 0.16 — the workflow
  installs ruff unpinned, so it picks up whatever is current.

## [1.1.0b10] - 2026-09-04

Usability and correctness release, driven by what users hit in practice.

The largest fix is that pyIrena was unreadable for anyone whose operating
system is set to a dark colour scheme: it now ships its own theme instead of
inheriting the desktop's. The fit Q range can be typed again, as in Irena, with
one identical control in Simple Fits, Modeling and Unified Fit. Two parameter
controls that invited meaningless fits — Modeling's Contrast *and* Scale both
fittable, Simple Fits' bounds on a Contrast the Invariant never fits — are
gone.

Underneath, CI now runs the test suite on macOS (arm64) and Windows as well as
Linux, which immediately turned up four platform-specific defects (three in the
tests, one real and shipping), and a new `validationData/` set of 27 synthetic
datasets with exactly known parameters lets pyIrena's mathematics be checked
independently — and compared, quantity by quantity, against Igor Pro Irena.

### Added

- **`pyirena/gui/theme.py` — pyIrena now ships its own light theme.**
  `apply_theme(app)` installs the Fusion style, an explicit `QPalette` and a
  baseline stylesheet on the `QApplication`, so every panel renders the same
  on every platform whatever the desktop's light/dark setting (see *Fixed*
  below for what this cures). It also exports the semantic colour tokens and
  the `accent_button_css` / `chip_button_css` / `soft_button_css` /
  `readonly_field_css` / `status_css` helpers panels should use instead of
  hardcoding hex values — every helper emits a background **and** a text
  colour. `PYIRENA_NATIVE_THEME=1` falls back to the platform style.
- **`pyirena/gui/q_range_ui.py` — one editable "Q range for fit" control,
  shared by every tool.** `QRangeFields` restores Irena's behaviour of
  *typing* the fit limits as well as dragging the graph cursors, and is now
  embedded in Simple Fits, Modeling and Unified Fit so the three cannot drift
  apart. Typed values are validated (positive, distinct), swapped when entered
  the wrong way round, clamped to the loaded data's Q range, and then pushed
  to the cursors, which remain the single source of truth.
- `pyirena/tests/test_gui_theme_contract.py`, `test_gui_q_range_fields.py`
  and `test_gui_fit_flag_rules.py` — regression tests for all of the above.
  The theme contract fails the build if any new inline stylesheet sets a
  background without a text colour.

- **`validationData/` — synthetic data with exactly known parameters, for
  validating pyIrena and for comparing it with Igor Pro Irena.** 27 datasets
  covering Size Distribution, Unified Fit (including slit smearing), Modeling
  (size distributions, Unified levels, diffraction peaks, hard-sphere structure
  factor, mass and surface fractals, Guinier-Porod), Simple Fits, WAXS Peak Fit,
  Data Merge and Data Manipulation. Each is written as a 3-column ASCII file
  with the ground truth in its header, a noise-free `_ideal.dat` companion, and
  an NXcanSAS HDF5 file carrying the exact curve and a JSON of the generating
  parameters under `entry/ground_truth/`.

  The intensities are computed by `validationData/_models.py`, which implements
  every model from the published literature and **does not import pyIrena**, so
  recovering the parameters tests pyIrena's mathematics rather than its
  self-consistency. `generate_validation_data.py` regenerates the files
  deterministically (per-dataset seed derived from the dataset name) and writes
  the `README.md` manifest and `ground_truth.json`.
  `run_validation_report.py` fits every file and writes
  `VALIDATION_RESULTS.md` / `.csv`, with empty Irena columns for a
  side-by-side comparison against the Igor package.
- `pyirena/tests/test_validation_data.py` — asserts that pyIrena's forward
  models agree with the independent implementations to machine precision, that
  every generated file loads, and that a fast subset of the datasets recovers
  its generating parameters.
- `pyirena/tests/test_modeling_structure_factor.py` — regression tests for the
  structure-factor fitting bug below.
- **Igor Pro Irena results are now part of the validation report.**
  `validationData/irena_values.csv` holds the values obtained with the Igor
  package, keyed by dataset and quantity, and `run_validation_report.py` reads
  it to fill the `Irena` and `Irena dev %` columns, compute the agreement
  statistics, and append the commentary in `irena_notes.md`. Because those
  numbers are data in the repository rather than text inside a document,
  regenerating the report never loses them. Over the 98 quantities both
  packages currently report, the median deviation from the known truth is
  0.19 % for pyIrena and 0.31 % for Irena, and the median difference between
  the two packages is 0.04 %.
- `validationData/fill_irena_deviations.py --export-csv` writes a hand-edited
  table's Irena column back into `irena_values.csv`.
- `validationData/md_to_docx.py` renders a results table as a landscape Word
  document (real tables, built-in heading styles) for a manuscript draft.

### Fixed

- **Controls were unreadable when the operating system was set to a dark
  colour scheme.** Reported from a beamline user's machine: the Modeling
  panel's "Fit B/P btwn cursors" and "Fit Flat btwn cursors" buttons appeared
  as blank whitish boxes the user never realised were buttons, and the
  *Population type* / *Distribution* pull-downs could not be read. The cause
  was structural rather than local — several hundred inline stylesheets set a
  `background-color` written for a light scheme without naming a text colour,
  so Qt took the text colour from the *system* palette and painted near-white
  on near-white; controls with no inline style at all were left entirely to
  the platform's dark rendering. Rather than chase every OS × theme
  combination, pyIrena now applies its own palette at startup
  (`pyirena.gui.theme.apply_theme`, wired into all eight GUI entry points),
  which also matches the plots — they are drawn on a hard white background
  throughout. The stylesheets that set a background with no text colour have
  been converted to theme helpers, and a test now blocks new ones.
- **Modeling → size-distribution populations let *Contrast* and *Scale* be
  fitted at the same time.** The two enter the model only as their product, so
  freeing both leaves the least-squares problem with a flat direction: the
  solver wanders and the covariance matrix is singular, making the reported
  uncertainties meaningless. Checking either "Fit" box now clears the other
  (last one ticked wins); holding both fixed is still allowed, and a setup
  loaded with both flags set is normalised to fitting *Scale*.
- **Simple Fits → Invariant showed lo/hi limit fields for *Contrast*.** The
  Invariant is a direct calculation with no least-squares step, so its
  Contrast is never fitted and the bounds did nothing but prompt users to ask
  what they were for. Bound fields (and the lo/hi column headers) now follow
  the "Fit?" box: they are shown only for parameters that can actually be
  fitted, so the background `B`, `P` and flat terms keep theirs.

- **`pyirena-mcp` gave the wrong advice when mcp 2.x was installed.** The
  import guard in `pyirena/mcp/server.py` caught every `ImportError` and
  answered with "install with: pip install pyirena[mcp]". mcp 2.0 replaced
  `mcp.server.fastmcp` with a stub that raises `ModuleNotFoundError` — an
  `ImportError` subclass — so users who already had mcp installed, just the
  wrong major version, were told to install a package they already had, and
  the SDK's own migration hint was swallowed. The guard now reports the
  installed mcp version and the actual fix (`pip install 'mcp>=1.0.0,<2.0'`,
  or upgrade pyirena, which has pinned `mcp<2` since 1.1.0b7). Reached only
  by installs that predate that pin or that upgrade `mcp` by hand — the extra
  itself is unchanged.

- **Modeling: structure-factor parameters were never actually fitted.** The
  hard-sphere radius and volume fraction (and the Interferences `eta`/`pack`)
  were packed into the fit vector under the key group `'sf'`, which the
  *surface fractal* population already used for its own attributes.
  `_unpack_params` matched the surface-fractal branch first, so each optimiser
  step wrote those values onto the population as stray attributes instead of
  into `pop.sf_params`. The model never saw them change: they contributed
  nothing to chi-squared and `fit()` returned them at exactly their starting
  values, with no warning. Structure-factor parameters now use their own key
  group `'sfp'`. Found while building `validationData/`; on the hard-sphere
  validation dataset the fit went from reduced chi-squared 397 (all four
  structure-factor and distribution parameters wrong by 8-40 %) to 1.15 with
  every parameter within 0.2 % of truth.

- **A UTF-8 BOM silently dropped the first data point of a text file.** This is
  not Windows-specific — it affected every platform. `readTextFile` opened the
  file with the platform default encoding, so a byte-order mark from a Windows
  editor arrived as a `\ufeff` glued onto the first Q value. That failed the
  `float()` probe used to find where the header ends, so the line was
  classified as another header row and skipped: a four-point file loaded as
  three points, with no warning. The file is now read as `utf-8-sig`, which
  consumes the BOM.
- **Text data files whose header was not UTF-8 failed to load on Windows.**
  Same root cause from the other direction: an older instrument header carrying
  a cp1252/ISO-8859-1 `Å` or degree sign is not valid UTF-8, and the platform
  default on Windows is cp1252, so the same file loaded on Linux and raised
  `UnicodeDecodeError` on Windows. `readTextFile` now tries UTF-8 and falls
  back to latin-1, which cannot fail — only header text is affected either way,
  since the numeric columns are ASCII in all of these encodings. The fix had to
  cover two reads, not one: `np.loadtxt` defaults to `encoding=None`, meaning
  the platform default, so it would have raised on the second pass over a file
  the first pass had just recovered. Both now work from a single decoded read.
- **Dropped files arrived with the wrong path separators on Windows.**
  `paths_from_mime` returned whatever Qt handed it, and `QUrl.toLocalFile()`
  gives `C:/Users/...` with forward slashes. The plain-text branch was worse: it
  stripped seven characters off `file://` unconditionally, turning Explorer's
  `file:///C:/Users/x` into `/C:/Users/x`, which is not a path at all. A dropped
  file therefore compared unequal to the same file found by a folder scan.
  Real file URLs now go through `urllib.request.url2pathname` (which knows
  `/C:/x` means `C:\x`, and un-escapes `%20`), the malformed `file://C:\x`
  spelling that some applications send is taken literally, and every result is
  normalised to native separators.
- **`export_fit_results` crashed on Windows.** It writes `Å` and `cm⁻¹` into a
  plain text file without specifying an encoding, so it raised
  `UnicodeEncodeError` under cp1252. It has no test, which is why CI did not
  flag it; found by inspection while fixing the above.

### Changed

- **Tests run on three operating systems.** `test` became a deliberately sparse
  matrix rather than the full cartesian product: Linux sweeps Python
  3.10/3.11/3.13, and macOS-arm64 and Windows each get 3.12. Version bugs need
  the Python sweep; platform bugs need the platform, and the extra six
  combinations of a full matrix buy almost nothing. `test-gui` runs on all
  three under `QT_QPA_PLATFORM=offscreen`, with the `apt-get` step gated to
  Linux. Both jobs carry a 45-minute timeout.
- **Three test-only Windows failures fixed.** Six `Path.read_text()` calls
  reading UTF-8 content — a source file, and `.itx` exports containing `cm⁻¹` —
  decoded as cp1252 and raised; the ITX *writer* was already correct. Four more
  in `test_report_buttons` were one `χ²` away from the same failure and got the
  same treatment. Separately,
  `test_run_fit_walks_to_distant_optimum_by_default` called
  `add_unified_level()` on top of the level `select_model()` already creates,
  leaving a second, entirely default level free in the fit — a duplicate power
  law the data cannot distinguish from the first, whose G and B drift onto
  their `1e-10`/`1e-20` lower bounds. Whether they land *on* a bound or just
  above it is numerical noise that differs by platform, which is why only
  Windows reported them as pinned. The spurious level is gone and the
  one-level assumption is now asserted rather than assumed.

## [1.1.0b9] - 2026-08-21

Performance release: Modeling fits run about three times faster with unchanged
results. Also fixes a class of silently wrong Modeling fit, in which a
population that could not be evaluated was dropped from the model without
failing the fit.

### Fixed

- **Modeling: a population that could not be evaluated was silently dropped,
  and the fit reported success without it.** `total_intensity` caught every
  per-population exception, issued a `RuntimeWarning`, and left that population
  out of the sum. During a fit that happens identically at every trial, so the
  optimiser converged happily on the remaining terms and returned a result
  whose reduced chi-squared belonged to a different model than the one asked
  for — observed for real at reduced chi-squared 62 where the intact model
  gives 0.51. Fitting is now strict: `fit()` evaluates the model once at the
  starting parameters and raises `PopulationEvaluationError` if it cannot,
  and a population that fails only at some trial point makes that trial
  maximally bad (so the optimiser walks away from it) and is counted in the
  fit warnings instead of vanishing. Display paths are unchanged — they still
  warn and skip, so a half-typed parameter cannot take a GUI panel down.
- **Modeling: the core-shell G matrix lost precision in the Guinier regime.**
  Introduced by the vectorisation below and caught before release. Factoring
  the r³ out of Δρ·V(r)·f_sph(qr) leaves `sin(x) − x·cos(x)`, which cancels
  catastrophically as x → 0: ~5 significant digits by qr = 1e-5 and 32 % error
  by qr = 1e-7, a regime small particles at USAXS Q genuinely reach. The
  vectorised builders now switch to the exact Taylor expansion below the same
  qr = 1e-3 threshold `_sphere_amplitude` uses, restoring full precision (the
  branch is skipped entirely, at no cost, when no element is small).
- **MCP: every image tool failed to return its picture.** `pyirena_plot_iq`,
  `pyirena_plot_parameter_trend` and all eight `pyirena_ctrl_*_image` tools
  rendered and saved their PNG, then died on the way back to the client with
  `Unable to serialize unknown type: ... fastmcp.utilities.types.Image`.
  Cause: FastMCP ≥ 1.10 derives a *structured output* JSON schema from a
  tool's return annotation and serialises the return value against it, and
  the `Image` object is not JSON-serialisable — so the annotation
  `-> list[Any]` silently opted every image tool into a code path that could
  never succeed. Images belong in the unstructured content array; image tools
  are now registered through `_image_tool()`, which disables structured
  output (and falls back to the plain decorator on mcp < 1.10, where the
  feature does not exist). Claude Desktop / claude.ai reported this as "the
  plot tool has a serialization bug but it did save the PNG to disk".

### Added

- **MCP: image tools now report the PNG's path as well as the image.** Each
  returns a text block (`"<label>\nPNG saved to: /abs/path.png"`) followed by
  the inline `image/png` content block. Previously the control-API image
  tools returned base64 only, so a client that does not render inline images
  — AnythingLLM in some modes, plain agent loops — had no way to reach the
  plot and told users no file existed. The control API dicts gained a
  matching `image_path` key alongside `image_base64`.
- **`PYIRENA_PLOT_CACHE` now also directs control-API fit images.** It
  previously only affected `plot_iq` / `plot_parameter_trend`; fit images
  were hardwired to `<tempdir>/pyirena-ctrl` (still the default). Point it at
  a browsable folder when the user will want to open the PNGs themselves.

### Changed

- **Modeling fits are ~3x faster, with identical results.** A user-supplied
  core-shell model (1406 Q-points, 199 radius bins, 10 free parameters) went
  from 50 s to 16 s for a global fit and 39 s to 12 s for 50 Monte-Carlo
  passes, on the same 18-core machine. Every fitted parameter and every MC
  uncertainty is unchanged; the full test suite is unchanged. Four
  independent causes, all in the per-iteration hot path:
  - `schulz_zimm_cdf` and `gauss_cdf` called `scipy.stats.gamma.cdf` /
    `norm.cdf`, whose `rv_continuous` wrapper costs ~14 µs per *scalar* call.
    `generate_radius_grid` makes a few hundred of those per fit iteration
    while walking the CDF out to the distribution tails. They now call
    `scipy.special.gammainc` / `ndtr` — the functions scipy itself dispatches
    to — for bit-identical results at ~1/33 the cost.
  - `total_intensity` rebuilt each population's radius grid a second time
    after `calculate_pop_intensity` had already built it. The grid is now
    returned by the same call, and memoised on the distribution parameters
    that define it, so a Jacobian step that leaves them alone reuses it.
  - The core-shell sphere G matrix (all three of `cs_sphere_by_core`,
    `_by_shell` and `_by_total`) was assembled with a Python loop over radius
    bins. It is now one vectorised expression; where the shell thickness is
    constant across bins, half the sin/cos work is recovered by angle
    addition.
  - Each population's I(Q) is memoised during a fit on the full set of
    parameters it depends on, so a step in the background or in another
    population skips it entirely.
- **The remaining two per-bin loops are vectorised too**, on the same identity,
  through a shared `_shell_step_amplitude` helper: the core-shell-shell sphere
  over both axes at once, and the core-shell spheroid over its 50
  Gauss-Legendre orientations rather than its (typically 200+) radius bins, so
  each iteration is one full Q x bin evaluation and there are far fewer of
  them. Both are ~1.8x faster and agree with the loops they replace to 4e-14
  relative-to-peak. This is what a slow core-shell-shell or core-shell-spheroid
  fit was waiting on; the spheroid is still much the most expensive form factor
  because of the orientational average.
- **The fit-time G-matrix cache now keys on the Q grid as well.** It keyed
  only on the radius grid and form-factor parameters, which is why
  `total_intensity_ideal` had to avoid it: with slit smearing on, a fit
  evaluates the model on both the data grid and the smearer's extended grid.
  Mismatched lengths raised; two same-length grids would have silently reused
  the wrong matrix.
- **Documented where parallel fitting stops paying off** (`docs/modeling_gui.md`).
  Both the global-fit and MC-uncertainty `cores` settings flatten out around
  8–10 workers — model evaluation is bound by memory bandwidth over the G
  matrix, not by CPU — so values above ~10 cost resources without saving time.
- **PNG rendering for the control API lives in one place**,
  `pyirena/api/control/_images.py` (`render_png`, `image_cache_dir`),
  replacing five near-identical private copies in `unified_fit.py`,
  `sizes.py`, `simple_fits.py`, `modeling.py` and `waxs_peakfit.py`.

## [1.1.0b8] - 2026-08-13

### Fixed

- **Unified Fit: "press Fit repeatedly" caused by the moving limits window.**
  The panel keeps each parameter's fit limits centred on its current value
  (B: value×0.2 … ×5; see `fix_limits`). When the optimum lies far outside
  that window — changing P by ~1 moves the matching B by orders of magnitude
  in the USAXS range — a single bounded fit converged correctly *within its
  box* but ended with B pinned at a limit, and each further Fit press only
  moved B another factor of 5 (this was never a tolerance, restart-loop, or
  step-size problem). The Fit button now uses
  `UnifiedFitModel.fit_with_limit_walking()`: while a fitted parameter ends
  pinned at a panel auto-limit, the limits are recentred on the fitted values
  and the fit rerun (up to 4 walks), so one press reaches the interior
  optimum. The auto-limits policy itself now lives once, in
  `panel_auto_limits()` (core), used by both the panel and the walker. Batch
  fits with explicit config limits are unchanged — those limits are treated
  as deliberate constraints. The agent-control `run_fit` uses the same
  walking by default (`walk_limits=True`, opt out with False) and now
  returns `pinned_parameters` and `warnings` so a bound-stopped fit is
  visible instead of silently wrong.
- **Modeling & Unified Fit: micro-stepping local fits (`diff_step=1e-3`).**
  `least_squares` now uses a finite-difference Jacobian step of 0.1 % of each
  parameter's value — the scipy analogue of Igor's per-parameter epsilon,
  which Igor Irena needed for the same reason. With scipy's default step
  (√eps ≈ 1.5e-8 relative), the locally exact Jacobian made TRF advance in
  micro-steps on stiff, strongly correlated surfaces (a mean size of 5×10⁴
  fitted alongside peak widths of 4×10⁻³; B and P in the USAXS power-law
  region), exhausting the ~2400-evaluation budget every round without meeting
  any tolerance. With the 0.1 % secant step the same fits converge in ~30–90
  evaluations to an equal or better χ² (measured 20–35× fewer evaluations on
  two user datasets; a pathological 10-minute fit now finishes in ~10 s).
  The Unified Fit restart loop also gets the relative (1e-4·χ²) stop
  threshold described below.
- **Modeling: runaway 10-minute fits on misspecified models.** When a model
  structurally could not reach the data (e.g. a strong low-Q upturn with
  `scale` pinned at its limit), every local-fit round exhausted its evaluation
  budget in a nearly flat χ² valley and the internal restart loop ran all five
  rounds — χ² improvements of a few counts on χ² ~ 10⁶ passed the old
  `1e-8·χ²` restart test. The threshold is now `1e-4·χ²` (relative), which
  stops such fits after two rounds while leaving genuine "press Fit again"
  improvements (orders of magnitude larger) unaffected. Reproduced with
  `testData/bad1.h5`.

### Added

- **Modeling: post-fit diagnostics** on `ModelingResult.fit_warnings`, shown
  in the GUI status line, logged by `batch.fit_modeling`, and returned as
  `warnings` by the agent-control `modeling_run_fit`. Warns when a fitted
  parameter ends pinned at a fit limit, when the fit stopped at its evaluation
  budget without converging, when a lognormal `sdeviation` exceeds 3
  (unphysically broad — usually mimicking a power law), and when reduced χ²
  is above 10³ (model cannot reach the data).

## [1.1.0b7] - 2026-08-10

A consolidation release, implementing the feature-parity review in issue #13.
The theme is that behaviour a user thinks of as belonging to "a table", "a
graph" or "a file browser" is now implemented once and available everywhere,
rather than per panel: tables copy and sort, graphs export the same five ways,
browsers accept dropped files, windows reopen where you left them, and all five
fitting tools write Markdown reports and can be driven by an agent.  Nine
duplicated implementations were removed along the way, three of which had
already drifted apart.  See `PLAN.md` for the full disposition, including what
was deliberately *not* done.

### Added

- **File browsers share their remaining logic** (feature parity review item
  U4, issue #13 — scoped down deliberately, see below).
  - The Data Selector was the last browser keeping its own extension lists and
    its own `os.listdir` loop; it now uses `core.file_types`, so all four
    browsers answer the awkward questions the same way (skip sub-directories,
    match case-insensitively, treat an unreadable folder as empty rather than
    raising — the Data Selector used to show an error message instead).
    New `files_with_extensions()` serves a browser whose dropdown is not
    `FILE_TYPES`; `files_in_folder()` now delegates to it, so there is one
    listing implementation.
  - The post-drop "switch folder, select what was dropped" step, written three
    times during the drag-and-drop work, is now `select_dropped_in_list()`.
  - `test_gui_browser_contract.py` grew four checks: every browser accepts
    drops, none walks a folder by hand, none hard-codes extensions, and the
    list browsers share the drop-selection step.
  - **A shared `FileBrowserWidget` was considered and deliberately not built.**
    After U1–U3 and the drag-and-drop work, what remains duplicated across the
    four browsers is widget assembly with no logic in it — and they differ in
    ways a common widget would have to be configured around regardless: the
    Data Explorer is a tree with lazy sub-folder expansion, Data Merge shows
    two linked instances, Data Manipulation adds a context menu, and the Data
    Selector alone offers text files and the convert-on-load path. The reason
    is recorded in `docs/developer_adding_features.md` so the question does not
    get re-opened from scratch.
- **Core model objects serialise themselves — `to_dict`/`from_dict`**
  (feature parity review item U6, issue #13).  Added to Unified Fit, Modeling
  and WAXS Peak Fit, joining Sizes and Simple Fits; the callers that used to
  build those dicts by hand now go through the model.
  - **Unified Fit.**  `UnifiedLevel`/`UnifiedFitModel` gained the pair, plus
    `UnifiedLevel.from_panel_params()` — the one place that translates the
    panel's historical vocabulary (`RgCutoff` → `RgCO`, `correlated` →
    `correlations`, `estimate_B` → `link_B`, `Rg_low`/`Rg_high` → `Rg_limits`),
    which is baked into saved setups and batch configs and so cannot be
    renamed.  It replaced **eight** hand-written conversions: six in the panel
    (graph, both fit branches, undo, both Monte-Carlo branches) and two in
    `batch/unified.py`.  The flags `with_limits` / `with_links` /
    `with_fit_flags` keep each call site's exact behaviour — notably the graph
    and undo paths, which must *not* enable `link_B`, since that recomputes B
    from G, Rg and P and would change the drawn curve.
  - **Modeling.**  A `_SerialisableDataclass` mixin walks
    `dataclasses.fields()`, so all six population types share one
    implementation and a new parameter is serialised the moment it is declared.
    `population_from_dict()` dispatches through a `POPULATION_CLASSES`
    registry; an unrecognised `pop_type` (a file from a newer pyIrena) loads as
    a size distribution with a warning instead of raising.  This removed three
    near-identical six-branch deserialisers — in `batch/modeling.py`, in
    `gui/modeling_panel.py`, and a fourth that was already dead — and the
    panel's hand-written serialiser, which was verified field-by-field to
    produce exactly the same dict for all six types before being deleted.
  - **WAXS Peak Fit.**  `WAXSPeakFitModel.to_dict`/`from_dict` cover background
    shape, background parameters and peaks; an unknown background shape falls
    back with a warning, and `to_dict` deep-copies so a caller cannot edit the
    live peak list by accident.
  - Two historical quirks were preserved on purpose rather than tidied away: a
    size-distribution population whose config or state omits `enabled` still
    loads *disabled* (batch and GUI both did this; every other population type
    defaults to enabled), and the panel's size-dist restore still falls back to
    the log-normal defaults for a missing `dist_params`.
- **SAXS Morph result files now carry the panel setup** (feature parity review
  item U10, issue #13).  `save_saxs_morph_results(..., setup_state=...)` embeds
  the `_pyirena_config` attribute the other five fitting tools already wrote,
  the panel gained a **Load Setup from File…** button, and batch runs embed
  their config section too — so a batch-produced result opens in the GUI with
  every control set.  The physics scalars were already stored; what was missing
  was the input mode, the cursor Q range and the background pre-fit windows.
  - The per-tool policy is now written down in
    `docs/HDF5_NxcanSAS_structure.md`: six tools embed the setup, Data Merge
    and Data Manipulation record **NXprocess provenance** instead (they run
    inside reduction pipelines driven by their own JSON, where a GUI session
    never existed), and Fractals stores every growth parameter as explicit
    datasets that `load_fractal_aggregate()` rebuilds.  A test fails the build
    if a tool is missing from that table.
- **One Qt import point at last** (feature parity review item U7, issue #13).
  The invariant said every Qt import goes through `pyirena/gui/_qt.py`; in
  practice there were three shims — `gui/_qt.py`, `gui/data_selector/_qt.py` and
  an inline one in `slit_smearing_ui.py` — plus 22 local
  `try: PySide6 / except: PyQt6` blocks scattered through ten modules.
  - `gui/data_selector/_qt.py` is **removed** and its five importers now use
    `pyirena.gui._qt`; every local block is gone; `QMimeData` was the only name
    the shim was missing.
  - Three of those blocks had a **stale `PyQt5` third branch** (`unified_fit`,
    `modeling_panel`, `ai_advisor`), which on a PyQt6-only install would have
    raised `ModuleNotFoundError` from inside a paint or a message box rather
    than falling back.
  - `pyirena/tests/test_gui_qt_contract.py` keeps it fixed: it fails the build
    on a direct binding import anywhere in the package (tests included), on a
    second `_qt.py` in a subpackage, on a name imported from the shim that it
    does not define, and on a name defined there but absent from `__all__`.
    It reads the source, so it runs on a machine with no Qt installed.
  - No behaviour change intended; the one visible edit is that Unified Fit's
    cursor paint code now uses the shared `Qt` enum instead of a local alias
    that shadowed it as `QtCore`.
- **Drag a file onto pyIrena to open it** (feature parity review item A6,
  issue #13).  New `pyirena/gui/file_drop.py`; wired into the Data Selector,
  every fitting panel (through the shared `DataFileLoaderRow`, so Unified Fit,
  Sizes, Simple Fits, Modeling, WAXS and SAXS Morph all gained it at once), the
  Data Explorer file tree, and the Data Merge and Data Manipulation file lists.
  - Dropping a **folder** offers the data files inside it, one level deep — a
    measurement directory can be dragged in whole.
  - The drag is **refused while it is still over the window** if nothing in it
    is openable, so the cursor answers before the user lets go.  Files pyIrena
    cannot read are dropped from the list rather than failing later.
  - Both drop payloads are read: Finder/Explorer send file URLs, some
    applications send plain text paths.
  - Text files still go through the clean-and-convert path, so a dropped
    `.dat` behaves exactly like one opened from the dialog.
  - Installed through an event filter, so no existing widget had to be
    subclassed; `collect_dropped_paths()` is pure and covered by 23 tests.
- **Windows reopen where you left them** (feature parity review item A9,
  issue #13).  New `pyirena/gui/window_state.py` saves size, position and
  splitter sizes for every pyIrena window — so the width you gave the left
  control panel survives a restart, not just the window frame.
  - **The failure mode this is really about is a changed display setup.**  A
    position saved on a monitor that is no longer attached would reopen the
    window somewhere it can be neither seen nor dragged back.  Saved geometry
    is checked against the screens that exist *now*: a window that would be
    unreachable is moved onto the nearest real screen and shrunk only if it no
    longer fits, and if it cannot be placed sensibly the tool falls back to its
    default size.  The whole policy is the pure function `resolve_geometry()`,
    tested against removed monitors, negative screen origins,
    larger-than-screen windows and a grid of off-screen positions.
  - **Per-tool reset, the Irena gesture:** hold **Shift** while clicking a
    tool's button and that tool forgets its position and opens centred at its
    default size, control-panel width included.  Because panels are built once
    and reused, `install_window_state()` records each window's coded default
    *before* applying anything saved, so the gesture works on the tenth launch
    as well as the first; a panel's separate graph window is reset with it.
    `pyirena/tests/test_window_state.py` reads the launcher source and fails
    the build if a new tool is wired up without it.
  - Pane widths are recorded and applied **at the first layout**, not in the
    constructor: a panel sets its splitter while that splitter still has no
    width, so anything read or written before Qt's first layout pass is a
    placeholder.  They are stored as *fractions*, since a reset re-centres the
    window at a different size than the splitter currently has.
  - Geometry is only ever applied to real windows (`is_top_level`).  Unified
    Fit's and WAXS's `…GraphWindow` classes are the right-hand *pane* of their
    panel, and setting a pane's geometry fought the layout — which surfaced as
    the control panel coming back much too wide after a reset.  Both are no
    longer registered, and the guard makes the same mistake harmless in future.
  - **Global escape hatch:** hold **Shift** while launching `pyirena-gui`, or
    set `PYIRENA_RESET_WINDOWS=1`, to discard every saved geometry and open all
    windows at their defaults.
  - Minimised and full-screen windows are not saved.
  - Geometry is stored in its own `window_geometry.json` next to the pyIrena
    state file, deliberately: each panel holds its own `StateManager` and
    `save()` rewrites the whole file from that copy, so geometry kept there was
    clobbered by whichever panel closed last.
  - `GEOMETRY_PERSISTENCE_ENABLED = False` in `window_state.py` disables the
    feature outright, and the placement tunables (minimum visible area,
    title-bar grab height, edge margin) are named constants at the top of the
    module for fine-tuning.
- **WAXS Peak Fit is now agent-drivable — U9 is complete** (feature parity
  review item U9, issue #13). `pyirena/api/control/waxs_peakfit.py` adds 18
  tools: background choice (adaptive SNIP and friends, or fitted polynomials),
  peak finding, add/remove/list peaks, per-peak shape and parameters with fit
  flags and bounds, the fit with its three weighting modes, results, an image
  and save to NXcanSAS — exposed over MCP as `pyirena_ctrl_waxs_*`.
  - **`find_waxs_peaks` is the entry point**: it runs pyIrena's peak detector
    over the fit Q range and creates peaks with position, amplitude and width
    already close, so an agent starts from the data rather than from guesses.
    `prominence_frac` trades spurious detections against missed shoulders.
  - Every peak reports its **integrated area** (derived from the fitted shape,
    with a propagated uncertainty) — usually the quantity a WAXS question is
    actually about.
  - The fit image draws each peak separately over the background, which is how
    a peak that has drifted onto its neighbour becomes visible.
  - The MCP surface grows from 101 to 119 tools. **All five fitting tools —
    Unified Fit, Sizes, Simple Fits, Modeling and WAXS Peak Fit — now have a
    control surface.**
- **Modeling is now agent-drivable** (feature parity review item U9, issue #13).
  `pyirena/api/control/modeling.py` adds 18 tools — population management (add,
  remove, enable, list), per-parameter value/fit/bounds, the non-numeric options
  (distribution, form factor, structure factor, peak type, correlations), the
  background, the Q range, the fit, results, a per-population fit image and save
  to NXcanSAS — exposed over MCP as `pyirena_ctrl_modeling_*`.
  - **One flat parameter namespace.** A population's parameters live in plain
    attributes and in three nested dicts; the surface flattens them to dotted
    names (`dist.mean_size`, `ff.sld_core`, `sf.eta`, `scale`) and lists only
    the ones active for the current distribution, form factor and structure
    factor — the same set the fitter packs. Switching to a core-shell form
    factor adds its SLD and thickness parameters with sensible defaults and
    removes `contrast`, whose role the SLDs take over.
  - The fit image draws **each population separately** alongside the total, so
    a population that has collapsed to nothing is visible at a glance.
  - The MCP surface grows from 83 to 101 tools.
  - Only WAXS Peak Fit remains without a control surface.
- **Simple Fits is now agent-drivable** (feature parity review item U9, issue
  #13). Interactive control sessions existed for Unified Fit and Size
  Distribution only, so an AI agent could read Simple Fits results but never
  produce them. `pyirena/api/control/simple_fits.py` adds 15 tools — model
  listing and selection, per-parameter value/bounds/fix/free, the complex
  background, the fit, results, a fit image, a linearization image, and save to
  NXcanSAS — exposed over MCP as `pyirena_ctrl_simple_*`. The session and
  Q-range tools are shared with the existing surfaces, so a conversation can
  open a dataset once and try Unified Fit, Sizes and Simple Fits on it.
  Modeling and WAXS Peak Fit remain to be wired.
  - The linearization tool returns the slope, intercept and R² alongside the
    image, which gives an agent a numeric handle on "is this model valid over
    this Q range?" rather than only a picture.
  - The MCP surface grows from 68 to 83 tools; the schema/callable/MCP parity
    tests and their locked counts are updated with it.
- **Data Merge gained the full sort dropdown** the other three file browsers
  have (feature parity review item U3, issue #13). It sorted silently by order
  number with no way to reorder a temperature or time series. Both dataset
  columns now offer all ten modes — filename, temperature, time, order number,
  pressure, each ascending and descending — defaulting to order number ↑ so
  the view opens exactly as before, and each column remembers its own choice
  between sessions (`data_merge` state schema 2).

- **"Copy results" and "Save report…" on the fit panels** (feature parity review
  item A5, issue #13). Igor Irena wrote every fit to the notebook; in pyIrena a
  fit panel's only exits were save-to-HDF5 (then tabulate in the Data Selector)
  or reading numbers off the widgets one at a time — while the api/control layer
  had `export_fit_report` for AI agents and not for people. **Unified Fit, Size
  Distribution, Simple Fits, Modeling and WAXS Peak Fit** now each have two
  buttons that put the current results on the clipboard, or into a `.md` file,
  as Markdown: parameters with their Monte-Carlo uncertainties, fit quality
  (including the robust metrics), the data summary and the setup. WAXS reports
  the peak rows on screen, so it works before a fit as well as after one.
- **Ctrl-click (⌘-click on macOS) "Save report…" saves the report *and* the
  graph**: a PNG of the panel's plots is written next to the `.md` with the
  same name and embedded in it as a figure, replacing the save-report,
  save-graph, find-both, insert-the-image sequence. The link is relative, so
  moving the pair together keeps the figure working, and the result renders in
  GitHub, VS Code, Jupyter, Obsidian and pandoc — `pandoc report.md -o
  report.docx` yields a Word document with the graph in place. The figure is
  the plots alone (the graphics layout is captured, not the window), so no tab
  bar or status line appears in it. A plain click still writes text only, and a
  graph that cannot be captured costs the figure, not the report.
- `pyirena.core.modeling.result_to_report_dict()` flattens a live
  `ModelingResult` into the saved-results dict shape, so the Modeling panel can
  report the fit it is holding without a save-and-reload round-trip.
  Populations are flattened with `dataclasses.asdict`, so a new population type
  or parameter reaches the report with no change to the converter.
- The text comes from **one builder shared by every consumer**
  (`pyirena/core/reporting.py`), so a value cannot be formatted one way in the
  panel and another way in the report: the panel buttons, the Data Selector's
  *Create Report*, and the MCP `export_fit_report` all render the same sections
  from the same dict shape (`load_<tool>_results()`, which is also what
  `pyirena.api.results` returns).

- **Copy any graph to the clipboard, and save it as PNG, SVG or CSV** (feature
  parity review items U2 / A3 / A4 / A8, issue #13). Every plot's right-click
  menu now offers the same five actions, from one shared implementation in
  `pyirena/gui/plot_export.py`:
  - **Copy graph to clipboard** — the graph as an image, ready to paste into
    PowerPoint, Word, email or an electronic notebook. This is Igor's
    Edit→Copy, which had no equivalent anywhere in pyIrena.
  - **Save graph as image…** — PNG (now the default), JPEG or SVG, selected by
    the file filter or the extension typed. JPEG compression visibly smears the
    thin lines and small text of a log-log SAS plot; it stays available for
    users who need it.
  - **Save whole window as image…** — every stacked panel (data + residuals +
    distribution) in one image, alongside the single-plot export.
  - **Save curve data as CSV…** — the plotted curves as text for Excel, Origin,
    Matlab or pandas: one `X`/`Y` column pair per curve, plus `dY` where
    uncertainties exist, padded when curves have different lengths. Previously
    the only text export was Igor `.itx`.
  - Curves the panel never labelled are exported too, named from the Y axis.
    Residual panels, the Simple Fits linearization, the Contrast (Δρ)² plot and
    the collected-values scatter all plot without a legend name, and every
    export used to refuse with "No named data curves found to export" while the
    curve was plainly visible. `ScatterPlotItem` and bare `PlotCurveItem`
    curves are collected as well — the linearization plot is built from those
    and could not be exported at all. Error-bar segments are still never
    mistaken for data.
  - Uncertainties now reach the export from panels that draw their own data
    scatter (Unified Fit including the Porod tab, Sizes, WAXS). Only
    `plot_iq_data` recorded them before, so a CSV or ITX from those panels
    silently lacked the `dY` column although error bars were on screen. Panels
    record them with the new `tag_curve_uncertainty()`.
  - **Save as Igor Pro ITX…** — now available on every plot rather than most of
    them, and the file reproduces how the curve looks in pyIrena: scatter data
    imports as markers (`mode=3, marker=19`), model curves as lines. Igor draws
    every imported wave as a line by default, so exported data points used to
    arrive as a zig-zag line indistinguishable from a model curve.
    Uncertainties import as Igor error bars rather than as an extra trace.
- **Export dialogs remember where you last saved**, falling back to the panel's
  data folder before anything has been exported, instead of defaulting to the
  home directory (five dialogs) or the process working directory (the HDF5
  Viewer's). Where the user last chose to save takes priority over the data
  folder — a panel that reset to its data folder every time looks like the
  memory is broken. The folder persists across restarts under a new `exports`
  section of the state file.
- `pyirena/tests/test_gui_plot_contract.py` — a source-level guard that fails
  the build if a module drives pyqtgraph's exporters directly, adds its own
  JPEG/PNG menu entry, or points a save dialog at `Path.home()`. The plot half
  of the standard UX contract is now written down in
  `docs/developer_adding_features.md`.

### Changed

- **Panel state methods follow one naming convention** (feature parity review
  item U5, issue #13). The same two operations had grown six names —
  `save_state` / `_save_state` / `load_state` / `_load_state` /
  `_restore_state` / `_get_current_state` — so reading one panel taught you
  nothing about the next and no shared helper could call them. Every panel now
  exposes public `save_state()` / `load_state()` with private
  `_collect_state()` / `_apply_state(state)`; embedded components driven by a
  parent (the Diffraction Lines tab inside WAXS) expose `collect_state()` /
  `apply_state()`. Pure rename, no behaviour change. `UnifiedFitPanel` keeps
  `get_current_state()` / `apply_state()` as public aliases because those names
  are documented as the `_pyirena_config` setup-state shape and agent scripts
  call them. WAXS Peak Fit gained the `load_state()` it never had (it applied
  saved state inline in `__init__`).
- **The form-factor parameter registry moved to `pyirena/core/form_factors.py`**
  (`FORM_FACTOR_PARAMS`, `FORM_FACTOR_PARAM_DEFAULTS`,
  `CONTRAST_FREE_FORM_FACTORS`) from `gui/modeling_panel.py`. Which parameters
  a core-shell shape needs, and their defaults, sat next to the widgets that
  drew them, so the api/control layer — which may not import `gui` — could not
  tell an agent what to set. The GUI now reads the same registry, so a new form
  factor is declared once, beside its G-matrix builder.
- **The data-file type table is shared** in `pyirena/core/file_types.py`
  (`FILE_TYPES`, `FILE_TYPE_EXTS`, `files_in_folder()`) instead of being copied
  verbatim into Data Manipulation and Data Merge along with their own
  `os.listdir` loops. Qt-free, so a batch script enumerates a folder with the
  same extensions and exclusions the GUI shows. An unreadable folder or an
  unknown type now lists nothing rather than raising. This is the tractable
  part of the review's "one file-browser widget" (U4); the widget itself needs
  the Data Selector's browser extracted from its panel first and remains open.
- **The filename sort keys are shared** in `pyirena/core/file_sorting.py`
  instead of existing as three verbatim copies (Data Selector, Data Explorer,
  Data Manipulation) plus a lone order-number copy in Data Merge. A new sort
  mode or a regex fix had to be applied in four places and would be missed in
  some — the failure mode that produced the filter incident. The module is
  Qt-free, so batch and api code can order input files exactly as the GUI
  displays them. All four dropdowns now share one label list (Data Selector's
  double-spaced labels are gone) and one tooltip documenting the recognised
  patterns — two of the four had no tooltip at all.
- **The Markdown report builder moved to `pyirena/core/reporting.py`** from
  `gui/data_selector/report.py`, which now re-exports it. `api/` and `core/`
  may not import from `gui/`, so the builder had to move for the panels and the
  control layer to share it; the generated text is byte-for-byte unchanged
  (verified against the pre-move output). `gui/fmt_utils.py` moved to
  `core/fmt_utils.py` for the same reason and also re-exports. The control
  layer's own smaller Unified-Fit-only Markdown report is gone; its
  agent-specific fit-flag and bounds table is appended to the shared report
  instead.
- **Eight parallel plot-export implementations collapsed into one.**
  `sas_plot.py`, `data_selector/plot_utils.py`, `unified_fit.py` (twice),
  `waxs_peakfit_panel.py`, `sizes_panel.py`, `modeling_panel.py`,
  `contrast_panel.py` and `simple_fits_panel.py` each had their own "add export
  to a plot" code, disagreeing on menu wording ("Save graph as JPEG…" vs "Save
  as JPEG…"), on what was captured (the plot vs the whole window), and on the
  default folder. They now all call `attach_plot_export()`. Curve collection is
  shared with the ITX exporter, so CSV and ITX always agree on what is on the
  plot. `save_itx_from_plot` and `_itx_folder_cmds` moved to the new module and
  are re-exported from `sas_plot` for existing callers.
- Plots that were missing exports gained them: **Simple Fits** had JPEG but no
  ITX and none on its linearization plot; **Modeling** and **Contrast** had
  JPEG but no ITX; the Unified Fit **residual and Porod** plots, the Sizes
  **residuals** plot and the Modeling **residuals** plot had no export menu at
  all. The HDF5 Viewer's graph window keeps its specialised NXcanSAS-aware
  PNG/HDF5/ITX exporters and gains clipboard copy.

- **Clipboard copy, column sorting and CSV export on every table** (feature
  parity review items U1 / A1 / A2 / A10, issue #13). Of the nine tables in
  the GUI, only two supported copying — with two different bespoke
  implementations — so collected values, similarity results and the isotope
  table were dead ends: a handful of numbers required a CSV file round-trip,
  and the similarity results could not be exported at all. All tables now
  share one implementation, `pyirena/gui/table_utils.py`, modelled on
  `file_filter.py`: one module, one behaviour, one tooltip, one test file.
  - **Ctrl+C** copies the selection as tab-separated text (pastes cleanly into
    Excel, Igor Pro and Origin); **Ctrl+Shift+C** includes the column headers;
    right-click offers Copy / Copy with Column Headers / Copy Whole Table and,
    where the panel supports it, *Save as CSV…*. With nothing selected, copy
    falls back to the whole table instead of silently doing nothing.
    Non-contiguous ctrl-click selections copy as a compact block of just the
    selected rows and columns.
  - **Click-a-header sorting** on the Data Selector *Tabulate Results* table,
    the HDF5 Viewer *Collect* and *Multi-Collect* windows, and the Data
    Manipulation similarity results. Numeric columns sort numerically —
    9 < 10 < 100, not "10" < "9" — with blanks and placeholders ("—", "(ref)")
    always last. Turning sorting on does not reorder anything by itself: rows
    stay in the order the panel supplied until a header is clicked, and (on
    Qt ≥ 6.1) a third click returns to that natural order. Sorting is
    deliberately *not* enabled on the Contrast results table (rows are grouped
    under section headers) or the Multi-Collect item list (its row order
    defines the output columns).
  - **Save CSV… for the Data Manipulation similarity results**, which
    previously had no export of any kind — filename, p-value, longest run,
    number of points and accepted/rejected at full precision.
  - The Contrast isotope table and the Multi-Collect item list gained copy
    support; a whole-table copy of the isotope table includes the isotope
    picked in each drop-down.
- `pyirena/tests/test_gui_table_contract.py` — a source-level guard that fails
  if a new module constructs a `QTableWidget` without calling
  `attach_table_copy()`, or hand-rolls clipboard code again. The standard UX
  contract it enforces is now written down in `docs/developer_adding_features.md`.

### Fixed

- **`pip install pyirena[mcp]` broke against the newly released mcp 2.0.**
  The 2.x SDK removed `mcp.server.fastmcp`, which `pyirena/mcp/server.py` is
  built on, so a fresh install picked up 2.x and failed at import with a
  misleading "install with pyirena[mcp]" message. The extra is pinned to
  `mcp>=1.0.0,<2.0` until the server is migrated to the 2.x API.
- **The GUI test modules errored instead of skipping without Qt.** The new
  table, plot-export and report tests used `pytest.importorskip`, which pytest
  ≥ 8.2 treats as a *broken* module when the import raises a plain ImportError —
  and `pyirena.gui._qt` raises one carrying an installation hint. The plain
  (no-GUI) CI job reported collection errors rather than skips; they now skip
  cleanly, like the older GUI tests.
- **Descending sorts put files without the pattern first.** Sorting a folder by
  Temperature ↓ opened with every unmatched file — logs, notes, a stray average
  — above the hottest measurement, because reversing the list also reversed the
  "no pattern" sentinel. Unmatched files now sort last in both directions, as
  the tooltip has always claimed, and keep their relative order among
  themselves. Affects all four file browsers.
- **An unknown WAXS peak shape aborted the whole report.** The area of a peak
  is recomputed for files written before areas were stored; a shape this build
  does not recognise raised out of `peak_area()` and no report was produced at
  all. It now costs one table cell ("N/A"). A peak area with no uncertainty
  shows "—" rather than "± 0", which read as a measured zero.
- **Igor wave names could collide.** Names were truncated to Igor's 31-character
  limit *after* the `_01`/`_02` index was appended, so two curves with long,
  similar labels produced the same wave name and Igor silently overwrote the
  first. The label is now truncated to leave room for the index.
- **The Simple Fits linearization exported no uncertainties.** `linearize()`
  propagates dY into linearized space, but the panel discarded it; the CSV and
  ITX now carry it (as an Igor error wave), and the grey out-of-range points
  are labelled *Data outside fit range* so they are not mistaken for one.
- **CSV export from the Collect and Multi-Collect windows corrupted rows whose
  labels contained a comma.** Both windows built their CSV with
  `",".join(...)`, so an item label such as `Rg, A` silently split into two
  columns. All CSV writing now goes through `rows_to_csv_text()`, which uses
  the stdlib `csv` writer (proper quoting) and formats floats with `%.10g` —
  the same precision the ITX exporters use.
- **Contrast results table: Ctrl+C did not work.** The shortcut was declared on
  a `QAction` created inside the context-menu handler, so it never fired while
  the menu was closed. It is now a real shortcut on the table.

## [1.1.0b6] - 2026-08-07

### Added

- **Cell/row/column selection and clipboard copy in Data Selector's Tabulate
  Results table.** The table only supported selecting whole rows, and had no
  clipboard support at all — copying a selection silently did nothing, so
  pasting elsewhere produced whatever had been on the clipboard before.
  Selection is now cell-based, so individual cells, whole rows or columns
  (via header click), and non-contiguous multi-selections (ctrl-click) are
  all supported. **Ctrl+C** copies the selection as tab-separated text;
  **Ctrl+Shift+C**, or right-click → *Copy with Column Headers*, includes the
  header row for the selected columns. Non-contiguous selections copy as a
  dense grid over just the selected rows and columns, so picking two
  non-adjacent columns pastes as a clean two-column block rather than
  everything in between.

### Changed

- **Minimum Python raised to 3.10.** `requires-python` said `>=3.9` while
  `environment.yml` already required `>=3.10,<3.14`, so the package advertised
  a floor no shipped or tested environment used — and `CLAUDE.md` told
  contributors to write 3.9-compatible code because of it. The floor is now
  `>=3.10` consistently across `pyproject.toml`, `conda/meta.yaml`, the CI
  matrix (now 3.10/3.11/3.13) and the README badge; the 3.9 classifier is
  dropped. `match` and PEP 604 `X | None` are allowed in new code, though
  existing modules keep `Optional[X]` — follow the file you are editing.
  No runtime behaviour changes; this only stops advertising support for a
  version that was never tested.
- **Ruff now selects `E`, `F`, `W`, `I`** (was the `E`/`F` defaults), with
  `E501` added to the existing ignore list — line length stays a formatting
  target, not a lint error. This sorts imports repo-wide and strips trailing
  whitespace across 131 files; the change is import order and whitespace only,
  no logic touched, and the full suite passes unchanged. The `UP` and `B` rule
  sets from the house standard are deliberately still off — enabling them
  rewrites ~1050 type annotations and surfaces ~100 findings that need hand
  review, which belongs in its own pass.
- Ruff `target-version` bumped `py39` → `py310`; the vestigial `[tool.black]`
  section is removed (black was never a dev dependency here, and `ruff format`
  supersedes it).
- `requirements.txt` declared `numpy>=1.22.0` while `pyproject.toml` requires
  `numpy>=2.0` for `numpy.trapezoid`; installing from the former produced an
  environment where `pyirena.core` fails on import. Floors now agree.
- `IMPROVEMENT_PLAN.md` renamed to `PLAN.md` to match the naming used across
  the other packages.

## [1.1.0b5] - 2026-08-07

### Fixed

- **Invariant: "Refit background from saved ranges" ignored the parameter
  "Fit?" checkboxes.** With complex background enabled and prefit Q windows
  saved, the replay refit `BG_B`, `BG_P` and `BG_flat` unconditionally — only
  `BG_P`'s checkbox was consulted, and only to choose between fitting P or
  holding it. A user who unchecked B/P (for example setting `BG_B` = 0 to drop
  the low-Q power-law term for part of a sequence) while still needing the flat
  background refit had their held values silently overwritten on every
  Calculate. The checkboxes now gate the replay: a background parameter with
  "Fit?" unchecked is left alone, `BG_B` held skips the power-law refit
  entirely, and `BG_flat` held skips the flat refit. `SimpleFitModel.
  prefit_background()` takes a `fixed_params` argument for this, and
  `batch.fit_simple()` passes the user's fixed parameters through, so
  scripted and batch runs behave the same as the GUI.

## [1.1.0b4] - 2026-08-06

### Added

- **Parallel Monte-Carlo uncertainty in the Modeling tool.** Each MC pass is an
  independent refit of noise-perturbed data, so passes now run across worker
  processes instead of one after another. This was impractical before for the
  models that need it most: a complex form factor (core-shell,
  core-shell-shell) or several populations can take minutes per pass, making a
  20-pass estimate a coffee break. A new **cores** spin box next to
  *Modeling → Passes:* controls it — **auto** (the default: all cores but two),
  **1** for the previous serial behaviour, or an explicit count. The same
  setting is available to scripts as `fit_modeling(..., mc_workers=N)` and as
  the `"mc_workers"` key in the exported JSON config. See
  [MC Uncertainty](https://jilavsky-docs.readthedocs.io/projects/pyirena/en/latest/tools/modeling.html#mc-uncertainty).
  - Uncertainties are unchanged by the worker count: all the noise is drawn in
    the parent process before any pass starts, so a given run produces the same
    numbers serially and in parallel.
  - Short runs stay serial automatically. The first pass is timed and the pool
    is only started when the remaining passes are projected to take more than a
    few seconds, so simple models never pay for worker startup.
  - If the host cannot start worker processes the passes fall back to serial
    with a warning rather than failing.
- **Cancel for Modeling MC runs.** The **Calc. Uncertainty (MC)** button becomes
  **Cancel MC** while a run is in progress. Cancelling does not interrupt passes
  already in flight, so it takes effect within roughly one pass, and the
  uncertainties from the passes that did finish are still reported along with
  how many were used.

- **Regular expressions in every file Filter box.** The documentation promised
  grep-like filtering, but only the HDF5 Viewer actually interpreted the Filter
  text as a regex — Data Selector, Data Manipulation and Data Merge did a plain
  case-insensitive substring test, so patterns like `60C|100C`, `0[12]min`,
  `^sample`, `\.h5$` or `^(?!.*bkg)` silently matched nothing. All four
  browsers now share one implementation (`pyirena.gui.file_filter`) using full
  Python regular expressions matched anywhere in the name, case-insensitively.
  A plain fragment such as `Rg50` behaves exactly as before, and an incomplete
  or invalid pattern (common while typing) falls back to a substring match
  rather than emptying the list.

- **`pyirena-doctor` — installation troubleshooter.** A new console command
  that reports the running interpreter, every required and optional
  dependency, and whether the `pyirena-gui` launcher uses the same Python as
  your `pip`. Each dependency is classified as installed, missing, or
  *installed but failing to load* — the three states that the previous error
  messages collapsed into one. Users can paste its output into a bug report.
  See [Installation → Troubleshooting](https://jilavsky-docs.readthedocs.io/projects/pyirena/en/latest/getting-started/installation.html#troubleshooting).

### Fixed

- **"GUI dependencies not installed" when they demonstrably were.** `ImportError`
  covers both a genuinely absent package and one that is present but whose
  binaries will not load (wrong CPU architecture, missing system libraries,
  shiboken6/PySide6 version skew). pyIrena reported the second as the first,
  telling users to reinstall something they already had. Qt import failures are
  now diagnosed: the message says which of the two happened, where the package
  lives, the original loader error, the interpreter that failed, and — for
  recognised errors such as `incompatible architecture` or `libGL.so.1` — the
  likely cause and fix.
- **Wrong-environment installs are now detected.** When the `pyirena-gui`
  launcher script points at a different Python than the one running, both paths
  are printed along with the `python -m pip` / `python -m pyirena.gui.launch`
  form that keeps them in sync. This is the most common cause of the report
  above.
- **GUI startup errors are no longer flattened into a dependency message.** An
  `ImportError` from an internal module is now identified as a probable bug
  (with an issue-tracker pointer) rather than blamed on missing packages, and
  the full traceback is always written to `~/.pyirena/logs/gui.log`.
  `PYIRENA_DEBUG=1` also prints it to the terminal.
- `pyirena-viewer` imported Qt directly instead of going through
  `pyirena.gui._qt`, so it produced a bare `ModuleNotFoundError` instead of the
  diagnosed message.
- A Modeling test (`test_export_includes_selected_fit_method`) failed instead
  of skipping in environments without Qt, because `pytest.importorskip` treats
  a re-raised plain `ImportError` as a broken module rather than a missing one.

### Changed

- The **Filter** placeholder and tooltip in Data Selector, Data Manipulation,
  Data Merge and the HDF5 Viewer now come from one shared string and document
  the regex syntax inline, replacing the previous "text filter…" /
  "Enter text to filter files..." hints.

## [1.1.0b3] - 2026-08-03

### Added

- **Q-unit selector for text-file import.** Text files (`.dat`/`.txt`/`.csv`)
  carry no unit metadata, so pyIrena assumed Q was always in 1/Å. A new
  *Data Selector → Configure → Text File Options → Q unit in text files*
  setting (default 1/Å, also offering 1/nm, 1/pm, 1/µm, 1/mm) lets you tell
  pyIrena what unit your files actually use; Q (and dQ) is converted to 1/Å
  on import. Applied everywhere text files are read: Data Selector, Data
  Merge, Data Manipulation, the `pyirena.batch` API (`fit_sizes`,
  `fit_unified`, `fit_waxs`, `merge_data`, etc.), and
  `pyirena.plotting.plot_saxs`. The assumed unit is recorded in the
  converted HDF5 sibling's provenance, and changing the setting for a file
  you've already converted automatically invalidates the stale cached
  sibling rather than silently reusing it. See
  [Q units](https://jilavsky-docs.readthedocs.io/projects/pyirena/en/latest/guides/data-import-and-cleaning.html#q-units).
- **CSV file support in Data Selector, Data Merge, and Data Manipulation.**
  Comma-separated `.csv` files are now recognized alongside `.dat`/`.txt`
  everywhere those text formats were already supported:
  - Data Selector's "Text Files" / "All Supported Files" filters, and the
    load / plot / report / ASCII-export paths (auto-converted to a cleaned
    NXcanSAS `.h5` sibling on first use).
  - Data Merge's and Data Manipulation's file-type dropdown (now
    **Text (.dat/.txt/.csv)**) and reference-file loader.
  The underlying text reader (`readTextFile`) now auto-detects a comma
  delimiter from the first data-bearing line, so headerless or
  header-labeled CSV exports (e.g. `Q,I,dI` columns) parse the same way as
  whitespace-separated files.
- **Data Selector — GitHub-based update notification.** Replaces the retired
  Igor Pro APS/ANL-server version check (which also is not applicable to
  pyIrena). On startup, and at most once a week thereafter, the Data Selector
  reads GitHub's public `releases/latest` endpoint (pre-releases/betas are
  excluded automatically) and shows an info banner with a link to the GitHub
  releases page when a newer stable version is available.
  Stdlib-only (`urllib.request`, no new dependency), fails completely
  silently offline/on any error, and never blocks startup — the network call
  runs on a background `QThread` (`UpdateCheckWorker`). New
  `pyirena/version_check.py`; opt-out via a new **"Check for new pyIrena
  releases on startup"** checkbox in Data Selector's Configure… dialog
  (`check_for_updates`, default on). See `docs/gui_quickstart.md`.

## [1.1.0b2] - 2026-07-24

Beta 2 is a cleanup / hardening release on top of the 1.1.0b1 slit-smearing
beta. It closes gaps found in an independent code review — the control/MCP
write surface, packaging metadata, and CI — with **no change to the fitting
science or numerical results**.

### Security

- **Control / MCP file access is now confined to `PYIRENA_DATA_ROOT`.** The
  read-only `pyirena.api` discovery/data tools already resolved user paths
  through `resolve_safe*`, but the mutating control tools
  (`open_dataset`, `save_fit`, `save_sizes_fit` — all exposed as MCP tools)
  built `Path(...)` directly, so setting `PYIRENA_DATA_ROOT` did **not** confine
  the part of the API that can read *and* write HDF5 files. All three now
  resolve inputs with `resolve_safe_file()` and write targets with
  `resolve_safe(..., must_exist=False)`, rejecting absolute paths and `..`
  traversal outside the root with a `PATH_NOT_ALLOWED` error dict (never an
  exception across the API boundary). The stale "information disclosure only"
  note in `api/_paths.py` was corrected.

### Fixed

- **Control API saved slit-smeared fits as if they were pinhole fits.** A
  control-/MCP-driven Unified Fit or Size Distribution on slit-smeared data
  stored `slit_length = 0` and no ideal (pinhole) model curve, silently losing
  the slit-smearing provenance that the batch and GUI paths record.
  `save_fit()` now writes the smeared model, the ideal `intensity_model_ideal`
  curve, and `slit_length`; `save_sizes_fit()` now writes `slit_length`,
  `data_is_slit_smeared`, and `intensity_model_ideal`. The `open_dataset`
  JSON schema also gained the `use_slit_smeared` property (the function always
  accepted it, but schema-driven clients could not request the `_SMR` dataset).
- **Control API `output_path` produced an incomplete data file.** Saving a fit
  to a *new* `output_path` passed the path straight to the result writer, which
  created a results-only HDF5 (no reduced-data SASdata group) that
  `readGenericNXcanSAS()` could not reopen as reduced data. Both save functions
  now seed a new target from the source file (`copy_and_strip_results`, reduced
  data + metadata, stale results stripped) before appending — the original file
  is never modified.
- **Declared NumPy floor now matches the code (NumPy ≥ 2.0).** The core calls
  `numpy.trapezoid` (a NumPy 2.0 API) in ~30 places, but `pyproject.toml`
  declared `numpy>=1.22` and the conda recipe `numpy>=1.20`, so an install on
  NumPy 1.x would crash. The floors were raised to `numpy>=2.0` in both.
- **Slit-smearing engine now validates its inputs** (`core/smearing.py`). When
  smearing is active (slit length > 0), `build_smearing_matrix`, `smear_curve`,
  and `build_extended_q` raise a clear `ValueError` on non-finite, unsorted, or
  too-short `q`, on `n_l < 2`, and on a q/intensity length mismatch — instead of
  returning silently wrong output or a cryptic `IndexError`. The `slit_length
  <= 0` no-op contract is preserved (inputs pass through untouched), so the
  already-sanitised fit paths are unaffected.
- **Import Igor Experiment: Irena/Nika "Use QRS Names" data not recognised.**
  Igor experiments (`.h5xp`/`.pxp`) whose reduced 1-D data followed the common
  Irena/Nika "Use QRS Names" convention — waves named `Q_<folder>` /
  `R_<folder>` / `S_<folder>` (uppercase prefix, data-folder name as suffix;
  R = intensity, S = error) — imported as **zero** samples: every folder was
  silently skipped. The importer's wave-name picker tables only knew pyirena's
  own lowercase `q_<folder>` output and a few other conventions. Added the
  uppercase QRS triple to all three techniques (USAXS/SAXS/WAXS) in both
  `WAVE_PICKERS_H5XP` and `WAVE_PICKERS` in `pyirena/io/pxp_to_nexus.py`. A real
  desktop-SAXS (Xenocs, ANSTO) file that previously imported 0/44 samples now
  imports 44/44. *Note: a follow-up will make Igor wave-name matching fully
  case-insensitive, since Igor names are case-insensitive by design.*
- **"Teubner-Strey" model name typo.** The Simple Fits model was misspelled
  "Treubner-Strey" (the model is named for M. Teubner & R. Strey, J. Chem.
  Phys. 87, 1987) in the registry key, internal function name, derived-value
  docs, and the Igor-compatibility wave name (`SimFitTreubnerStreyI` →
  `SimFitTeubnerStreyI`). Corrected throughout `pyirena/core/simple_fits.py`,
  `pyirena/io/igor_names.py`, docs, and README. Old saved GUI state,
  NXcanSAS result files, and JSON exports that stored the misspelled name
  keep loading correctly — `SimpleFitModel.set_model()`,
  `SimpleFitModel.from_dict()`, and the Simple Fits panel's `load_state()`
  all transparently map the legacy spelling to the corrected one via a new
  `_resolve_model_name()` helper, so no existing files need to be migrated.

### Changed / Internal

- **Packaging metadata cleaned up.** Added a real `plotting` extra
  (`pip install pyirena[plotting]`, referenced by the docs but previously
  undefined); `import pyirena` no longer eagerly imports matplotlib (the
  `plot_saxs` convenience export is now lazy via module `__getattr__`);
  migrated to the SPDX `license = "MIT"` form (+ `license-files`) ahead of the
  setuptools deprecation; the conda recipe now matches `pyproject.toml`
  (Python ≥ 3.9, NumPy ≥ 2.0, SciPy ≥ 1.8, and the previously-missing `igor2`
  dependency) with a documented `sha256` placeholder; and the test suite is no
  longer packaged into the built wheel/sdist (developers and the conda recipe
  build from the source archive).
- **CI is green and bounded.** Fixed the 12 outstanding `ruff` findings so the
  lint job passes; added `pytest-timeout` with a 300 s per-test watchdog so one
  hung test can no longer stall a CI job; and fixed the long-hanging
  `test_export_includes_selected_fit_method` — it blocked forever on an
  unmocked modal `QMessageBox` overwrite confirmation, now auto-accepted.
- **New contract tests.** The full MCP surface (68 tools) and all 51 control
  JSON schemas are now checked for structural validity and schema↔signature
  parity (this would have caught the `use_slit_smeared` schema gap); new
  behaviour tests cover control-API path confinement, `output_path`
  completeness, and slit-smearing provenance on save; and the slit-smearing
  input validation is covered by unit tests.
- **Docs / repo hygiene.** `docs/distribution.md` no longer tells maintainers to
  edit a version string in `pyirena/__init__.py` (the version is single-sourced
  from `pyproject.toml`); `publish.yml` now verifies the release tag equals the
  `pyproject.toml` version before publishing to PyPI; and the tracked
  `scratch_sizes_diagnosis/` development directory (already gitignored) was
  removed from version control.

## [1.1.0b1] - 2026-07-22

### Added

- **Slit smearing across all fitting tools (USAXS/Matilda).** pyIrena can fit
  slit-smeared USAXS data directly by smearing the **model** to match the data
  (Lake infinite-slit, `I_sm(q)=(1/SL)∫₀^SL I(√(q²+l²))dl`) — the data are never
  modified and fitted parameters are always ideal-space (pinhole-equivalent).
  Core engine `pyirena/core/smearing.py` (`SlitSmearer`, `smear_model`,
  `smear_curve`, a fixed sparse operator `W` so a fit loop costs one matvec per
  iteration). Slit-smeared data are detected from NXcanSAS (`Q@resolutions`
  containing `dQl` + a scalar `dQl`); files with both a desmeared and a
  slit-smeared copy (Matilda) show a **"Slit smeared data"** checkbox to select
  which to load. Wired through **Unified Fit** (all levels + background + local
  Guinier/Porod cursor fits + "Show selected level" overlay; invariant computed
  from the ideal model), **Size Distribution** (G matrix smeared once, recovered
  distribution is ideal-space), **Simple Fits** (each analytic model smeared;
  Invariant disabled on smeared data with a message), and **Modeling** (total +
  per-population curves smeared). **Fractals** smears its comparison overlay.
  GUI control shared via `pyirena/gui/slit_smearing_ui.py::SlitSmearingMixin`
  (used by every fitting panel, incl. Unified Fit). Scripting/MCP contract:
  `load_slit_smeared: true` (+ optional `slit_length`) in a tool's JSON block,
  enforced with a hard error on files lacking `dQl`. Saved results record
  `slit_length` / `data_is_slit_smeared` and an ideal (`*_ideal`) model curve
  alongside the smeared one. See `docs/slit_smearing.md`.
- **Data Explorer — "Show all attributes" checkbox.** The HDF5 tree browser
  previously only surfaced a curated set of attributes (`NX_class`, `units`,
  `analysis_type`, ...), silently hiding others such as `data_is_slit_smeared`
  / `slit_length` on `unified_fit_results`. A new checkbox above the tree
  toggles between the curated set and every attribute on a node; internal
  bookkeeping (`_pyirena_config` and any other `_`-prefixed attribute) stays
  hidden either way. Toggling preserves the tree's current expand state.
- **Data Merge — slit-smearing provenance.** Merging a slit-smeared USAXS curve
  with a pinhole SAXS curve produces a slit-smeared output: the merged file
  gets a `dQl` dataset (so downstream tools auto-detect it) and the merge
  provenance records `slit_length_ds1/ds2` and `slit_length_merged`. Two inputs
  with different nonzero slit lengths warn (the larger is kept). Optimization is
  unchanged — the slit length sits at/below the SAXS Qmin, negligible in the
  overlap.

### Changed

- **Data Manipulation — slit-smearing safety.** Subtract/divide refuse to mix a
  slit-smeared curve with a pinhole one (or two different slit lengths); the
  check now lives in the core engine (`DataManipulation.check_slit_compatible`),
  so batch scripting inherits it. Manipulation/merge outputs drop any stale
  `_SMR` twin entry copied from the source and clear an orphaned `dQl`, so a
  later slit-smeared load can't return an inconsistent curve.
- **Create Report** notes when a tool's saved results used slit smearing
  (Unified/Sizes/Simple/Modeling), reading `slit_length` from the HDF5 file.

### Fixed

- **Clear error for non-scattering / empty data files, instead of a different
  cryptic crash per tool.** A file whose Q/Intensity arrays are empty (sample
  didn't scatter, aborted measurement, corrupted file) used to load
  "successfully" and then crash deep inside each tool with an unrelated numpy
  error (`len() of unsized object`, `too many indices for array: array is
  0-dimensional`, mismatched broadcast shapes, ...). `readGenericNXcanSAS` /
  `readSimpleHDF5` (`pyirena/io/hdf5.py`) now raise a single
  `NoScatteringDataError` right at load time with a message that says what's
  actually wrong, shown identically by every tool (Unified Fit, Size
  Distribution, Modeling, Simple Fits, SAXS Morph, Data Selector "Create
  Graph"). The batch API (`_load_data` and all `fit_*` functions) already
  catches load errors per file and returns `None`, so unattended/scripted
  batch runs now skip a bad file with one clear log line instead of risking a
  crash — verified across `fit_simple`, `fit_sizes`, and the Data Selector's
  batch-script worker. "Create Graph" now also reports which files were
  skipped and why instead of silently plotting nothing for them.
- **Simple Fits — displayed model is now slit smeared.** "Graph model" and
  auto-graph previously drew the ideal (sharp) curve even with smearing on, so
  Sphere/Spheroid/Teubner-Strey oscillations looked unsmeared; `compute()` now
  smears, matching the fit. Guinier/Porod linearization is labelled best-effort
  (ideal-space) for smeared data (no closed-form linearization exists).
- **Background prefits are ideal-space under smearing** (Size Distribution and
  Simple Fits): the prefit power-law/flat is now smeared before comparison, so
  the returned B/P/flat are not double-smeared by the main fit.
- **Modeling** saves the ideal (pinhole) model curve (`model_I_ideal`) alongside
  the smeared one, and no longer reuses a wrong-length cached G matrix when
  producing that ideal curve.
- **Fractals** no longer silently shows an unsmeared overlay when smearing the
  comparison curve fails — it logs and flags the discrepancy.
- **Unified Fit — large slit-smeared fit slowdown fixed (~50× on affected
  fits).** ETA/PACK are now only free fit parameters when a level's
  *correlations* are enabled. With correlations off they have no effect on the
  model, so fitting them made the least-squares problem rank-deficient and the
  solver thrashed for thousands of no-op iterations — cheap for pinhole data but
  badly amplified by slit smearing (each iteration evaluates the model on the
  extended grid). A real 2-level USAXS fit dropped from ~2.5 s to ~0.05 s with
  identical χ² and parameters. Also speeds up pinhole fits and fixes a latent
  correctness issue (fitting parameters that cannot change the fit).
- **Size Distribution — power-law/complex background now displayed and
  subtracted slit-smeared.** The background preview drew and subtracted the
  *ideal* (pinhole) background on slit-smeared data, so the curve sat below the
  data and looked unfitted and `I−bg` was wrong; it now smears the background
  for both display and subtraction, matching the fit.
- **Size Distribution / Modeling panels — layout no longer forced too wide.**
  The shared "Slit smeared data" control row is now compact (short labels;
  status text on its own wrapped line), so it no longer stretches narrow control
  panels and hides widgets. The Size Distribution control panel is now
  user-widenable via the splitter (420 px minimum instead of a hard-fixed
  width).
- **Size Distribution — fitted model + background now displayed slit-smeared.**
  The fit was correct, but the result plot added the *ideal* (pinhole)
  background to the (smeared) model scattering and drew the ideal "Complex bg"
  curve, so the red model+background curve visibly misfit the smeared data. All
  three display paths (fit result, "Graph model", background preview) now show
  the smeared background — and the "Graph model" preview smears the scattering
  too — matching the data.
- **Data Merge — select the slit-smeared copy.** When a merge input file carries
  both a desmeared and a slit-smeared (USAXS) copy, a **"Use slit-smeared copy"**
  checkbox appears under that dataset's file list; checking it reloads the
  slit-smeared data so the merged output is written slit smeared (`dQl`).
  Previously only the desmeared `@default` entry could be loaded, so the
  provenance plumbing added earlier had no way to be triggered from the GUI.

---

Entries for **1.0.1 and earlier** live in
[docs/CHANGELOG_archive.md](https://jilavsky-docs.readthedocs.io/projects/pyirena/en/latest/changelog-archive.html).
