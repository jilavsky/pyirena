# pyIrena at year end 2026

**24 December 2026 · v1.3.1 · commit `6ded87f` (15 December) · clean checkout at review start**

> **Status, 24 December 2026.** Findings 1–14 and 17–51 and the quick items of section F are fixed on branch `fix/year-end-review-1-5` and have moved to `CHANGELOG.md` (Unreleased → Fixed); their sections are removed below. Findings 15 and 16, the user-selectable particle volume raised by 18, the smaller GUI items of 37 and the scientific conventions of 52 moved to `planning/TODO.md`. The remaining findings keep their numbers so cross-references still hold. A reference to a fixed finding elsewhere in this document is marked "(fixed)".

> **Two parts.** Part 1 below is the first review, findings 1 to 13. [Part 2](#part-2-second-review-pass) is a second, wider pass added the same day with findings 14 to 52, a structure review, housekeeping and a list of cheap features. Read both before planning work. Part 2 section H gives a combined order.

## Assessment

pyIrena has a strong basis for quantitative work. Its most valuable assets are independently implemented reference calculations, data with known answers, and shared fitting code across interfaces. The biggest remaining risk is **a plausible result attached to the wrong measurement, settings or uncertainty model**. Several ordinary save and replay operations reported success while changing the scientific meaning of the result. I would prioritize these over additional fitting methods or a broad rewrite.

For work on a single, well-characterized curve, confidence is highest where the model has independent recovery evidence and the fit can be inspected directly. For unattended processing, I would first address the file identity and session issues below. A successful return value alone is insufficient evidence that a saved result belongs to the intended data. These findings identify conditions worth checking in past analyses. They do not establish that any particular experimental result was affected.

Every Part 1 finding (1–13) is fixed; see `CHANGELOG.md`. The retrospective-check advice at the end of Part 1 still applies to results produced before the fixes.

### Scope and evidence

I reviewed the checked-in implementation and its documentation, test definitions and validation artifacts. I excluded proposed features and the contents of the planning backlog. This was a risk-based review, with the most attention given to the path from input through fitting, saving, reopening and export. I traced selected GUI, batch, API and service paths. I did not exercise the desktop interactively, deploy MCP or ZMQ, run Igor, independently rederive every model, or run the existing tests or validation suite. The last test pass is taken as reported.

**Reproduced** means a small standalone Python check against this checkout using temporary synthetic data. **Inspection** means a code path was traced without exercising that particular interface. **Scientific question** means the discrepancy is measurable but deciding which convention to preserve needs domain judgment. Priorities reflect impact and detectability, not measured frequency.

Most probes used Python 3.13, NumPy 2.5.3 and SciPy 1.18.0 in the local pyirena environment. The common curve was `q = np.geomspace(0.001, 0.2, 100)`, `I = 10*np.exp(-(40*q)**2/3) + 0.1`, `e = 0.05*I`. Files were disposable copies made with `create_nxcansas_file`. The numerical examples below illustrate consistency checks, not benchmark fit quality. Source references are relative to `pyirena/` at the commit above.

## What is working well

- **Independent scientific checks.** [The validation tests](../pyirena/tests/test_validation_data.py) compare forward calculations with [separate implementations](../validationData/_models.py) and refit a fast subset. This is especially valuable for the Unified equation, structure factors, size kernels and peak shapes. Keep those implementations independent of production helpers.
- **A shared path through the numerics.** `core/tool_config.py`, `core/fit_data.py` and `core/fit_runner.py` concentrate translation, point selection and execution. The six fitting tools have a common place to fix discrepancies. Several findings below occur when an adapter reconstructs the result after this path has already computed it.
- **Compatibility is treated as a product feature.** Examples include the HDF5 opener for network drives, legacy number-density conversion in `io/_nxcansas_common.py`, and config, optional dependency and GUI contract tests. Keep the frozen result names and readers when correcting writers.
- **Substantial automation coverage.** There are 114 tracked test modules named `test_*.py`, including numerical Jacobian, parallel uncertainty, GUI series, API save and ZMQ deadline tests. The most useful additions would check complete workflows, especially a second edit, a second file or a failed second save.

### How much of the science has recorded validation?

The checked-in [validation CSV](../validationData/VALIDATION_RESULTS.csv) last changed on 8 September. It contains **34 datasets and 225 reported quantities**. All 195 rows with a PASS/FAIL verdict say PASS. The other 30 have no verdict. 104 rows contain an Igor value. Individual quantities from one fit are correlated, and some Igor quantities have differing definitions. These counts describe the recorded evidence, not 195 independent validations of December's code.

| Area | Datasets | PASS | No verdict | Igor value present |
|---|---:|---:|---:|---:|
| Modeling | 6 | 47 | 6 | 24 |
| Simple Fits | 8 | 34 | 10 | 20 |
| Size Distribution | 4 | 25 | 4 | 15 |
| Unified Fit | 2 | 18 | 2 | 14 |
| Unified Fit, slit smeared | 1 | 7 | 1 | 0 |
| WAXS Peak Fit | 2 | 38 | 6 | 16 |
| Scattering Contrast | 9 | 24 | 0 | 15 |
| Data Merge | 1 | 1 | 1 | 0 |
| Data Manipulation | 1 | 1 | 0 | 0 |

Carbon, SAXS Morph and standalone Fractals have no rows in this particular table. Carbon and Morph have dedicated tests elsewhere. The mass and surface fractal formula checks also cover part of that science. The table gives little evidence about a sequence of edits, format conversions or failed fits. A refreshed report should record the exact commit and numerical library versions alongside the results.

## Findings

All Part 1 findings (1–13) are fixed and recorded in `CHANGELOG.md`.

## Recommended order of work on the existing code

1. **Protect source data and accepted fits.** Findings 1, 2, 4 and 8 (all fixed). The acceptance condition is that an unrelated file, unselected curve or previous accepted result survives each unsuccessful operation unchanged. On success, reading the active curve back must reproduce the intended output.
2. **Make a stored analysis reproducible.** Findings 3, 5, 6, 7 and 11 (all fixed) through small changes at the existing read, fit and save boundaries. Use a single curve in equivalent units, with and without slit smearing, and a restricted Q window. Compare the live fit, batch result, API export, reopened file and calculation from restored settings.
3. **Make failures and uncertainty visible.** Findings 9, 10, 12 and 13 (all fixed). For a folder run, separate files loaded, fits completed, fits converged and outputs actually written. Preserve partial results for diagnosis.
4. **Keep changes narrow.** Of 111,518 tracked non-test Python lines under pyirena, 51,471 are GUI and 16,395 are API. The largest panels exceed 3,000 lines. The clearest maintenance benefit is removing duplicate decisions about paths, fitted points, result fields and weights as each defect is fixed. Existing shared modules provide places for these decisions. A general panel rewrite would complicate numerical comparison.

For a retrospective check of experimental work, start with folders containing same-stem DAT/TXT pairs, derived files with multiple SASdata groups or non-Å units, reused output paths, and slit-smeared array sessions. Compare original curves and metadata against the saved experimental arrays before refitting. For Unified results used in a trend, also check the fitted interval and degrees of freedom. Those checks can distinguish a reporting discrepancy from a fit that actually needs to be repeated.

---

# Part 2: second review pass

**24 December 2026 · same commit `6ded87f` · no code changed**

Part 1 above followed one path in depth: input, fit, save, reopen, export. This pass went wide instead. Six independent reviews each took one area: the Unified and Sizes maths, the remaining core maths, the io and state layers, batch with the API and services, the fitting panels, and the data tools. Findings 14 to 52 are new. Where a finding widens one from Part 1 it says "extends #N". Nothing in Part 1 was re-tested or changed.

## Assessment after the second pass

Part 1 concluded that the main risk is a plausible result attached to the wrong measurement or settings. This pass confirms that and shows the same defect in the GUI, which Part 1 did not exercise. It also adds a second class that Part 1 found little of: **the forward calculation itself is wrong in specific, bounded places**. The validation set passes because it does not visit those places.

| Priority | What to address | Consequence |
|---|---|---|
| Open questions | 15–16. Sizes without uncertainties, Hybrid Hermans | Moved to `planning/TODO.md`: what the right model is must be settled first. 17 is fixed |
| High, export | 38–40. Igor export table, settings file, ASCII export (fixed) | Values listed against the wrong sample, settings reverted, fit paired with the wrong data |
| Medium | 41–51 (fixed) | Results silently not saved, API and service issues. 18–36 and 38–51 are fixed; 37 is in `planning/TODO.md` |
| Scientific review | 52 | Conventions to compare with Igor before changing anything; moved to `planning/TODO.md` |

### How this pass was done, and how far to trust it

Each reviewer read the code for its area and wrote small standalone probes against this checkout with synthetic data. The test suite was not run. Igor was not run. Three Igor comparisons were made by reading the Igor source in `SAXS_IgorCode`.

Evidence labels in this part:

- **Reproduced, rechecked** means a reviewer reproduced it and the result was then confirmed independently, by a second probe or by reading the cited lines.
- **Reproduced** means one reviewer's probe showed it. The script is kept.
- **Inspection** means the code path was traced but not run.
- **Scientific question** means the numbers are measurable but the right convention needs domain judgment.

The probe scripts are saved in [2026-year-end-review-probes/](2026-year-end-review-probes/), one folder per area. Script names cited below, such as `p5.py`, refer to those folders. They write only under `/tmp/pyirena_review/` and set `PYIRENA_STATE_DIR` before building any panel. Treat them as starting points for regression tests, not as tests.

Line numbers refer to commit `6ded87f`. Paths are relative to the repository root.

## A. The calculation gives the wrong number

### 15. Size Distribution without uncertainties weights by 5 % of the background-subtracted intensity

**Moved to `planning/TODO.md`** (Jan, 24-12-2026). A fixed 5 % is wrong most of the time; the proper answer may be an "estimate errors" option (for example from a Tikhonov-smoothest solution), to be designed in its own session.

### 16. Simple Fits "Hybrid Hermans" is not the Igor model

**Moved to `planning/TODO.md`** (Jan, 24-12-2026). Igor may itself be wrong, so the correct model has to be established before pyIrena is changed either way.

## B. The GUI stores a result that does not belong to the file or the settings

All of section B (26–36) is fixed and recorded in `CHANGELOG.md`. Finding 37, the smaller GUI items, moved to `planning/TODO.md` for a session where the GUI can be seen before and after.

## C. Files, exports and saved settings

All of section C (38–45) is fixed and recorded in `CHANGELOG.md`.

## D. Batch, API and services

All of section D (46–51) is fixed and recorded in `CHANGELOG.md`.

## E. Scientific questions to settle against Igor

Finding 52 moved to `planning/TODO.md` (section "Scientific conventions to settle against Igor"), to be considered and compared with Igor item by item before anything changes.

## F. Code structure and cleanliness

Done 24 December 2026, recorded in `CHANGELOG.md`: the Matilda leftovers in `io/hdf5.py`, the non-plotting functions in `plotting/unified_plots.py`, the maths in the Fractals and WAXS panels, dead code, core modules importing another tool's private names, `processEvents()` in panels, the per-entry stat in folder listings, `traceback.print_exc()` in the GUI, the two remaining text-extension lists, the `environment.yml` matplotlib floor, `setup.py` and `requirements.txt`, and the AGENTS.md header.

Checked and left alone: the `print()` calls in `pyirena/io` are docstring examples, the `print_*_results` console helpers and the `__main__` command lines, all meant to print. `io/scattering.load_scattering` is documented public API (Data Merge and Data Manipulation guides), not dead code.

Everything else from this section and from Housekeeping (release 1.4.0, validation CSV, batch result shapes, Unified-only tool names, the PyQt6 fallback, tests location, ruff `UP`/`B`, `tabulate_results`, long functions, the Data Explorer folder scan, and the open rows of the consolidation table) moved to `planning/TODO.md`, section "Code structure and housekeeping from the year-end review".

## G. Cheap features with high value for users

Each of these is under a day because the hard part already exists.

**Fitting**

- **A "result is stale" indicator.** Store is now gated (#27, fixed, `gui/fit_stamp.py`); showing the state in the status line as soon as a setting changes is still open.
- **Lock loading while a job runs.** A few lines per panel with `FitJobRunner.add_lock`. Closes #26.
- **Convergence shown for Size Distribution.** The method loops already know whether they hit the iteration cap.
- **More Size Distribution numbers.** True Guinier Rg, and mean, median and mode radius. One line each from the existing distribution.
- **Guinier validity.** Report Qmax·Rg and Qmin·Rg with a warning above about 1.3.
- **Porod extras from the invariant.** Specific surface and chord length come free once the Porod constant is estimated.
- **WAXS d-spacing and Scherrer size per peak.** `carbon_density.scherrer_size` exists.
- **Cancel for long Size Distribution fits.** The cancel callback exists and is not threaded into the MaxEnt and Monte Carlo loops.

**Series**

- **Series results table.** The drawer keeps file, status and message. Add a Copy or Save button with χ², and two or three key parameters through `results_for_report()`.
- **"Run failed or unprocessed only".** The status dictionary and selection-driven run already exist.

**Tables, trends and export**

- **Carbon in Tabulate Results.** Checkbox, loader and key list exist. Only the column block is missing.
- **Error bars on Sizes and Modeling trend plots.** The uncertainties are stored and the readers do not pair them.
- **Uncertainties in tables, ASCII headers and the API.** #41 is fixed: the loaders return them, and the Unified background σ fills its existing column and header. Modeling σ still have no Tabulate or ASCII columns.
- **Pair preview before batch merge.** Done with #34 (fixed); unmatched files are not listed yet.
- **Count of selected against visible files** in the Data Selector status line (hidden files are now deselected, #33 fixed).
- **Elapsed time from the file timestamp as a trend X axis.**
- **ASCII export for Fractals, Carbon and SAXS Morph**, and export of the slit-smeared curve with slit length in the header.
- **Pre-flight report for Igor export** listing duplicate folder names, sanitised names and files without results. (Since #38 duplicates are renamed and noted in the export notes; a report before export is still open.)

**Import**

- *(Done with #43.)* **Tolerant text reader**: decimal comma, semicolon, trailing text lines, with a "skipped N header lines" entry in the existing cleaning note.
- *(Done with #43.)* **Sort Q and report duplicates on import.**
- *(Done with #44.)* **Igor import of folders without an error wave**, using the existing error-fraction setting.
- **Rebin by averaging** with σ/√N and dQ from bin width. About 30 lines beside the existing grid code.

**Scripting and services**

- **A batch command line.** `pyirena-batch <folder> <config>` with a summary table. `fit_pyirena`, file discovery and `tabulate_parameter` exist. There is no console entry point for batch today.
- **`validate_config`.** A dry run that returns tool, Q range, free parameters and warnings. `build_setup` does the work.
- **BUSY reply for ZMQ** — done with #46. Session expiry for the MCP server, reusing the ZMQ eviction.
- **`pyirena-doctor --json`.**
- **Atomic settings file with one rolling backup** and a message when it was restored. Atomic write and keeping a damaged file are done with #39; a rolling backup and a GUI message are still open.

## H. Recommended order for Part 2

This slots into the Part 1 order. Part 1 step 1, protecting source data and accepted fits, still comes first.

1. **Release what is already fixed.** Released as 1.4.0 (prepared 25-12-2026) so the igor2 fix reaches users.
2. **Stop the GUI storing the wrong thing.** Done: 26–36 are fixed; 37 is in `planning/TODO.md`.
3. **Bounded numerical errors.** 14 and 17–25 are fixed (14 after comparison with Igor's `IR1B_SmearData` on 39 measured files). 15 and 16 moved to `planning/TODO.md`.
4. **Fix the export and settings paths.** Done: 38–45 are fixed. 38, 39, 41 and 42 are short and independent. Then 40 by routing the exporter through the main reader, the same consolidation Part 1 #2 (fixed) started for the writer.
5. **Services.** Done: 46–51 are fixed.
6. **Settle section E with Igor** (52, now in `planning/TODO.md`), then decide. Do not change conventions before that.
7. **Consolidate as you go.** Use the consolidation list now in `planning/TODO.md`. Each fix above should delete a duplicate.

## I. What this pass did not cover

- The binary `.pxp` reader, wave-note parsing, and `open_h5` on a real network drive.
- `core/reporting.py`, `core/morphology.py`, and fractal aggregate growth and optimisation.
- Simple Fits Sphere, Spheroid and the Guinier and Porod family were not compared with Igor. Only the system-specific models were.
- The Carbon forward model was not compared term by term with the source paper. The two documented corrections were left alone.
- Round trips for the Fractals, SAXS Morph, Carbon and Data Manipulation writers.
- Descending Q through Sizes, Unified and Modeling (now sorted by the shared point rule, #25).
- `saxs_morph_3d.py`, `feature_identifier.py`, `report_buttons.py`, `theme.py`, `launch.py`, the Data Explorer graph window and its Igor export tab, and the Data Selector report and results windows.
- Modeling population tabs for Guinier-Porod and fractal types were not audited for copy-paste errors.
- The SAXS Morph panel does not construct headless on this machine, so 29 (fixed, tested on a stand-in) and 37 for that panel are by inspection.
- `batch/merge.py`, `batch/manipulate.py`, `batch/convert.py`, `batch/saxs_morph.py`, and the internals of `api/plotting.py`, `aggregate.py`, `discovery.py` and `uncertainty.py`.
- A real MCP stdio session, Windows, multiple monitors, and locale-dependent number entry.
