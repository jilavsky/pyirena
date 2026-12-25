# Open questions — need thinking, not code

Questions where the code is easy and the hard part is deciding **what users
expect**. Each one needs a decision (ideally after asking a few users) before
anyone writes code. This is not the feature wish list
(`feature-candidates/`), not half-built work (`unfinished/`), and not the
refactor/decided-against record (`PLAN.md`). When a question is decided,
record the decision where the code will cite it and remove it here.

---

## WAXS Peak Fit: should loading a file replace the current peaks with the file's stored ones?

*Raised 30-11-2026 while planning the Series walker
(`series-walker/README.md` §2, §7 Q5).*

**Today.** `WAXSPeakFitPanel.set_data` calls `_try_load_stored_results`: when
the file already holds `entry/waxs_peakfit_results`, its peaks and Q range
replace whatever is set up in the panel. This happens on every load path:
Data Selector, Open…, drag-and-drop.

**Why it is a question.** The other fitting tools keep the current setup when
new data arrive; the next fit starts from what is on screen. WAXS alone
switches to the file's own previous answer. That helps when *reviewing* a
fitted file. It gets in the way when *re-analysing*. Example: a user fits one
Q range with one peak set, stores, then wants to analyse a different Q range
with different peaks. Every file they open brings back the old peak set and
overwrites their new setup.

**Already decided for the Series walker** (Jan, 30-11-2026): a series run
always refits with the current tool setup and overwrites the stored results
when Store is selected. The walker suppresses the stored-peak load. What is
open is the **plain single-file load**.

**Options to think through.**
1. Keep as is: stored peaks win on load.
2. Never auto-restore. Add an explicit "Load stored peaks from file" button,
   like *Load Setup from File…* in the other tools. This is consistent with
   them.
3. Ask on load when the file has stored peaks *and* the panel already has a
   peak setup ("Use stored peaks / Keep current setup").
4. A remembered preference (checkbox "Restore stored peaks on load").

**Related, found while building the Series drawer.** `plot_data` also moves
the Q cursors to the full data range on every load, unlike the other tools,
which keep the current Q range. The stored-peak restore had been hiding it:
it puts the stored Q range back. A Series run keeps the current Q range (see
`WAXSPeakFitPanel.series_load`). Whatever is decided for the peaks should
probably decide the Q range too.

**Things to check before deciding.** What Igor Irena's WAXS tool did; how
users actually use stored peaks (review, or as a starting point); whether the
known stored-results background bug (`fit-runner/README.md`, "Remaining"
item 2) changes the picture.

---

## Size Distribution on data without uncertainties: what σ to use?

*Raised 24-12-2026 by the year-end code review, finding 15
(`planning/2026-year-end-code-review.md`). Moved here by Jan the same day.*

**Today.** `core/sizes.py` (around line 300) invents `err = 0.05 * I` when a
file has no uncertainties, where `I` is already background-subtracted. Where
the signal is small against the background the invented σ collapses and a
few noisy points dominate χ². Review probe `core_a/p8.py`: lognormal spheres,
true volume fraction 0.02, flat background 0.5, 2 % noise, MaxEnt gives 0.0197
with measured σ, 0.0155 (χ²/M = 66) with the invented 5 %, 0.0186 with a 5 %
fractional error on the observed intensity.

**Why it is a question.** A fixed 5 % is wrong most of the time, whichever
intensity it is a fraction of. The 2026-11-10 uncertainty policy says not to
invent a quiet σ (memory `mc_uncertainty_policy`).

**Option to think through (Jan).** An explicit *Estimate errors* option that
derives σ from the data, for example from the scatter around the smoothest
(Tikhonov-regularised) solution, discussed earlier with an agent while
reading another paper. It needs its own session: which smoother, how the
estimate is recorded in the result, and whether other tools should offer it
too.

---

## Simple Fits "Hybrid Hermans": what is the correct model?

*Raised 24-12-2026 by the year-end code review, finding 16. Moved here by
Jan the same day.*

**Today.** `core/simple_fits.py` (lines 253–272) differs from Igor's
`IR3S_HybridHermans` (`IR3_SystemSpecificModels.ipf`, line 2321) in three
ways: Igor evaluates the Hermans term at `s = Q*₂/2π` with
`Q*₂ = q / erf(1.06·q·Rg2/√6)³`, pyIrena at the raw q (so `B/s⁴` diverges
at low Q). Igor builds the level-3 power law on `Q*₃` from Rg3 with 1.06 for
P3 ≤ 3, pyIrena from Rg2 with 1.0. Igor has a switch for whether level 2
cuts off level 3, pyIrena always cuts off. With the registry defaults pyIrena
gives 7058 at Q = 0.002 where the Igor formula gives 1.09. Probe
`core_b/sf1.py`.

**Why it is a question.** Igor may itself be wrong. Jan will not port Igor
literally without knowing which model is correct: check the source papers
for the hybrid Hermans/Unified model, decide, then fix one or both codes and
add a validation row (there is none today).

---

## Core-shell particles: which volume does the volume fraction refer to?

*Raised 24-12-2026 with the year-end code review, finding 18. Jan the same
day.*

**Today.** One convention, stated at `core/form_factors.py` ("VOLUME
CONVENTION"): `scale` is the volume fraction of the whole particle, core plus
all shells, and number densities divide by that volume. Finding 18 fixed the
shapes that broke this convention (core-shell-shell, spheroids), so pyIrena
is now consistent with itself.

**Why it is a question.** Users disagree about what "the particle volume" of
a core-shell particle is. When the core has the solvent's contrast some count
only the shell, some the core, some core plus shell. Igor Irena let the user
declare it for core-shell and other non-obvious shapes. pyIrena has no such
choice.

**Things to check before deciding.** How Igor offers the choice and stores it,
which quantities it changes (volume fraction, number density, specific
surface), and how a choice would be recorded in saved results so old files
keep their meaning.

---

## Smaller GUI items from the year-end review (finding 37)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md`. Jan wants
these done in a separate session where the GUI can be seen before and after,
to understand the details — do not batch them into another fix.*

- **SAXS Morph can abort the process when closed during a 3D calculation.** `saxs_morph_panel.py:538–583, 1694–1704`. The panel waits 2 s, then is deleted with a running thread. Inspection.
- **Sizes "Fit All" judges its pre-fit steps by searching the status label text.** `sizes_panel.py:2391–2473`. A failed background pre-fit goes on to the size fit with the old values. Fit All is what Series runs for Sizes.
- **Modeling report loses its data summary.** `modeling_panel.py:3613–3619` reads `_q`, `_I`, `_dI`, which exist only on the worker classes. Rechecked.
- **Simple Fits discards its quality metrics**, so the report never has them. `simple_fits_panel.py:1744, 1950`.
- *(Fixed 24-12-2026 with review #7: residuals now use the repaired σ, unscaled without σ.)* **Unified stored residuals divide by the unrepaired σ**, so a zero puts infinity in the file. `unified_fit.py:4183–4193` and the same code in `batch/unified.py:163–166, 346–349`. Without uncertainties the stored residuals and stored χ² differ by a factor of 400.
- **Sizes can drop an endpoint placed exactly on a data Q** because of a log round trip. `sizes_panel.py:330–339`.
- **Data Manipulation never re-reads a file once loaded**, including after Refresh or a change of file type. `data_manipulation_panel.py:1159–1170`.
- **AI advisor.** Closing the dialog during a request freezes the GUI for up to 3 s. The prompt always says the background is not fixed. The χ² sent is from the last fit even after edits. A stored key cannot be cleared from the dialog. Keys themselves are handled correctly: keyring or environment only, never logged.
- **`plot_saxs` forces the Agg backend for the whole process**, which stops later figures showing in Jupyter. `plotting/plot_saxs.py:125–128`.
- **Window geometry.** An infinite coordinate raises. An oversized rectangle is restored unchanged. `window_state.py:139–205`.
- **Contrast panel density field has 4 decimals**, so gas densities round to 0.0002 or to zero, and zero is treated as vacuum. `contrast_panel.py:594–596`.
- **Modal message boxes inside fit paths** block an unattended Series run. `simple_fits_panel.py:1695`, `carbon_fit_panel.py:1736`, `modeling_panel.py:3376`.
- **A non-converged Unified fit counts as a Series success.** Extends #12 (fixed: the result now carries `converged`, which Series does not yet read).

---

## Scientific conventions to settle against Igor (year-end review finding 52)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md`. Jan wants
each of these considered and evaluated carefully. None should change without a
comparison against Igor Irena on real data; a change that shifts a number is a
regression unless Igor agrees.*

- **Size Distribution samples the form factor at bin centres only.** `form_factors.py:257–273`. With 40 log bins a smooth lognormal recovers a volume fraction 6 % low at χ²/M = 31. Averaging over each bin gives 0.3 % low at χ²/M = 1.02. This may also explain the frequent "χ² target not achievable" fallback. The reviewer recalls that Igor integrates over the bin width; that is from memory and needs checking. Probe `planning/2026-year-end-review-probes/core_a/p5.py`. (Finding 17, fixed, already integrates the *distribution* over bins with `bin_integrals`; this item is about the form factor inside the G matrix.) Once decided, add a validation row for Size Distribution with 40 log bins.
- **Radius is written under Igor wave names that say diameter.** `io/igor_names.py:326–328`, `io/h5xp_extractor.py:381–393`. If Irena reads those waves as diameters, exported sizes are off by 2 and densities by ½.
- **Size Distribution "Rg" is a volume-weighted RMS radius**, not a radius of gyration. It matches Igor. Consider relabelling it.
- **Modeling derived volume fraction** treats the scale as φ(1−φ), while the number distribution treats it as φ. Scale 0.2 gives 0.276.
- **Rebin is log-log interpolation, not binning.** 5000 points to 200 discards data and leaves σ at the single-point value. Igor averages.
- **Teubner-Strey has four parameters for three degrees of freedom**, as in Igor. A fit started at twice the true values stays there and reports 0.3 % uncertainties. The derived correlation length and spacing are correct.
- **Modeling pseudo-Voigt** mixes a Gaussian and a Lorentzian of different full width. WAXS uses a common width.
- **Fractal Monte Carlo intensity with polydispersity** weights every primary sphere equally.

---

## Code structure and housekeeping from the year-end review (section F)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md` section F
and "Housekeeping". The quick items were done the same day (see CHANGELOG);
these need real work, a decision, or carry risk of breaking scripts.*

### Release checklist (1.4.0, prepared 25-12-2026)

Version bumped (`pyproject.toml`, `conda/meta.yaml`, AGENTS.md header), CHANGELOG
dated, validation report regenerated with commit and library versions (195 of 195
scored rows pass; only the degenerate Debye-Bueche Prefactor/Eta pair moved). What
is left:

- Merge the `fix/year-end-review-1-5` PR once CI passes, after a GUI smoke test on
  Windows (the panel changes were tested headless only).
- Tag `v1.4.0` and publish the GitHub release; `publish.yml` builds from a clean
  checkout, so the stale `dist/` in the working copy (1.1.0 artefacts, untracked)
  does not matter, but delete it before any local build.
- Fill the `sha256` in `conda/meta.yaml` from the release tarball.
- **Validation rows for fixed findings** (after the release is fine): a slit-smeared
  Unified case with Qmin near 1e-4 (#14) and core-shell-shell with a number
  distribution (#18). The Hybrid Hermans and 40-log-bin Size Distribution rows are
  acceptance checks of open questions; they are listed with those questions above
  and in finding 52 below, not here.

### Decisions needed

- **Batch result shapes.** Unified and Sizes return `None` on failure, the others a dict (all now carry `output_file`, #42). Making them uniform changes what user scripts test for.
- **Unified-only API tool names.** `get_residuals`, `get_chi_squared`, `save_fit` read as shared tools. Since #48 they return `WRONG_MODEL` on other sessions; renaming them breaks saved agent prompts and MCP clients.
- **`_qt.py` PyQt6 fallback.** House rule is PySide6 only: remove it or write the reason next to it. Removing touches `diagnostics.py` too: `OPTIONAL_DEPENDENCIES` lists PyQt6 as "Qt bindings (fallback)", the doctor reports "OK: Qt bindings available" when only PyQt6 loads, and `PYTHON_MIN` is still (3, 9) against the house floor 3.10.
- **Tests location.** Tests live in `pyirena/tests/`; the house layout is top-level `tests/`. Either move them (imports such as `pyirena.tests.…`, conftest, CI paths) or write the reason in `pyproject.toml`.
- **Carbon contrast fallback without the contrast libraries.** Found 25-12-2026 when the
  CI core job (no `periodictable`/`xraydb`) failed a Carbon batch test. With
  `contrast_mode='auto'`, `carbon_density.xray_sld_per_gram` swallows the ImportError
  and returns NaN, and `CarbonFitModel` then quietly uses `contrast_porod_manual` /
  `contrast_micropore_manual` (287). Intensities differ by 3–20 % on the default model.
  This has been there since the Carbon model was added (b13b8c1, 21-09-2026). It affects
  only a bare `pip install pyirena`: the `gui`, `mcp` and `zmq` extras all pull in
  `contrast`. The NaN fallback is meant for a formula being typed in the GUI. Decide
  whether a missing library should raise (or warn and record the fallback in the result)
  rather than reuse the manual values. The test skips without the libraries until then.
- **Ruff `UP` and `B`.** House standard, not enabled here: about 1700 hits, 1500 auto-fixable — a large diff best done right after a release. Read the `zip()` calls without `strict=` by hand (#45 was one) and the five `B023` closures over loop variables in `core/reporting.py:200–215`.

### Larger refactors

- **`tabulate_results` (Data Selector) is ~480 lines of hand-kept column lists with magic counts.** A per-tool table of header and getter removes the alignment risk and makes adding Carbon trivial. Check first whether `api/aggregate.py` already does this (PLAN.md "Very long functions").
- **23 functions exceed 200 lines**; longest `sizes_panel._create_control_panel` (783) and `core/reporting._build_report` (688). Split when touched (PLAN.md).
- **Data Explorer recurses every subfolder on the GUI thread** (`hdf5viewer/file_tree._dir_has_hdf5`). On the SSHFS drive this freezes the window; needs a background scan. (The listing itself no longer stats files with the wrong suffix.)
- **One decision, several copies** — consolidations still open from the section F table:
  - σ ≤ 0 or missing: `fit_data.prepare_fit_arrays` plus own rules in Simple Fits, Modeling, WAXS, Carbon and SAXS Morph (with 15 and 37).
  - Cursor range on a new file: Simple Fits, Carbon and WAXS keep their own rule (`gui.q_range_ui.clamp_q_range` serves the rest).
  - Background jobs: `FitJobRunner`, Modeling's own threads, Morph's `_CalcWorker`.
  - Data Merge builds its config twice (preview against batch).
  - Single-level Unified intensity and Q*: three copies in `unified.py`, Q* again in Simple Fits and Modeling (with 16).
  - Peak shapes: Modeling, WAXS and Carbon (with 52).
  - Log-log interpolation: Data Merge, Data Manipulation, SAXS Morph.
