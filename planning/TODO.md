# Open questions — need thinking, not code

Questions where the code is easy and the hard part is deciding **what users
expect**. Each one needs a decision (ideally after asking a few users) before
anyone writes code. This is not the feature wish list
(`feature-candidates/`), not half-built work (`unfinished/`), and not the
refactor/decided-against record (`PLAN.md`). When a question is decided,
record the decision where the code will cite it and remove it here.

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

## Scientific conventions to settle against Igor (year-end review finding 52)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md`.* All
other items were settled on 26-12-2026 (see CHANGELOG): form-factor bin
averaging (not needed), radius under Igor diameter names (fixed), Modeling
pseudo-Voigt (kept), true Rg, Modeling scale = Vf, averaging rebin, Fractals
points ∝ R³.

- **Teubner-Strey has four parameters for three degrees of freedom**, as in
  Igor. A fit started at twice the true values stays there and reports 0.3 %
  uncertainties. The derived correlation length and spacing are correct. Left
  for later (Jan, 26-12-2026).

---

## Code structure and housekeeping from the year-end review (section F)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md` section F
and "Housekeeping". The quick items were done the same day (see CHANGELOG);
these need real work, a decision, or carry risk of breaking scripts.*

### Validation rows for fixed findings

- A slit-smeared Unified case with Qmin near 1e-4 (#14).
- Core-shell-shell with a number distribution (#18).
- Hybrid Hermans, once that question above is decided.

### Follow-ups from finding 37 (fixed 26-12-2026)

- **`matplotlib.use("Agg", force=True)` in `api/plotting.py` and the
  `api/control/*` plot helpers** switches the backend for the whole process,
  as `plot_saxs` did. Harmless in the headless service, but it changes the
  backend of a Jupyter session that calls these functions.
- **Modal boxes in the store paths of Size Distribution, Unified Fit and WAXS**
  can still stop a Series run. Simple Fits, Carbon and Modeling use
  `SeriesHostMixin._tell_user`.

### Decisions needed

- **Ruff `UP` and `B`.** House standard, not enabled here: about 1700 hits, 1500 auto-fixable. Left out for now (Jan, 26-12-2026): many small changes with some risk. Read the `zip()` calls without `strict=` by hand (#45 was one) and the five `B023` closures over loop variables in `core/reporting.py:200–215`.

### Larger refactors

- **Report builders belong in core.** Each fitting panel builds its own
  `load_<tool>_results()`-shaped dict for `core.reporting` (`results_for_report`
  in the GUI); only Modeling has one in core (`modeling.result_to_report_dict`).
  Moving the other five to core would let the shared `export_fit_report`
  (api/control/common.py) give the full report for every tool instead of a
  Markdown rendering of the JSON for Sizes, Simple Fits, WAXS and Carbon.

- **`tabulate_results` (Data Selector) is ~480 lines of hand-kept column lists with magic counts.** A per-tool table of header and getter removes the alignment risk and makes adding Carbon trivial. Check first whether `api/aggregate.py` already does this (PLAN.md "Very long functions").
- **23 functions exceed 200 lines**; longest `sizes_panel._create_control_panel` (783) and `core/reporting._build_report` (688). Split when touched (PLAN.md).
- **Data Explorer recurses every subfolder on the GUI thread** (`hdf5viewer/file_tree._dir_has_hdf5`). On the SSHFS drive this freezes the window; needs a background scan. (The listing itself no longer stats files with the wrong suffix.)
- **One decision, several copies** — consolidations still open from the section F table:
  - σ ≤ 0 or missing: `fit_data.prepare_fit_arrays` plus own rules in Simple Fits, Modeling, WAXS, Carbon and SAXS Morph.
  - Cursor range on a new file: Simple Fits and Carbon keep their own rule (`gui.q_range_ui.clamp_q_range` serves the rest, WAXS since 25-12-2026).
  - Background jobs: `FitJobRunner`, Modeling's own threads, Morph's `_CalcWorker` (`fit_worker.detach_thread` serves the last when its window closes).
  - Data Merge builds its config twice (preview against batch).
  - Single-level Unified intensity and Q*: three copies in `unified.py`, Q* again in Simple Fits and Modeling (with 16).
  - Peak shapes: Modeling, WAXS and Carbon (with 52).
  - Log-log interpolation: Data Merge, Data Manipulation, SAXS Morph.
