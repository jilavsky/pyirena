# Open questions — need thinking, not code

Questions where the code is easy and the hard part is deciding **what users
expect**. Each one needs a decision (ideally after asking a few users) before
anyone writes code. This is not the feature wish list
(`feature-candidates/`), not half-built work (`unfinished/`), and not the
refactor/decided-against record (`PLAN.md`). When a question is decided,
record the decision where the code will cite it and remove it here.

---

## Code structure and housekeeping from the year-end review (section F)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md` section F
and "Housekeeping". The quick items were done the same day (see CHANGELOG);
these need real work, a decision, or carry risk of breaking scripts.*

### Validation rows for fixed findings

- A slit-smeared Unified case with Qmin near 1e-4 (#14).
- Core-shell-shell with a number distribution (#18).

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

- **23 functions exceed 200 lines**; longest `sizes_panel._create_control_panel` (783) and `core/reporting._build_report` (688). Split when touched (PLAN.md).
- **One decision, several copies** — consolidations still open from the section F table:
  - σ ≤ 0 or missing: Modeling (GUI) and SAXS Morph moved to the shared rule 26-12-2026. Simple Fits, WAXS and Carbon keep a fallback that only direct core calls reach (GUI, batch and API run `prepare_fit_arrays` first); remove when touched.
