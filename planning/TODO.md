# Open questions — need thinking, not code

Questions where the code is easy and the hard part is deciding **what users
expect**. Each one needs a decision (ideally after asking a few users) before
anyone writes code. This is not the feature wish list
(`feature-candidates/`), not half-built work (`unfinished/`), and not the
refactor/decided-against record (`PLAN.md`). When a question is decided,
record the decision where the code will cite it and remove it here.

---

## Modeling radius grid: make it accurate by default?

*Found 26-12-2026 while building the core-shell-shell validation dataset
(finding 18). Jan: "something I forgot to think about"; keep the default for
now, decide later. Probes: `planning/modeling-grid-probes/` (`scope.py`,
`advice.py`; they `exec` `proto.py`, run from that folder).*

**Today.** A Modeling size-distribution population is integrated on Igor's
grid (`distributions.generate_radius_grid` = `IR2L_GenerateRadiiDist`):
points in equal steps of the distribution's *cumulative probability*, with
`tail_precision` (Igor "R dist neglect tails", default 0.01) cut off at each
end, and Igor's bin widths (`form_factors.bin_widths` =
`IR1R_BinWidthInRadia`, end bins at full width). The intensity weights large
particles by ~R³ (volume distribution) or ~R⁶ (number distribution), so the
cut upper tail carries a real part of the scattering. Max deviation of the
Modeling curve from an independent integral at the true parameters
(log-normal, median 60 Å):

| case | 200 bins / 0.01 (default) | 200 / 1e-3 | 1000 / 1e-4 | 2000 / 1e-6 |
|---|---|---|---|---|
| sphere, volume, σ 0.25 | 3.3 % | 1.2 % | 0.3 % | 0.7 % |
| sphere, volume, σ 0.4 | 9.7 % | 1.7 % | 0.5 % | 2.5 % |
| sphere, number, σ 0.25 | 13.7 % | 2.9 % | 1.0 % | 2.8 % |
| sphere, number, σ 0.4 | 42.5 % | 15.3 % | 3.7 % | 8.3 % |
| core-shell-shell, number, σ 0.25 | 9.7 % | 2.4 % | 0.8 % | 2.0 % |
| core-shell-shell, number, σ 0.4 | 35.2 % | 11.3 % | 2.2 % | 7.4 % |

The curve is low (mostly at low Q); a fit compensates by shifting the
distribution (core-shell-shell, number, σ 0.25: σ +6.5 %, Rg −3.3 %, χ²_red ≈ 3
on every noise draw). It does not converge: below ~1e-4 the end bins of the
equal-probability grid become very wide and, counted at full width, push the
error up again. Igor has the same algorithm and default (and 50 points by
default), so Irena results carry the same bias. The existing validation
datasets did not show it (volume distributions, σ ≤ 0.3; the README calls it
"grid truncation, 1–2 %").

**Done 26-12-2026.** `SizeDistPopulation.tail_precision` (GUI "Neglect
tails", API option, saved in state and result files) beside `n_bins`, as in
Igor. Docs give 1e-4 with 1000 bins for broad or number distributions.

**To decide.** Whether to change the default grid so it is accurate without
user action, accepting that results move away from Igor's and existing fits
shift (most for broad and number distributions). Candidates to study across
distribution types (log-normal, Gauss, Schulz-Zimm, LSW…), shapes and widths:
cut the tails on the intensity- or volume-weighted distribution instead of
the plain one (N·V¹ with 0.001 tails gave ≤ 1.2 % on the core-shell-shell
number case at 200 bins); half-width end bins (trapezoid); or a log-spaced
grid over the weighted support. Also whether Size Distribution's fixed user
grid has an equivalent problem (it should not: it does not cut tails).

---

## Code structure and housekeeping from the year-end review (section F)

*Moved here 24-12-2026 from `planning/2026-year-end-code-review.md` section F
and "Housekeeping". The quick items were done the same day (see CHANGELOG);
these need real work, a decision, or carry risk of breaking scripts.*

### Validation rows for fixed findings

- Core-shell-shell with a number distribution (#18): dataset
  `modeling_coreshellshell_number` added 26-12-2026; the Irena values (Jan, in
  Igor Modeling II with R dist neglect tails 1e-4 and as many points as Igor
  allows, see "Modeling radius grid" above) are still to be entered in
  `validationData/irena_values.csv`.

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
