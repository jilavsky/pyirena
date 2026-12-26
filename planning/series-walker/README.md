# Series walker: step a tool through a folder of data, with the GUI open

Started 30-11-2026. Decisions taken 30-11-2026 (§7). **Status:** P−1 (three
stale-result fixes) merged to `main` 30-11-2026. P0–P5 implemented on branch
`feature/series-walker` (§8). Manual testing done by Jan on macOS, Windows
and Linux (§5 item 6); merged to `main` 30-11-2026. Afterwards the drawer was
made to open whenever the Data Selector hands over more than one file.

## 1. The problem

There are three ways to get data into an analysis tool today, and none of them
fits the most common real task: *fit a series of 10–200 related files, watch
each fit, and step in when the model goes wrong.*

| Path | Good for | Missing |
|---|---|---|
| Data Selector → **Tool (GUI)** | one file, full control | every next file costs: go to the Data Selector, select, click the tool button |
| Tool panel → **Open…** / drag-drop | one file from an odd place | the same, plus a file dialog every time |
| Data Selector → **Tool (script)** | many files, unattended | you never see a fit, so you cannot judge whether the model choice is right until afterwards (Tabulate / Graph) |

Wanted in between: pick a folder, order it with the rules users already know,
then go through the files with **one click (or no click) per file**: load,
and optionally fit, and optionally store, with the tool's own graphs updating.
It also needs an unattended mode: run the selected files with a delay, GUI
visible, stop at any time.

Hard constraint: **close to zero change in how the current GUI looks and
behaves for someone who never uses this.**

**Precedent: Irena's Scripting Tool** (confirmed by Jan, 30-11-2026). In Igor
it was the only way to process a series, and being able to watch the fits go
by turned out to be genuinely useful. It offered "start from the last fit" or
"reset to a default" before each fit. This feature keeps that behaviour. The
user-facing name is **Series**, because "script" already means headless in the
Data Selector.

## 2. What the code already gives us (findings)

The survey found most of the machinery in place. That is why this can be
small.

1. **One load entry point in every tool.** All six fitting panels (Unified,
   Size Distribution, Modeling, Simple Fits, WAXS Peak Fit, Carbon) and SAXS
   Morph embed `gui/data_loading.DataFileLoaderRow`. Its
   `load_path(path)` runs the same text→NXcanSAS conversion, the multi-dataset
   picker and the unit handling as the Open button, then emits `data_loaded`,
   which each panel already routes to its own `set_data`. **A walker can load
   a file into any tool with `panel.data_loader.load_path(path)`, with no
   per-tool loading code.** The Data Selector's seven near-identical
   `launch_*` methods do not need touching.
2. **Folder listing, filtering and sorting are already shared logic.**
   `core/file_types.files_in_folder`, `gui/file_filter.filter_names` (regex
   filter) and `core/file_sorting.sort_names` (name / temperature / time /
   order / pressure / order+frame) are what the Data Selector uses. The walker
   list is these three calls. Same rules, same results, no new sort code.
3. **Fits already run off the GUI thread.** Five panels use
   `gui/fit_worker.FitJobRunner`. Modeling has its own `_FitWorker` QThread.
   A walker must therefore *wait for a callback*, never block, and never loop
   on `processEvents()` (house rule).
4. **Settings survive a data change.** `set_data` keeps the panel's
   parameters, so the next fit starts from the previous result. Unified also
   keeps its Q cursors, clamped to the new data. That is the "chain" behaviour
   a series wants, for free.
5. **A uniform state snapshot exists.** Every panel has `_collect_state()` /
   `_apply_state(dict)`, enforced by `tests/test_gui_state_contract.py`. They
   restore parameters and the cursor Q range. That gives "reset to the starting
   setup before each fit" without any per-tool code, still to be verified per
   panel (§6 P0).
6. **Store is mostly quiet.** The six fitting tools' *Store in File* report
   success in the status bar and open a dialog only on errors. That is
   compatible with an unattended run. SAXS Morph's save asks for a filename
   every time, so it is out of scope.
7. **All six fitting panels have the same shape:** one horizontal `main`
   splitter (controls | graphs) registered with `install_window_state`, and
   the loader row at the top of the controls. A generic drawer can attach the
   same way to all of them.

### Pre-existing bugs found on the way, which the walker would expose

These exist today, but nobody walking file to file by hand hits them often. A
walker in "Load only" mode followed by a manual *Store* would hit them every
time. **Fix them first, as their own small PR, independent of this feature.**

- **Modeling stores the previous file's result into the new file.**
  `ModelingPanel.set_data` does not clear `_last_result` or disable
  *Store in File*. Load file A → Fit → load file B → Store writes A's model
  curve (`model_q`, `model_I`), parameters and χ² into B. This produces wrong
  numbers silently.
- **Unified stores the previous file's χ².** `UnifiedFitPanel.set_data` does
  not clear `fit_result` (only `__init__` does). Store after loading a new file
  without fitting skips the "no fit yet" prompt and writes the old χ².
- (Behaviour, not a bug, but it matters here.) **WAXS Peak Fit loads stored
  peaks on `set_data`** when the file already has results. In a walk, chaining
  from the previous file is silently replaced by that file's stored peaks.
  Decided (§7 Q5): the walk refits with the current tool setup.

Sizes, Simple Fits and Carbon clear `fit_result` in `set_data`, which is
correct.

## 3. Options

**Key point:** every option needs the same two things from each tool: "start
your fit and tell me when it finished, and whether it succeeded" and "store,
and tell me whether it worked". Options differ only in *where the list and
the options live*. So the per-tool cost is the same in every option, and the
choice of host is purely UX. The host can be changed later without touching
the tools again.

### A. Pull-out drawer at the left of each tool (your suggestion) ← recommended

A small toggle button (`«` / `»`) on the existing loader row opens a drawer to
the left of the controls, inside the tool window:

```
┌─ Series ───────────┐┌─ Unified Fit controls ─┐┌─ graphs ───────────────┐
│ Folder [....] [..] ││ [file.h5      ][Open…][«]                          │
│ Type [HDF5 ▾]      ││                         │                        │
│ Filter [60C|0[12]] ││  ... unchanged ...      │                        │
│ Sort  [Order ▾]    ││                         │                        │
│ ┌────────────────┐ ││                         │                        │
│ │✓ S01_25C  χ²1.1│ ││                         │                        │
│ │✓ S02_30C  χ²1.3│ ││                         │                        │
│ │▶ S03_35C       │ ││                         │                        │
│ │  S04_40C       │ ││                         │                        │
│ └────────────────┘ ││                         │                        │
│ On click:          ││                         │                        │
│ (•) Load           ││                         │                        │
│ ( ) Load + Fit     ││                         │                        │
│ ( ) Load+Fit+Store ││                         │                        │
│ Start fit from:    ││                         │                        │
│ (•) previous result││                         │                        │
│ ( ) starting setup ││                         │                        │
│ [◀ Prev] [Next ▶]  ││                         │                        │
│ Delay [2.0] s      ││                         │                        │
│ [Run selected ▶▶]  ││                         │                        │
│ ☐ continue on fail ││                         │                        │
└────────────────────┘└─────────────────────────┘└────────────────────────┘
```

- Closed by default. For a user who never opens it, the only change is one
  small button on the loader row.
- Opening it widens the window by the drawer width when the screen allows
  (and narrows it again on close), so the tool's own layout is not squeezed.
- The drawer sits beside the splitter (wrapped in an HBox), **not inside it**,
  so the saved splitter geometry in `window_state` keeps its two panes and
  existing users' saved layouts still restore.
- Pros: it stays with its tool, there are no lost windows, the list sits next
  to the fit it drives, and each tool remembers its own folder and options.
- Cons: windows that are already wide (Unified's minimum is 1200 px) get
  wider. On a laptop screen the drawer may have to take width from the
  controls.

### B. Companion window per tool

The same widget in a separate small window that opens docked to the tool
window's left edge.

- Pros: no layout change in the tool at all, and the tool window's width is
  unchanged.
- Cons: window management. On macOS, Qt `Tool` windows hide when the app is
  inactive. On multi-monitor setups the companion gets separated or lost, and
  z-order fights with the tool window. Users already juggle a Data Selector, a
  tool and graph windows.

### C. Inside the Data Selector: a third button per tool, "(GUI series)"

- Pros: the list, folder, sort and filter already exist there, and it has
  "script" next to it, so the mental model is simple.
- Cons: the Data Selector is already 2,958 lines (on PLAN.md's split list),
  and this would add seven more buttons plus an options group whose home is
  unclear (your own concern). The user has to watch two windows: the list in
  one, the fit in the other. "Next" clicks happen far from the graph being
  judged. It also needs the same per-tool hooks as A.

### D. Run the batch first, then review the stored fits

Run the existing script batch, then step through the stored results.

- Pros: it reuses the batch runner unchanged.
- Cons: it does not meet the main wish. You cannot correct the model mid-series
  and continue from there. It is a useful *complement* (the Data Selector
  graph and Tabulate already do part of it), not the answer. **Rejected as the
  main path.**

### Recommendation

**A, built as an engine plus a widget**, so the Data Selector can hand over
its selection to it (see P4) without becoming the host. That gives most of
C's convenience ("select 30 files in the Data Selector, open Unified, they
are already in the drawer in the same order") at almost none of C's cost.

## 4. Design (option A)

### 4.1 New code: `pyirena/gui/series/` (about 600–800 lines)

| Module | What | Notes |
|---|---|---|
| `controller.py` | `SeriesWalker(QObject)`: a state machine with no widgets. Steps: load → (reset) → fit → (store) → delay → next. | Driven by callbacks and `QTimer.singleShot`. No blocking, no `processEvents`. Signals: `file_started`, `file_finished(path, ok, summary)`, `run_finished`. `stop()` takes effect after the current step, because a scipy fit cannot be interrupted (same limitation as `FitJobRunner`). |
| `drawer.py` | `SeriesDrawer(QWidget)`: folder row, type, filter, sort, list with a per-file status column, the action radio group, start-from radio group, Prev/Next, delay, Run/Stop. | Uses `file_filter`, `file_sorting`, `file_types`, `file_drop` (a folder dropped on the drawer sets it), `set_button_role`. List rows show ✓ / ✗ / ▶ and a short summary (χ²). The tooltip carries the failure message. |
| `host.py` | `SeriesHostMixin`, plus `attach_series_drawer(panel, splitter, tool_key)`. | The mixin holds the generic parts. The attach helper wraps the splitter, adds the toggle button to `panel.data_loader`, and persists open/closed and the options in `StateManager` under `series_<tool_key>`. |

Defaults when the drawer first opens: the Data Selector's current folder,
file type, sort and filter (read from the `data_selector` state keys), so it
shows the order users already see there.

### 4.2 Per-tool change: about 10–25 lines per panel, six panels

```python
class UnifiedFitPanel(SeriesHostMixin, SlitSmearingMixin, QWidget):
    _series_fit_method = "run_fit"                 # what "Fit" means for this tool
    _series_store_method = "store_results_to_file"

    # in __init__, one line, after the splitter is built:
    attach_series_drawer(self, main_splitter, "unified_fit")

    # in _finish_fit (success) and _fit_failed / early returns:
    self._series_notify(ok, message)               # no-op when no walk is running
```

The mixin supplies these:

- `series_load(path)`: `self.data_loader.load_path(path)`, generic.
- `series_fit(done)`: stores `done`, calls the tool's fit method, then checks
  that a job actually started (`self._jobs.busy`; Modeling overrides with its
  worker). If the fit method returned early (no data, bounds violation, too
  few points), the walker gets a failure with the status-bar text instead of
  waiting for ever.
- `series_store()`: calls the store method. The six store methods gain a
  `return True/False`. Their button wiring ignores return values, so nothing
  changes for the button.
- `series_snapshot()` / `series_restore(snap)`: `_collect_state()` /
  `_apply_state()`, for "start fit from: starting setup".

"Fit" per tool. Each one is what the user's own Fit button does, so walking
and clicking give the same numbers:

| Tool | Fit action | Note |
|---|---|---|
| Unified | `run_fit` | limit walking (fit-runner D1) |
| Size Distribution | `fit_all_action` | power-law/background pre-fits when checked, as batch does (D4) |
| Modeling | `run_fit` | own worker, so it overrides `_series_busy` |
| Simple Fits | `_run_fit` | |
| WAXS Peak Fit | `_run_fit` | the walker loads with stored-peak restore suppressed (§7 Q5); needs an opt-out flag on `set_data` / `_try_load_stored_results` |
| Carbon | `_run_fit(n_mc_runs=0)` | |

### 4.3 Small shared change: `gui/data_loading.py`

Add an optional `data_path` / chooser argument to `load_data_file` and
`read_nxcansas_with_picker` (existing callers are unchanged). For a file with
several datasets, the walker asks once on the first file ("use this dataset
for the rest of the series") and then passes the remembered path. Without
this, an unattended run would stop at the picker on every file.

Error and confirmation dialogs (load errors, re-convert prompt) stay modal.
A modal dialog naturally **pauses** the walk because the timer chain waits.
After it closes, the file is marked failed and the run pauses, or continues
when "continue on failure" is ticked.

### 4.4 Behaviour rules

- **Manual mode.** Clicking a file (or Prev/Next, or ↑/↓ + Enter) runs the
  selected action on that one file. While a step runs, the list is disabled
  and the clicked row is highlighted, so a click cannot start a second fit.
- **Run selected.** The highlighted files run in list order, with the delay
  between files (a delay of 0 is allowed), and a Stop button. Between files
  the user may edit parameters in the tool. The next fit uses them, which is
  the point of watching.
- **Store mode is visually marked** (orange `warn` role on the radio group or
  Run button), because a click then writes into a data file.
- **Store writes where the Store button writes** (`get_output_filepath`; the
  same file for NXcanSAS, overwriting this tool's previous results group) and
  embeds the GUI state as `_pyirena_config`, as now. Every stored file records
  the settings it was fitted with.
- **Closing the tool mid-run** stops the walker. The panel's existing
  `closeEvent` / `FitJobRunner.shutdown` already handle a running fit.
- **No new numbers.** The walker calls the panel's own fit and store. A file
  fitted by the walker must give bit-identical stored results to the same
  file fitted by clicking Fit then Store with the same starting state. That
  is the main test (§5).

### 4.5 Explicitly not in v1

- Monte-Carlo uncertainty per file. Could be a checkbox later; MC is slow and
  `mc_uncertainty_policy` rules apply.
- "Pause if reduced χ² > X". Cheap once the summary exists; good v2.
- SAXS Morph, Fractals, Contrast, Data Merge, Data Manipulation. Merge needs
  file pairs, Morph's save is interactive, and the others are not series tools.
- Sub-folders and Igor-import sources: the drawer lists one folder, like the
  Data Selector.

## 5. Testing

The walker adds no core maths, so the risk is *orchestration*: the wrong file
paired with the wrong result, stale state, a hang waiting for a callback that
never comes. The tests target exactly those.

1. **Controller unit tests (headless, fake host).** A fake host whose
   load/fit/store succeed, fail, return early or raise. Check the step order,
   Stop between and during steps, the delay, continue-on-failure versus pause,
   restore-before-fit, and that a fit that never starts does not hang.
2. **Contract test `tests/test_gui_series_contract.py`.** It follows the
   pattern of `test_gui_fit_worker_contract.py`. Every registered fitting
   panel must use the mixin, name existing fit/store methods, call
   `attach_series_drawer`, and call `_series_notify` on both the success and
   the failure path. This catches a seventh tool added later without it.
3. **Offscreen integration, one per tool (six), on `testData/Scripting`
   fixtures, 3 files each:**
   - Walk with Load+Fit+Store versus a manual `set_data` → fit → store on
     copies of the same files: stored `entry/<tool>_results` must be
     identical.
   - The **pairing check**: after the walk, every file's stored results must
     belong to *that* file. Compare the stored data checksum or point count
     with the file's own data. This is the check that catches the Modeling
     stale-result class of bug.
   - "Starting setup" mode: every file starts from the same snapshot, so
     results must not depend on walk order (walk forward and backward, then
     compare).
   - Where a batch config exists for the fixture, compare "starting setup"
     walk results with `pyirena.batch` on the same config, and record any
     differences. Expected to agree after fit-runner D1–D4. A difference is a
     GUI/batch divergence to investigate (see `batch_gui_flag_divergence`),
     not something to paper over.
4. **Regression tests for the two pre-existing bugs** (§2), in their own PR:
   load A, fit, load B, store → B must not contain A's result.
5. **Unchanged guards:** full `pytest`, `validationData/run_validation_report.py`
   stays at 195/195 (no core change is expected),
   `scripts/sync_raised_buttons.py` check, and the Qt/plot/table/state
   contract tests.
6. **Manual checklist (macOS + Windows):** drawer open and closed with a saved
   window geometry from 1.3.x (layout must restore unchanged); a laptop-size
   screen; a folder with text files (conversion prompt); a multi-dataset HDF5;
   a folder on an SSHFS drive (`open_h5`); a 100-file unattended run with
   delay 0 (memory flat, no leaked threads); closing the tool mid-run; ⌘W
   mid-fit.

## 6. Phases

| Phase | Content | Done when |
|---|---|---|
| **P−1** (separate PR, now) | Fix Modeling `_last_result` and Unified `fit_result` stale-on-load, with tests | regression tests green |
| **P0** (spike, half a day) | Verify per panel: `_apply_state` restores parameters and Q range without side effects (Unified's `_apply_state` touches `filepath`; Sizes defers its cursor range to `_pending_cursor_q_range`); list every early return in the six fit methods; list every modal on load/fit/store | a table in this file; design adjusted if a panel does not fit |
| **P1** | `controller.py` + fake-host tests | unit tests green, no panel touched |
| **P2** | `drawer.py`, `host.py`, `data_loading` dataset choice; **Unified only** (pilot) | Jan uses it on a real series; feedback folded in |
| **P3** | The other five panels + contract test + integration tests | all six green offscreen |
| **P4** (optional) | Data Selector hand-off: its `launch_*` passes the selected files to `panel.set_series_files(paths)`, so the drawer opens on that selection in that order. Refactor the seven `launch_*` copies into one helper while touching them | selection arrives in order |
| **P5** | `docs/tools/series-walker.md` (+ `HELP_TARGETS`), mention in each tool page, `module-map.md`, CHANGELOG, screenshots | `sphinx -W` clean |

Size: about 700 new lines, about 15–25 per panel, about 400 lines of tests.
No new dependency, no saved-file format change, no core/io/batch/api change.

## 7. Decisions (Jan, 30-11-2026)

| # | Question | Decision |
|---|---|---|
| Q1 | Host | **Drawer in the tool window (A).** A separate window gets lost when several tools are open, which is common. The Data Selector is too cumbersome. |
| Q2 | Start each fit from | **Both, as in the Scripting Tool**: "previous result" (default, what users expect) or "starting setup" (reset to the snapshot taken when the run starts). The snapshot uses the generic `_collect_state` / `_apply_state`. If P0 finds a panel where that is unsafe, ship the panel with chain-only and record why here. |
| Q3 | Failure in an unattended run | **Pause**, with "continue on failure" as an option. |
| Q4 | Click with Load+Fit+Store | **Stores immediately**, with Store mode coloured as a warning. |
| Q5 | WAXS file with stored peaks | **Refit with the current tool setup** (peaks, Q range, model) and overwrite the stored results when Store is selected. Reason: a user analysing one Q range with one peak set, then another Q range with different peaks, cannot do that if each file's saved peaks replace the current setup. The walker loads with stored-peak restore suppressed. |
| Q6 | Scope | **The six fitting tools.** |
| Q7 | Name | **Series.** |
| Q8 | Data Selector hand-off (P4) | **In the first release.** |

Follow-up, decided 25-12-2026 (Jan): the current setup wins everywhere. A
plain Open / drag-and-drop / Data Selector load of a WAXS file with stored
peaks asks ("Use stored peaks" / "Keep current setup", default Keep) when the
panel already has peaks, and restores silently when it has none. The Q range
follows the same choice and is otherwise kept across files.

## 8. Implementation notes (30-11-2026)

What P0 found, and where the build differs from §4.

| Finding | Consequence in the code |
|---|---|
| WAXS `set_data` also kept the cached last fit, and Store wrote its σ into the next file | Third stale-result bug, fixed on `main` with the other two (P−1) |
| Every panel clears its result attribute on load and sets it only on a successful fit (after P−1) | Fit success is judged generically, with no callback threaded through the fit code: the panel is idle and holds a *new* result object (`SeriesHostMixin.series_fit_outcome`). This covers early returns, error dialogs and exceptions |
| Modeling has its own fit thread, not `FitJobRunner` | `_fit_pending` flag, set at worker start and cleared first in both finish slots; `ModelingPanel.series_fit_busy` |
| WAXS caches failed fits as the last result | `_series_result_ok` checks `success` |
| Modeling and Simple Fits have no `_apply_state` | `series_restore` uses their Load Setup path (`StateManager.update` + `load_state`) |
| Restoring the starting setup *after* loading overrode each file's slit settings | Order is restore → load → fit, so each file's own data still decide slit smearing and the cursor clamp |
| A starting setup taken before any data were loaded had no Q range, so results depended on walk order (found by the forward/backward test) | The drawer refuses to remember a setup until data are loaded, and says why |
| WAXS `plot_data` resets the cursors to the full data range on every load; the stored-peak restore had been hiding this | `WAXSPeakFitPanel.series_load` keeps the current Q range, clamped to the new data. A plain Open… is unchanged; added to `planning/TODO.md` |
| `StateManager.save()` writes the whole in-memory copy, so a panel saving early would revert other tools' newer settings | The drawer writes its options into the panel's manager *and* to disk through a freshly loaded manager that changes only the `series` section |
| Closing the tool mid-fit drops the fit's callbacks, so the walker would wait for ever | `SeriesWalker.abort()`, called from a Close-event filter the drawer installs on its panel; no change to any `closeEvent` |
| Restoring "drawer open" at launch would widen the window again each session | The drawer is shown without resizing at launch; the window is resized only on a user toggle |

Tests: `test_series_controller.py` (fake host), `test_series_panels.py`
(offscreen, all six tools: Series = by hand bit-for-bit, pairing, forward =
backward with the starting setup, load-only writes nothing, WAXS keeps the
current setup, Data Selector hand-off), `test_gui_series_contract.py`
(source-level wiring), `test_gui_new_data_clears_fit.py` (P−1).

Not done, by decision or for later: Monte-Carlo per file, "pause if χ²ᵣ > X",
a live trend plot of chosen parameters (feature candidate #3), and a Sphinx
build of the new guide (Sphinx is not in the dev environment).
