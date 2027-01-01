# AGENTS.md

Orientation file for AI agents working in this repository. Read this first; it
tells you *where* things are and *what rules apply*, not what every function
does. For details, follow the pointers into `docs/`. `CLAUDE.md` is a pointer
to this file, so there is one map rather than one per agent.

Two companions, both kept deliberately shallow so they survive ordinary
development:

- **`docs/developer/module-map.md`** — one line per module. Use it when you know *what*
  you are looking for but not *where* it lives.
- **`docs/developer/adding-features.md`** — the master checklist for changing
  or adding anything, including a whole new tool.

Last update date: 01-01-2027 ; version: 1.5.0

pyIrena is a Python port of the Igor Pro **Irena** small-angle scattering
package (SAXS/SANS/USAXS analysis). Coded almost entirely by Claude; planned,
specified, debugged and validated by Jan Ilavsky. Scientific correctness
outranks everything else in this codebase.

---

## 1. Commands

```bash
pip install -e ".[all]"      # dev install (gui + gui3d + mcp + plotting + dev)
pytest                       # full suite (testpaths = tests)
pytest tests/api     # api/mcp layer only
ruff check pyirena/          # lint (line-length 100, config in pyproject.toml)
pyirena-gui                  # launch the main GUI
pyirena-mcp                  # run the MCP server (stdio)
pyirena-zmq                  # run the ZMQ service (JSON over REQ/REP, port 9865)

python validationData/generate_validation_data.py   # rebuild the synthetic
                                                    # validation data + manifest
python validationData/run_validation_report.py      # fit it all, write
                                                    # VALIDATION_RESULTS.md/.csv

/opt/miniconda3/envs/pyirena/bin/sphinx-build -W --keep-going -b html docs /tmp/pyirena-docs
                                                    # build the docs site, zero warnings
```

Build the docs with the `pyirena` env's `sphinx-build`, not a separate docs
env: `docs/reference/api.md` imports `pyirena` (autodoc). The Sphinx stack is
deliberately not in `environment.yml`, which users install from. If
`sphinx-build` is missing, run
`/opt/miniconda3/envs/pyirena/bin/python -m pip install -r docs/requirements.txt`
(the pins need Python 3.13).

Console entry points are declared in `pyproject.toml` under
`[project.scripts]` — that is the authoritative list, don't duplicate it here.

Test data lives in `testData/`. Synthetic data with *exactly known* parameters,
used to validate the analysis maths and to compare pyIrena with Igor Irena,
lives in `validationData/` — see `docs/developer/validation.md`. Tests must not require a
display; Qt-dependent tests mock dialogs (see `tests/api/conftest.py`).

---

## 2. Architecture — the layer stack

**This is the most important section. Every analysis tool in pyIrena is built
from the same seven layers.** Learn the stack once and you can find anything.

| Layer | Path | Responsibility | May import |
|---|---|---|---|
| **core** | `pyirena/core/<tool>.py` | All math + a serialisable model object | numpy, scipy only |
| **io** | `pyirena/io/nxcansas_<tool>.py` | Save/load results into NXcanSAS HDF5 at `entry/<tool>_results`, embedding GUI state as `_pyirena_config` | h5py, core |
| **gui** | `pyirena/gui/<tool>_panel.py` | Thin Qt shell over the core object; full control state round-trips through `StateManager` | Qt (via `gui/_qt.py`), core, io |
| **batch** | `pyirena/batch/<tool>.py` | Headless execution of the same core from a dict or JSON config section | core, io |
| **api** | `pyirena/api/` | Stable, JSON-serialisable facade for AI/scripting; read access plus `api/control/` for interactive fitting sessions (all six fitting tools) | core, io |
| **mcp** | `pyirena/mcp/server.py` | Protocol wrapper exposing `pyirena.api` to MCP clients | api |
| **zmq** | `pyirena/zmq/` | ZMQ service exposing `pyirena.api` to a remote orchestrator as JSON request/reply | api, pyzmq (lazy) |
| **plotting** | `pyirena/plotting/` | Headless matplotlib rendering | core, matplotlib |

**The golden rule:** all state lives in the core model object and flows
`dict → JSON → HDF5` unchanged. A control that exists only as a Qt widget will
not survive scripting, batch runs, or setup restore — that is a bug, not a
limitation.

The layer stack is the *target* architecture and older tools do not all reach
it yet. Core serialisation is `to_dict`/`from_dict` and now exists for Unified
Fit, Sizes, Modeling, Simple Fits, WAXS Peak Fit and the Carbon model
(plus `from_panel_params`
in `core/unified.py` and `population_from_dict` in `core/modeling.py`, which
own the translation from the panel's historical key names); SAXS Morph,
Contrast, Merge, Manipulation and Fractals still serialise in their io/gui
layers. `tests/test_core_serialization.py` holds the round-trip and
old-file tests. Panel state methods, by contrast, are now uniform
(`save_state`/`load_state` public, `_collect_state`/`_apply_state` private) and
enforced by `tests/test_gui_state_contract.py`. Follow
`docs/developer/adding-features.md` for anything new. HDF5 group names are
mostly `entry/<tool>_results` but not mechanically derived — Simple Fits writes
`entry/simple_fit_results`. Check `pyirena/io/nxcansas_<tool>.py` rather than
assuming.

Two cross-cutting consumers read the saved HDF5 groups rather than the core
objects:

- `pyirena/gui/data_selector/` — graphing, reports, CSV tabulation
- `pyirena/gui/hdf5viewer/` — trend plots, Igor-experiment export
  (via `io/h5xp_extractor.py` + `io/igor_names.py`)

Support modules that are not tools: `pyirena/state/` (StateManager, setup
save/restore), `pyirena/core/form_factors.py`, `distributions.py`,
`fit_metrics.py`, `smearing.py`, `feature_detect.py`, `similarity.py`,
`reporting.py` (the one Markdown report builder, shared by gui/api/batch),
`fmt_utils.py`, `file_sorting.py` (filename sort keys for every file browser),
`file_types.py` (data-file type table + folder listing).

### Layering invariants — do not break these

1. `core/`, `io/`, `api/`, `batch/`, `zmq/` **never import Qt.** Verify with
   `grep -rl "PySide6\|PyQt" pyirena/core pyirena/api pyirena/io pyirena/batch pyirena/zmq`
   — it must return nothing. `core/`, `io/`, `batch/` and `zmq/` are also
   matplotlib-free; `api/plotting.py` and `api/control/` are the only
   non-GUI modules allowed to use matplotlib, and they import it lazily inside
   functions and force the `Agg` backend.
2. All Qt imports go through `pyirena/gui/_qt.py` — never `from PySide6 import
   ...` directly, not even inside a function. It is PySide6 only (the PyQt6
   fallback was removed in 1.5.0). Missing a class? Add it to `_qt.py` and its `__all__`.
   `tests/test_gui_qt_contract.py` fails the build on a direct binding
   import anywhere in the package (tests included) and on a second `_qt.py`.
3. `pyirena.api` returns JSON-serialisable dicts only. No numpy scalars, no
   model objects, no file handles.
4. `from_dict()` must supply defaults for every field so that files written by
   older versions still load. Backwards compatibility of saved data is not
   optional.
5. Optional dependencies (GUI, 3D, MCP, plotting) must degrade gracefully —
   importing `pyirena` with no extras installed must work. See
   `tests/test_optional_dep_modules.py`.
6. **One dialect written, every dialect read; one envelope reader; one
   translator.** A tool's settings are written as `model.to_dict()` and
   nothing else. Older shapes are read forever — never write one again.
   `core/tool_config.py` owns *every* config→model path: `unwrap_config`
   for the wrapper, `build_setup` for the model. Do not add a second reader
   in a panel, a batch module or an api function, and do not hand-roll
   shape detection — `is_panel_level` / `unified_level_from_config` exist so
   the detection can only be half-written once.
   `tests/test_config_contract.py` enforces this and fails the build
   if a setting stops round-tripping. See `docs/guides/batch-api.md` for the
   user-facing description and `planning/config-dialects/` for the history.

   Three things in this codebase are called "config" and only the first two
   are the same idea. Keep them apart:

   | | What it is | Rule |
   |---|---|---|
   | **Settings** | `model.to_dict()` — what you need to fit again | Written in the core dialect, read in any |
   | **Results** | `entry/<tool>_results` datasets, and the `load_*_results()` dicts that mirror them | **Frozen.** `RgCutoff`, `correlated` etc. are the saved-file names; renaming one breaks every file and every Igor export |
   | **Reports** | `get_<tool>_config()` rows for an agent to read | Not replayable, by design |
7. **Open HDF5 files with `pyirena.io.h5open.open_h5`, never `h5py.File`.**
   HDF5 identifies an open file by its filesystem ID, and network drives
   (SSHFS-Win) give every file the same ID, so a plain `h5py.File` returns
   whichever file is already open, with no error. `open_h5` takes the same
   arguments. `tests/test_h5open.py` fails the build on a direct
   `h5py.File(` call outside the tests.

---

## 3. Tool map

Each analysis tool occupies one row. **When a tool is added, add a row — do not
restructure this section.** A blank cell means that surface does not exist yet
for that tool; that is often a legitimate gap worth fixing rather than a
deliberate choice.

| Tool | core | io | gui | batch | docs |
|---|---|---|---|---|---|
| Unified Fit | `unified.py` | `nxcansas_unified.py` | `unified_fit.py` | `unified.py` | `tools/unified-fit.md` |
| Size Distribution | `sizes.py` | `nxcansas_sizes.py` | `sizes_panel.py` | `sizes.py` | `tools/size-distribution.md`, `methods/size-distribution-methods.md` |
| Modeling | `modeling.py` | `nxcansas_modeling.py` | `modeling_panel.py` | `modeling.py` | `tools/modeling.md` |
| Simple Fits | `simple_fits.py` | `nxcansas_simple_fits.py` | `simple_fits_panel.py` | `simple.py` | `tools/simple-fits.md` |
| Fractals | `fractals.py` | `nxcansas_fractals.py` | `fractals_panel.py` | — | `tools/fractals.md` |
| SAXS Morph | `saxs_morph.py` | `nxcansas_saxs_morph.py` | `saxs_morph_panel.py` | `saxs_morph.py` | `tools/saxs-morph.md`, `methods/saxs-morph-method-comparison.md` |
| WAXS Peak Fit | `waxs_peakfit.py` | `nxcansas_waxs_peakfit.py` | `waxs_peakfit_panel.py` | `waxs.py` | `tools/waxs-peak-fit.md` |
| Carbon model | `carbon_fit.py` | `nxcansas_carbon_fit.py` | `carbon_fit_panel.py` | `carbon_fit.py` | `tools/carbon-fit.md` |
| Data Merge | `data_merge.py` | `nxcansas_data_merge.py` | `data_merge_panel.py` | `merge.py` | `tools/data-merge.md` |
| Data Manipulation | `data_manipulation.py` | `nxcansas_data_manipulation.py` | `data_manipulation_panel.py` | `manipulate.py` | `tools/data-manipulation.md` |
| Scattering Contrast | `scattering_contrast.py` | `contrast_io.py` | `contrast_panel.py` | — | `tools/scattering-contrast.md` |
| Slit Smearing | `smearing.py` | — | `slit_smearing_ui.py` | — | `methods/slit-smearing.md` |
| Feature Identifier | `feature_detect.py` | — | `feature_identifier.py` | — | `tools/feature-identifier.md` |
| Fit Quality Metrics | `fit_metrics.py` | `nxcansas_fit_quality.py` | `quality_display.py` | — | `methods/fit-quality-metrics.md` |

Paths are relative to `pyirena/core/`, `pyirena/io/`, `pyirena/gui/`,
`pyirena/batch/` and `docs/` respectively. Note that batch module names are
occasionally shortened (`simple.py`, `waxs.py`, `merge.py`).

---

## 4. Where to look

Start here rather than grepping. `docs/` is a Sphinx/MyST site published on Read the
Docs (<https://jilavsky-docs.readthedocs.io/projects/pyirena/>), split into
`getting-started/`, `tools/` (one page per window), `guides/`, `methods/`,
`reference/` and `developer/`; each section's `index.md` lists its pages by hand.
These are the pages that change how you should work.

| If you are… | Read |
|---|---|
| Looking for the module that does X | `docs/developer/module-map.md` (one line per module) |
| Adding *any* feature — start here, always | `docs/developer/adding-features.md` (master checklist of every integration surface) |
| Adding a **whole new tool** | `docs/developer/adding-features.md` § "Adding a whole new tool" + `tests/test_tool_registration.py` (add your row, then make it green) |
| Adding a form factor | `docs/developer/adding-form-factors.md` |
| Adding a structure factor | `docs/developer/adding-structure-factors.md` |
| Touching HDF5 read/write | `docs/reference/hdf5-nxcansas-structure.md` |
| Working on the api/MCP layer | `pyirena/api/README.md`, `docs/reference/ai-tools-reference.md`, `docs/guides/ai-integration.md` |
| Working on the ZMQ service (remote, JSON-only callers) | `docs/reference/zmq-service.md`, `planning/zmq-service/` |
| Deploying or testing the ZMQ service | `docs/developer/zmq-service-testing.md` (checklist) + `scripts/zmq_smoke_test.py` (pyzmq only, runs anywhere) |
| Writing or fixing tests | `docs/developer/testing.md` |
| Validating the maths, or comparing results with Igor Irena | `docs/developer/validation.md`, `validationData/README.md` |
| Working on batch/scripting | `docs/guides/batch-api.md` |
| Importing Igor `.pxp` files | `docs/guides/igor-pxp-import.md` |
| Loading or cleaning input data | `docs/guides/data-import-and-cleaning.md` |
| Packaging or release work | `docs/developer/distribution.md`, `.github/workflows/publish.yml` |
| Debugging a user's install/startup failure | `pyirena/diagnostics.py` (`pyirena-doctor`), `docs/getting-started/installation.md` |
| Understanding a specific GUI panel | `docs/tools/<page>.md` (see tool map above) |
| Adding a docs page, or wiring a Help button | `pyirena/_docs.py` (`HELP_TARGETS`, `docs_url()`; `tools/` page names are frozen once released), `docs/conf.py` (edit only its PER-PACKAGE block; the rest is the family template in `jilavsky-docs`), `tests/test_help_targets.py` |
| Working on the HDF5 Data Explorer | `docs/tools/data-explorer.md` |
| Reading scattering data through the stable io API | `docs/reference/scattering-io-api.md` |
| Looking for design intent on unfinished work | `planning/` (`unfinished/`, `fit-runner/`, `feature-candidates/`, `zmq-service/`, `ai-agent/`, `series-walker/`), `planning/TODO.md` (open questions about what users expect, to decide before coding) and `PLAN.md` (open items + decisions against). `config-dialects/` and `carbon-fitting/` are finished, kept as the design records the code cites by section |
| Asking "is this feature actually finished?" | `planning/unfinished/README.md` — work started and left half-built, where the tree and the docs disagree |

`docs/tools/data-selector.md`, `docs/getting-started/quickstart.md`, `docs/getting-started/python-quickstart.md` and
`docs/guides/scripting-unified-fit.md` are user-facing; consult them to keep terminology
consistent with what users see.

---

## 5. Conventions

**Scientific.** Q is in Å⁻¹ throughout unless a function's docstring says
otherwise. Intensity is cm⁻¹ (absolute) where calibration exists. Single-letter
names `I`, `l`, `Q`, `R` are idiomatic here and ruff's `E741` is disabled for
that reason — keep using the physics notation rather than renaming to
`intensity_array`. Preserve the Irena/Igor terminology users already know; when
an algorithm comes from Irena, say so in the docstring and keep the same
parameter names where practical.

**Code.** Line length 100. Google-style docstrings on public functions. Ruff
selects `E`, `F`, `W`, `I` with `E501`, `E741`, `E701`, `E702`, `E402`
intentionally disabled (see the comments in `pyproject.toml` — read them before
"fixing" a lint suppression). `UP` and `B` are house standard but not enabled
here yet; enabling them is a separate reviewable pass, not a drive-by. Type
hints where they help; `py.typed` is shipped. **Python 3.11 is the floor**
(`requires-python = ">=3.11"`, tested on 3.11/3.12/3.13), so `match`, PEP 604
`X | None` are fine — but existing modules use `Optional[X]`, so follow the
convention in the file you are editing rather than converting it.

**GUI.** One panel per tool, one file per panel. Panels are thin — if you are
writing a loop with numpy in a `*_panel.py`, it belongs in `core/`. Every panel
exposes the public pair `save_state()` / `load_state()`, with `_collect_state()`
/ `_apply_state(dict)` as the private halves; embedded components driven by a
parent expose `collect_state()` / `apply_state()` instead.
Shared UX behaviour comes from shared modules, never a local reimplementation:
filter boxes use `gui/file_filter.py`, file-list sorting uses
`core/file_sorting.py`, tables use `gui/table_utils.py`
(`attach_table_copy` / `enable_table_sorting` / `rows_to_csv_text`), plot export
uses `gui/plot_export.py` (`attach_plot_export`, or `make_sas_plot` with
`parent_widget`), text reports come from `core/reporting.py` via
`gui/report_buttons.py`, and fits / Monte-Carlo run off the GUI thread via
`gui/fit_worker.py` (`FitJobRunner`; never `processEvents()` in a loop). The full list is the "standard UX contract" in
`docs/developer/adding-features.md`; `tests/test_gui_table_contract.py`
and `test_gui_plot_contract.py` enforce it.

**Testing.** New math needs a test in `tests/`. New HDF5 fields need a
round-trip test in `test_nxcansas_roundtrips.py`. New api surface needs a test
in `tests/api/`. Tests must be headless and finish well inside the
300 s per-test timeout.

**Versioning.** `pyproject.toml` version is authoritative and the publish
workflow refuses to release if the git tag disagrees. Update `CHANGELOG.md` for
user-visible changes.

---

## 6. Working style in this repo

- Prefer editing the existing tool that already does 80% of the job over adding
  a parallel implementation. Duplication across the seven layers is expensive.
- When a change spans layers, work bottom-up: core → io → batch → gui → api.
  The core model object's `to_dict()` shape is the contract everything else
  depends on.
- Do not add dependencies without asking. The dependency set is deliberately
  small and split across extras.
- `temp/`, `testData/`, `validationData/`, `scripts/` and `planning/` are
  excluded from ruff and are not part of the shipped package. `scripts/` holds
  diagnostic one-offs, not supported tooling. `validationData/` is generated —
  edit `_spec.py` and re-run the generator rather than editing a data file or
  its `README.md` by hand.
- Ask before large refactors. The codebase is validated against Igor Irena
  results; a "cleaner" rewrite that shifts a numerical result is a regression.

---

## 7. Maintaining this file

This file is a map, not documentation. It is deliberately written at a level of
abstraction that survives ordinary development — most commits should require no
change here.

**Update it when, and only when:**

- a new analysis tool is added → add one row to §3 (and a row in
  `tests/test_tool_registration.py`, which is what actually enforces
  the wiring)
- a new top-level package appears under `pyirena/` → add one row to §2
- a layering invariant in §2 changes → fix the invariant list
- a command in §1 changes (test runner, lint tool, entry points)
- a new `docs/developer/*.md` guide is written → add one row to §4

**Do not add here:** function signatures, parameter lists, model formulas,
per-release notes, or anything already written in `docs/`. Those rot within
weeks and belong in the code or in `docs/`. A new *module* goes in
`docs/developer/module-map.md`, not here.

If §3 or §4 has drifted, regenerate just that table by listing the directories
rather than rewriting the whole file; `docs/developer/module-map.md` carries the command
that regenerates its own tables.
