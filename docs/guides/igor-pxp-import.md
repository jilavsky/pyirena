# Importing Igor Pro Packed Experiments (.pxp / .h5xp)

The **Import Igor Experiment** tool lets you bring data from an Igor Pro
packed experiment (`.pxp` — legacy binary, or `.h5xp` — modern HDF5
packed-experiment) into pyIrena for analysis. Each USAXS, SAXS, or WAXS
sample in the experiment becomes a stand-alone NXcanSAS `.h5` file that
any pyIrena tool (Unified Fit, Size Distribution, Modeling, …) can open
directly.

The tool is available three ways:

| Mode             | How to launch                                                          |
|------------------|------------------------------------------------------------------------|
| Interactive GUI  | **Data Processing & Reference → Import Igor Experiment…** in the Data Selector |
| Python API       | `from pyirena.batch import igor_to_nexus`                              |
| CLI              | `python -m pyirena.io.pxp_to_nexus legacy.pxp -v`                       |

The format is detected from the file extension; the same interface
handles both `.pxp` and `.h5xp`.

---

## Contents

1. [When to use this tool](#when-to-use-this-tool)
2. [What gets exported](#what-gets-exported)
3. [GUI walkthrough](#gui-walkthrough)
4. [Output folder layout](#output-folder-layout)
5. [Python API](#python-api)
6. [CLI reference](#cli-reference)
7. [Wave-name and folder-name conventions](#wave-name-and-folder-name-conventions)
8. [Wave-note metadata](#wave-note-metadata)
9. [Limitations](#limitations)
10. [Troubleshooting](#troubleshooting)

---

## When to use this tool

Use it whenever your reduced 1-D scattering data lives in an Igor Pro
experiment (`.pxp` or `.pxt`) and you want to analyse it in pyIrena
without going back to raw detector files.

Typical scenarios:

- **Legacy archives** — years of USAXS/SAXS/WAXS data reduced with the
  original Igor pipeline, stored as one `.pxp` per beamtime.
- **Quick triage** — somebody hands you an Igor experiment with 30
  samples; you want to fit Unified or size distributions to all of them
  in one go without manual export.
- **Round-tripping** — combine with the existing **Export to Igor**
  (h5xp writer) for Python → Igor → Python workflows.

The reverse direction — exporting pyIrena results *into* an Igor `.h5xp`
packed experiment — is documented in
[Data Explorer](../tools/data-explorer.md).

## What gets exported

For each sample folder the tool recognises (see [conventions](#wave-name-and-folder-name-conventions)),
one NXcanSAS `.h5` file is written containing:

| Dataset                        | Source wave                                   | Notes                                  |
|--------------------------------|-----------------------------------------------|----------------------------------------|
| `entry/<sample>/sasdata/Q`     | `DSM_Qvec` (USAXS) or `R_Qvec` (SAXS/WAXS)    | units = `1/angstrom`                  |
| `entry/<sample>/sasdata/I`     | `DSM_Int`  or `R_Int`                          | units = `1/cm`                        |
| `entry/<sample>/sasdata/Idev`  | `DSM_Error` or `R_Error`                       | always written; generated when the folder has no error wave (below) |
| `entry/<sample>/sasdata/Qdev`  | `DSM_dQ`                                       | written only when the source wave exists |
| `entry/sample/*`               | parsed from `NXSampleStart…End` in the note    | when present                          |
| `entry/instrument/*`           | parsed from `NXInstrumentStart…End`            | wavelength is hoisted to `entry/instrument/beam/incident_wavelength` |
| `entry/notes/*`                | everything else from the wave note             | preserved verbatim                    |

Samples whose folders **don't** contain a recognised Q/I pair are
skipped — typically these are "blank" / "raw" folders that were never
desmeared or reduced.

**Cleaning.** Each curve is checked as it is written, with the rule every
fit uses:

- points with non-finite Q or I, or Q ≤ 0, are dropped;
- an uncertainty that is ≤ 0 or non-finite becomes `|I| × fraction`;
- a folder with Q and I waves but **no error wave** is imported with σ
  estimated from the data (since 1.5.0; before, `|I| × fraction`; see
  [Data without uncertainties](uncertainty-estimate.md)). How is written as
  attributes on `Idev` (`uncertainty_source`, `uncertainty_note`, …);
- points with I ≤ 0 are **kept**. Igor folders often hold
  background-subtracted data, where negative intensities at high Q are
  real; dropping only the negative half of the noise biases a fitted
  background. (Text import drops I ≤ 0 because there it is mostly
  beamstop zeros.)

`fraction` is *Data Selector → Configure → Text File Options → Fallback
uncertainty fraction*, the same setting text import uses
(`igor_to_nexus(error_fraction=…)` in scripts). What was done is written to
the file (`source.conversion_notes`, and `source.error_fraction` when
uncertainties were generated) and shown in the summary row.

## GUI walkthrough

1. Open the Data Selector (`pyirena-gui`).
2. Click **Import Igor Experiment…** in the *Data Processing &
   Reference* group (purple button).
3. Pick the `.pxp` file in the file dialog.
4. In the import dialog:
   - **Output folder** — defaults to `<pxp_stem>_data` next to the input.
   - **Techniques to export** — three checkboxes (USAXS / SAXS / WAXS),
     all on by default.
   - **Overwrite existing files** — off by default; an unused suffix
     (`_2`, `_3`, …) is appended to keep both copies if the target
     filename exists.
5. Click **Import**. Extraction runs synchronously (a 16-MB legacy
   experiment with 50+ samples finishes in 1–2 s on a typical laptop).
6. A summary dialog reports the per-technique tally and offers to load
   the output folder as the current data folder, so you can start
   analysing immediately.

## Output folder layout

A 60-sample APS USAXS experiment with all three techniques produces:

```
legacy_2024_data/
├── USAXS/
│   ├── Sample01.h5
│   ├── Sample02.h5
│   └── ...
├── SAXS/
│   ├── Sample01.h5
│   └── ...
└── WAXS/
    ├── Sample01.h5
    └── ...
```

If your Igor experiment uses nested sub-folders for in-situ runs
(e.g. `root:SAXS:heater_run_42:step_03:Sample01`), the importer
**mirrors** that depth in the output:

```
legacy_2024_data/
└── SAXS/
    └── heater_run_42/
        └── step_03/
            └── Sample01.h5
```

This preserves the organisation you already chose in Igor — useful when
the folder names encode experimental conditions you care about.

## Python API

```python
from pyirena.batch import igor_to_nexus

result = igor_to_nexus(
    igor_file="legacy.pxp",       # or "modern.h5xp" — format auto-detected
    output_folder=None,           # default: <stem>_data next to input
    techniques=["USAXS"],         # default: None = all present
    overwrite=False,              # default: append _2, _3, …
    verbose=True,
)

print(f"Wrote {result['n_written']} files to {result['output_folder']}")
for f in result['files']:
    if f['status'] != 'ok':
        print(f"  {f['status']}: {f['source']} — {f['message']}")
```

> **Deprecated alias**: `pyirena.batch.pxp_to_nexus()` is kept as a
> thin wrapper around `igor_to_nexus()` so existing scripts continue
> to work. New code should prefer `igor_to_nexus`.

Returned dict:

| Key                       | Type     | Meaning                                                                 |
|---------------------------|----------|-------------------------------------------------------------------------|
| `success`                 | bool     | always `True` if the function returns                                    |
| `output_folder`           | str      | absolute path of the output folder                                       |
| `n_written`               | int      | number of `.h5` files successfully written                               |
| `n_skipped`               | int      | sample folders that didn't have a recognised wave triple                 |
| `n_errors`                | int      | sample folders that failed during file write                             |
| `n_unparseable_records`   | int      | wave records in the `.pxp` that igor2 couldn't decode (usually 0–1)      |
| `files`                   | list     | per-folder dicts with `source`, `output`, `technique`, `n_points`, `status`, `message` |

Returns `None` only if the input path does not exist.

## CLI reference

```
python -m pyirena.io.pxp_to_nexus PXP [-o OUTPUT] [-t TECHNIQUE] [--overwrite] [-v]
```

Options:

| Flag              | Meaning                                                                |
|-------------------|------------------------------------------------------------------------|
| `-o, --output`    | Output folder. Default: `<pxp_stem>_data` next to the input.           |
| `-t, --technique` | Only export this technique. Repeat for multiple (e.g. `-t USAXS -t SAXS`). |
| `--overwrite`     | Overwrite existing output files instead of appending `_2`, `_3`, …     |
| `-v, --verbose`   | Print a per-file summary table.                                        |

Exit status is 0 if all files wrote successfully, 1 otherwise.

## Wave-name and folder-name conventions

The recognition tables are **data-driven dicts at the top of
`pyirena/io/pxp_to_nexus.py`** — you can extend them in-place if your
group uses different conventions.

### Top-level folder → technique

```python
TECHNIQUE_FOLDERS = {
    "USAXS":         "USAXS",
    "SAXS":          "SAXS",
    "WAXS":          "WAXS",
    "Imported SAXS": "SAXS",
    "SAS":           "SAXS",
    "Imported":      "SAXS",
}
```

Matching is case-insensitive. The folder name **inside** Igor (e.g.
`root:Imported SAXS:...`) is what's checked.

### Per-technique wave triples (.pxp)

```python
WAVE_PICKERS = {
    "USAXS": [
        ("DSM_Qvec",   "DSM_Int",    "DSM_Error",  "DSM_dQ"),      # desmeared
        ("Q_<folder>", "R_<folder>", "S_<folder>", ("dQ_<folder>", "w_<folder>")),
        ("SMR_Qvec",   "SMR_Int",    "SMR_Error",  "SMR_dQ"),      # slit smeared
    ],
    "SAXS": [
        ("R_Qvec",     "R_Int",      "R_Error",    None),
        ("Q_<folder>", "R_<folder>", "S_<folder>", ("dQ_<folder>", "w_<folder>")),
    ],
    "WAXS": [ ... same as SAXS ... ],
}
```

Each entry is `(Q_name, I_name, Err_name, dQ_name_or_None)`. The
importer tries the entries in order; the first one whose Q, I, and
Err waves all exist in a sample folder wins. dQ is optional — if the
named wave isn't there, `Qdev` is simply omitted from the NeXus file.

**Wave names are matched case-insensitively**, as in Igor, so Nika's
"Use QRS Names" output imports whether it was saved as `q_/r_/s_` or
`Q_/R_/S_`.

The dQ slot may list alternatives; the first present wins. Nika stores
per-point Q resolution in `w_<folder>`, which is written as the
sample's Q resolution (`Qdev`). pyIrena does not use it in fits yet; it
is kept for other consumers.

**Slit-smeared USAXS (`SMR_*`)** is handled the way Matilda writes it.
The importer reads the slit length from `SlitLength=` in the `SMR_Int`
wave note:

- **Desmeared and slit-smeared waves in the folder:** the file gets the
  desmeared curve as its default entry plus a `<sample>_SMR` entry with
  the smeared curve, per-point `dQw` and the slit length `dQl`.
  pyIrena's "Slit smeared data" selector then loads either.
- **Slit-smeared waves only** (desmearing not run): the file holds the
  smeared curve with `dQl`, so pyIrena's tools smear the model.

Slit-smeared data without a positive `SlitLength` is never written: an
SMR-only folder is reported as an error, and in a mixed folder only the
desmeared entry is written (with a warning in the log). Without `dQl`,
fits would treat smeared data as pinhole data. The same applies to
`.h5xp` imports.

### Per-technique wave triples (.h5xp)

```python
WAVE_PICKERS_H5XP = {
    "USAXS": [
        ("q_<folder>", "r_<folder>", "s_<folder>", "dq_<folder>"),
        ("Q",          "R",          "S",          "dQ"),
    ],
    "SAXS":  [ ... same shape ... ],
    "WAXS":  [ ... same shape ... ],
}
```

The literal token `<folder>` is replaced with the sample folder name at
lookup time, matching the two conventions emitted by
`pyirena.io.h5xp_writer.write_iq_data`:

- lowercase suffixed: `q_<folder>`/`r_<folder>`/`s_<folder>`/`dq_<folder>`
  — the per-sample-folder default
- uppercase plain: `Q`/`R`/`S`/`dQ` — older Igor-side exports

### Extending the pickers

To add a new pattern, append a tuple (case does not matter):

```python
WAVE_PICKERS["SAXS"].append(
    ("MyQ_<folder>", "MyI_<folder>", "MyErr_<folder>", None),
)
```

Pickers whose Q name starts with `SMR_` are treated as slit smeared
and need `SlitLength` in the intensity wave note.

## Wave-note metadata

Igor wave notes carry per-wave metadata as `key`/`value` pairs. The
separator depends on format:

- **.pxp** files use `key=value;` (equals sign)
- **.h5xp** files use `key:value;` (colon)

The parser auto-detects the separator on a per-note basis, so the same
metadata extraction code handles both formats identically.

The APS USAXS pipeline (.pxp) wraps NeXus-style metadata in sentinel
markers:

```
DATAFILE=03_31_run.dat;DATE=2026-03-31 12:22:05;COMMENT=Sample01;
Nexus_attributesStartHere;
NXUserStart;...;NXUserEnd;
NXSampleStart;name=Sample01;thickness=4;temperature=20;NXSampleEnd;
NXInstrumentStart;name=APS USAXS;wavelength=0.5904;NXInstrumentEnd;
NXMetadataStart;...;NXMetadataEnd;
Nexus_attributesEndHere;
SlitLength=0.024;NumberOfSteps=100;...
```

The parser maps these to NXcanSAS as follows:

| Marker pair                                  | Lands in              |
|----------------------------------------------|-----------------------|
| `NXSampleStart` … `NXSampleEnd`              | `entry/sample/<key>`  |
| `NXInstrumentStart` … `NXInstrumentEnd`     | `entry/instrument/<key>` |
| `NXUserStart` … `NXUserEnd`                  | `entry/notes/user_<key>` |
| `NXMetadataStart` … `NXMetadataEnd`         | `entry/notes/<key>`   |
| `DATAFILE=...` (top-level)                   | `entry/title` + `entry/notes/DATAFILE` |
| `DATE=...` (top-level)                       | `entry/start_time` + `entry/notes/DATE` |
| `COMMENT=...` (top-level)                    | `entry/title` (only if no DATAFILE) |
| Any other top-level `key=value`              | `entry/notes/<key>`   |

The `instrument.wavelength` value is also hoisted into the canonical
NXcanSAS location `entry/instrument/beam/incident_wavelength` so that
downstream tools find it at the spec-mandated path.

Bare wave-level annotations (`units=...`, `long_name=...`, `Wname=...`)
are dropped — they describe the wave itself, not the sample or
instrument.

## Limitations

- **Reduced 1-D data only.** 2-D detector frames, calibration tables,
  and Igor procedure files are ignored. The goal is to bring
  analysis-ready I(Q) into pyIrena, not to fully round-trip an entire
  Igor experiment.
- **No analysis-result import.** Fits stored in Igor (Unified, Size
  Distribution, etc.) are *not* parsed. Re-fit them in pyIrena using
  the imported NeXus files — that way the results are stored in the
  pyIrena schema and can be browsed by the HDF5 Viewer.

### Long folder and wave names in `.pxp` (Igor 8+) — needs `igor2 >= 0.5.16`

Igor Pro 8 and later allow names up to 255 characters, but a `.pxp`
stores anything longer than **31 characters** differently: long folder
names in their own record type (101 instead of 9), and long-named waves
in binary-wave version 7 (the short header field then holds only the
placeholder `:wave name too long:`). `igor2`, the underlying parser,
reads long folder names since **0.5.15**
([AFM-analysis/igor2#30](https://github.com/AFM-analysis/igor2/pull/30))
and long wave names since **0.5.16**
([#33](https://github.com/AFM-analysis/igor2/pull/33)). pyIrena requires
0.5.16, so names such as `AMC_25_crystalline_04_07_26_10min_0036`
import like any other. Long wave names matter for Nika QRS data, whose
wave names embed the folder name: any SAXS/WAXS folder longer than 29
characters produces wave names over 31.

An older `igor2` does not fail on such a file. It drops the long-named
waves and puts the contents of long-named folders into the parent
folder, so samples would go missing or be written under the wrong name.
pyIrena therefore refuses to import a `.pxp` with `igor2` older than
0.5.16 and says how to upgrade:

```bash
pip install -U "igor2>=0.5.16"
# or
conda install -c conda-forge "igor2>=0.5.16"
```

If upgrading is not possible, save the experiment from Igor Pro as
`.h5xp` (**Data → Save Data → Save Experiment As Packed HDF5
Experiment...**, or `SaveExperiment /P=path "Filename.h5xp"`) and import
that instead. The HDF5-based format has no name-length restriction.

Tested from `.pxp` with Igor Pro experiments containing long USAXS
folder names (including spaces), SAXS folders of 22, 30 and 58
characters with matching long QRS wave names, liberal (quoted) folder
and wave names, and slit-smeared-only USAXS. Everything imported. The `.h5xp` route has no name restrictions
either.

### Other quirks

- **One unparseable record per file is normal.** Wavemetrics' `igor2`
  parser occasionally fails on a single text or dependency-formula
  wave per experiment. These never carry I(Q) data, so the result is
  cosmetic: a `Note: 1 wave record(s) could not be parsed` line in
  the summary. Safe to ignore.
- **Per-sample vs per-technique layouts both work.** If your samples
  live under `root:USAXS:`, `root:SAXS:`, `root:WAXS:`, the importer
  produces one file per sample under the matching technique folder.
  If your samples instead live at root level (`root:Sample01/...`)
  with USAXS/SAXS/WAXS waves all inside the same folder — common for
  in-situ time series — the importer recognises this and emits one
  file per distinct curve. Each Q/I pair is written once: generic names
  (`Q_/R_/S_<folder>`, `q_/r_/s_`, `R_Qvec/R_Int/R_Error`) go to
  **SAXS**, and `DSM_*`/`SMR_*` to USAXS. Earlier versions wrote a
  generic curve three times, once per technique.

## Troubleshooting

**"0 files written" but the experiment definitely has samples** —
your folder layout probably doesn't match `TECHNIQUE_FOLDERS`. Open
the `.pxp` in Igor and check the top-level folder names. If they're
e.g. `MyData_USAXS`, `MyData_SAXS`, add them to the dict.

**Sample folders show up as skipped** — they don't contain the
expected wave triple. Likely causes:

- It's a "blank" folder that holds raw detector counts only (intended
  behaviour — these are correctly skipped).
- The reduction pipeline used a different wave-name convention. Add
  a tuple to `WAVE_PICKERS` for the relevant technique.

**"igor2 is required" ImportError** — install it: `pip install igor2`
(or `pip install -e ".[gui]"` to get the full pyIrena stack).
`igor2` is a hard dependency now and is pulled in automatically by
both `pip install pyirena` and `environment.yml`.

**Imported files don't appear in the Data Selector** — the importer
already calls the same NXcanSAS locator (`find_matching_groups`) that
pyIrena's reader uses, so this shouldn't happen. If it does, file an
issue with one of the offending `.h5` files attached.
