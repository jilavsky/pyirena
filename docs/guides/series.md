# Fitting a series in the GUI (Series drawer)

The **Series** drawer steps a fitting tool through the files of a folder while
the tool stays open, so you can watch every fit. Each click loads the next file
and, if you choose, fits it and stores the result. You can also run a whole
selection with a pause between files. It fills the gap between opening files
one at a time (**Tool (GUI)** in the Data Selector, or **Open…** in the tool)
and the headless **Tool (script)** batch, which fits everything without showing
you a single fit.

Irena users know this as the **Scripting Tool**. The difference is that the
drawer lives in the tool's own window.

The drawer is in Unified Fit, Size Distribution, Modeling, Simple Fits, WAXS
Peak Fit and the Carbon model.

## Opening it

Click **« Series** at the right end of the tool's *Data file* row. The drawer
opens at the left of the window, which widens to make room. **» Series**
closes it again. The tool remembers whether the drawer was open, along with
the folder and options.

If you open the tool from the Data Selector with several files selected, the
drawer opens and lists that folder with those files already selected, in the
Data Selector's sort order, ready for **Run selected**. With a single file
selected the drawer stays as you left it.

## The file list

| Control | What it does |
|---|---|
| **Folder…** | Folder to list. You can also drop a folder (or a file in it) on the drawer. It starts at the Data Selector's folder. |
| File type | HDF5, text, or all supported files. |
| **Refresh** | List the folder again. |
| Filter | Same filter as the Data Selector: plain text or a regular expression, case-insensitive. |
| Sort | Same sort orders as the Data Selector (name, temperature, time, order number, pressure, order + frame). Starts with the Data Selector's choice. |
| List | Click a file to run the selected action on it. Shift/Ctrl-click selects several files without running anything. ↑/↓ and Enter work too. |

Each file shows how it went: ▶ while it runs, ✓ when done (with the reduced
χ² of its fit), ✗ when it failed. Hover over a file to see the reason for a
failure. A fit the tool accepted but whose optimiser stopped before it
reported convergence (usually at its evaluation budget) counts as done and is
stored, as the Fit button would do. It shows "— not converged" after its χ²,
and the run summary counts these fits, so you can check them.

## What a click does

| Option | Action |
|---|---|
| **Load** | Load the file into the tool, exactly as **Open…** does. |
| **Load + Fit** | Load, then run the tool's own **Fit**. |
| **Load + Fit + Store** | Load, fit, then **Store in File**. The fit is written into that data file, replacing this tool's previous results in it. The option is shown in orange because every click writes a file. |

"Fit" is what the tool's main fit button does. In Size Distribution it is
**Fit Cmplx. Bckg. & Sizes**, which runs the checked power-law and background
pre-fits first, as the script batch does. In the Carbon model it is **Fit**
without Monte Carlo. A file is stored only after its fit succeeded.

## Where each fit starts

| Option | Meaning |
|---|---|
| **previous result** | The next fit starts from the parameters on screen, which are the previous file's fitted values. This is what happens when you fit files by hand, and it is the default. |
| **starting setup** | Before every file, the tool is reset to the setup it had when you chose this option (or pressed **Remember current**). Every file is then fitted from the same start, so a bad fit cannot carry over into the next file. |

Set up the fit on a loaded file first (model, parameters, Q range, cursors),
then choose **starting setup**. The drawer refuses to remember a setup before
data are loaded, because there would be no Q range to remember. The starting
setup is kept until you close the tool.

The Q range carries over from file to file in both modes. It is clamped to
each file's data range.

**WAXS Peak Fit:** a series always refits every file with the peaks, Q range
and background currently in the tool. Peaks already stored in a file are
**not** loaded, so you can re-analyse a folder with a different peak set or Q
range. Opening a single file with stored peaks (Open…, drag-and-drop, Data
Selector) asks whether to use them or keep the current setup.

## Running a selection

1. Select the files (Shift/Ctrl-click, or hand them over from the Data Selector).
2. Set **Delay**, the pause between files in seconds, long enough to look at
   each fit.
3. Press **Run selected ▶▶**. It turns into **Stop**.

**Stop** takes effect after the current step. A fit that has already started
finishes first, because the fitting routines cannot be interrupted. Between
files you may change the tool's settings, and the next fit uses them.

By default a run **pauses at the first file that fails** to load, fit or
store, so you can fix the setup and run the remaining files. Tick
**Continue after a failed file** for an unattended run that goes on. During a
run, messages that the tool would show in a box ("Load data first", "Fit
failed", "Could not save") go to its status line and to the file's entry in
the list instead, so they do not stop the run. Simple Fits, the Carbon model
and Modeling do this. The other tools may still show a box; the run waits
until you close it.

Closing the tool stops a run.

## Multi-dataset files

When a file holds several SAS datasets, the drawer asks which one to use the
first time. It then uses the dataset at the same location in every following
file, and asks again only if a file has no such dataset. The choice is
forgotten when you change folders.

## Compared with the script batch

| | Series drawer | **Tool (script)** in the Data Selector |
|---|---|---|
| You see each fit | yes | no |
| Settings come from | the tool on screen | `pyirena_config.json` |
| You can correct the setup mid-series | yes, between files | no |
| Speed | one file at a time, with drawing | fastest |
| Results written to | each data file (Store) | each data file |

Both write the same results group into each file. Use the drawer to find and
check the setup on a few files, export it with **Export Parameters**, then run
the script batch on hundreds of files if you need speed.
