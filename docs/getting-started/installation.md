# Installation Guide

## Requirements

- Python 3.11 – 3.13 (Python 3.14 is not yet recommended — many compiled-binding wheels are still flaky)
- conda (Anaconda or Miniconda) **or** pip

## Recommended: Conda Environment (one command)

The repository includes `environment.yml` which creates a complete conda
environment with all dependencies — including the GUI stack — in one step:

```bash
# Clone the repository
git clone https://github.com/jilavsky/pyirena.git
cd pyirena

# Create the environment and install pyirena in editable mode
conda env create -f environment.yml

# Activate
conda activate pyirena
```

That's it. The environment file installs Python and the scientific stack
via conda, then uses pip (inside conda) to install pyirena editable plus
the entire Qt6/GUI stack (PySide6, pyqtgraph, etc.) from PyPI. This
"conda for science, pip for Qt" split is intentional — see the warning
below.

### ⚠️ Do not mix conda-installed and pip-installed Qt

Never run `conda install pyside6` (or `pyqtgraph`) inside the pyirena env,
and do not add Qt packages to `environment.yml`'s conda dependencies. If
conda's `pyside6` and pip's `PySide6` end up coexisting, Windows will
fail at GUI launch with:

```
ImportError: DLL load failed while importing QtCore:
The specified procedure could not be found.
```

This is because `shiboken6` from one version pairs with Qt6 DLLs from the
other — the binaries don't match. Always let pip install the Qt stack
into a pyirena env. If you suspect a mix, see Troubleshooting below.

### Updating an existing environment

If the repository has been updated and new dependencies were added:

```bash
conda env update -f environment.yml --prune
```

### Removing the environment

```bash
conda env remove -n pyirena
```

---

## Alternative: pip install (no conda)

### From source (development mode)

```bash
git clone https://github.com/jilavsky/pyirena.git
cd pyirena

# GUI install (includes PySide6 + pyqtgraph)
pip install -e ".[gui]"
```

### Core only (no GUI)

```bash
pip install -e .
```

### Trying a pre-release (beta) version from PyPI

Beta releases (e.g. `1.2.0b1`) are published to PyPI ahead of a stable
release for early testing. `pip` ignores pre-releases by default, so pass
`--pre` explicitly:

```bash
pip install --pre "pyirena[gui]"
```

Or pin an exact version:

```bash
pip install "pyirena[gui]==1.1.0"
```

See [CHANGELOG.md](../changelog.md) for what changed, and report issues at
https://github.com/jilavsky/pyirena/issues.

---

## Dependencies

### Core (always required)

| Package | Version | Purpose |
|---------|---------|---------|
| numpy | ≥ 2.0 | Numerical arrays |
| scipy | ≥ 1.13 | Optimization, fitting |
| h5py | ≥ 3.0 | HDF5 / NXcanSAS file I/O |
| igor2 | ≥ 0.5.16 | Igor Pro `.pxp` / `.ibw` import |

### GUI (required to run the interactive GUI)

| Package | Version | Purpose |
|---------|---------|---------|
| PySide6 | ≥ 6.6 (not 6.7.x, 6.10.x) | Qt6 Python bindings |
| pyqtgraph | ≥ 0.13 | Fast scientific plotting |
| matplotlib | ≥ 3.3 | Additional plot export |

### Development / testing (optional)

| Package | Purpose |
|---------|---------|
| pytest ≥ 7.0 | Test runner |
| pytest-cov | Coverage reports |

---

## Verifying the Installation

```bash
# Check the package is importable
python -c "import pyirena; print('pyirena', pyirena.__version__)"

# Full environment + dependency report
pyirena-doctor

# Launch the GUI
pyirena-gui
```

---

## Troubleshooting

### Start with `pyirena-doctor`

```bash
pyirena-doctor
```

It reports the interpreter in use, every required and optional dependency
(marking each as installed, missing, or *installed but failing to load*), and
whether the `pyirena-gui` launcher runs the same Python as your `pip`. Paste
its output into any bug report — it usually identifies the problem outright.

### "GUI dependencies not installed" — but pip says they are

Almost always one of two things:

**1. `pip` and the launcher are different Pythons.** `pyirena-gui` is a script
with a hard-coded interpreter path. If you installed with a `pip` belonging to
a different environment, the packages are invisible to the launcher. Use the
module form so both always agree:

```bash
python -m pip install "pyirena[gui]"
python -m pyirena.gui.launch
```

`pyirena-doctor` detects this case explicitly and prints both paths.

**2. PySide6 is installed but cannot load.** Reinstalling will not help.
Common causes:

| Symptom in the error | Cause | Fix |
|---|---|---|
| `incompatible architecture` | x86_64 wheel under arm64 Python (or a Rosetta terminal) | Reinstall with a matching interpreter; check `python -c "import platform; print(platform.machine())"` |
| `libGL.so.1: cannot open shared object file` | Linux missing OpenGL runtime | `sudo apt install libgl1 libglib2.0-0` |
| `libxkbcommon…` / `xcb` errors | Linux missing X11 libraries | `sudo apt install libxkbcommon-x11-0 libxcb-cursor0` |
| `DLL load failed` | Windows missing MSVC runtime | Install the Visual C++ Redistributable (x64) |
| `shiboken6` mismatch | Partial upgrade | `python -m pip install --force-reinstall PySide6 shiboken6` |

pyIrena names the likely cause for each of these automatically.

> **Quote the brackets.** In zsh, `pip install pyirena[gui]` is glob-expanded
> and fails or silently installs without the extras. Always write
> `pip install "pyirena[gui]"`.

For the full traceback behind any startup failure:

```bash
PYIRENA_DEBUG=1 pyirena-gui
```

Startup failures are also logged with full tracebacks to
`~/.pyirena/logs/gui.log`.

### HDF5 / h5py build errors

`conda env create` installs pre-built binaries and avoids this entirely.
If using pip on Linux:

```bash
sudo apt-get install libhdf5-dev   # Debian/Ubuntu
pip install h5py
```

On macOS:
```bash
brew install hdf5
pip install h5py
```

### PySide6 / GUI not found

Make sure you installed with `[gui]` extras or that the conda environment
was created from `environment.yml`:

```bash
pip install -e ".[gui]"        # pip route
# or
conda env create -f environment.yml   # conda route
```

### ImportError after installation

Make sure the `pyirena` conda environment is active:

```bash
conda activate pyirena
python -c "import pyirena"
```

### "DLL load failed while importing QtCore" (Windows)

Symptom — `pyirena-gui` prints:

```
pyIrena could not load PySide6.

PySide6 IS installed but could not be loaded — so reinstalling it will probably not help.
    location : ...
    error    : ImportError: DLL load failed while importing QtCore: ...
```

(Versions before 1.5.0 printed "Neither PySide6 nor PyQt6 found" here, even
though `pip show PySide6` reported it installed.) Confirm with:

```bash
python -c "from PySide6 import QtCore"
```

If that gives `DLL load failed ... The specified procedure could not be
found`, you have a mixed conda + pip Qt install. Easiest fix is to
recreate the env so pip is the only Qt installer:

```bash
conda deactivate
conda env remove -n pyirena -y
conda env create -f environment.yml
conda activate pyirena
pyirena-gui
```

(The current `environment.yml` already routes the GUI stack through pip
to prevent this — older envs created before that change are the ones at
risk.)

### Python 3.14 wheels are flaky

Python 3.14 was released October 2025. Several scientific Python wheels
(including PySide6 on Windows) advertise cp314 support but in practice
fail with DLL or symbol-resolution errors. Stick with Python 3.11 – 3.13
until your stack of choice has caught up. The `environment.yml` caps
Python at `<3.14` for this reason.

---

## Platform Notes

### Windows

Conda is strongly recommended — it provides pre-built PySide6 and h5py
binaries that avoid compiler requirements.

### macOS

- Intel and Apple Silicon both supported via conda-forge packages.
- If building from source with pip, Xcode Command Line Tools are required:
  `xcode-select --install`

### Linux

- Conda is the easiest path; all packages are available on conda-forge.
- With pip, install system HDF5 headers first (see Troubleshooting above).

---

## Next Steps

After installation, see:

- [Quick Start GUI guide](quickstart.md) — open the GUI and load data
- [Unified Fit guide](../tools/unified-fit.md)
- [WAXS Peak Fit guide](../tools/waxs-peak-fit.md)
- [Batch scripting API](../guides/batch-api.md)
