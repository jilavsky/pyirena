(model-data)=
# Model data: calculate scattering before you measure

How does 3 vol% of 50 nm gold particles in water scatter, on absolute scale?
Is the signal at the Q you can reach strong enough? These questions come
up when you plan an experiment, before you have any data.

**Create Model Data…** in the Data Selector writes *model-data files*. Each
one holds a Q grid that you choose, with the intensity set to 1 cm⁻¹ at
every point. There is no measurement in it. Open a model-data file in any
tool, enter your model parameters and calculate the model. The tool draws
the scattering of your system on that Q grid, in cm⁻¹, exactly as it would
for measured data. This is pyIrena's version of the Irena "model input"
option.

## Create the files

1. In the Data Selector, click **Create Model Data…** (in the *Data
   Processing & Reference* group).
2. Fill in the dialog:

   | Field | Meaning |
   |---|---|
   | Folder | Where the files go. Defaults to the folder shown in the Data Selector; created if missing. |
   | File name | For example `model_Au50nm`. With several files they are numbered: `model_Au50nm_01.h5`, `_02`, … |
   | Number of files | One file per system you want to model. Each tool stores one result per file, so model different systems in different files. |
   | Qmin, Qmax [1/Å] | The Q range. For USAXS, start near 1e-4. |
   | Number of points | 300 is plenty for most models. |
   | Spacing | *Logarithmic* (equal steps in log Q, the usual choice) or *Linear*. |
   | Data type | *Pinhole* (SAXS/WAXS), *Slit smeared* (USAXS), or *Both*. *Both* writes a `_pinhole` and a `_slit` file, so you can compare the two. |
   | Slit length [1/Å] | Only for slit-smeared files. The default, 0.03, is a common APS USAXS value. The real value depends on the instrument geometry and energy, so if you have a measured file of the same setup, copy its slit length with **From file…**. |

3. The line at the bottom shows which files will be written. Click
   **Create**. The new files are selected in the file list.

The dialog remembers your settings for next time.

## Calculate a model

Open a model-data file in a tool and calculate; do **not** fit. The
intensity of 1 cm⁻¹ is a placeholder, so a fit to it means nothing.

Example: 3 vol% of 50 nm Au spheres in water.

1. Get the contrast from the **Scattering Contrast Calculator**: Au
   (19.3 g/cm³) against H₂O (1.0 g/cm³). Use the X-ray contrast, (Δρ)² in
   10²⁰ cm⁻⁴.
2. Select the model-data file and open **Modeling (GUI)**.
3. In P1 choose a sphere and a size distribution. Set **Mean Size** to 250 Å
   (it is a radius, so 50 nm diameter), a narrow **Sdeviation**, **Contrast**
   from step 1, and **Volume fraction** 0.03.
4. Click **Graph Model**. The model curve is the scattering of your sample in
   cm⁻¹. You can ignore the flat line at 1 cm⁻¹; that is the placeholder.
5. **Store in File** keeps the model with the file. No fit is needed: on a
   model-data file, Modeling and Unified Fit store the model calculated from
   the parameters as they are in the panel, without asking. The stored result
   is marked `result_kind = "calculated"` and its χ² is NaN, since nothing was
   fitted. Matilda's scattering simulator reads the model from there, to
   compare your sample's scattering with the instrument background.

Which tools are useful:

- **Modeling**: the natural choice. It takes volume fraction and contrast
  directly.
- **Unified Fit**: enter the parameters, graph the model and store it, as in
  Modeling.
- **Simple Fits, WAXS Peaks, Carbon model**: enter the parameters and graph
  the model. These tools store results only after a fit, so the model cannot
  be stored from a model-data file yet.
- **Size Distribution** finds a distribution from data. It cannot calculate a
  curve from a distribution you type in, so it has nothing to do with a
  model-data file.

### Slit-smeared (USAXS) models

A slit-smeared model-data file carries the slit length in its `dQl`, as
measured USAXS data do. Every tool detects it and slit-smears the model
automatically, so the curve you see is what the USAXS instrument would
record. Make the files with *Both* to see the pinhole and the slit-smeared
curve side by side.

## The files

Model-data files are ordinary NXcanSAS HDF5 files:

- Q in 1/Å, I = 1 cm⁻¹, Idev = 0.05 cm⁻¹. The uncertainty is a placeholder
  too. It is written so pyIrena does not try to estimate σ from a flat line.
- `dQl` (the slit length) in slit-smeared files.
- The root attribute `pyirena_model_data` holds the Q-grid settings, and the
  title starts with *MODEL DATA*. A model-data file can always be told apart
  from a measurement.

pyIrena never overwrites a measured file with model data. If a file with the
same name already exists, the dialog asks before replacing it, and only does
so if that file is itself a model-data file.

## From Python or an AI agent

```python
from pyirena.core.model_data import ModelDataSpec
from pyirena.io.model_data import create_model_data_files

spec = ModelDataSpec(q_min=1e-4, q_max=0.5, n_points=300, spacing="log",
                     slit_length=0.025)        # slit length used by "slit"/"both"
paths = create_model_data_files("/data/planning", "model_Au50nm", spec,
                                geometry="both")
```

For scripts and agents there is also `pyirena.api.create_model_data(...)`
(MCP dispatcher category `data`), which returns a JSON dict instead of
raising. See the [AI tools reference](../reference/ai-tools-reference.md).
An agent can then create a file, open it with `open_dataset`, set a Modeling
population and read back the calculated curve. `save_fit` (or
`save_modeling_fit` / `save_unified_fit`) on a model-data file stores the
model calculated from the session's parameters, without a fit, marked
`result_kind = "calculated"`, exactly as **Store in File** does.
