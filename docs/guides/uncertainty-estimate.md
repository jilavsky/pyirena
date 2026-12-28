# Data without uncertainties

Since pyIrena 1.5.0, data that arrive without intensity uncertainties get
them **estimated from the data**. This applies to two-column text files,
Igor waves without an error wave, NXcanSAS files without `Idev`, and arrays
passed to a script or the API with no error. Until 1.5.0 such data got
σ = 5 % of I (the *Generated uncertainty fraction*). That number was wrong for
most data. Where the signal was weak against the background it was badly
wrong: a Size Distribution test case recovered a volume fraction of 0.0074
instead of 0.02.

## How σ is estimated

Each point is compared with the straight line through its two neighbours, in
asinh(I) against ln Q. These *pseudo-residuals* (Gasser, Sroka &
Jennen-Steinmetz, *Biometrika* 73, 625, 1986) measure the point-to-point
scatter. The method needs no smoother and has no smoothing parameter to choose.
In asinh(I) a power law is a straight line, so a Porod or Guinier slope does
not count as noise. Negative high-Q points (background-subtracted data) are
handled.

The scatter is then fitted with the noise model

    σ² = c0 + c1·I + c2·I²

(background floor + counting statistics + relative error). Where that model
does not describe the scatter, for example noise that jumps at a USAXS
amplifier gain change or between merged detectors, a local estimate over 21
points is used instead.

On synthetic curves with known noise the estimate is within a few per cent of
the true σ. Size Distribution then recovers the volume fraction to within 1 %.
The test cases are in `planning/sigma-estimate/README.md`.

## What it cannot see

- **Systematic errors.** Calibration, background subtraction and
  transmission errors do not make points scatter, so they are not in σ. A fit
  to χ² = number of points is then the hardest fit that random noise alone
  justifies. Use **Error scale** > 1 if you want a gentler fit.
- **Noise shared between neighbouring points.** Data that were rebinned by
  interpolation, desmeared, smoothed, or fly-scanned through a slow amplifier
  have correlated scatter. The estimate is then too small, typically by
  2–3×. pyIrena detects this (see below).
- **Very short or noise-free curves.** With fewer than 20 points, or no
  measurable noise (calculated model curves), σ falls back to I × the
  *Fallback uncertainty fraction* (default 5 %), and that is recorded.

## Correlated noise: what happens

The lag-1 correlation of the pseudo-residuals is about −0.67 for independent
noise and near 0 for neighbour-correlated noise. When it is clearly above
−0.67, the estimate is flagged as correlated.

- **In the GUI** you are asked: **Use estimate** or **Use 0.05 x I** (the
  fallback fraction). Tick *Remember my choice* to store the answer.
- **In batch, scripts, the API, the ZMQ service and plotting** nobody can be
  asked, so the stored setting is used. *Ask* counts as *Use estimate*. The
  run never stops. The flag and a warning are written to the file and the
  log, and appear in the fit notes.

The setting is *Data Selector → Configure → Text File Options → If estimated
noise is correlated* (`data_selector.correlated_noise`: `ask`, `estimate` or
`fraction`).

## Where to find out how σ was obtained

**On the `Idev` dataset** of the converted file (for text files
`mydata.dat` → `mydata.h5`), as attributes:

| Attribute | Meaning |
|---|---|
| `uncertainty_source` | `estimated`, `fraction` (fallback), or `file` (the text file's third column) |
| `uncertainty_note` | One sentence: method, noise-model coefficients, neighbour correlation |
| `uncertainty_method` | `noise_model`, `local` or `fraction` |
| `noise_model_coefficients` | c0, c1, c2 of σ² = c0 + c1·I + c2·I² |
| `noise_lag1_correlation`, `noise_correlated` | The correlation check |
| `uncertainty_warnings` | Why a fallback or a warning applied |
| `uncertainty_estimator_version` | Version of the estimator that made it |

**Elsewhere:**

- The file root carries `pyirena_uncertainty_source`.
- The conversion notes (`entry/notes/source_conversion_notes`) repeat the
  sentence.
- Size Distribution results store `uncertainty_mode`, `uncertainty_source`
  and `uncertainty_note`, also as attributes on `intensity_error`, and the
  report shows them.
- Fits run from scripts and the API list them in their notes.
- `readGenericNXcanSAS` returns them as `result["uncertainty"]`.

Files converted before 1.5.0 whose whole σ column was a fraction of I are
converted again the next time they are opened. This works like a changed
Q-unit setting: silently when they hold no stored results, otherwise with the
usual **Recreate / Keep existing** question (in batch: backup + recreate).

## Size Distribution: choosing σ

The *Uncertainty* selector in **Error Scaling** (`uncertainty_mode` in
configs, scripts and `set_error_handling` in the API):

| Choice | σ used | Error scale |
|---|---|---|
| **Data σ** (`data`, default) | The data's uncertainties; estimated when there are none | applied |
| **Estimated from data** (`estimate`) | Estimated from the fitted points, ignoring the data's σ | applied |
| **Fraction of I** (`fraction`) | \|I\| × Fraction | not used |

*Estimated from data* is useful when you do not trust the stored σ, or want
to see how it compares with the point-to-point scatter. Configs from before
1.5.0 with `fractional_error: true` load as *Fraction of I*.

## In scripts

```python
from pyirena.core.uncertainty_estimate import estimate_uncertainty

est = estimate_uncertainty(q, intensity)
est.sigma        # σ per point (NaN where Q or I were unusable)
est.note()       # the sentence written to files
est.correlated   # True: σ probably too small
est.attrs()      # the Idev attributes listed above
```
