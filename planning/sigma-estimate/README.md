# Estimating σ from the data (TODO: "Size Distribution on data without uncertainties")

Feasibility probe, 26-12-2026. **Implemented the same day** in
`pyirena/core/uncertainty_estimate.py` (see the CHANGELOG). The implementation is
estimator "Ap" with three additions found while calibrating it:

- the noise model is fitted from three starting points and the lowest gamma
  deviance wins;
- it is rejected only when it lies far *above* the local estimate (curvature
  can only push the local estimate up), and is refitted without
  curvature-inflated stretches;
- curves with no measurable random noise (lag-1 > 0.5, or relative scatter
  < 1e-5: calculated data) fall back to the fraction.

Over 40 seeds per case the median σ_est/σ_true is 0.98–1.06 and the χ²
factor 0.91–1.05 for uncorrelated noise; correlated noise is flagged 40 of 40,
white noise 0 of 40.

- `probe.py` — synthetic data with exactly known σ, three estimators, Sizes MaxEnt check.
- `probe_real.py` — real data with stored Idev: strip σ, estimate, compare.

## Estimators tried

| | Method | Picks its own smoothing? | Model-free? |
|---|---|---|---|
| A  | Gasser–Sroka–Jennen-Steinmetz (1986) pseudo-residuals of asinh(I/c) vs ln q, 21-point window | no parameter to pick | yes |
| Ap | A, then σ² = c₀ + c₁I + c₂I² (floor + counting + relative) fitted by gamma IRLS | — | yes |
| B  | Whittaker smoother (3rd differences) on asinh(I/c), λ by weighted GCV, reweighted ×3 | GCV | yes |
| C  | Tikhonov "smoothest size distribution" (spheres, 2nd-derivative, free flat background), λ by weighted GCV, reweighted ×3 | GCV | no (uses the Sizes model) |

GCV removes the "Tikhonov needs a χ² target" circularity: it chooses λ without
knowing σ, and σ̂² = RSS/(n − tr H) follows. asinh instead of log because real
high-q data goes negative.

## Synthetic results (σ_est/σ_true median, χ² factor = χ²(σ_est)/χ²(σ_true))

| Case | A | Ap | B | C |
|---|---|---|---|---|
| 1 broad spheres, 2 % of I+bg | 0.92 / 1.29 | 0.90 / 1.13 | 0.95 / 1.48 | 0.91 / 1.58 |
| 2 broad spheres, Poisson-like | 0.95 / 1.41 | **0.98 / 1.03** | 0.96 / 1.39 | 0.93 / 1.43 |
| 3 narrow spheres (oscillations) | 1.10 / 0.99 | 1.04 / 0.83 | 0.99 / 1.38 | 1.15 / 1.35 |
| 4 neighbour-correlated noise | 0.41 / 6.8 | 0.41 / 6.0 | 0.18 / 35 | 0.72 / 3.1 |
| 5 spheres + Porod upturn | 1.05 / 1.13 | 1.13 / 0.79 | 1.09 / 1.12 | 1.12 / 1.04 |
| 6 broad spheres, 1000 points | 0.97 / 1.25 | 1.03 / 0.97 | 1.04 / 1.25 | 1.06 / 1.14 |

Sizes MaxEnt volume fraction (true 0.02):

| Case | true σ | invented 5 % | A | Ap | B | C |
|---|---|---|---|---|---|---|
| 1 | 0.0197 | 0.0155 | 0.0198 | 0.0198 | 0.0198 | 0.0199 |
| 2 | 0.0199 | **0.0074** | 0.0200 | 0.0199 | 0.0200 | 0.0200 |
| 6 | 0.0201 | **0.0083** | 0.0200 | 0.0201 | 0.0200 | 0.0200 |

Run time: A and Ap take under 1 ms. B takes 0.2 s at 250 points and 2.5 s at 1000 (dense; a banded solver would be faster). C takes 0.2–0.4 s.

## Real data (stored Idev as reference)

APS USAXS (four samples, SMR and desmeared): the estimated σ is **3–20× smaller
than Idev**, and the lag-1 correlation of pseudo-residuals is −0.1 to −0.37
(white noise gives ≈ −0.67; synthetic case 4 gives 0.0). Most of the gap is a convention:
Matilda's scaler-chain rebin (`supportFunctions.py` ~1786) stores the RMS of
the inputs, the error of a single point and not of the bin mean, plus a 1 % term on the photodiode signal.
The rest is neighbour-correlated noise. cs_af1410 (77 points, pinhole): the estimate is 1.3× Idev.

## Conclusions

1. Feasible and cheap. A smoother is not needed: Ap is the most accurate here,
   model-free, and fast enough to run at load time for every tool.
2. The Tikhonov-on-sizes idea (C) works with GCV but is no better than A or Ap, inherits
   model misfit, and exists only where there is a G matrix.
3. Any data-only estimate measures uncorrelated point-to-point noise only.
   Correlated noise (interpolation rebin, desmearing, smoothing, fly-scan
   amplifier) is underestimated 2–3×. The lag-1 diagnostic detects it, so warn.
   Systematic error is invisible to these methods. Fitting to χ² = M with σ_est is the hardest fit that random
   noise alone justifies, which is harder than users get today with USAXS Idev.
4. Small things to tune: Ap is about 10 % low in case 1, and the parametric model
   cannot represent noise that steps between USAXS gain ranges or merged
   detectors (fall back to windowed A there).

## Open decisions (Jan)

- Default for data without σ: keep the generated fraction (no numbers change) or switch to the estimate.
- Record provenance (`uncertainty_source`, noise-model coefficients) in saved
  results: an additive attribute, but still a saved-file change.
- Correlated-noise diagnostic: warn only, or refuse to estimate.
- Also offer it as a diagnostic on data *with* σ ("Idev ≈ k × point-to-point
  scatter"), for example to suggest Sizes `error_scale`.
