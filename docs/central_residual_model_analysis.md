# Bounded model of central LK residual structure

Completed 2026-12-01 using the sealed robust variogram archive. The median-increment semivariogram is fitted on the same fields throughout 20–100 km, separately for U, V and their component-mean curve. No observations, rain fractions, motion fields, tracking direction or eligibility decisions are changed. See the [protocol](central_residual_model_protocol.md).

## Result

The bounded exponential gives a useful smooth description of the slow and median evolving central curves, with point practical ranges 78 and 79 km. Their range uncertainty remains appreciable: 27.6% and 31.2% of bootstrap fits reach the cap. Fast evolution reaches the 100 km cap in the point fit and 64.1% of bootstrap fits, and the descriptive omitted-lag diagnostic favours the linear benchmark there. Thus the fast stationary range is unresolved under this constraint; its bounded exponential is a candidate regularisation, not an estimated 100 km physical cutoff.

## Model and parameter convention

For $h>0$, the stationary candidate is

$$\gamma(h)=c_0+c\left[1-\exp(-\log(20)h/r_{95})\right],\qquad 5\leq r_{95}\leq100\ \mathrm{km}.$$

The structured correlation is 0.05 at $r_{95}$. Conventional exponential scale is $r_{95}/\log(20)$, so the maximum scale is 33.38 km. Intercept and partial sill are constrained nonnegative; the model is zero at exactly zero lag. The positive-lag intercept extrapolates from 20 km and is not an identified physical nugget. The fitted central sill is $c_0+c$, a Gaussian-calibrated central-scale parameter rather than the full heavy-tail error variance.

Primary evolving fits to the component-mean curve; semivariance parameters are m²/s²:

| Evolution | Intercept | Partial sill | Central sill | Practical range (km) | Bootstrap range 2.5–97.5% (km) | Bootstrap at 100 km |
|---|---:|---:|---:|---:|---:|---:|
| slow | 0.207 | 0.811 | 1.018 | 78.0 | 50.5–100.0 | 27.6% |
| median | 0.261 | 1.075 | 1.336 | 79.0 | 47.5–100.0 | 31.2% |
| fast | 0.552 | 2.850 | 3.402 | 100.0 | 42.5–100.0 | 64.1% |

Reference transport controls, fitted with the same constraints:

| Evolution setting | Intercept | Partial sill | Central sill | Practical range (km) | Bootstrap range 2.5–97.5% (km) | Bootstrap at 100 km |
|---|---:|---:|---:|---:|---:|---:|
| slow | 0.059 | 0.566 | 0.625 | 69.0 | 55.5–100.0 | 3.1% |
| median | 0.000 | 0.593 | 0.593 | 56.5 | 50.0–75.5 | 0.2% |
| fast | 0.000 | 0.578 | 0.578 | 53.0 | 47.0–74.5 | 0.6% |

![Bounded central structure fits](../figs/central_residual_model/bounded_fits.png)

The primary fixed-field cohort contains 907/841/756 evolving fields and 929/873/778 control fields for slow/median/fast settings, with all 36 rainfall-environment/motion cells represented. Aggregation remains equal fields within cells and supported cells equally. Fits use bin midpoints and equal bin weights; individual pair counts are not independent replicate information. Bootstrap inference conditions on the six fixed environments and original motion settings.

## Range resolution and components

![Range profiles](../figs/central_residual_model/range_profiles.png)

| Evolving rate | Component | Practical range (km) | Bootstrap range interval (km) | Bootstrap at cap |
|---|---|---:|---:|---:|
| slow | U | 81.5 | 54.5–100.0 | 25.2% |
| slow | V | 72.5 | 43.0–100.0 | 31.8% |
| median | U | 100.0 | 52.0–100.0 | 58.0% |
| median | V | 55.5 | 39.5–100.0 | 11.8% |
| fast | U | 52.0 | 21.5–100.0 | 24.2% |
| fast | V | 100.0 | 69.5–100.0 | 83.5% |

Separate U/V profiles reveal component differences that a component-mean curve can conceal. These are marginal component models; no cross-component covariance or directional anisotropy is fitted. An interior bootstrap interval is a descriptive resolution diagnostic, not covariance-family validation. A cap-contacting interval cannot establish that the underlying range is at most 100 km.

![Bootstrap ranges](../figs/central_residual_model/bootstrap_ranges.png)

## Lag-window and estimator sensitivities

Using shorter fit windows on the *same* field cohort, and keeping the same 100 km practical-range cap:

| Evolving rate | r95 fitted to 20–60 km | r95 fitted to 20–80 km | r95 fitted to 20–100 km |
|---|---:|---:|---:|
| slow | 54.0 | 71.5 | 78.0 |
| median | 54.0 | 94.0 | 79.0 |
| fast | 62.0 | 67.5 | 100.0 |

The growth in the fast-case range as longer lags are included reinforces its unresolved scale. A shorter window should not be selected merely because it gives an interior estimate. Point fits using ordinary and Cressie–Hawkins curves on the same cohort, plus median curves with lag-varying membership, are archived in `fits.json`; these are estimator/support sensitivities, not alternative independent datasets.

Omit each contiguous 20 km lag band, refit the remainder and predict the omitted bins. Equal-bin MSE, in squared semivariance units:

| Evolving rate | Exponential | Linear benchmark |
|---|---:|---:|
| slow | 0.00065 | 0.00517 |
| median | 0.00180 | 0.01102 |
| fast | 0.03685 | 0.02555 |

This comparison describes interpolation/extrapolation of a correlated empirical curve. It is not independent prediction validation for LK errors. The linear benchmark has nonnegative intercept and slope and is retained as a finite-lag description; it supplies no stationary variance interpretation. For fast evolution, its component-mean parameters are intercept 1.7503 m²/s² and slope 0.01767 m²/s² per km over 20–100 km.

## How to use the outcome

`central_model_parameters.json` provides explicit candidate parameters and bounds for all 18 rate/condition/component fits. Slow and median evolving exponentials are useful summaries over the fitted domain, with uncertainty and cap frequencies carried forward. The fast exponential may be used as an explicitly bounded candidate, while the linear fit records the structure actually supported over this finite lag range. Neither replaces the ordinary second-moment curve or the separate accounting for large residuals.

The Gaussian controls in the parent robust analysis already show nonlinear-estimator/finite-support bias; no speculative correction is applied. These fits model central increment scale before a detector has been implemented. Their use as covariance after outlier removal must be evaluated against the retained error distribution and spatial coverage. No detector, kriging intervention, smoothness search, physical-nugget inference or manuscript edit is included.

## Verification and reproducibility

Five unit tests passed, covering exact known-parameter recovery, the practical-range convention, upper-bound detection, undefined range for a constant curve, independent nonnegative least squares and positive-definite stationary candidate covariance. All 18,000 bootstrap fits respect the imposed bounds. A separate SciPy NNLS reconstruction checked 54 profiles (10314 individual grid fits), including every point estimate and first/last bootstrap draws; maximum SSE discrepancy was 4.88e-15.

Parent acceptance and input hashes were checked before execution. Final acceptance records deterministic numerical rerun and report/source snapshots. Archive: `/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/central_residual_model_v1`. Figures have PNG/PDF versions and editable captions. The parent corrected and robust analyses remain sealed and unchanged.

The range-identification caution is consistent with [gstat fitting guidance](https://r-spatial.github.io/gstat/reference/fit.variogram.html), which explains why nearly linear variograms can leave stationary sill and range poorly determined.
