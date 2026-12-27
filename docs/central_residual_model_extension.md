# Central residual structure: model range 10–125 km

Completed 2026-12-01. The allowed practical model range is **10–125 km**. Fitted separations are **20–125 km**. The 10 km minimum applies to the model range, not the minimum fitted lag. No rainfall, motion, LK tracks or sealed parent archives were changed.

## Result

Component-mean practical ranges are 100.5, 78 and 125 km for slow, median and fast evolution. Fast evolution reaches the 125 km cap in the point fit and 69.1% of bootstrap fits. Its stationary range therefore remains unresolved within the agreed limit. Slow and median exponentials give useful central-curve descriptions with appreciable range uncertainty. The linear benchmark retains the better omitted-lag prediction score for fast evolution.

For positive separation:

$$\gamma(h)=c_0+c[1-\exp(-\log(20)h/r_{95})],\quad 10\leq r_{95}\leq125\ \mathrm{km}.$$

The structured correlation is 0.05 at $r_{95}$; conventional exponential scale is $r_{95}/\log(20)$ (maximum 41.73 km). Intercept and partial sill are nonnegative. The model is zero at exactly zero lag. The positive-lag intercept extrapolates from 20 km and is not an identified physical nugget.

Primary evolving-field parameters; amplitudes in m²/s²:

| Evolution | Intercept | Partial sill | Central sill | Practical range (km) | Bootstrap range 2.5–97.5% (km) | Bootstrap at 125 km |
|---|---:|---:|---:|---:|---:|---:|
| slow | 0.330 | 0.730 | 1.060 | 100.5 | 52.0–125.0 | 33.5% |
| median | 0.250 | 1.087 | 1.337 | 78.0 | 49.0–125.0 | 10.2% |
| fast | 0.753 | 2.819 | 3.572 | 125.0 | 45.0–125.0 | 69.1% |

![Fits through 125 km](../figs/central_residual_model_v2/fits_20_125.png)

The rebuilt fixed cohort contains 903/837/750 evolving fields and 922/867/772 transport fields for slow/median/fast settings, with all 36 fixed environment/motion cells represented. Every field has at least 20 eligible vectors and 30 pairs in every fitted bin. Bootstrap means were recomputed on this cohort using the same 1,000 paired block draws; the old 20–100 km cohort was not silently reused.

## Isolate range-bound, cohort and lag effects

All revised scenarios use model ranges 10–125 km. Only the historical first column retains the original 5–100 km model bound.

| Evolution | v1: old cohort, lags 20–100, cap 100 | Old cohort, lags 20–100, cap 125 | New cohort, lags 20–100, cap 125 | New cohort, lags 20–125, cap 125 |
|---|---:|---:|---:|---:|
| slow | 78.0 | 78.0 | 79.0 | 100.5 |
| median | 79.0 | 79.0 | 84.0 | 78.0 |
| fast | 100.0 | 125.0 | 118.0 | 125.0 |

This separates changing the range bound, changing cohort membership to support longer lags, and adding the two extra lag bins. A changed fit is not automatically evidence for a different physical scale.

## Components and fit quality

![Range profiles](../figs/central_residual_model_v2/range_profiles.png)

| Evolving rate | Component | Practical range (km) | Bootstrap at 125 km |
|---|---|---:|---:|
| slow | U | 80.0 | 8.7% |
| slow | V | 125.0 | 55.2% |
| median | U | 97.5 | 21.6% |
| median | V | 56.0 | 9.4% |
| fast | U | 125.0 | 70.0% |
| fast | V | 114.5 | 46.4% |

These are marginal component descriptions, without a fitted cross-component covariance or directional anisotropy.

Omitted contiguous lag-band MSE, in squared semivariance units:

| Evolving rate | Exponential | Linear benchmark |
|---|---:|---:|
| slow | 0.00084 | 0.00470 |
| median | 0.00230 | 0.01398 |
| fast | 0.04367 | 0.01898 |

Lag bands 20–40, 40–60, 60–80, 80–100 and 100–125 km are omitted in turn before refitting and prediction. Bins are correlated: this is a descriptive curve-shape diagnostic, not independent LK error-prediction validation. The linear benchmark is a finite-lag description without a stationary variance interpretation.

## Method and interpretation

The numerical solver, nonnegative intercept/sill constraints, equal-bin midpoint fitting and Gaussian-calibrated median-increment target remain those of the [original model analysis](central_residual_model_analysis.md). Only the allowed range bounds, fixed-cohort coverage and fitted maximum lag change as labelled above. Range is profiled on a 0.5 km grid; U, V and component mean are fitted separately for all rates and both conditions.

Parameter intervals are conditional on the imposed bounds and six fixed environments. Cap frequency is not posterior probability that the physical range equals 125 km. A zero structured sill leaves range undefined. Finite-support robust-estimator biases remain as documented in the [robust analysis](robust_variogram_analysis.md).

This is a candidate model of central residual increment structure. The ordinary full second-moment target and large-residual influence accounting remain separate. Neither central sill nor extrapolated intercept is a validated variance of errors after outlier removal. No detector, kriging intervention, covariance-family expansion or manuscript edit is included.

## Verification and outputs

Seven tests passed, including recovering a 110 km range within the new bounds and enforcing the 10 km lower bound. All 18 historical point models were reproduced. Independent SciPy NNLS checked 162 profiles (37422 grid fits), with maximum SSE discrepancy 7.11e-15. There are 54 point models and 54,000 paired bootstrap fits across three comparison scenarios. Both parent acceptance identities and all derived inputs were hash-checked.

Primary parameters are exported in central_model_parameters.json; fits.json retains every scenario. Final acceptance records deterministic numerical rerun and source/report hashes. Archive: /home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/central_residual_model_v2. Figures have PNG/PDF versions and editable captions.
