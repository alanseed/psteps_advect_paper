# Robust residual variogram analysis

Authorised 2026-12-01, following the full corrected E2/E5 re-analysis. This diagnostic uses all 6,912 existing E5 pairs and changes no rainfall fields, tracks, eligibility decisions or parent archive. Residual means observed LK velocity minus Gaussian8-filtered backward reference, in physical m/s, at the original t0 detector locations. Both tracking and reference remain t0 → t−5.

## Estimands and support

Compute U and V separately on original Gaussian8-eligible tracks, requiring at least 20 vectors per field. Retain the original lag edges (5 km bins through 50 km, then broader bins through 125 km), pair geometry and 30-pair-per-field/bin rule. The first 0–5 km bin may be unavailable because feature detection enforces minimum spacing. Do not infer a zero-lag nugget from this sampling.

For $N$ pair increments $d$ in a bin, compare three estimates on exactly the same locations and pairs:

- Ordinary semivariance: $\operatorname{mean}(d^2)/2$.
- Cressie–Hawkins: $[\operatorname{mean}(\sqrt{|d|})]^4/[2(0.457+0.494/N+0.045/N^2)]$.
- Gaussian-calibrated median increment: $[\operatorname{median}(|d|)]^2/[2\Phi^{-1}(0.75)^2]$.

Cressie–Hawkins reduces sensitivity to extremes but does not have bounded influence. The median statistic provides a complementary measure of central increment scale. Its factor is derived directly from the absolute Normal median; it is not taken from a package's possibly different variogram/semivariogram convention. Both robust estimates are calibrated under Gaussian increments. Under non-Gaussian increments they need not equal the ordinary second moment, and their difference is not an independently identified outlier covariance.

The fourth, secondary curve is the original ordinary semivariogram after removing ceil(n/20) largest vector residual norms within each field, again requiring 20 retained vectors and 30 pairs per bin. It changes support; the three primary methods do not. No extreme vector is labelled operationally detectable merely because synthetic truth permits ranking it.

## Direct influence accounting

Rank vector residual norms within each field. For the largest ceil(0.01n) and ceil(0.05n) vectors, record the proportion of pairs touching at least one selected vector and the proportion of total squared-increment energy carried by those pairs, separately for each component and lag. Preserve actual removed counts because integer rounding means the removed fractions can exceed 1%/5% in sparse fields. A single vector can influence many pairs. This accounting diagnoses leverage on ordinary semivariance without assuming that large errors are independent or spatially white.

An additional exact accounting diagnostic averages physical semivariance contributions from incident and nonincident pairs using the original total-pair denominator. Their sum must reproduce ordinary semivariance at every supported field/bin and after cell aggregation. Divide the averaged incident contribution by averaged total semivariance to quantify influence on the expected mean curve. Report this alongside the average of fieldwise fractions: the two estimands differ when high-error fields carry disproportionate energy. This is not an independent-process covariance decomposition.

## Aggregation and uncertainty

Average fields within each of 36 fixed rainfall-environment/motion cells, then supported cells equally for each lag, retaining U/V and explicit per-bin support counts. Resample the 32 blocks within each of six fixed rainfall environments 1,000 times, keeping motion cases, evolution rates, controls and estimators paired. Recompute the same cell-weighted estimator within every resample. Pairs sharing vectors are not independent replicate observations. Keep ordinary field means as the expected second-moment summary; median-across-field diagnostics are separate summaries of heterogeneity.

Also retain a fixed-field cohort with 30 pairs in every lag bin across 20–100 km to diagnose changing field membership across lags; retain and report its field/cell coverage separately.

Compare physical amplitudes and shapes normalised by each aggregate curve's mean over 80–100 km, with missing denominators explicit. Fit descriptive straight lines over 20–100 km using equal bin weights, reporting slopes, extrapolated intercepts and fit quality. These are shape diagnostics over the sampled range, not selection or validation of a covariance family or a nugget model.

## Controls and verification

Use stationary Gaussian exponential covariance (variance 1, ranges 10 and 40 km) on six actual eligible sparse supports. Draw 128 independent vector fields per support/range, with independent U/V components, and compare ordinary and robust estimates with analytic bin-averaged semivariance. Add an isolated (+20, −15) m/s spike at a randomly selected location in the same Gaussian field to measure estimator sensitivity. No control draw is rejected. Broad-bin variance mixtures and dependence among increments may create robust-estimator bias; measure and report it rather than forcing agreement.

Tests cover Gaussian scaling and sign invariance, manufactured extreme influence, explicit support loss, exact pair geometry and lag endpoints. Verify ordinary curves against the saved independently audited parent curves for every supported E5 field. Independently recompute robust estimates and influence fractions for selected fields using a separate pair loop. Check parent hashes, deterministic resume and an immutable output inventory. Archive full field/bin estimates and support counts externally, with compact report data, figures and editable captions in the worktree.

References: [Cressie and Hawkins (1980)](https://doi.org/10.1007/BF01035243); [gstat variogram documentation](https://r-spatial.github.io/gstat/reference/variogram.html). The robust-statistic interpretations and Normal median factor are stated explicitly above. No outlier detector, kriging intervention, new tracking module or manuscript change is included.
