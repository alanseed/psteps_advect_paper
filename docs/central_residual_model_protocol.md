# Bounded model of central LK residual structure

Authorised 2026-12-01 following the robust variogram analysis. Fit existing median-increment semivariograms; generate no new rainfall, motion or LK tracks. Preserve both sealed parent archives. This is a descriptive model of central residual structure, not a validated covariance of observations after an outlier detector.

## Models and range convention

For positive separation $h$, fit

$$\gamma(h)=c_0+c\left[1-\exp\{-\log(20)h/r_{95}\}\right],$$

with $c_0\geq0$, $c\geq0$, and $5\leq r_{95}\leq100$ km. The structured exponential correlation is 0.05 at $r_{95}$; its conventional exponential scale is $a=r_{95}/\log(20)$. Thus the 100 km cap applies to a 95% decorrelation distance, not a scale whose practical range could approach 300 km. The model is set to zero at exactly zero lag, allowing a positive-lag discontinuity. The extrapolated intercept is not an identified physical nugget because fitted lags begin at 20 km.

The comparator is $c_0+bh$ for positive lags, with nonnegative intercept and slope. It is a finite-lag shape benchmark without a stationary variance interpretation.

## Data, weighting and uncertainty

Use the median-increment curves on the parent fixed-field cohort: every contributing field has at least 30 pairs in every lag bin across 20–100 km, with at least 20 eligible vectors. Cohort counts, motion/environment cells and field weights remain those of the robust analysis. Estimate U and V separately and their component-averaged curve for all three evolution rates and transport/evolving conditions. Bin midpoints represent the archived 5/10 km lag classes. Primary loss gives each supported bin equal weight; pair counts are not treated as independent information.

Profile $r_{95}$ on a 0.5 km grid, solving the nonnegative intercept/partial-sill problem exactly at each range. This resolution is finer than the observed lag bins and avoids reporting spurious continuous-optimiser precision. Include the exact 5 and 100 km endpoints. A zero structured sill leaves range undefined. Refit all 1,000 archived paired block-bootstrap curves; retain component pairing and six fixed environments. Report parameter percentiles and frequencies at both range bounds. Intervals touching a bound are constraint-dependent, not evidence for a precisely identified range.

Point-estimate sensitivity checks use 20–60, 20–80 and 20–100 km on the same fixed-field cohort, keeping the same 100 km range cap to separate lag-window effects from changing bounds. Compare point fits with Cressie–Hawkins and ordinary estimates on the same cohort, and median-increment estimates with lag-varying field support. No robust estimator bias correction is imposed; the prior Gaussian controls document finite-support and nonlinear-estimator biases.

As a descriptive comparison, leave contiguous lag bands (20–40, 40–60, 60–80, 80–100 km) out, refit the remaining bins and predict the omitted bins. These bins are correlated, so this is a curve-shape diagnostic rather than independent validation of an error predictor or a basis for a nominal model-selection significance test. Retain both candidates and report their losses.

## Verification and interpretation

Unit tests recover known exponential parameters, verify the practical-range convention, flag a true range beyond the cap, identify a constant curve's undefined range, compare the nonnegative solver with independent SciPy NNLS, and check positive definiteness of the stationary candidate covariance. Independently reconstruct every point-estimate range profile and first/last bootstrap profiles with SciPy NNLS. Hash the parent acceptance and all derived input arrays, snapshot numerical source, rerun deterministically to compare numerical outputs, and seal reports/figures and parameter tables.

A range selected at 100 km, or frequent bootstrap contact with that cap, must be described as a bounded candidate. A nearly linear curve may not identify a finite sill/range: [gstat fitting guidance](https://r-spatial.github.io/gstat/reference/fit.variogram.html) explicitly discusses this degeneracy. Interiority of a bootstrap interval is a descriptive resolution diagnostic, not proof that the covariance family is correct. Separate central scale from the ordinary full second-moment target and retain the previous accounting of very large residuals. No detector, kriging intervention, physical-nugget claim, manuscript edit or remote publication is included.
