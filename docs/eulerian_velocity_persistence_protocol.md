# Eulerian temporal semivariograms of Sydney dense velocity

## Primary analysis

Characterise temporal changes in the ordinary-kriged $U$ and $V$ velocity fields at fixed ground locations for the 107 Sydney storms. First use the archived forward fields (run `syd_2025_matern_ok_motion_v1`); a separate backward analysis targets the semi-Lagrangian application. Each field represents one five-minute interval. Associate it with the actual radar image on which its LK origins were detected: the earlier image for forward tracks and the later image for backward tracks. Preserve both input timestamps and the catalogue timestamp. Confirm this mapping before joining rainfall. Work on the native projected 1 km grid in UTC, in physical m/s; retain missing and observed dry states separately.

For each component $c$ and nominal lag $h=5,10,\ldots,60$ minutes, estimate

$$
\gamma_c(h)=\tfrac12\,\big\langle[D_c(x,t+h)-D_c(x,t)]^2\big\rangle.
$$

The brackets denote the nested averages defined below. Compare the same grid cell $x$ in the same storm at both endpoints, with valid velocity estimates, observed coverage of the input images there, and rain above 1 mm/h at both origin times. Use the intersection of the two rain masks without moving or labelling rain objects. Rain may cease between endpoints. As a sensitivity, calculate the curves on cells continuously observed and wet at every intervening scan; report the resulting loss of support. A missing endpoint is ineligible. Record actual elapsed times, gaps and timing offsets. Each endpoint analysis requires a valid consecutive image pair. Intermediate scans are required for the continuous-rain sensitivity only.

Semivariance has units $\mathrm{m^2\,s^{-2}}$; $\sqrt{2\gamma_c(h)}$ gives RMS component change in m/s. The five-minute value is most relevant to updating. The longer lags show whether and how rapidly changes grow over an hour. Show separate unstandardised component curves. For a vector summary the sum of the two component semivariograms gives half the mean squared vector change on identical support. Report storms, time pairs and wet cell pairs at every lag. Flag weakly supported lags and leave empty estimates missing.

Record the distance to the nearest accepted origin at each end; use the larger distance to stratify by 0–10, >10–25 and >25 km. Also summarise spatial departures after removing each endpoint's mean on the identical paired mask, as a secondary diagnostic of persistence beyond bulk motion. Adjacent analyses share a radar image and both are spatially smoothed, so the curves describe persistence of the reconstructed fields.

## Backward application and current-track comparison

The archive producer `event_lk.py` stacks the earlier and later images in that order, and `reconstruct_motion.py` interpolates their accepted forward velocities at the forward origins. A common sign change leaves a semivariogram unchanged. Running LK backwards also changes the detecting image, track origins, accepted population and interpolation support. Assess direction on observed pairs by rerunning the paper's backward detection and tracking with input order reversed and the frozen Matérn kriging settings. The July circulation supplement provides a case for readback. Preserve actual positive interval durations, projected component signs, rainfall preprocessing, acceptance settings and source hashes.

For the one-step comparison use the same three consecutive radar images within a storm. Compute the previous backward field from $t-5$ to $t-10$ and compare it at each accepted current origin $x_i$ with the backward velocity from $t$ to $t-5$. The signed residual is $v_{ic}(t)-D_c(x_i,t-5)$ in m/s; interpolate at fixed coordinates. Require valid current source and endpoint observations and prior coverage. Report the signed pair mean, within-pair spread, component and vector RMS, and median and 90th percentile of residual magnitude by previous-track support distance. Record all exclusions and prior availability. This is a separate measurement from the dense-field semivariogram.

## Does carrying the local structure help?

Use a spatially constant predictor from the previous analysis alone. Define its component value as the area mean of the previous dense field over observed rain above 1 mm/h at that previous analysis time. Fix that value before reading current tracks. Report its mask size and support distances; repeat with the mean restricted to cells within 25 km of a previous origin. If a mean is undefined, retain that case in the availability inventory and omit it only from the corresponding paired comparison.

At each current track compute squared vector error for the previous mean and the previous local field. Average their paired difference, mean-predictor loss minus local-predictor loss. A positive value favours retaining the previous field's local structure. Report component and vector RMSE for each predictor in m/s and the paired MSE difference in squared velocity units. Use identical tracks for both arms. A previous **backward** whole-image translation can optionally be added as a separate physical benchmark if credible and direction-verified, with availability and results on its common subset. The field-mean baseline already answers the primary question. The published distribution of current global–local residuals supplies context only.

## Aggregation and reporting

For each support band give equal weight to eligible pixels or tracks within a time, equal weight to contributing times within a storm, then equal weight to contributing storms. For RMSE, average squared error before taking the root. For pooled quantiles use the corresponding hierarchical observation weights. Give storm, time and observation counts beside each band and the distribution of storm-level effects. Use 2,000 paired whole-storm bootstrap draws with a recorded seed for pointwise 95% intervals. Also report overall common-support comparisons and storm-by-storm paired gains so a shift in the set of contributing storms is visible. Resample neither individual pixels nor tracks as independent cases.

## Execution and outputs

1. Inventory the forward archive and check the field-origin timestamps, rain masks, orientation and velocity units on a July example. Verify zero semivariance for a constant field, the analytic result for a linear temporal trend, and the handling of a wet–dry–wet sequence and missing endpoints. Process the forward archive by storm with restartable checkpoints, source and settings hashes and saved denominators. Plot the two component semivariograms with pointwise storm-bootstrap intervals and lag-specific support. Repeat on a fixed cohort of eligible anchor times and cells where feasible to assess changing support with lag.
2. Pilot independent backward extractions on matched July intervals and a contrasting storm. Compare forward and backward semivariograms on matched physical intervals and common wet/coverage support, documenting the origin-time offset. Check known-translation component signs, masks and fixed-location sampling. This measures sensitivity in the pilot cases only.
3. For catalogue-wide inference about the backward tracker, inventory verified backward products and reconstruct missing eligible intervals once, with restartable storm checkpoints and independent readback. Report the backward semivariograms and the one-step current-track comparison, including areas with weak prior support. Keep the two direction series identifiable.
- Interpret where persistence adds useful local information and where support or real motion change limits it. A reproducible gain on well-supported locations motivates an updating experiment. A gain confined to bulk motion motivates a simpler temporal background. Either outcome completes this characterisation.
