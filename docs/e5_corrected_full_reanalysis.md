# Full corrected E5 re-analysis

Completed full design: 6,912 pairs from 192 blocks, six fixed rainfall environments, six motion settings, three evolution rates and transport/evolving conditions. Feature detection is at t0 and tracking is backwards to t−5. The [full protocol](corrected_rainfall_full_reanalysis_protocol.md) preserves the earlier E5 motion calibration and details the corrected rainfall observation. No rain-fraction inflation, alternative encoding or pyramid tuning was introduced.

## Errors and tails

Corrected observations retain a clear evolution response: total vector RMSE increases across slow, median and fast evolution while transport controls stay near 1.9 m/s. Large residuals persist most frequently at the fast rate. The support-selected results below show why this cannot be reduced to an additive noise contribution at an unchanged set of features.

| Population | Rate | Condition | Supported fields | Total vector RMSE (m/s) | Residual vector RMSE (m/s) | Mean P(residual >5 m/s) | Mean P(residual >10 m/s) |
|---|---|---|---:|---:|---:|---:|---:|
| ordinary | slow | transport | 1152/1152 | 1.947 | 1.130 | 0.11% | 0.00% |
| ordinary | slow | evolving | 1152/1152 | 2.327 | 1.667 | 1.29% | 0.19% |
| ordinary | median | transport | 1152/1152 | 1.930 | 1.108 | 0.14% | 0.00% |
| ordinary | median | evolving | 1152/1152 | 2.826 | 2.301 | 2.73% | 0.55% |
| ordinary | fast | transport | 1150/1152 | 1.911 | 1.076 | 0.14% | 0.00% |
| ordinary | fast | evolving | 1145/1152 | 4.661 | 4.334 | 8.67% | 3.00% |
| retained95 | slow | transport | 1151/1152 | 1.849 | 0.980 | 0.00% | 0.00% |
| retained95 | slow | evolving | 1150/1152 | 2.020 | 1.237 | 0.18% | 0.01% |
| retained95 | median | transport | 1151/1152 | 1.834 | 0.954 | 0.00% | 0.00% |
| retained95 | median | evolving | 1150/1152 | 2.176 | 1.474 | 0.77% | 0.04% |
| retained95 | fast | transport | 1147/1152 | 1.827 | 0.922 | 0.00% | 0.00% |
| retained95 | fast | evolving | 1142/1152 | 3.078 | 2.584 | 4.58% | 0.94% |

Percentages are rounded to two decimal places; 0.00% can include positive probabilities below 0.005%. Exact values are archived.

Total error is LK minus unfiltered backward truth; residual is LK minus Gaussian8-filtered backward truth. Vector RMSE uses the squared sum of U/V errors, distinct from historical equal-component RMSE. The summaries average fields within each fixed environment/motion cell, then supported cells equally. Component biases, variances, quantiles and exceedances at 2/5/10 m/s remain available per field; `e5_summary.json` also records mean component variances and tail probabilities.

![E5 errors](../figs/corrected_observation_main/e5_errors.png)

Ordinary support requires at least 20 Gaussian8-eligible vectors. The retained95 sensitivity removes the largest ceil(n/20) Gaussian8 residual norms *within each field*, then requires 20 retained vectors. Its lower errors and altered variograms describe a selected population; this is not a demonstrated prospective correction or a substitute for the uncensored error distribution.

Mean within-field component variances for the ordinary evolving residuals are:

| Rate | U residual variance (m²/s²) | V residual variance (m²/s²) |
|---|---:|---:|
| slow | 1.322 | 1.244 |
| median | 2.257 | 2.722 |
| fast | 8.234 | 9.359 |

These average each field's centred component variance; they exclude between-field bias variation and are not interchangeable with the uncentred residual MSE. The full design includes six motion settings, so its aggregate RMSE should not be compared directly with the compact pilot's single-motion-setting aggregate.

## Paired evolution contrast

| Population | Rate | Mean evolving minus transport vector MSE (m²/s²) | Conditional 95% interval | Complete paired motion blocks |
|---|---|---:|---:|---:|
| ordinary | slow | 1.624 | 1.325, 1.930 | 192 |
| ordinary | median | 4.260 | 3.368, 5.425 | 192 |
| ordinary | fast | 18.231 | 14.503, 22.727 | 190 |
| retained95 | slow | 0.653 | 0.556, 0.755 | 189 |
| retained95 | median | 1.376 | 1.172, 1.588 | 191 |
| retained95 | fast | 6.173 | 4.740, 7.871 | 189 |

These intervals use 1,000 stratified draws of 32 blocks within each of six environments, with all motion settings and conditions kept paired. Incomplete six-motion blocks remain unavailable and are counted explicitly. Different detected feature populations and nonlinear LK response prevent interpreting the contrast as an additive evolution-noise variance. Six fixed environments do not supply storm-population uncertainty.

![E5 residual exceedance](../figs/corrected_observation_main/e5_exceedance.png)

Physical exceedance curves are primary. Within-field median scaling is a secondary shape comparison; pointwise bootstrap bands are not simultaneous tail guarantees. Large errors and field-level variability remain explicitly represented; no tail fit is inferred from aggregate plots alone.

## Identical detector-location sensitivity

| Rate | Matched supported fields | Supported cells | Control vector RMSE (m/s) | Evolving vector RMSE (m/s) |
|---|---:|---:|---:|---:|
| slow | 1025/1152 | 36/36 | 1.903 | 1.985 |
| median | 799/1152 | 36/36 | 1.883 | 2.015 |
| fast | 229/1152 | 29/36 | 1.884 | 2.115 |

The subset has identical t0 detector coordinates and Gaussian8 eligibility in the two conditions, with at least 20 matched vectors. Saved backward truth agrees at each matched point. These are selected coordinates; equality does not prove persistent physical feature identity. Small detector-location shifts can break exact matches, so excluded matches do not establish physical feature disappearance. Loss of matched support is reported directly, and lower matched-population errors do not replace ordinary errors or establish an additive evolution variance.

## Second moments and spatial structure

![E5 second moments](../figs/corrected_observation_main/e5_budgets.png)

Signed component budgets close numerically: total error second moment equals smoothing distortion plus estimation residual plus their signed cross term. Each normalised component uses the same full-grid backward-truth variance. The cross term is not an independent noise contribution.

![E5 sparse spatial structure](../figs/corrected_observation_main/e5_spatial.png)

Residual semivariograms retain sparse sample locations, the 30-pair-per-field-bin rule and unavailable-bin counts. Ordinary and retained95 component curves and per-field support are archived. These descriptive curves do not identify a dense-grid covariance or validate previous Matérn/kriging parameters for this corrected population. No new covariance family has been fitted.

## Generator and execution limits

All 192 initial fields are accounted for; 127 met native spectral calibration tolerance and 0 whole-block QA rejections occurred. The known occurrence bias was reviewed and accepted. Realised rain fractions and observed moments remain recorded per block; neither sparse rain nor spectral distance triggered seed selection. Source environment 3 uses the same screened replacement as the pilot. Initial centring acts on storage-equivalent observations and can differ slightly from legacy placement.

Earlier E5 quantitative tail summaries retained subthreshold internal texture and should not be substituted for these corrected rainfall-observation results. Old/new changes also include the documented replacement and rounding/placement effects. The full original block bank is reused, with no extra independence attributed to the overlapping compact pilot.

## Verification and archive

Independent readback verified all 1728 E2 and 6912 E5 pairs, 17280 observations, masks, backward truth, physical units and scores. It repeated 78 native LK extractions and 6 complete 13-update evolution sequences. Maximum independent renderer discrepancy was 0; maximum direct truth discrepancy was 0. The final acceptance inventory records restart invariance and checksums.

Archive: `/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_main_v1`. Review figures have PNG/PDF versions and editable caption text under `figs/corrected_observation_main/`. Full per-field population scores, retained indices, budgets and variograms are preserved in the independently checked partition records. No manuscript edit or remote publication is included.
