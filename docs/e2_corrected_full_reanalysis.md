# Full corrected E2 re-analysis

Completed full numerical design: 1,728 pairs, 192 blocks, six fixed rainfall environments. Both feature detection and tracking follow t0 → t−5. See the [full protocol](corrected_rainfall_full_reanalysis_protocol.md) for unchanged rain-fraction inputs, corrected observations, parameter screening and the distinct E2/E5 motion calibrations.

Gaussian8-only support reaches at least 20 eligible vectors in 1712/1728 fields; common support across all comparator kernels reaches that threshold in 1630/1728. These populations remain distinct.

## Development calibration and transfer

The original four-fold development-only comparison selected Gaussian sigma 8 km, gain 0.988103, loss `huber`, unit-gain policy `False`. Development environments were 0, 2 and 4; transfer environments were 1, 3 and 5. The model was frozen before full transfer summaries were produced. The unit-gain Gaussian8 reference remains reported throughout; no replacement was selected from transfer errors.

Gaussian8 meets the vector-response adequacy margin in **27/27 transfer conditions**. Formal spatial support is sufficient in **9/27 conditions**; the joint vector/spatial conclusion remains unresolved in the other 18. Vector adequacy and spatial support must remain distinct. Machine-readable outcome flags are retained in the archived summary.

| Transfer environment | Motion beta | Component SD (m/s) | Common-supported fields | Vector state | Formal variogram support |
|---:|---:|---:|---:|---|---|
| 1 | 2.3 | 0.7 | 29/32 | supported_margin | No |
| 1 | 2.3 | 1.1 | 29/32 | supported_margin | No |
| 1 | 2.3 | 1.9 | 28/32 | supported_margin | No |
| 1 | 2.7 | 0.7 | 29/32 | supported_margin | No |
| 1 | 2.7 | 1.1 | 29/32 | supported_margin | No |
| 1 | 2.7 | 1.9 | 29/32 | supported_margin | No |
| 1 | 3.1 | 0.7 | 29/32 | supported_margin | No |
| 1 | 3.1 | 1.1 | 28/32 | supported_margin | No |
| 1 | 3.1 | 1.9 | 29/32 | supported_margin | No |
| 3 | 2.3 | 0.7 | 30/32 | supported_margin | No |
| 3 | 2.3 | 1.1 | 30/32 | supported_margin | No |
| 3 | 2.3 | 1.9 | 30/32 | supported_margin | No |
| 3 | 2.7 | 0.7 | 30/32 | supported_margin | No |
| 3 | 2.7 | 1.1 | 30/32 | supported_margin | No |
| 3 | 2.7 | 1.9 | 30/32 | supported_margin | No |
| 3 | 3.1 | 0.7 | 30/32 | supported_margin | No |
| 3 | 3.1 | 1.1 | 30/32 | supported_margin | No |
| 3 | 3.1 | 1.9 | 30/32 | supported_margin | No |
| 5 | 2.3 | 0.7 | 32/32 | supported_margin | Yes |
| 5 | 2.3 | 1.1 | 32/32 | supported_margin | Yes |
| 5 | 2.3 | 1.9 | 32/32 | supported_margin | Yes |
| 5 | 2.7 | 0.7 | 32/32 | supported_margin | Yes |
| 5 | 2.7 | 1.1 | 32/32 | supported_margin | Yes |
| 5 | 2.7 | 1.9 | 32/32 | supported_margin | Yes |
| 5 | 3.1 | 0.7 | 32/32 | supported_margin | Yes |
| 5 | 3.1 | 1.1 | 32/32 | supported_margin | Yes |
| 5 | 3.1 | 1.9 | 32/32 | supported_margin | Yes |

The paired adequacy statistic compares Gaussian8 residual component MSE with the frozen calibrated response, normalised by full-grid truth component variance and averaged over U/V. The original 0.05 engineering margin, support requirements and 1,000-draw block uncertainty are retained. Detailed numerical scores, all budgets and support counts are in `e2_analysis/analysis/summary.json` and `per_field_scores.json` in the archive.

![Transfer adequacy](../figs/corrected_observation_main/e2_transfer_adequacy.png)

Bootstrap width selections were 8 km: 975/1000, 10 km: 25/1000. The gain 2.5/50/97.5% quantiles were 0.9762, 0.9884, 1.0072. It holds the development-selected loss and unit/free-gain policy fixed; it does not establish a unique physical filter.

## Scope and provenance

The known stochastic rain-fraction bias and occasional unmet native spectral tolerance were reviewed and accepted; they did not trigger input inflation or seed rejection. Environment 3 retains the screened same-storm source replacement. These are six fixed environments, not a random sample of storms. The compact pilot overlaps the first two main blocks per environment, so those observations are not additional replicates and environmental transfer is not pristine blinded validation. No synthetic field-evolution claim is made from E2.

All observed images, backward references and stored scores passed full readback. The final acceptance record distinguishes completed execution, numerical verification, response adequacy and spatial-support limits.
