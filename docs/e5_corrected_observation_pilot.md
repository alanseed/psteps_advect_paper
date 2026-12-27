# E5 compact corrected-observation pilot

Completed 2026-12-01: 72 backward-tracked pairs from twelve paired blocks. The [shared protocol](corrected_rainfall_observation_protocol.md) defines the corrected physical observation, screening, t0 → t−5 direction and verification. Each evolution rate has its own final-step transport control from the same update-12 state; rates share the same 13 innovations. Original E5 motion settings are retained, distinct from E2's newer OK-grid calibration.

## Result

Transport-only vector RMSE stays near 1.2–1.3 m/s across rates. Evolving-field vector RMSE increases from 1.57 to 2.05 to 4.15 m/s. All 72 fields have at least 20 Gaussian8-eligible vectors (minimum 28). Evolution-related error and large-error probability remain after removing internal subthreshold texture, but the old slow-field gross-error pattern is not reproduced in this compact corrected sample.

| Rate | Condition | Mean eligible vectors | Vector RMSE (m/s) | Median field RMSE (m/s) | Mean P(error >5 m/s) | Mean P(error >10 m/s) |
|---|---|---:|---:|---:|---:|---:|
| Slow | transport | 72.7 | 1.254 | 1.215 | 0.12% | 0.00% |
| Slow | evolving | 72.3 | 1.571 | 1.454 | 1.01% | 0.00% |
| Median | transport | 74.2 | 1.248 | 1.271 | 0.00% | 0.00% |
| Median | evolving | 69.2 | 2.054 | 1.679 | 1.77% | 0.50% |
| Fast | transport | 69.1 | 1.196 | 1.219 | 0.00% | 0.00% |
| Fast | evolving | 65.0 | 4.155 | 2.533 | 6.30% | 1.77% |

All estimates in this table use Gaussian8-eligible locations and error relative to **unfiltered backward truth**. Vector RMSE is the square root of the equal-field mean squared vector norm; it is not the equal-component RMSE used by older E5 tables, which differs by a factor of the square root of two. Exceedances are probabilities for the vector-error norm, averaged equally over fields; they are not pooled-vector binomial estimates. Median field RMSE shows the influence of a few large-error cases, particularly at the fast rate.

The slow/median/fast zero-correlation times are 595.67/365.29/218.19 minutes; nominal chi30 values are 0.04675/0.07624/0.12764. These are prescribed model descriptors, not independently estimated correlations of the thresholded observed fields.

![Corrected E5 pilot](../figs/corrected_observation/corrected_e5_pilot.png)

Editable caption: [text](../figs/corrected_observation/corrected_e5_pilot_caption.txt).

## Pairing and support sensitivity

| Rate | Mean evolving minus control vector MSE (m²/s²) | Conditional bootstrap 95% interval |
|---|---:|---:|
| Slow | 0.896 | 0.417, 1.349 |
| Median | 2.661 | 1.322, 3.909 |
| Fast | 15.833 | 5.800, 25.864 |

The bootstrap uses 4000 draws of the two blocks within each of six fixed environments. Twelve blocks are the replicate units; conditions, rates and individual vectors are not independent replicates. These intervals describe this small conditional development sample. They do not establish a population distribution or an additive evolution-noise variance: evolved and control images can produce different feature locations, and LK's response to evolution is nonlinear.

An additional sensitivity analysis retains identical t0 detector coordinates in each control/evolving pair, with the same Gaussian8 eligibility rules and a minimum of 20 matched vectors:

| Rate | Supported matched blocks | Control vector RMSE (m/s) | Evolving vector RMSE (m/s) |
|---|---:|---:|---:|
| Slow | 11/12 | 1.191 | 1.257 |
| Median | 9/12 | 1.201 | 1.403 |
| Fast | 3/12 | 1.079 | 1.568 |

This selects a progressively smaller, more persistent feature population, especially at the fast rate. Its lower errors cannot be interpreted as a correction to the main estimates. The decline in matched support is itself evidence that changing feature support matters. No interpolation or kriging-based new-information claim is made from this pilot.

## Earlier slow-field extremes

In environment 1, block 0, the corrected slow evolving case has vector RMSE 2.04 m/s and maximum error 5.87 m/s, with no error above 10 m/s. Environment 3, block 0 has RMSE 1.75 m/s and maximum 6.79 m/s, also with no error above 10 m/s. Environment 3 uses a replacement parameter set, so its change cannot be attributed solely to the observation correction. The remaining raw initial fields are unchanged, but rounding also slightly changes placement in five blocks. Absence of a >10 m/s slow-case error in twelve blocks does not demonstrate that its probability is zero.

## Implication for further analysis

The original E5 tail results are not an adequate quantitative basis for a rainfall-observation error model because their observations retained internal subthreshold texture. The corrected pilot supports continuing with a corrected E5 reanalysis: evolution still affects error size and tail probability. It does not yet motivate rescaling optimisation as the next step. Keep encoding and pyramid changes parked while resolving the rainfall-fidelity limits (8/12 initial calibration tolerances met and realised occurrence below input targets), then freeze a separate corrected full-run protocol.

Do not reuse previous marginal fits, spatial covariance or Matérn/kriging parameters as if validated for this corrected observation/support population. Re-estimate those from a sufficiently supported corrected archive. The present pilot is complete; no full reanalysis or new distribution/covariance fit has been launched.
