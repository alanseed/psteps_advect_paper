# Robust spatial structure of corrected LK residuals

Completed 2026-12-01 on all 6,912 E5 pairs from the sealed corrected main archive, with 192 paired blocks, six fixed rainfall environments and six motion settings. The parent rainfall, tracking, eligibility, backwards t0 → t−5 references and rain-fraction inputs are unchanged. See the [protocol](robust_variogram_protocol.md) for formulas and definitions.

## Main finding

Large residuals explain much of the amplitude, but they do not explain away the spatial structure. At 80–100 km, pairs touching the nominal top 5% (rounded up) of residual vectors account for about 53%, 63% and 67% of the mean ordinary semivariance under slow, median and fast evolution. Both robust estimators retain a rising spatial curve, and the fixed-field cohort confirms that this rise is not solely a consequence of changing lag support. A central correlated-error structure is therefore a defensible modelling target, alongside a separately described large-error component; the present analysis does not identify an additive covariance decomposition.

## Same-support amplitude comparison

The three primary methods use exactly the same vectors and pairs in each field and bin. Ordinary semivariance targets the mean squared increment; Cressie–Hawkins and the median increment estimate Gaussian-calibrated central scale and have different targets under non-Gaussian increments. The 95%-retained ordinary estimate is a secondary comparison with changed support.

Evolving-field component-averaged semivariance, averaged over 80–100 km, in m²/s²:

| Rate | Ordinary | Cressie–Hawkins | Median increment | Ordinary, 95% retained |
|---|---:|---:|---:|---:|
| slow | 1.450 | 1.101 | 1.016 | 0.774 |
| median | 2.729 | 1.606 | 1.398 | 1.135 |
| fast | 9.424 | 4.401 | 3.300 | 3.477 |

![Physical robust variograms](../figs/robust_variograms/physical_variograms.png)

The mean curves average fields within each environment/motion cell and then supported cells equally per lag. Unavailable fields/bins remain missing. U/V are estimated separately before averaging. Pointwise uncertainty resamples whole paired blocks within each fixed environment, retaining all methods, rates and motion cases together. It does not treat pair increments as independent observations or quantify storm-population uncertainty.

In the transport controls, ordinary and both robust 80–100 km estimates differ by only about 1–4%, while 95%-retained ordinary estimates are about 27–28% lower. This demonstrates that deleting the largest residuals changes the target even in the baseline controls; the trimmed curve is not automatically the expected bulk covariance.

## Influence of large residuals

| Evolution rate | Selected extreme vectors | Mean fraction of pairs touched | Fraction of mean ordinary curve | Mean fieldwise energy fraction |
|---|---|---:|---:|---:|
| slow | largest_1pct | 3.9% | 29.8% | 19.3% |
| slow | largest_5pct | 12.5% | 53.3% | 40.1% |
| median | largest_1pct | 3.7% | 40.6% | 21.1% |
| median | largest_5pct | 12.1% | 63.4% | 43.7% |
| fast | largest_1pct | 3.8% | 40.3% | 23.4% |
| fast | largest_5pct | 11.6% | 67.2% | 47.9% |

Selection removes ceil(n×fraction) vectors when constructing this retrospective rank group; actual counts/fractions are archived. The energy diagnostic itself uses every original eligible pair. A pair touching two selected tracks is counted once. All quantities summarise 80–100 km. Mean fieldwise fractions give every supported field equal weight within its fixed cell. The fraction of the mean curve instead averages physical incident contributions first and then divides by the mean ordinary curve; high-error fields therefore have more influence on this fraction. Both are reported to keep field heterogeneity visible. Original pair denominators are retained, and incident plus nonincident contributions recover the ordinary mean exactly. This identity is pair-energy accounting, not the covariance sum of two independent processes.

![Extreme-vector influence](../figs/robust_variograms/extreme_pair_influence.png)

A small number of vectors can contribute many large pair increments. These calculations quantify their leverage but do not establish that the extremes form an independent error process. In an individual sparse bin, selected vectors can participate in most pairs, so even a median increment estimator can be affected; an increment-level robustness statement is not a vector-level breakdown guarantee.

## Shape and changing lag support

![Normalised spatial shapes](../figs/robust_variograms/normalised_shapes.png)

Descriptive straight-line fits over 20–100 km use equal bin weights, without fitting a covariance family. Slopes have units m²/s² per km. Intercepts extrapolate beyond observed short-lag support and are not identified nugget variances. High fit quality describes this range only; it does not justify extending a linear variogram indefinitely.

| Rate | Method | Slope, available support | R² | Slope, fixed field cohort | R² |
|---|---|---:|---:|---:|---:|
| slow | ordinary | 0.0084 | 0.938 | 0.0092 | 0.939 |
| slow | cressie_hawkins | 0.0057 | 0.894 | 0.0055 | 0.901 |
| slow | median_increment | 0.0045 | 0.855 | 0.0042 | 0.854 |
| median | ordinary | 0.0194 | 0.977 | 0.0155 | 0.975 |
| median | cressie_hawkins | 0.0089 | 0.875 | 0.0073 | 0.886 |
| median | median_increment | 0.0067 | 0.800 | 0.0056 | 0.829 |
| fast | ordinary | 0.0595 | 0.911 | 0.0466 | 0.904 |
| fast | cressie_hawkins | 0.0266 | 0.885 | 0.0261 | 0.949 |
| fast | median_increment | 0.0194 | 0.685 | 0.0177 | 0.913 |

For the fixed-cohort sensitivity, each retained field has at least 30 pairs in every bin across 20–100 km. Field membership is therefore identical across those lags; this selects a subset and cannot replace the full-support estimates without accounting for its changed coverage.

| Evolving rate | Fixed-cohort fields | Fixed-cohort cells |
|---|---:|---:|
| slow | 907/1152 | 36/36 |
| median | 841/1152 | 36/36 |
| fast | 756/1152 | 36/36 |

Detailed component estimates, per-bin field/cell counts, field-median summaries and paired slope uncertainty are archived. The shape-normalised curves divide each aggregate by its own 80–100 km mean; they do not equate absolute variances across methods.

## Gaussian controls and estimator interpretation

![Gaussian controls](../figs/robust_variograms/gaussian_controls.png)

| Estimator | Mean clean/analytic ratio | Range across support/range cases | Mean spike/clean ratio |
|---|---:|---:|---:|
| Ordinary | 0.997 | 0.971–1.020 | 7.07 |
| Cressie–Hawkins | 1.047 | 0.999–1.087 | 1.56 |
| Median increment | 1.114 | 1.019–1.211 | 1.08 |

Controls use six actual eligible sparse supports, ranges 10 and 40 km, variance 1 and 128 Gaussian vector fields per support/range. The isolated spike is added to the same Gaussian realisation at one sampled coordinate. No draw is rejected. The Gaussian tests of independent increments separately verify the scaling constants.

Cressie–Hawkins attenuates extremes but remains unbounded in its response to sufficiently large contamination. The median statistic is more resistant to isolated extreme increments. Correlation among increments, finite sparse support and variation of increment variance within broad lag bins produce measurable nonlinear-estimator bias even under Gaussian fields. These biases are reported without dividing the real-data curves by a speculative correction.

## What can become an error model

Keep ordinary semivariance as the empirical second-moment target when that is the intended covariance quantity. Robust curves instead describe a central increment scale and help assess which features of the spatial shape depend on extremes. A difference between ordinary and robust curves is not an additive, separately identified outlier covariance. Both correlated evolution errors and rare large errors may remain relevant to a full predictive model.

The fixed-cohort comparison tests whether changing field membership across lags contributes to the apparent shape. The Gaussian controls test estimator behaviour under a known spatial process. Neither converts robust curves directly into an operational outlier classifier or validates a previous Matérn model. For fast evolution, the median-increment slope over 20–100 km is about 0.0194 m²/s² per km versus 0.0595 for the ordinary curve. Its fixed-cohort slope remains about 0.0177 with R² about 0.91. Thus the slope is materially reduced but remains present without extreme-sensitive squared increments or changing field membership. This is a finite-range shape result, not evidence for an indefinitely linear variogram. No new kriging/intervention or covariance-family selection is implemented here.

## Verification and provenance

All 6,912 input payloads were hash-checked during computation. Ordinary and 95%-retained curves for every supported field agree with the independently audited parent archive; maximum ordinary discrepancy was 0 m²/s². A separate explicit pair loop verified robust estimates and influence fractions for 72 selected fields. Five estimator/support tests passed. Final acceptance records Gaussian controls, source hashes, parent immutability and unchanged-payload restart verification.

External archive: `/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/robust_variograms_v1`. PNG/PDF figures have editable caption text in `figs/robust_variograms/`. The full corrected parent remains sealed and unchanged.

Sources: [Cressie and Hawkins (1980)](https://doi.org/10.1007/BF01035243), [gstat documentation](https://r-spatial.github.io/gstat/reference/variogram.html). The median scaling constant follows the absolute Normal median explicitly given in the protocol; no external package convention is assumed.
