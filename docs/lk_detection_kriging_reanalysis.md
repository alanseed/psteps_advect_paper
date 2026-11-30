# Matérn kriging evaluation of enhanced LK detection

## Main finding

Kriging provides a more informative test of the added observations than IDW
alone, but the answer depends on the chosen covariance specification.
With the component-wise Matérn fits to observed Sydney LK vectors, baseline
reconstruction improves relative to IDW, while the extra detector union
produces **no detectable further improvement** in the selected environment.
The older archived reconstruction model yields a modest gain from adding
vectors but has larger absolute errors here.

This is a new reconstruction-only analysis of the 16 pairs and 22 observation
sets from [experiment 2](lk_enhanced_detection_experiment.md). No rain fields,
advection, detections, tracks or eligibility masks are changed. All 704
member/model/condition results are stored in:
`~/data/alan/psteps_advect_data/runs/paper/lk_perimeter/enhanced_detection_kriging_v1/`.

## Two existing specifications

Freeze both models before examining this reanalysis. Do not tune parameters
separately for the baseline and augmented observation sets or fit them to
the synthetic transport truth.

1. **Archived reconstruction model:** the exact Matérn/ordinary-kriging
   configuration used for `syd_2025_matern_ok_motion_v1`: common U/V smoothness
   0.23, scale 120 km, observation nugget divided by structured sill
   0.7722155, numerical diagonal jitter 0.00000001. This is the historical
   synthetic-covariance-based reconstruction specification, not the later
   fit to observed Sydney sparse vectors.
2. **Observed component fits:** exact primary 5–100 km Matérn parameters from
   `lk_variograms/spatial_structure_v1/summary.json`, fitted to standardised
   accepted LK apparent-motion components. U uses scale 38.5598 km,
   smoothness 0.87710 and structured variance 1.15773; V uses 39.7220 km,
   smoothness 0.8841 and structured variance 1.2308. The fitted nuggets are
   at the numerical lower bound, approximately 0.00000001. Convert each
   nugget to a nugget/structured-sill ratio for the kriging implementation.
   The numerical JSON retains full source precision.

The observed fits are descriptive observation-space covariances, not an
identified latent transport covariance. Their near-zero nugget does not
establish negligible LK error: spatially correlated errors and unresolved
motion cannot be uniquely assigned to an independent nugget. The empirical
fit's reported held-out performance concerns variogram shape, not validation
of this synthetic reconstruction task. The exploratory pooled shared fit
quoted in the paper notes is not substituted for the exact component fits.

Both models use the same Matérn argument convention,
sqrt(2 times smoothness) times distance divided by scale. Ordinary kriging
estimates an unknown constant mean by generalised least squares for each
component. The absolute structured sill cancels from prediction weights
when its nugget ratio is held fixed; no rescaling to the known synthetic
component variance is applied. Use existing production kriging with a 0.02-km
covariance lookup out to 600 km and no declustering.

## Evaluation

Use the exact experiment-2 original-rain grids, fixed baseline gap subsets
and 40-km evaluation-grid sensitivity, with unchanged 20-km eligibility for
the sparse observations. Compute actual Euclidean-vector RMSE against the
saved finite-interval transport truth. These measured errors, rather than
model-implied kriging variances, determine whether extra tracks help.

Repeat each reconstruction using exact transport displacement at its eligible
source coordinates as an oracle comparison. The same covariance/nugget is
retained in that comparison. Thus the oracle comparison is conditional on
the fixed estimator and is not an optimised noise-free geometry bound.

All metrics are equal-member means. Bootstrap intervals resample the 16
paired independent synthetic members, conditional on one observed rainfall
parameter environment. They are exploratory and unadjusted for the detector
and covariance comparisons; there is no independent holdout for this choice.

## Results

Mean fixed-grid RMSE in m/s:

| Reconstruction | Original detections | Original + all binary | Original + all detectors |
| --- | ---: | ---: | ---: |
| IDW, experiment 2 | 0.60176 | 0.59946 | 0.59948 |
| Archived Matérn specification | 0.64177 | 0.63303 | 0.63265 |
| Observed-component Matérn fits | 0.59083 | 0.59095 | 0.59126 |

The observed-component model reconstructs the original observations better
than either IDW or the archived kriging specification for this synthetic
environment. Adding all detector candidates changes its mean RMSE by
+0.00043 m/s (about +0.07%), with paired member-bootstrap interval
-0.00123 to +0.00185 m/s. The original support-gap RMSE changes from
0.81763 to 0.81965 m/s. There is no demonstrated extra reconstruction benefit
under this specification, despite the increased vector count.

For the archived specification, adding all detectors reduces mean RMSE by
0.00912 m/s (about 1.42%), with interval -0.01113 to -0.00712 m/s.
Gap-grid RMSE changes from 0.84010 to 0.83533 m/s. This indicates a modest
gain under this reconstruction model, although its final error remains
higher than the original-detector error under the observed-component model.

With the 40-km evaluation-grid exclusion, changes are approximately
-0.00815 m/s for the archived model and +0.00087 m/s for the observed fits.
The broad contrast between the models therefore persists. The full condition
matrix, intervals and grid sensitivities are in `summary.json` and
`summary.csv`; no winner is selected from these exploratory comparisons.

The observed-component oracle RMSE decreases from 0.46078 to 0.44148 m/s
when all detectors are added, about 4.2%. Thus the added locations have
some geometric value under this estimator, but using actual LK estimates
does not realise that gain. This comparison does not uniquely partition
tracking and interpolation errors or establish an independent error model.

The defensible interpretation for the support discussion is therefore:
**more accepted vectors increase sampling density, but their incremental
value depends on observation errors, spatial redundancy and the reconstruction
covariance. In this controlled environment, additional perimeter detections
provide little benefit when reconstruction uses the observed-component
Matérn fits.** A general claim that extra tracks contain no new information
would be stronger than these comparisons support.

## Verification and reproduction

All 27 targeted tests pass, including two new numerical controls comparing
production kriging with an independent augmented ordinary-kriging solve and
checking constant-field preservation with a nonzero nugget. One existing
singular-matrix warning remains in the E2 reverse-LK control.

All 704 saved prediction RMSEs and payload hashes pass readback checks.
Eight independent augmented-system comparisons use direct Bessel evaluations
for the baseline and combined union in member zero, for each component and
each model. Maximum production-lookup versus independent-direct discrepancy
is 0.00000309 m/s. A separate readback verifies original grid identities,
gap/40-km/oracle errors, aggregate means and source hashes.

- [Kriging comparison figure](../figs/enhanced_detection_kriging/detection_kriging_comparison.png)
- [PDF](../figs/enhanced_detection_kriging/detection_kriging_comparison.pdf)

The separate archive contains frozen input-model documents, source code,
parent hashes, checkpoints, predictions, per-member metrics, bootstrap
summaries and verification. Original experiment-1/2 archives and the paper
checkout are unchanged.

```bash
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/home/alanseed/miniconda3/envs/bom_cases/bin/python
$PY scripts/analyse_detection_kriging.py prepare \
  --parent /path/to/enhanced_detection_v1 --output /path/to/NEW_ARCHIVE
$PY scripts/analyse_detection_kriging.py run --output /path/to/NEW_ARCHIVE
$PY scripts/plot_detection_kriging.py --archive /path/to/NEW_ARCHIVE \
  --figures figs/enhanced_detection_kriging
$PY -m pytest -q tests/test_detection_kriging.py tests/test_enhanced_detection.py \
  tests/test_perimeter_experiment.py tests/test_e2_experiment.py tests/test_e2_backward.py
```
