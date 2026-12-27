# Compact uint8 rescaling pilot using frozen E5 pairs

**Interpretation correction:** the [subsequent observation-limit audit](e5_observation_limits_audit.md)
identifies a missing rainfall observation transformation in E5. The replay
below is numerically valid for native internal fields, but its gains and error
probabilities are not established for the target thresholded rainfall images.
Rainfall-constrained detection and tracking must be reassessed before paper
claims or operational changes.

## Finding

Consistent grey-level mappings are a promising way to reduce some LK errors.
Compared with independent per-image minimum–maximum scaling, a mapping shared
by the pair lowers matched-location error variance and mean-square error at
median and fast evolution, and improves median field RMSE at all three rates.
Moderate-error exceedance probabilities generally fall. The improvement is
not uniform: severe false matches in two slow-evolution blocks make its
ordinary mean-square error worse. Transport-only controls also improve,
sometimes more strongly than evolving pairs. The pilot therefore does not
establish that rescaling specifically amplifies rainfall development or that
one mapping is universally safer.

The three fixed mappings give broadly similar results to shared-pair scaling;
there is no clear fixed gain to select from this pilot. A larger independent
replay of shared-pair scaling is justified before changing the core tracker.
No runtime or operational defaults are modified.
The magnitude of the gain must not be transferred directly to operational
rainfall images with a thresholded -0.1 dBR background: this replay preserves
the native E5 negative tracking texture, which is a different representation.

Worktree: `/home/alanseed/alan/psteps_advect_rescaling`, branch
`experiment/uint8-rescaling`, based on the published perimeter branch at
`32bcb3d`. The paper worktree, manuscript, installed packages and prior
scientific archives are unchanged.

Accepted numerical archive:
`~/data/alan/psteps_advect_data/runs/paper/lk_rescaling/e5_uint8_pilot_v2/`.

## Frozen design and source selection

Reuse existing `e5_evolution_main_v1` images and reference arrays, without new
rainfall generation, motion generation, database access or seed selection.
Select the first two block identifiers (0 and 1) in each of the six E5 rainfall
environments, with motion beta 2.7 and amplitude factor 0.75. This gives
**12 independent blocks**, three evolution rates and each branch's own
transport-only control: **72 image pairs and 360 tracking runs** for five
mapping methods. Selection uses identifiers, not error outcomes.

All pairs retain the original 250 by 250, 1-km domain, five-minute interval,
12-update burn-in and native E5 evolution/transport conventions. In particular,
these are E5's older motion settings and native dBR images; they are not a
regeneration using the perimeter experiment's newer dense-motion moments or
rain-rate transport convention. The nominal chi30 settings are about 0.04675,
0.07624 and 0.12764. Each rate has its own post-burn-in texture, shared with
its own final-step transport-only control. Different rates do not share an
identical final source texture or feature population.

Retain E5's backward tracking on [after_dbr, before_dbr]. Every scaling method
receives the exact same frozen original detector coordinates for that image
pair. The native morphological opening is applied before encoding. Keep all
LK and outlier settings unchanged: 31-pixel window, maximum pyramid level 3,
minimum eigenvalue threshold 0.00003, termination criteria (3, 10, 0), and
3.5-standard-deviation/20-neighbour native outlier rejection. The small adapter
calls OpenCV directly so pySTEPS cannot rescale the prepared images a second
time. Both input images use uint8, never signed int8.

## Five mappings and an important input distinction

| Method | Grey-level mapping |
| --- | --- |
| Independent | Separate minimum and maximum for each prepared image, exactly reproducing pySTEPS |
| Shared pair | One minimum and maximum covering both prepared images |
| Fixed 20 | Fixed -25 to 20 dBR mapped to 0–255 |
| Fixed 30 | Fixed -25 to 30 dBR mapped to 0–255 |
| Fixed 40 | Fixed -25 to 40 dBR mapped to 0–255 |

All methods use the same native truncation-to-integer rule. Fixed mappings
clip to 0–255 before conversion, preventing unsigned wrapping. Masks remain
separate; as in the original tracker, invalid pixels are filled using their
own image's minimum before applying the chosen mapping. Filled pixels never
certify tracking availability.

Unlike the perimeter experiment, native E5 tracking images retain continuous
negative dBR texture. They do not have a spatially constant -0.1 background.
An initial development replay using -0.1 as the fixed lower bound flattened
about 93% of pixels. That changed the image representation substantially and
is retained only as `e5_uint8_pilot_v1`, a superseded clipping diagnostic.
It is not used for the accepted comparisons.

An input-only audit of the 144 prepared frames finds extrema of -21.31854
and 25.55328 dBR. The corrected lower bound is fixed at -25 dBR to preserve
that native negative texture. The three upper bounds remain 20, 30 and
40 dBR; the observed source rainfall fields have maxima below 100 mm/h,
providing the original physical guide for these upper limits. No truth error
is used to optimise the revised lower bound. This is an engineering pilot,
not a blinded or independently validated parameter selection.

No pixels are clipped below the corrected lower bound. Only Fixed 20 clips
above its upper bound, at most 0.072% of valid pixels in any prepared frame.
Fixed 30 and Fixed 40 have no intensity clipping. Their quantisation steps
are approximately 0.1765, 0.2157 and 0.2549 dBR per code respectively.

## Eligibility, estimands and uncertainty

Keep E5's finite interval-truth and complete Gaussian8 reference support,
finite endpoints and 10-km endpoint clearance. Direct transport truth is the
saved destination-to-source displacement, in backward coordinates, converted
to m/s with 1,000 metres per pixel and 300 seconds. No velocity-times-time
approximation, inverse transport solve, periodic wrapping or missing-as-dry
substitution is introduced.

Retain four populations per pair:

- `pre`: each method's successful, available, boundary-valid tracks before
  native outlier rejection.
- `accepted`: that method's eligible tracks after native outlier rejection.
- `common_pre`: intersection of eligible pre-filter locations across all five
  mappings within the pair.
- `common_accepted`: corresponding intersection of accepted locations.

Common populations isolate estimate changes from track attrition and changing
outlier decisions. No location intersection is imposed between evolving and
transport-only pairs. Failed tracks have no displacement payload and are not
scored as zero error. Tracking success, accepted counts and eligibility are
retained against the full frozen detector count.

For total error relative to interval transport truth and residual relative
to the fixed unit-gain Gaussian8 prediction, retain separate component biases
and population variances (ddof=0), vector MSE/RMSE, norm quantiles, and counts
and probabilities above 2, 5 and 10 m/s. No standardisation, rank censoring,
truth-based rejection or fitted forward-response change is applied. Bias,
variance and total MSE are checked for closure; smoothing and residual terms
are not interpreted as additive error-variance fractions.

Each field/block has equal weight within its rate and condition. Headline
RMSE is the square root of the mean of the 12 field vector MSEs, not the mean
of their RMSEs. Exceedance probabilities are also averaged over fields; pooled
counts and denominators are reported separately. Median field RMSE describes
typical fields alongside the tail-sensitive ordinary mean-square score.

Use 4,000 paired bootstrap draws, resampling the two blocks within each of
the six fixed rainfall environments. Reuse the same draw indices across
methods, rates and conditions. These are exploratory conditional intervals,
not population confidence bounds or multiplicity-adjusted tests. The 72 pairs
are not independent replicates, and two blocks per fixed environment provide
limited information about uncommon failures.

Descriptive common-location error semivariograms are archived in four lag
bands (5–15, 15–30, 30–60 and 60–100 km), with pair counts. No spatial covariance
is fitted or claimed validated by this pilot.

## Results on common locations before rejection

This population has 2,289, 1,982 and 1,667 vectors across slow, median and fast
evolving fields respectively. Each row below compares the same locations.

| Evolution | Mapping | Vector RMSE (m/s) | Median field RMSE (m/s) | Mean P(error >5 m/s) | Mean P(error >10 m/s) |
| --- | --- | ---: | ---: | ---: | ---: |
| Slow | Independent | 5.209 | 3.240 | 4.012% | 1.935% |
| Slow | Shared pair | 7.302 | 1.825 | 2.848% | 1.762% |
| Median | Independent | 13.013 | 2.834 | 6.828% | 3.930% |
| Median | Shared pair | 5.719 | 2.320 | 4.886% | 1.627% |
| Fast | Independent | 11.176 | 6.589 | 13.332% | 6.424% |
| Fast | Shared pair | 6.718 | 3.914 | 12.727% | 5.495% |

Mean component error variances, in (m/s)^2:

| Evolution | Independent U / V | Shared-pair U / V |
| --- | ---: | ---: |
| Slow | 17.76 / 8.58 | 41.48 / 8.93 |
| Median | 117.25 / 41.09 | 23.42 / 7.93 |
| Fast | 76.70 / 40.85 | 30.56 / 12.25 |

Shared-pair scaling improves total field MSE in 7/12 slow, 10/12 median and
8/12 fast evolving blocks. Slow mean MSE worsens by 26.18 (m/s)^2, with
bootstrap interval -18.21 to +70.56. Two blocks (`e1_m000` and `e3_m000`)
have large increases that outweigh typical-field improvements. Median and
fast changes are -136.63 and -79.78 (m/s)^2, with intervals -241.79 to -31.43
and -98.66 to -60.91. Ordinary scores remain sensitive to severe false matches.
The signs of these three mean changes persist in the leave-one-block-out
diagnostic; no block is removed from any reported result.

The >5 m/s probability changes are -1.165, -1.943 and -0.605 percentage points.
Corresponding bootstrap intervals are approximately [-2.289, -0.047],
[-2.869, -1.019] and [-1.853, +0.664] percentage points. The fast-rate moderate
tail reduction is therefore small and uncertain despite its large MSE change.
The gain should not be described simply as a uniform reduction of all tails.

On common accepted locations, RMSE changes are 4.042 to 6.649, 12.556 to
5.562 and 10.177 to 6.001 m/s. On each method's own accepted population,
the corresponding changes are 4.492 to 6.978, 12.516 to 6.018 and 10.159 to
7.574 m/s. The main pattern is not explained solely by dropping difficult
tracks, though acceptance-population changes affect the numerical scores.

The three corrected fixed mappings produce evolving common-pre RMSEs of
about 7.13–7.40, 5.71–6.02 and 6.65–6.94 m/s across slow, median and fast
rates. Their similar response provides no compelling reason to select one
fixed gain rather than the simpler shared-pair mapping at this stage.

## Is the benefit specific to rainfall evolution?

Transport-only common-location RMSE also changes substantially:

| Branch texture / rate | Independent | Shared pair |
| --- | ---: | ---: |
| Slow | 7.262 | 2.172 |
| Median | 12.069 | 4.360 |
| Fast | 15.754 | 1.171 |

These are each branch's own texture-matched controls, not repetitions of one
unchanged transport pair. They show that the scaling issue also affects
transport-only image pairs: interpolation and changes in frame extrema can
violate the grey-level consistency introduced by separate rescaling.
The comparison is consistent with that mechanism but does not uniquely
identify it against quantisation, masks, pyramid boundaries or other numerical
effects.

The evolving-minus-control difference in mapping-induced MSE change does
not demonstrate an evolution-specific advantage. For shared-pair scaling it
is +74.19, -9.98 and +167.03 (m/s)^2 across the three rates. These are
differences of paired mapping effects, not a physical additive decomposition
of transport and evolution error. Different feature populations remain a
limitation across evolving/control comparisons.

Typical evolving errors under shared scaling still rise with evolution rate:
median field RMSE is 1.825, 2.320 and 3.914 m/s. Thus removing some scaling
sensitivity does not remove evolution sensitivity.

A fixed reference-geometry sensitivity requires source and true destination
to have 40-km clearance, retaining the native 10-km sparse tracking eligibility.
It uses the same geometry mask for every method, rather than selectively
removing a method's erroneous estimated endpoints. Evolving common-pre RMSE
changes are 4.730 to 6.875, 12.019 to 5.628 and 9.614 to 6.164 m/s. The broad
pattern persists, but neither margin guarantees complete multiscale pyramid
support on this domain.

## Artifacts, verification and reproduction

- [Common pre-filter locations](../figs/rescaling_pilot/rescaling_common_pre.png)
- [Each method's accepted population](../figs/rescaling_pilot/rescaling_accepted.png)
- [Typical fields and transport controls](../figs/rescaling_pilot/rescaling_typical_fields.png)

PDFs and editable captions accompany each PNG. The numerical archive and the
tracked review summaries retain configurations, provenance, all 1,440
pair/method/population metric rows, clipping and coverage diagnostics,
conditional bootstrap results, error structure, block influence and reference
margin sensitivities. Raw image and point payloads remain outside Git.

All 21 targeted tests pass, including native adapter equivalence, subpixel
translation, clipping without unsigned wrapping, masking, strict tail counts,
bias/variance closure, empty/failed tracks and zero-range behaviour. One
existing singular-matrix warning occurs in the E2 reverse-LK control.

For all 72 pairs, adapter baseline tracks, native outlier decisions and
Gaussian8 eligibility reproduce the E5 archive exactly. All reference values,
payload hashes, bias/variance/tail metrics and aggregate contrasts pass
readback. Thirty independently encoded OpenCV calls and outlier reruns across
six preselected image pairs reproduce every result exactly. Sources, OpenCV
binary hash, package versions, logs and checksummed per-pair checkpoints are
frozen for execution. Incompatible source/configuration changes refuse resume.

```bash
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/home/alanseed/miniconda3/envs/bom_cases/bin/python
$PY -m psteps_advect.rescaling_pilot prepare \
  --parent /path/to/e5_evolution_main_v1 --output /path/to/NEW_ARCHIVE
$PY -m psteps_advect.rescaling_pilot run --output /path/to/NEW_ARCHIVE
$PY scripts/verify_plot_rescaling.py --archive /path/to/NEW_ARCHIVE \
  --figures figs/rescaling_pilot
$PY -m pytest -q tests/test_uint8_tracking.py tests/test_e2_backward.py tests/test_e2_experiment.py
```
