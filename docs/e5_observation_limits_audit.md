# E5 observation limits and gross slow-field errors

## Interpretation correction

E5's scored images omit the observation transformation needed to represent
the thresholded rainfall fields targeted by the LK study. They retain
continuous subthreshold dBR structure from the internal stochastic model.
The existing E5 results and the uint8 replay are reproducible internal-field
experiments, but their numerical error rates and rescaling gains must not be
presented as established results for thresholded rainfall observations.

The source trace explains the omission:

- `normalize_stoch_field()` and `gen_calibrated_stoch_field()` return a
  continuous internal field. `_estimate_beta()` truncates a **copy** at
  0 dBR to -0.1 for spectral calibration; it does not truncate the returned
  payload.
- `shared_utils.update_field()` explicitly documents that thresholding and
  inverse transformation are the caller's responsibility.
- E5's `sequence()` stores that raw returned field, and `one_block()` passes
  its field-12/13 pairs straight to LK without applying a rainfall observation
  transformation. Its generated innovations are also internal fields, which
  should not automatically be treated as observed rainfall images.
- The actual thresholded dB transformer uses a 1 mm/h cutoff: inverse
  transformation maps lower rain rates to zero, and forward transformation
  represents them as -0.1 dBR. Missing values remain missing.

Preserving negative texture by extending the uint8 mapping, as in the accepted
rescaling replay, preserved E5's implementation but did **not** resolve this
scientific target mismatch. A rainfall-constrained replay is needed before
making paper claims about rescaling on the target observations.

This does not imply that continuous internal cascade states should be clipped
after every update. Apply and validate the observation operator at the image
interface; changing cascade histories would define a different evolution model.

## Bounded diagnostic

Inspect the two slow evolving fields that worsen shared-scaling mean-square
error, `e1_m000` and `e3_m000`, and their own slow transport-only controls.
These cases are **selected by their errors** and are not a validation sample.
Read the frozen E5/pilot inputs, without modifying previous payloads.

Compare native images with the exact library round trip
`DBTransformer(threshold=1).inverse_transform()` followed by `transform()`.
Keep internal evolution unchanged. Test both frozen native feature locations
and fresh detections on the respective representations, with independent
and shared-pair scaling. Use maximum pyramid levels 0, 1, 2 and 3, keeping
all other tracking and outlier settings fixed. This gives 128 diagnostic
tracking runs across four source pairs, including eight exact reproductions
of the archived native runs.

Use the same prescribed backward transport reference. Diagnostic eligibility
requires finite truth and 10-km endpoints, but does not impose Gaussian8
kernel completeness for newly detected points. Therefore the diagnostic
own-population RMSEs below are not numerically interchangeable with the
pilot's Gaussian8-supported common-population RMSEs.

## Input upper extrema are treated as coded

For the two evolving fields, upper input values are 21.29050 and 25.55328 dBR,
approximately 134.6 and 359.2 mm/h. These are finite. Each equals exactly
latent mean plus latent SD times the standard Normal 99.9th-percentile
quantile, matching the generator's clipped inverse-CDF construction. They
are numerical marginal caps, not independently established physical rainfall
maxima. No additional upper clipping at the observed source field's sample
maximum is justified by this check.

The native minimum–maximum maps and shared maps stay within 0–255, while
the fixed maps explicitly clip before uint8 conversion. There is no evidence
here that overflow, infinities or a mishandled high-intensity maximum cause
the gross errors. The relevant discrepancy is retained subthreshold texture,
together with severe matching failures.

## Most of the severe-error contribution is below the rainfall cutoff

For shared scaling on the pilot's common pre-filter population:

| Evolving case | Fraction of sources at or above 1 mm/h | Fraction of squared error at subthreshold sources |
| --- | ---: | ---: |
| e1_m000 | 34.7% | 96.8% |
| e3_m000 | 24.7% | 76.2% |

These source-intensity labels do not prove that each window is entirely dry;
LK windows can include rain around a subthreshold centre. They do show that
much of the diagnostic error budget is evaluated at features not observable
as local texture after applying the target rainfall cutoff.

At source pixel (46, 121) in e1_m000, source intensity is -2.364 dBR. Shared
scaling estimates displacement (-27.84, 5.63) pixels, compared with interval
transport velocity (-2.72, 0.71) m/s, giving error 91.89 m/s. At source pixel
(38, 156) in e3_m000, intensity is -1.754 dBR and shared-scaling error is
86.16 m/s. These are false estimated displacements; they are not extreme
prescribed motion or invalid high rainfall values. Several neighbouring wrong
tracks survive the unchanged native outlier rule.

## Coarse pyramid levels contribute to these failures

On the exact same locations eligible at every tested pyramid depth, using
native images, frozen detections and shared scaling:

| Case | Matched locations | Max level 0 RMSE | Level 1 | Level 2 | Level 3 |
| --- | ---: | ---: | ---: | ---: | ---: |
| e1_m000 | 261 | 2.232 | 2.450 | 14.339 | 15.418 |
| e3_m000 | 293 | 2.126 | 3.786 | 17.823 | 18.372 |

All RMSEs are vector RMSE in m/s. At the single e1 point (46, 121), errors
are 2.93, 1.10, 86.24 and 91.89 m/s across levels 0–3. This is direct evidence
of a coarse-level failure in these cases, rather than an inference from
changing feature populations alone.

This does not establish that level zero is generally preferable. The cases
have modest true displacements, and coarse levels can be necessary for larger
motion. Nor does it uniquely separate ambiguous texture, mask/padding effects
and pyramid boundary support. With a 250-pixel domain, level 3 has roughly
31 pixels per side, comparable to the unchanged 31-pixel tracking window.
The 10-km endpoint rule does not guarantee independent coarse-level support.

## Applying rainfall limits and detecting again changes the result

At maximum pyramid level 3, thresholded rainfall images with fresh detections
give:

| Case | Native detections | Rainfall detections | Accepted diagnostic tracks | Accepted vector RMSE |
| --- | ---: | ---: | ---: | ---: |
| e1_m000 | 333 | 86 | 76 | 2.389 m/s |
| e3_m000 | 368 | 92 | 82 | 2.220 m/s |

Independent and shared mappings give identical tracks for these two
rainfall-representation cases: their minima and maxima now match between
frames.

An additional input-only audit applies the rainfall observation operator to
**all 72 pilot pairs**, without rerunning their tracking. Independent and
shared-pair encoding are byte-identical for **all 36 evolving pairs**, and
for 16 of 36 transport-only pairs. The evolving pairs combine a fixed dry
value with the same generator-imposed marginal upper cap in both frames.
Thus, with identical detector points and tracking settings, those two mappings
cannot produce different tracking results for these corrected evolving
inputs. The earlier shared-mapping gains do not transfer to the corrected
evolving pairs. Real rainfall maxima need not obey this synthetic constraint,
so scaling can still matter for real observations or other generators.

The e3 rainfall case still has a 28.06 m/s pre-filter error, which is rejected
by the native filter. Thus rainfall thresholding does not eliminate all
matching failures. Holding the old native detections fixed after removing
their subthreshold texture also leaves erroneous tracks: detector coordinates
need to be recomputed for a valid rainfall baseline, then frozen across the
rescaling methods.

Changing representation and redetecting changes the observation population;
these two-case RMSE reductions must not be labelled a pure paired tracking
improvement at unchanged locations.

## Consequence for the next pilot

Use observed rainfall representations for both feature detection and tracking,
including the branch-matched transport controls, while retaining continuous
internal evolution states. Audit realised rain fraction, wet moments and
spectra after the observation mapping. Re-establish native tracking and
eligibility on those constrained images, then freeze the new detections for
the rescaling comparison. First verify that candidate encodings differ: the
current E5 evolving pairs cannot distinguish independent from shared scaling
after the rainfall limits are applied. They can still test fixed quantisation
ranges. Keep the internal-field archives as provenance.

A replay of saved scored images can isolate the observation sensitivity.
Regenerating a physically defined constrained-rainfall transport control
requires an explicit choice of where observation mapping enters relative to
interpolation and transport. That choice should be stated before replacing
the full E5 scientific comparison; the present audit does not silently change
its stochastic evolution or transport model.

Archive:
`~/data/alan/psteps_advect_data/runs/paper/lk_rescaling/e5_limits_audit_v1/`.
It contains source image statistics, upper-cap checks, top error locations,
128 counterfactual rows, full source/vector/error payloads, matched-location
pyramid comparisons, source hashes, package versions and readback verification.
