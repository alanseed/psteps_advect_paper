# Synthetic LK perimeter proof of concept

## Questions and scope

Does stronger contrast at a rainfall threshold produce additional usable
perimeter tracks? Do these tracks reduce motion-estimation error or provide
information beyond the existing sparse observations?

This experiment uses one jointly middle-tercile observed rainfall parameter
record, 16 independent synthetic rain/motion realisations and nine paired image
preprocessing settings per realisation. Rainfall evolves by transport alone.
This is a proof of concept for one environment, not a population optimisation.
All observational times below are UTC.

Worktree: `/home/alanseed/alan/psteps_advect_perimeter`, branch
`experiment/lk-perimeter`, based on `a353572`. The existing paper worktree and
its uncommitted files are retained unchanged. All database access is read only.

Accepted numerical archive:
`~/data/alan/psteps_advect_data/runs/paper/lk_perimeter/middle_tercile_v2/`.
The development `v1` archive is retained separately: its tercile boundaries
were serialized as strings. Version 2 corrects that metadata and regenerates
the experiment with the same source selection and seeds.

## Observed source selection

Use the frozen Sydney 2025 E1 per-time characterisation population with finite
latent mean, latent SD and rain fraction and available rainfall spectra:
23,133 records. Compute each descriptor's marginal one-third, median and
two-thirds quantiles with equal-field weights and NumPy's linear convention.
Retain records lying within all three middle terciles and with an available
matching dense ordinary-kriging motion field. There are 1,385 such candidates.
Select the smallest mean squared distance to the three marginal medians,
normalising each descriptor by its middle-tercile width. Break ties by time.
This selection uses no synthetic LK outcome.

| Descriptor | Lower tercile boundary | Selected value | Upper tercile boundary |
| --- | ---: | ---: | ---: |
| Latent mean (dBR) | 1.9046 | 3.1881 | 4.2030 |
| Latent SD (dBR) | 4.1972 | 4.5859 | 5.1932 |
| Rain fraction | 0.061824 | 0.096000 | 0.136261 |

Selected field: **9 August 2025, 08:25 UTC**, filename
`syd_1km_qpe_2025-08-09T08:25:00.nc`, field-parameter ID
`6b02814baa0559f2313fede6`. Read this record from `BOM_advection` and verify
its document hash against E1 before freezing it as BSON. Rainfall spectral
parameters are retained from this same record: beta_1 = -1.33157,
beta_2 = -2.47617, scale break = 15 km.

Read the matching 250 by 250 dense reconstructed motion field, verify its
checkpoint checksum, decode physical m/s, and independently calculate the
full-grid component means and population SDs (ddof=0):

| Component | Mean (m/s) | SD (m/s) |
| --- | ---: | ---: |
| U | -5.24050 | 0.63187 |
| V | 6.06234 | 0.80342 |

These describe the reconstructed field at the selected time. They are not
estimates of latent wind truth or population-median motion.

## Generation, transport and preprocessing

Use the existing `inverse_calibrated_v2` stochastic rainfall generator, with
the observed latent Normal location/scale, rain fraction and spectral
parameters. Retain calibration distance, attempts, tolerance outcome and raw
generated dBR. Convert retained positive dBR to mm/h, with nonpositive
generator output treated as dry zero. The generator has a 1 mm/h base cutoff;
this experiment does not reconstruct measured or synthetic subthreshold rain.
All 16 selected generator realisations achieved their calibration tolerance.

The observed inputs are not exact realised wet-field moments. After applying
the positive-dBR cutoff, mean realised rain fraction is **0.07398**, ranging
from 0.07306 to 0.07517, versus the 0.096 input parameter. Mean realised wet
dBR mean/SD are 5.091/3.368, distinct from latent Normal location/scale.
Mean realised spectral slopes are -1.262/-2.504. These are recorded in
`realized_rainfall.json`; no seed is replaced to improve subsequent LK results.
Mean retained fractions at the 2 and 5 mm/h test thresholds are 0.05045 and
0.01994 respectively.

Generate independent U and V power-law fields with beta = **2.5**, zero DC
before adding the component means, and rescale each full-grid component to
the observed population SD. Use a 250 by 250 grid at 1 km spacing. A fixed
namespace seed produces separate rainfall and motion seeds for each member.
The same rain/motion pair is reused for all preprocessing settings.

Advect **rain rate**, before any test preprocessing, over 300 seconds using
the native semi-Lagrangian renderer, one iteration and bilinear interpolation.
Out-of-domain inflow is NaN, with no wrapping and no rainfall evolution.
Consequently this is explicitly a rain-rate transport experiment; results
need not equal bilinear transport of an already transformed dBR image.

Cross thresholds of 1, 2 and 5 mm/h with contrasts of 0.1, 3 and 10 dBR.
Retain 10 log10(rain rate) where rain rate is strictly greater than threshold
T. Set finite below-threshold pixels to 10 log10(T) minus the chosen contrast.
Preserve NaNs. Apply the same transformation independently to each image.
The 1 mm/h, 0.1 dBR combination reproduces the current preprocessing baseline.

Keep the frozen research LK settings: Shi-Tomasi quality 0.025, maximum 1,000
corners, 5-pixel separation; 31-pixel tracking window, pyramid maximum level
3, minimum eigenvalue 0.00003; 3-pixel morphological opening; unchanged
3.5-standard-deviation/20-neighbour outlier rejection. Analyse sparse vectors
before declustering or dense interpolation.

## Truth, eligibility and attribution

Track forward from the initial image. Invert the saved renderer pullback map
at every successfully tracked source point, using the existing bounded solver.
The resulting finite-interval forward displacement is the reference, rather
than Eulerian velocity multiplied by time. Convert vector errors to m/s using
1,000 metres per pixel and 300 seconds. An unconverged interior inversion
fails execution rather than silently dropping a track.

Eligible tracks pass native outlier rejection and have converged transport
truth. Initial source, estimated destination and true destination must each
be at least 20 pixels from the respective image edge or unavailable pixel.
A separate readback repeats the summary using 40 pixels. These endpoint
buffers do not guarantee complete multiscale pyramid support; that limitation
is retained explicitly.

A perimeter candidate lies within 2 pixels of an 8-neighbour retained-side
threshold contour in the original image. Missing-data boundaries are excluded
from contour construction. A **gained perimeter candidate** is an eligible
perimeter point more than 2 pixels from every eligible weak-contrast control
point at the **same threshold**. The novelty radius distinguishes moved corner
locations from approximate repeats; it is not an independence claim.

This is operational attribution to a contrast intervention plus boundary
proximity. Detector competition, morphological opening, tracking success and
outlier rejection all contribute. It does not prove exclusive causal dependence
on the perimeter. Notably, the weak-contrast baseline already places almost
all eligible features within this perimeter band in this environment.

Retain all detections, successful tracks, rejected tracks, eligibility masks,
perimeter distances, gained masks, truth, errors and both image fields.
Compare exact source-coordinate matches separately to remove support changes.
Also force tracking of the gained source coordinates on the weak-contrast
images. This diagnostic bypasses feature selection and does not repeat native
outlier rejection; it asks whether those points require stronger contrast to
be tracked successfully.

## Results

Counts and vector RMSE below are equal-member means. RMSE is the square root
of mean squared Euclidean vector error, not a per-component RMSE.

| Threshold (mm/h) | Contrast (dBR) | Eligible tracks | Gained perimeter candidates | Occupied 10-km boxes | RMSE (m/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1 | 91.0 | 0 | 74.2 | 0.582 |
| 1 | 3 | 97.8 | 17.8 | 77.3 | 0.617 |
| 1 | 10 | 101.4 | 31.1 | 80.3 | 0.668 |
| 2 | 0.1 | 62.4 | 0 | 52.9 | 0.596 |
| 2 | 3 | 66.4 | 12.1 | 54.6 | 0.652 |
| 2 | 10 | 70.7 | 21.6 | 57.0 | 0.745 |
| 5 | 0.1 | 23.9 | 0 | 21.3 | 0.656 |
| 5 | 3 | 26.0 | 4.9 | 22.9 | 0.816 |
| 5 | 10 | 28.0 | 8.3 | 23.9 | 0.918 |

Stronger contrast increases eligible track count and spatial occupancy at every
threshold. It also increases overall error. At 1 mm/h, the paired mean RMSE
increases are 0.035 m/s for 3 dBR contrast and 0.086 m/s for 10 dBR contrast;
paired member-bootstrap 95% intervals are approximately 0.022 to 0.051 and
0.066 to 0.107 m/s respectively. These are conditional Monte Carlo intervals
for this parameter environment, not observational-population confidence bounds.
Errors also increase on exact common-source subsets, so the worsening is not
explained solely by newly selected, harder locations.

The direction persists with a 40-km endpoint buffer: at 1 mm/h, mean vector
RMSE is 0.561, 0.607 and 0.660 m/s for contrasts of 0.1, 3 and 10 dBR.
Stronger contrast also increases error at the two higher thresholds under
this buffer.

Gained counts exceed net count gains because stronger contrast also loses or
relocates existing tracks. At 1 mm/h and 10 dBR, gained perimeter candidates
occupy eight previously empty 10-km boxes per member on average. Total support
adds 10.2 boxes and loses 4.1, a net gain of 6.1 boxes. Box counts are absolute
spatial descriptors over the fixed domain, not independent observations or a
claim of 10-km motion resolution.

### Do the gained tracks add information?

At each gained location, compare the new vector with a fixed IDW prediction
from the same-threshold weak-contrast eligible vectors (8 nearest neighbours,
distance power 1.25). Both are assessed against the same transport truth.
This is a local prediction diagnostic, not validation of a complete dense
reconstruction or optimal assimilation of extra observations.

Pooled RMSE across gained tracks:

| Threshold / contrast | New strong-contrast track | Same points tracked weakly | Weak-control IDW prediction |
| --- | ---: | ---: | ---: |
| 1 / 3 | 0.609 | 0.579 | 0.572 |
| 1 / 10 | 0.621 | 0.553 | 0.555 |
| 2 / 3 | 0.617 | 0.569 | 0.593 |
| 2 / 10 | 0.681 | 0.574 | 0.575 |
| 5 / 3 | 1.065 | 0.696 | 0.782 |
| 5 / 10 | 0.999 | 0.644 | 0.731 |

All gained coordinates tracked successfully on weak-contrast images when
explicitly supplied to LK. Their weak-contrast errors are smaller than their
strong-contrast errors in every pooled comparison. This supports a useful
distinction: stronger contrast helps **select** additional locations but is
not necessary to **track** those selected locations in these pairs.

The new strong-contrast vectors do not outperform the existing vectors'
interpolated prediction at their locations in aggregate. Thus spatial novelty
is demonstrated, but a net motion-accuracy benefit from those vectors is not.
Whether combining their information optimally improves a dense reconstruction
is not established by this diagnostic.

The natural follow-up is to detect on enhanced-contrast images and track the
resulting candidate set on weak-contrast images, with a controlled selection
and validation step. The present fixed-point diagnostic motivates that
experiment; it is not an independently validated replacement workflow.

## Figures, verification and reproduction

- [Counts, errors and occupancy](../figs/perimeter/perimeter_summary.png)
- [Member-zero locations and gained perimeter candidates](../figs/perimeter/perimeter_locations.png)
- [Gained-track errors and new spatial support](../figs/perimeter/perimeter_gained_errors.png)

PDF equivalents and separate editable captions accompany each PNG. Member zero
is fixed by seed order, without selecting a visually favourable example.

The archive includes selected source documents, checksums, copied numerical
source, package versions, seeds, per-member checkpoints, per-member/condition
metrics, summary CSV/JSON, logs, numerical verification and boundary sensitivity.
Execution refuses incompatible source/configuration changes on resume and checks
existing payload hashes. Development v1 is not used for accepted findings.

The readback verifies all 16 member payloads and 144 conditions, source
identities, tercile membership, observed/generated motion moments, independent
bilinear renderer reconstruction, transport-map closure, error units,
contrast-gain masks and IDW predictions. It reruns all nine settings for member
zero, including fixed-location counterfactual tracking. The tests cover
threshold/missing semantics, perimeter geometry, IDW edge cases, translation
truth and requested motion moments, alongside the existing E2 numerical tests.
All 20 targeted tests pass; one existing singular-matrix warning occurs in
the E2 reverse-LK control. Renderer readback is exact, maximum eligible
transport-map closure residual is below 0.0001 pixels, and the minimum sampled
pullback Jacobian determinant is 0.683 (a local fold diagnostic, not a global
injectivity proof).

```bash
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/home/alanseed/miniconda3/envs/bom_cases/bin/python
# Select requires a NEW destination; it reads BOM but never writes it.
$PY -m psteps_advect.perimeter_experiment select --output /path/to/NEW_ARCHIVE --members 16
$PY -m psteps_advect.perimeter_experiment run --output /path/to/NEW_ARCHIVE
$PY scripts/verify_plot_perimeter.py --archive /path/to/NEW_ARCHIVE --figures figs/perimeter
$PY -m pytest -q tests/test_perimeter_experiment.py tests/test_e2_experiment.py tests/test_e2_backward.py
```
