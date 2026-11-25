# Step 1: archive reuse and filter-estimation engineering

Completed 24 November 2026 under the [experiment plan](lk_response_experiment_plan.md).
Implementation: [filter kernels](../src/psteps_advect/response_filters.py),
[engineering runner](../src/psteps_advect/lk_response_engineering.py),
[entry point](../scripts/check_lk_response_engineering.py) and
[precision supplement](../scripts/check_lk_response_precision.py).

**Step 1 is complete. No LK response has been adopted and the 1152-pair matrix
has not started.** The controls establish a working calculation but expose a
short-scale identification problem with variogram-only fitting under residual error.

## Inputs and independence

Verified SHA-256 checksums of all **416 payloads** from transport_only_v1 (320)
and transport_affine_v1 (96). These remain read-only. Their complete calibration
and validation inventories together contain 96 independent seed blocks.

Known-filter controls use the off-grid beta = 2.3, 2.7, 3.1 subsets: 96 supports
per archive, **192 supports and 64 independent rain/phase blocks** in total.
The first cohort supplies 32 calibration blocks; the second supplies 32
independent engineering-test blocks. Beta conditions are paired within each
cohort, not independent replications. Both cohorts share one rainfall-parameter
environment, so this does not test environmental transfer.

Retain actual accepted LK locations, missing support and all outcomes, without
feature-count selection, truth-based rejection or seed redraw. Apply the existing
20-vector/30-pair rules. Each second-cohort beta condition has a minimum of
**23 supported members**, below the 24-of-32 formal gate. Recovery scores are
therefore descriptive engineering results, not passed scientific validation.

## Calculation and objective

Use six piecewise-linear amplitude weights in log frequency at nominal
wavelengths 128, 64, 32, 16, 8 and 4 km, with constant endpoint continuation.
Their sum is one at nonzero Fourier modes. Preserve mean motion separately;
do not renormalise filtered variance. These are numerical basis locations, not
six physical breaks. Filter interval truth and sample it at the LK locations.
Precomputed increment Gram matrices give the matched-pair semivariance:

$$
\gamma_b(\mathbf g)=\mathbf g^\mathsf{T}Q_b\mathbf g.
$$

Use ordinary nonwrapping pairs, not an FFT of sparse LK observations. Apply
each component's full-grid truth SD as the same scale for prediction and control
observations. Minimise log differences of ensemble-median semivariances in bins
wholly within 5–100 km, equally weighting beta, component and bin. Gains lie in
[0,2]. Four-fold member-block cross-validation tests roughness penalties 0,
1e-4 and 1e-2. Noiseless controls select zero; noisy controls select 1e-4.
These are engineering choices, not a frozen scientific specification.

Identity and partition/mean errors are below 5.4e-15 m/s. Recomputed physical LK
variograms agree with archived standardised values converted back to physical
units within 3.8e-12. Explicit-pair tests verify the quadratic and missing-bin
contracts. For a noiseless filter exactly in the basis, maximum gain error is
3.3e-9 and second-cohort log RMSE is 1.24e-10.

## Known-filter results

Controls are a known six-band response, Gaussian smoothing (sigma 8 km, gain
0.9), and discrete circular averaging (radius 15 km, gain 0.9). Test both
noiseless outputs and outputs with independent Gaussian point residuals of SD
0.1 times **original truth** SD. This noise is an artificial estimator control,
not rainfall evolution or an operational LK-error model. Its known variance is
included in predictions; no nugget is fitted to or subtracted from actual LK
observations. Finite-sample residual cross terms remain in measured curves.

| Known control | Test log RMSE, no residual | Test log RMSE, 0.1-SD residual |
| --- | ---: | ---: |
| Six-band response | 0.000000000124 | 0.02355 |
| Gaussian | 0.00988 | 0.02669 |
| Circular average | 0.01149 | 0.02806 |

Gaussian/disk scores include basis representation error. In particular, signed
disk Fourier lobes cannot be represented by a nonnegative response. A separate
known-family grid search includes the true widths among its candidates and
recovers sigma = 8 km and radius = 15 km, gain 0.9, without noise. With noise it
still selects those widths, with gains 0.8996 and 0.9000; second-cohort log RMSE
is 0.02669 and 0.02508. This is an optimistic same-family solver control, not a
claim of continuous-width identifiability for LK.

### Main caution: a curve match is not filter recovery

The band control's true 4-km gain is **0.02**. With the known 0.1-SD residual,
variogram fitting estimates **0.2302**, despite test log RMSE of only 0.02355.
Including known noise variance does not eliminate finite-ensemble ambiguity.
Local Jacobian conditioning is not sufficient evidence of useful gain precision.

An additional paired-vector diagnostic fits the same gains with equal supported-
member/component and beta weights. It estimates the noisy 4-km gain as
**0.02040**. Its maximum gain error is **0.00300**, versus **0.21017** for
variogram-only fitting. Paired vectors distinguish responses with similar
variograms in this control. Actual LK errors may correlate with truth and
include large failures, so this does not prove ordinary least squares is an
unbiased LK-response estimator. This diagnostic was added during engineering;
it does not silently replace the accepted scientific objective.

## Boundary treatment

Replay one member block at each beta, retaining float64 images and interval
truth over a 750-km support. The central 250-km field tiles that larger truth
within **1.33e-12 m/s**. These are three paired beta conditions, not three
independent boundary-validation realisations.

For Gaussian sigma = 4, 8, 16 and 32 km, compare periodic central-grid filtering
with spatial filtering of the larger truth using a 250-km halo and six-sigma
truncation. Periodic RMSE is below **3.4e-9 truth SD**; reflecting cropped edges
produces full-grid RMSE of **0.026–0.181 truth SD**. Interior-only discrepancies
are much smaller, confirming an edge effect.

Periodic filtering is appropriate for this verified periodic synthetic protocol.
Do not transfer that condition automatically to observed radar domains. The
initial engineering_v1 reference was 500 km; its halo did not cover six sigma
for the widest kernel. The final engineering_v2 expands it to 750 km. Both
versions are retained; reused seeds/supports are not extra independent evidence.

## Precision and interval truth

Three seed/source replays reproduce archived float32 images, feature locations,
outlier masks and original float64 LK velocities exactly. New engineering
outputs retain original images, float64 grid truth and larger-support truth.

- Grid float32 rounding changes velocity by at most **4.77e-7 m/s**; the sampled
  rounding contribution is at most **4.66e-7 m/s** in these cases.
- LK from rounded image previews preserves locations/masks in these cases but
  changes velocities by up to **0.000356 m/s**. Previews are not a bit-exact
  tracking replay contract.
- Sampled grid truth and separately inverted sparse truth differ by up to
  **0.001124 m/s** at the original 1e-4-pixel tolerance. All tested source
  locations are integers: this is not bilinear interpolation error. Dense and
  sparse solves can stop on different iterations.
- A supplementary replay at **1e-7 pixels** reduces that discrepancy to at most
  **1.16e-6 m/s**. Original archived truth is unchanged.

For new runs, retain original tracking inputs and float64 truth, use the tested
tighter inversion tolerance, and record it. The existing small precision
differences do not explain the large observed short-scale LK attenuation.

## Decisions before the prospective matrix

1. Reuse the archives for development with their support and single-environment
   limitations intact.
2. Use periodic filtering for this synthetic protocol, with verified halo and
   no post-filter variance adjustment.
3. Do not freeze six variogram-fitted gains as a reliable short-scale LK response.
   Compare paired-vector fitting with variogram agreement as a diagnostic, or a
   predeclared joint criterion. Review that choice before the scientific freeze.
4. Retain simple Gaussian/averaging baselines and test residual/truth dependence.
   Neither artificial white noise nor a difference of variograms is an
   operational error model.
5. Conditional nowcast perturbations remain a later stage, requiring uncertainty,
   temporal and forecast validation beyond these engineering controls.

Step 1 provides a working calculation and actionable limitations. It does not
adopt an LK filter, recover an observed latent field or start the larger matrix.

## Outputs and reproduction

[Recovery figure](../figs/lk_response_engineering_recovery.pdf)
([PNG](../figs/lk_response_engineering_recovery.png),
[caption](../figs/lk_response_engineering_recovery_caption.txt));
[boundary and test-cohort checks](../figs/lk_response_engineering_checks.pdf)
([PNG](../figs/lk_response_engineering_checks.png),
[caption](../figs/lk_response_engineering_checks_caption.txt)). Both are greyscale
PDF/400-dpi PNG with provenance. Gain curves have no confidence bands; the noise
contrast is a sensitivity test, not an uncertainty interval.

Final external archive: ~/data/alan/psteps_advect_data/runs/paper/lk_response/engineering_v2/.
It contains inventories, source snapshots, quadratic and sampled-vector banks,
summaries, boundary/precision arrays, strict-tolerance supplement and checksums.
Building the 192-support bank takes about 13.4 s and fitting controls about
26.7 s here; neither timing describes full scientific or operational throughput.

Run the engineering entry point with an explicit new --archive path. Existing
directories are refused for generation. Its --analyse-only option refits and
redraws from the bank. The precision supplement takes the same --archive path
and refuses to overwrite an existing supplement. These commands do not launch
the prospective matrix or change databases/historical run contents.

## Verification

All **69 paper-repository tests pass**, including eight new filter/estimator
tests. An independent audit verifies all 416 input payload checksums, source
snapshots, stricter-truth payloads and figure provenance. Separate pdist and
histogram calculations on six archived supports reproduce the artificial
semivariances within 2.84e-14, and the known-band quadratic identity holds across
the bank. All **2202 original external run files** inventoried before migration
retain their sizes, modification times and recorded metadata/source hashes.
Both figures were visually inspected. No database writes, commits or pushes
were performed.
