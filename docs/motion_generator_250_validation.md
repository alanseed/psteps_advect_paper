# Direct 250-km motion-generator validation

## Scope and domain decision

Validate the existing motion generator before rainfall evolution, LK or inverse
calibration against observations. Generate U and V directly on the complete
250 × 250, 1-km lattice. This defines a finite periodic model with no wavelengths
longer than 250 km. Retained modes receive the prescribed power-law filter.
The consequences for 30–100 km variogram lags must be measured, not assumed small.

A variogram lag is a separation receiving contributions from many wavelengths.
The asymptotic relation zeta2=beta−2 is not an exact finite-grid acceptance test.
This study concerns apparent-motion components, not wind velocity, and leaves
the completed parent-domain experiments unchanged.

## Generator and independent realisations

The [validator](../src/psteps_advect/validate_motion_generator.py),
called by [the script](../scripts/validate_motion_generator.py), invokes the
previous experiment's frozen generation function with shape (250,250).
Gaussian white noise is Fourier filtered with amplitude |k|^(−beta/2), its DC
mode removed, and the field affinely adjusted to the specified sample mean and
population standard deviation. There is no empirical quantile mapping.

The physical U/V means are approximately (4.2191,3.4162) m/s and standard
deviations (2.1479,2.0503) m/s. Sample moments are checked separately from
standardised spatial structure. Neither linear filtering nor affine adjustment
forces one finite spatial histogram to equal Normal quantiles. Exact marginal
Normality after random sample-variance adjustment is not tested here.

Seven calibration inputs beta=2.2,2.4,…,3.4 each have 128 independent U/V pairs.
Held-out inputs beta=2.3,2.7,3.1 each have 128 further pairs in a disjoint seed
namespace: **1280 pairs / 2560 component fields** in total. Members are paired
across beta, not counted as independent across beta. U and V consume consecutive
independent arrays from the motion RNG, matching the existing implementation.
There are 256 independent phase-pair streams across the two namespaces; the
1280 generated pairs must not be treated as 1280 independent replicates.
Changing lattice shape changes where RNG draws land; these are not paired crops
of the old 1000-km fields. No outcome-dependent selection or redraw is allowed.

## Checks fixed before generation

Configuration, seed policy, frozen generator source, package versions and these
thresholds are saved before running:

| Check | Threshold |
|---|---:|
| Absolute sample mean and SD errors | 1e-10 |
| Maximum affine reconstruction error | 1e-10 |
| Relative Fourier-transfer L2 error | 1e-10 |
| Periodic covariance/increment identity error | 1e-10 |
| Ensemble-mean spectral exponent error | 0.03 |
| Large-ensemble held-out inverse error | 0.10 |

The inverse tolerance is half the input grid spacing. These are numerical and
working-resolution criteria, not formal simultaneous hypothesis tests.

## Spectral validation

Replay each component's white-noise stream without advancing the caller.
Predict every nonzero Fourier coefficient using its actual white-noise
coefficient and |k|^(−beta/2). Resolve the final scalar gain using the requested
SD and Parseval's identity, independently of the generator's spatial
normalisation. Compare predicted and measured coefficients in relative L2 norm.
A second output with m=0,s=1 from the same noise verifies Y=m+sZ pointwise.

A separate output-only spectral estimator takes one representative of each
complex conjugate pair, excluding DC and real Nyquist modes, within the
inscribed Nyquist circle. It averages log mode power in 24 logarithmic radial
bins, against mean log frequency. Equal-bin regression uses effective
wavelengths 4–125 km. Mean log power avoids the mode-count-dependent bias in
the logarithm of an arithmetic bin-mean periodogram. The plotted spectrum is
therefore a geometric mean, distinct from the arithmetic radial mean used
elsewhere. A deterministic exact-mode-power-law test verifies the estimator.

Report mean estimates, between-pair percentiles and Monte Carlo standard errors
across independent pairs. No spectral correction is fitted.

## Finite-grid structure functions

Use S2=2gamma with component population variance one and the existing distance
bins. Calculate ordinary all-grid-pair S2 using nonperiodic FFT correlations,
with no sparse sampling or interpolation.

Independently reconstruct circular covariance from every measured periodogram.
Its squared increments are checked against explicit spatial rolls at 1,5,25 and
50 km. Average this circular reference using the same ordinary lag-vector pair
weights as the nonperiodic estimator. A separate small-grid test verifies that
averaging the ordinary estimator over every periodic translation equals this
reference. Another test compares ordinary S2 with direct pair enumeration.

The circular reference incorporates realised modal powers and sample-variance
normalisation. It is an exact covariance/increment identity, not an independent
nominal-beta prediction. The ordinary estimator also depends on phase placement
relative to the edges. Plot ensemble means and between-realisation variability;
do not impose a straight variogram with exponent beta−2.

## Independent inverse recovery

Average U/V structure functions equally within each pair, then pairs equally.
Retain the previous objective: equal-bin mean squared log S2 discrepancy over
5–100 km, piecewise-linear log forward curves, no amplitude fit or extrapolation.
Compare six calibration/four validation members with 128/128 members. The small
comparison is a subset of the large comparison. Both use independent calibration
and validation streams, but their comparisons and beta conditions are paired.
Three held-out beta values cannot establish a general recovery guarantee.

## Findings

All six predeclared acceptance checks passed across the 2560 component fields.
Maximum absolute errors in both requested means and standard deviations were
8.9e-16 m/s. The maximum pointwise affine discrepancy was 3.6e-15 m/s;
the relative Fourier-transfer discrepancy was 6.9e-16. The circular
covariance/direct-increment identity agreed to 1.3e-15. Thus the implementation
preserves the intended filter and affine adjustment to numerical precision.

The ensemble spectral-exponent bias was −0.0045 for calibration and +0.0072
for validation, within the declared 0.03 tolerance. Monte Carlo standard errors
were approximately 0.0054 and 0.0052 respectively. The common bias across beta
within each namespace follows from the paired white-noise streams and linear
log-power filtering; it is not seven independent confirmations of accuracy.

The independent validation ensembles recover beta from ordinary standardised
S2 over 5–100 km as follows:

| Input beta | Recovery: 6 calibration / 4 validation members | Recovery: 128 / 128 members |
| --- | --- | --- |
| 2.3 | 2.3464 | 2.3114 |
| 2.7 | 2.7604 | 2.7182 |
| 3.1 | 3.1698 | 3.1228 |
| Mean absolute error | 0.0589 | 0.0174 |

No fit reached the calibration boundary. All large-ensemble recovery errors
were below 0.1, half the calibration grid spacing. The small-ensemble comparison
uses the first members of the larger ensembles, so the improvement demonstrates
reduced sampling sensitivity for this seed set, rather than an independent
comparison of two experiments. The three held-out inputs also share phase
streams.

The figures show the finite-domain structure functions and their substantial
between-realisation spread, particularly at large separations. They should be
used as the forward reference rather than imposing an exact beta−2 slope.
The circular reference is reconstructed from realised spectra; its agreement
with spatial increments validates an identity, not a separate nominal-beta
theory of the nonperiodic estimator.

These results support direct 250-km generation as a consistent baseline for
subsequent synthetic apparent-motion experiments over this exponent range.
They do not establish that omitted longer wavelengths are unimportant for
observed rainfall motion, or that the former cropped-domain inverse failure
was caused principally by normalisation. Affine rescaling preserves each
field's standardised S2 shape. Rainfall evolution, sparse sampling and LK error
remain to be evaluated against this validated baseline; no new rainfall/LK
sweep was run in this validation.

The repository test suite passed: **78 tests**, including four numerical tests
for RNG replay, direct-pair S2, the periodic covariance reference, and spectral
slope recovery.

## Archive and reproduction

Archive: ~/data/alan/psteps_advect_data/runs/motion_generator/direct250_v1/.
It retains source/configuration, component labels and diagnostics, spectra,
ordinary/circular S2, representative full fields and the checksummed numerical
cache. The seed rule and frozen source regenerate the other fields.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
      python scripts/validate_motion_generator.py

Existing completed archives are not overwritten. Reanalyse without regeneration:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
      python scripts/validate_motion_generator.py --analyse-only

Figures: [spectra and S2](../figs/motion_generator_250_structure.pdf), with
[caption](../figs/motion_generator_250_structure_caption.txt), and
[spectral/inverse recovery](../figs/motion_generator_250_recovery.pdf), with
[caption](../figs/motion_generator_250_recovery_caption.txt). Both include
400-dpi PNG versions and provenance JSON.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
