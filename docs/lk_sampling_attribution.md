# Spatial-support and tracking attribution of q=2 structure functions

## Question and design

Following the [direct 250-km generator validation](motion_generator_250_validation.md),
compare the same synthetic apparent-motion realisation through four observation
supports: all grid points, uniform random locations, the accepted LK source
locations with true values, and the LK estimates at those same accepted locations.
This distinguishes spatial support from the additional departure introduced by
tracking. It does not assume that sparse sampling only adds unbiased noise.

The [runner](../scripts/analyse_lk_sampling.py) calls the
[implementation](../src/psteps_advect/lk_sampling_attribution.py).
There are 32 independent member blocks and prescribed two-dimensional spectral
exponents beta=2.3,2.7,3.1. A block shares rain and motion random streams across
exponents; beta conditions are paired sensitivities, not independent evidence.
Each block/exponent produces a pure-transport and an evolving-rain image pair,
sharing exactly the same initial rainfall and prescribed motion. Thus there are
96 rain/motion realisations and 192 image pairs, with 32 independent blocks.

Generate independent Gaussian U and V directly on the 250×250, 1-km grid with
prescribed component means and standard deviations, using the previously frozen
and validated Fourier-filter generator. Periodically extend these fields onto
the unchanged 1000-km rainfall parent solely as a transport halo: its central
250-km crop is exactly the generated field. This does not introduce independent
motion at wavelengths longer than 250 km. Rainfall generation, seven cascades,
24-step AR2 burn-in, 5-minute cadence and the selected Sydney rain parameters
remain as in the preceding experiment. Rainfall itself is still generated on
the larger parent domain, retaining its existing calibration and boundary buffer.

The evolving condition uses the previous experiment's middle temporal target,
chi30=0.1118538482 (cadence divided by the configured Lagrangian timescale at
30 km). This is a transferred controlled WRNZ setting, not a Sydney temporal
estimate. Keep operational LK settings fixed: 31-pixel window, maximum pyramid
level 3, at most 1000 detected corners, and the existing outlier policy. No LK
parameter sweep or database writes occur.

## Truth, locations and normalisation

Truth is the finite-interval displacement obtained by inverting the numerical
semilagrangian destination-to-source map, divided by the interval. It is not
approximated by local prescribed velocity times the interval. Inversion must
converge within 1e-4 pixel. Reject nonconverged sparse references from both truth
and LK together; require convergence for every full-grid reference.

The first run exposed a slow-converging full-grid point in a rough-field
realisation: its residual was 0.0002202 pixel after the frozen solver's 100
iterations. The [reference-extension runner](../scripts/repair_lk_sampling_references.py)
first calls that original solver, then permits up to 2000 additional relaxed
fixed-point iterations only at unconverged points. Existing converged outputs
remain unchanged; tolerance, seeds and generated fields are preserved. Missing
checkpoints are regenerated with this extension after the initial coordinator
finishes. A separate manifest and per-member records identify extended cases,
point counts, extra iterations, residuals and the extension source hash.
No realisation is discarded or replaced with a more convenient random seed.

For each condition use:

1. **Full-grid truth:** ordinary, non-wrapping grid-point pairs, computed by
   FFT correlations of the finite-interval transport field.
2. **Uniform support:** the same number of points as the eligible LK support,
   independently uniform over the pixel-centre extent, with true transport
   obtained by map inversion at those coordinates. This matches vector count,
   but not the LK minimum-distance constraint or clustering. It is a diagnostic,
   not an exact randomisation test for the LK sampling design.
3. **LK support, true values:** transport truth at the accepted, truth-valid LK
   source locations. This support reflects rain texture, feature detection,
   successful tracking and outlier selection, not a simple rain/no-rain mask.
4. **LK support, estimated values:** recovered displacement at exactly the same
   points, converted to m/s using the configured cadence and pixel size.

For the primary analysis, divide every component's squared increment by that
realisation's **full-grid transport-truth variance**. Average U/V equally, then
independent members equally, never weighting fields by their number of pairs.
This common denominator allows exact paired attribution. Means cancel in
increments. Retain the earlier convention of standardising each sparse
component by its own variance as a separate sensitivity; it changes the
estimand and has no additive error decomposition with the primary curves.

Use the existing separation bins, require 20 vectors and at least 30 pairs per
sparse bin, and report 5–100 km. Unsupported bins remain missing. The ordinary
full-grid and irregular-pair estimates both use actual within-bin separations;
changes in that distribution are part of the support effect.

## Attribution and uncertainty

Let D, T and L denote full-grid, sampled-truth and estimated-LK structure
functions, with the common variance denominator. The paired sampling departure
is A=T−D and the additional tracking departure is B=L−T. At every separation:

$$
(L-D)^2=A^2+B^2+2AB.
$$

Report ensemble means of all terms. The signed cross contribution can reinforce
or cancel the other contributions. Do not subtract RMSE values or interpret the
two positive terms alone as percentages of total uncertainty. These are
mean-square departures from the **same realised full-grid field**, combining
bias and variability, not errors relative to an infinite-domain ensemble law.
The full-grid curve already has finite-realisation variability.

The [uncertainty summary](../scripts/summarise_lk_sampling_uncertainty.py)
also reports the actual between-member standard deviations of D, T and L,
and the complete covariance matrix of (D,A,B). In particular:

$$
\operatorname{Var}(L)=\operatorname{Var}(D)+\operatorname{Var}(A)+\operatorname{Var}(B)
+2\operatorname{Cov}(D,A)+2\operatorname{Cov}(D,B)+2\operatorname{Cov}(A,B).
$$

This distinguishes uncertainty about the realised field from variability among
different fields. A negative covariance can make the sampled curve less
variable between members even when it departs appreciably from its truth.
Bias and between-member variance of the paired relative departures A/D and
B/D are reported separately. Scale-range summaries average lag-bin variances
equally before taking their square root; they are not variances of a
scale-averaged observation or counts of independent lag bins.

At the vector-increment level, e=LK−truth gives the second exact identity:

$$
S_2^{\mathrm{LK}}(h)-S_2^{\mathrm{truth}}(h)
=S_2^e(h)+\frac{2\langle\Delta_h\mathrm{truth}\,\Delta_he\rangle}
{\operatorname{Var}(\mathrm{full\ truth})}.
$$

This is checked separately for each component, condition and realisation. It
shows why an independent white-error nugget cannot simply be assumed.

Use between-member standard deviations, empirical 2.5–97.5 percentile ranges
and paired ratios to describe variability. Thirty-two members provide an
initial uncertainty assessment; empirical tail quantiles are imprecise and are
not confidence intervals for ensemble means. Raw vector pairs are dependent and
are not bootstrap replicates. Three beta conditions share phase streams and
cannot be pooled as 96 independent samples.

An extreme departure in the complete central-exponent ensemble motivated a
complementary publication view: median structure functions and paired ratios,
with empirical 10–90 percentile ranges, alongside the untrimmed mean ratios
and mean-square decomposition. A separate distribution figure plots every
member. The [publication plotting script](../scripts/plot_lk_sampling_attribution.py)
changes presentation, not eligibility or the numerical means/variances. The
original 2.5–97.5 percentile summaries remain archived. No truth-based rejection
or rainfall-coverage filter is introduced after inspecting the results.

Pure transport permits an attribution to LK departure from known transport.
With rainfall evolution, the additional departure also includes growth/decay
contributions to apparent rainfall motion: it must not all be called numerical
LK error. Neither condition estimates atmospheric wind velocity.

## Reproduction and outputs

Archive: `~/data/alan/psteps_advect_data/runs/synthetic_lk/direct250_sampling_v1/`.
It contains frozen source/configuration, package versions, seeds, member images,
prescribed and interval-truth grids, sparse locations/estimates/truth, uniform
controls, checksums, paired curves and the summary. Completed checkpoints are
reused only after checksum and execution-identity verification.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/analyse_lk_sampling.py --workers 16
```

If the strict original reference solver leaves missing checkpoints, allow that
coordinator to finish, then run the deterministic extension:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/repair_lk_sampling_references.py
```

Recompute summaries/figures from checksummed members without generation:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/analyse_lk_sampling.py --analyse-only
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/summarise_lk_sampling_uncertainty.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/plot_lk_sampling_attribution.py
```

Figures: [primary attribution](../figs/lk_sampling_attribution.pdf) and
[caption](../figs/lk_sampling_attribution_caption.txt);
[exponent and normalisation sensitivity](../figs/lk_sampling_sensitivity.pdf)
and [caption](../figs/lk_sampling_sensitivity_caption.txt).
Both have 400-dpi PNG copies and provenance records.

The [full member-error distribution](../figs/lk_sampling_error_distribution.pdf)
and [caption](../figs/lk_sampling_error_distribution_caption.txt) retain the tails
visibly, with PDF, PNG and provenance outputs.

## Findings

### Central exponent: sampling adds variability, LK changes shape and tails

For beta=2.7, the paired support departure has a small average relative bias,
but appreciable between-member variability. The table uses A/D=(T−D)/D and
reports the equal-lag mean bias and root-mean-square of the per-lag,
between-member standard deviations. The last column is the median L/D across
members and lag bins in the indicated range. It is not a ratio of ensemble
means.

| Condition | Separation (km) | Sampling relative bias | Sampling relative SD | Median LK/full-grid S2 |
| --- | --- | --- | --- | --- |
| Transport only | 5–30 | −0.6% | 9.6% | 0.319 |
| Transport only | 30–100 | −2.3% | 9.0% | 0.636 |
| Rainfall evolution | 5–30 | −0.5% | 9.9% | 0.559 |
| Rainfall evolution | 30–100 | −1.9% | 9.1% | 0.863 |

The root-mean-square between-member SD of the normalised curves increases from
0.101 (full grid) to 0.152 (sampled truth) over 5–30 km, and from 0.127 to 0.209
over 30–100 km in the transport-only condition. This is direct evidence of
increased spread for this experimental environment. It does not imply that
support acts as independent additive noise: covariances with the full-grid
curve are part of that change. The uniform-support control matches vector
count but has a different spatial design; it does not imply that LK support is
noisier than uniform support at every lag.

Typical LK curves have less structure-function amplitude than truth when they
share the truth variance denominator, especially below 30 km. Separately
normalising the sparse estimates by their own variance changes that comparison
substantially. This is consistent with smoothing plus tracking departures,
rather than a simple independent white-error nugget. The normalisation
sensitivity must not be interpreted as proof that affine standardisation
creates spatial structure in an individual field.

Untrimmed means and variances also reveal a consequential tail. At beta=2.7,
member 1 has initial WAR=0.027952 and retains 137 transport-only and 155 evolving
vectors after the fixed outlier policy. Its vector RMSE against transport truth
is 8.16 and 39.77 m/s respectively; it meets the existing eligibility criteria
and is retained. Member 28 also has an evolving-condition RMSE of 6.33 m/s.
These are diagnostics of departure from numerical transport, not atmospheric
wind errors. In the evolving case they include growth/decay contributions to
apparent motion.

Consequently, the untrimmed additional-LK-departure relative SD is much larger
than its typical median effect: for the central exponent, its RMS across lags
is about 4.05 and 1.06 in the two transport-only ranges, and 69.64 and 47.63
with evolution. These dimensionless 32-member estimates are dominated by rare
large departures. They should not be adopted as stable climatological noise
standard deviations. Median figures alone would conceal these failures;
mean-only figures would obscure typical smoothing. Both are therefore shown,
with every member retained in the error-distribution figure and numerical
mean/variance summaries.

The simulated rain coverage varies between realisations despite common target
rain parameters; selection of an upper-tercile source event does not enforce
upper-tercile WAR in every generated field. The experiment therefore tests the
implemented stochastic rainfall environment, rather than a population of
fields all conditioned on high WAR. No coverage-based rejection was added in
response to the tail cases.

### Exponent sensitivity and interpretation

Across all three exponents, the RMS relative SD of the paired sampling departure
is approximately 7–10% over the two reporting ranges. Typical LK suppression
weakens as the prescribed field becomes smoother:

| Input beta | Transport: 5–30 km | Transport: 30–100 km | Evolution: 5–30 km | Evolution: 30–100 km |
| --- | --- | --- | --- | --- |
| 2.3 | 0.216 | 0.503 | 0.412 | 0.729 |
| 2.7 | 0.319 | 0.636 | 0.559 | 0.863 |
| 3.1 | 0.444 | 0.730 | 0.809 | 0.987 |

Entries are median paired LK/full-grid S2 ratios over members and lag bins,
using the common full-grid truth variance. Evolution moving a typical curve
closer to transport truth does not establish better transport tracking: growth
and decay also contribute to apparent motion, and the full error distributions
retain large departures in every evolving exponent condition.

For pure transport at beta=2.3 and 3.1, the relative SD of the additional LK
curve departure is approximately 7–10%, comparable to sampling spread. The
large typical short-scale discrepancy is primarily attenuation, not simply a
larger random-noise variance. The central-exponent pure-transport case contains
a large failure that changes its untrimmed variance markedly. These results
therefore distinguish **sampling variability, systematic observation-process
response, and a failure tail**; they do not support an independent Gaussian
noise correction with one variance or an additive constant nugget.

The primary and sensitivity figures concern one controlled rain-parameter
setting and one evolution target. They are not a 2025 climatological analysis,
a measured failure frequency for operational storms, or an independent
calibration of observed spectral exponents. They provide the next baseline for
understanding how a known spatial motion model is observed through fixed LK.

### Completion and validation

The final archive contains **96 rain/motion realisations and 192 image pairs**,
using 32 independent member blocks paired across beta and condition. All 32
members in every condition have sufficient LK pairs throughout 5–100 km.
Uniform-control eligibility is at least 30 members per reported bin in pure
transport and 31 with evolution; the shortest bins can lack enough uniformly
sampled pairs in the lowest-count realisations. No sparse truth references were
rejected in the completed analysis. Eligible accepted-vector counts range from
87 to 673 across conditions and exponents.

Three rough-field realisations (members 7,21,23 at beta=2.3) required additional
iterations at a total of four full-grid points. Eleven to 45 extra updates
resolved them within the unchanged 1e-4-pixel tolerance. No member or seed was
replaced. Frozen source, original coordinator outcome, reference-extension
manifest and per-member extension details are retained.

Maximum absolute residuals of the increment, mean-square curve-error and
between-member variance identities are respectively 4.68e-11, 5.82e-11 and
4.37e-11. The larger absolute rounding residuals occur with extreme tracking
amplitudes; all remain below 1e-10. The repository test suite passed **84 tests**,
including common-scale increment attribution, signed curve-error cross terms,
correlated sampling that reduces total curve variance, missing-support policy,
and preservation/extension of numerical transport references. All member
payloads are checksummed; publication views retain every member and do not
change the untrimmed numerical summaries.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
