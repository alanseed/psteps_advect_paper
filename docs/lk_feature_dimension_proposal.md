# Proposal: effective correlation dimension of LK feature locations

**Superseded before execution, 25 November 2026:** use the agreed
[box-occupancy support plan](lk_feature_support_plan.md), with 5, 10, 25 and
50-km boxes fixed to the domain origin and the 10-km occupied fraction primary.
The dimension/thinning study below is retained as discussion history; it is
not an outstanding E1 requirement and has not been run.

25 November 2026. Proposed bounded E1 study; no new analysis has been run.
Follows the [paper synthesis and evidence plan](paper_synthesis_and_evidence_plan.md).

## Purpose and interpretation

Assess whether a finite-scale correlation dimension, D2, is a useful descriptor
of the set of accepted LK feature locations, and determine the minimum feature
count for a useful estimate. Pair the result with set size N. We want to
describe the observation geometry, including its rainfall-driven clustering;
we are not testing whether LK features are unusually clustered relative to
rainfall or whether the rainfall field is adequately sampled.

The features lie within the rainfall/texture support, closely related to the
set above the 1 mm/h tracking threshold. Multiscale clustered geometry is
expected. Neither that expectation nor previous rainfall studies establishes
an exact fractal law for each thresholded image or finite feature set. A finite
set has zero mathematical Hausdorff dimension; the proposed descriptor is an
effective correlation dimension over declared physical distances. A lack of a
stable scaling interval is a possible result, not a failed experiment.

For approximately area-filling locations the resolved slope may approach two;
band-like or multiscale concentrated patterns can have lower slopes over some
distances. Dimension alone does not determine occupied area: a compact filled
patch and a broad filled region can both be locally two-dimensional. Thus
(N,D2) is a compact geometric characterisation, not a complete measure of
domain coverage or an estimate of motion-reconstruction error.

## Questions

1. Does a sufficiently stable intermediate-distance slope exist for realistic
   LK sets, and does it distinguish their visible geometric arrangements?
2. How do count, detector-imposed spacing, domain boundaries and scale interval
   affect the estimate?
3. At what N does random thinning introduce acceptably small error for this
   descriptor, and is one common count threshold adequate across geometries?
4. Does D2 add useful information beyond N, rainfall coverage and simple spacing
   summaries? Are nearest-neighbour distances complementary or largely redundant?

## Definition and fitting

For distinct locations x_i in projected kilometres, calculate

$$
C(r)=\frac{2}{N(N-1)}\sum_{i<j}
\mathbf{1}\{\lVert x_i-x_j\rVert<r\}.
$$

The candidate estimator is the slope of log C(r) against log r on a fixed
interval, supported by local-slope and curvature diagnostics. Declare the strict
distance convention, radius grid, fitting weights, eligible radii and minimum
support in a frozen implementation protocol. Store C(r) and fit diagnostics,
not only the slope. The cumulative ordinates share pairs and are strongly
dependent: ordinary regression standard errors and high R-squared alone are not
evidence of a reliable dimension. Finite-data limitations of correlation-
dimension estimation are discussed by
[Grassberger](https://www.scholarpedia.org/article/Grassberger-Procaccia_algorithm).

Use actual within-domain Euclidean separations, without periodic wrapping.
The primary target is the observed finite set: do not fill domain gaps,
correct for rainfall intensity or extrapolate beyond its footprint. This also
means that finite boundaries can lower the slope. Measure that effect using
controls with the same domain, rather than insisting a finite uniform control
must give exactly two at every distance. An edge-corrected point-process
estimator would target a different quantity and is optional sensitivity only.

Inspect a logarithmic radius grid spanning approximately 2–100 km. A 10–60 km
fit is an initial candidate, not an adopted interval. Small distances can be
dominated by feature-detection spacing; large distances can approach saturation
C(r)=1. Freeze the primary interval using development controls and observed
development curves before evaluating held-out sets. Check fixed neighbouring
intervals, not a new straightest interval chosen separately for every field.
If no common interval works, consider a small fixed vector of scale-dependent
slopes or decline to adopt a scalar D2. Do not clip fitted slopes to [0,2] to
make a finite-scale diagnostic resemble an asymptotic dimension.

Use the accepted, pre-declustering location stage corresponding to the existing
sparse analyses. Verify the stored source-versus-endpoint convention, preserve
it consistently and record coordinate units. Duplicate or invalid coordinates
must be reported; define distinct-location handling explicitly, retaining both
original and unique counts. No extra thinning is applied to the primary record.

## Experiment A: geometric controls

Construct controlled point patterns within the 250 x 250-km domain:

- Uniform area coverage and a compact uniform patch, to separate dimension from
  spatial extent.
- Narrow bands with several widths/orientations, to demonstrate distance-dependent
  transitions between area-like and line-like geometry.
- Several compact clusters with controlled within/between-cluster scales, to
  expose curvature and slopes that should not be compressed into one number.
- A declared finite-depth self-similar construction with a known limiting
  dimension, used only over its resolved intermediate range.

Match N across patterns and compare ordinary sampling with an explicitly
specified minimum-spacing sensitivity resembling feature selection. The latter
is not assumed to reproduce the complete detector. Include N values 20, 30, 50,
75, 100, 150, 200, 300, 500 and 1000 where feasible under that geometry and
spacing. Report infeasible combinations instead of relaxing spacing silently.

Start with 32 independent realizations per declared geometry configuration,
paired across counts where appropriate. Split development and evaluation random
streams. Freeze the number of band/cluster configurations and final allocation
after a small engineering check, before examining evaluation outcomes. These
are numerical/geometric controls, not a new synthetic rainfall/LK sweep.

For a high-count reference use a separately generated dense sample from the
same construction, or an analytic correlation curve where available. Count-
limited estimates must be compared with the finite-interval reference as well
as the known limiting dimension. This separates finite-domain/interval bias
from count-induced error. A dense control with no detector spacing is not an
exact reference for a hard-spacing process; keep that distinction explicit.

## Experiment B: observed feature sets and thinning stability

Inventory N and available geometry across the frozen 107-storm archive. Select
development and held-out storms by a reproducible rule, retaining an existing
compatible frozen split where possible. Cover broad and compact support,
band-like and separated rain regions, and low/middle/high count groups. Select
frames using count, existing rainfall/support descriptors and fixed times or
hash ordering, not a desirable fitted D2. Use a small bounded panel, initially
up to 30 storms and three frames per storm, with its final selection and any
shortfall documented before fitting. Do not imply this panel estimates annual
geometry frequencies without population weights.

For each sufficiently populated set, retain its complete-set curve/reference
fit and perform 64 uniform-without-replacement thinnings at each supported N
on the count grid above. Keep the physical fitting interval unchanged. A
complete-set estimate is a reference for thinning stability, not true fractal
dimension. Thin no set to more points than it contains, and do not create
points by jittering or sampling with replacement. In particular, duplicating
points would alter the small-distance curve.

Random thinning preserves pair proportions in expectation at fixed radii, but
logarithms, fitting and eligibility can still introduce bias and instability.
Thinning also does not reproduce rerunning feature detection with a different
feature cap or quality threshold. It tests finite-count sensitivity conditional
on an observed geometry. Low-count full sets should remain in the descriptive
panel even when they cannot supply a high-count reference; do not validate a
threshold only on broad, high-count rainfall geometries.

Report curve/slope differences, interval sensitivity, support failures and
within-set thinning spread. Resample storms for uncertainty across observed
sets; thinning replicates, frames and vector pairs are not independent storm
replicates. Thinning percentile ranges are not confidence intervals for the
dimension of an unobserved infinite rainfall set.

## Choosing a useful minimum N

Use a count threshold together with a curve-quality gate. A threshold cannot
rescue an intrinsically curved correlation curve. As initial development
targets, consider median absolute thinning error no more than 0.10 in D2,
90th-percentile absolute error no more than 0.20, and at least 90% fit availability
among otherwise scale-eligible reference sets. These are proposed practical
tolerances, not established scientific constants. Confirm their usefulness by
comparing their magnitude with geometric contrasts and event-to-event variation;
freeze the final targets before held-out evaluation.

Select the smallest tested N meeting the declared targets across the intended
geometry groups, with uncertainty and sufficient independent reference sets.
Check at subsequent larger counts; do not adopt a threshold from a single lucky
crossing. Evaluate count-related error in controls independently of the observed
thinning reference. If different geometries need different thresholds, either
use a conservative common threshold or report count plus a geometry-dependent
quality gate. If very few observed sets exceed a defensible threshold, D2 may
be unsuitable for routine frame metadata even if useful for selected cases.

Unavailability reasons should distinguish insufficient N, inadequate distance
support, excessive curvature/interval sensitivity, invalid coordinates and
other processing failure. A feature set with adequate N but no scaling regime
must not receive an authoritative dimension merely because a line can be fit.

## Nearest-neighbour distances: comparison rather than dismissal

For each point compute d_i, its distance to the nearest other feature. Retain
the mean, median and interquartile range in kilometres for the study. N=0 and
N=1 have no defined neighbour distribution. This feature-to-feature quantity
differs from distances from arbitrary domain pixels to the nearest feature,
which measure empty-space coverage. These distinct point-pattern summaries
are described by
[Baddeley and Turner](https://spatstat.org/resources/spatstatJSSpaper.pdf).

Rainfall's clustered geometry does not make spacing uninformative. It makes a
uniform-network interpretation inappropriate: neighbour distances describe the
local spacing actually available within the rain-related set, while D2 describes
how pair mass grows across scales. Spacing is count-dependent and affected by
the feature detector's minimum separation; it may vary less than D2 or mostly
reflect the detector. Those are questions to assess, not assume.

Compare spacing with N, D2, WAR and a simple footprint/occupied-area descriptor.
Use matched-count geometric examples and observed thinning curves to distinguish
redundancy from genuinely different information. Scale a control pattern within
the domain: its effective dimension can remain similar on an appropriate
unsaturated range while its neighbour distances change, illustrating why the
quantities are not interchangeable. Fixed physical intervals may themselves
cross a scale transition after rescaling; report that rather than assuming
exact invariance of the fitted descriptor.

Do not introduce a homogeneous-Poisson clustering test as the primary objective,
or demand that LK reproduce every wet pixel. A small nearest-neighbour summary
is inexpensive and can remain descriptive even if it is not selected as a
primary E1 stratification axis. If it adds little beyond N and known detector
settings, document that outcome and keep the metadata minimal.

## Outputs and adoption decision

Deliver a reproducible selection/configuration, archived curves and thinning
results, and methods/findings with greyscale PDF/PNG figures and separate captions:
geometric examples with correlation curves; count-dependent errors/availability;
and observed D2/spacing comparisons. Validate distance conventions and pair
normalization against explicit small-set calculations. Preserve source hashes,
random streams, failed outcomes and the frozen development/evaluation split.

Recommend either (a) effective D2 with N, a documented interval and quality gate;
(b) scale-dependent slopes because a scalar is misleading; or (c) simpler
geometry summaries because D2 is not stable/useful at typical counts. If adopted,
store method version, N, fit interval, slope, fit diagnostics and explicit status
in linked per-valid-time characterisation records, then aggregate eligible
frames to event summaries with availability fractions. Do not overwrite existing
LK vectors or interpret this geometric descriptor as latent motion beta.
