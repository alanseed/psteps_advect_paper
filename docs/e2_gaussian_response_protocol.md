# E2: Gaussian8 forward-model evaluation and width comparison

**Main-run revision, 26 November 2026. All dates and times are UTC.**
The frozen 1,152-pair main run is complete; see [main findings](e2_main_findings.md) for results and remaining spatial-support limits.
The two primary objectives are to evaluate the fixed Gaussian8 forward model,
with separate smoothing-distortion and estimation-residual budgets, and to test
whether 8 km is close to optimal across rainfall environments, motion beta and
fluctuation amplitude. Motion beta is prescribed, not inferred as latent truth.

## Adopted rainfall placement and main execution

Centre every generated rainfall realisation before transport using the rounded
integer shift from its wet-area centroid toward the domain centre. Choose the
shift from rainfall alone, independently of LK outcomes, once per block and reuse
it across all beta/amplitude conditions. Newly exposed placement pixels contain
zero rainfall ($-0.1$ dBR); there is no wrap. Retain the raw generator output,
shift, original/retained centroids, clipped wet pixels and linear rainfall mass,
and recomputed realised rainfall moments and standard radial spectra. Cropping
is accepted within this controlled design; no seed is replaced for poor support.
The Eulerian motion field remains fixed in grid coordinates during placement.

Run native semi-Lagrangian transport for 300 s with the unchanged settings and
**NaN transport inflow**, then recalculate all backward LK stages. Use saved
backward displacement directly as interval truth. Keep LK fixed, require both
endpoints to be at least 10 km from image edges and NaNs, and retain complete
$4\sigma$ support for Gaussian widths $4,6,8,10,12$ km. Centre all six rainfall
environments by the same rule. Centring reduces boundary confounding; it does
not guarantee complete boundary independence.

The matrix is **1,152 pairs**, 32 independent blocks per environment across
three development and three transfer environments, each with six beta/amplitude
conditions. The centred pilot reuses only the original 12 pilot seed blocks,
separate from main seeds, to verify this complete execution path. Audit the 576
main development pairs and freeze the CV-selected width/gain/loss and context
bins before generating any of the 576 transfer pairs. Audit all 1,152 pairs before
transfer reporting. Freeze source hashes, protocol and acceptance evidence;
retain unavailable outcomes and apply the existing 24/32-member and spatial-bin
support rules. Vector-MSE adequacy and formal variogram support are reported
separately, so missing curve support does not conceal available vector scores.

Prior forward/backward pilots and the supplementary placement diagnostic remain
historical evidence, not main scoring data. See the [implementation and pilot
findings](e2_implementation_and_pilot.md).

## Evidence and question

Read this alongside the [paper synthesis](paper_synthesis_and_evidence_plan.md),
[Stage B](lk_joint_response_stage_b.md), [Stage C](lk_stage_c_findings.md),
[E1 findings](event_characterisation_findings.md), and cases
[native archive acceptance](../../pysteps_param_bom_cases/docs/event_archive_processing.md).
The historical [response plan](lk_response_experiment_plan.md) supplies a maximum
core allocation, but its variogram-only objective and open radial search are
superseded here by paired-vector evaluation of a fixed candidate.

E1 and native archive production are complete for all 107 storms. The native
acceptance records 23,134 parameter records, 23,112 available dense motion
fields, 22 explicit missing-motion outcomes, and 23,312 unique cascades.
There are 23,090 records with finite lag arrays; these temporal estimates mix
evolution, motion error and boundary effects. They do not calibrate Sydney
growth/decay or provide synthetic motion truth. The original native archive
used declustered/IDW interpolation. The subsequent
[Matérn/OK correction](../../pysteps_param_bom_cases/docs/matern_ok_motion_correction.md),
`syd_2025_matern_ok_motion_v1`, replaces all available dense motion fields using
the unchanged accepted LK vectors, without declustering. Fields remain packed
to 0.01 m/s. Lagrangian parameter records were explicitly left unchanged.
Dense motion cannot substitute for the original floating-point sparse
observations in response estimation. Its
[effective-beta distribution](matern_ok_beta_distribution.md) provides a
method-dependent qualitative guide to the prescribed E2 beta range; it is not
an independent latent-beta estimate.

Stage B motivates Gaussian sigma 8 km/unit gain in one rainfall environment.
Its circular-radius-15 near tie does not identify a physical kernel, and rare
accepted errors dominate some untrimmed MSEs. Stage C validates controlled
Gaussian conditioning on reused support, without fresh extraction. Its
truth-dependent residual control confounds width identification. Neither stage
establishes environmental transfer or independent residual noise.

**Question:** does fixed Gaussian8 provide an adequate effective forward
prediction of fresh LK observations across the declared rainfall environments,
prescribed latent roughness and fluctuation amplitudes? **The agreed outcome
is either bounded support for Gaussian8 transfer over that matrix, or evidence
that its adequacy depends on rainfall environment, latent $\beta$ or motion
amplitude.** Insufficient support or precision is an unresolved result, not a
pass. Report residual behaviour separately from response adequacy.

Here $\beta$ is prescribed in the synthetic latent-motion generator. Gaussian8
does not require an assumed latent $\beta$: it is applied directly to each known
interval-truth field. E2 tests whether its adequacy changes with **true latent
roughness**. Sensitivity to a potentially incorrect inference prior belongs to
E3/E4; E2 does not estimate latent $\beta$ or validate a prior-selection method.

These are tests of rainfall apparent motion, not wind velocity. Rainfall
evolution, classifier development, conditional ensemble calibration and forecast
skill remain E3–E7 work. The discussion of
[advection magnitude as a predictor of LK errors](lk_advection_magnitude_followup.md)
is banked as a separate follow-up. No mean-displacement sweep or error-predictor
development is required to complete E2.

## Fixed observation model and estimands

Let $t$ be the known full-grid finite-interval **backward** velocity field,
indexed by locations in the transported (later) image. Let $y$ be LK estimates
from tracking that image back to the original (earlier) image. Feature locations
are therefore destination locations of the original rainfall transport. Apply
the following definitions separately to U and V.

If $b(x_d)$ is the renderer's saved backward displacement, in pixels, then its
source position in the original image is

$$
x_s=x_d+b(x_d).
$$

On the 1-km grid, the reference backward velocity is

$$
t(x_d)=\frac{1000\,\mathrm{m/pixel}}{300\,\mathrm{s}}\,b(x_d).
$$

The LK input order is **[transported image, original image]**, and its measured
displacements use the same physical conversion and sign. No negation or map
inversion is applied. A later-image position has one recorded earlier source,
even where the map would have several destinations for one earlier source.
This changes the observation direction and support from the original pilot;
it is not claimed to reproduce forward LK after merely negating its vectors.
"Forward response model" below describes prediction of LK from truth, not the
temporal direction of feature tracking.

$S$ is the **sampling operator** that evaluates a grid field at those accepted
locations, using the declared spatial interpolation. The locations form the
LK support; $S$ is the operation of sampling there. Thus $S\,t$ is sampled
**truth**, whereas $y$ contains the **LK estimates** at the same locations.
Writing the sampling explicitly, for accepted location $x_i$:

$$
(S\,t)_i=t(x_i).
$$

The candidate Gaussian smoothing operator $H_8$ has Fourier amplitude response

$$
H_8(k)=\exp\!\left[-\tfrac12(8\,\mathrm{km})^2|k|^2\right].
$$

Here $k$ is angular spatial frequency in radians/km. This is the **amplitude**
response; power uses its square. Its zero-frequency value is one, so it
preserves constants on complete support. This specifies the ideal Gaussian
response, not a periodic rainfall-transport boundary condition. On the finite
domain evaluate it only where the declared numerical kernel has complete valid
truth support; freeze its truncation and approximation tolerance in the pilot.
Do not wrap opposite edges or renormalize a kernel over missing pixels.
Apply smoothing to the grid truth first, then sample the result at eligible
accepted locations. Denote this predicted LK-scale velocity by $p$:

$$
p=S(H_8t).
$$

The smoothing distortion $d$ is the change from sampled truth to that smoothed
prediction. It contains no LK estimation residual:

$$
d=p-S\,t.
$$

The estimation residual $r$ is the remaining difference between the actual LK
estimate and the smoothed prediction:

$$
r=y-p.
$$

The total LK error $e$ compares the LK estimate directly with sampled truth:

$$
e=y-S\,t.
$$

These definitions give the exact signed decomposition:

$$
e=d+r.
$$

Use unit fluctuation gain for the candidate. Do not rescale filtered fields,
remove field biases, standardize each prediction separately, or deconvolve LK.

Primary targets are physical paired-vector discrepancies and the signed error
budget, in $\mathrm{m\,s^{-1}}$ and $(\mathrm{m\,s^{-1}})^2$. Per component and
field, the mean-square error budget retains the signed cross term:

$$
 \langle e^2\rangle=\langle d^2\rangle+\langle r^2\rangle
                  +2\langle dr\rangle.
$$

Here angle brackets denote an average over the same accepted locations.
For spatial diagnostics, $\gamma_a(h)$ is half the mean squared increment of
quantity $a$ over accepted-location pairs in separation bin $h$, and
$\Delta a=a(x_j)-a(x_i)$. The total-error semivariogram decomposes as

$$
\gamma_e(h)=\gamma_d(h)+\gamma_r(h)
           +\langle\Delta d\,\Delta r\rangle_h.
$$

Likewise, the LK semivariogram contains the smoothed prediction, residual and
their increment cross term:

$$
\gamma_y(h)=\gamma_p(h)+\gamma_r(h)
           +\langle\Delta p\,\Delta r\rangle_h.
$$

The subscript $h$ denotes averaging over the same pairs in that separation bin.

Use identical observations/pairs and weights for every term before aggregation.
Report raw second moments, biases and centred covariance separately. Divide
normalized budgets by the same interval-truth component variance over the
declared valid grid mask, recording its extent and using that denominator for
every term and method. Lost variance is not distortion MSE. Residual covariance
is not the difference of two variograms, and a small median correlation is not
independence.

## Sources, environment selection and independence

Consume completed, checksummed runs `syd_2025_fixed_lk_v1`,
`syd_2025_fields_v1`, `syd_2025_characterisation_v1` and
`syd_2025_archive_v2`, with frozen storm generation
`2417c6c4be66438caac46c416efe770a`. Verify status, identifiers, selected payload
hashes, configuration and source times in a read-only inventory before use.
Cases owns observed processing; E2 writes only a new paper experiment archive.

Use E1's six-source panel as the proposed core environments:

| WAR stratum | Development storm start, UTC | Transfer storm start, UTC |
| --- | --- | --- |
| Lower | 2025-09-16T09:35:00Z | 2025-11-15T02:30:00Z |
| Middle | 2025-12-06T06:50:00Z | 2025-12-10T07:45:00Z |
| Upper | 2025-10-12T05:40:00Z | 2025-05-17T07:45:00Z |

These are **storm starts, not selected source-field times**. Resolve IDs from
the frozen E1 candidate export. Within each storm select one coherent source
field with finite, generator-compatible marginal/spectral parameters: minimize
the mean absolute distance from the storm median in WAR, wet dBR SD and the
rainfall spectral descriptors required by the generator, scaling each descriptor
by its storm IQR. Omit a zero-IQR descriptor for every candidate in that storm;
break ties by earliest UTC time. Save the candidate list, distances, selected
timestamp, complete parameter vector, units and any explicit conversion.
Do not assemble independent quantiles or tune parameters to synthetic LK error.
If no compatible source exists, report the selection failure and revise the
design before freezing; do not silently replace the storm.

The read-only inventory must resolve which observed spectral/marginal fields
the calibrated generator actually supports. Do not silently import native
temporal parameters or substitute a legacy rainfall environment when a mapping
is missing. Report which observed properties are reproduced versus merely
targeted, using realized rain fraction, wet dBR moments and spectra.

The E1 panel deliberately assigns lower texture to development and upper
texture to transfer. Preserve that selection transparently: differences test
this joint environment challenge, not a separately identified texture effect
or random annual frequency. There are only three transfer environments. The
observed storms have already been described; only the new synthetic extraction
and truth outcomes can be untouched. Source storms must not cross splits.

Keep the five severe-weather cases as a separate purposive context panel.
July rotation/shear and December slow cells motivate later coherent-motion
challenges, but visual assessments supply no latent truth. Do not describe
isotropic synthetic draws as reproducing those mechanisms or quietly replace
the six-source panel with those cases.

## Fresh pairs and numerical truth

Hold the complete adopted LK configuration fixed, including the 31-pixel
window, maximum pyramid level 3, 1,000 detected corners, image transform,
feature detection, tracking, outlier policy and coordinate conversion. Freeze
the resolved configuration hash and exact core/OpenCV sources and versions;
the three headline settings alone are insufficient. Retain detected locations,
all successfully tracked vectors and the original rejection mask. Gaussian8 is
tested primarily on the unchanged accepted population. Rejected/pre-filter
results are labelled secondary; truth never modifies the acceptance mask.

**Domain decision, 26 November 2026:** generate both fresh rainfall and latent
motion directly on the target **250 x 250, 1-km grid**. Rainfall and motion use
independent random streams. Set any prescribed rainfall normalization and motion
sample moments on this domain; do not generate a larger random field, crop it
and renormalize the crop. Verify the rainfall generator's domain-dependent
spectral calibration in the pilot rather than assuming its 1,000-km settings
transfer unchanged.

Create the second rainfall image by native semilagrangian transport alone over
300 s, with **NaN at inflow pixels whose source lies outside the domain**.
There is no wraparound, opposite-edge copying or generated external rainfall.
Record the finite-data masks of both images and their transported overlap.
Retain the fixed LK missing-data/edge handling, verifying in the pilot that
unavailable inflow cannot become valid dry rainfall or artificial trackable
features through image conversion. Keep ordinary non-wrapping location pairs
for spatial scores.
No temporal burn-in, AR update, innovation or growth/decay enters this experiment.
Preserve missing masks; observed zero rain and zero motion are valid numerical
zeros.

For the core, generate stationary isotropic Fourier U/V directly on the
250-km Fourier lattice with power proportional to radial frequency to $-\beta$,
independent components, zero fluctuation DC and no imposed spectral break.
Use the validated transport-only per-realization sample-mean/SD convention.
This controls amplitude exactly but is not Stage C's exact Gaussian distribution
normalized in expectation. E2 alone cannot establish Gaussian posterior
calibration. No wavelengths longer than 250 km are represented. Retained
Fourier modes follow the prescribed power-law weighting, but modes near domain
size are few and finite-domain spectra/variograms need not follow infinite-
domain scaling. Compare against each actual generated and filtered truth;
do not correct these limitations through crop normalization or infer missing
long-wave content from the nominal exponent.
Fourier synthesis gives the initial fields a periodic mathematical extension;
that extension is not used to supply rainfall inflow or wrap trajectories.

Save prescribed instantaneous velocity, the renderer's original float64
backward displacement and **float64 finite-interval backward-velocity truth**.
The displacement map is the authoritative reference. Do not replace it by
instantaneous velocity times timestep, negate it, solve a forward-map inverse,
or renormalize its mean/SD after transport.

A destination is truth-valid only when the transported image is available,
the saved map is finite, and its mapped source lies within available original
rainfall support. Out-of-domain sources remain unavailable; do not extrapolate
or wrap them. On truth-valid support, independently reconstruct the transported
image from the original image and saved source coordinates, and verify direct
map sampling/sign/units against the stored reference. The old $10^{-4}$-pixel
inverse-solver tolerance and extended iterations apply only to the historical
forward pilot and are not used in the backward revision. A globally invertible
renderer map is not required for this destination-to-source estimand.

Filter only where the frozen kernel footprint has complete valid backward-truth
support, then intersect eligibility with the newly accepted backward-LK
population and observed endpoints. Archive all detections, successfully tracked
vectors, unchanged outlier decisions, endpoint/base-patch annotations and each
analysis mask separately. Retain both Gaussian8-specific and common-filter
eligibility; broader Gaussian8 support must not silently replace common support
in paired multi-filter comparisons. Insufficient support remains unscorable,
without replacement seeds or locally filled truth.

Store unrounded tracking images, transforms, full-grid truth, sparse arrays,
locations and provenance. Physical velocities use the actual saved interval;
record projected U/V signs, pixel-centre sampling and increasing-y row
convention. This bank must support later E3/E4/E5 reuse without regeneration.

## Allocation and pilot

The proposed maximum core retains the old allocation but changes the analysis:

| Axis | Proposed values |
| --- | --- |
| Rainfall parameters | Six coherent source-field environments above |
| Motion beta | 2.3, 2.7, 3.1 |
| U/V SD multipliers | 0.75, 1.5 times a frozen physical reference pair |
| Mean vector | One coherent observed credible-global reference vector |
| Fresh blocks | 32 per environment, paired across beta/amplitude |
| Total | 1,152 pairs; 576 development and 576 transfer |

The beta values are the agreed qualitative synthetic sensitivity levels, not BOM-calibrated
quantiles. The [corrected Matérn/OK distribution](matern_ok_beta_distribution.md)
uses the standard rainfall radial-power estimator separately for U and V,
including a labelled exclusion of higher frequencies. Compare its signed slopes
with E2's positive exponents using the documented sign conversion. These
method-dependent dense-analysis slopes do not independently identify latent
beta. The range 2.3, 2.7 and 3.1 is accepted for testing; the Gaussian8 response
question and residual separation are unchanged.

Derive the SD reference pair as the separate equal-storm medians of E1 event
median accepted U/V SDs. These **observed** amplitudes contain smoothing/error;
their use is a controlled physical challenge, not inferred latent variability.
Choose the credible global vector from an actual development-source frame
closest to the development storms' equal-storm median global U/V, scaling
component distances by their across-storm IQRs, with earliest-UTC tie breaking.
Record physical values before generating any E2 pairs. SD factors are not
observed quantiles. Initial U/V independence is a model limit, not an E1 finding.

Pilot: three development environments x four fresh blocks x three betas x two
amplitudes = **72 pairs**, using a separate pilot seed namespace. Include only
the zero/constant-translation and boundary controls needed for numerical
verification below; record their exact count/settings before execution. These
are implementation checks, not a scientific displacement sweep. Measure
per-stage wall time, peak memory, output size, convergence, realized rainfall,
accepted support and the expected completion cost. Check one resumed checkpoint
and incompatible-source rejection. No transfer extraction or test-truth plots
enter the pilot; pilot blocks never enter final scores.

After the pilot, freeze the source-field mapping, physical parameters, all
seeds, allocations, filters, scores, tolerances, supported bins and numerical
implementation. Retain 32 blocks unless support/cost evidence justifies a
documented redesign before test generation. Do not extend a scored matrix
until it passes. A block contains shared initial rain and motion phase streams
across beta/amplitude; recompute transported images and LK in every condition.
There are 192 core independent rain/motion blocks conditional on six parameter
environments, not 1,152 independent replications. Use disjoint environment,
development, transfer, pilot and future E4-reserve seed namespaces.

## Boundary and transport verification

Record actual finite-interval displacement quantiles/maxima in pixels and
edge-crossing counts as provenance/support diagnostics. The expected few-pixel
displacement over five minutes motivates the target-only design; it is not a
hard bound on Gaussian motion. Do not clip velocities or redraw extremes.
Check native non-wrapping transport with zero and constant-translation controls,
including NaN inflow at each edge and trajectories leaving the domain. Gaussian
smoothing must preserve constant motion on complete kernel support. These
checks establish numerical correctness, not a displacement-dependent LK bias
curve or an error predictor.

Require both backward-tracked endpoints to be at least **10 km** from their
respective image edges and nearest NaN pixels. Distances are Euclidean from the
fractional endpoint to outermost image pixel centres and missing pixel centres;
dry rainfall remains valid. This is a pragmatic buffer, not an estimate of the
LK dependency footprint or a guarantee of boundary independence. Keep LK fixed.
Preserve unbuffered counts, removed counts, and buffered scores separately.
Replace the infeasible 126-pixel pyramid exclusion with this explicit rule.
The Gaussian comparison/calibration widths are $4,6,8,10,12$ km; the 16-km
comparator is retired for the revised pilot. Keep complete $4\sigma$ filtering
support, without missing-value renormalization. The buffer applies in addition
to kernel support and may therefore remove no additional comparison vectors.
Independently check interior Gaussian filtering
against explicit real-space convolution, with no opposite-edge contributions.
Any FFT implementation must pad sufficiently to prevent circular convolution
contaminating eligible locations. Freeze these choices before final scoring.
Larger-domain/long-wave challenges and the previously proposed 192-pair mean-
translation sweep are deferred to separately specified work.

The proposed scientific matrix is **1,152 scored pairs**, plus the separate
72-pair pilot and its implementation controls. Boundary diagnostics reuse the
matrix pairs and introduce no additional scientific allocation. Conclusions
remain conditional on one fixed mean vector, direct
250-km generation, NaN inflow and the reported valid/interior support; a pass
does not establish performance in unavailable inflow regions or the effect of
omitted longer wavelengths.

## Comparisons, fitting and support

Predeclare a small comparison set: fixed identity; fixed Gaussian8/unit gain;
unit-gain Gaussian widths 4, 6, 8, 10 and 12 km; one development-calibrated
Gaussian width plus non-DC gain in [0,2]; and corrected circular radius 15 km
with unit gain as the limited shape sensitivity. Preserve DC in every model.
No new flexible radial search is planned.

Use paired-vector physical ordinary loss and Huber loss (1 m/s component
threshold). For the calibrated Gaussian, four-fold development CV groups
member blocks by index modulo four within each environment and preserves
beta/amplitude pairing. Select width/gain/loss by mean untrimmed out-of-fold
MSE, weighting folds and environments equally; refit on all development blocks.
Prefer unit gain, then width closest to 8 km, for exact numerical ties. Freeze
one shared U/V comparison model before transfer outcomes are opened. Per-
environment/component fits and width profiles are descriptive sensitivities,
not retrospectively selected operational models. Record flat/boundary optima.

Vector summaries require at least 20 accepted, truth-valid observations.
Variograms use the established ordinary, non-wrapping separation bins wholly
within 5–100 km, with at least 30 identical pairs per bin. Formal condition
curves require at least 24/32 supported members in **every** fixed bin.
Failure withholds that condition's
formal curve claim, not its counts/tails or all possible vector summaries.
Do not borrow unsupported bins from another condition or redraw difficult rain.

The primary response is sparse. Dense-LK, LK–OK, classified-hybrid and
response-aware latent-field comparisons belong to E4; generating or scoring
those outputs is not an E2 completion requirement. Their dense-field errors
target $t$ and involve interpolation/global replacement; they are not substitute
filters predicting sparse $y$. Preserve inputs/provenance for later reuse.
E2 response fitting never uses repaired vectors.

## Scores, uncertainty and proposed decision rule

For every environment/beta/amplitude/component, report support and unavailable
reasons; physical bias, untrimmed MSE/RMSE; median field RMSE; absolute component
and vector-error quantiles (50/90/95/99%) and maxima; paired model contrasts;
full-grid and sampled-truth variance; and residual MAD scales. Average vectors
within each field, U/V equally within field, blocks equally within condition,
then conditions/environments equally. Retain component tables. Pooled-vector
summaries are secondary and never the inference unit.

Report physical and common-truth-normalized variograms for full-grid truth,
sampled truth, filtered truth and LK, together with the exact signed residual
budgets. Separate sampling from filtering. Examine residual spatial covariance,
truth/filtered-truth dependence, distortion dependence, U/V cross covariance,
directional curves, biases and dependence on rain/gradient/support. Context-bin
edges and any ordinary-core descriptor fitting use development data only.
Retain all observations in untrimmed evaluation; MAD/Huber summaries do not
define truth-based exclusions or a validated egregious-error classifier.

Use 1,000 paired member-block bootstrap draws within each environment,
preserving all beta/amplitude/component/method conditions and full budgets.
Report 95% intervals and supported replicate counts. Fixed-environment intervals
measure Monte Carlo uncertainty; they do not sample a population of storms.
Do not treat distance pairs or locations as independent replicates. Boundary
diagnostics retain their original matrix block pairing.

Proposed practical tolerance: for each supported core transfer condition, let
$D$ be the equal-component mean of

$$
\frac{\mathrm{MSE}_{\mathrm{Gaussian8}}
      -\mathrm{MSE}_{\mathrm{development\text{-}calibrated\ Gaussian}}}
     {\operatorname{Var}_{\mathrm{valid\ grid}}(t)}.
$$

Require the upper 95% paired bootstrap bound of $D$ to be at most **0.05**.
This is an explicitly proposed engineering margin of five percentage points of
truth variance, not a historically established scientific threshold. Freeze it
before fitting E2, or document a reasoned revision at the pilot review.
Report the corresponding identity contrast: a smoothing benefit requires its
paired MSE improvement interval to exclude zero; otherwise report no resolved
advantage. Never turn an inconclusive comparison into evidence of equivalence.

Show held-out loss profiles over the predeclared widths and gain range as
descriptive diagnostics, without selecting a replacement from test truth.
For each rainfall environment and amplitude, report paired contrasts of $D$
between $\beta=2.3$, $2.7$ and $3.1$, preserving member-block pairing. Also
report physical residual MSE/MAD, covariance and signed distortion/residual
budgets at each $\beta$. More smoothing distortion at a rougher $\beta$ is an
expected effect of filtering different truth, not by itself evidence that
Gaussian8 fails or that its width changes. Distinguish a change in response
adequacy from a change in residual magnitude/dependence. Do not infer no
$\beta$ sensitivity merely from an uncertain contrast or a pooled mean.

Systematic width/gain drift, dependence or structured residuals can bound the
fixed model's usefulness even if the global contrast passes. Nearby-width ties
do not establish unique sigma identification. Truth-dependent residuals can
mimic a different width, as Stage C demonstrates. Bootstrap intervals above
condition on the frozen development fit; separately refit on development-block
bootstrap samples to show calibration uncertainty without revising the candidate.

Classify the outcome as: supported bounded predictive adequacy across the
tested matrix; measurable dependence on rainfall environment, latent $\beta$
or fluctuation amplitude; or unresolved because of support/uncertainty.
An overall adequacy claim requires all planned core conditions to meet support
and the stated margin; failed conditions remain explicit. Report adequacy and
residual behaviour by each matrix axis, with paired uncertainty. Boundary
diagnostics bound the valid support of the claim; the fixed mean leaves
mean-speed transfer untested. Even a pass does not establish a
universal physical kernel or validate an independent Gaussian residual model.
Residual covariance/dependence and tails are deliverables regardless of outcome.

## Provenance, verification and later reuse

Use new external archives under `runs/paper/lk_response/e2_*`, with distinct
inventory, pilot, frozen-main and analysis identities. Before generation write
protocol/configuration hashes, full sources and dirty diffs, installed module
paths, versions, RNG algorithm/namespaces/seeds, source joins, condition table,
truth conventions, split and output schema. Check existing processes before
starting a runner and use an exclusive lock. Immutable per-condition checkpoints
record images/truth/vector hashes, missing/failure status, timings and completed
stages. Resume only identical inputs/sources; never overwrite historical archives.

Before main execution independently check known Gaussian6/8/10 controls at
realistic sparse support, mean/identity preservation, convolution-versus-FFT
agreement, explicit-pair variograms and signed-budget closure. Proposed
float64 tolerances are 1e-10 m/s for filter agreement and 1e-10 times the larger
of 1 or the compared second moments for budget identities. Check direct saved-map truth, reverse-LK signs, NaN inflow, mapped-source
availability and interior convolution agreement separately. The backward
reference uses no inverse solve or inverse-residual acceptance rule. A numerical failure blocks scientific interpretation,
not the recording of that failure. Repeat lightweight independent audits on
the frozen scored archive without refitting or regenerating pairs.

Deliver a source/selection inventory, pilot report and frozen manifest first;
then a complete pair/status ledger, support/runtime tables, transfer contrasts,
width/gain profiles, signed error-budget and residual-covariance/tail figures,
and bounded findings. Use greyscale PDF/400-dpi PNG with captions and provenance.
The [pilot findings](e2_implementation_and_pilot.md) report numerical/support
results only; no main Gaussian8 transfer result is claimed.

Once E2 test truth is inspected it is development evidence for any subsequent
E4 method informed by it. Preserve a separate unopened E4 member namespace and
freeze E3/E4 algorithms before those pairs are extracted/scored. E5 may reuse
the same E2 initial rainfall/motion streams with explicitly paired evolution,
recomputing images/features/LK; its levels and protocol are frozen later.
Native lag statistics or global image correlation must not be relabelled as
independently calibrated latent growth/decay. Begin with advection alone.


## Historical supplementary rainfall-placement diagnostic

For the four development environment-2 pilot blocks, translate each original
rainfall field by the rounded integer displacement taking its wet-area centroid
toward the domain centre. Fill newly exposed placement pixels with zero rainfall
($-0.1$ dBR), without wrapping. Record clipped wet pixels, clipped linear-rainfall
mass, retained centroid, and recomputed rainfall moments/radial spectra. Keep each
original Eulerian motion field fixed in grid coordinates. Rerun native transport
with its unchanged NaN inflow and then rerun every backward LK stage; retain the
10-km endpoint rule and Gaussian4/6/8/10/12 comparisons. These are 24 paired cases
from four blocks, not new independent replicates. That diagnostic left original cases and main
gates unchanged; the main-run revision above now adopts centring consistently. Count recovery diagnoses placement sensitivity; clipping and
changed rain/motion co-location limit causal and Gaussian8 adequacy claims.
The completed diagnostic is documented in the [pilot findings](e2_implementation_and_pilot.md).
