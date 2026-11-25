# Experiment plan: LK spatial response and motion-ensemble perturbations

Proposed 24 November 2026, following the accepted
[forward-response proposal](small_scale_motion_power_proposal.md). This is a
concrete design for implementation. [Step 1 engineering](lk_response_engineering.md)
is now complete, including known-filter controls and deterministic replays.
Gaussian sigma 8 km/unit gain is now the working response candidate after
Stages A–C; environmental transfer is not established and the prospective
scientific matrix has not started.

## Scientific aims and scope

1. Determine whether a shared effective spatial filter can reproduce LK's loss
   of motion variance across scales and rainfall situations, without prescribing
   a power-law shape.
2. Separate predictable spatial attenuation from sampling and residual tracking
   error, and quantify the range over which the filter is transferable.
3. Establish the information needed to construct plausible perturbations of
   observed advection for nowcast ensembles. Conditional motion ensembles are a
   subsequent validation stage, not an automatic consequence of a filter fit.

Keep the transport-only experiment first. Hold operational LK settings fixed,
including the 31-pixel window, maximum pyramid level 3 and 1000 corners, at
300-s cadence on the 250 x 250, 1-km domain. No LK parameter optimisation,
classifier tuning, rainfall growth/decay or forecast-skill claim enters the first
stage. These are rainfall apparent-motion fields, not wind velocities.

## A. Engineering and reuse study

Use the existing checksummed transport-only ensembles for method development.
They can establish computational cost, filtering boundary treatment, saved-grid
precision and objective behaviour, but they share one rainfall-parameter setting
and cannot establish environmental transfer.

Before interpreting a fitted LK response:

- Check identity filtering, mean preservation and spectral amplitude-versus-power
  conventions, with no post-filter variance renormalisation.
- Apply known Gaussian/averaging filters to synthetic truth and sample their
  outputs on realistic sparse support. Check whether the proposed estimator can
  recover their response at all; report unresolved bands rather than forcing a
  solution. Repeat with controlled residual noise.
- Verify sparse pair estimates against explicit pair enumeration. Use actual
  finite-interval numerical transport truth, not local velocity times timestep.
- Test boundary handling against a larger-support reference and an interior-only
  diagnostic. Select padding/halo and supported wavelengths before scientific
  fitting; do not infer a short-scale response from a crop-edge artefact.
- Quantify float32 grid/interpolation differences against exact seed/source
  replay. Store original tracking inputs and sufficiently precise truth for new
  runs so future comparisons need not reconstruct LK from rounded previews.

Freeze the estimator, filter representation, regularisation selection rule,
scale band, support criteria, split and objective after these engineering checks.
Do not tune them on the final validation outcomes. Existing runs remain read-only;
use a new paper archive for derived products.

## B. Prospective situation matrix

Proposed first scientific matrix:

| Axis | Proposed levels |
| --- | --- |
| Rainfall environments | Six, two in each observed storm-WAR tercile, with contrasting spatial texture where supported |
| Latent spectral beta | 2.3, 2.7, 3.1 |
| Component motion SD | 0.75 and 1.5 times one frozen observed reference SD pair |
| Mean motion | One frozen observed reference vector for the main matrix |
| Independent rain/motion blocks | 32 per environment, paired across beta and SD settings |
| Image generation | One fresh rainfield followed by advection alone |

This is **1152 image pairs**: six environments x three betas x two amplitude
settings x 32 blocks. There are **192 independent member blocks**, not 1152
independent replications, because conditions within each environment share
random streams. The new amplitude factors are controlled sensitivity levels,
not claimed observed quantiles.

Select environmental parameters using the full observed storm catalogue and
field-parameter products, before examining synthetic LK errors. Define WAR
terciles over storm summaries, with equal storm weight. Choose two distinct
source storms per tercile; use a deterministic contrast/centrality rule based
on rainfall spatial descriptors and record selected times and full parameter
vectors. Do not assemble incoherent independent parameter quantiles. No source
storm may appear on both sides of the environment split.

Randomly assign one environment per tercile to calibration/development and the
other to environmental-transfer validation, with a recorded seed. This gives
three calibration and three held-out environments, **576 pairs each**. Use
member-block cross-validation within the calibration environments to select
regularisation, then refit the frozen model on all calibration members. No
pair sharing a member block may cross an inner split.

The setting describes target environmental parameters, not guaranteed realised
250-km crop coverage. Record realised WAR and texture, feature counts, spatial
coverage and unavailable outcomes. Do not redraw seeds to manufacture dense
support. Add a separate held-out mean-displacement sensitivity after the core
matrix if needed; transfer across mean speeds is not established by holding the
mean fixed. Exact selected environments, reference moments, seeds and new
archive IDs must be recorded in the prospective manifest before generation.

## C. Forward observation model and candidate filters

At each member's accepted LK locations use

$$
\mathbf y = S H\mathbf u_T+\boldsymbol\epsilon,
$$

where $\mathbf u_T$ is full-grid interval transport truth, H is the candidate
spatial filter, and S samples on the actual LK support. Fit one shared isotropic
H for U and V initially. This is an effective statistical model of a nonlinear,
texture-dependent observation process, not an assertion of exact convolution.

Proposed flexible representation: six smooth radial bands with nominal
wavelengths 4, 8, 16, 32, 64 and 128 km, using a partition of unity and a
roughness penalty on neighbouring gains. These are numerical basis locations,
not six physical breaks. Start with a real, nonnegative, zero-phase amplitude
response; record this restriction explicitly. Select regularisation by member-
block cross-validation. Freeze gain bounds and endpoint continuation after the
engineering recovery controls, before fitting the new scientific matrix.

Do not impose a power law, monotonic attenuation or a 30-km transition. Diagnose
which combinations of band gains are identifiable; correlated parameters or
boundary solutions preclude treating individual band values as measurements.
The basis extent is not a claim that LK response is recoverable over its whole
range. Preserve DC/mean motion separately and assess fluctuation gain without
post-filter normalisation.

Compare with:

- Identity: no spatial filtering.
- Gaussian spatial averaging with a fitted width and, if justified, fluctuation
  gain under the same gain convention as the flexible model.
- Uniform isotropic spatial averaging with a fitted radius; retain its actual
  Fourier response. A square-window average is a labelled geometry diagnostic,
  not the assumed isotropic mechanism.

Fit and evaluate all candidates with the same support, weights and partitions.
Prefer a simpler filter if its validation performance is practically comparable;
report the comparison rather than accepting flexibility by construction.

## D. Objective, support and evaluation

Keep q=2 variogram agreement as the primary calibration objective. Compute
physical-unit semivariances separately for each member/component on identical
LK pairs for both filtered truth and estimates. Form pointwise ensemble medians
within each environment/beta/amplitude condition. Minimise equal-weight mean
squared log differences over the fixed lag bins wholly within 5–100 km, then
average equally across conditions and components. This is curve discrepancy,
not a likelihood. No free per-curve amplitude adjustment is allowed.

Report physical component SDs separately. For comparing errors across physical
amplitudes, use a common truth-based scale for prediction and LK, never their
separate SDs. Own-standardised curves remain secondary shape diagnostics.

Retain the existing per-member criteria: at least 20 accepted vectors and 30
pairs per bin. For final 32-member condition summaries require at least 24
supported members in every objective bin. A failed gate withholds that
condition's formal curve evaluation; exploratory results must retain the failure
label. For inner cross-validation, score supported individual member curves and
report availability across all out-of-fold blocks; it does not establish
condition-level validation from an eight-member fold. An unsupported condition
must not silently disappear from the pooled final score. Failure to reach
support is itself a finding about the intended situation.

On held-out environments report:

- Variogram log RMSE, physical SD ratio and uncertainty, by condition/component;
  show pooled scores only alongside these condition-level results.
- Matched-location vector bias, RMSE and alignment with truth, including whether
  filtering improves prediction relative to unfiltered truth. Vector metrics
  are diagnostics initially, not a second objective tuned after seeing results.
- Residual variogram and the residual/filtered-truth increment cross term.
  Retain the exact decomposition from the proposal; do not assume independent
  white error or subtract two variograms as a noise estimate.
- Feature counts, failed inversion/support outcomes and full error tails;
  distinguish typical response from egregious failures without truth-based
  deletion of difficult members.
- Gain uncertainty and sensitivity to beta, amplitude and realised rain support.

Resample independent member blocks, preserving paired conditions; do not treat
vectors, pairs, U/V or beta conditions as independent replicates. Three held-out
rainfall environments give a bounded transfer test, not an estimate of all-year
forecast performance. Use new validation environments/seeds if model changes
follow inspection of the final test.

The first result can be a transferable filter, a useful conditional response,
or evidence that a convolution approximation is inadequate. Numerical adoption
criteria beyond the support gate must be frozen after engineering and before
new scientific fitting; no threshold is invented here to guarantee success.

## E. Extension: perturb observed motion for ensemble nowcasts

The intended application is an ensemble of plausible latent motion fields
conditional on the motion observations and rainfall context,

$$
\mathbf u^{(m)}\sim p(\mathbf u_T\mid\mathbf y,\text{rainfall context}).
$$

Members should retain supported large-scale information while expressing
uncertainty about attenuated or poorly observed structure. Merely adding an
independent field with spectrum equal to a difference of power spectra is not
a complete conditional model: tracking error, correlation with the resolved
motion and uncertain missing phases also matter. Likewise, reproducing the
variogram alone does not demonstrate calibrated uncertainty.

After freezing/evaluating the forward response:

1. Estimate the latent prior and residual structure using development data,
   keeping mean-motion uncertainty separate from spatial fluctuations. Measure
   residual/truth dependence before choosing an independence approximation.
2. Design a regularised conditional sampler. Avoid division by tiny gains;
   report which scales are observation-constrained versus prior-dominated.
   Include uncertainty in the fitted response where identifiable. A shared
   isotropic U/V response does not imply independent U/V residual errors.
3. Validate ensembles against unseen synthetic interval truth: bias/spread,
   pointwise coverage and proper scores, but also multi-point increments,
   spatial structure and coherence. Compare deterministic LK, unconditioned
   noise addition and conditional perturbations with the same downstream setup.
   Record performance by rain support and environment.
4. Freeze a dense reconstruction/interpolation operator before testing a dense
   nowcast field. Assess its additional response separately: the sparse LK
   filter is not automatically the response of a particular dense interpolator.
5. Extend to controlled rainfall evolution and temporal motion uncertainty.
   A one-interval static experiment cannot determine error persistence or the
   evolution of motion over a forecast lead time. Do not assume independently
   redrawn perturbations each timestep or a persistent frozen error without a
   separate temporal validation.
6. Finally compare rainfall nowcast ensembles on independent observed storms,
   keeping the rainfall-evolution/noise model fixed across motion comparisons.
   Assess calibration and forecast skill at relevant leads. Do not infer
   operational nowcast benefit solely from synthetic motion-ensemble coverage.

This extension also supports the planned classification experiments, but fitting
or evaluating an egregious-error classifier is a separate protocol. Ordinary
motion perturbations must not be used to conceal gross tracking failures.

## Deliverables and execution order

1. Reuse inventory and engineering validation, with timings, boundary/precision
   checks and known-filter recovery. No new large simulation is needed first.
2. Frozen situation manifest, prospective partition and filter-fit specification.
3. Resumable transport-only generation and analysis in a new `runs/paper/`
   archive, with source/configuration hashes and explicit unsupported outcomes.
4. Greyscale response curves, condition-level predicted/LK variograms, matched-
   vector and residual figures, captions, transfer table and methods/findings.
5. A separately specified conditional-perturbation pilot, informed by the
   forward-response results, before nowcast integration.

Begin implementation with item 1. Do not start the 1152-pair matrix before the
engineering checks and frozen specification are reviewed. The current document
plans that work; it schedules no run and creates no operational integration.

## Step 1 outcome and review point

The [engineering findings](lk_response_engineering.md) verify archive reuse,
matched-support computation, periodic boundary treatment and tighter interval
truth precision. They also show that variogram-only fitting can misidentify
short-scale gains under residual noise despite good curve agreement. Paired-
vector fitting resolves the known-band control much better. Review whether the
scientific estimator should use that information, with variograms retained as
an independent structural diagnostic, before freezing or running the matrix.
The current primary objective above remains the proposed design, not a silently
replaced protocol or an adopted LK response.

The next [joint response-and-residual study](lk_joint_response_residual_plan.md)
starts with known-filter distortion alone, then uses paired-vector response
estimation to separate that distortion from LK departures, retaining signed
cross terms. It proposes the estimator change explicitly and defines residual
controls to complete before freezing the prospective matrix.

The [Stage A findings](filter_distortion_stage_a.md) now quantify known-filter
distortion and its dependence on truth spectrum, separately from sampling and
six-band representation error.

The subsequent [Stage B study](lk_joint_response_stage_b.md) now provides a
development-selected effective response and signed residual accounting. Gaussian
sigma-8 and circular radius-15 responses fit almost equally well; rare accepted
errors dominate some untrimmed means, while typical residuals are smaller than
filter distortion. These are descriptive single-environment results, not an
adopted universal LK filter. The subsequent [Stage C findings](lk_stage_c_findings.md)
demonstrate a controlled conditional-field prototype and its sensitivity to
latent prior, residual covariance and contamination. Those decisions remain for
review before field evolution or the larger matrix.
