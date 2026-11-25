# Stage C: Gaussian response controls and conditional stochastic fields

Completed 24 November 2026 under the [frozen Stage C protocol](lk_stage_c_plan.md),
following the [Stage B findings](lk_joint_response_stage_b.md).
The candidate remains a Gaussian response with **sigma 8 km and unit gain**,
with mean motion preserved separately. Field evolution has not started.

## Main findings

- The simple Gaussian candidate is usable as a forward observation model for a
  conditional stochastic-field prototype. With the correct prior and ordinary
  correlated residual model, 95% conditional marginal coverage is 94.96%, and
  the spatial-structure interval coverage is 88.10% against its finite-ensemble
  expectation of 87.88%.
- New known-response controls recover the prescribed grid-aligned widths under
  near-zero, independent, correlated and contaminated residuals. Truth-dependent
  residuals confound this identification: an input sigma of 8 km can be selected
  as 6 km. A convenient effective filter is not uniquely separated from residual
  dependence by these observations.
- Latent prior assumptions matter substantially. A fixed beta=2.7 prior gives
  marginal coverage of 88.62% for true beta=2.3 and 98.34% for true beta=3.1.
  Spatial interval coverage falls to approximately 39–41% in both cases.
  Conservative marginal intervals alone do not establish plausible joint fields.
- Empirical large-error contamination degrades the ordinary Gaussian conditional
  model. A declared one-pass robust sensitivity substantially improves its
  conditional scores in this control, but its flags also affect innocent
  neighbours. It is not a validated operational classifier or exact robust
  posterior.

These are controlled model/implementation results. There is no fresh LK run,
new rainfall environment, application-time prior-parameter estimator or rainfall
forecast validation here. The main scientific endpoint remains plausible latent
apparent-motion fields conditional on available observations, with uncertainty
in unresolved detail; recovery of its actual realization is not required.

## Inputs, independent units and generation convention

Use the archived Stage B sparse accepted-vector locations. Geometry retains
its original rain/tracking selection, but new latent fields are independent of
that old selection. Thus geometry is realistic as support, while dependence
between a new field and its feature-detection process is not reproduced.
No observation is selected or rejected using synthetic truth.

New disjoint development and test namespaces each contain 32 member blocks,
with beta 2.3, 2.7 and 3.1 paired within a block. Each condition shares its latent
phase stream and relevant noise stream within the prescribed pairing. There
are 192 planned latent-field/support slots: 168 eligible and 24 explicitly
unsupported, with no redraw. Development has 29 eligible members per beta and
test has 27. Observation-count eligibility remains at least 20 locations.

Latent U/V are independent, stationary isotropic Gaussian Fourier fields on
the periodic 250 x 250, 1-km grid. The shared exponent is prescribed per control.
Means and ensemble SDs use the frozen transport-only configuration. Fields
have power proportional to radial frequency to the negative beta, excluding DC.

For these exact Gaussian-conditioning controls, **variance is normalized in
expectation over realizations**, rather than forcing each realization to its
prescribed SD. This is a deliberate difference from the earlier per-realization
normalization convention: enforcing a fixed sample variance would invalidate an
exact multivariate Gaussian reference. Individual conditional draws are never
renormalized. This does not modify the frozen historical generator or its runs.
The known domain mean is fixed through zero latent DC; inference of mean and
variance from operational observations remains outside this pilot.

Conditioning uses sparse apparent-motion observations and locations, with fixed
hyperparameters. Rainfall fields enter only through the archived support and
Stage B residual descriptors. The matched reference is explicitly allowed the
known control beta/operator/covariance; candidate methods have no such truth
input. Future observations are never used.

## Residual controls and response challenge

Using only Stage B development residuals relative to Gaussian sigma 8 km/unit
amplitude, estimate equal-field component MAD scales and a positive covariance
descriptor. Descriptor fitting clips centered standardized residuals at three
MAD SDs; evaluation is untrimmed. Fit a nugget plus Gaussian covariance shape
on the existing principal variogram bins, with length candidates 4, 8, 16 and
32 km. These are ordinary-error stress-test descriptors, not uniquely identified
physical LK-noise parameters.

The underlying component MAD scales are 0.4165 and 0.3835 m/s, before the
covariance-descriptor amplitude adjustment. Median field residual biases are
−0.0246 and −0.0136 m/s. Ordinary Gaussian controls deliberately use zero-mean
residuals; these small empirical biases are recorded, not estimated from test
truth or fitted away in the conditional candidates. Tail-pool values retain
their observed joint signs and offsets.

The selected descriptor has component SDs 0.4623 and 0.4257 m/s, correlated
variance fraction 0.7106, and Gaussian covariance length 16 km. The remaining
fraction is independent noise. The periodic covariance follows the declared
Fourier construction, with total variance fixed in expectation.

The development tail pool contains 66 joint residual vectors beyond a joint
MAD-standardized magnitude of six. Equal-field tail probability is 0.005940
(0.594%). Sample those empirical joint vectors with the corresponding field
weights and replace ordinary noise at selected locations. This preserves joint
component tail values; it is a point-contamination stress control, not a model
of all coherent tracking failures. No large errors are trimmed from evaluation.

Five cases are evaluated: near-noiseless, independent Gaussian, correlated
Gaussian, empirical contamination of correlated noise, and Gaussian residuals
with declared correlation rho=-0.3 with smoothing distortion. In the dependent
case the observation is still linear in latent truth; the matched reference
uses that combined operator. A numerical observation variance of 1e-8 times
latent component variance is added in every case, so the first case is labelled
near-noiseless, not perfectly noiseless. No additional covariance repair was
needed in any evaluated case.

True Gaussian sigmas are 6, 8 and 10 km. Diagnostic identification uses the grid
4, 6, 8, 10, 12 and 16 km, unit amplitude, ordinary loss or Huber loss with the
frozen 1 m/s threshold. Corrected circular radius 15 km remains sensitivity only.
Scores balance fields, U/V and beta conditions. Fit on the new development
cohort and write a selection freeze before reporting test scores. These width
fits do not change the nominated 8-km conditional candidate.

Both losses select 6, 8 and 10 km correctly for the four truth-independent
residual scenarios. Under the dependent stress, true 8 km selects 6 km, and
true 10 km selects 8 km. For input 8 km, the 128-member-block bootstrap selects
8 km in all draws for near-noiseless, independent and correlated cases. Under
contamination, ordinary loss selects 8 km in 117 draws and 10 km in 11; Huber
selects 8 km in all 128. Under dependence, ordinary loss selects 6 km in 107
draws and 8 km in 21, and Huber gives 100 and 28 respectively. This is an
optimistic grid-aligned control, not a demonstration of continuous-width accuracy.

## Conditional field model and evaluation

Implement sparse Gaussian conditioning and full-grid Matheron conditional
simulation. Compare four methods:

1. Fixed Gaussian8 response, beta=2.7 prior, independent ordinary residuals.
2. Fixed Gaussian8 response, beta=2.7 prior, correlated residual descriptor.
3. The correlated method with one-pass observation-dependent covariance
   inflation. Joint U/V leave-one-out standardized innovation above four reduces
   observation weight; no truth labels enter the calculation. This is a robust
   Gaussian approximation, not an exact heavy-tailed conditional posterior.
4. Matched linear-Gaussian reference with the known generating beta, operator
   and Gaussian noise law. Under contamination this reference remains a Gaussian
   approximation; it never removes observations using the injected-error labels.

Evaluate all five scenarios at true sigma 8 km and all three betas, plus
sigma-6/10 sensitivities at beta=2.7 with correlated noise. There are 459 eligible
field/scenario/width contexts and 1,836 conditional method evaluations, derived
from the same 27 independent test members. Those contexts are not independent
Monte Carlo replicates.

Use 256 fixed random grid probes and average point/component diagnostics within
fields. Report conditional-mean RMSE, analytic 95% marginal coverage, Gaussian
CRPS, and a joint quadratic discrepancy whose expectation is one for the correct
Gaussian conditional distribution. Draw 32 conditional probe realizations for
q=2 semivariogram checks. The second-smallest through second-largest ensemble
order statistics have expected rank coverage 29/33=87.88%, **not** exactly 90%.
Ordinary, non-wrapping probe pairs have at least 30 pairs in every bin. All
principal bins therefore have 27 supporting test members, above the 24-of-32
control-study gate. This does not change the earlier real-LK support limitations.

Bootstrap eligible independent test members, preserving within-field U/V, probes
and bins; per-beta summaries do not treat paired betas as independent replicates.
No scientific thresholds or filter/prior parameters are adjusted using the test
results. Dense means and 32-member stochastic ensembles are retained for the
predeclared member-5 beta=2.7 ordinary/contamination-scenario examples.

### Calibration at the matching beta=2.7

| Residual control | Method | Marginal coverage | CRPS (m/s) | Joint discrepancy | Spatial interval coverage |
| --- | --- | ---: | ---: | ---: | ---: |
| Independent | Independent candidate | 0.9507 | 0.7410 | 1.003 | 0.8862 |
| Correlated | Independent candidate | 0.9455 | 0.7499 | 1.041 | 0.8545 |
| Correlated | Correlated candidate | 0.9496 | 0.7437 | 1.000 | 0.8810 |
| Contaminated | Correlated candidate | 0.9292 | 0.8660 | 3.134 | 0.6958 |
| Contaminated | Robust sensitivity | 0.9499 | 0.7454 | 0.999 | 0.8558 |
| Dependent | Correlated candidate | 0.9508 | 0.7414 | 0.983 | 0.8492 |
| Dependent | Matched reference | 0.9504 | 0.7398 | 1.001 | 0.8651 |

Matched beta=2.7 near-noiseless coverage is 0.9503. For the ordinary correlated
case, coverage's member-bootstrap 95% interval is 0.9455–0.9537 and the joint
quadratic interval is approximately 0.972–1.028. These checks support numerical
and controlled conditional calibration under the matching assumptions.

The conditional mean remains smooth, while stochastic members contain plausible
unresolved spatial variability. Their conditional-mean RMSE does not measure
success at reconstructing the particular missing realization; coverage and joint
spatial diagnostics address the stated stochastic objective.

### Latent-prior sensitivity

| True beta | Fixed beta=2.7: marginal coverage | Fixed: spatial coverage | Matched beta: marginal coverage | Matched: spatial coverage |
| --- | ---: | ---: | ---: | ---: |
| 2.3 | 0.8862 | 0.3902 | 0.9502 | 0.8836 |
| 2.7 | 0.9496 | 0.8810 | 0.9496 | 0.8690 |
| 3.1 | 0.9834 | 0.4101 | 0.9512 | 0.8915 |

All rows use true sigma 8 km and correlated residuals. The fixed candidate's
joint quadratic discrepancy is 1.901 at beta=2.3 and 0.524 at beta=3.1, versus
approximately one for the matched references. Matched and fixed methods at
beta=2.7 have identical Gaussian distributions but independently sampled
structure-function bands, explaining small Monte Carlo differences there.

A fixed narrow latent-prior assumption is consequential even when the forward
filter is correct. A prior mixture, parameter uncertainty or an independently
calibrated prior is a candidate refinement for review; none is selected or
implemented by these test outcomes. This is uncertainty about plausible latent
structure, not an attempt to recover the actual lost high-frequency detail.

### Filter-width sensitivity

At beta=2.7 with correlated residuals, the fixed Gaussian8 correlated candidate
has coverage 0.9509 when the true sigma is 6 km, 0.9496 at 8 km and 0.9446 at
10 km. Corresponding matched references give 0.9506, 0.9496 and 0.9499.
In these controls, this modest width mismatch is less consequential than the
examined beta mismatch. It does not establish that filter width is universally
fixed or irrelevant.

### Robustness and exploratory flags

Across the three beta conditions there are 150 injected contaminated observations;
the initial leave-one-out rule flags all 150 but also flags 930 uncontaminated
observations (5.38%). At beta=2.7 alone it flags 50/50 injected observations and
316/5,767 uncontaminated ones (5.48%). Neighbour influence from outliers can
produce false flags, and conditional calibration improvement does not validate
the flags as a classifier.

With matching beta=2.7 and uncontaminated correlated residuals the false flag
rate is 2/5,817 (0.034%). With independent residuals but the correlated covariance
assumption it rises to 466/5,817 (8.01%), despite no injected errors. Under the
dependent stress it is 17/5,817 (0.292%). These pooled counts are exploratory;
no independent operational false-alarm threshold has been validated. Covariance
misspecification can be mistaken for egregious errors, and one-pass weighting
can affect innocent neighbours. Coherent groups of bad vectors and real feature
selection effects remain untested.

## Interpretation and decisions for review

Retain Gaussian sigma 8 km/unit gain as the simple candidate forward response.
The controls support continued use, with explicit residual-dependence limits;
they do not identify an immutable physical kernel. The conditional simulator
now generates full plausible latent fields under stated assumptions and passes
matched Gaussian controls. It is a prototype, not an operationally validated
conditional model.

Before generalising, review latent-prior uncertainty, ordinary residual covariance
and robust treatment of rare errors. In particular, good pointwise coverage
cannot substitute for spatial calibration or acceptable false alarms. Any
refinement should be developed separately and tested on new independent streams.
Field evolution remains deferred until that review; no growth/decay experiments,
new environment matrix, forecast integration or acceptance-mask changes occurred.

## Figures

- [Known-response width challenge](../figs/lk_stage_c_width.pdf)
  ([PNG](../figs/lk_stage_c_width.png), [caption](../figs/lk_stage_c_width_caption.txt)).
- [Conditional coverage and CRPS](../figs/lk_stage_c_calibration.pdf)
  ([PNG](../figs/lk_stage_c_calibration.png), [caption](../figs/lk_stage_c_calibration_caption.txt)).
- [Conditional spatial calibration](../figs/lk_stage_c_structure.pdf)
  ([PNG](../figs/lk_stage_c_structure.png), [caption](../figs/lk_stage_c_structure_caption.txt)).
- [Latent-prior sensitivity](../figs/lk_stage_c_prior_sensitivity.pdf)
  ([PNG](../figs/lk_stage_c_prior_sensitivity.png), [caption](../figs/lk_stage_c_prior_sensitivity_caption.txt)).
- [Declared conditional-mean example](../figs/lk_stage_c_conditional_maps.pdf)
  ([PNG](../figs/lk_stage_c_conditional_maps.png), [caption](../figs/lk_stage_c_conditional_maps_caption.txt)).
- [Conditional stochastic field draws](../figs/lk_stage_c_conditional_draws.pdf)
  ([PNG](../figs/lk_stage_c_conditional_draws.png), [caption](../figs/lk_stage_c_conditional_draws_caption.txt)).

All figures are greyscale PDF and 400-dpi PNG with captions and provenance.
The predeclared member-5 contamination-scenario example happens to contain zero
injected tails. Its ordinary/contamination-scenario mean panels are therefore
identical, and do not illustrate robustness benefit. No illustrative member was
reselected or redrawn; aggregate contamination diagnostics above use all cases.

## Verification, provenance and reproduction

The paper suite passes **81 tests**, including expected ensemble power/variance,
absence of per-field SD forcing, Matheron dense-draw conditional moments,
explicit leave-one-out exclusion, and vectorized-versus-scalar ordinary pair
semivariograms. There is no additional covariance jitter in any evaluated method.

All 192 control payload checksums and all 459 conditional checkpoint checksums
were verified, as were the frozen source-bank and numerical-source hashes.
Independent real-space Gaussian convolution on 12 control fields agrees with
FFT predictions within 1.34e-14 m/s. Independent near-noiseless and dependent
observation-operator checks agree to comparable precision. Independent direct
linear solves for nine Gaussian-reference posterior cases reproduce stored
metrics within 5.33e-15; SciPy pair-distance/histogram probe variograms agree
within 1.63e-13 (m/s)^2. Numerical versions and all artifact hashes are recorded.

Implementation: [Gaussian conditional simulator](../src/psteps_advect/conditional_motion.py),
[study runner module](../src/psteps_advect/stage_c.py),
[entry point](../scripts/analyse_stage_c.py),
[prior-sensitivity reporting script](../scripts/plot_stage_c_prior_sensitivity.py).

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/analyse_stage_c.py \
  --archive ~/data/alan/psteps_advect_data/runs/paper/lk_response/stage_c_gaussian_v1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/plot_stage_c_prior_sensitivity.py \
  --archive ~/data/alan/psteps_advect_data/runs/paper/lk_response/stage_c_gaussian_v1
```

Use a new archive for a new run. An interrupted run supports `--resume` only
with identical configuration, sources and checksummed completed checkpoints.
A complete run is not recomputed. The supplementary reporting script uses saved
results and performs no new scientific simulation.

The [run archive](../../../data/alan/psteps_advect_data/runs/paper/lk_response/stage_c_gaussian_v1/)
contains the frozen specification and protocol, residual descriptors/tail pool,
seeds and control payloads, identification freeze and risks, per-case conditional
checkpoints, dense ensembles, summaries, stratified flags, source snapshots,
independent verification and completion status. Historical inputs remain unchanged.

## Relationship to hybrid Ordinary Kriging and global advection

The present experiments provide a statistical foundation for extending the
earlier hybrid method. They support retaining it as a deterministic benchmark,
while showing why a conditional uncertainty model needs more than its existing
observation nugget. All quantities here describe apparent rainfall motion, not
wind velocity.

The earlier hybrid applied selective replacement: identify unreliable sparse LK
vectors, replace selected vectors at their original locations with a credible
global translation, then interpolate the repaired observations using Ordinary
Kriging (OK). It was not a continuous blend of two dense fields. In the earlier
Experiment 8 paired translation/deformation examples, replacing fewer than 1%
of vectors reduced dense-field RMSE by approximately 13–14%. These particular
tests demonstrate the influence of a small number of serious errors; they do
not establish general forecast skill. The scientific record is in the
[earlier experiment README](../../psteps_param_wrnz_cases-classified-advection/experiments/advection_vector_structure/README.md).

The main distinction is the observation model. Conventional point-observation
kriging can be represented as $y=Sv+\epsilon$, whereas our candidate model is

$$
y=SHv+r,
$$

where $v$ is latent apparent motion, $S$ samples observation locations, $H$ is
the effective LK smoothing response, and $r$ is the remaining estimation error.
Gaussian sigma 8 km/unit gain remains a working candidate for $H$. Smoothing
distortion is correlated with latent motion, so increasing an independent
observation nugget cannot generally represent its effect correctly.

The earlier normalized nugget of approximately 0.772 was estimated from the
total centred LK-minus-point-truth error variance relative to latent sill. It
therefore combined smoothing distortion, ordinary estimation error and rare
large errors, rather than identifying an independent white-noise component.
Its pragmatic regularisation value should be distinguished from a physical
residual covariance. The
[archived nugget calculation](../../psteps_param_wrnz_cases-classified-advection/experiments/advection_vector_structure/results/kriging_interpolation/lk_ok_error_summary.json)
also used a different truth convention from the present finite-interval study;
the numerical ratio should not be transferred directly.

For a known mean $m$, latent covariance $C$, and residual covariance $R$
independent of latent motion, response-aware Gaussian conditioning gives

$$
E[v\mid y]=m+C_{vy}C_{yy}^{-1}(y-SHm),
$$

$$
C_{vy}=CH^\mathsf{T}S^\mathsf{T},\qquad
C_{yy}=SHCH^\mathsf{T}S^\mathsf{T}+R.
$$

The conditional covariance is $C-C_{vy}C_{yy}^{-1}C_{yv}$. Thus deterministic
estimation and stochastic simulation can share a single model: the conditional
mean is the squared-error point estimate, and conditional draws represent
remaining uncertainty. Truth-dependent residuals require additional cross
covariances or a combined observation operator, as in the Stage C stress control.
This known-mean formulation is related to kriging, but is not itself Ordinary
Kriging with an unknown constant mean.

Three implications follow. First, Gaussian8 describes the observation response,
not the latent covariance: it does not replace a Matérn covariance model. Second,
global-motion uncertainty is shared across the field. Repeating a single global
estimate at several replacement locations does not produce independent motion
measurements. The earlier work already recognised this limitation. Third,
classification remains complementary to spatial conditioning. Patch quality,
forward–backward consistency and global credibility provide evidence beyond a
neighbour discrepancy, which Stage C shows can also arise from covariance
misspecification.

### Proposed progression: deterministic latent-field estimation

Retain the existing classified-global-replacement plus OK output as the frozen
baseline. Develop a response-aware conditional-mean estimator alongside it,
initially retaining Gaussian8/unit gain. Distinguish the target latent motion
$v$ from the expected LK-scale motion $Hv$ when scoring each output. A smooth
latent conditional mean is an appropriate point estimate; adding arbitrary
small-scale variability would not improve its squared-error optimality.

Represent global translation as an uncertain mean/common component, with local
departures described by a spatial covariance. A global estimate from the same
rainfall pair is neither an exact domain mean nor automatically independent of
the local LK errors. Calibrate its bias, uncertainty and relevant dependence
using development cases. Stage C fixed the domain mean exactly, so it has not
validated this part of the model. Where global replacements are retained,
represent their shared error rather than assigning each an independent nugget.

Begin with fixed, independently calibrated covariance choices and robust
observation treatment. Compare conditional-mean RMSE, bias, endpoint-error tails
and performance against distance to reliable observations. Retain real local
deformation instead of imposing global translation whenever local evidence is
sparse or uncertain. Establish application-time mean, variance and prior
parameter choices without using test truth.

### Proposed progression: probabilistic conditional simulation

Use the same observation model to generate full latent-motion realizations
around its conditional mean. The objective is plausible unresolved variability,
not reconstruction of the particular lost high-frequency realization. Do not
renormalize individual conditional draws or add independent perturbations to
the deterministic field without accounting for the observations.

Extend the Stage C prototype to include uncertain common motion and uncertainty
in latent structure, using independently calibrated prior parameters or a
declared prior mixture. Stage C's beta sensitivity makes a single narrowly
specified prior a material risk. Include ordinary spatially correlated residuals
and a separately evaluated treatment of egregious errors. The one-pass robust
sensitivity is a development candidate, not a validated classifier or an exact
heavy-tailed posterior.

Evaluate both marginal and joint calibration: interval coverage, CRPS, ensemble
structure-function distributions, and behaviour in poorly observed regions.
Good marginal coverage alone is insufficient, as demonstrated by the incorrect
beta controls. Quantify false flags and the effects on innocent neighbours as
well as the detection of genuinely bad observations.

### Shared next experiment and limits

Run the deterministic and probabilistic comparisons on the same fresh synthetic
rainfall pairs, with actual LK extraction and global-motion estimation. Start
with advection only, then introduce rainfall evolution as a separate challenge
after reviewing that baseline. Include different latent spatial structures,
translation/deformation balances and rainfall supports. Preserve difficult
members and unavailable outcomes; do not redraw or reject them using truth.

Freeze the existing hybrid baseline and develop new covariance/robustness choices
on separate development cases. Evaluate on independent held-out member blocks,
preserving paired methods and conditions within each block. Compare the original
hybrid, response-aware conditional means, and conditional ensembles against
the same latent finite-interval truth. Rainfall forecast skill is a subsequent
validation endpoint, not implied by motion-field calibration.

Stage C establishes controlled conditional-model behaviour and implementation
correctness under stated assumptions. It contains no fresh LK extraction and
does not demonstrate superiority over the earlier hybrid. The proposed joint
experiment would test whether the richer model improves deterministic estimates
and provides useful calibrated stochastic fields under realistic tracking errors.

## Related proposal: estimating and updating latent beta

Stage C specifies beta rather than estimating it from LK observations. Its prior
sensitivity motivates a distinct study of whether sparse, smoothed and noisy
LK vectors can constrain latent beta, and whether information can accumulate
over successive radar scans without overcounting temporally dependent evidence.
The [latent-beta inference proposal](latent_beta_inference_proposal.md) sets out
single-frame identifiability controls, actual-LK validation, prospective temporal
updating, and propagation into deterministic estimates and conditional ensembles.
This is proposed methodology; no beta estimator or sequential filter has been
implemented or validated by Stage C.

The subsequent [paper synthesis and evidence plan](paper_synthesis_and_evidence_plan.md)
places this study and the beta proposal within the wider paper aims, inventories
completed evidence and defines the remaining validation and application packages.
