# Proposal: inferring latent spectral beta from sparse LK estimates

Proposed 24 November 2026. This is a prospective study, not a completed result
or a frozen execution protocol. It follows the
[Stage C findings](lk_stage_c_findings.md) and complements their proposed
deterministic and probabilistic extensions of hybrid advection.

## Motivation and scientific question

Stage C demonstrated sensitivity to a specified latent spectral exponent. With
Gaussian8 response and correlated residuals, using beta=2.7 when the truth was
2.3 or 3.1 reduced conditional structure-function interval coverage to roughly
39–41%, against its finite-ensemble expectation of 87.88%. These controls show
that the prior matters; they do not establish that beta is recoverable from LK
estimates.

The proposed question is whether sparse LK observations contain enough
information to estimate a useful probability distribution for latent beta,
despite smoothing, ordinary estimation error, egregious errors and restricted
rainfall support. A broad but calibrated distribution is a legitimate outcome.
Precise recovery from every frame is neither assumed nor required.

All motion refers to latent finite-interval apparent rainfall displacement
expressed as velocity, not wind. The aim is better deterministic estimation and
plausible conditional stochastic fields, not recovery of the particular lost
high-frequency realization.

## Target parameter and observation model

Define beta by the two-dimensional spectral density used by the generator,
$P_v(k)\propto |k|^{-\beta}$ over its declared nonzero frequency range. This is
not the exponent of shell-integrated spectral energy, which includes the radial
measure. State the domain, frequency limits, low-frequency convention and
covariance family with every estimate. For a Matérn alternative, its asymptotic
spectral slope need not describe the finite band resolved by the observations.

Start with the direct 250 x 250, 1-km domain and candidate Gaussian response
sigma 8 km/unit gain, preserving the mean. At time $t$,

$$
y_t=S_tH v_t+r_t,
$$

where $S_t$ samples the actual accepted LK locations. Under residual independence
from latent motion,

$$
K_t(\beta,\theta)=S_tH C_{\beta,\theta}H^\mathsf{T}S_t^\mathsf{T}+R_{t,\theta}.
$$

Here $\theta$ includes nuisance parameters such as component amplitudes,
residual covariance and mean-motion treatment. The independence assumption is a
baseline to challenge, not an established property of LK. Dependent residual
controls require additional cross terms or an explicitly combined operator.

Do not estimate beta by applying an FFT to a kriged dense field: interpolation
would contribute its own assumed structure. Fit observations at their original
locations through the forward covariance. Use a forward-modelled q=2 structure
function as an interpretable diagnostic, acknowledging correlated bins and
pair reuse. A straight-line fit to the observed variogram is not automatically
an estimate of latent beta.

## Initial inference approach

Evaluate evidence over a modest beta grid, with range and spacing selected on
development controls and frozen before independent testing. Include intermediate
and off-grid generating values in testing to avoid an exact-grid advantage.
Compute the sparse Gaussian marginal likelihood as the baseline; compare a
declared robust alternative if contamination materially biases inference.
The likelihood must include covariance normalization, not just a weighted
residual sum of squares. General background is provided by
[Rasmussen and Williams, Chapter 5](https://gaussianprocess.org/gpml/chapters/RW5.pdf).

Initially share beta across U/V while allowing separate means and amplitudes.
Use their joint likelihood only under a declared component-dependence model;
independence is an initial synthetic control, not two automatically independent
replicates in observed data. Estimate or integrate out unknown mean motion and
amplitude. A known-mean/known-variance control should be reported separately
from this more realistic case. Profiling nuisance parameters is useful for
diagnostics but does not itself propagate their uncertainty into a beta
posterior; label any plug-in approximation and assess its interval calibration.

Hold the response and ordinary residual descriptor fixed from independent
calibration in the first experiment. Subsequently vary them in sensitivity
controls and, where supported, integrate over their uncertainty. Do not try to
fit beta, response width and a flexible residual spectrum freely from one
poorly supported frame. Report likelihood/posterior curves and parameter
trade-offs rather than concealing weak identification behind a point optimum.

Use a declared prior over beta, with sensitivity to reasonable prior choices.
Distinguish data information from prior concentration. Rainfall support and
clustering, effective spatial extent, residual magnitude and response attenuation
may leave very little usable frequency range even when vector counts are high.
Mean, variance, domain boundaries and large-scale deformation can also affect
the inferred slope. Per-frame standardization should not silently remove
information or impose the fixed-variance constraint avoided in Stage C.

Robustness should target egregious errors without treating every unexpected
increment as an outlier. Candidate approaches include a contamination likelihood
or calibrated robust weighting, assessed against the Gaussian baseline. Stage C
showed that misspecified covariance can create false flags. Check isolated and
coherent failures and record effects on innocent neighbours. Do not select or
trim test observations using latent truth.

## Staged study

### 1. Single-frame identifiability under known observation models

Generate fresh independent latent fields spanning beta, with new random streams,
and reproduce the Stage C geometry controls. Compare known versus unknown means
and amplitudes, near-noiseless versus ordinary independent/correlated residuals,
and sparse versus dense or clustered support. Retain unsupported outcomes
without redrawing. Vary response width and residual assumptions in declared
misspecification challenges. Include contamination and truth-dependent residual
stress controls after establishing the matched reference.

Measure beta bias/error, posterior interval coverage and width, boundary
concentration, prior sensitivity and information gain. Check whether the inferred
distribution changes with true beta and whether different nuisance settings
remain observationally indistinguishable. Use dense/noiseless references to
separate finite-domain variability from sampling and estimation limitations.

This stage is a gate: proceed to a sophisticated adaptive estimator only if
inference adds useful, calibrated information beyond a broad fixed prior. If it
does not, retain a climatological or event-level beta distribution and propagate
its uncertainty.

### 2. Actual LK extraction and transfer

Render fresh synthetic rainfall pairs, run the fixed LK parameter set and
estimate global translation. Start with advection only; add rainfall evolution
as a separate challenge after reviewing that baseline. Include multiple rainfall
supports/textures and translation/deformation balances. Unlike reused geometry
controls, these trials reproduce feature selection from the generated imagery.

Calibrate response/residual assumptions on development cases, then freeze them
before evaluation on independent members and held-out environments. Compare
known support controls with actual extraction to attribute changes. The latent
truth is available for evaluation only. Observed storm analyses can assess
stability and predictive consistency but cannot establish latent-beta accuracy
without truth.

### 3. Sequential updating

Test the working hypothesis that latent beta changes slowly at radar cadence.
Separate genuine changes in beta from rapid changes in rainfall support,
texture or tracking quality. Start with constant-beta sequences, then introduce
slow drift and declared regime changes. Generate temporally coherent latent
fields and residuals; independent fields at every frame would give an
unrealistically easy accumulation-of-information test.

A candidate state evolution is

$$
\beta_t=\beta_{t-1}+\eta_t,\qquad
\operatorname{Var}(\eta_t)=q_\beta\Delta t.
$$

An alternative mean-reverting evolution may suit event/climatological priors.
The process variance and transition handling require independent calibration;
they are not selected here. Estimate temporal persistence from development
sequences while accounting for estimation noise, not from raw beta estimates
alone. Include missing frames, long gaps, storm boundaries and changes in
tracking support. Specify when uncertainty grows or an event prior is reset.

A small beta-grid filter is the first candidate: propagate probability weights
through a slow transition kernel and update them using new evidence. It retains
broad, asymmetric or multimodal distributions without forcing a Gaussian
approximation. A scalar Kalman approximation is appropriate only after checking
that frame-level beta estimates and their errors support it. Updating the full
motion field and updating its covariance parameter are distinct inference tasks.

Consecutive LK estimates share images, feature locations and persistent motion;
their errors and information are dependent. Multiplying single-frame likelihoods
as though independent can make uncertainty collapse spuriously. A principled
update uses $p(y_t\mid y_{1:t-1},\beta_t)$ under a temporal observation model.
Initially compare calibrated temporal blocks or reduced update frequency as
explicit approximations, validating their uncertainty. Do not multiply a
previously assimilated window's evidence again. Discounting can be a sensitivity
approximation, not a substitute for demonstrating calibration.

Compare static broad priors, independent-frame inference, event-level pooling,
and sequential updates. Evaluate interval coverage, drift/change response,
stability during support changes, missing-data behaviour and computational cost.
All operational updates use current and past information only. Retrospective
smoothing using future observations must be labelled separately.

## Propagation to deterministic and stochastic fields

For deterministic estimation, average conditional means over plausible beta and
nuisance parameters, rather than treating an estimated optimum as exact. For
simulation, draw parameters from their inferred distribution, then draw motion
conditional on those parameters and the observations. This includes both
within-model uncertainty and uncertainty between plausible conditional means.
Do not obtain beta from a conditional draw and feed that back as fresh evidence.

Compare an oracle known-beta reference, the fixed-beta Stage C candidate, a
broad-prior mixture and inferred-beta methods. Score conditional-mean RMSE,
marginal coverage/CRPS, joint diagnostics and structure-function ensemble
coverage. Better beta point estimates alone do not demonstrate better motion
ensembles. Where temporally coherent nowcast ensembles are generated, parameter
paths and unresolved motion must also evolve coherently; independent per-frame
parameter draws are not a temporal forecast model.

Retain the earlier classified replacement plus Ordinary Kriging method as a
deterministic benchmark when actual LK trials begin. Global estimates inferred
from the same rainfall pair have uncertain common errors and dependence on LK;
do not treat repeated replacements or global motion as independent exact data.

## Validation, deliverables and decisions

Independent simulation members or storm sequences are the resampling units;
frames, U/V components, spatial pairs and paired beta conditions are not
independent replicates. Keep development and test streams separate, freeze
choices before testing, preserve checksummed configurations/results and report
unsupported or failed outcomes explicitly. Declare numerical gates, beta range,
matrix size, replication and computational budget in a subsequent execution
protocol. This proposal does not authorise an unspecified large sweep.

Deliver methods/findings documentation, reproducible runners and archived
provenance, plus publication-ready greyscale figures with separate captions.
Figures should show beta evidence and uncertainty, recovery/calibration against
truth, parameter confounding and support dependence; later stages add temporal
trajectories and downstream conditional-field calibration.

The decision is whether frame-level, event-level or sequential beta inference
provides useful calibrated adaptation beyond a broad climatological prior. Weak
identification is a scientifically informative result. The defensible endpoint
may be retaining broad uncertainty rather than selecting a precise slope.
