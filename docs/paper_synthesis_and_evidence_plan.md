# Paper synthesis, evidence inventory and remaining study plan

Review date: 24 November 2026. This document consolidates the evolving paper
aims, completed experiments and outstanding questions. It is the current
navigation and prioritisation document; individual historical protocols and
archives remain unchanged. Proposed experiments below are not completed results
or a frozen execution matrix.

## Proposed scientific story

**From sparse optical-flow observations to robust estimates and conditional
ensembles of rainfall apparent motion.**

The empirical starting point is a year of Sydney rainfall observations. LK
vectors provide information about motion, but their marginals and spatial
structure describe an observation process as well as latent transport. Known-
truth experiments separate effective smoothing from remaining errors. That
forward model supports two complementary outputs: a deterministic estimate and
conditional stochastic fields. Their value must finally be demonstrated through
independent motion-field tests and a bounded rainfall-nowcasting application.

All motion is apparent rainfall motion, not wind velocity. In evolving-rainfall
experiments, departure from prescribed transport includes the effect of growth
and decay; it is not all numerical tracking error. State explicitly whether a
score targets prescribed transport, finite-interval displacement or rainfall
prediction. Those targets coincide only under particular assumptions.

Use “minimum mean-square estimate under the stated model” for the conditional
mean. “Optimal” must name its loss, information set and assumptions; neither
Gaussian conditioning nor lower error in a few trials establishes universal
optimality. A conditional mean need not have the spatial variability of an
individual realization. Conditional simulation supplies unresolved variability
without claiming recovery of its actual realization.

## Evidence already available

This review reads the current project methods/findings, cases acceptance
records and selected archived legacy summaries. It does not re-audit the entire
database, rerun experiments or independently reproduce every historical metric.
Reported completion below follows those records. Source studies share some
fields and geometries and must not be pooled as independent confirmations.

| Paper aim | Completed evidence | What remains before the intended claim is supported |
| --- | --- | --- |
| Observed LK marginal distributions | All 107 storms; standardized density, PIT and Q–Q diagnostics for accepted and pre-filter tracks | Synthesis of between-frame/event variation, component dependence and physical amplitudes; Gaussian bulk approximation is not exact normality or latent Gaussianity |
| Observed spatial structure | Physical/standardized variograms, directional sensitivity, descriptive Matérn fits, held-out-storm curve comparison, q=2 scaling and q sweep | Environment/temporal stratification and bounded interpretation through the observation model; no direct latent-beta inference from the pooled curve |
| Statistical climatology and global U/V | E1 now publishes all per-time/event descriptors, global translation, descriptive persistence, monthly summaries and candidate strata | Interpret as a one-year storm-conditioned characterisation; calibrated scale-dependent rainfall-evolution estimates remain separate |
| LK smoothing | Window attribution pilot, direct-domain controls, sampling attribution, response engineering, Stages A and B | Fresh multi-environment extraction, independent transfer tests and sensitivity to motion amplitude, mean motion and evolution |
| Egregious-error mitigation | Existing classified replacement plus OK and independent legacy classifier validation; rare accepted errors remain visible in new studies | Transfer to the current domain/truth conventions; robust conditioning and common global-error treatment; false alarms and coherent failures |
| Rainfall evolution and LK error | Legacy persistence sweep, paired synthetic pilot/sampling controls, completed evolving inverse study | Controlled response/residual decomposition over Sydney-relevant evolution levels; no conclusion that evolution only adds variance |
| Deterministic latent estimation | Existing hybrid estimator; response-aware conditional mean implemented and tested in Stage C controls | Unknown global mean/amplitude/prior, comparison with existing algorithms on actual fresh LK observations, misspecification and computational tests |
| Conditional simulation | Stage C exact Gaussian controls, full-grid conditional draws, prior/residual/contamination sensitivities | Application-time parameter uncertainty, actual-LK/environment transfer, temporal coherence and independent calibration |
| Nowcasting application | Reusable advection/nowcast infrastructure; earlier one-interval patch-quality diagnostics | Frozen deterministic and ensemble forecast experiment with held-out storms, forecast scores, lead-time behaviour and runtime |

### Observations and initial characterisation

The [ingestion and storm acceptance](../../pysteps_param_bom_cases/docs/2025_ingestion_and_storms.md)
records 96.4041% available five-minute slots and a frozen 107-storm population.
The [LK and field-parameter acceptance](../../pysteps_param_bom_cases/docs/2025_lk_and_field_parameters.md)
records 23,134 planned pairs, 23,112 vector outcomes and 22 unavailable
predecessors. There are 3,454,812 accepted vectors. Non-Lagrangian rainfall
parameters exist for all 23,134 current fields, with one withheld spectral fit.

The [marginal study](lk_marginal_diagnostics.md) uses 23,111 standardizable times
and 3,454,811 accepted vectors: the single-vector field cannot be standardized.
The bulk is approximately Normal, with asymmetric/heavier outer tails and
systematic PIT departures. These are within-frame standardized, equal-time
summaries, with whole-storm uncertainty; they do not describe the distribution
of physical global motion or prove joint Gaussianity.

The [spatial study](lk_spatial_structure.md) supports a shared isotropic
standardized U/V variogram as a working simplification; directional differences,
especially in V, remain documented. Matérn fits describe observed curves, not
latent transport covariance. The [q=2 study](lk_q2_scaling.md) finds a shared
30–100 km exponent near 0.563, over less than half a decade of effective scale
span. The [q sweep](lk_q_sweep.md) finds concave exponents: simple scaling is
not supported for the pooled observed estimator. Do not turn this into a
claim of latent multifractality or infer latent beta by adding two to the
observed exponent.

These analyses substantially complete the initial descriptive questions.
The subsequent [E1 publication](event_characterisation_findings.md) supplies
the coherent storm/environment summaries and distinguishes local LK mean
motion from separately estimated global translation. The estimates share input
imagery, so statistical independence is not asserted.
This is a one-year, one-radar, storm-conditioned statistical characterisation;
“climatology” must carry those limits, not imply a long-term regional climate.

### Attribution and forward observation model

The [window-attribution pilot](lk_synthetic_window_attribution.md) shows that
tracking support/window choices affect observed structure in its test setting.
The [direct-250-km validation](motion_generator_250_validation.md) checks the
generator, while [sampling attribution](lk_sampling_attribution.md) separates
finite-realization, spatial-support and LK effects. At beta=2.7, support-only
relative structure-function SD is about 9–10% in the stated ranges; LK causes
substantial typical attenuation and occasional large departures. These numbers
are conditional on one synthetic rainfall environment.

The [response engineering study](lk_response_engineering.md) establishes that
a good variogram match does not by itself recover a filter. Known-response
paired-vector fitting was more informative in those controls. [Stage A](filter_distortion_stage_a.md)
then isolates filter distortion and its covariance with truth: Gaussian8 at
beta=2.7 retains about 68% of variance with distortion MSE about 16% of truth
variance. Lost variance and distortion variance are different quantities.

[Stage B](lk_joint_response_stage_b.md) fits actual archived LK vectors against
filtered truth in one rainfall-parameter environment. Gaussian sigma 8 km/unit
gain is a convenient candidate; the tiny difference from circular averaging
does not uniquely identify a physical kernel. Ordinary residuals are relatively
narrow, but rare accepted errors dominate some mean-square statistics. Preserve
the distortion/residual cross term rather than assuming independent additive
errors. The second cohort had prior engineering exposure, so it is not pristine
final validation. The original Stage A circular kernel has a documented boundary
implementation difference; corrected Stage B results are the appropriate basis
for new circular comparisons. Gaussian results are unaffected.

[Stage C](lk_stage_c_findings.md) supplies fresh Gaussian conditional controls
on reused geometries, not fresh LK extraction. With matching beta and correlated
residuals, marginal coverage is 94.96% for nominal 95%, and structure interval
coverage is 88.10% against its finite-ensemble expectation of 87.88%. Wrong beta
substantially damages spatial calibration. Contamination motivates robust
treatment, but covariance misspecification causes false flags. Mean and
variance were known, the domain mean was fixed exactly, and new fields were
independent of the old feature-selection process. These are implementation and
model controls, not operational calibration or environmental transfer.

### Earlier hybrid and evolution results that should be reused

The [legacy independent classifier summary](../../psteps_param_wrnz_cases-classified-advection/experiments/advection_vector_structure/results/experiment9_independent_validation/summary.json)
reports completion for 36 members from 12 source storms, with paired evolution
levels. Its primary equal-storm mean precision is about 94.4%, recall 7.5%,
and selected fraction 1.13%. The mean of storm-level relative hybrid-OK RMSE
changes is about −17.9% against LK–OK; this is not the percentage change of
the pooled RMSE. It is substantive independent evidence within its legacy
synthetic population, not Sydney transfer or conditional-ensemble validation.
Its action label concerns beneficial replacement by global motion, which is
not identical to exceeding an absolute-error threshold. Keep these targets
distinct in future classifier comparisons.

The [legacy temporal-persistence sweep](../../psteps_param_wrnz_cases-classified-advection/experiments/advection_vector_structure/results/temporal_persistence_sweep/widespread_temporal_sweep_summary.json)
and the newer paired evolving/transport controls already demonstrate that
evolution can materially affect motion errors and tails. The earlier
[inverse study](lk_inverse_structure_calibration.md) uses cadence-scaled
evolution chi30, but its levels were transferred from previous work, not
estimated Sydney terciles. There is evidence to reuse; a new response/residual
evolution experiment remains necessary. One-interval image patch agreement is
not equivalent to multi-lead nowcast validation.

## Disposition of earlier plans

| Plan or study | Current disposition | Carry forward |
| --- | --- | --- |
| [Reuse inventory](advection_reuse_inventory.md) and [storm strategy](storm_characterisation_strategy.md) | Data processing complete; descriptor selection only partly realized | Event summaries, temporal statistics, representative environments and global motion |
| Marginal, variogram, q=2 and q-sweep studies linked above | Completed descriptive analyses | Paper synthesis and targeted stratification; no repeat parameter sweep |
| [Synthetic window attribution](lk_synthetic_window_attribution.md) | Completed pilot | Motivation and support/window sensitivity, not universal break attribution |
| [Evolving inverse calibration](lk_inverse_structure_calibration.md) | 162 pairs complete; independent recovery inadequate | Negative identification result; no adopted latent-beta calibration |
| [Staged transport-only generator](staged_latent_advection_generator.md) | 320 pairs complete; adoption gates failed | Verified generator machinery and negative single-exponent calibration result |
| [Affine inverse correction](affine_inverse_calibration.md) | 96 new trials complete; boundary/support/local-anchor limits | Archive as negative evidence; do not extend the two-anchor correction by default |
| [Direct-domain validation](motion_generator_250_validation.md), [sampling attribution](lk_sampling_attribution.md) | Completed controls | Reuse conventions, support/error decomposition and numerical validation |
| [Small-scale proposal](small_scale_motion_power_proposal.md) and [response experiment plan](lk_response_experiment_plan.md) | Engineering and pilot stages complete; prospective six-environment matrix not run | Environmental transfer and application endpoint; revise matrix around the joint model before execution |
| [Joint response/residual plan](lk_joint_response_residual_plan.md) | Stages A, B and C complete within their stated limits | Fresh response/residual validation, ordinary covariance, robustness and evolution |
| [Stage C plan](lk_stage_c_plan.md) | Completed controls, with findings linked above | Operational nuisance parameters and real extraction; do not describe Stage C as still pending |
| [Latent-beta proposal](latent_beta_inference_proposal.md) | Proposal only | Single-frame identifiability gate first; sequential inference conditional on demonstrated value |
| Repository migration plans/records | Ownership move completed | Provenance and recovery; no new scientific experiment implied |

The earlier aim of selecting a single latent beta by matching an observed
standardized curve is superseded as the primary route. The revised route is
forward modelling plus uncertainty in the latent prior. Failed inverse fits
remain part of the scientific record, primarily methods development or
supplementary material. We do not need to “finish” every abandoned branch.

## Coherent paper outline

Working title: **Rainfall apparent motion from optical flow: observation
structure, robust estimation and conditional stochastic simulation.**

1. **Introduction and questions.** Establish rainfall advection/nowcasting,
   earlier correlation and optical-flow methods, hybrid local/global motion,
   and the distinction between measured features and latent transport. Pose
   three questions: what LK observations look like; what observation process
   explains their limitations; and whether modelling it improves deterministic
   and probabilistic nowcasting. Verify the literature and priority claims
   separately during manuscript preparation.
2. **Data, population and conventions.** Sydney 2025, coverage and storm
   definition, Albers domain, cadence, fixed LK configuration, masks/units,
   stage retention, global-motion definition, weighting and independent units.
3. **Observed statistical characterisation.** Standardized marginals and tails,
   component dependence, physical motion/amplitude distributions, storm
   variation and support; variograms, finite-range scaling and its limits.
   End with what observations cannot identify about latent structure.
4. **Known-truth experiments and LK observation model.** Generator/transport
   validation, sampling attribution, effective Gaussian response, residual
   covariance, cross terms and tails; environmental and evolution challenges.
5. **Robust deterministic estimation and conditional simulation.** Shared
   observation model, uncertain mean/amplitude/beta, frozen hybrid benchmark,
   robust decisions, conditional mean and ensemble construction. State all
   model-dependent optimality claims explicitly.
6. **Independent validation.** Motion-field error, failure/false-alarm trade-offs,
   marginal and joint ensemble calibration, prior/response uncertainty and
   transfer across environments. Separate matched controls from actual-LK tests.
7. **Nowcasting demonstration.** Frozen deterministic and ensemble comparisons
   on held-out storms, multiple leads, scores, temporal coherence and runtime.
8. **Discussion and conclusions.** What is supported, uncertainty/identifiability,
   apparent motion versus transport, domain/cadence limits, one-year sampling,
   and what remains before wider operational adoption.

Keep the main figures near eight: population/marginals; observed spatial
structure; response plus error budget; environment/evolution sensitivity;
robustness and deterministic performance; beta/ensemble spatial calibration;
conditional-field illustration; nowcast skill/calibration. Put q sweeps,
directional details, negative inverse experiments, numerical controls and full
stratified tables in supplementary material. This is a proposed figure budget,
not a requirement to reproduce every existing figure in the main text.

## Outstanding evidence packages

Each package needs an execution specification with frozen sources, methods,
sample size, development/test split, scores and support criteria. They can share
new synthetic pairs; avoid one unrelated sweep per scientific question.

### E1. Complete observed event characterisation and global-motion summaries

**Purpose:** define the population and realistic challenges for later tests.
Reuse the complete sparse and rainfall archives. Summarize frame/event means,
SDs, U/V covariance, tracking density/rejection/support, rainfall descriptors and
their distributions. Report both physical quantities and standardized shape.
Use event summaries for representative selection and explicitly separate
equal-time from equal-storm estimands. Seasonal summaries are descriptive for
2025 only and should show storm counts.

Generate or audit a separate global-translation estimate for eligible pairs,
retaining credibility, unavailable outcomes and physical projected U/V. Do not
rename the arithmetic LK mean as “global translation”; compare the two. Describe
their discrepancies, persistence and dependence on support. Observational
disagreement does not establish which is closer to truth. Global translation is
not necessarily the areal mean of a deforming latent field.

Assess cadence-scaled evolution at 30 km where estimation is reliable. An
observed temporal diagnostic can itself depend on motion compensation; declare
that dependence and do not calibrate error against an allegedly independent
predictor without checking it. Sydney evolution levels are needed before
claiming experiments represent its observed frequency of environments.

**Deliverable:** event descriptor table, selection/frequency rules, temporal
summaries and a frozen development/test storm split. This finishes the
outstanding empirical component rather than initiating a new LK tuning sweep.

**Support decision, 25 November 2026:** use the
[LK box-occupancy support plan](lk_feature_support_plan.md). Retain occupied-box
fractions at 5, 10, 25 and 50 km, fixed to the domain origin, counting complete
boxes only. The 10-km fraction is the primary support metric alongside feature
count. This supersedes the unexecuted dimension/thinning proposal; no fitted
dimension or minimum-count study is required for E1 support characterisation.
The [support calculation is complete](lk_feature_support_findings.md) for all
107 storms. Subsequently, the [E1 motion/global characterisation](event_characterisation_findings.md)
published all 23,134 per-time descriptors and 107 event summaries, including
global translation, rainfall links, descriptive persistence and candidate
environment strata. The [database contract](event_characterisation_database.md)
defines query/status conventions. Cadence-scaled rainfall-evolution calibration
remains follow-up; descriptor persistence/global correlation must not be relabelled
as latent/error persistence or a Sydney chi30 estimate.

### E2. Validate response and residuals across environments

The [detailed E2 protocol](e2_gaussian_response_protocol.md), proposed
26 November 2026 after E1 and native archive completion, specifies source
selection, a development-only pilot, paired-vector comparisons, signed error
budgets, boundary verification and prospective adequacy
criteria. Both rainfall and latent motion are generated directly on the 250-km
target domain; larger-domain generation is deferred.
The [implementation and 72-pair development pilot](e2_implementation_and_pilot.md)
have now resolved and frozen the source inventory. A backward revision retracks
all 72 existing image pairs from the transported image to the original image,
recalculating features and outlier decisions. It uses the saved destination-to-
source displacement directly as truth, requiring no forward-map inversion.
The latest replay enforces a pragmatic 10-km distance at both tracked endpoints
from image edges and NaNs, replacing the infeasible pyramid exclusion, and caps
Gaussian widths at 12 km. Numerical checks pass; 66/72 pairs support Gaussian8-only
summaries and 54/72 support every filter on common locations. Complete Gaussian
support makes the 10-km buffer redundant on those scoring populations. At that revision the main
matrix remained pending support review because environment 2 had only 2/4
common-support members in each beta/amplitude condition. The completed centred
main run below supersedes that gate. These are development
pilot findings, not evidence for or against Gaussian8 environmental transfer.

The [Matérn/OK beta distribution](matern_ok_beta_distribution.md) now describes
the corrected native dense fields across all 107 storms, using the standard
rainfall radial-power estimator separately for U and V, with a labelled
high-frequency exclusion. The report supersedes the initial custom Hann
calculation and makes the signed-slope/positive-exponent conversion explicit.
It provides reconstruction-aware context, not an independent latent prior.

**Purpose:** determine whether Gaussian8 is adequate beyond the pilot. Use
fresh advection-only rainfall pairs with actual fixed-parameter LK extraction,
known finite-interval truth, multiple rainfall environments and prescribed
latent-beta/fluctuation-amplitude challenges. The outcome is bounded support for
Gaussian8 transfer or identified dependence on those axes, with unresolved
support/precision reported explicitly. Generator beta is known truth here;
sensitivity to a misspecified inference prior remains E3/E4.

The original six-environment, three-beta, two-amplitude, 32-block design gives
1,152 pairs and remains a candidate maximum design, not an instruction to launch
it unchanged. Retain its development/held-out environment principle, revise its
allocation after E1 and a throughput/support pilot, and freeze before final
testing. Pair methods and relevant conditions within independent blocks.

Compare Gaussian8 with calibrated nearby widths, identity and a limited shape
sensitivity; dense-field/hybrid comparisons remain E4. There is no need to restart an open
filter search unless independent evidence warrants it. Estimate response using
paired vectors; validate curves and exact error decompositions on matched
support. Retain ordinary residual covariance, cross terms, biases and tails,
U/V dependence, failures and runtime. Verify non-wrapping NaN boundaries and
report valid/interior support. Keep one fixed mean vector for E2; transfer over
mean speed is not established. The
[advection-magnitude/error-prediction discussion](lk_advection_magnitude_followup.md)
is banked separately, including the Bowler derivative-mask result and a possible
uniform-translation LK control. No displacement sweep is an E2 requirement.

**Gate:** either demonstrate adequate transfer with bounded uncertainty or
declare response/residual dependence on rainfall environment, true latent beta
or fluctuation amplitude. Do not adopt a universal
kernel from a close single-environment fit.

The [severe-weather challenge shortlist](sydney_2025_severe_weather_candidates.md)
now includes 12 December slow-moving thunderstorms and the 1–3 July coastal-low
episode, alongside 10 February, 29 April and 10–11 September. These purposive
cases target possible local/background-motion differences and rotation. The
mechanisms remain hypotheses for radar review; this panel complements the E1
WAR/texture selection and is not an independent frequency sample or a change
to frozen synthetic trial settings.

### E3. Identify a defensible latent-prior strategy

**Purpose:** resolve the largest Stage C prior sensitivity without requiring a
precise beta estimate from every frame. Execute the first stage of the
[beta proposal](latent_beta_inference_proposal.md): sparse forward-covariance
inference with known and unknown nuisance parameters, off-grid beta values,
realistic support and independent validation. Then reuse E2 pairs to test actual
LK observations, including response/residual uncertainty and contamination.

Compare fixed beta, a broad independently calibrated mixture, estimated-beta
uncertainty and an oracle known-parameter reference. Assess parameter interval
calibration and downstream spatial calibration. Do not treat fitted beta as
known, or infer it from a field reconstructed using the same assumed covariance.

**Gate:** select a defensible prior/mixture strategy for the paper. If individual
beta is weakly identified, retaining broad uncertainty is an acceptable endpoint.
Full Kalman/grid-based sequential adaptation is optional follow-up, not a
prerequisite for a credible conditional model.

### E4. Joint deterministic estimation and robust conditional simulation

**Purpose:** turn Stage C's known-parameter prototype into a usable inference
method. Estimate or integrate unknown common motion and component amplitudes,
incorporate the E3 prior strategy and E2 ordinary residual covariance. Account
for uncertainty in global translation and shared error among global replacements;
global and local estimates come from the same imagery and are not automatically
independent. Treat nonperiodic/crop boundaries deliberately when applying the
model to observed domains.

Compare global translation alone, the frozen standard dense-LK method,
LK–OK, existing classified hybrid–OK and the response-aware conditional mean.
Use the same input information and report each method's full eligibility;
common-support scores alone can hide failures. Oracle parameters or truth-based
decisions are labelled references, never candidate inputs.

For mitigation, test the frozen existing classifier first. Compare a small
declared robust-conditioning alternative if justified. Distinguish detection
of absolute large error, decisions that benefit from global replacement, and
downstream field utility. Measure precision/recall or false-alarm trade-offs,
innocent-neighbour effects, coherent bad clusters and legitimate deformation.
Do not refit a classifier by default or equate Stage C's LOO flags with a
validated replacement policy.

Evaluate conditional-mean RMSE/bias/tails and ensemble marginal coverage/CRPS,
joint and structure-function diagnostics, including poorly supported regions.
Report robust weighting as an approximation unless an exact posterior is used.
Reuse independent E2 extraction cases after development choices are frozen;
reserve genuinely untouched final cases, not only previously inspected pilot
cohorts. This is the main paired comparison supporting the deterministic and
probabilistic claims.

### E5. Rainfall evolution as a controlled model challenge

**Purpose:** test the premise that evolution changes residual variance more than
the effective response. The earlier evidence motivates this hypothesis but does
not establish it universally. Start from paired E2 initial rainfall and motion,
vary a small declared range of cadence-scaled evolution, and recompute features
and tracking rather than prescribing independent additive LK noise.

Measure response width/gain sensitivity, ordinary residual covariance/bias,
distortion/residual cross terms, tails, global credibility and mitigation
performance. Check both finite-interval transport error and rainfall image
agreement, making their targets explicit. Test the frozen E4 estimator and
ensembles under evolution before deciding whether the model needs evolution-
dependent parameters. Separate development of any adaptation from its held-out
evaluation. Test extremes as labelled stress cases, not observed frequencies.

**Gate:** establish the domain of validity of a transport-only calibration or
introduce a bounded evolution-aware extension. Do not claim a fixed response
and variance-only change merely because that is the simpler model.

### E6. Temporal coherence needed for an application

**Purpose:** specify how motion and its unresolved uncertainty evolve over a
nowcast, distinct from E5's rainfall growth/decay. Use E1 temporal summaries and
fresh coherent synthetic sequences to calibrate/check a simple temporal model.
Static motion over a short declared horizon can be a baseline; independent
motion perturbations each five minutes should not be adopted without evidence.

Check persistence, displacement spread, temporal calibration, scan-to-scan
stability and behaviour through unavailable observations. Consecutive LK pairs
share images: avoid repeated assimilation as independent evidence. Unknown
global-motion uncertainty must persist coherently too. Sequential beta updating
can be added only if E3 shows useful information and this stage supports a
calibrated likelihood for new observations. It is not required merely to produce
a coherent ensemble forecast.

**Deliverable:** one frozen, bounded temporal-motion specification, with its
limitations and development/test sequence evidence.

### E7. Bounded deterministic and ensemble nowcasting demonstration

**Purpose:** demonstrate practical value without conflating motion estimation
and rainfall predictability. Freeze methods after E2–E6. Select independent
Sydney storms/cases, record initiation eligibility and verify against future
observed rainfall using only information available at forecast initiation.
Do not cherry-pick cases after seeing skill. A few illustrations support a
case-study demonstration; general skill claims need a broader independent
storm sample with uncertainty.

First isolate advection using identical rainfall forecasts and changing only
the motion method. Compare deterministic global, standard LK, classified hybrid
and response-aware estimates. For ensembles compare deterministic-motion
degeneracy as a reference, a declared simple perturbation benchmark and the
conditional model, with fixed ensemble sizes or a justified cost comparison.
Hold rainfall evolution/other perturbations identical across motion comparisons.
An additional experiment with a common rainfall-evolution model can assess
whether benefits persist in a fuller nowcast; motion uncertainty must not be
used to hide unmodelled growth and decay.

Predeclare leads and rain thresholds, spatial verification scales, deterministic
error/skill and probabilistic proper scores such as CRPS/Brier score, reliability
and spread–error diagnostics. Include rainfall masks, missing verification,
domain inflow/outflow, availability and runtime. Resample storms, retaining
within-storm forecast/lead dependence. Report the actual paired score contrasts
and uncertainty; a visually plausible motion ensemble is not forecast validation.

**Gate:** demonstrate a useful bounded application or transparently report no
improvement. Do not guarantee skill as a condition for retaining valid results.

## Order, dependencies and stopping rules

1. **E1 metadata completed, 25 November 2026:** review its published descriptors
   and candidate source environments before freezing the next trial selection.
   Calibrate a Sydney rainfall-evolution diagnostic before claiming observed
   cadence-scaled evolution terciles; this is not supplied by global correlation.
2. Specify one shared advection-only extraction bank for E2 and E4, with
   untouched environmental/member validation. Run E3's cheaper known-model
   identifiability controls alongside design work for that bank.
3. Review E2/E3, then freeze candidate parameters/uncertainty and robust handling
   for E4. Keep the earlier hybrid unchanged as a benchmark.
4. Add paired E5 evolution challenges, then finalize the bounded E6 temporal
   model. If a new model is fitted, evaluate it on new held-out cases.
5. Freeze the final comparison and run E7. Write the paper around supported
   claims, not every intermediate branch.

The essential evidence is E1 characterisation; E2 transfer; an E3 defensible
prior (which may remain broad); E4 independent field validation; E5 evolution
limits; and a bounded E6/E7 application. Full anisotropic covariance fitting,
multifractal latent generators, LK parameter optimisation, new unconstrained
filter searches, long-term climatology and a complete Kalman parameter/field
assimilation system are outside the minimum paper. They can be follow-up work.

The principal unresolved decisions are the latent prior, application-time
mean/amplitude inference, residual dependence, large-error treatment, environmental
transfer and temporal coherence. Gaussian8 is a reasonable simplifying candidate
while those are tested. The paper should not postpone these questions by
substituting another inverse-beta correction or by repeatedly expanding the
candidate filter family.

Keep acquisition and archive processing in the cases repository, scientific
selection/evaluation and paper outputs here, and reusable runtime algorithms
in the core libraries. New work requires new immutable run identities. No
historical output or published protocol is overwritten by this consolidation.


Supplementary E2 placement diagnostic: translating each of environment 2's four
rainfall blocks toward the centre with zero-rainfall placement fill increases
common-support coverage from 12/24 to 21/24 paired conditions and Gaussian8-only
coverage from 18/24 to 24/24. The unchanged motion fields and fresh LK extractions
support a placement explanation, but 8–27% of rainfall mass is clipped, so this
is not a pure translation control or independent Gaussian8 validation. Original
pilot cases were preserved; centring was subsequently adopted for the main run. See the [pilot findings](e2_implementation_and_pilot.md).


## Completed centred-rainfall E2 main run

The [main findings](e2_main_findings.md) supersede the pilot execution gates above.
All 1,152 planned pairs (192 blocks) are generated and audited, with rainfall
centring adopted consistently before transport. Development CV selects sigma8 km
and gain0.9834; Gaussian8 is the best tested unit-gain width in all 18 transfer
conditions. All 18 pass the declared vector-loss margin against the frozen
calibrated model, with no resolved beta dependence in that adequacy contrast.
Absolute residual errors can still depend on beta. Full variogram support is
available in only six conditions; spatial claims in the other twelve remain
unresolved. Signed distortion/residual budgets, dependence and clipping metadata
are preserved. These are bounded advection-only results, not a growth/decay or
latent-beta-prior validation.


## Implemented E5 evolution comparison

The [E5 protocol](e5_evolution_protocol.md) records the agreed common seed,
slow/median/fast temporal branches, exactly 12 updates and one scored adjacent
pair on the 250-km domain, with Gaussian8 and LK fixed. Each branch additionally
forks its own post-burn-in transport control. The [implementation/pilot findings](e5_implementation_and_pilot.md)
report 432 numerically audited pairs and 39 passing targeted tests. Typical
residual MSE increases with evolution rate, but accepted LK false matches in
both controls and evolving pairs dominate ordinary means. These pilot results
do not establish width invariance under evolution or justify truth-based
rejection. The subsequent [main experiment](e5_main_findings.md) is complete;
source-frozen E2 remains unchanged.


E5 scoring now includes the agreed per-field top-5% vector-residual censoring
with shared U/V masks, while retaining ordinary scores, uncensored quantiles and
removed error energy. The [pilot findings](e5_implementation_and_pilot.md) show
increasing evolving-field P95/P99 and P99/P50 across slow/median/fast settings;
95%-retained mean MSE remains non-monotonic. Tail growth remains a response of
interest, rather than being silently removed. Identifying egregious residuals
without truth is deferred. The new analysis preserves all original pilot data.


## Completed E5 main findings

The [E5 main report](e5_main_findings.md) contains all 6,912 pairs from 192
independent blocks, with exactly 12 updates on the 250-km domain. All pairs
passed the numerical audit and remain scorable before and after the agreed
5% censoring. Independent saved-mask/budget readback passed, including full-grid
truth normalization and signed closure.

Gaussian8 smoothing distortion stays near 0.20. In evolving 95%-retained fields,
the median field residual/smoothing ratio rises 0.82 → 1.45 → 4.49 across
slow/median/fast; smoothing exceeds the residual in 59.55%, 35.76%, 8.68% of
fields. This supports an increasingly residual-dominated typical budget.
Ensemble means tell a different story: rare severe cases dominate even after
within-field censoring, and smoothing is only 4.52%, 4.22%, 3.49% of retained
mean total second moment. Typical and mean statements must not be conflated.

Evolving median field P99 rises 6.02 → 8.60 → 16.04 m/s and median within-field
P99/P50 rises 6.84 → 8.64 → 10.74. Relative tail broadening and concentration of
roughly 61–63% of residual energy in the removed ranks are scientific outcomes
for later reliability/censoring work. Removed energy fractions are not monotonic;
removed counts are fixed by design. Fresh native LK reproduces the largest
accepted failures, including a 200-pixel estimate with interval-truth
magnitudes below 1.74 pixels in that eligible population.

Ordinary and retained paired mean changes against own post-burn-in controls are
not monotonic. Exact-location support falls to 167/1,152 fast branches, limiting
fixed-location attribution. This fixed-width experiment does not establish
Gaussian8 optimality under evolution or an independent additive noise model.

The [banked residual-mixture discussion](e5_residual_mixture_followup.md) separates
observed tail behavior from the hypothesis of ordinary tracking errors mixed
with gross mismatches. Pooled rainfall/motion heterogeneity remains an alternative
explanation. The next bounded diagnostic would stratify existing residuals by
rainfall environment at fixed motion beta/amplitude and inspect independent
fields. That diagnostic and formal mixture/classifier work have not been run.
The unscaled exceedance is the primary paper figure; median scaling is secondary.
