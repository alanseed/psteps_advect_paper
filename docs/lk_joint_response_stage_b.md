# Stage B: joint LK response and residual findings

24 November 2026. Implements Stage B of the
[joint response-and-residual plan](lk_joint_response_residual_plan.md), following
[Stage A filter-only controls](filter_distortion_stage_a.md).
The archive-based study is complete. It identifies a useful effective smoothing
response in this environment, alongside a narrow ordinary residual distribution
and rare, very large accepted errors. It does not identify a unique physical LK
kernel, establish an independent white-noise nugget or validate environmental
transfer. No new LK simulation or prospective matrix was run.

## Protocol and provenance

Reuse the same 192 transport-only pairs: 32 independent member blocks in each
of two cohorts, with three paired beta conditions (2.3, 2.7, 3.1). There is one
rainfall-parameter environment, 300-s cadence and a 250-km periodic motion domain.
The LK settings and archived acceptance masks remain fixed. All fields represent
rainfall apparent motion; they are not atmospheric wind velocities.

The run contains 37,164 tracked vectors and 36,735 accepted vectors, with 429
archived rejections. Eligibility requires 20 accepted locations for field
statistics and 30 ordinary pairs per variogram bin. Eligible fields number 29
per beta in cohort 0 and 27 per beta in cohort 1. The same field's U/V and beta
conditions are not independent replicates. No truth-based rejection, member
redraw or tail trimming is used.

Primary truth is the saved finite-interval grid decoded from float32 to float64
and sampled at the accepted locations. Separately inverted archived point truth
is retained for a precision sensitivity check. Its maximum difference from the
sampled grid is 0.001124 m/s; this is the previously identified numerical inversion
precision difference, not the explanation for the observed residual magnitude.

The complete specification is written before LK fitting. Cohort 0 alone selects
representation, widths, gain, loss and regularisation. Cohort 1 is evaluated
only after writing a model freeze containing all fitted models and CV scores.
It was used previously in engineering and is therefore a descriptive held-out
random-cohort check, not pristine final scientific validation.

## Representation preflight

Approximate the declared known Gaussian and circular-average controls without
using LK values, with nonnegative radial amplitude gains bounded [0,2]. Controls
use equal Fourier-cell response error; physical output errors are evaluated
against mean normalized power of cohort-0 truth, balancing members/components
within beta. These are representation checks, not the LK fitting objective.

The predeclared rule selects the first refined basis whose maximum normalized
MSE across beta and declared widths is at most 0.005 for Gaussian controls and
0.01 for circular controls. These are engineering tolerances rather than a
scientific transfer criterion.

| Basis | Maximum Gaussian representation MSE / truth variance | Maximum circular representation MSE / truth variance |
| --- | ---: | ---: |
| Original six bands | 0.053862 | 0.019225 |
| Refined eight bands | 0.000561 | 0.003631 |
| Dense 17 bands | 0.000003 | 0.001513 |

The selected wavelengths are 250, 128, 64, 32, 16, 8, 4 and 2 km. Mean motion is
preserved separately; non-DC filtering does not renormalize output variance.
The original six-band model remains a sensitivity comparison. Circular filters
can have signed response lobes, which a nonnegative radial basis cannot exactly
represent. Consequently the remaining circular representation discrepancy is
not automatically tracking noise.

## Paired-vector fitting and model selection

Fit accepted physical U/V estimates to filtered truth at identical locations.
Each supported field and component has equal weight within beta, and beta
conditions have equal weight. Components are in m/s, without per-field
standardization during fitting. Complete-grid truth means are retained, so
translation biases remain visible in the residual rather than being fitted away.

Compare identity, direct Gaussian and circular-average responses, and original
and refined radial bases. Gaussian sigma candidates are 0, 2, 4, 8, 12, 16, 24,
32, 48 and 64 km; circular radii are 0, 2, 4, 8, 12, 15, 24, 32, 40 and 64 km.
Each analytic family also fits a non-DC amplitude gain bounded [0,2]. Zero width
is an amplitude-only sensitivity, distinct from fixed identity. Radial gains are
bounded [0,2] and are not constrained to a power law or monotone response.

Ordinary squared loss and Huber loss are compared. Huber's component-error
threshold is fixed at 1 m/s before target values are read; IRLS applies it to
physical errors before field weights. All vectors remain in untrimmed scoring.
Radial roughness uses squared second differences of gains, with penalties 0,
0.001, 0.01 or 0.1. The basis is interpolated linearly in log frequency with flat
endpoint continuation.

Four development folds use member modulo four, preserving beta pairing.
Choose minimum mean untrimmed physical MSE over the four fold scores; eligible
field counts differ between folds, so folds receive equal weight while fields
receive equal weight within each fold. The original basis cannot win primary
selection. It remains a sensitivity fit. Select the best penalty within each
radial/loss combination and width within each analytic/loss combination, then
refit those nine comparison models to the complete development cohort.

| Model | Development CV MSE (m/s)^2 |
| --- | ---: |
| Identity | 4.399962 |
| Gaussian, ordinary, sigma 8 km | 3.698254 |
| Gaussian, Huber, sigma 8 km | 3.698238 |
| Circular average, ordinary, radius 15 km | 3.697653 |
| Circular average, Huber, radius 15 km | 3.697627 |
| Refined radial, ordinary, penalty 0.01 | 3.706410 |
| Refined radial, Huber, penalty 0 | 3.699636 |
| Original radial, ordinary, penalty 0.01 | 3.706487 |
| Original radial, Huber, penalty 0 | 3.699985 |

The nominal selected response is circular averaging with radius 15 km and
non-DC gain 0.9920, fitted with Huber loss. However, its score differs from the
Huber Gaussian sigma-8 model by only 0.000612 (m/s)^2, about 0.0165% of their
score. This does not justify claiming a uniquely identified circular kernel.
The Gaussian, circular and flexible fits give broadly consistent attenuation.
Short-wavelength radial gains near their lower boundary should not be
interpreted as precisely measured zeros or as reliable inverse-filter gains.

A 128-member-block development bootstrap, retaining paired betas, gives a
conditional 95% gain interval of 0.9795–1.0034 for the selected circular response.
This interval holds family, radius, loss and penalty fixed. It excludes width,
model-selection and environmental uncertainty; the narrow interval does not
resolve the near tie between families.

### Independent kernel check

The first development run exposed a discretisation bug in the shared circular
kernel helper: floating FFT coordinates excluded eight boundary pixels at
radius 15 km, yielding 701 rather than 709 taps. The helper now uses integer
lattice offsets and has a regression test for the complete 709-pixel disk.
The final v2 run repeats the same declared fitting protocol and folds with
the corrected kernel; nominal model selection remains radius-15 circular
averaging. The initial v1 archive is retained and marked superseded. Historical
Stage A circular results retain their original source and kernel, as noted in
that document. No source archive was overwritten.

## Signed error accounting

At accepted support $S$, define $d=S(H-I)t$, $r=y-SHt$ and $e=y-St=d+r$.
Compute physical biases, centred variances and raw mean squares separately.
The primary error budget is

$$
\langle e^2\rangle=\langle d^2\rangle+\langle r^2\rangle
+2\langle dr\rangle.
$$

For ordinary pairs in the same bin,

$$
\gamma_e=\gamma_d+\gamma_r+\langle\Delta d\Delta r\rangle.
$$

Also check $\gamma_y=\gamma_{SHt}+\gamma_r+
\langle\Delta(SHt)\Delta r\rangle$. Each identity is checked before aggregation.
Common-normalized terms below divide each component by its original complete-grid
truth variance, combine U/V within a field, then average fields. Thus signed
terms retain their additive identity. They are not independent noise fractions.

| Cohort | Beta | Total error | Filter distortion | Residual | Signed cross term |
| --- | --- | ---: | ---: | ---: | ---: |
| Development | 2.3 | 2.5028 | 0.3211 | 2.2225 | −0.0407 |
| Development | 2.7 | 0.6319 | 0.1705 | 0.4798 | −0.0184 |
| Development | 3.1 | 0.5414 | 0.0840 | 0.4651 | −0.0077 |
| Held-out | 2.3 | 0.3983 | 0.3372 | 0.0844 | −0.0233 |
| Held-out | 2.7 | 0.6058 | 0.1827 | 0.4515 | −0.0284 |
| Held-out | 3.1 | 0.1846 | 0.0925 | 0.0956 | −0.0035 |

The distortion/residual cross term is negative in these aggregated MSE budgets
but much smaller than the large truth/distortion covariance discussed in Stage
A. Those are different covariances. A negative error cross term partly cancels
smoothing distortion; it does not imply either contribution is absent.

Across all held-out beta conditions, equal-beta mean physical MSE terms are
1.6465 total, 0.8338 filter distortion, 0.8875 residual and −0.0748 cross, in
(m/s)^2. The corresponding development values are 4.7508, 0.7875, 4.0523 and
−0.0891. This large cohort difference is driven by error tails rather than a
comparable change in smoothing distortion.

## Ordinary errors and rare large failures

| Held-out beta | Median field total RMSE (m/s) | Median filter-distortion RMSE | Median residual RMSE | Residual RMSE from mean MSE |
| --- | ---: | ---: | ---: | ---: |
| 2.3 | 1.2583 | 1.1586 | 0.5340 | 0.5760 |
| 2.7 | 1.0173 | 0.8791 | 0.5019 | 1.3806 |
| 3.1 | 0.7785 | 0.6359 | 0.4567 | 0.6516 |

For ordinary members, smoothing distortion is substantial and exceeds typical
residual RMSE in this environment. It would therefore be premature to dismiss
the Stage A distortion example as negligible. Conversely, rare accepted tracking
failures can dominate the untrimmed mean squared error. The two statements
address different aspects of the distribution, and both need reporting.

One development member block contributes 93.7% of summed block-mean residual
MSE, across its paired beta conditions; the three largest contribute 94.5%.
The largest held-out block contributes 63.0%, and the three largest 74.3%.
These proportions use equal eligible-block weights and physical error, not
pooled-vector weights. No block is excluded or redrawn.

For example, development member 12 at beta=2.3 has component-averaged residual
RMSE 15.20 m/s and a maximum accepted residual-vector magnitude of 171.15 m/s.
The largest held-out beta=2.7 field residual RMSE is 6.67 m/s (member 20), with
maximum vector error 46.98 m/s. These rare tails account for why a density plot
with a narrow central peak cannot summarize the complete error budget.
They also motivate independent validation of the error classification algorithm.

Median held-out component residual/truth correlations are approximately −0.05
to −0.11 across beta/components; residual/filtered-truth correlations are about
−0.06 to −0.12. Median residual U/V correlations are around −0.02. These modest
median correlations do not establish independence, Gaussianity, white spatial
noise or the absence of tail dependence. Fitting-sample orthogonality would
not establish those properties either.

The matched-support semivariograms retain a structured residual and signed
increment cross terms. At beta=2.7 the held-out LK spatial curve is broadly
consistent with the fitted smoothing response; the development mean curves are
more visibly affected by rare errors. Field eligibility and finite pair support
also condition these curves. Residual MSE cannot simply be added to the
filtered-truth semivariogram as a constant nugget.

Image dBR and its gradient are available for context diagnostics. Their
quantile bins are fixed using development values, with equal contributing-field
weight in each bin. Tail-sensitive mean residual MSE changes across bins, but
this single environment does not identify a stable transferable predictor.
Per-vector forward/backward or feature-quality scores were not archived; they
are not inferred from proxies. Controlled temporal evolution remains a later
stage, so no inference about its predictive value is made here.

## Preliminary conclusions

1. **A Gaussian response is a defensible simple working model.** A Gaussian
   with sigma about 8 km and near-unit gain performs almost identically to the
   nominally selected radius-15 circular average. The flexible radial response
   provides no convincing predictive advantage in this study. The Gaussian's
   convenient analytic response supports its use as a baseline for the next
   experiment. This is preliminary adequacy in one environment, not unique
   kernel identification or a universal fixed width. Tail-dominated MSE scores
   should be considered alongside ordinary residual and spatial diagnostics.
2. **Smoothing is an important part of ordinary estimation error.** At beta=2.7,
   held-out median field filter-distortion RMSE is about 0.88 m/s, compared with
   about 0.50 m/s residual RMSE. A description based only on additive estimation
   noise would omit a substantial systematic spatial effect.
3. **Ordinary performance and rare failures require separate summaries.**
   A narrow residual core coexists with occasional very large accepted errors.
   Those tails can dominate untrimmed mean-square budgets and their sampling
   uncertainty. Retain them in evaluation while also reporting typical behaviour.
4. **A single independent-noise nugget is insufficient as a complete model.**
   Smoothing distortion is dependent on truth, and residual spatial structure,
   signed cross terms and rare-error contamination require explicit treatment.
   Small median residual correlations do not establish independence or Normality.
5. **The effective response supplies a useful baseline for conditional modelling
   and error classification.** Its value does not depend on uniquely determining
   the latent fine-scale realization. These applications remain to be validated.

### Scientific endpoint: conditional stochastic apparent-motion fields

The objective, clarified after reviewing Stage B, is to construct a conditional
stochastic model that generates plausible latent apparent-motion fields from
information observable at the time. There is no requirement to reconstruct the
particular high-frequency detail removed by LK. A suitable target is

$$
\mathbf u_T^{(m)}\sim p(\mathbf u_T\mid\mathcal O_t),
$$

where $\mathcal O_t$ comprises information available at the analysis time:
current and preceding rainfall fields, accepted LK vectors and their locations,
rain/missing-data support, cadence, and any contemporaneously available quality
measures or past observations included in the model. Latent synthetic truth
provides training and validation evidence, not an application-time input;
future observations are excluded from conditioning.

Observed structure should constrain the ensemble where informative. At weakly
observed scales and locations, members may differ according to an explicitly
stated stochastic prior and conditional uncertainty. Such variability represents
plausible unresolved structure; it is not evidence that its actual realization
has been recovered. The Gaussian response is a candidate observation model
linking a latent field to LK-scale estimates, not a prescription to divide
observations by small Fourier gains.

Evaluation should therefore address conditional bias, spread, coverage, spatial
increments and joint coherence against independent synthetic truth, followed
later by nowcast-ensemble performance. Matching a marginal sill or a mean
variogram alone does not establish a calibrated conditional ensemble. Temporal
dependence and controlled growth/decay remain subsequent validation dimensions.

### Neighbour-based detection: a proposed application

Use the variogram of plausible ordinary LK-scale motion, incorporating the
filtered latent structure and ordinary residual variability and their cross
terms, as a distance-aware baseline for neighbouring vector disagreement.
For one component, a preliminary pair score is

$$
D_{ij}^{(U)}=\frac{(U_i-U_j)^2}{2\gamma_{U,\mathrm{ordinary}}(h_{ij})}.
$$

Its expectation is one under a correctly specified ordinary-motion model with
zero mean increment. That moment statement does not imply a chi-square score
distribution or independence of pairs. Local trends must be represented in the
prediction or allowed for when interpreting disagreement.

A useful next classifier candidate is a robust leave-one-out prediction from
neighbours, with departures scaled by prediction uncertainty accounting for
support geometry and ordinary error covariance. A pairwise discrepancy cannot
identify its erroneous endpoint; neighbourhood consensus supplies additional
evidence. Sparse support should increase uncertainty. Genuine local motion
changes need protection, while coherent groups of bad vectors may escape a
purely local consistency check.

Calibrate scores and thresholds on development synthetic events, then evaluate
detection and false alarms using independent known-truth events. Truth may label
errors for evaluation but must not select neighbours or enter application-time
scores. This is a proposed classification experiment, not a demonstrated
detector or a change to existing vector acceptance masks.

## Limits and next step

Principal variogram-bin support minima remain 26 of 32 development and 23 of
32 held-out fields per beta. The latter fails the 24-of-32 gate. All test-cohort
findings therefore remain descriptive development results, not passed formal
scientific validation. The absence of environmental diversity is another
independent limit.

Stage C should challenge known-response estimation with the measured ordinary residual
scale, spatial dependence and rare-error contamination, retaining signed cross
terms. Do not assign the whole tail-dominated error variance to independent
Gaussian perturbations. Here response estimation means identifying a known
control's effective filter, not reconstructing lost latent detail. The present
response is a candidate forward model; a validated conditional stochastic field
generator remains to be constructed.
No prospective matrix or nowcast integration has started.

The subsequent [Stage C study](lk_stage_c_findings.md) is now complete, using
Gaussian8/unit gain as the fixed candidate. It tests controlled conditional
calibration and records limitations from prior misspecification, residual
dependence and contamination. Field evolution remains deferred for review.

## Verification

The complete paper suite passes **77 tests**, including an explicit check that
changing held-out target velocities cannot change model selection, CV scores or
fitted gains, a field/beta weighting check, physical Huber-loss behaviour, the
discrete disk boundary, and signed accounting with a negative cross term.

All 192 source payload checksums were rechecked. Independent real-space circular
convolution with the explicit 709-tap kernel, followed by interpolation and
SciPy pair-distance/histogram calculation, was compared with the FFT pipeline
on 18 archived cases across both cohorts, all betas and ordinary/difficult
members. Maximum prediction difference is 9.77e-15 m/s; MSE-term difference is
1.43e-14 (m/s)^2; sparse variogram/cross-term difference is 4.24e-12 (m/s)^2.
The exact internal mean-square, centred-variance and increment identities also
close to numerical precision. Maximum field/component total-MSE difference
using separately inverted point truth instead of sampled grid truth is
0.000962 (m/s)^2; it does not explain the major error tails.

Data-only weighted design condition numbers are about 16.8 for the refined
basis and 7.5 for the original basis. These describe local linear design
conditioning; they do not establish unique response shape under correlated
errors or resolve lower-bound gains. Figure layouts were inspected visually.

## Figures and reproduction

- [Spatial amplitude responses](../figs/lk_joint_response.pdf)
  ([PNG](../figs/lk_joint_response.png), [caption](../figs/lk_joint_response_caption.txt)).
- [Signed error budgets](../figs/lk_joint_error_budget.pdf)
  ([PNG](../figs/lk_joint_error_budget.png), [caption](../figs/lk_joint_error_budget_caption.txt)).
- [Spatial decomposition](../figs/lk_joint_structure.pdf)
  ([PNG](../figs/lk_joint_structure.png), [caption](../figs/lk_joint_structure_caption.txt)).
- [Residual densities](../figs/lk_joint_residual_density.pdf)
  ([PNG](../figs/lk_joint_residual_density.png), [caption](../figs/lk_joint_residual_density_caption.txt)).

All figures are greyscale PDF and 400-dpi PNG with captions and provenance.
Implementation: [joint study module](../src/psteps_advect/joint_response.py),
[runner](../scripts/analyse_joint_response.py),
[tests](../tests/test_joint_response.py).

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/analyse_joint_response.py \
  --archive ~/data/alan/psteps_advect_data/runs/paper/lk_response/joint_response_v2
```

Use a new path for another run; the runner refuses an existing archive. The
[run archive](../../../data/alan/psteps_advect_data/runs/paper/lk_response/joint_response_v2/)
contains the specification, original input inventory, representation controls,
flat matched-support bank, development baseline, model freeze, all CV scores,
per-model/per-field evaluation, block bootstrap, context and density diagnostics,
source snapshots and completion status. Original source payloads and database
collections are unchanged.
