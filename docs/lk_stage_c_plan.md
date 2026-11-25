# Stage C: fixed Gaussian response and conditional-field pilot

Protocol frozen before running, 24 November 2026. Follows the
[Stage B findings](lk_joint_response_stage_b.md) and the decision to use a
Gaussian response with sigma 8 km and unit non-DC gain as the candidate.
Mean motion is preserved separately. Rainfall evolution is deferred until review.

The study is now complete; see the [Stage C findings](lk_stage_c_findings.md).
The archive retains this protocol's original pre-run snapshot.

A separate [latent-beta inference proposal](latent_beta_inference_proposal.md)
addresses estimation and temporal updating of the prior slope after Stage C;
it does not modify this completed protocol.

## Scope

This is an effective-observation-model control study, not another LK simulation.
Use independent new Gaussian latent apparent-motion fields with existing sparse
LK locations, and residual magnitudes/covariance descriptors estimated only from
Stage B cohort 0. The new field streams are independent of those used in earlier
LK experiments. Observation geometry retains its original rainfall selection,
but is decoupled from each new latent realization; transfer to real selection
and rainfall environments is not established by this pilot.

The aim is conditional stochastic generation of plausible fields from available
observations. No recovery of the actual unresolved high-frequency realization
is required. Prescribed latent means and SDs are known for these controls;
estimation of application-time prior parameters is a subsequent problem.

## Frozen design

- 250 x 250 grid at 1 km, periodic covariance/filtering; independent Gaussian U/V
  priors with beta 2.3, 2.7 or 3.1. Means and ensemble SDs use the frozen original
  transport-only configuration. Use analytic ensemble-variance normalization,
  **not** per-realization renormalization, so Gaussian conditioning is exact in
  matched Gaussian controls. No new large-scale power or domain extension.
- 32 independent development and 32 independent test member namespaces, with
  paired beta, width and residual conditions. Use the corresponding archived
  support geometry; keep unsupported cases and do not redraw. Require 20 accepted
  locations for comparisons. All existing locations are integer grid points.
- True Gaussian sigma 6, 8 or 10 km. Response-identification grid 4, 6, 8, 10,
  12 and 16 km, unit gain; corrected circular radius 15 km is sensitivity only.
- Five residual conditions: near-noiseless, independent Gaussian, correlated
  Gaussian, correlated noise contaminated by sampled empirical large-error
  vectors, and a declared Gaussian truth-dependent residual stress control.
- Ordinary residual scales use equal-field component MADs around component
  medians from the fixed 8-km/unit-gain Stage B residual. Fit a positive nugget
  plus Gaussian covariance descriptor to clipped residual increment summaries,
  using development only; clipping is for descriptor estimation, not evaluation.
  Length candidates are 4, 8, 16 and 32 km. Preserve descriptor uncertainty and
  model inadequacy as interpretation limits, not a claim of white noise.
- Empirical contamination uses development residual vectors whose joint
  MAD-standardized magnitude exceeds 6, with equal-field probability and tail
  sampling weights. Preserve joint component values and retain all contaminated
  observations. This is a declared point-contamination control, not a complete
  model of coherent tracking failures.
- Truth-dependence stress uses rho = -0.3 between residual and smoothing
  distortion, with marginal residual variance fixed in expectation. It is a
  declared challenge rather than a parameter estimated from Stage B.
- Add independent numerical observation variance 1e-8 times latent component
  variance in every condition, including the near-noiseless control, and report
  any further covariance factorization repair.

## Response challenge

Fit ordinary and Huber (1 m/s threshold) width-grid scores using new development
controls, balancing eligible fields/components and beta conditions. Report the
selected width and independent-test error for each known true width/residual
condition, with a 128-member-block development bootstrap for selection
frequencies. These diagnostic fits do not change the nominated 8-km candidate.
Truth-dependent residuals can confound filter identification; report that result
rather than forcing recovery. Grid-aligned input widths make this an optimistic
identification control, not a continuous-width accuracy demonstration.

## Conditional pilot

Condition primarily on the fixed 8-km response and beta=2.7 prior. Compare:

1. Fixed candidate with independent residual covariance.
2. Fixed candidate with the fitted correlated residual descriptor.
3. The correlated candidate with a one-pass robust covariance-inflation
   sensitivity: compute joint U/V leave-one-out standardized innovations,
   threshold 4, and inflate observation-noise diagonal variance by inverse
   squared Huber weights. No truth labels enter this computation. This is an
   observation-dependent Gaussian approximation, not a demonstrated exact robust
   posterior or a calibrated operational classifier.
4. A matched linear-Gaussian reference using the generating beta, response and
   Gaussian noise covariance. In the dependent control it includes the known
   combined linear observation operator. Under contamination it remains a
   Gaussian approximation and never uses contamination labels to reject data.

Evaluate the five residual conditions at true sigma 8 km and all beta values.
Add true sigma 6/10 sensitivity at beta=2.7 with correlated residuals. Test cohort
only; no candidate refinement is driven by these outcomes. Fixed and matched
priors explicitly distinguish assumed beta from known-control beta.

Use exact sparse Gaussian conditioning and Matheron conditional simulation for
full fields. At 256 fixed random grid probes, report conditional bias/RMSE,
95% marginal coverage, Gaussian CRPS, joint standardized quadratic discrepancy,
and q=2 structure-function ensemble coverage (32 conditional draws). Probes and
vector pairs are not independent replicates: average within a field and use
member-block uncertainty, preserving beta pairing. Count supporting fields per
bin and retain the 24-of-32 interpretation gate.

Retain dense conditional ensembles for declared member-5 beta=2.7 test examples
in correlated and contaminated conditions; do not select an attractive member
or redraw based on its truth/error. Evaluate all eligible cases, not only plots.
Store untrimmed contamination outcomes and exploratory leave-one-out flag rates;
these are not a substitute for the later independent classifier experiment.

## Outputs and review

Archive configuration, source/input checksums, residual descriptors, new seeds,
per-field checkpoints, control observations, fitted width freeze, conditional
scores, uncertainty, dense examples and numerical verification. Historical
archives and operational acceptance masks remain unchanged. Create greyscale
PDF/400-dpi PNG figures with captions and a methods/findings document.

Review the adequacy of the 8-km Gaussian, sensitivity to residual assumptions,
prior misspecification and contamination before refining the conditional model.
Field evolution and the multi-environment LK matrix are not started here.
