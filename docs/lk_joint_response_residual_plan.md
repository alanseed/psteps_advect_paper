# Joint LK response and residual study

Proposed 24 November 2026. This develops the review point from the
[engineering study](lk_response_engineering.md) before the prospective matrix in
the [response experiment plan](lk_response_experiment_plan.md). Planning only:
no new simulations or scientific filter estimates have been run for this plan.

**Stage A completed:** see the [filter-distortion methods and findings](filter_distortion_stage_a.md).
Known-filter controls are complete. Stage B has subsequently been implemented
and completed: see the [joint response and residual findings](lk_joint_response_stage_b.md),
including the refined-basis controls, nominal forward response, error tails and
validation limits. The [Stage C controlled study](lk_stage_c_findings.md) is also
complete, with Gaussian8/unit gain retained as the candidate and conditional
model assumptions tested. The prospective matrix and field evolution have not started.

## Question and interpretation

First quantify what a spatial filter alone does to known apparent-motion truth.
Then ask how much of LK's behaviour that response explains, and characterise
what remains. The filter is an effective statistical representation of LK,
not an assertion that its image-based algorithm literally convolves velocity.
All quantities describe rainfall apparent motion, not wind velocity.

Distinguish three effects:

1. **Filter distortion:** deliberate removal or redistribution of spatial detail,
   measured exactly when the filter and truth are known.
2. **Filter approximation error:** differences caused by representing that filter
   with a limited set of response bands, boundary treatment or numerical precision.
3. **LK residual:** LK minus the filtered truth. With an estimated effective filter,
   this includes model inadequacy as well as tracking error; it cannot automatically
   be interpreted as independent measurement noise.

The earlier WRNZ value near 0.77 was a ratio of centred LK-minus-point-truth
error variance to latent sill. It was not an independently identified white-noise
nugget. It includes effects we now seek to separate and uses a different truth
convention. Do not assign it directly as a post-filter noise variance for Sydney.

## Exact accounting on matched support

Let $t$ be one component of the known finite-interval motion truth, $H$ a
mean-preserving spatial filter and $S$ sampling at the accepted LK locations.
Let $y$ denote the corresponding accepted LK component. Define

$$
d=S(H-I)t,\qquad r=y-SHt,\qquad e=y-St=d+r.
$$

Here $d$ is filter distortion and $r$ the residual relative to that filter.
Retain physical units, m/s, throughout. Report means and centred variances
separately, together with the exact mean-square identity

$$
\langle e^2\rangle=\langle d^2\rangle+\langle r^2\rangle
                 +2\langle dr\rangle.
$$

Likewise $\operatorname{Var}(e)=\operatorname{Var}(d)+\operatorname{Var}(r)
+2\operatorname{Cov}(d,r)$. The cross term may be negative: residuals may partly
undo attenuation. Do not subtract RMSEs or force a positive percentage allocation.

For identical pairs in a separation bin, define $\gamma_a(h)=
\tfrac12\langle(\Delta a)^2\rangle_h$. Then

$$
\gamma_e(h)=\gamma_d(h)+\gamma_r(h)
                    +\langle\Delta d\,\Delta r\rangle_h.
$$

Also retain $\gamma_y=\gamma_{SHt}+\gamma_r+
\langle\Delta(SHt)\Delta r\rangle_h$. This second identity checks whether
filtered truth plus an independent residual could reproduce the LK variogram.
Compute each identity per field before aggregating; medians of the separate
terms need not add to the median of the total.

## Stage A: isolate filter distortion without LK estimation error

Reuse existing known-truth motion fields and the verified filter implementation.
Start with identity, Gaussian and circular-average responses over a small,
declared width grid spanning the apparent attenuation region near 30 km.
Include the existing known-band control as a representation check. These are
controls, not candidate truths selected to match the observed variogram.

For each component, beta and member:

- Filter the complete periodic 250-km truth grid without variance renormalisation.
  Use finite-interval transport truth, rather than the instantaneous generating
  velocity. Separate DC preservation from preservation of spatial fluctuations.
- Measure original, filtered and difference-field variance; covariance of
  distortion with truth; physical RMSE; and their spectra and q=2 structure
  functions. Where Fourier transfer is defined, check that power uses $|H|^2$
  and distortion power uses $|H-1|^2$ under the same FFT convention.
- Repeat the spatial statistics at the actual archived LK locations. Compare
  full-grid and matched-support results to isolate sampling effects. A filter
  preserving the complete-grid mean need not preserve the sampled mean.
- Apply each analytic filter directly and through the flexible response basis.
  Record representation error separately from the intended distortion. Use
  the established precision and boundary controls as numerical error checks.

Use the existing physical variogram bins, with 5–100 km as the principal
comparison range. Show shorter supported separations diagnostically; do not
claim that a fitted band is resolved merely because it has a nominal wavelength.
For periodic generator spectra use the complete grid; for structure functions
retain ordinary, non-wrapping spatial pairs.

**Deliverable:** a filter-only methods/results section, a representative
truth/filtered/difference map, variance-retention and distortion curves against
filter width, and original/filtered/difference structure functions. This stage
establishes the size and scale dependence of smoothing distortion without
confounding it with LK residuals. It does not identify which filter describes LK.

## Stage B: estimate an effective response, then analyse its residual

Use the existing transport-only archives first. They contain known truth and
actual LK output in one rainfall environment, so this is a bounded development
study rather than evidence of transfer across Sydney storms.

Following the [Stage A interpretation](filter_distortion_stage_a.md), first
report the actual unfiltered LK-minus-truth bias, MSE, distributions and spatial
increments on matched support. This establishes the baseline against which
filter distortion and residual magnitude will be compared. The 16% distortion
example is relative to truth variance and does not establish a fraction of LK
error. Retain ordinary and tail-sensitive summaries so rare tracking failures
do not obscure interpretation of the typical response.

### Response estimation

Use paired truth and LK vectors for the proposed primary response estimator,
with q=2 variogram agreement as a structural diagnostic. This is an explicit
proposed change from the earlier variogram-only objective: engineering controls
showed good variogram agreement could conceal incorrect short-scale gains.
Freeze this choice before scientific fitting; do not change the objective after
viewing held-out performance.

Compare identity, Gaussian, circular-average and the smooth radial-band response.
Before fitting LK, check a refined radial basis including the 250-km wavelength
against the existing known-filter controls. Quantify physical approximation
error across beta and width; retain the original six-band fit as a sensitivity
comparison. Make this representation choice using controls and development
data only, and freeze it before test-cohort evaluation. Direct analytic filter
baselines keep representation error separate from candidate-filter inadequacy.
Fit a shared isotropic U/V response initially, preserving the complete-grid mean
and physical amplitude. Weight supported fields and components equally and
balance beta conditions; do not let vector-rich fields dominate the fit.
Choose regularisation using development member blocks only. Keep paired beta
conditions together in every split. Freeze the response before inspecting the
separate existing test cohort; its earlier use in engineering means it is a
development check, not pristine final scientific validation.

Compare ordinary least squares with a predeclared robust loss using a fixed
development-only selection rule. Retain every operationally accepted vector in
untrimmed evaluation. Robust fitting does not authorise truth-based rejection of
bad tracks or removal of difficult ensemble members. Keep the original LK
acceptance mask and report accepted/rejected counts.

### Residual accounting

For each frozen response, calculate $d$, $r$ and $e$ at identical support. Report:

- Component biases, variances, RMSEs and the signed cross terms; verify the exact
  mean-square and increment identities before plotting aggregated results.
- Residual variograms, distributions and tail frequencies, U/V dependence, and
  correlation with truth, filtered truth and filter distortion. Include binned
  residual relationships with local gradients and available LK quality measures.
- Stability by beta and member, and sensitivity to sparse support. Do not infer
  a regular-grid residual spectrum by FFT of irregular vector locations.
- Both ordinary and robust summaries, retaining full tail contributions to
  squared-error measures. Report whether a small number of members dominates.

Use independent member blocks for bootstrap uncertainty, keeping paired
conditions together. Retain the existing minimum-vector/pair and 24-of-32 member
support gates. The existing test cohort reaches only 23 in some conditions;
those results must remain descriptive, without deleting or redrawing members.

Residual orthogonality on the fitting sample is not evidence of physical
independence: least-squares fitting can impose it. Evaluate dependence and
decomposition on held-out blocks and report filter uncertainty. The allocation
between distortion and residual depends on the response model; the total error
relative to known truth does not.

**Deliverable:** a response comparison, error-budget table, signed scale-dependent
decomposition, residual/tail diagnostics and a statement of which scales the
available data can identify. Failure to separate attenuation from residual
structure is an informative outcome, not a reason to force a filter estimate.

## Stage C: challenge identification before expanding the matrix

Use Stage B residual magnitudes and spatial dependence to design additional
known-filter controls. Include independent and correlated residuals, severe
tail events and a case with residual/truth dependence. Test recovery of known
response gains and uncertainty, not merely reproduction of an output variogram.
Where dependence prevents recovery, report that limitation explicitly.

Freeze controls, loss, supported bands, uncertainty method and transfer criteria
before the prospective multi-environment matrix. That matrix remains the route
to independent scientific validation; existing single-environment archives
cannot establish a universal LK response.

## Outputs and subsequent use

The scientific endpoint is conditional stochastic generation of plausible latent
apparent-motion fields from observations available at the analysis time. It
does not require recovery of the actual high-frequency realization attenuated
by LK. Unresolved structure is represented through a stated prior and calibrated
conditional uncertainty. See the [Stage B preliminary conclusions](lk_joint_response_stage_b.md)
for this clarification and the proposed neighbour-based classification use.

Write new derived products to a separate paper run archive; keep source runs
read-only and record input hashes, splits, configuration and software identity.
Store publication figures as greyscale PDF and 400-dpi PNG in the paper figures
directory, with comprehensive caption and provenance files. Add methods and
findings alongside this plan, including negative or unresolved results.

Stages A, B and C are complete, with results linked above. Review latent-prior
uncertainty, residual covariance and robust treatment before refining the
conditional model or introducing field evolution. No full matrix or nowcast integration
is started by this plan. Later ensemble work must represent conditional latent
motion uncertainty, including residual dependence and temporal behaviour; simply
inverting small filter gains or adding independent missing-power noise is not
justified by a good forward variogram fit.
