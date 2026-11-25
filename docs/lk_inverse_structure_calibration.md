# Conditional inverse calibration of LK spatial structure

## Accepted discussion and scientific objective

The window-attribution pilot shows that the sparse LK observation process can
strongly suppress short-scale spatial structure and can also produce large
tracking departures. The raw LK variogram therefore cannot directly identify
the underlying motion covariance at scales below approximately 30 km. Spatial
characterisation can proceed by including that observation process in a
controlled forward model.

Alan proposed an inverse calibration analogous to the existing calibrated
stochastic rainfall generator: select the prescribed motion spectral exponent
whose tracked output reproduces plausible observed spatial statistics. The
accepted objective is goodness of fit to the **second-order structure function,
q=2**, rather than matching a fitted output spectral slope alone. The complete
curve contains curvature and scale-transition information discarded by one
exponent. The input exponent is a conditional synthetic-generator parameter;
this exercise does not reconstruct individual motion fields or establish wind
statistics.

Alan also recalled that, in the earlier experiments, temporal evolution at
30 km was a stronger predictor of LK estimation error than the rainfall spatial
parameters. That empirical finding motivates making cadence-scaled temporal
evolution the primary controlled factor here. It has not been independently
re-established for the Sydney population in this stage. The rainfall marginal
and spatial environment initially remain fixed to the selected 29 April Sydney
case. LK parameter optimisation remains out of scope.

## Cadence-scaled evolution: notation and source

The earlier generator and temporal-persistence sweep define the dimensionless
quantity as

$$
\chi_{30}=\frac{\Delta t}{\tau_{30}},\qquad
\tau_{30}=\tau_L\left(\frac{30\;\mathrm{km}}{L}\right)^{h_t},
$$

where $\Delta t$ and both timescales use the same units, $L$ is the synthetic
parent scale, $\tau_L$ is `corl_zero`, and $h_t=0.81$ is the configured temporal
scaling exponent. We use $\tau_{30}$ for the physical timescale referred to in
the discussion as $s_{30}$; the earlier code calls the dimensionless ratio
`x30`, `chi30` or `scaled_cadence_30km`. Larger $\chi_{30}$ means more temporal
evolution between images. A 30-km reference scale in this temporal law does not
impose a spatial motion-spectrum break at 30 km.

The source is the **actually frozen generation manifest**
`experiment9_validation_generation_v1.json` in the classified-advection
worktree, rather than its earlier protocol draft. Its targets come from 208
eligible WRNZ storms. The two files contain slightly different terciles, so
recording the exact source and SHA256 matters.

| Temporal condition | $\chi_{30}$ | $\tau_{30}$ at five-minute cadence | Parent `corl_zero`, minutes |
|---|---:|---:|---:|
| Lower evolution | 0.0645875095 | 77.414 | 1325.419 |
| Middle evolution | 0.1118538482 | 44.701 | 765.334 |
| Upper evolution | 0.1989853445 | 25.127 | 430.210 |

These are **transferred experimental conditions, not Sydney temporal terciles**.
We have not yet estimated the Sydney $\chi_{30}$ distribution. The same observed
Sydney target is compared separately with each condition; the smallest residual
across these conditions is not used to claim an observed temporal timescale.

For each condition, invert the temporal law, generate new cadence-consistent
cascade AR2 coefficients through the existing generator interface, and verify
that the resolved $\chi_{30}$ equals the requested target. Preserve the
synthetic-only `corl_zero` bounds of 60–1500 minutes. Never silently apply the
operational 720-minute ceiling, which would alter the lower and middle
conditions. Observed lag arrays are not reused.

## Implemented forward experiment

The [configuration](../configs/experiments/lk_inverse_q2_chi30_v1.json),
[runner](../scripts/calibrate_lk_structure.py) and
[implementation](../src/psteps_advect/lk_inverse.py) define:

- Input $\beta$: 2.2, 2.4, 2.6, 2.8, 3.0, 3.2 and 3.4, using the positive
  full-plane spectral-density exponent convention.
- Three controlled $\chi_{30}$ conditions and six independent calibration
  members per grid point: **126 calibration trials**.
- Held-out input $\beta$: 2.3, 2.7 and 3.1, with four independent members per
  condition: **36 validation trials**, disjoint from calibration random streams.
- One five-minute pair per independent member, retaining the existing AR2
  generator, 24-step burn-in, 1000-km parent and central 250-km, 1-km Albers grid.
- The operational **31-pixel window and maximum pyramid level 3**, 1000 corners,
  and all other frozen LK settings. Use each trial's own accepted tracks,
  matching the observed accepted-track population; no cross-window intersection,
  declustering or dense interpolation enters the objective.

The same rain and motion seed streams are paired across candidate $\beta$ and
$\chi_{30}$ within a member. Motion Fourier phases are therefore coupled across
candidate exponents. Burn-in responds to prescribed motion and temporal
parameters, so the final initial images and feature locations need not be
identical across candidates; those changes belong to the forward model.
Calibration and validation use separate seed namespaces. Every generated member
is retained, including unsupported or poorly tracked outcomes. No best-of-seed
selection or outcome-dependent redraw is permitted.

The source generation module is frozen from the previous pilot. Its SHA256 is
checked at import. Physical component means and standard deviations remain the
pilot's observed-motion-based inputs. Because those amplitudes themselves
include tracking/evolution contributions, later amplitude sensitivity is still
required; standardising the output does not remove their effect on tracking.
The fields describe apparent rainfall-pattern motion, including growth and
decay, rather than wind velocity.

## Observed target and objective

For this first environment, the observed target is the **selected 29 April
storm**, not the entire-year climatological aggregate. This avoids claiming
that one synthetic rainfall environment represents every storm. Read the
accepted isotropic U/V variograms from the frozen observational cache, multiply
by two, average eligible valid times independently within each component/bin,
and then average the components equally. The exact source cache, LK manifest,
storm ID, times and numerical-file hash are recorded in the configuration.

Within each trial, standardise each accepted component separately using its
mean and population standard deviation (`ddof=0`). Use the existing distance
bins, at least 20 vectors and at least 30 pairs per bin. Average eligible
independent members, then take logarithms. The full calibration requires at
least four of the six members in every fixed objective bin. An unsupported
candidate is not silently removed from the input grid.

Let $M_b(\beta,\chi_{30})$ be the ensemble-mean simulated shared structure
function in bin $b$, and $O_b$ the observed target. Minimise

$$
J(\beta\mid\chi_{30})=\frac{1}{B}\sum_{b\in\mathcal B}
 \left[\log M_b(\beta,\chi_{30})-\log O_b\right]^2,
$$

where $\mathcal B$ contains the existing bins wholly within **5–100 km**.
All bins receive equal weight in this first implementation. Correlation between
bins is not modelled as a likelihood, so $J$ is a discrepancy objective, not a
chi-squared test statistic. There is no free amplitude fit, nugget subtraction
or direct conversion of a measured slope using $\beta=\zeta_2+2$.

The comparison uses each sample's actual bin-averaged increments. It does not
evaluate a continuous power-law approximation at bin centres. Simulated and
observed pair-location distributions can differ because tracking support is
part of the forward model; retained distance weights permit a later sampling
sensitivity check. The curve comparison itself does not remove that difference.

Interpolate the **log forward curves** linearly between adjacent input exponents.
For each bracket, minimise the resulting quadratic objective analytically, then
compare minima from every bracket. This permits a non-monotonic forward
response and avoids a local optimiser selecting just one branch. Extrapolation
outside the simulated grid is prohibited. Report boundary estimates and flat
forward responses explicitly. An optimum at the edge is evidence to review
model support or grid extent, not permission to extrapolate.

## Identifiability and independent recovery

The first question is whether changing $\beta$ produces an appreciable change
in the tracked structure functions relative to between-member variation.
Different input exponents may be practically indistinguishable after LK.
A numerical minimum is not sufficient evidence of identification.

The full analysis retains the entire grid-discrepancy profile for each temporal
condition, and 500 paired-member bootstrap resamples of the forward calibration.
Those resamples preserve common-member coupling across $\beta$. Unsupported
bootstrap resamples are recorded as unavailable, without replacement draws.
Their spread describes **Monte Carlo uncertainty in the calibrated forward
response only**. It excludes observed sampling uncertainty, temporal-model
uncertainty and rainfall/motion-model misspecification, so it must not be
reported as a confidence interval for the true observed exponent.

Independent held-out input exponents and seeds test recovery. Report each
validation-ensemble estimate, signed error, individual-member estimates,
boundary estimates and structure-function discrepancies. Calibration fit on the
observed target is not independent validation. Validation under this generator
also does not establish transfer to different rainfall textures, temporal laws
or physical motion amplitudes.

If multiple $\beta$ values yield similar output curves, retain a compatible
family rather than present one exponent as uniquely recovered. If no candidate
matches the observed curve shape, changing $\beta$ alone has failed the
calibration premise. A richer model or a restricted claim then requires a
separate scientific decision. Do not add parameters merely to improve fit.

## Running, checkpoints and outputs

The full configuration is prepared in
`~/data/alan/psteps_advect_data/runs/lk_inverse/q2_chi30_v1/`.
It specifies **162 synthetic pairs**. Two worker processes are the default;
set numerical-library thread counts explicitly to avoid oversubscription.
No database collections are changed.

```bash
# Run or resume the already prepared full experiment.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/calibrate_lk_structure.py --workers 2
```

Each trial stores the images, prescribed motion grid, detections, tracked
locations/displacements and outlier decisions, accepted-track $S_2$, pair counts,
distance quadrature, sampled transport truth, seeds, resolved AR parameters and
actual $\chi_{30}$. Effective transport displacements invert the numerical
renderer map; nonconverged references are flagged and excluded from the
transport-reference diagnostic, **not** from the LK calibration target.

A checksum-bearing JSON record publishes each NPZ checkpoint. A payload without
its record is regenerated deterministically; a published record with a missing
or changed payload fails. Configuration, relevant source hashes and package
versions define execution identity. Changed code/configuration requires a new
archive. An operating-system lock prevents duplicate coordinators and releases
automatically on interruption; worker processes handle separate trials. Partial job-limited runs explicitly withhold inverse fitting until the
entire configured inventory has completed.

Completed full runs write forward curves, objective profiles, conditional fits,
Monte Carlo resamples, held-out recovery diagnostics and status into the archive.
Greyscale PDF/400-dpi PNG figures, caption and provenance go into the project
figure directory. Full outputs are not presented before the sweep completes.

A separate engineering smoke configuration uses the middle temporal condition,
two endpoint exponents, one calibration member each, and one independent
held-out midpoint member. It exercises generation, extraction, inverse fitting,
validation and output publication. Its figures stay in its own external archive;
**one member per point cannot establish recovery accuracy or identifiability**.
For a fresh smoke archive:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/calibrate_lk_structure.py --archive /tmp/bom-lk-inverse-smoke \
  --configure --smoke --workers 2
```

## Current status

The scientific design and full configuration are recorded and the implementation
is built. **74 repository tests pass**, including exact off-grid recovery for a
known analytic family, non-monotonic and flat forward responses, fixed objective
support, no amplitude fitting/extrapolation, independent validation inventory,
native datetime audit serialization and duplicate-coordinator protection.

The completed three-pair engineering run is archived at
`~/data/alan/psteps_advect_data/runs/lk_inverse/q2_chi30_smoke_v2/`.
All published checksums were verified, the q=2 curves independently recomputed
from saved vectors, the temporal targets checked, and calibration/validation
seed streams confirmed disjoint. Endpoint trials retained 361 and 384 accepted
vectors. The independent held-out input beta=2.8 fitted at the upper boundary,
beta=3.4. This is not successful scientific recovery: one member at each of two
endpoints cannot establish a stable inverse. The outcome is retained, without
redrawing or selecting a better seed, to demonstrate why ensemble calibration
and independent recovery are necessary. An earlier engineering attempt failed
at datetime serialization before any trial publication; its failure record is
retained separately.

The full **162-pair sweep completed on 23 November 2026**. The audit and
scientific findings below supersede the earlier running status. All original
trial payloads, configuration, fitted summaries and execution provenance are
retained; no trial was regenerated or removed during review.


## Full-sweep findings: 23 November 2026

**The inverse is not sufficiently reliable for adoption under this protocol.**
It can reduce discrepancy against the observed curve, but independent off-grid
recovery of the known input exponent is poor. This is a limitation of the
present finite-ensemble experiment and model; it does not establish that latent
spatial inference is mathematically impossible.

### Completion and numerical audit

All **126 calibration and 36 validation trials** completed with supported
objective bins. Every NPZ checksum and job identity was checked against its
publication record. A separate direct index-pair calculation recomputed every
accepted-track structure function, using float64 accumulation and allowing the
rounding difference from native float32 component standardisation. Maximum
absolute S2 difference: 4.88e-07. All specified temporal targets
and paired seeds were verified, and calibration/validation seed namespaces are
disjoint. An independent dense-grid minimisation agrees with the analytic
bracket solutions within 0.000101 in beta and 1e-7 in the objective. The original
scientific-run code was not modified for this audit.

Audit: `review_verification.json`; findings: `review_findings.json`. The new
[review script](../scripts/review_lk_inverse.py) reproduces both and the recovery
figure from the saved trials.

### Observed conditional matches

These numbers describe inputs selected to match the observed 29 April LK
curve. Their scientific interpretation is limited by the failed recovery below.
The Monte Carlo range is the 2.5th–97.5th percentile of forward-calibration
bootstrap estimates, **not a confidence interval for observed latent beta**.

| Temporal condition | chi30 | Best input beta | Log-S2 RMSE | Forward-MC percentile range | Boundary? |
|---|---:|---:|---:|---:|---|
| lower | 0.0646 | 2.200 | 0.112 | 2.200–2.383 | Yes |
| middle | 0.1119 | 2.497 | 0.158 | 2.200–2.800 | No |
| upper | 0.1990 | 2.600 | 0.255 | 2.400–3.175 | No |

The lower-evolution fit is at the minimum permitted beta, and 80% of its forward
bootstrap estimates also reach a calibration boundary. The middle and upper
conditions select different inputs against exactly the same observed target.
There were no unavailable bootstrap resamples. These are three conditional
alternatives; their discrepancies do not estimate Sydney's temporal regime.

See [observed matches and objective profiles](../figs/lk_inverse_q2_chi30.pdf)
and its [caption](../figs/lk_inverse_q2_chi30_caption.txt).

### Independent recovery

Each validation target averages four independent held-out members. Its input
exponent is absent from the seven-point calibration grid, which uses six
calibration members. The recovered values are:

| Prescribed beta | Lower evolution | Middle evolution | Upper evolution |
|---:|---:|---:|---:|
| 2.3 | 2.514 | 3.053 | 3.000 |
| 2.7 | 3.400 | 3.200 | 3.000 |
| 3.1 | 3.400 | 3.200 | 3.000 |

| Temporal condition | Mean signed error | Mean absolute error | RMSE |
|---|---:|---:|---:|
| lower | +0.405 | 0.405 | 0.457 |
| middle | +0.451 | 0.451 | 0.525 |
| upper | +0.300 | 0.367 | 0.443 |

Across the nine condition/input checks, descriptive mean signed error is +0.385,
mean absolute error 0.407, and RMSE 0.476.
The checks share member seeds across beta and temporal conditions and are
correlated; they are not nine independent experiments. Two lower-condition
ensemble fits reach the upper boundary. At upper evolution, all three
prescribed exponents return 3.0. Interior grid-node concentrations are not
numerical boundary flags, but still show weak resolution of input differences
in this particular forward ensemble.

The [recovery figure](../figs/lk_inverse_q2_recovery.pdf) shows ensemble estimates
and individual held-out targets against exact recovery. Its
[caption](../figs/lk_inverse_q2_recovery_caption.txt) states the pairing and
sampling limits. A small observed-curve residual cannot be treated as independent
validation when known-input recovery behaves this way.

### Controls without new generation

The [control script](../scripts/check_lk_inverse_controls.py) reuses the saved
fields and vectors to apply the same inverse protocol to two reference signals:

1. Full-grid prescribed motion, calculated from all grid-point pairs on the
   central 250 km crop. This removes transport, feature sampling and LK.
2. The numerical transport reference at the accepted LK source locations. This
   retains finite-interval transport and conditional sampling, replacing fitted
   LK vectors with the saved reference vectors.

All prescribed arrays were verified identical across temporal conditions for
each stage/beta/member. The repeated full-grid control is therefore the same
reference in every temporal column, not three independent repetitions.

| Signal used for calibration and validation | Lower MAE | Middle MAE | Upper MAE |
|---|---:|---:|---:|
| Full-grid prescribed | 0.216 | 0.216 | 0.216 |
| Sampled transport | 0.201 | 0.183 | 0.073 |
| LK estimates | 0.405 | 0.451 | 0.367 |

Even the full-grid prescribed reference recovers 2.454, 2.918 and 3.377 for
inputs 2.3, 2.7 and 3.1. Thus part of the difficulty already exists before LK:
finite fields, within-crop standardisation, the nonlinear inverse and limited
independent ensembles matter. The present controls do not separate all of those
contributions. Additional LK-related departures remain, but their contribution
cannot be estimated by subtracting the MAEs in the table. The apparently better
sampled-transport result at upper evolution is one paired finite-sample outcome;
it does not demonstrate that stronger evolution improves inference.

See the [truth-control figure](../figs/lk_inverse_q2_truth_controls.pdf) and
[caption](../figs/lk_inverse_q2_truth_controls_caption.txt).
The control archive contains 54 unique prescribed fields, corresponding to the
paired latent random streams across the beta grid and validation inputs.

### Interpretation and next step

The temporal setting changes the forward response and the observed matching
input, consistent with treating cadence-scaled evolution as a primary controlled
factor. This experiment does not compare its importance against varying rainfall
spatial properties, because those properties were fixed. At upper evolution,
large departures from prescribed transport remain after local outlier filtering
and the forward response becomes irregular. Those departures include effects of
rainfall evolution and cannot all be labelled algorithmic error.

Do not adopt the observed fitted betas as calibrated latent estimates, widen the
grid merely to remove boundary flags, or discard unfavourable members to improve
recovery. First stabilise the truth-only recovery baseline with adequate
independent spatial realisations and quantify its sensitivity to crop size and
standardisation. Additional correlated frames are not a substitute for those
independent realisations. Then assess whether the incremental LK response is
stable enough for inverse calibration, retaining temporal conditioning and a
new independent validation set. No additional long simulation was started as
part of this review.

Reproduce the audit and figures from the saved sweep:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/review_lk_inverse.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/check_lk_inverse_controls.py
```

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
