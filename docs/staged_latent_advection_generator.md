# Staged latent-advection generator and classifier validation

## Accepted design

Establish a defensible stochastic latent apparent-motion generator in stages.
First generate image pairs by **advection alone**, satisfying the no-growth/
decay part of LK brightness constancy. Then freeze that generator and extend
the experiment to measure classifier performance as rainfall evolution violates
that assumption. Pure transport still tests LK's local-motion approximation,
finite tracking windows, numerical interpolation and feature ambiguity.

This design follows the [generator validation](motion_generator_250_validation.md),
[sampling/error attribution](lk_sampling_attribution.md), and
[earlier inverse calibration](lk_inverse_structure_calibration.md). The latter's
small-ensemble/cropped-domain results are retained as provenance, not adopted.

## Stage 1: transport-only observation calibration

The [implementation](../src/psteps_advect/transport_inverse.py) and
[runner](../scripts/calibrate_transport_motion.py) generate direct 250×250,
1-km periodic Gaussian U/V fields, independently by component, with a shared
power-law spectral exponent. The Fourier amplitude filter is proportional to
$|k|^{-\beta/2}$, followed by affine adjustment to configured component sample
means and standard deviations. There is no quantile mapping or imposed 30-km
spectral break. This stage uses the existing frozen, validated generator.

Generate one fresh calibrated spatial rainfall field on the existing 1000-km
parent, independently of motion. Periodically extend the 250-km motion onto
that parent as a transport halo; its central crop equals the direct draw.
Generate the second image exclusively by the existing semilagrangian advection
operator at five-minute cadence. No AR update, temporal burn-in, innovation,
growth/decay or temporal parameter fitting enters Stage 1. Consequently these
initial images differ from the AR-spun-up fields in the preceding attribution
experiment. The spatial rain-parameter environment remains the selected
29 April Sydney case. Record actual rainfall coverage for every realisation.

Keep operational LK settings fixed, including the 31-pixel window, maximum
pyramid level 3, maximum 1000 corners and existing outlier policy. Retain all
tracked vectors, the outlier mask and successfully inverted finite-interval
transport truth at every tracked location. The calibration population uses the
existing accepted tracks; no truth-based removal or classifier is introduced.
This preserves rejected vectors for subsequent classifier evaluation.

The [transport-reference utility](../src/psteps_advect/transport_reference.py)
first uses the frozen 100-iteration inversion, then permits up to 2000 extra
relaxed updates only at unconverged points. It preserves already-converged
results and requires a 1e-4-pixel residual. Failure is explicit. Store both the
prescribed field and the finite-interval numerical transport truth; the latter
is the reference for tracking errors and avoids approximating displacement by
local prescribed velocity times timestep.

## Target and robust objective

Use the frozen accepted isotropic observational variogram cache for the selected
storm (271 input valid times), rather than claiming that one rainfall setting
represents all 107 storms. For each field, multiply semivariance by two,
standardise each component using its own population variance, average U/V
equally, then take the median eligible field curve within each separation bin.
The simulation uses exactly the same order: component standardisation, component
average, then median independent realisations. Require at least 20 vectors and
30 pairs per field/bin; unsupported values remain missing. No fields are
redrawn or deleted because their tracking is poor.

For simulated median curve $M_b(\beta)$ and observed median $O_b$, minimise

$$
J(\beta)=\frac{1}{B}\sum_{b\in\mathcal B}
 [\log M_b(\beta)-\log O_b]^2,
$$

using fixed bins wholly within 5–100 km. The objective is a curve discrepancy,
not a likelihood or chi-squared test. All bins receive equal weight; correlation
between lag bins does not create extra independent observations. Piecewise
linear interpolation of log forward curves permits an analytic minimum in
every bracket, without a monotonicity assumption or extrapolation. There is no
free amplitude rescaling of the fitted curve and no nugget subtraction.

The median prevents occasional large failures from setting the latent filter.
All failures remain in archived fields/vectors and in reported untrimmed
metrics. Independently check the median physical LK component standard
deviations against the observed population. Observed SD is recovered from the
ratio of cached raw and standardised component semivariances, using the same
eligible fields. A standardised shape match cannot conceal a physical-amplitude
mismatch.

## Frozen inventory and independent validation

The initial scientific grid is beta=2.2,2.4,...,3.4 with 32 calibration members
per grid point: 224 pairs. Off-grid inputs 2.3,2.7,3.1 each have 32 independent
validation members: 96 pairs. Thus there are **320 image pairs**, with 32
independent calibration blocks and 32 independent validation blocks. Within a
stage, random streams are paired across beta; those conditions are not
independent replications. Rain and motion streams are distinct. Each member's
fresh rain draw uses the same seed across beta, independent of motion, so its
initial field is paired across candidate filters.

Use master seed 2026112304 with namespace 0 for calibration and 1 for independent
validation. Namespaces 2 and 3 are reserved for subsequent classifier training
and testing. Do not reuse calibration or validation images as supposedly
independent classifier test cases.

At every fixed objective bin require at least 24 of 32 supported members for
each forward curve and each validation target. Failure withholds a fit rather
than changing the bin set or silently dropping a candidate. Known-input
validation fits the median of each independent off-grid ensemble. Report beta
error, boundary estimates and curve discrepancy. Pair-resample calibration
members across all candidate beta values for 500 bootstrap fits. These are
Monte Carlo ranges for the forward calibration, not confidence intervals for
an observed physical exponent.

The prior observational analysis's frozen held-out storm IDs, excluding the
selected storm, provide additional environmental-transfer discrepancies. These
storms were not used in the fit. They test transfer across rain environments;
they are not an identically conditioned target or an automatic requirement
that this one-environment generator explain the year-long climatology.

## Candidate versus accepted generator

The following working acceptance tolerances are recorded before the scientific
run. They are explicit safeguards, not statistical significance thresholds:

- Scientific ensemble, with an interior optimum and non-flat forward response.
- Observed log-space curve RMSE at most 0.15.
- Independent recovery mean absolute beta error at most 0.10 and maximum
  absolute error at most 0.20.
- Predicted physical component SD between 0.75 and 1.25 times its observed
  counterpart for both U and V. Physical SD is interpolated as an ancillary
  diagnostic; it does not rescale the S2 objective or retune latent amplitude.

Always write a candidate manifest. Write an accepted generator manifest only
when all checks pass. The public `generate_calibrated_motion` function rejects
candidate manifests unless explicitly passed `allow_candidate=True`. A
numerical optimum alone does not permit scientific adoption. A boundary result,
shape mismatch or amplitude mismatch is retained for review; it does not trigger
automatic grid widening or additional free parameters.

Retain all input beta intervals whose interpolated log RMSE lies within 0.05
of the minimum. This is a declared descriptive compatibility tolerance, not a
confidence interval. Preserve disconnected intervals rather than filling their
gaps. The stored minimum/maximum range is only their bounding range. Compatible
filters remain conditional stochastic alternatives for later sensitivity tests,
not uniquely recovered physical spectra.

## Stage 2: controlled violation of brightness constancy

Proceed after reviewing Stage 1 acceptance and freezing the chosen model or
compatible model family, source hashes, physical amplitudes and random-stream
policy. Stage 2 will:

1. Preserve the initial rainfall and latent motion within each paired comparison.
2. Add independently specified growth/decay to the second field, retaining an
   advection-only control at the same cadence.
3. Quantify the realised temporal departure, using cadence-scaled 30-km evolution
   where applicable. Earlier WRNZ targets are controlled conditions, not measured
   Sydney climatology. The evolution renderer and its initial-state consistency
   must be validated before scientific use; AR burn-in is not silently inserted
   into the fresh-field Stage 1 protocol.
4. Freeze the classification model, features, action threshold and truth-based
   error definition from the classified-advection protocol before testing.
   Evaluate detection of large transport-estimation errors, false alarms on
   acceptable vectors, and effects of replacement on the dense motion field.
5. Use independent classifier test seeds and repeat across the compatible latent
   filters, reporting sensitivity rather than tuning the generator to improve
   classifier scores.

Prescribed transport remains known under growth/decay, but there is no unique
material-motion truth for all legitimate apparent pattern changes. Define
transport-error labels explicitly and distinguish their interpretation from
apparent motion induced by growth/decay. These fields concern rainfall motion,
not atmospheric wind velocity. Stage 2 classifier/evolution experiments are a
subsequent deliverable; this development implements Stage 1 and its truth export.

## Execution, provenance and outputs

The [scientific configuration](../configs/experiments/transport_inverse_v1.json)
is copied into a new immutable archive at
`~/data/alan/psteps_advect_data/runs/lk_inverse/transport_only_v1/`.
It includes the observed cache/manifest hashes, exact target times, package
versions and all acceptance tolerances. Snapshot relevant local/native source.
Each payload is published with a checksum and exact job identity. A payload
without its record is regenerated deterministically; a broken published
checkpoint fails. Source/configuration changes require a new archive.

An OS lock prevents duplicate coordinators. Trial failures are collected while
other trials finish; progress and failure identities remain visible. Interrupted
runs reuse verified checkpoints. Partial job-limited runs withhold inverse
analysis until a full invocation verifies the complete inventory.

```bash
# First scientific invocation (configuration already prepared: omit --configure).
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/calibrate_transport_motion.py --workers 4

# Recompute summaries from the complete checksummed archive, without simulation.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/calibrate_transport_motion.py --analyse-only
```

For a new engineering archive, add `--configure --smoke --archive PATH`.
The smoke has two calibration members at each endpoint and two independent
midpoint validation members (six pairs); it cannot pass scientific adoption.
Its figures remain inside its own archive, separate from paper figures.

Scientific figures are greyscale PDF and 400-dpi PNG with captions/provenance:
[observed fit and profile](../figs/transport_inverse_fit.pdf) and
[caption](../figs/transport_inverse_fit_caption.txt), and
[independent recovery](../figs/transport_inverse_recovery.pdf) with its
[caption](../figs/transport_inverse_recovery_caption.txt). Raw data and
all diagnostic records remain outside Git. No database contents are changed.

## Development and first scientific result

The implementation and staged protocol are complete. **93 repository tests
pass**, including robust aggregation without deleting failed fields, fixed-bin
support, disjoint calibration/validation/classifier seed namespaces, candidate
adoption guards, checkpoint corruption, coordinator locking, slow transport
inversion and disconnected compatible filter sets.

The six-pair engineering run completed at
`~/data/alan/psteps_advect_data/runs/lk_inverse/transport_only_smoke_v1/`.
It exercises fresh-field generation, transport truth, extraction, inverse
fitting, validation, checkpoint publication and plotting. It remains a candidate
by construction. Its source/configuration and numerical outputs are retained.

The first scientific **320-pair run also completed**. It provides a negative
adoption result under the declared one-parameter filter family and fixed latent
motion amplitudes:

| Check | Result | Working requirement |
| --- | --- | --- |
| Best input beta | 2.200, lower boundary | Interior optimum |
| Observed log-S2 RMSE | 0.2413 | At most 0.15 |
| Predicted/observed U SD | 0.7462 | 0.75–1.25 |
| Predicted/observed V SD | 0.6225 | 0.75–1.25 |

Independent off-grid recovery was:

| Known input beta | Recovered beta | Signed error |
| --- | --- | --- |
| 2.3 | 2.2000 | −0.1000 |
| 2.7 | 2.4327 | −0.2673 |
| 3.1 | 2.7092 | −0.3908 |

Mean absolute recovery error is 0.2527; the maximum is 0.3908. Both exceed the
working requirements. The near-minimum descriptive beta set is 2.200–2.346,
truncated by the tested lower boundary. All available calibration-bootstrap
fits reach beta=2.2; 100 of 500 bootstrap resamples lack the required fixed-bin
support and remain unavailable, without replacement draws. This is not a
confidence interval or evidence that the underlying physical beta equals 2.2.

Every trial payload is retained, including zero-feature outcomes. Realised
250-km crop WAR ranges from 0.000336 to 0.447824 and accepted vector counts
from 0 to 624. Calibrating the rainfall generator on a 1000-km parent does not
fix the rain fraction in its central 250-km crop. This spread differs from
claiming every draw is an upper-tercile rain field. It affects sampling and
needs consideration when refining the initial-rainfall environment. No
coverage-based rejection or seed redraw was introduced after the results.

A `candidate_generator.json` is exported for explicit experimental use.
**No accepted `calibrated_generator.json` is published.** Stage 2 classifier
validation has not been started with this candidate. The result does not
establish that observation calibration is impossible; it shows that the tested
single-exponent family at fixed physical amplitudes and this rain environment
is insufficiently validated. The next refinement should consider latent
amplitude jointly with spectral shape and control the intended rainfall
population. Simply widening beta to hide a boundary result would not resolve
the independent recovery and physical-spread mismatches.

An independent audit recomputed every scientific trial's own-standardised
accepted-track S2 from explicit saved index pairs, agreeing to a maximum
absolute difference of 1.06e-12. It verified all 320 payload checksums, all
frozen source snapshots, 64 disjoint calibration/validation seed blocks,
bit-identical initial rain across beta within each block, converged transport
references, the public candidate guard, and exact requested moments of an
explicit experimental candidate draw. The smoke resume reused all six payloads
without changing their checksums or modification times.

A full seed/source replay of calibration beta=3.4, member 5 reproduced the
published image, location, velocity, truth, outlier-mask and S2 arrays exactly.

Image and full-grid motion previews are archived as float32, while sparse
physical velocities and sampled transport truth retain float64. Re-extracting
LK from the rounded images is not a bit-exact replay contract: three spot
checks preserved locations and outlier masks, with maximum velocity difference
0.00229 m/s. Exact replay uses the frozen seed/source calculation. This
precision distinction must be respected when building Stage 2 classifier
features; retain the generated original inputs or explicitly freeze input
quantisation before extraction in that runner.

## Subsequent affine inverse correction

The [affine calibration method and findings](affine_inverse_calibration.md)
implement a local correction using the two uncensored recovery anchors and
96 new image pairs. The new ensemble falls just below the declared support gate;
its exploratory results do not show a transferable improvement. The correction
remains diagnostic and no accepted generator is exported. The accompanying
[three-beta variogram figure](../figs/transport_affine_variograms.pdf) shows
simulation medians and 10th–90th percentile spread for transport truth and LK.

## Agreed next direction: forward spatial-filter calibration

The revised [next-experiment proposal](small_scale_motion_power_proposal.md)
first identifies an effective isotropic spatial response without prescribing
its shape, then designs a filter to simulate LK power loss across situations:
filter known numerical transport truth, sample at the actual LK locations,
and compare matched-support physical-unit variograms. Test one shared U/V
response across input spectra, rainfall environments and independent members.
Compare a flexible response with simple spatial-averaging baselines, using
matched-vector, residual and cross-term diagnostics. Small-scale stochastic augmentation and regularised
inverse inference are deferred until the forward response has been evaluated.
The proposal records the remaining choices. [Step 1 engineering](lk_response_engineering.md)
has since completed; no LK response has been adopted and the prospective
multi-environment scientific matrix has not started.

The [concrete response experiment plan](lk_response_experiment_plan.md) sets
out prospective situation sampling and independent transfer tests. A subsequent
application is conditional perturbation of observed advection for ensemble
nowcasts; that requires residual, conditioning and temporal validation beyond
matching the forward variogram.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
