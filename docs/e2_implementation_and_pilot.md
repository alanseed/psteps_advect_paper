> Current status: centring is adopted for the main experiment. The source-frozen centred pilot passes all gates (63/72 common support; 72/72 Gaussian8). All 1,152 main pairs are generated and audited. The main result supports Gaussian8 vector adequacy in all 18 transfer conditions; full spatial support remains limited to six. See [main findings](e2_main_findings.md). Earlier gates and diagnostic-only restrictions below are historical.

# E2 implementation and development-pilot findings

## Supplementary centred-rainfall placement diagnostic

Completed `e2_centred_placement_v1` on all four environment-2 rainfall blocks,
with all six existing beta/amplitude conditions per block: **24 paired cases,
four independent blocks**. The original pilot and its main gate are unchanged.
All times are UTC. Implementation: [e2_placement.py](../src/psteps_advect/e2_placement.py).

The integer shift is fixed from the original wet-area centroid to the centre
of the 250-km domain, without consulting LK results. Placement inflow is **zero
rainfall**, represented as $-0.1$ dBR (numeric zero dBR would mean 1 mm/h).
There is no wrap. Native semi-Lagrangian transport is rerun with unchanged
Eulerian motion fields, $n_{iter}=1$, bilinear interpolation and **NaN transport
inflow**, followed by fresh backward LK detection/tracking/outlier rejection.
The saved backward maps match the original maps exactly; no inversion is used.
Keep the 10-km endpoint rule and Gaussian4/6/8/10/12 complete-kernel support.
Smoothing and residual budgets remain separately recorded for each paired case.

| Rainfall block | Shift $(x,y)$, km | Original common vectors | Shifted common vectors | Wet pixels clipped | Rainfall mass clipped |
|---|---:|---:|---:|---:|---:|
| 0 | $(+60,-63)$ | 1–3 | **59–66** | 755 | 15.8% |
| 1 | $(-8,-40)$ | 43–46 | **68–77** | 381 | 8.2% |
| 2 | $(-12,+8)$ | 8–10 | **18–21** | 224 | 9.2% |
| 3 | $(-10,-24)$ | 32–35 | **34–37** | 770 | 26.5% |

Common-support scorable cases increase from **12/24 to 21/24**. Gaussian8-only
scorable cases increase from **18/24 to 24/24**. The block-0 raining-pixel share
inside actual Gaussian12 truth support rises from **2.5% to 98.8%** for the
representative beta2.7/amplitude0.75 condition. This supports rainfall placement
as an important contributor to the original support limitation.

The shift targets the *original* wet centroid. Cropping peripheral rain means
the retained wet centroid need not land exactly at the domain centre. Realised
raining fractions decrease from approximately 5.2–5.3% to 4.1–4.8%; radial
spectral estimates and rain moments are recomputed and saved. Zero inflow creates
dry area; it does not restore clipped rain. These changes, and the changed
rain/motion co-location, prevent interpreting the result as an isolated causal
effect of boundary distance or as independent Gaussian8 validation. This is a
supplementary diagnostic, not replacement seeds or an expansion of the main matrix.

All 24 payloads pass independent integer-translation and bilinear-rendering
readback checks, preserve the original velocity fields/maps exactly, and satisfy
the existing signed-budget checks. Four independent full LK reruns match all
stored stages exactly. Eight focused tests pass, including no-wrap dry fill and
quantitative clipping tests. Sources and parent payload hashes are frozen.

Archive: `e2_centred_placement_v1`, alongside the earlier pilot archives in the
external E2 run directory. It contains `placement_report.json`, per-pair records
and payloads, `verification.json`, the frozen diagnostic source and parent
protocol, and `rainfall_placement.png` / `rainfall_placement.pdf` showing all four
before/after rainfall fields. Reproduce with:

```bash
python -m psteps_advect.e2_placement \
  --parent /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_backward_buffer10_pilot_v3 \
  --output /path/to/new/diagnostic/archive
```

## Ten-kilometre boundary-buffer revision: completed

The same 72 image pairs and saved backward maps were replayed in
`e2_backward_buffer10_pilot_v3`, preserving both preceding archives. All feature
detection, tracking and outlier decisions were recalculated; no seed was redrawn.
All times are UTC. The Gaussian comparison and calibration widths are now
$4,6,8,10,12$ km, with unchanged complete $4\sigma$ kernel support.

Both backward-tracked endpoints must be at least **10 km** from the respective
image boundary and nearest NaN pixel. Euclidean distances are evaluated at the
fractional endpoint against outermost image pixel centres and NaN pixel centres.
Dry rainfall is valid. This pragmatic buffer replaces the infeasible 126-pixel
pyramid rule; it does not guarantee boundary-independent LK estimates. LK
settings, truth definition, and the signed smoothing/residual budgets are fixed.

| Measure | Result |
|---|---:|
| Pairs / independent blocks | 72 / 12 |
| Detected and tracked features | 7,624 |
| Accepted vectors | 7,455 |
| Accepted endpoint-valid vectors satisfying 10 km | 6,439 |
| Common-support vectors, maximum Gaussian12 | 2,694 |
| Gaussian8-only vectors | 4,155 |
| Common-support scorable pairs (at least 20 vectors) | **54/72** |
| Gaussian8-only scorable pairs | **66/72** |
| Common-support minimum / median / maximum count | 1 / 33.5 / 108 |
| Additional common / Gaussian8 vectors removed by 10 km | **0 / 0** |
| Targeted tests | 32 pass |
| Known-response controls on actual support | 162 pass on 54 geometries |

The buffer removes 1,016 accepted vectors from the raw tracking population, but
removes none from either Gaussian scoring population: complete kernel support
already imposes stronger separation. Thus the buffer adds no independent
boundary-sensitivity contrast on these scoring locations. The increase from
34 to 54 common-support pairs results from retiring Gaussian16, not from the
buffer. Do not interpret changes in common-support residual scores as a kernel
improvement: the evaluation population has changed.

| Development environment | Common-support scorable | Gaussian8-only scorable |
|---|---:|---:|
| 0 | 18/24 | 24/24 |
| 2 | 12/24 | 18/24 |
| 4 | 24/24 | 24/24 |

The audit independently checks every endpoint clearance using brute-force
NaN distances, both enforced masks, image/map preservation, signed budgets,
and direct truth. Six independent native LK repeats agree exactly. Numerical
checks pass; no inversion is used. Environment 2 has only 2/4 common-support
members in each beta/amplitude condition, so the unchanged support-review gate
keeps `accepted_for_main=false`. The empty-interior warning is resolved. No main
or transfer experiment has run, and no calibration or Gaussian8 adequacy claim
is made.

Reproduce with `python -m psteps_advect.e2_backward`, using `prepare` with
`--parent` pointing to `e2_backward_pilot_v2` and `--output` pointing to the new
archive, followed by `run --workers 4`, `audit`, and `report` with that output.

## Earlier pilot revisions (historical)


26 November 2026. All times are UTC. Implements the
[Gaussian8 protocol](e2_gaussian_response_protocol.md), with the agreed positive
motion exponents **2.3, 2.7 and 3.1** as qualitative sensitivity levels.

**Current status:** the source inventory, original forward pilot and revised
72-pair **backward** pilot are complete. The backward pilot passes its numerical
and direct-reference checks. Main execution remains gated by comparison/interior
support decisions; a unique forward-map inverse is no longer required by the
active backward estimand. No transfer pairs have
been generated, no development model has been fitted to E2, and no main
scientific manifest has been frozen. These are numerical/support findings,
not evidence that Gaussian8 passes or fails environmental transfer.

## Implementation

- [`e2_sources.py`](../src/psteps_advect/e2_sources.py): read-only joins to completed
  E1/LK/rainfall/native archive records; coherent six-source selection with frozen
  candidates, distances, raw BSON documents and checksums; physical reference
  means and component SDs.
- [`e2_numerics.py`](../src/psteps_advect/e2_numerics.py): direct 250 × 250 Fourier
  motion; bilinear sampling without edge extrapolation; historical forward-map
  inversion retained for provenance/controls only; finite complete-support Gaussian/circular kernels; exact signed
  MSE and variogram budgets.
- [`e2_experiment.py`](../src/psteps_advect/e2_experiment.py): independent rain/motion
  streams paired across beta/amplitude, native NaN-inflow transport, unchanged
  sparse LK, complete raw-image/truth/track retention, exclusive execution lock,
  immutable condition checkpoints, source-compatible resumption, separate
  development/transfer phases and a main-run acceptance gate.
- [`e2_verification.py`](../src/psteps_advect/e2_verification.py) and
  [`e2_acceptance.py`](../src/psteps_advect/e2_acceptance.py): independent filter,
  transport, support, budget, checkpoint and map-invertibility checks.
- [`e2_analysis.py`](../src/psteps_advect/e2_analysis.py): four-fold block-grouped
  development CV over exact Gaussian widths, unit/free gain and ordinary/Huber
  loss; immutable development model; paired member bootstrap contrasts and beta
  dependence; signed budgets, ordinary dense/sparse variograms, residual
  dependence/context/tails, width profiles and greyscale PDF/400-dpi PNG outputs.
  The selected CV loss and unit/free-gain policy remain fixed in the separate
  development calibration bootstrap; this limitation is explicit in its output.

Analysis routines have numerical unit checks but have not been exercised on a
completed main bank. Full analysis figures and scientific conclusions remain
pending the transport/support decisions below.

The provisional numerical kernel is a normalized discrete Gaussian truncated
at four sigma. Its continuous two-dimensional omitted-mass bound is about
$1.27\times10^{-4}$. It preserves constants on complete support; it never
renormalizes over missing truth. The largest comparison width, 16 km, requires
64 pixels of complete support on every side. All candidates use a common
eligible population, while the wider Gaussian8-only population is retained as
an explicit additional mask.

## Backward revision: completed pilot

The active implementation is
[`e2_backward.py`](../src/psteps_advect/e2_backward.py). It reads the original
72 checked image pairs and saved backward displacement maps, copies those inputs
without alteration, and **recalculates feature detection, tracking and outlier
rejection on [transported image, original image]**. It never reverses or negates
the previous LK vectors. The original pilot remains unchanged.

At each destination location $x_d$, the saved map supplies its earlier source:

$$
x_s=x_d+b(x_d).
$$

Both the reference and the newly measured LK displacements point toward the
earlier image. With 1-km pixels and the positive 300-s interval, the reference is

$$
t(x_d)=\frac{1000}{300}\,b(x_d)\quad\mathrm{m\,s^{-1}}.
$$

No map inversion or sign reversal is used. The map's forward inverse can remain
ambiguous while this destination-to-source reference is single valued. A
position is unavailable if the transported image or its mapped original source
is unavailable. No missing reference is set to zero, and Gaussian filtering
still requires complete valid kernel support. The source input order and signed
units are frozen in the revised manifest. Both raw rainfall images, initial
motion, random-stream identities and beta/amplitude pairing are unchanged.
The nominal beta describes the prescribed initial motion generator; the saved
finite-interval backward field is not re-normalized to force that spectrum.

The revised pilot contains **12 original blocks, not 12 additional independent
blocks**. Its numerical verification passes:

| Quantity | Backward pilot result |
| --- | ---: |
| Image pairs retracked from fresh feature detection | 72 |
| Detected features / successful tracks | 7,624 / 7,624 |
| Accepted vectors / rejected outliers | 7,455 / 169 |
| Detected features on missing pixels | 0 |
| Common-filter-support pairs with ≥20 vectors | **34/72** |
| Gaussian8-specific-support pairs with ≥20 vectors | **66/72** |
| Common-support count minimum / median / maximum | 0 / 18.5 / 66 |
| Gaussian8-only count minimum / median / maximum | 11 / 57 / 141 |
| Independent full-grid reference conversion error | $3.55\times10^{-15}$ m/s |
| Independent repeated LK extraction | All arrays match on six sampled pairs |
| Actual-support Gaussian6/8/10 controls | 102 controls on 34 geometries pass |
| Independent Gaussian convolution error | $3.55\times10^{-15}$ m/s |
| Zero and four signed translation controls | Pass; maximum reverse-LK RMSE 0.0192 pixels |
| All inherited image/motion/map arrays | Exact equality to original pilot |
| Checkpoint resume / incompatible-source rejection | Pass |

The audit reconstructs all transported images independently from the original
images and saved source coordinates, verifies all truth-valid masks and direct
references, checks signed MSE/variogram closure on both support populations,
and repeats six complete LK extractions, including detections and rejection
masks. **31 focused tests pass**, including backward direction, folded-map direct
reference, fresh extraction order and physical units.

| Development environment | Pairs | Common-support scorable | Gaussian8-only scorable |
| --- | ---: | ---: | ---: |
| 0, lower WAR | 24 | 12 | 24 |
| 2, middle WAR | 24 | 10 | 18 |
| 4, upper WAR | 24 | 12 | 24 |

The common and Gaussian8-only populations remain distinct in every checkpoint
and score. Signed budgets are stored separately for each population; their
members/locations are never pooled as independent replications. Median
per-field component residual MSE is 0.2108 / 0.2053 (m/s)$^2$ on common support
and 0.2825 / 0.2103 on Gaussian8-only support. These are pilot descriptive
statistics, not held-out adequacy scores or calibration of a width/gain model.

**Remaining issue:** the broad 16-km Gaussian comparator still restricts common
support severely. The unchanged conservative full-pyramid/window margin remains
126 pixels and therefore leaves no interior on this domain. The report records
`numerical_checks_passed=true`, `truth_reference_checks_passed=true`, but
`accepted_for_main=false` pending those support/boundary decisions. This is no
longer an inverse-solver or map-invertibility gate. The revised main driver
expects an accepted backward pilot before generating the scientific matrix.
Rainfall-target/realization discrepancies from the original generator remain
explicit; no rainfall or motion was regenerated in this revision.

The archived replay is `runs/paper/lk_response/e2_backward_pilot_v2`. Its source,
protocol and input hashes are frozen before extraction. Reproduction commands
for a new output directory are:

```bash
python -m psteps_advect.e2_backward prepare \
  --parent /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_pilot_v1 \
  --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_backward_pilot_v2
python -m psteps_advect.e2_backward run --workers 4 \
  --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_backward_pilot_v2
python -m psteps_advect.e2_backward audit \
  --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_backward_pilot_v2
python -m psteps_advect.e2_backward report \
  --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_backward_pilot_v2
```

The displayed output directory already exists: choose a new version to prepare
a fresh replay; use `run` alone to resume an identical frozen version. Do not
regenerate or overwrite the forward pilot. The following original-pilot sections
are historical evidence, rather than the active backward truth definition.

## Frozen source selection

Source field times differ from the previously listed storm starts. Selection
uses WAR, ordinary wet dBR SD and both signed rainfall spectral slopes, with
the prescribed median/IQR distance and earliest-UTC tie break.

| Environment | Split | WAR stratum | Selected source field, UTC |
| --- | --- | --- | --- |
| 0 | Development | Lower | 2025-09-16T20:05:00Z |
| 1 | Transfer | Lower | 2025-11-15T06:20:00Z |
| 2 | Development | Middle | 2025-12-06T11:00:00Z |
| 3 | Transfer | Middle | 2025-12-10T12:15:00Z |
| 4 | Development | Upper | 2025-10-12T09:20:00Z |
| 5 | Transfer | Upper | 2025-05-17T16:55:00Z |

The coherent credible-global reference is U **1.8294**, V **−0.9493 m/s**.
The equal-storm median accepted-vector SD reference is U **2.3290**, V
**2.1106 m/s**, multiplied by 0.75 or 1.5. These observed amplitudes include LK
response/error and do not estimate latent-motion truth.

The calibrated core rain generator consumes each selected field's unclipped
latent Normal location/scale, WAR and signed two-slope spectrum directly on the
250-km grid, with 15-km spectral break. No temporal parameters are imported.
Generated dBR values at or below zero become the native −0.1 dry value before
tracking. This mapping does not guarantee exact realized WAR or wet moments:
for example, one lower-WAR pilot block targets WAR 0.060432 and realizes
0.043744. All four development-block realizations per environment and spectral
calibration diagnostics are archived; these descriptors are targets rather than
claims of exact environmental reproduction. No calibration-failure seed is
replaced. Source estimates, mapping and realized moments remain distinct.

## Original forward-pilot findings (historical)

The pilot has **12 independent blocks and 72 pairs**, with no rainfall evolution.
All original tracking observations and acceptance masks remain archived.

| Check | Result |
| --- | --- |
| Known Gaussian6/8/10 recovery | 84 controls on 28 actual pilot LK geometries recover the correct widths |
| Separable filtering vs independent 2D FFT convolution | Maximum difference $4.44\times10^{-15}$ m/s |
| Zero/constant transport and NaN inflow | Five controls pass, covering all four edges |
| Signed MSE and explicit-pair variogram identities | Pass; MSE closure maximum $6.60\times10^{-16}$ |
| Checkpoint hashes/resume/incompatible-source rejection | Pass on the frozen pilot implementation |
| Full-grid inverse residual on converged points | Below $10^{-4}$ pixels |
| Unconverged grid points | **133 points in 10 pairs**, all beta 2.3 / SD multiplier 1.5 |
| Renderer maps containing locally folded bilinear cells | **17/72**, maximum 1,740 cells in one map |
| Pairs with ≥20 observations on common comparison support | **28/72** |
| Common-support count minimum / median / maximum | **0 / 17 / 62** |
| Gaussian8-only count minimum / median / maximum | **3 / 49 / 139** |
| Maximum converged interval displacement | **5.1764 pixels** |
| Conservative full-pyramid interior margin | **126 pixels**, leaving no interior |

The nonconvergence is not evidence of missing rainfall or zero motion. A separate
lower-relaxation diagnostic recovers all 133 formerly unconverged roots, without
changing images, motion fields or seeds. It does **not** establish that the
inverse is unique. The recorded pilot truth has not been silently replaced.

The independent map diagnostic evaluates the exact bilinear cell Jacobian at
all four cell corners. In one example, the same source point has three distinct
inverse destinations, all with composition residual below
$1.27\times10^{-10}$ pixels. Thus a tighter inverse residual alone cannot repair
the truth definition. This demonstrates an actual ambiguity somewhere in the
map, not a claim that every retained LK source point is ambiguous.

An exploratory substep check on that example reduces folded-cell counts from
1,740 at one native integration step to 108 at two steps and 38 at four; folds
remain at eight and sixteen steps. Merely increasing the renderer iteration
count is therefore not yet a verified remedy. The input rainfall/motion
realizations and LK parameters were unchanged in this numerical diagnostic.

Support is a separate problem. Common support for all filters is much smaller
than Gaussian8 support because the 16-km comparator needs a 129-pixel footprint.
The conservative LK pyramid/window footprint is also too large to leave an
interior after adding the observed displacement margin. Neither threshold was
lowered to obtain a successful result. No seed was redrawn and no scientific
matrix was extended.

The original review identified the following decisions. Item 1 is now resolved
for the backward estimand by the revision above; support and realized-rainfall
limitations remain explicit.

Original decision list:

1. An unambiguous finite-interval truth/renderer contract, or a verified way to
   identify and mask ambiguous source locations while retaining usable complete
   smoothing support. Keep numerical inversion failure separate from physical
   domain exit and inverse ambiguity.
2. A feasible, explicitly paired support policy for the broad-width comparator
   and a justified boundary diagnostic on the fixed target domain. Do not
   silently substitute Gaussian8-only support for all comparisons.
3. Acceptance of the realized rainfall-property discrepancies, or an explicitly
   specified generation/calibration revision tested on development data only.

These are protocol decisions prompted by the pilot. The agreed beta range,
source environments, amplitudes, fixed LK configuration and separation of
smoothing distortion from residuals remain intact. The existing pilot is banked;
a numerical revision should replay its streams under a new version rather than
create a supposedly independent replacement sample.

## Archives and execution

External archives under `runs/paper/lk_response/`:

- `e2_inventory_v1`: source inventory, all candidate distances and raw source joins.
- `e2_pilot_v1`: frozen execution configuration/source copies, 72 pair NPZ/JSON
  checkpoints, source/track hashes, numerical verification, full condition
  support ledger, solver diagnosis and renderer-map ambiguity evidence.

`pilot_report.json` records `accepted_for_main=false`. Preparing main from this
pilot is explicitly rejected. The completed archive's frozen source identity is
its replay reference; a later acceptance-gate tightening in the working runner
also requires explicit map-review acceptance. A different working source cannot
silently resume the old archive.

The active backward-pilot entrypoints are the `e2_backward` commands above;
they replay the original image bank and recalculate LK. The historical forward
inverse audit must not be used as the acceptance criterion for the direct
backward reference. The current replay is audited through `e2_backward audit`
and summarized through `e2_backward report`.

Main preparation requires explicit acceptance of a backward pilot and matching
source inventory. Development generation must precede the development-model
freeze; transfer generation and scientific scoring follow only afterwards.
At that historical revision the main workflow was unexecuted pending support/boundary review; the centred main run is now completed as documented in the main findings.
No commits or database writes were made by either pilot.
