# E2 centred-rainfall main experiment

This file records the original sparse-LK-amplitude experiment. For the revised
observed-OK-grid motion target and current results, see
[the OK-based E2 analysis](e2_ok_motion_main_findings.md).

Completed 26 November 2026. **All dates and times are UTC.**

The main run supports **Gaussian8 as a near-optimal sparse LK forward response
under the tested advection-only conditions**. Development cross-validation
selects 8 km, and every held-out environment/beta/amplitude condition has its
lowest unit-gain mean loss at 8 km among the five tested widths. Gaussian8 passes
the declared vector-loss adequacy margin in all 18 transfer conditions. This is
a bounded vector-response result; the full spatial conclusion remains limited
by variogram support in two transfer environments.

## Frozen design and execution

The main archive is `e2_centred_main_v1` under
`/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/`.
It contains **1,152 pairs from 192 independent blocks**, with 32 blocks in each
of six fixed rainfall parameter environments. The three development and three
transfer environments each contribute 576 pairs. Each block supplies all six
combinations of motion beta $2.3,2.7,3.1$ and fluctuation SD factors $0.75,1.5$.
Rainfall and motion are generated directly on the $250\times250$ 1-km domain
using independent streams. Pilot, development and transfer seed namespaces are
separate. All planned blocks are retained, including unavailable outcomes.

Rainfall centring is standard preprocessing: an integer shift from its wet-area
centroid toward the domain centre, chosen from rainfall alone once per block.
Placement inflow is zero rainfall ($-0.1$ dBR), without wrap. The Eulerian motion
field remains fixed in grid coordinates. Record raw rainfall, placement shift,
clipping, original/retained centroid, and recalculated moments and standard
radial spectra. Across 192 blocks, median clipped rainfall mass is **5.28%**,
with an interquartile range **1.61–12.73%** and maximum **42.85%**; numerical
roundoff at zero is negligible. Retained centroids need not be exactly central
after peripheral rain is clipped. These are deliberate controlled environments,
not unchanged observed rainfall or a storm-population sample.

Transport uses native semi-Lagrangian advection for 300 s, $n_{iter}=1$, bilinear
interpolation, constant map-coordinate mode and **NaN transport inflow**.
Backward LK tracks the transported image to the original image, recalculating
all detection, tracking and outlier decisions with unchanged native parameters.
Saved destination-to-source displacement divided by 300 s supplies direct
interval-velocity truth in m/s, with no sign negation or map inversion.
Both endpoints require 10-km Euclidean clearance from image edges and NaNs.
Gaussian comparisons use $\sigma=4,6,8,10,12$ km, unit gain and complete
$4\sigma$ support without NaN renormalization. Identity and the declared 15-km
circular filter remain fixed controls. No LK setting or support threshold was
lowered, and no seed was replaced.

The centred pilot `e2_centred_pilot_v4` passed all numerical and support gates:
**63/72** common-support pairs and **72/72** Gaussian8-only pairs. It used the
original pilot seed blocks through the actual main implementation. Main
preparation froze this report, inventory, protocol and source identity.
The development bank was generated and audited first; the CV-selected shared
U/V width/gain/loss and context bins were frozen **before transfer generation**.
All 1,152 pairs passed the final readback audit before transfer scoring.

## Support

Vector scores require at least 20 accepted, truth-valid, buffered locations on
identical common support for all fixed filters.

| Environment | Split | Common-support scorable pairs | Gaussian8-only scorable pairs |
|---|---|---:|---:|
| 0 | development | 170/192 | 192/192 |
| 1 | transfer | 172/192 | 191/192 |
| 2 | development | 190/192 | 192/192 |
| 3 | transfer | 161/192 | 182/192 |
| 4 | development | 186/192 | 192/192 |
| 5 | transfer | 192/192 | 192/192 |

Common-support totals are **546/576 development** and **525/576 transfer**.
Gaussian8-only totals are **576/576** and **565/576**, respectively. The width
comparisons, calibration and primary transfer scores use common support;
Gaussian8-only counts must not be substituted for paired-comparison counts.
Complete kernel support already satisfies the 10-km buffer at these scoring
locations, so the buffer provides no independent boundary contrast.

## Width selection and held-out vector results

Four-fold development CV, grouping paired blocks by index modulo four, selects
**8 km**, ordinary loss and non-DC gain **0.983407**, preserving DC. Refitting
uses all supported development fields. The shared model is frozen in
`analysis/development_model.json`; transfer observations do not select it.

| Gaussian sigma (km) | Unit-gain development CV MSE, $(\mathrm{m/s})^2$ |
|---|---:|
| 4 | 0.664823 |
| 6 | 0.476825 |
| 8 | 0.408325 |
| 10 | 0.416757 |
| 12 | 0.473050 |

The selected free-gain model has CV MSE **0.407546**, compared with **0.408325**
for unit-gain Gaussian8. In 1,000 development block-bootstrap refits under the
frozen loss and gain policy, 8 km is selected **963 times**, and 10 km **37 times**.
The 2.5/50/97.5-percentile width values are **8/8/10 km**; gain values are
**0.9711/0.9837/1.0276**. These discrete-width bootstrap summaries do not identify
a unique continuous physical kernel or reselect loss using nested CV.

On held-out transfer fields, 8 km gives the lowest unit-gain condition-mean loss
in **all 18 conditions**. Width profiles are descriptive transfer checks, not
retrospectively chosen replacement models. Define each field's adequacy contrast
as the equal-component average of the Gaussian8-minus-frozen-calibrated MSE,
normalizing each component by its own full-grid interval-truth variance:

$$
D=\frac{1}{2}\sum_{c\in\{U,V\}}\frac{\mathrm{MSE}_{8,c}-\mathrm{MSE}_{\mathrm{cal},c}}{\mathrm{Var}(t_c)}.
$$

All 18 conditions have at least 24/32 supported vector-score members and a
95% block-bootstrap upper bound below the predeclared **0.05** engineering
margin. The largest upper bound is **0.000739** (0.074% in these normalized
units), and all contrast intervals include zero. Gaussian8 also improves on
identity with a resolved positive paired improvement in all 18 conditions.
The margin remains an engineering choice, not a historically calibrated limit.

Paired beta contrasts of $D$, against beta2.7 within the same environment and
amplitude, all include zero. Thus **no beta dependence is resolved in this
adequacy contrast** over beta2.3–3.1. Absolute residual loss does vary with beta,
as shown by the width profiles; this does not imply beta-independent LK errors,
validate a latent beta prior, or generalize beyond this tested range.

## Separate smoothing and residual budgets

At unchanged accepted locations, $t$ is interval truth, $p$ is its Gaussian8
prediction, and $y$ is LK. Define smoothing distortion separately:

$$
d=p-t.
$$

Define the estimation residual:

$$
r=y-p.
$$

The total LK error is:

$$
e=y-t=d+r.
$$

Retain the signed cross term rather than assuming independence:

$$
\langle e^2\rangle=\langle d^2\rangle+\langle r^2\rangle+2\langle dr\rangle.
$$

The following descriptive transfer summary averages within field, U/V equally,
blocks within condition, and the 18 conditions equally. Each component term
uses the same component full-grid truth variance before averaging.

| Term | Normalized second moment |
|---|---:|
| Total LK error | 0.278837 |
| Smoothing distortion | 0.205849 |
| Estimation residual | 0.069548 |
| Signed cross term | 0.003439 |

Residual/truth and residual/prediction dependence, U/V covariance, biases,
directional curves, rainfall/gradient context bins, and untrimmed tails are
retained in per-field scores. Good vector-response performance does **not**
establish independent or white residuals. Exact signed MSE and variogram
identities pass the numerical audit.

## Spatial support and limits

Formal variograms require at least 30 identical location pairs per fixed
5–100 km bin, with at least 24/32 supported members in **every** bin.
Only transfer environment 5 meets this rule in all six conditions: the least
supported bin has 27–28 members. Environments 1 and 3 have only 16–17 members
in their least-supported bins. Therefore **6/18** full spatial comparisons are
supported and **12/18** remain unresolved through support, despite all 18
vector contrasts passing. No bins are borrowed and no extra seeds are drawn.

The machine-readable combined outcome is `unresolved_support_or_precision`,
while its separate `vector_outcome` is `supported_bounded_adequacy`. These refer
to different evidential scopes; execution and numerical acceptance are complete.
The results support retaining Gaussian8 for the tested sparse vector forward
response and width range, with spatial-residual claims bounded by available
support. They do not cover growth/decay, displacement sweeps, other means,
unavailable inflow, dense interpolation error, or storm-population uncertainty.

## Per-condition transfer evidence

$D$ and its intervals use the definition above. The last column reports formal
variogram support; every row passes the vector-loss engineering margin.

| Environment | Beta | SD factor | Supported members | Mean $D$ [95% interval] | Formal curves |
|---|---:|---:|---:|---:|---|
| 1 | 2.3 | 0.75 | 28/32 | -0.000001 [-0.000582, 0.000561] | No |
| 1 | 2.3 | 1.50 | 29/32 | -0.000088 [-0.000681, 0.000443] | No |
| 1 | 2.7 | 0.75 | 29/32 | -0.000057 [-0.000666, 0.000492] | No |
| 1 | 2.7 | 1.50 | 29/32 | -0.000034 [-0.000653, 0.000566] | No |
| 1 | 3.1 | 0.75 | 29/32 | -0.000027 [-0.000619, 0.000576] | No |
| 1 | 3.1 | 1.50 | 28/32 | -0.000037 [-0.000635, 0.000534] | No |
| 3 | 2.3 | 0.75 | 27/32 | 0.000016 [-0.000625, 0.000665] | No |
| 3 | 2.3 | 1.50 | 26/32 | 0.000193 [-0.000322, 0.000739] | No |
| 3 | 2.7 | 0.75 | 27/32 | 0.000085 [-0.000531, 0.000640] | No |
| 3 | 2.7 | 1.50 | 27/32 | -0.000113 [-0.000766, 0.000565] | No |
| 3 | 3.1 | 0.75 | 27/32 | 0.000033 [-0.000514, 0.000551] | No |
| 3 | 3.1 | 1.50 | 27/32 | -0.000109 [-0.000694, 0.000531] | No |
| 5 | 2.3 | 0.75 | 32/32 | 0.000080 [-0.000301, 0.000457] | Yes |
| 5 | 2.3 | 1.50 | 32/32 | 0.000026 [-0.000362, 0.000415] | Yes |
| 5 | 2.7 | 0.75 | 32/32 | 0.000016 [-0.000375, 0.000424] | Yes |
| 5 | 2.7 | 1.50 | 32/32 | -0.000069 [-0.000465, 0.000338] | Yes |
| 5 | 3.1 | 0.75 | 32/32 | -0.000042 [-0.000483, 0.000375] | Yes |
| 5 | 3.1 | 1.50 | 32/32 | -0.000122 [-0.000537, 0.000278] | Yes |

## Reproduction, checks and outputs

Implementation: [experiment runner](../src/psteps_advect/e2_experiment.py),
[centering](../src/psteps_advect/e2_placement.py),
[backward LK/reference](../src/psteps_advect/e2_backward.py),
[audit](../src/psteps_advect/e2_verification.py),
[analysis](../src/psteps_advect/e2_analysis.py).
The [protocol](e2_gaussian_response_protocol.md) is copied and hashed in each
archive; the original pilot and placement diagnostic remain unchanged.

**35 targeted tests pass.** The full 1,152-pair audit checks checksums,
independent integer placement and bilinear transport reconstruction, paired
rainfall, clipping counts, direct backward truth and units, normalization,
endpoint clearance, accepted/support masks, exact signed budgets, and stored
variograms. Six independent full native LK repeats match all stored stages.
Known-filter, zero/constant native transport, missing-support and no-wrap
controls pass. Resume leaves payloads unchanged; incompatible input identity
is rejected. Source and model identities are verified before transfer generation.

The archive contains `execution_acceptance.json`, `verification.json`,
`verification_development.json`, `experiment.json`, the frozen protocol/source
copies, per-pair inputs/outputs and metadata, and `analysis/` with:

- `development_model.json`: immutable CV-selected model and development hashes.
- `per_field_scores.json`: all 1,152 outcomes, including unavailable scores.
- `summary.json`: condition scores, intervals, beta contrasts and support states.
- `calibration_bootstrap.json`: all 1,000 development-only bootstrap refits.
- Six PDF/400-dpi PNG figure sets with captions and source/model provenance:
  held-out width profiles, transfer adequacy, signed error budgets, sparse spatial
  structure, residual dependence and residual tails.

Execution order is enforced: `prepare --stage main --pilot ...`,
`run --split development`, development audit, `e2_analysis fit`,
`run --split transfer`, full audit, then `e2_analysis report`.
Use a new output directory for a new run; frozen source changes reject resume.
No main source or analysis source changed after the experiment was frozen.
All repository changes remain uncommitted.
