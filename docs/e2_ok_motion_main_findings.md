# Advection-only Gaussian-response analysis with OK-based motion moments

29 November 2026. All experiment times are UTC.

This analysis revises E2 to target plausible observed Matérn/ordinary-kriging
motion grids. The previous sparse-LK-amplitude experiment remains historical
evidence in `e2_centred_main_v1`; the new archive is `e2_ok_main_v1` under
`/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/`.
The [motion revision](e2_ok_motion_revision.md) records the agreed design and
observed quartiles. It is frozen alongside the original protocol in each new
archive.

## Revised experiment

The motion settings are based on simple per-field means and population SDs of
23,112 available OK fields across all 107 storms, with equal field weights;
22 missing records remain excluded rather than becoming zero motion.
Rounded component mean U/V is (-0.1, 1.7) m/s. Equal U/V component SDs are
0.7, 1.1 and 1.9 m/s, representing the observed lower quartile, median and upper
quartile approximately. These are representative settings, not joint quantiles
or independent measurements of latent motion outside rainfall support.

The main experiment contains 1,728 pairs from 192 independent blocks: 32 blocks
in each of six existing rainfall environments. Three environments are for
development and three for held-out transfer, contributing 864 pairs each.
Each block supplies all nine combinations of beta 2.3/2.7/3.1 and component SD
0.7/1.1/1.9 m/s. Mean and SD are imposed on the prescribed 250-by-250, 1-km
motion grids; finite-interval transport truth is never renormalized.

All other choices follow the preceding main E2 experiment: independent rain
and motion streams, identical seeds and rainfall environments, rainfall-only
integer centring with dry placement fill, 300-s native semi-Lagrangian transport
with NaN inflow, backward LK, direct saved-map interval truth, 10-km endpoint
clearance, and complete four-sigma Gaussian support. Widths are 4/6/8/10/12 km.
Every width comparison uses the same accepted common-support LK locations.
The response model is selected using development data and frozen before
transfer generation. No replacement seeds or support-driven exclusions are used.

## Numerical verification and support

The revised 108-pair pilot passed the unchanged gates: 98 common-support
scorable pairs and 108 Gaussian8-supported pairs. The main full audit passed
all 1,728 payloads, including source/checksum identity, requested grid moments,
independent image reconstruction, direct backward truth, missing masks,
endpoint/support masks, signed error budgets, variograms and exact native LK
repeats. Resume and incompatible-source checks passed. Nineteen focused tests
passed; the native singular-matrix warning in an outlier-control case is
retained in the logs.

| Environment | Split | Common-support pairs | Gaussian8-only pairs |
| --- | --- | ---: | ---: |
| 0 | Development | 253/288 | 288/288 |
| 1 | Transfer | 262/288 | 287/288 |
| 2 | Development | 285/288 | 288/288 |
| 3 | Transfer | 244/288 | 274/288 |
| 4 | Development | 279/288 | 288/288 |
| 5 | Transfer | 288/288 | 288/288 |

Common-support totals are 817/864 development and 794/864 transfer.
Gaussian8-only totals are 864/864 and 849/864. The latter do not replace
common-support counts in width comparisons.

An independent comparison checks one matched pair per block against the
preceding E2 archive. All 192 raw/centred rainfall fields and seed identities
match exactly; normalized prescribed-motion patterns differ by at most
1.78e-15. LK settings, transport, centring, filters and boundary rules match.
An independent calculation of centred XX/XY/YY field moments reproduces all
ten ordinary-loss unit/free-gain development CV models, with maximum CV-MSE
difference 1.94e-16 (m/s) squared.

## Development width selection

Four-fold CV, grouping paired blocks by index modulo four, again selects
8 km with ordinary loss and fitted non-DC gain 0.982863. The fitted model's
CV MSE is 0.114553 (m/s) squared. Unit gain gives 0.114799, a small increase.
The gain preserves the DC component; no separate field standardization is used
to improve physical prediction loss.

| Gaussian standard deviation, km | Unit-gain CV MSE, (m/s) squared |
| --- | ---: |
| 4 | 0.182165 |
| 6 | 0.133069 |
| 8 | 0.114799 |
| 10 | 0.116466 |
| 12 | 0.130578 |

The 8-km and 10-km candidates are close. Selection of 8 km alone should not be
described as uniquely identifying a physical kernel. Numerical MSEs from the
old and revised experiments also average different amplitude designs and
should not be compared as an isolated causal effect of changing the SD.

## Held-out response and spatial support

Gaussian8 gives the lowest unit-gain mean prediction loss among the five
widths in all 27 held-out environment/beta/SD conditions. Every condition has
at least 27/32 supported members for vector scoring. All 27 improve on identity
with a positive paired bootstrap lower bound and pass the declared vector-loss
adequacy margin relative to the frozen development-calibrated response.

For the adequacy contrast, subtract calibrated-model MSE from unit-gain
Gaussian8 MSE separately for each component, divide by that component's
full-grid interval-truth variance, then average the two components equally.
The largest condition-specific 95% block-bootstrap upper bound is 0.000694,
below the predeclared 0.05 engineering margin. All 27 contrast intervals include
zero. No beta dependence is resolved in this adequacy contrast. This does not
establish beta-independent absolute LK errors.

In 1,000 paired development block-bootstrap refits, holding the selected loss
and gain policy fixed, width 8 km is selected 925 times and 10 km 75 times.
Width 2.5/50/97.5 percentiles are 8/8/10 km; gain percentiles are
0.9702/0.9837/1.0287. These are discrete-candidate Monte Carlo summaries, not
unique continuous-kernel identification or a new nested-CV loss selection.

Formal spatial comparisons still require at least 30 location pairs in every
fixed 5–100 km bin and at least 24/32 supported members in each bin. Only
environment 5 passes in all nine beta/SD combinations: **9/27** spatial
conditions are supported, and **18/27** remain unresolved through support.
The machine-readable vector outcome is `supported_bounded_adequacy`; the
combined spatial/vector outcome is `unresolved_support_or_precision`.
These distinguish scientific scope, not successful versus failed execution.

Thus the appropriate conclusion remains that Gaussian standard deviation
8 km, with unit gain, is a near-optimal effective sparse-LK forward response
under the tested advection-only, OK-based motion settings. The data do not
establish a universal kernel, complete spatial-residual validation, or
performance under rainfall growth/decay. The new run uses the same seed blocks
as its predecessor and is a paired revision, not an additional independent
replication of that experiment. E5 has not been regenerated here.

## Smoothing distortion and estimation residual

Define distortion as filtered truth minus interval truth, and residual as LK
minus filtered truth. Total LK error is their sum. Retain twice their signed
product in the MSE budget, rather than assuming independence. Equal-component,
equal-member-within-condition, equal-condition transfer averages are:

| Term | Second moment normalized by component truth variance |
| --- | ---: |
| Total LK error | 0.286879 |
| Gaussian8 smoothing distortion | 0.207601 |
| LK estimation residual | 0.073867 |
| Signed cross term | 0.005411 |

The terms obey the signed identity before rounding. They are normalized second
moments, not four independently estimated variance fractions. All untrimmed
tails and residual-dependence diagnostics remain in the archived analysis.

## Figure and suggested manuscript wording

The revised three-panel [PDF](../figs/filter_selection_distortion_ok_motion.pdf)
and [PNG](../figs/filter_selection_distortion_ok_motion.png) use only the new
E2 archive. Panel (a) shows development CV. Panels (b,c) show grid and matched-LK
semivariograms for beta 2.7 and component SD 1.1 m/s in supported transfer
fields. They use unit-gain Gaussian8, non-wrapping filtering/pairs, common
normalization and explicit bin support. The [editable caption](../figs/filter_selection_distortion_ok_motion_caption.txt),
curve CSV and checksum provenance accompany the figure. Previous figures and
the Word draft remain unchanged.

Suggested text:

> We assessed the effective spatial response of Lucas–Kanade tracking using
> synthetic rainfall pairs related by advection alone. Motion-field component
> means and standard deviations were guided by the reconstructed ordinary-kriging
> fields from 107 observed storms. We used mean U/V of (-0.1, 1.7) m/s and
> component standard deviations of 0.7, 1.1 and 1.9 m/s, together with three
> prescribed spectral exponents. Across six rainfall environments, 192 independent
> blocks supplied 1,728 paired conditions. Four-fold development cross-validation
> selected a Gaussian standard deviation of 8 km with a fitted gain of 0.983;
> imposing unit gain increased prediction MSE only slightly, from 0.11455 to
> 0.11480 (m/s) squared. The 8-km unit-gain response also minimized prediction
> loss among the tested widths in all 27 held-out conditions and met the declared
> vector-loss adequacy criterion. These results support its use as a working
> forward response under the tested advection-only conditions. Formal spatial
> comparisons had sufficient support in 9 of the 27 held-out conditions, so the
> result does not establish complete spatial-residual adequacy or unique
> identification of a physical kernel.

## Reproduction and evidence

The source inventory contains copied moment summaries/per-field statistics,
their checksums and calculation source, the rounded motion settings, and the
unchanged rainfall source snapshots. The pilot and main archives contain
frozen original/revised protocols, runtime source snapshots, environment
identity, restartable pair payloads and records, and numerical controls.

Main evidence includes `execution_acceptance.json`, `verification.json`,
`verification_development.json`, `paired_predecessor_verification.json`,
`independent_cv_verification.json`, and `analysis/development_model.json`,
`analysis/per_field_scores.json`, `analysis/summary.json` and
`analysis/calibration_bootstrap.json`. The sibling `e2_ok_main_v1.log` records
execution progress. Six standard analysis figure sets and captions are also
inside `analysis/`.

Use [inventory preparation](../scripts/prepare_e2_ok_inventory.py) with the
[motion configuration](../configs/experiments/e2_ok_motion_v1.json), then the
existing E2 CLI sequence: prepare/run/audit/report the pilot; prepare main;
run/audit development; fit/freeze; run transfer; audit the complete bank;
report. Use new destinations for new scientific runs. Regenerate the paper
figure to a new destination with:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/figure_e2_ok_motion.py \
  --archive /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_ok_main_v1 \
  --output /path/to/new/filter_selection_distortion_ok_motion
```
