# E5 evolution comparison: implementation and pilot

Completed 26 November 2026. All dates and times are UTC.

The agreed [protocol](e5_evolution_protocol.md) is implemented in
[e5_evolution.py](../src/psteps_advect/e5_evolution.py), with
[focused tests](../tests/test_e5_evolution.py) and
[figure renderer](../src/psteps_advect/e5_figures.py).
The completed E2 experiment and its source-frozen archive are unchanged.

## Decisions implemented

Use the existing E2 rainfall parameter sets, centred seed fields and prescribed
motion fields. For every independent member, initialise all slow/median/fast
branches from the same seed rainfall in both AR(2) history slots. Use common
seeded innovations across rates, motion beta and amplitude within that member.

Apply **exactly 12 five-minute updates**, then score fields 12 and 13. This is a
controlled comparison, with accepted remaining large-scale seed coherence; no
24-step check, stationarity/convergence gate or extra burn-in was introduced.
The entire experiment remains on the **250 x 250 km, 1-km grid**, including
innovations, history, motion and burn-in. No larger parent field or crop is used.
Gaussian8/unit gain, LK settings and the 10-km endpoint rule remain fixed.

Each post-burn-in branch forks into a transport-only control and the thirteenth
native evolutionary update. Thus comparisons share the same current rainfall
texture within the branch, even though slow/median/fast branches have evolved
different fields during burn-in. The original E2 image pair is not substituted
for that control.

Evolution calls native `pysteps_param.shared_utils.update_field`, retaining its
AR(2), native semi-Lagrangian cascade advection, normalization, recomposition
and marginal adjustment. Since its API lacks an RNG parameter, the worker
supplies a pre-generated, seeded noise field through a scoped substitution of
the noise factory; it restores the factory after every call. The core repository
is not edited and global NumPy RNG state is not used for this experiment.
Finite normalized-cascade history uses native zero-anomaly boundary padding.
Scored image pairs share the last-step native NaN-inflow/source-availability
mask; no artificial zero motion truth or wrapping is introduced. The protocol
records this distinction and does not claim complete boundary independence.

## Slow, median and fast parameters

The read-only guide uses 23,134 native BOM parameter records, of which 22,802
have finite positive `corl_zero`, from all 107 storms. Take each storm's median,
then the quartiles across storms, giving equal storm weights:

| Rate | Domain-scale correlation time, minutes |
|---|---:|
| Slow | 595.6717 |
| Median | 365.2887 |
| Fast | 218.1945 |

These are qualitative experimental settings, not evolution truth. The original
Lagrangian estimates were retained after the Matérn/OK motion correction. The
source export and storm medians are frozen in `temporal_guide.json`.

The native scale-dependent lag coefficients are recalculated on the actual
250-km, seven-level cascade, with $h_t=0.81$, $\alpha=2.72$ and 300-s cadence.
Do not carry lag arrays or domain-scale times from the older 1,000-km generator.
Each pair record contains prescribed lags, the 13-update field hashes and
realised advected cascade correlations. Because of native nonlinear feedback,
realised correlations need not equal the prescribed AR lags exactly.

## Completed pilot

Archive: `e5_evolution_pilot_v2` under
`/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/`.
The initial `v1` directory is preparation-only, superseded before any field
execution after a parameter-metadata constructor correction.

The pilot reuses the first four E2 main development blocks in environments
0, 2 and 4: **12 independent blocks**, 72 rainfall/motion conditions,
**216 temporal branches** and **432 scored LK pairs**, including transport
controls. These are overlapping main-design blocks, not extra replicates.
All 72 controls and 72 evolving pairs at each rate have at least 20 accepted
Gaussian8-supported vectors. Exact-location intersections have at least 20
vectors in 70/72 slow, 63/72 median and 19/72 fast branches; this substantial
feature-population change must be retained in interpretation.

**39 targeted tests pass.** The pilot audit verifies all 432 payloads, source
identity, unchanged parent seeds/motion/maps, target-domain shape, exactly 12
burn-in updates, scored-image masks, direct truth, signed budgets and immutable
resume. One full 13-update evolution sequence, seeded innovations and fresh LK
extraction are reproduced exactly for each of the three development environments.
Three additional tail-dominating LK extractions also reproduce exactly.

## Pilot scientific findings: typical residual growth and large accepted tails

The median paired increase in equal-component residual MSE grows across the
three rates. But ordinary means are strongly affected by a small number of very
large accepted LK errors, including in the transport-only controls.
All values below are $(\mathrm{m/s})^2$. These display summaries pool 72 paired
conditions at each rate; independent replication remains 12 blocks, not 72.
The machine-readable summary retains per-environment/beta/amplitude results,
four-block bootstrap intervals and paired rate contrasts.

| Rate | Median control residual MSE | Median evolving residual MSE | Median paired increase | Mean paired increase |
|---|---:|---:|---:|---:|
| Slow | 0.7602 | 2.4080 | **0.7673** | 6.3545 |
| Median | 0.8307 | 3.6569 | **1.6923** | -9.4981 |
| Fast | 0.9719 | 10.4566 | **6.6616** | -20.6297 |

The paired increase is positive in 56/72 slow, 53/72 median and 49/72 fast
conditions. Medians are descriptive robust summaries; they do not replace or
trim the declared untrimmed MSE scores. Negative mean contrasts for median/fast
are **not evidence that evolution generally improves tracking**.

For example, a fast transport-only control contains an accepted displacement
of 49.3 pixels while its prescribed interval-map displacement never exceeds
3.61 pixels. A slow evolving case contains an accepted 63.0-pixel displacement
with map truth bounded by 2.49 pixels. Repeating the native extraction gives
exactly the same tracks and rejection masks. These large false matches survive
the fixed native outlier filter; Gaussian-width changes cannot explain the
scale of those errors. No truth-based rejection or LK retuning was introduced.

The baseline residual distribution has therefore changed with the post-burn-in
texture as well as through the final evolution step. The within-branch controls
expose that distinction. All smoothing distortion, estimation residual and
signed cross terms remain separately archived, together with bias, tails,
covariance, spatial structure and exact-location sensitivity. This fixed-width
comparison does not establish that Gaussian8 remains optimal under evolution.

## Status and reproduction

Implementation and the numerical pilot are complete. The subsequent
[192-block main experiment](e5_main_findings.md) is now complete, with 6,912
audited pairs and ordinary/95%-retained normalized second-moment budgets.
The pilot figures and tables below remain the original pilot results.
The pilot exposes tail-dominated ordinary scores. The subsequently agreed
95%-retained analysis appears below and in the main report. No new scientific
gate, convergence check or support threshold is imposed. The earlier E2 results
are not overwritten and the native LK outlier mask is preserved.

Use a new output archive when preparing an experiment:

```bash
python -m psteps_advect.e5_evolution prepare \
  --parent /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e2_centred_main_v1 \
  --output /path/to/new/e5_archive \
  --stage pilot
python -m psteps_advect.e5_evolution run --output /path/to/new/e5_archive --workers 4
python -m psteps_advect.e5_evolution audit --output /path/to/new/e5_archive
python -m psteps_advect.e5_evolution report --output /path/to/new/e5_archive
python -m psteps_advect.e5_figures --output /path/to/new/e5_archive
```

`--stage main` selects all 192 E2 blocks and their six motion conditions, with
3,456 temporal branches and 6,912 scored LK pairs. `--guide` can reuse the frozen
pilot guide without a new database read. Source/configuration changes reject
resume; already completed pair payloads remain immutable.

The pilot archive contains the experiment/source/protocol snapshots, parameter
guide, pair payloads/metadata, verification, per-condition bootstrap summary,
and two PDF/400-dpi PNG figures: ordinary mean residual increase and all field
scores on a logarithmic scale with median lines. The latter exposes the tails
without removing them. Changes are uncommitted.

## Agreed 5% residual censoring and uncensored tail response

A subsequent analysis implements the agreed E5 censoring without rerunning LK
or modifying any original pair payload, acceptance mask, ordinary summary or
figure. Implementation: [e5_censoring.py](../src/psteps_advect/e5_censoring.py),
with [tests](../tests/test_e5_censoring.py). Output is the new immutable
`analysis_censored95_v1` directory within `e5_evolution_pilot_v2`.

Rank accepted Gaussian8-supported vectors by residual Euclidean magnitude within
each field. Remove the top $\lceil N/20\rceil$ vectors, using a shared U/V mask
and stable original track index to resolve ties. Compute MSE on the retained
vectors and derive RMSE from that MSE. Conditions average fields/blocks equally;
rate summaries weight environments and beta/amplitude conditions equally.
The block bootstrap uses paired draws reused across rates and motion conditions
within each environment. Both scored conditions must have sufficient support.
All **432 pilot pairs** retain at least 20 vectors after censoring.

The ordinary scores remain part of the scientific result because increasing
tail severity may itself be an evolution response. No operational egregious-error
identifier is implemented; this rank censoring uses known synthetic residuals.
The effective cutoff, censored mask, excluded counts and error energy are saved.
Signed budgets remain separated on both labelled populations. Original spatial
variograms are unchanged. Full-field MSE/RMSE and censored MSE/RMSE must not be
interchanged without a population label.

| Rate | Ordinary control MSE | Ordinary evolving MSE | 95%-retained control MSE | 95%-retained evolving MSE | 95%-retained control RMSE | 95%-retained evolving RMSE |
|---|---:|---:|---:|---:|---:|---:|
| Slow | 15.5216 | 21.8761 | 1.2864 | 4.1384 | 1.1342 | 2.0343 |
| Median | 25.3857 | 15.8876 | 1.3191 | 1.8993 | 1.1485 | 1.3781 |
| Fast | 50.0335 | 29.4038 | 6.1825 | 5.1510 | 2.4865 | 2.2696 |

MSE units are $(\mathrm{m/s})^2$; RMSE units are m/s. RMSE is the square root
of the aggregated equal-component MSE, not the mean of field-level RMSE.
The cut markedly reduces loss, but central mean scores remain non-monotonic.
Some large-error populations extend beyond the removed 5%, especially in the
transport controls. All three aggregate censored evolved-minus-control MSE
intervals include zero in this four-block-per-environment pilot. Do not force a
monotonic result or interpret the negative fast-rate mean contrast as a general
improvement from evolution.

Uncensored evolving-field vector residuals show a clearer tail response:

| Rate | Median field P95 (m/s) | Median field P99 (m/s) | Median field P99/P50 | Mean field energy fraction removed |
|---|---:|---:|---:|---:|
| Slow | 3.7926 | 6.9838 | 7.6961 | 63.1% |
| Median | 5.1091 | 9.6894 | 9.0666 | 65.7% |
| Fast | 9.9643 | 17.0642 | 12.5298 | 64.4% |

These quantiles are medians of per-field quantiles, not pooled independent
vectors. P99/P50 is calculated within field before taking its median, and
therefore differs from the ratio of the tabulated median quantiles. The increasing
ratio is descriptively consistent with a relatively stronger tail as evolution
accelerates; it is not a fitted tail-index result or an established population
law. The removed energy fraction is not monotonic and fixes neither tail shape
nor egregious-event frequency. Every field has approximately 5% removed by design.

The analysis retains per-field ordinary/censored component scores, paired
condition summaries, block-bootstrap intervals, percentile cutoffs, masks and
uncensored tails. Its independent readback verifies every mask's rank/count,
shared U/V population, component scores, RMSE and removed-energy identity, and
confirms all raw payloads and original ordinary results are unchanged.
**27 targeted tests pass**, including six new censoring tests.

Run after the original audit/report:

```bash
python -m psteps_advect.e5_censoring \
  --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_pilot_v2
```

Use `--name analysis_censored95_v2` for a changed analysis rather than overwriting
an existing frozen result. The new `censoring_and_tails.pdf` / 400-dpi PNG shows
ordinary/censored MSE and RMSE alongside uncensored P95/P99. The identification
of egregious residuals using operationally available predictors remains later work.

## Normalized second-moment budgets, matching E2

Using the [same normalization as E2](e2_main_findings.md), the Gaussian8
smoothing-distortion term is indeed approximately **0.2**: it is **0.209–0.215**
across these E5 pilot populations. It is measured from the current truth and
locations, rather than fixed to E2's transfer-summary value of 0.205849.

For each field and component, divide every budget term by the **same full-grid
interval-truth component variance**. Average U/V equally within field, independent
blocks within condition, and beta/amplitude/environment conditions equally.
Do not normalize by the variance of the censored subset. Both ordinary and
95%-retained populations are shown; each row contains 72 scored fields from
12 independent blocks, not 72 independent replicates. The E5 pilot uses the
three development environments, whereas the E2 reference table summarizes
its transfer environments, so exact numerical equality is not expected.

The normalized second moments satisfy the signed identity:

$$
\frac{\langle e^2\rangle}{\mathrm{Var}(t)}=
\frac{\langle d^2\rangle}{\mathrm{Var}(t)}+
\frac{\langle r^2\rangle}{\mathrm{Var}(t)}+
\frac{2\langle dr\rangle}{\mathrm{Var}(t)}.
$$

Here $d$ is smoothing distortion, $r$ is estimation residual and $e=d+r$.
The identity applies componentwise before averaging. Values are normalized
mean-square errors and can exceed one; they are not variance fractions required
to sum to one. The cross term remains signed.

### Ordinary, uncensored scores

| Evolution | Pair | Total LK error | Smoothing distortion | Estimation residual | Signed cross term |
|---|---|---:|---:|---:|---:|
| Slow | Transport | 3.466386 | 0.211608 | 3.229669 | 0.025110 |
| Slow | Evolving | 6.996240 | 0.211490 | 6.720927 | 0.063823 |
| Median | Transport | 4.516458 | 0.210505 | 4.263789 | 0.042164 |
| Median | Evolving | 3.009216 | 0.212841 | 2.714880 | 0.081494 |
| Fast | Transport | 8.636301 | 0.213738 | 8.380728 | 0.041835 |
| Fast | Evolving | 5.534579 | 0.214641 | 5.222852 | 0.097086 |

### 95%-retained scores

| Evolution | Pair | Total LK error | Smoothing distortion | Estimation residual | Signed cross term |
|---|---|---:|---:|---:|---:|
| Slow | Transport | 0.379103 | 0.210954 | 0.146129 | 0.022021 |
| Slow | Evolving | 1.565342 | 0.211902 | 1.321462 | 0.031977 |
| Median | Transport | 0.432916 | 0.209300 | 0.207096 | 0.016520 |
| Median | Evolving | 0.620085 | 0.213165 | 0.371377 | 0.035543 |
| Fast | Transport | 0.888615 | 0.212787 | 0.663602 | 0.012226 |
| Fast | Evolving | 1.329669 | 0.214598 | 1.054337 | 0.060734 |

The smoothing term remains similar across rates and conditions because the
motion fields and Gaussian8 operator are fixed. Small differences reflect
which feature locations survive tracking and residual censoring. The much larger
changes are in the estimation residual and its signed cross term; censoring
changes the evaluated population without changing the filter or truth.

These tables were independently recomputed from the saved vectors, predictions,
truth grids and retained masks, and checked against the archived physical
budgets. Both field-level and aggregated signed identities close. The export
`analysis_censored95_v1/normalized_second_moments_v1/normalized_second_moments.json`
retains every normalized component term, weighting, source hashes and numerical
checks, together with the calculation source. No simulation or LK rerun is needed.
