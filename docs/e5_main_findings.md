# E5 main experiment: evolution, Gaussian8 budgets and accepted LK tails

Completed 26 November 2026. **All dates and times are UTC.**

The main run confirms a strong evolution response in typical LK residuals and
relative tail breadth. **Gaussian8 smoothing distortion remains near 0.20**,
while the 95%-retained median field residual-to-smoothing ratio increases from
**0.82 to 1.45 to 4.49** across slow, median and fast evolution. Smoothing is
therefore substantial in typical slow-evolution fields and is increasingly
outweighed by residual error at faster evolution.

This interpretation needs a population label: **ordinary and even 95%-retained
ensemble means remain dominated by rare extreme fields**, including transport
controls. Their smoothing contribution is small at all three rates. The agreed
5% within-field rank cut does not make the mean representative of a typical
field. Tail behavior is a scientific outcome relevant to later identification
of egregious LK estimates, rather than a reason to hide the ordinary results.

## Design and execution

The [agreed protocol](e5_evolution_protocol.md) and
[implementation/pilot](e5_implementation_and_pilot.md) define this comparison.
The main run contains **192 independent blocks**, 32 in each of six fixed E2
rainfall environments, all six combinations of motion $\beta=2.3,2.7,3.1$ and fluctuation SD
factors $0.75,1.50$, three
rates and two final-step conditions: **3,456 temporal branches and 6,912 LK
image pairs**. Pilot blocks overlap this allocation and are not extra replicates.
The experiment reuses the original centred seed rainfall and motion, not newly
selected cases. All 36 outcomes within each block have the same initial rainfall
and the same 13 seeded innovations. There were no seed replacements.

Rainfall, innovations, history and motion remain on the **250 x 250 km, 1-km
domain**. Both AR(2) history slots start from the same rainfall seed. Apply exactly
12 five-minute native updates and score transition 12 to 13. Each branch's field
12 is forked into native transport alone and a native thirteenth evolutionary
update. These are texture-matched within-branch controls. Branches at different
rates have different post-burn-in textures and feature populations.

Use native `pysteps_param` evolution and semi-Lagrangian transport, backward
LK with unchanged parameters, direct saved destination-to-source interval truth,
NaN final-image inflow and the 10-km endpoint rule. Native finite cascade history
uses zero-anomaly padding. No transport wrapping or larger parent domain is used.
The finite burn-in deliberately retains some large-scale seed coherence and
does not establish stationarity or complete boundary independence.

The unit-gain forward model stays at $\sigma=8$ km. No width, gain or LK
parameter was fitted to these E5 outcomes. The domain-scale correlation-time
guide is 595.6717, 365.2887 and
218.1945 minutes for slow/median/fast. These are qualitative,
equal-storm BOM quartiles, not measured evolution truth. Native cascade lags
were recalculated for the actual 250-km domain.

## Scoring and support

Ordinary scores use accepted, finite Gaussian8-specific locations. Censored
scores exclude the largest $\lceil N/20\rceil$ Gaussian8 vector-residual norms
within each field, with one shared U/V mask and stable track-order ties. At least
20 vectors must remain. This retrospective synthetic-truth diagnostic does not
identify egregious LK estimates operationally and does not change LK acceptance.
Original spatial variograms are retained without implicit censoring.

All **6,912 ordinary and 6,912 censored scores are scorable**. The minimum
Gaussian8-eligible count is 33; at least 31 remain after censoring. Each
rate/condition row below contains 1,152 fields from 192 independent blocks,
not 1,152 independent replicates. No seed or outcome was discarded.

Exact-location intersections between evolving and own-control tracks have at
least 20 locations in **1,143/1,152 slow**, **908/1,152 median** and
**167/1,152 fast** branches. This strong loss is a material limit on comparisons
holding feature location fixed. The primary scores include the actual LK
feature population at each rate; they do not isolate an additive noise effect
at unchanged locations.

Average U/V equally within a field, independent blocks within each condition,
and the 36 environment/beta/amplitude conditions equally. RMSE is the square
root of that averaged MSE. Physical evolved-minus-control summaries below use
paired supported blocks. Intervals are 95% block-bootstrap intervals from 1,000
draws, reusing each environment's draws across rates, beta and amplitude. They
are conditional on these six fixed environments, not uncertainty for a storm
population. Normalized tables use each row's supported fields, whose counts are
shown; their denominators do not change with censoring.

## Physical estimation-residual scores

The residual is the accepted LK estimate minus the fixed Gaussian8 prediction.
All MSE and difference columns are in $(\mathrm{m/s})^2$; RMSE is in m/s.

### Ordinary

| Rate | Control MSE | Evolving MSE | Paired change [95% interval] | Control RMSE | Evolving RMSE |
|---|---:|---:|---:|---:|---:|
| Slow | 58.9729 | 73.0314 | 14.0585 [-4.5492, 38.2815] | 7.6794 | 8.5458 |
| Median | 100.1832 | 83.6135 | -16.5697 [-50.5440, 25.4189] | 10.0092 | 9.1440 |
| Fast | 148.7366 | 95.4069 | -53.3296 [-132.5118, 5.8294] | 12.1958 | 9.7676 |

### 95% retained

| Rate | Control MSE | Evolving MSE | Paired change [95% interval] | Control RMSE | Evolving RMSE |
|---|---:|---:|---:|---:|---:|
| Slow | 9.3707 | 19.1987 | 9.8279 [2.5618, 19.0708] | 3.0612 | 4.3816 |
| Median | 21.3989 | 21.6220 | 0.2232 [-16.2112, 16.8988] | 4.6259 | 4.6499 |
| Fast | 51.9397 | 33.3337 | -18.6061 [-71.8483, 18.5952] | 7.2069 | 5.7735 |

These are ensemble means, which are sensitive to rare extreme fields. They
must be read alongside the uncensored tails and field-score distributions,
including each branch's own transport control. A negative ordinary paired mean
change does not establish that evolution improves tracking.

[Ordinary and censored scores with uncensored tail figure](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_censored95_v1/censoring_and_tails.pdf).

## Normalization and exact budget

At an accepted feature location, let $t$ denote interval truth, $p$ the Gaussian8
prediction and $y$ the LK estimate. These quantities refer to the same location;
they are recalculated for each pair's actual detected and surviving features.

The smoothing distortion is:

$$
d=p-t.
$$

The estimation residual is:

$$
r=y-p.
$$

The total error is:

$$
e=y-t=d+r.
$$

For each field and component, $V$ is the variance of the full valid interval-truth
grid, including locations without LK features. Use this same $V$ for every term
and for ordinary and censored scores. The signed identity is:

$$
\frac{\langle e^2\rangle}{V}=
\frac{\langle d^2\rangle}{V}+
\frac{\langle r^2\rangle}{V}+
\frac{2\langle dr\rangle}{V}.
$$

Apply this identity componentwise before averaging. These are normalized second
moments, not fractions required to sum to one; they can exceed one. The cross
term includes bias contributions and remains signed. The smoothing term is
measured, not imposed at 0.2. Small differences between rows reflect location
and censoring changes with the same motion field and Gaussian8 operator.

### Ordinary

| Rate | Pair | Total error | Smoothing | Residual | Signed cross | Fields |
|---|---|---:|---:|---:|---:|---:|
| Slow | Transport | 10.475454 | 0.203110 | 10.259213 | 0.013131 | 1152 |
| Slow | Evolving | 16.502578 | 0.202798 | 16.271681 | 0.028098 | 1152 |
| Median | Transport | 17.503379 | 0.204273 | 17.291194 | 0.007912 | 1152 |
| Median | Evolving | 17.175266 | 0.203367 | 16.948552 | 0.023347 | 1152 |
| Fast | Transport | 24.228280 | 0.205605 | 24.004455 | 0.018220 | 1152 |
| Fast | Evolving | 18.027302 | 0.203235 | 17.785905 | 0.038162 | 1152 |

### 95% retained

| Rate | Pair | Total error | Smoothing | Residual | Signed cross | Fields |
|---|---|---:|---:|---:|---:|---:|
| Slow | Transport | 1.463342 | 0.202406 | 1.245953 | 0.014984 | 1152 |
| Slow | Evolving | 4.473482 | 0.202243 | 4.246589 | 0.024651 | 1152 |
| Median | Transport | 3.374010 | 0.203421 | 3.153599 | 0.016990 | 1152 |
| Median | Evolving | 4.806512 | 0.203041 | 4.573293 | 0.030178 | 1152 |
| Fast | Transport | 6.976038 | 0.204772 | 6.750928 | 0.020339 | 1152 |
| Fast | Evolving | 5.836110 | 0.203405 | 5.591781 | 0.040924 | 1152 |

[Normalized second-moment budget figure](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_censored95_v1/normalized_second_moments_v1/normalized_second_moments.pdf).

### How much of the budget is smoothing?

For evolving fields, smoothing is **1.23%, 1.18%, 1.13%** of the ordinary mean
total second moment, and **4.52%, 4.22%, 3.49%** of the 95%-retained mean total,
for slow/median/fast respectively. These are ratios of the aggregated terms,
not means of per-field fractions. The value 0.20 is relative to latent-motion
variance; it does not mean 20% of the total LK error.

The typical retained field tells a different and complementary story:

| Evolution | Median field residual/smoothing second moment | Fields with smoothing larger than residual | Median field residual MSE, $(\mathrm{m/s})^2$ |
|---|---:|---:|---:|
| Slow | 0.8203 | 59.55% | 0.8007 |
| Median | 1.4474 | 35.76% | 1.3127 |
| Fast | 4.4917 | 8.68% | 3.9537 |

Calculate the ratio within each field from its equally weighted, normalized
U/V moments, then take the median. These distribution summaries are not a
second-moment budget assembled from medians, so no closure is claimed for
median terms. They support the proposed shift from important smoothing at slow
evolution toward residual dominance at fast evolution in typical retained
fields. They do not support smoothing dominance in the ensemble means.

The ordinary evolving median field residual MSE also increases:
**2.2470, 3.8200, 12.0988** $(\mathrm{m/s})^2$. Its own-control medians are
**0.9241, 1.7429, 1.2345**, showing why typical scores and mean scores must both
be retained. The slow retained paired mean increase has a positive bootstrap
interval; median and fast intervals include zero. Neither ordinary nor retained
paired mean increases are monotonic across rates.

The residual is everything left relative to the fixed Gaussian8 prediction,
including tracking failures, changing feature populations and any response
mismatch under evolution. These results do not identify an independent,
additive evolution-noise variance, nor establish Gaussian8 width optimality
under evolving rainfall.

## Uncensored tails as a scientific response

These are medians of per-field vector-residual quantiles, not pooled independent
vectors. Quantiles are in m/s. P99/P50 is first calculated within field, then
its median is taken. Removed energy is the mean fraction of the field's raw
squared vector-residual energy excluded by the agreed rank cut.

| Rate | Pair | P50 | P95 | P99 | P99/P50 | Removed residual energy |
|---|---|---:|---:|---:|---:|---:|
| Slow | Transport | 0.6785 | 1.8723 | 2.9267 | 3.7959 | 58.14% |
| Slow | Evolving | 0.8838 | 3.2992 | 6.0175 | 6.8378 | 61.51% |
| Median | Transport | 0.7260 | 2.1403 | 3.5198 | 4.3377 | 62.60% |
| Median | Evolving | 1.0398 | 4.5531 | 8.6038 | 8.6360 | 63.32% |
| Fast | Transport | 0.7352 | 2.2354 | 3.6110 | 4.6831 | 61.31% |
| Fast | Evolving | 1.5283 | 8.4801 | 16.0429 | 10.7350 | 61.97% |

Evolving P95 increases **3.30 → 4.55 → 8.48 m/s**, P99 increases
**6.02 → 8.60 → 16.04 m/s**, and median within-field P99/P50 increases
**6.84 → 8.64 → 10.74**. Thus absolute magnitude and relative breadth both grow.
These descriptive ratios do not fit a tail index or prove a universal tail law.
Feature populations change with rate, as the intersection counts above show.

The removed energy fraction is approximately **61.5%, 63.3%, 62.0%** in evolving
fields; it is not monotonic. Excluded count fractions are fixed by design, with
median effective fractions **5.26%, 5.29%, 5.35%** because of integer rounding.
They cannot establish a changing frequency of egregious errors.

The gap between retained mean and median field MSE is substantial: **19.20 vs
0.80** for slow evolution and **33.33 vs 3.95** for fast evolution. Severe cases
can contain enough erroneous vectors to affect a score even after the largest
5% are removed. Fixed rank censoring therefore exposes a central population
but does not establish that its mean is free of gross tracking failures.

Three extreme cases were rerun through fresh native LK, reproducing detection,
tracking, outlier masks and Gaussian8 eligibility exactly:

| Pair key | Largest eligible LK displacement, pixels | Largest eligible interval-truth displacement, pixels | Largest vector residual, m/s |
|---|---:|---:|---:|
| `e1_m018_b3.1_a0.75_slow_evolving` | 200.003 | 1.737 | 664.29 |
| `e1_m004_b3.1_a1.50_fast_transport` | 88.870 | 2.518 | 297.46 |
| `e1_m028_b3.1_a1.50_fast_evolving` | 81.536 | 2.595 | 269.88 |

These are accepted tracking failures in this unchanged implementation, not
corrupted saved vectors or smoothing distortion of that magnitude. Their
presence in transport controls also prevents attribution of every extreme to
the final evolution update alone. They motivate the later reliability/censoring
work; no operational rejection rule or advection-magnitude study is added here.

[Relative tails and energy concentration figure](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_censored95_v1/tail_concentration.pdf).

[All ordinary field scores and medians](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/figures/evolution_field_residuals.pdf).

## Verification and provenance

All 6,912 saved pairs passed the numerical audit. A complete 13-update native
sequence and fresh LK extraction were repeated exactly in each of the six
environments. The audit checked seed/motion/map preservation, direct truth,
shared final-image finite masks, 12-step burn-in, signed budgets and immutable
resume behavior. All 27 execution-source snapshots match their frozen hashes.
All 192 blocks passed the common-seed/common-innovation readback.

The normalized-budget export independently read every saved censor mask, ranked
raw vector residuals again, checked counts, uncensored quantiles and removed
energy, recomputed ordinary/censored physical budgets, and compared them with
stored scores. It then checked normalized component and aggregate closure.
The maximum raw-budget discrepancy was 0; the largest normalized component closure discrepancy was 1.36e-12.

The 50 targeted tests passed. The one warning is the existing native LK
singular-matrix warning in the constant-flow control, with no test failure.
Numerical validation is not evidence of width optimality under evolution.
Future work must identify unreliable estimates without knowing synthetic truth;
the fixed 5% rank cut alone is not an operational censoring method.

- [Frozen experiment](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/experiment.json).
- [Numerical audit](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/verification.json).
- [Ordinary results](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/summary.json).
- [Censoring scores and paired intervals](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_censored95_v1/summary.json).
- [Normalized component budgets and independent checks](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_censored95_v1/normalized_second_moments_v1/normalized_second_moments.json).
- [Support, rainfall diagnostics and extreme LK rechecks](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/scientific_diagnostics.json).

The archive preserves source/protocol/guide snapshots, per-pair images and vectors,
all track/outlier/support masks, checksums, update traces and checkpoints. Parent
E2 data and previous pilot results are unchanged. Reproduction uses the
[execution implementation](../src/psteps_advect/e5_evolution.py),
[censoring analysis](../src/psteps_advect/e5_censoring.py) and
[normalized-budget exporter](../src/psteps_advect/e5_second_moments.py).

## Supplement: uncensored log-exceedance curves

The [absolute residual exceedance figure](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/absolute_exceedance.pdf) has
three slow/median/fast curves using **219,640 / 193,180 / 159,619** eligible
vectors. Each rate has 1,152 fields from the same 192 independent blocks.
The quantity is the uncensored Gaussian8 vector residual norm, not raw LK speed.
No 5% rank cut is applied to these curves. Both axes are logarithmic.

Average each field's exceedance probability with equal motion-condition,
block and environment weights. Raw vector pooling would overweight fields with
more features. Pointwise 95% ribbons use 1,000 paired bootstrap draws of the
independent blocks, stratified by the six fixed environments. Solid portions
have exceedances in at least 20 blocks; dashed continuations have weaker support.
This display rule does not establish tail-index precision or simultaneous coverage.

At 10 m/s, exceedance probabilities are **2.02%, 2.77%, 5.93%**, with
exceedances in **159, 168, 187** independent blocks. At approximately 50 m/s,
they are **0.99%, 1.22%, 1.52%**, supported by **117, 103, 100** blocks.
There is ample block support for the main tail, extending to probabilities
around $10^{-3}$ under the stated descriptive support rule; precision weakens
in the farthest tail. The observed vectors are not independent replicates.

The [median-scaled companion](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/median_scaled_exceedance.pdf) divides
residuals by their own field's uncensored median before calculating the same
weighted curves. This distinguishes relative tail shape from error scale.
At approximately five field medians, exceedance is **3.78%, 5.40%, 7.85%**.
At approximately ten medians it is **1.95%, 2.55%, 3.42%**.
However, these curves cross around 20–30 medians: at approximately 50 medians,
exceedance is **0.85%, 1.04%, 0.63%**. Faster evolution broadens the intermediate
tail, but the standardized far tail is not uniformly heavier. Gross accepted
tracking failures also occur at slow evolution. No tail exponent or power law
is inferred, and curves are not selected to force monotonic ordering.

The [curve summary](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/summary.json) preserves probabilities, pointwise
intervals and contributing-block counts. The [independent readback](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/verification.json)
checks probability monotonicity, bootstrap weights, persisted-norm aggregation
and paired contrasts. The supplement preserves the main acceptance and its
frozen report; raw payloads were not rehashed for this plotting step. Extracted
norms were checked against every field's accepted quantiles and component MSE.


## Banked interpretation and follow-up

The [residual-mixture discussion](e5_residual_mixture_followup.md) records the
robust curve separation, the median-scaled crossover, the two-largest-residual
omission check and the possibility of ordinary tracking errors mixed with gross
mismatches. Pooling heterogeneous rainfall/motion conditions is an alternative
explanation. A small conditional diagnostic is proposed and banked; it has not
been run, and no two-component model or classifier is claimed.

For paper use, lead with the [unscaled figure with its revised title](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/paper_figure_v1/absolute_exceedance.pdf),
**Lucas–Kanade residuals under rainfall evolution**, and retain the scaled
companion as a secondary diagnostic. This export changes only the figure title;
the original figure and numerical results are preserved.
