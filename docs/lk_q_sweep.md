# Moment-order sweep of sparse LK apparent-motion structure functions

This stage follows the [q=2 scaling assessment](lk_q2_scaling.md). It evaluates
whether observed finite-range scaling is consistent with

$$
S_q(h)=\mathbb{E}|\Delta z(h)|^q\propto h^{\zeta(q)},\qquad
\zeta(q)=qH.
$$

The source is the completed 2025 Sydney fixed-LK archive. These are estimates
of apparent rainfall-pattern motion over five minutes, including effects of
growth, decay and tracking error, not wind velocity or directly observed latent
transport. The [shared isotropic working decision](lk_spatial_structure.md)
is retained; separate U/V estimates and pre-filter vectors provide diagnostics.

## Orders and fixed scaling intervals

Use q=1, 1.5, 2, 2.5, 3, 3.5 and 4. The primary assessment is q=1–3;
q=3.5 and 4 are higher-order sensitivity checks. Increasing q gives rare large
increments more influence, so a dense or very high-order sweep would add
apparent precision without necessarily adding reliable information. This is a
practical range choice, not a theorem guaranteeing moment existence or
accurate sampling through q=3.

The primary separation interval is **30–100 km**, selected in the preceding
q=2 assessment. Endpoint checks use **40–100** and **40–125 km**. Every order
uses these same intervals. No order-specific search for a straight segment
is performed. The intervals span less than a decade and do not establish
unresolved small-scale asymptotics or broad scale invariance.

Power-variation estimators and their interpretation are reviewed by
[Gneiting, Ševčíková and Percival (2012)](https://arxiv.org/pdf/1101.1444).
The present implementation bins irregular spatial pairs directly.

## Calculation and common support

Read stored sparse positions, velocity components and outlier masks from
`BOM_advection`, without rerunning LK or modifying database records. Validate
every source payload checksum and the pair inventory against the original
spatial analysis. Each component/population at each time is scaled by its own
population standard deviation (`ddof=0`). Subtracting the mean cancels in the
pairwise increment. Accepted tracks are primary; all successful pre-filter
tracks are also analysed.

For each time, component, population, q and lag bin, calculate

$$
\hat S_{q,t}(h)=\frac{1}{N_t(h)}\sum_{(i,j)\in B_t(h)}
\left|\frac{\hat U_{i,t}-\hat U_{j,t}}{s_{U,t}}\right|^q.
$$

All q use exactly the same pairs and valid-time eligibility. Zero increments
remain in the average. Each population needs at least 20 vectors, each
component must have positive scale, and each time/bin needs at least 30 pairs.
Bins unsupported at one order are unsupported at all orders. Each eligible
valid time has equal weight within each bin. The shared curve averages U and
V equally, with each retaining its own normalisation. Longer storms contribute
more valid times. No interpolation, declustering, new outlier filtering or
nugget correction is applied.

Every recomputed q=2 component/population/bin is checked against twice the
original per-field variogram, within float32 cache precision. This validates
that the sweep reproduces the preceding sampling population and second-order
calculation. Saved summaries cache moment sums and eligible counts by storm,
component and population, with common geometry weights. No individual raw
velocity payloads are duplicated into the analysis output.

Power-law fits use the same equal-bin log-residual objective and 0.5 km
within-bin pair-distance quadrature as the q=2 analysis. Each q has a separate
amplitude at 30 km and a fitted exponent. The same pair-distance distribution
is used across all q. Exponent numerical bounds are [-1,3], recorded and
checked; they are safeguards rather than a physical scaling assumption.

## Simple-scaling diagnostics and resampling

For each population, component and interval, report:

- Exponents $\zeta(q)$ and ratios $\zeta(q)/q$.
- The q=2 reference $H_2=\zeta(2)/2$, with paired residuals
  $\zeta(q)-qH_2$.
- A descriptive through-origin fit $\zeta(q)=Hq$, using equal q weights,
  separately for the primary and full order ranges.
- A curvature diagnostic $\zeta(q)=Hq+Cq(q-2)$, again separately for q=1–3
  and q=1–4. C=0 corresponds to a line; this polynomial is a diagnostic,
  not an adopted multifractal model.

Use 1,000 whole-storm bootstrap draws with seed 20261127, matching the
preceding q=2 resamples. Each draw recomputes eligible-time ratios, geometry
weights, exponents and the above diagnostics. The same draws are used across
orders, components, populations and intervals; dependence is retained in
residual and curvature intervals. Separate marginal interval overlap is not
used as a test of linearity.

Intervals are pointwise percentile sampling intervals, not simultaneous or
simple-scaling-null envelopes. There is no formal multifractality p-value.
The quadratic coefficient and reference residuals describe deviations over
the stated finite interval and specified estimator.

## Higher-order influence diagnostics

Within each time/bin, record the largest individual pair contribution as a
fraction of the total q-th increment sum, then average these fractions with
the same eligible-time weights. Pairs share vectors and are dependent; this
fraction is a concentration diagnostic, not an effective independent sample
size or a reliability threshold. All-zero increments have zero summed moment
and are assigned zero contribution fraction.

Also record each storm's contribution to the shared S_q averaged equally over
primary lag bins, plus maximum storm fraction and inverse squared-fraction
sum. The latter is an effective concentration count, not a count of independent
observations. Large storms contribute more valid times under the agreed
weighting; these diagnostics distinguish that exposure from order-dependent
concentration rather than changing the scientific weighting after inspection.

## Findings: 23 November 2026

**The observed structure functions have good finite-range power-law fits at
each q, but their exponents are concave in q. Exact simple scaling is not
supported for this pooled estimator, including the primary q=1–3 range.**
The curvature is not confined to the q=3.5–4 sensitivity orders and persists
in both components, in pre-filter tracks and under the fixed endpoint checks.

### Exponents over 30–100 km

| q | Shared exponent $\zeta(q)$ | Pointwise bootstrap interval | $\zeta(q)/q$ | Maximum relative power-law departure |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.3385 | 0.3168–0.3599 | 0.3385 | 0.90% |
| 1.5 | 0.4624 | 0.4330–0.4902 | 0.3082 | 1.28% |
| 2 | 0.5627 | 0.5275–0.5965 | 0.2813 | 1.59% |
| 2.5 | 0.6435 | 0.6031–0.6820 | 0.2574 | 1.79% |
| 3 | 0.7081 | 0.6635–0.7504 | 0.2360 | 1.88% |
| 3.5 | 0.7590 | 0.7106–0.8050 | 0.2169 | 1.86% |
| 4 | 0.7982 | 0.7473–0.8480 | 0.1995 | 1.71% |

Each individual moment's power-law departure remains below 1.9% over the
primary separation interval. Thus the principal departure from simple
scaling is the relationship between orders, rather than failure to obtain a
useful finite-range power law at individual orders.

Under simple scaling, $\zeta(q)/q$ would be constant. Here it decreases from
0.3385 at q=1 to 0.2360 at q=3 and 0.1995 at q=4, compared with the q=2
reference $H_2=0.2813$. These are effective exponents of the specified
standardised apparent-motion estimator over a short observed interval, not
latent Hurst parameters.

### Paired evidence of curvature

Relative to the q=2 reference line, q=1 has exponent residual +0.0572 with
paired bootstrap interval [0.0519, 0.0624]. At q=3 the residual is -0.1359
[-0.1482, -0.1234], and at q=4 it is -0.3271 [-0.3581, -0.2970]. The q=2
residual is identically zero by construction. These intervals retain the
strong dependence across moment orders and should not be replaced by
comparisons of overlapping marginal exponent intervals.

Fitting H freely to the q=1–3 exponents gives H=0.2618 with bootstrap interval
[0.2454, 0.2775]. Residuals still have a systematic bend: +0.0767 at q=1 and
-0.0773 at q=3. Thus the result is not merely a consequence of anchoring the
reference at q=2. The primary curvature coefficient is C=-0.0488, with
bootstrap interval [-0.0531, -0.0443]. Extending to q=4 gives C=-0.0424
[-0.0464, -0.0386]. These are descriptive curvature intervals, not a formal
multifractality test or a calibrated joint simple-scaling-null test.

### Components, endpoints and outlier filtering

Both components have the same broad concave response. Over 30–100 km, U has
exponents 0.3338, 0.5516, 0.6888 and 0.7680 at q=1,2,3,4; V has 0.3432,
0.5732, 0.7263 and 0.8264. The shared spatial working approximation remains
useful, while not erasing component differences.

The shared primary curvature coefficient is -0.0470 [-0.0516, -0.0421] over
40–100 km and -0.0463 [-0.0505, -0.0413] over 40–125 km. The endpoint changes
do not remove the downward bend in $\zeta(q)/q$.

Pre-filter shared exponents over 30–100 km are 0.3493, 0.5913, 0.7627 and
0.8919 at q=1,2,3,4. Their primary curvature coefficient is -0.0450
[-0.0502, -0.0399]. Outlier filtering changes the exponents, especially at
higher orders, but does not create the entire observed curvature. This
comparison cannot separate tracking error from rainfall-pattern evolution or
other nonstationarity.

### Higher-order concentration

The mean largest-pair fraction, averaged over eligible times, components and
primary bins, increases from 1.96% at q=1 to 4.22% at q=2, 7.17% at q=3 and
10.50% at q=4. This supports retaining q=3.5–4 as sensitivity checks and
avoiding extrapolation to still higher orders without further diagnostics.
Pairs share vectors, so these fractions are not independent-sample counts.

The largest single-storm contribution to the shared primary S_q is about
3.9% at q=1 and 4.0% at q=4. The inverse concentration count is about 59–64
storms across the orders. The pooled estimates are therefore not dominated by
one storm under this weighting, although the within-field higher-order
increment contributions become more concentrated. This does not establish
adequate tail sampling or rule out distributed tracking errors.

### Consequence for modelling

Do not describe these pooled observed fields as having demonstrated simple
scaling. Equally, do not adopt a multifractal latent-motion generator solely
from this result. Rainfall growth/decay, mixtures of event structure,
feature-conditioned sampling, correlated LK effects and filtering remain
possible contributors. Marginally near-Normal U/V distributions do not imply
Gaussian joint increments or linear moment exponents.

The shared isotropic Matérn remains the preferred working covariance family;
this sweep does not by itself overturn that decision. A covariance specifies
second-order structure, however, and does not alone prescribe all higher-order
moments. A Gaussian Matérn latent field passed through evolving synthetic
rainfall and the same LK observation process should be evaluated against
these observed structure functions. That comparison can assess whether a
simple latent model produces the measured concavity, before introducing
extra generator complexity. Synthetic configuration remains unchanged.

### Validation

All 59 repository tests passed. Four focused sweep tests cover direct
absolute moments with zero increments, support consistency, q=2 equivalence,
paired linear/curved exponent diagnostics, and recovery of a common H from
exact Gaussian power-law increment moments with nonuniform within-bin geometry.

All 23,112 available payload checksums and the full 23,134-pair inventory
match the preceding spatial analysis. Every eligible q=2 field/bin matches
twice the original cached semivariogram within float32 precision; the largest
absolute discrepancy is $1.51\times10^{-6}$. The q=2 bootstrap exponents also
match the preceding q=2 analysis. Eligible-time counts match the original
variogram for both populations/components. Moment-root monotonicity holds
for every supported storm/population/component/bin. Reported exponent,
reference-residual and curvature intervals reproduce from archived paired
bootstrap draws, and no bootstrap exponent hits the numeric bounds. Source
and analysis snapshots and imported helper sources are archived with hashes.
All three greyscale figure sets were visually inspected. No database records
or synthetic-generator settings were changed.

## Interpretation

A linear $\zeta(q)$ is evidence consistent with simple scaling of this
observed, pooled estimator over the tested interval. It does not establish
Gaussian joint fields, independent U/V, or a latent transport covariance.
Conversely, nonlinearity need not imply intrinsic atmospheric multifractality:
mixtures of event structures, rainfall evolution, feature sampling, spatially
correlated LK errors and filtering can contribute. Fieldwise standardisation
does not remove event-to-event differences in increment distributions.

Higher-order effects must be compared with support and concentration, and with
known-truth synthetic trials. No synthetic-generator parameters are updated
from this sweep.

## Figures and reproduction

- Exponents and simple-scaling ratios: [PDF](../figs/lk_q_scaling.pdf),
  [PNG](../figs/lk_q_scaling.png), [caption](../figs/lk_q_scaling_caption.txt).
- Fixed-interval sensitivity: [PDF](../figs/lk_q_endpoint_sensitivity.pdf),
  [PNG](../figs/lk_q_endpoint_sensitivity.png),
  [caption](../figs/lk_q_endpoint_sensitivity_caption.txt).
- Structure functions and normalised root curves:
  [PDF](../figs/lk_q_structure_functions.pdf),
  [PNG](../figs/lk_q_structure_functions.png),
  [caption](../figs/lk_q_structure_functions_caption.txt).

All figures are greyscale, with minimal in-panel detail, 400-dpi PNG and vector
PDF exports with embedded TrueType fonts. Detailed captions accompany them.

```bash
conda activate bom_cases
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python scripts/analyse_lk_q_sweep.py --analysis-id q_sweep_v1
```

A new calculation needs a fresh analysis ID. Results are saved at
`~/data/alan/psteps_advect_data/runs/lk_q_sweep/q_sweep_v1/`, including source
metadata, per-storm moment summaries, bootstrap exponents and source snapshots.
The [figure provenance](../figs/lk_q_sweep_provenance.json) records result and
renderer hashes. To refit from cached moment summaries without database access:

```bash
python scripts/analyse_lk_q_sweep.py --from-cache \
  ~/data/alan/psteps_advect_data/runs/lk_q_sweep/q_sweep_v1
```

Use `--render-only` instead of `--from-cache` to regenerate figures only.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
