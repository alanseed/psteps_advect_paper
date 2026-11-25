# Second-order scaling of sparse LK apparent rainfall motion

This stage examines the existing empirical variograms directly for power-law
behaviour. It does not infer scaling from a fitted Matérn covariance. It uses
the accepted [shared isotropic working model](lk_spatial_structure.md), with
separate U/V results retained as diagnostics. The quantity is apparent rainfall
motion over five minutes, including pattern evolution and tracking error;
it is not wind velocity.

## Method

For either standardised component,

$$
S_2(h)=\mathbb{E}\{[z(\mathbf{x}+\mathbf{h})-z(\mathbf{x})]^2\}
       =2\gamma(h).
$$

The saved `spatial_structure_v1` archive supplies each time's classical
semivariogram and per-storm distributions of pair separations. No database
read, LK extraction, vector interpolation or higher-order moment calculation
is required. Source metadata, summary and numerical-cache SHA256 hashes are
recorded. The original results are unchanged.

All original support and standardisation rules apply: at least 20 vectors
per time/population, nonconstant component, at least 30 pairs per time/bin;
component-wise population standard deviation (`ddof=0`). Eligible times have
equal weight within each lag bin. Shared S2 averages the U and V curves
with equal component weights. Storms enter the aggregate through their valid
times. The primary population is accepted tracks; pre-filter tracks and
physical-unit S2 are calculated as sensitivity checks.

For each interval, fit the finite-range model

$$
S_2(h)=A(h/30\,\mathrm{km})^{\zeta_2}.
$$

The amplitude is referenced to 30 km for numerical convenience. Fits minimise
equal-bin squared log residuals. Predictions average the power law over the
same within-bin pair-distance distribution as the empirical estimate, using
the archived 0.5 km quadrature. Each component's distribution is normalised
before the equal-component average. Thus broad/nonuniform bins are not treated
as if all pairs occurred exactly at their midpoint.

The explicit exploratory interval set is 5–30, 10–30, 15–40, 20–50, 30–100,
40–100, 40–125 and 5–100 km. These windows explore the curvature visible in
the existing variogram; they are not independently preregistered intervals.
There is no automated search for the straightest interval. The 5–30 and
30–100 km fits illustrate shorter and longer separations in the figure.
Numeric exponent bounds [-1,3] are safeguards, not an assumed physical range.
No additive nugget is fitted or subtracted.

Reported diagnostics include fitted exponent, log-space RMSE, maximum relative
prediction departure, log-space R-squared and effective separation span in
decades. R-squared alone is not a scaling acceptance criterion: monotone curved
functions can have high R-squared on logarithmic axes.

An effective local exponent is calculated by adjacent-bin finite differences:

$$
\hat\zeta_{2,b}=\frac{\log S_{2,b+1}-\log S_{2,b}}
 {\log h_{b+1}^{\mathrm{eff}}-\log h_b^{\mathrm{eff}}}.
$$

Here effective separation is the geometric mean of the observed within-bin
separations. The plotted position is the geometric mean of adjacent effective
separations. These are descriptive finite differences, not exact point
logarithmic derivatives. Changing bin widths can influence their appearance.
Unsupported bins remain missing.

Pointwise 95% intervals use 1,000 whole-storm resamples with replacement,
seed 20261127. Every draw recomputes eligible-time ratios, pair-distance
weights, local slopes and power-law fits. U/V share the same storm draws.
The short-minus-long exponent contrast uses paired bootstrap draws. Intervals
describe sampling uncertainty for this estimator; they are not a
power-law-null envelope, simultaneous band or formal model-rejection test.

## Findings: 23 November 2026

**The shared standardised q=2 structure function supports an approximate
power law over the resolved longer-separation interval, but not a single
power law across 5–100 km.** This is sufficient motivation for a subsequent
q-dependent comparison on a fixed finite interval, rather than evidence that
simple scaling has already been established.

### Stable longer-separation behaviour

The shared 30–100 km fit gives $\zeta_2=0.5627$, with pointwise whole-storm
bootstrap interval [0.5275, 0.5965]. Its largest relative departure from the
binned estimate is 1.58%, and log-space R-squared is 0.99878. The U/V exponents
are 0.5516 and 0.5732, with intervals [0.5131, 0.5925] and [0.5280, 0.6172].
These results are consistent with the working simplification of shared
standardised spatial structure.

Changing the longer-separation endpoints gives shared exponents 0.5467 over
40–100 km and 0.5514 over 40–125 km. Maximum relative departures are 0.29%
and 0.33%. The adjacent-bin slopes settle to roughly 0.53–0.59 over the
longer-separation section, contrasting with the much steeper shorter-range
rise. The structure-function and local-slope panels show this change directly.

The effective mean-separation span of the 30–100 km fit is only 0.466 decades;
40–125 km spans 0.446 decades. This is a short finite range, despite its good
straightness. It does not establish broad scale invariance, resolve the
small-distance asymptote, or justify extrapolation outside the observed range.

### Interval sensitivity and shorter separations

| Interval (km) | Shared exponent | Bootstrap interval | Maximum relative departure | Log-space R-squared | Effective span (decades) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5–30 | 1.3877 | 1.3644–1.4107 | 5.16% | 0.99786 | 0.578 |
| 10–30 | 1.4549 | 1.4231–1.4857 | 2.90% | 0.99708 | 0.343 |
| 15–40 | 1.1428 | 1.1187–1.1652 | 5.28% | 0.98075 | 0.332 |
| 20–50 | 0.8269 | 0.7990–0.8553 | 4.55% | 0.97733 | 0.326 |
| 30–100 | 0.5627 | 0.5275–0.5965 | 1.59% | 0.99878 | 0.466 |
| 40–100 | 0.5467 | 0.5077–0.5828 | 0.29% | 0.99992 | 0.349 |
| 40–125 | 0.5513 | 0.5091–0.5894 | 0.33% | 0.99988 | 0.446 |
| 5–100 | 0.9700 | 0.9486–0.9907 | 33.73% | 0.94885 | 1.117 |

The 5–30 km fit gives exponent 1.3877, but adjacent-bin slopes vary and the
exponent changes as the interval moves through the transition. The paired
bootstrap interval for the 5–30 minus 30–100 km exponent is [0.7831, 0.8663].
This is strong descriptive evidence that these intervals have different
scaling behaviour. It does not identify whether the change arises from
rainfall-pattern dynamics, LK spatial support, finite-field effects or a
combination. In particular, the transition occurs at separations comparable
to the 31 km base tracking window, motivating a controlled synthetic check;
coincidence of these scales does not establish causation.

The broad 5–100 km fit has exponent 0.9700 but maximum relative departure
33.73%, despite log-space R-squared 0.94885. A single exponent over that whole
range is not a useful approximation to the displayed curve. No formal
power-law-null p-value is assigned.

### Sensitivity to filtering and field normalisation

Over 30–100 km the shared pre-filter standardised exponent is 0.5913, versus
0.5627 for accepted tracks; maximum departure remains small (1.39%). Physical-
unit accepted S2 gives exponent 0.6624, and physical-unit pre-filter S2 gives
0.7108. Thus approximate longer-range power-law behaviour is not confined to
the accepted standardised curve, but the aggregate exponent depends on
filtering and normalisation. These additional point estimates do not have
newly calculated bootstrap intervals in this analysis.

A constant rescaling leaves an individual field's exponent unchanged, but
standardising fields before aggregation changes the relative contribution of
high-variance events to the physical-unit and dimensionless averages. The
results should therefore be reported as scaling of the specified estimator,
not as one universal exponent for all event states.

### Decision for the next q-dependent analysis

Carry **30–100 km as the primary candidate interval**, retaining 40–100 and
40–125 km as endpoint sensitivity checks, before calculating any higher-order
structure functions. The interval is selected through this exploratory q=2
analysis and must not be presented as independently preregistered. Keep the
same source vectors, eligibility, lag bins, component standardisation and
whole-storm weighting across q; do not select a new straightest interval for
each q.

If simple scaling holds on that interval, the q=2 estimate predicts
$H=\zeta_2/2\approx0.2813$, with bootstrap interval [0.2637, 0.2982], and
$\zeta(q)=qH$. This line is a reference hypothesis for the next stage, not a
result established by the current calculation. The observed longer-range
exponent is also not directly interchangeable with the small-lag smoothness
parameter from the earlier 5–100 km Matérn fit. Synthetic-generator parameters
remain unchanged.

### Validation

The full repository suite passed 55 tests. Four focused scaling tests cover: recovery of a known power law under nonuniform
within-bin geometry, finite differences and missing support, unequal
storm/time weights, and a curved example with misleadingly high R-squared.
Both greyscale figures were visually inspected. Numerical checks verify
S2 equals twice the cached variogram, shared curves have equal U/V weights,
bootstrap coefficient intervals reproduce the reported values, source hashes
match, and no bootstrap exponent reaches its numerical bounds. The analysis
uses no database access and changes none of the preceding variogram outputs.

## Interpretation limits and the next q-dependent stage

The LK detector has no pairs below 5 km, while overlapping 31 km base tracking
windows and the image pyramid can induce spatial coherence. The field is
sampled preferentially at trackable rainfall features. Finite-field
standardisation and changing support with lag remain relevant; the preceding
fixed-cohort diagnostic found only small changes to the primary variogram.
A common pooled scaling interval does not establish that every field or storm
has that exponent.

Approximate straightness over a finite interval should be described as
**finite-range power-law behaviour**, not proof of scale invariance over
unresolved scales or a fractal dimension. For an isotropic two-dimensional
power-law spectral density with $2<\beta<4$, the corresponding idealised
increment relation is $\beta=\zeta_2+2$. Applying this relation to observed LK
scaling does not identify a latent motion spectrum or an LK error spectrum.

If a reasonably stable q=2 interval is supported, freeze that interval for the
next calculation. Estimate

$$
S_q(h)=\mathbb{E}|\Delta z(h)|^q\propto h^{\zeta(q)}
$$

using the same features, lag bins, time eligibility and event weighting for
all q. Simple scaling predicts $\zeta(q)=qH$, so $H=\zeta(2)/2$ supplies a
reference slope. A q=2 result alone cannot establish this relationship. Tail
sampling, especially for high q, and mixtures of event structures can affect
the apparent curvature of $\zeta(q)$. No higher-q calculations or claims of
simple scaling are made at this stage.

## Figures and reproduction

- Structure function and local slope: [PDF](../figs/lk_q2_scaling.pdf),
  [PNG](../figs/lk_q2_scaling.png),
  [caption](../figs/lk_q2_scaling_caption.txt).
- Fitting-interval sensitivity: [PDF](../figs/lk_q2_interval_sensitivity.pdf),
  [PNG](../figs/lk_q2_interval_sensitivity.png),
  [caption](../figs/lk_q2_interval_sensitivity_caption.txt).

Both are greyscale publication figures with embedded TrueType fonts in PDF
and 400-dpi PNG exports. Complete captions accompany minimal in-figure detail.

```bash
conda activate bom_cases
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python scripts/analyse_lk_scaling.py --analysis-id q2_scaling_v1
```

A fresh analysis ID is required for a new calculation. Outputs are saved at
`~/data/alan/psteps_advect_data/runs/lk_scaling/q2_scaling_v1/`: summary,
per-storm summaries, bootstrap fit coefficients and frozen source snapshot.
To rerender without recalculation:

```bash
python scripts/analyse_lk_scaling.py --render-only \
  ~/data/alan/psteps_advect_data/runs/lk_scaling/q2_scaling_v1/summary.json
```

The [figure provenance](../figs/lk_q2_scaling_provenance.json) records source
hashes, calculation and renderer hashes, and resampling settings. Focused tests
check recovery of a known power law under nonuniform within-bin sampling,
missing support, finite-difference exponents, unequal event/time weighting,
and the inadequacy of R-squared as a sole curvature diagnostic.

## Subsequent multi-order result

The [q=1–4 sweep](lk_q_sweep.md) now extends this q=2 assessment. Individual
moments retain good finite-range power-law fits, but zeta(q) is concave,
including over the primary q=1–3 range. The q=2 interval therefore supports
multi-order investigation, but does not establish simple scaling. The later
report records paired uncertainty, endpoint checks and high-order influence.
