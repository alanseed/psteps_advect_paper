# First LK marginal-distribution diagnostics

These figures assess the shape of within-field projected velocity components,
following the accepted storm-characterisation strategy. They are qualitative
diagnostics, not a calibrated test of independent Gaussian samples or tracking
accuracy. The completed source run is `syd_2025_fixed_lk_v1`, with a maximum of
1,000 detected features per pair, from the frozen 107-storm population.

## Protocol

For each valid time and each population, U and V are separately centred and
scaled by their empirical mean and population standard deviation (`ddof=0`).
The populations are accepted tracks and all successful tracks before outlier
filtering. Each uses its own fitted parameters. No dense interpolation,
declustering, additional feature-support filter or vector thinning is applied.

Each eligible valid time contributes total histogram mass one. Its mass is
divided equally over its vectors, so valid times with many vectors do not
dominate the aggregate. Longer storms contribute more valid times; this is an
equal-valid-time, rather than equal-storm, estimand.

Components with fewer than two vectors or constant values are excluded and
reported. Small but otherwise estimable fields are retained. The per-field
CSV records low sample counts, means, scales, skewness and excess kurtosis,
plus within-field U/V covariance and correlation where defined. Normal
marginals alone do not establish joint Gaussianity or independence.

The PIT is Phi(z), with 20 equal-width bins and nominal Uniform reference.
Q–Q curves compare quantiles of z against standard Normal quantiles over
[-3.5,3.5]. Weighted empirical quantiles use a fine histogram over [-32,32],
bin width 0.005, interpolating within occupied bins. All finite observations
are included; this quantile display range does not clip the source samples.
Exact observation-count checks guard both histograms against tail loss.

Pointwise 95% bootstrap bands are drawn for the accepted curves only, using
1,000 resamples of whole storms with replacement (seed 20261123). Each
replicate recomputes the ratio of selected histogram mass to eligible valid
times, retaining the equal-time estimand. The bands describe sampling
uncertainty across event clusters; they are not a Normal-null envelope, do not
assume independent vectors, and are not simultaneous confidence bands.
Resampling assumes storms are suitable clusters; dependence between separate
catalogue events is not modelled. Fitting the mean and scale on the same
sample, especially for small or strongly correlated fields, affects the
nominal Normal reference.

## Publication figures

- Standardised-score density: [PDF](../figs/lk_marginal_density.pdf),
  [PNG](../figs/lk_marginal_density.png),
  [caption](../figs/lk_marginal_density_caption.txt).

- PIT: [PDF](../figs/lk_marginal_pit.pdf), [PNG](../figs/lk_marginal_pit.png),
  [caption](../figs/lk_marginal_pit_caption.txt).
- Q–Q: [PDF](../figs/lk_marginal_qq.pdf), [PNG](../figs/lk_marginal_qq.png),
  [caption](../figs/lk_marginal_qq_caption.txt).

Figures use greyscale, two component panels, a 7.1-inch canvas and 400-dpi PNG
exports, with embedded TrueType fonts in vector PDF exports. Detailed
explanations and population accounting belong in the companion captions.

## First results: 23 November 2026

All 107 storms contribute. Each component uses 23,111 eligible valid times,
comprising 3,454,811 accepted vectors or 3,522,399 pre-filter tracks. The 22
unavailable pairs are excluded. One further time, 26 May 2025 at 20:55 UTC,
has only one tracked vector and cannot be standardised; it is excluded from
both populations and components. No constant components were otherwise found.
The accepted analysis retains 61 eligible times with fewer than 20 vectors;
the pre-filter analysis retains 45 such times.

The Q–Q curves approximately follow the Normal reference in the centre but
depart in their outer tails. Outlier filtering reduces the tail departures,
though accepted tracks still show asymmetric and heavier outer tails relative
to the nominal Normal reference. The PIT histograms also show systematic
component-specific departures from uniformity. This supports examining a
Normal model as a bulk approximation rather than assuming exact Normality;
it does not separate physical non-Gaussianity from tracking errors, sampling,
dependence and filtering. Aggregate agreement can also conceal differences
between individual fields.

Selected frame-weighted standardised-velocity quantiles:

| Probability | Standard Normal | Accepted U | Accepted V | Pre-filter U | Pre-filter V |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.001 | -3.0902 | -3.4070 | -3.6961 | -4.0681 | -4.4455 |
| 0.010 | -2.3263 | -2.2868 | -2.4248 | -2.3136 | -2.4921 |
| 0.500 | 0.0000 | -0.0394 | 0.0124 | -0.0411 | 0.0119 |
| 0.990 | 2.3263 | 2.5083 | 2.3278 | 2.5878 | 2.3665 |
| 0.999 | 3.0902 | 3.7492 | 3.5014 | 4.6162 | 4.3259 |

The histogram-quantile numerical resolution is 0.005; four decimal places
above describe the computed values, not an uncertainty claim. Every per-storm
histogram was checked to integrate to its eligible-time count, every aggregate
PIT density integrates to one, and all Q–Q curves are monotone. Source payload
checksums passed. The repository suite passed 45 tests. The statistical
calculation's frozen source snapshot accompanies its external results; a
separate render hash records the final presentation/caption revision.

## Reproduction and provenance

The [analysis script](../scripts/analyse_lk_marginals.py) validates source-payload
hashes and records the source run's manifest identity and the selected pair
inventory hash. It reads the research database without writing to it.

```bash
conda activate bom_cases
python scripts/analyse_lk_marginals.py --analysis-id normal_marginals_v1
```

Analysis directories are immutable: use a new `--analysis-id` for another
calculation. The external
[summary](../../../../../mnt/project/alan/psteps_advect_data/runs/lk_marginals/normal_marginals_v1/summary.json)
stores numerical curves, bootstrap intervals, exclusions and settings.
[Per-field diagnostics](../../../../../mnt/project/alan/psteps_advect_data/runs/lk_marginals/normal_marginals_v1/per_field.csv)
and per-storm histograms support subsequent checks without repeating LK.

To rerender from saved results without database access:

```bash
python scripts/analyse_lk_marginals.py --render-only \
  ~/data/alan/psteps_advect_data/runs/lk_marginals/normal_marginals_v1/summary.json
```

Tests cover per-field normalisation, degenerate-component exclusion, unequal
field counts under cluster resampling, equal-frame versus vector-pooling
weights, PIT endpoint accounting and histogram-quantile agreement within the
declared resolution.

## Standardised-score density supplement

The score-density panels complement the Q–Q plots and retain the PIT figure.
They overlay the standard Normal density on histograms with bin width 0.1,
obtained by summing groups of 20 archived 0.005-wide bins. This preserves
all histogram mass and the original equal-valid-time weights. The visible
range is [-4,4], without renormalising that window. No kernel smoothing is used.
Accepted and pre-filter populations retain their separate within-field
standardisations. The accepted density has pointwise whole-storm bootstrap
bands using exactly the original seed, replicate count and storm draws.

Generate the additional figure from the saved histograms without database access:

```bash
python -m pysteps_param_bom_cases.lk_density \
  ~/data/alan/psteps_advect_data/runs/lk_marginals/normal_marginals_v1/summary.json
```

The [density provenance and numerical curves](../figs/lk_marginal_density.json)
record the source-summary and histogram checksums, rendering source checksum,
settings, densities and bootstrap intervals. Original analysis outputs and
PIT/Q–Q figures are retained. A focused test checks bin coarsening, total mass,
tail retention, unequal storm lengths and invalid archive mass.
