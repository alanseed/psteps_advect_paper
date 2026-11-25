# Stage A: distortion caused by known spatial filters

24 November 2026. Implements Stage A of the
[joint response-and-residual plan](lk_joint_response_residual_plan.md).
This is a controlled analysis of known filters acting on known motion truth.
It does not estimate an LK response or use LK velocities in the calculations.

## Method

Reuse 192 transport-only fields: two random cohorts, each with 32 independent
rain/motion member blocks and three paired beta conditions (2.3, 2.7, 3.1).
Thus there are 64 independent blocks, not 192 independent experiments. All
share one rainfall-parameter environment. The truth is the archived finite-interval
apparent-motion field on the 250 x 250, 1-km grid, decoded from float32 to
float64. The earlier [precision and boundary checks](lk_response_engineering.md)
apply; this analysis does not regenerate or replace historical truth.

Compare identity, Gaussian filters with sigma 4, 8, 16 and 32 km, circular
averages with radius 4, 8, 15, 24 and 40 km, and the existing known six-band
control. Widths are declared controls; Gaussian sigma and circular radius do
not have the same interpretation. Filter by multiplying Fourier amplitudes,
preserving the complete-grid mean and without variance renormalisation.
The periodic boundary condition is appropriate to the tested synthetic motion
protocol, not automatically to an observed radar domain.

For truth $t$, output $f=Ht$ and distortion $d=f-t$, retain physical component
means, variances, distortion MSE and distortion/truth covariance. Check

$$
\operatorname{Var}(f)=\operatorname{Var}(t)+\operatorname{Var}(d)
                     +2\operatorname{Cov}(d,t).
$$

Measure the same quantities at each field's archived accepted LK locations,
using the frozen acceptance mask. These are rainfall- and tracking-conditioned
locations, not uniformly random samples. Sampling uses bilinear interpolation;
the earlier replay check found integer locations in its three inspected cases.
No new feature detection or acceptance decisions are made here.

Full-grid isotropic semivariograms include **every ordinary pair** in each
physical-distance bin, computed by linear FFT autocorrelation and exact overlap
sums of squares. FFT filtering is periodic; the variogram estimator does not use
periodic wrap-around pairs. Sparse semivariograms enumerate all location pairs,
with at least 20 accepted locations and 30 pairs per bin; unavailable bins stay
missing. Existing bins span 0–125 km, with 5–100 km the principal comparison range.
These are semivariograms, $\gamma=S_2/2$.

Also store radially binned complete-grid spectra for truth, filtered truth and
distortion. With the implemented FFT normalization, each cell contributes
$|\mathcal F(t-\bar t)|^2/N^2$ to variance, for $N$ grid cells. Check filtered
power against $|H|^2$ and distortion power against $|H-1|^2$; the DC is excluded.
Do not compute an FFT spectrum from the irregular LK locations.

For a separate representation diagnostic, approximate each known response by
the six-band engineering basis with gains constrained to [0,2], fitting equal
Fourier-cell amplitude errors **without using truth or LK values**. Compare the
approximate output with the direct known-filter output. This diagnostic weights
high-frequency cells heavily and is not a proposed scientific LK fitting loss.
A circular average can have signed response lobes that the nonnegative basis
cannot reproduce. Representation error is distinct from intended smoothing
distortion.

Normalize plots by each component's original complete-grid truth variance,
combine U and V within a member, then aggregate independent blocks. Never
renormalize a filtered realization to restore its variance. The numerical
summary additionally reports sparse ratios normalized by sparse truth variance;
its `sampled_mse_common_normalisation` uses the common complete-grid denominator
for direct comparison. Percentile spread describes member variability. Bootstrap
intervals for medians resample 64 blocks within a beta; they do not treat U/V,
vector pairs or paired beta conditions as independent replicates.

## Findings

For the complete grid, medians over 64 blocks give the following normalized
results. Components are combined within each block before taking medians.

| Input beta | Gaussian sigma 8 km: retained variance | Gaussian: distortion MSE | Circular radius 15 km: retained variance | Circular: distortion MSE |
| --- | ---: | ---: | ---: | ---: |
| 2.3 | 0.5240 | 0.3069 | 0.5315 | 0.3350 |
| 2.7 | 0.6776 | 0.1623 | 0.6876 | 0.1793 |
| 3.1 | 0.7867 | 0.0806 | 0.7963 | 0.0890 |

Each value uses original truth variance as denominator. The same filter causes
more distortion for the rougher input fields. Thus filter width alone cannot
specify an error variance independent of the latent spatial spectrum.
At beta=2.7 the corresponding physical distortion RMSEs are 0.833 and
0.875 m/s, respectively. These are errors introduced by our specified controls,
not estimates of actual LK error or evidence that LK has either chosen width.

Distortion is strongly anticorrelated with truth: at beta=2.7 the median
within-block mean component correlations are −0.597 (Gaussian sigma 8 km) and
−0.577 (circular radius 15 km). Mean distortion/truth covariance normalized by
truth variance has medians −0.242 and −0.244. Smoothing distortion therefore
cannot be treated as independent additive noise. These separate medians are
descriptive; the variance identities are checked on individual fields.

### Interpretation of the negative covariance and the error budget

Smoothing pulls positive departures towards the mean and raises negative
departures. Consequently the distortion $d=f-t$ tends to oppose the original
departures. For each Fourier mode, $d_k=[H(k)-1]t_k$; attenuation therefore
produces negative truth–distortion covariance. This is an expected property of
filtering, rather than evidence of an additional stochastic error source.

Using the rounded beta=2.7 Gaussian sigma-8 summaries for illustration,

$$
0.678\simeq 1+0.162-0.484.
$$

The filtered field retains about 68% of truth variance, while distortion has
about 16% of truth variance. Thus variance lost (about 32%) and distortion
variance (about 16%) are different quantities. The negative covariance accounts
for their relationship. These are rounded ensemble summaries, not an exact
identity between separately aggregated medians; exact accounting is verified
per field. Independent additive noise would increase variance and cannot by
itself represent this attenuation.

The 16% value is relative to **latent truth variance**, not total LK error
variance, and belongs to a specified Gaussian control rather than an estimated
LK response. Its square root is approximately 0.40 of latent component SD.
It may prove small relative to actual LK estimation error, but Stage A cannot
establish that comparison. Nor should the historical WRNZ total-error ratio
near 0.77 be treated as an independent post-filter noise estimate or transferred
directly to this Sydney experiment.

Stage B will distinguish truth–distortion covariance from distortion–LK-residual
covariance. For $r=y-SHt$ and $d=S(H-I)t$, total error is $e=d+r$, with

$$
\langle e^2\rangle=\langle d^2\rangle+\langle r^2\rangle
                  +2\langle dr\rangle.
$$

This new cross term may reinforce or partly cancel filter distortion; its sign
has not been measured here. Compare all terms on identical support, in physical
units and with a common truth-variance denominator. Do not infer a percentage
contribution from an independently fitted sill or subtract RMSEs. Report both
overall and scale-dependent budgets: distortion could be a modest part of total
MSE while materially altering short-scale structure. Rare large tracking errors
could dominate total MSE without explaining the ordinary spatial response.

For eventual motion ensembles, restoring the sill alone does not establish
correct spatial structure or dependence on observed motion. This motivates
conditional latent-motion perturbations, subject to Stage B residual findings.

### Consequences for Stage B

Proceed with the joint response-and-residual study. The covariance result
supports its existing exact decomposition; it does not require a new scientific
design. Make two refinements before interpreting fitted responses:

1. Begin with the actual unfiltered LK-minus-truth error budget on existing
   archives, so the size and tails of total error are established before filter
   selection. Then compare frozen-filter distortion, residual and cross terms.
2. Check a refined radial representation, including the domain-scale wavelength,
   against the known-filter controls before fitting LK. Preserve the original
   six-band representation as a sensitivity comparison and retain direct
   Gaussian/circular-average baselines. Quantify approximation error rather than
   labelling it LK estimation noise.

Use paired-vector fitting, development-only model choices and untrimmed held-out
evaluation as already planned. A noisy residual is a result to quantify, not a
reason to abandon the study or force recovery of a particular filter. These
refinements were subsequently implemented in the
[completed Stage B study](lk_joint_response_stage_b.md). The prospective matrix
has not started.

The filtered semivariograms suppress short-separation increments while
approaching the truth curves at larger separations. The difference-field
semivariograms are structured at short separation and become approximately flat
at larger separation for these particular controls. An apparent plateau is not
evidence that the point errors are independent. The Gaussian and circular-average
examples have similar retained variances here, illustrating why a variance or
variogram resemblance alone need not uniquely identify the filter shape.

The finite response representation also matters. At beta=2.7, the Gaussian
sigma-8 representation error MSE is 0.00077 of original truth variance; for
the circular radius-15 filter it is 0.00373. For the broader Gaussian sigma-32
control it rises to 0.04078, despite using the same six-band machinery. The
longest knot is 128 km, with constant response continuation to longer wavelengths;
this limits representation of broad filters even on the 250-km domain. Do not
attribute such approximation error to LK residual noise. A broader or refined
basis should be checked with these controls before freezing the Stage B model.
No basis refinement or filter-family selection is made in Stage A.

**Subsequent kernel audit:** Stage B's independent real-space check found that
the historical radius-15 implementation used floating FFT coordinates for disk
membership, excluding eight integer boundary pixels (701 taps rather than 709).
The archived Stage A circular results describe that frozen implemented kernel;
their input, output and source snapshots remain unchanged. Gaussian controls,
including the 16% example and covariance interpretation, are unaffected.
The current helper uses integer lattice offsets, and the final
[Stage B study](lk_joint_response_stage_b.md) uses the corrected disk. A new
Stage A run with current code therefore differs slightly for that control;
exact historical replay requires its archived helper implementation.

### Effect of sparse sampling

There are 56 eligible blocks per beta for sparse moments (at least 20 locations),
compared with 64 complete-grid blocks. Unavailable samples remain missing.
For beta=2.7, the within-block sparse/full distortion-MSE ratio has median
0.9994 and 10th–90th percentiles 0.9009–1.0872 for Gaussian sigma 8 km; the
circular radius-15 results are 1.0042 and 0.9106–1.0883. Sampling adds variability
without an appreciable median distortion-MSE bias in these controls. This is a
paired comparison on the same eligible blocks, not a comparison of medians from
different populations.

Sparse sample variances behave differently. At beta=2.7, the median within-block
mean component ratio of sampled to complete-grid truth variance is 0.9018
(10th–90th percentiles 0.5913–1.1145); for the Gaussian-filtered field the ratio
is 0.8933 (0.5102–1.1580). Limited spatial support can reduce apparent variance
and produces substantial variability even when distortion MSE remains close.
The filter is mean-preserving over the complete grid, but sampled distortion
means need not vanish: maximum absolute component sampled bias for the
Gaussian sigma-8 controls is 0.365 m/s at beta=2.7.

These results concern one rainfall environment. Sparse semivariogram support
over the principal bins has minima of 26 of 32 blocks in cohort 0 and 23 of 32
in cohort 1 for each beta. The latter does not pass the existing 24-of-32 gate;
the sparse comparison is descriptive, not formal validation of transfer.

### Verification

All 192 input payload checksums were rechecked after analysis. Complete-grid
identity filtering differs by at most 5.33e-15 m/s; mean preservation, variance
accounting and spectral Parseval checks close at approximately 1e-15 in their
respective physical units. Independent SciPy pair-distance/histogram estimates
for six archived supports agree with the saved sparse semivariograms within
2.27e-13 (m/s)^2. The all-pairs full-grid estimator is separately tested against
explicit pair enumeration on a small domain. The complete paper test suite
passes: **71 tests**. Figure layouts were inspected visually.

## Figures

- [Example fields](../figs/filter_distortion_maps.pdf)
  ([PNG](../figs/filter_distortion_maps.png),
  [caption](../figs/filter_distortion_maps_caption.txt)).
- [Variance retention and distortion versus width](../figs/filter_distortion_width.pdf)
  ([PNG](../figs/filter_distortion_width.png),
  [caption](../figs/filter_distortion_width_caption.txt)).
- [Truth, filtered and distortion semivariograms](../figs/filter_distortion_structure.pdf)
  ([PNG](../figs/filter_distortion_structure.png),
  [caption](../figs/filter_distortion_structure_caption.txt)).

Figures use greyscale, PDF with embedded TrueType fonts and 400-dpi PNG;
comprehensive captions and source-provenance JSON accompany them.

## Reproduction and archive

Implementation: [analysis module](../src/psteps_advect/filter_distortion.py),
[entry point](../scripts/analyse_filter_distortion.py) and
[independent all-pairs tests](../tests/test_filter_distortion.py).
From the paper checkout in the `bom_cases` environment:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/analyse_filter_distortion.py \
  --archive ~/data/alan/psteps_advect_data/runs/paper/lk_response/filter_distortion_v2
```

The command refuses an existing archive. Use a new output path for a new run.
The [final archive](../../../data/alan/psteps_advect_data/runs/paper/lk_response/filter_distortion_v2/)
contains input inventory and checksums, explicit filter definitions,
software identity, source snapshots, physical measurements, spectra, representative
fields, audit, numerical summary and completion status. Historical inputs remain
read-only. No database writes, LK calibration or prospective matrix runs occur.

In `measurements.npz`, moments have axes (trial, filter, full/sampled support,
U/V, metric); variograms have axes (trial, filter, support, truth/filtered/difference,
U/V, separation bin); spectra omit the support axis and use frequency bins.
Metric ordering, filter ordering and bins are explicit in `experiment.json`.
The earlier `filter_distortion_v1` development archive is retained and marked
superseded: a plotting indexing error and consistent sparse-moment eligibility
were corrected before the complete final v2 run. It is not another ensemble.
