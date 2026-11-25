# Spatial structure of LK apparent rainfall motion

This analysis characterises the spatial structure of the stored sparse LK
vectors for the 107 Sydney storms of 2025. The estimand is **apparent rainfall
motion over the five-minute observation interval**: displacement, deformation,
growth and decay influence the tracked pattern, together with tracking error.
These vectors are not wind velocities. Observations alone cannot separate
these contributions or identify a latent transport covariance.

## Working modelling decision: 23 November 2026

For the next phase, adopt **one isotropic standardised semivariogram shared
by U and V**, with **Matérn as the preferred spatial model family**. This is
an explicit simplification for the paper's controlled experiments, motivated
by parsimony and preliminary evidence of scaling in apparent-motion
components. It is a modelling decision, rather than a claim that isotropy,
identical component structure or exact Matérn behaviour has been established.

- Treat anisotropy as a secondary refinement for the present experiment.
  Retain the directional findings and figures as evidence of the approximation,
  particularly for V; fitting anisotropy is not a prerequisite for proceeding.
- Share the standardised spatial model, including its basic shape and scale,
  between U and V. Retain separate component means and physical variances, so
  their translation and variability amplitudes need not be equal.
- Keep cross-component dependence as a separate modelling question. A common
  marginal variogram does not establish U–V independence or specify their
  cross-covariance.
- Prefer Matérn because its adjustable scaling exponent connects a covariance
  model to the spectral behaviour motivating the synthetic experiments. Keep
  exponential as a nested, fixed-smoothness benchmark, rather than introducing
  separate primary spatial families for U and V.

The empirical standardised U/V omnidirectional curves differ by at most 5.54%
relative to their mean over the primary 5–100 km bins. An exploratory shared
fit, using equal component weights as well as the existing equal-time/bin
weights, gives structured variance 1.1943, scale $\rho=39.16$ km and smoothness
$\nu=0.8802$, with nugget at the numerical lower bound. Its U/V RMSEs are
0.0285/0.0271, compared with 0.0233/0.0216 for separate component fits. These
small absolute differences support sharing the standardised model at this
stage. This exploratory pooled fit has not received a separate held-out
assessment; the held-out results below refer to the original separate fits.
Its parameters remain descriptive, not a synthetic-generator calibration.

### Scaling rationale for Matérn

In two dimensions, the structured Matérn spectral density has the form

$$
S(k)\propto(\kappa^2+k^2)^{-(\nu+1)},
$$

where $k$ is angular spatial wavenumber and $\kappa=\sqrt{2\nu}/\rho$ under
the convention used here. At high wavenumbers,

$$
S(k)\propto k^{-(2\nu+2)}.
$$

Thus $\nu$ controls the power-law exponent while $\rho$ supplies a turnover
scale. For $0<\nu<1$, the structured semivariogram also behaves as
$\gamma(h)-\tau^2\propto h^{2\nu}$ as $h\to0$ through positive separations.
These relationships follow from the Matérn covariance and spectral density
in [Rasmussen and Williams (2006), Chapter 4, equations 4.14–4.15](https://gaussianprocess.org/gpml/chapters/RW4.pdf).

This makes Matérn a natural family for a scaling-informed model, rather than
a scale-free model over every separation. Scaling alone does not uniquely
select it: exponential is the $\nu=0.5$ member and already has a fixed power-law
spectral tail. The reason to prefer the broader family is the ability to
adjust that exponent if the evidence supports it.

The scaling indications remain preliminary. A scaling interval and its slope
must be distinguished from an unresolved small-lag asymptote, the low-frequency
turnover, finite-domain normalisation and correlated LK effects. In particular,
the shared descriptive value $\nu\approx0.88$ must not be converted directly
into an asserted latent apparent-motion spectral exponent. Model-family
selection can proceed now, while parameter calibration is addressed using the
finite-geometry and known-truth experiments described below.

## Observations and estimator

The completed `BOM_advection` run `syd_2025_fixed_lk_v1` supplies projected
feature locations in metres, U/V in m/s, and outlier flags. Payload checksums
and the source-run inventory are validated. The database is read only; neither
LK extraction nor rainfall ingestion is repeated. Accepted tracks are primary;
all successfully tracked vectors before outlier rejection provide a sensitivity
comparison. No dense interpolation, declustering or additional support filter
is applied. Source positions are used, with Euclidean distances in kilometres
in the native Albers projection. This defines structure conditional on
trackable rainfall features, rather than uniform sampling of the domain.

Each component and population at each valid time is standardised using its own
mean and population standard deviation (`ddof=0`):

$$
z_{U,t}(\mathbf{x})=[\hat U_t(\mathbf{x})-\bar U_t]/s_{U,t}.
$$

Raw physical-unit semivariograms are retained as well. Subtracting a constant
translation does not change pairwise increments. Spatial gradients, such as
shear, are retained; removing them would change the target spatial structure.
We fit no marginal Normal transformation or rank mapping.

Within a valid time and lag/direction bin,

$$
\hat\gamma_t(h)=\frac{1}{2N_t(h)}
\sum_{(i,j)\in B_t(h)}[z_t(\mathbf{x}_i)-z_t(\mathbf{x}_j)]^2.
$$

A population needs at least 20 vectors; a component must have positive sample
scale. Each bin needs at least 30 within-time pairs. These support thresholds
are specific to spatial estimation, and are stricter than the two-vector rule
used for the marginal plots. Unsupported estimates remain missing, never zero.
The estimator averages eligible valid-time semivariograms equally within each
bin. Thus long storms contribute more times, but fields with many vectors do
not dominate through their much larger pair counts.

Lag edges are 0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90,
100, 112.5 and 125 km. The zero-to-five-kilometre bin is retained as a support
diagnostic, but excluded from model fitting. The LK detector's 5 km feature
spacing limits short-lag information; this is not a resolved measurement of
the variogram arbitrarily close to zero. Plot points use bin midpoints.

Alongside omnidirectional estimates, directions 0, 45, 90 and 135 degrees
counterclockwise from projected grid x use angular half-width 22.5 degrees,
modulo 180 degrees. Grid x/y are projected axes. Support counts are recorded
separately by component, population, lag and direction. The directional figure
uses a matched cohort within each lag: a valid time must support all four
directions before contributing to any of them. This removes changes in the
valid-time population between directions, but not preferential feature
sampling within fields. Original unmatched estimates are retained in the
numerical summary. A fixed-cohort check
retains only times supporting every primary omnidirectional bin from 5 to
100 km, to diagnose changes in the contributing population with separation.

A Cressie–Hawkins robust estimate is calculated within the same time/bin
before averaging. Its finite-pair correction follows the
[SciKit-GStat estimator documentation](https://scikit-gstat.readthedocs.io/en/latest/reference/estimator.html).
It is a sensitivity diagnostic: differences from the classical estimator can
reflect non-Gaussian increments as well as extreme observations.

## Matérn fitting and uncertainty

The explicit model convention is

$$
\gamma(h)=\tau^2+\sigma^2[1-R_{\nu,\rho}(h)],\quad h>0,
$$

$$
R_{\nu,\rho}(h)=\frac{2^{1-\nu}}{\Gamma(\nu)}
q^\nu K_\nu(q),\qquad q=\sqrt{2\nu}\,h/\rho.
$$

Here $\tau^2$ is the nugget, $\sigma^2$ the structured variance, $\rho$ a scale
parameter in km under this convention, and $\nu$ smoothness. The theoretical
semivariance at exactly zero is zero. The sill is not forced to one: finite,
feature-conditioned within-field standardisation does not establish a known
population variance. The nugget cannot be assigned uniquely to LK error;
unresolved apparent-motion variation also contributes, while overlapping LK
windows can produce correlated errors across locations.

The primary descriptive fit uses 5–100 km with equal weights per supported
lag bin. Model values are averaged over the observed pair-distance distribution
inside each bin using a 0.5 km quadrature, preserving equal-time weighting.
Fits use bounded nonlinear least squares in log parameters, with three initial
scale/smoothness combinations. Raw-fit amplitudes are numerically scaled by
the median primary-bin semivariance before fitting and restored to physical
units afterwards; their amplitude bounds scale by the same factor. We compare free-smoothness Matérn, Matérn with
$\nu=0.23$, exponential ($\nu=0.5$), and pure nugget. The previous $\nu=0.23$
was fitted to a synthetic generator covariance, not inferred from this Sydney
sample. No independent-pair likelihood, likelihood-ratio test or AIC based on
pair independence is used.

Standardised-fit bounds are nugget $10^{-8}$–4, structured variance
$10^{-5}$–10, scale 1–2,000 km and smoothness 0.05–3. Bounds and numerical
convergence are reported; boundary solutions are not accepted as precisely
identified physical parameters. Maximum fit lags of 50 and 125 km test
sensitivity. The raw, robust and pre-filter Matérn fits provide further checks.

Pointwise 95% curve intervals use 1,000 whole-storm bootstrap resamples with
seed 20261124. Each replicate recomputes the ratio of summed within-time
estimates to eligible times. The first 200 draws also refit the free Matérn
model for descriptive parameter intervals and boundary frequencies. These are
not simultaneous bands or a model-null acceptance envelope. Storm clustering
allows within-event dependence; dependence between catalogue storms is not
modelled.

A deterministic SHA256 ordering of storm IDs reserves 21 complete storms and
uses the other 86 to fit models. Held-out scores are RMSE against the
held-out aggregate semivariogram over the supported 5–100 km bins, using the
held-out pair-distance distribution. This assesses generalisation of the
aggregate spatial structure, not pointwise motion truth or interpolation
accuracy. A paired bootstrap of the 21 held-out storms (1,000 draws, seed
20261126) estimates uncertainty in test RMSE and in Matérn-minus-benchmark
RMSE, conditional on the models fitted to the 86 training storms. It does
not include training-fit uncertainty. Negative differences favour the free
Matérn. Any subsequent tuning on these scores would require new validation.

For a continuous two-dimensional Matérn field, the high-wavenumber spectral
density has exponent $\beta=2\nu+2$. This refers to the two-dimensional
spectral density, not a shell-integrated one-dimensional spectrum. A finite,
discrete power-law generator with frequency cutoffs is not exactly a continuous
Matérn field. Fitted observation-space smoothness must not be interpreted as
an independently established latent spectral exponent, especially with
unresolved short separations and spatially correlated tracking errors.

## Finite-geometry simulation diagnostic

A fixed hash rule selects at most one qualifying geometry per storm and then
12 storm geometries: accepted vector count 40–300, with bounding-box diagonal
at least 100 km. For each component, Gaussian observations are simulated from
the fitted observation-space Matérn plus independent nugget covariance at the
actual feature locations. Each geometry receives 200 independent realisations
(seed 20261125); simulated fields are standardised using the same within-field
rule and their empirical semivariograms are recalculated.

Replicate curves average geometries equally. This differs from the full
observed climatology's equal-time weights. Observed variograms for these same
feature geometries are averaged with the same weights for the figure. The diagnostic exposes the effect
of finite spatial support and normalisation; its intervals are not a calibrated
rejection envelope for the observed climatology. It does not simulate rainfall
evolution, feature detection or LK tracking. Disagreement can motivate a
simulation-calibrated covariance fit, but cannot by itself reject Matérn latent
motion. Unstandardised simulation curves are retained to check the input
covariance separately from normalisation.

## Findings: 23 November 2026

**Spatial dependence is clear. A shared isotropic Matérn is adopted as the
working model family, while its generative parameters remain to be calibrated.**
A single fitted Matérn provides a useful descriptive approximation over the
resolved 5–100 km interval, but full generative adequacy is not yet established. The evidence does not
justify importing the previous synthetic covariance settings or interpreting
these fits as a wind covariance or an isolated LK-error covariance.

### Population and spatial coverage

All 23,134 source pairs were inventoried and all 23,112 available payload
checksums verified; 22 input pairs were unavailable. The selected pair inventory
hash exactly matches the earlier marginal analysis. There are 23,050 accepted
and 23,066 pre-filter component samples with at least 20 vectors; 62 accepted
and 46 pre-filter samples have fewer than 20 vectors and are withheld from
spatial estimation. Both components have identical support counts.

The omnidirectional accepted estimate has 22,202 contributing times at 5–10 km,
21,309 at 90–100 km, and 20,705 at 112.5–125 km. There are no pairs below 5 km.
The fixed cohort supporting every 5–100 km bin contains 20,092 times from 106
storms. Its maximum absolute departure from the primary standardised curve
is 0.0191 for U and 0.0162 for V over those bins. Lag-dependent eligibility is
therefore not the main explanation for the aggregate shape in this interval.

Standardised semivariance rises from 0.0869 (U) and 0.0893 (V) at bin midpoint
7.5 km to 1.1029 and 1.1521 at 95 km, then 1.2765 and 1.2886 at 118.75 km.
There is no clear observed plateau by 125 km. Values above one are not evidence
of a coding error: the fieldwise normalisation uses finite, irregular,
feature-conditioned samples and does not set a known population sill.

### Descriptive covariance fits

Primary 5–100 km accepted-component fits use the Matérn convention above.
The fitted nugget is approximately $10^{-8}$ for both components, at its
numerical lower bound. All 200 bootstrap fits converge, and all 200 have the
nugget at the lower boundary. **This does not establish negligible LK error**:
spatially correlated errors, shared image-window information and unresolved
variation are not identifiable as an independent nugget from these vectors.
The base LK window is 31 by 31 pixels (31 km at this grid spacing), with a
multiscale pyramid. Its influence on short-lag spatial coherence warrants
known-truth synthetic investigation.

| Component | Structured variance | Scale $\rho$ (km) | Smoothness $\nu$ | Bootstrap scale interval (km) | Bootstrap smoothness interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| U | 1.1577 | 38.56 | 0.8771 | 34.94–43.22 | 0.8055–0.9613 |
| V | 1.2308 | 39.72 | 0.8841 | 35.82–43.38 | 0.8201–0.9561 |

These pointwise percentile parameter intervals reflect storm resampling under
the chosen estimator and fitting interval. They do not include uncertainty
from choosing the scale interval, stationary covariance family or observation
error model. The apparent numerical precision should not be interpreted as
physical parameter certainty.

Changing the maximum fit lag from 100 to 50 km moves smoothness to its upper
bound of 3 for both components, with scales 22.3 and 22.8 km. Extending to
125 km gives smoothness 0.6253 and 0.7070, with scales 55.8 and 49.5 km. The
single-Matérn description is therefore materially scale-interval dependent.
Systematic residual curvature is visible; extrapolation beyond the primary
fit interval underestimates the longer-lag rise. This is evidence against
treating one descriptive parameter pair as a settled covariance calibration.

Fixing smoothness at 0.23 fits the observed standardised curves poorly and
pushes scale to the 2,000 km upper bound. This comparison refits nugget, variance
and scale; it is not simply an overlay of the old 120 km scale. The result
concerns observed sparse LK apparent motion after fieldwise normalisation,
not the validity of the previous synthetic latent generator.

### Held-out storms

Models are fitted on 86 storms and scored on a fixed disjoint set of 21.
Scores below are RMSE in dimensionless semivariance, over 5–100 km; lower is
better. They measure aggregate structure, not motion-tracking accuracy.

| Model | U held-out RMSE | V held-out RMSE |
| --- | ---: | ---: |
| Free Matérn | 0.0623 | 0.0371 |
| Exponential | 0.0627 | 0.0441 |
| Fixed smoothness 0.23 | 0.1276 | 0.1270 |
| Pure nugget | 0.3087 | 0.3258 |

The paired held-out bootstrap interval for free-Matérn minus exponential RMSE
is [-0.0080, 0.0027] for U and [-0.0170, -0.0007] for V. Thus U does not show
a clear advantage over exponential; V favours free Matérn under this fixed
training/test protocol. Both spatial models substantially outperform pure
nugget and the fixed-0.23 model. These intervals condition on the fitted
training models and do not establish full model adequacy.

### Directional and estimator sensitivity

Directional estimates use the same valid times in all four directions within
each lag. At 90–100 km, V semivariance is 1.2106 along grid x and 1.0087 along
grid y. The paired whole-storm bootstrap interval for x-minus-y is
[0.1241, 0.2929], compared with [-0.1203, 0.0188] for U. This supports examining
anisotropy for V as a possible later refinement. Under the accepted working
decision, this effect is documented and deferred rather than fitted now.
It is not yet a fitted anisotropic covariance, and the axes
are projected-grid directions. Preferential feature geometry within fields
and storm orientation remain possible contributors.

Accepted and pre-filter *standardised* curves are close, while physical-unit
pre-filter curves are larger. Outlier removal changes amplitude more than
normalised spatial shape here; it does not isolate an error variance. The
robust estimator is lower at short lags but higher at long lags: at 95 km it
is 1.2236 (U) and 1.2806 (V), versus classical values 1.1029 and 1.1521. Its
behaviour does not support attributing the entire spatial pattern to a few
large increments; non-Gaussian increment distributions and nonstationarity
also affect this comparison.

### Finite-support and standardisation effects

The Gaussian sampling diagnostic uses 12 actual accepted-feature geometries
and 200 independent realisations per geometry, per component. The
unstandardised simulated semivariograms agree with the input covariance within
Monte Carlo uncertainty: the largest absolute aggregated deviation is 1.30
estimated standard errors for U and 2.67 for V. After per-geometry
standardisation, the simulation mean shifts substantially above the input
model over much of the lag range. A fitted curve for already-standardised
observations cannot therefore be inserted unchanged as a population covariance
and expected to reproduce that same curve after standardisation.

Observed curves on those same 12 geometries also differ from the simulation
means. This is a deliberately small geometry diagnostic, not a formal
model-rejection test or a representative estimate of climatological frequency.
It motivates a simulation-calibrated fit or a covariance estimator that
explicitly treats finite-domain means and scales as nuisance quantities.

### Implication for the synthetic trials

Use the shared isotropic Matérn as the preferred family for the next synthetic
trials, retaining exponential as a nested benchmark. Do not update the
synthetic configuration from the descriptive parameter estimates yet. A
useful next controlled experiment is to prescribe motion with known covariance,
allow rainfall growth and decay, run the same LK tracker, and compare truth,
feature-sampled truth and tracked-vector variograms under identical
normalisation. That will distinguish finite feature sampling, rainfall
pattern evolution and LK estimation effects. Directional structure is retained
as a documented limitation and deferred sensitivity question; it does not
block proceeding with the shared isotropic working model.

### Validation

The repository suite passed 51 tests, including five focused spatial tests.
Numerical acceptance checks also verified minimum vector/pair support,
per-storm distance-weight mass against contributing-time counts, disjoint
holdout storms, interval ordering and matching analysis source hashes.
Three observed payloads were independently recomputed using full square pair
matrices, covering both populations and components; saved physical
semivariances agreed within float32 storage precision. The external
`verification.json` records these checks and the Monte Carlo sampler check.
All six figures were visually inspected. No database records or synthetic
configuration were changed.

## Figures and captions

All figures use greyscale, 7.1-inch two-panel layouts, vector PDF with embedded
TrueType fonts and 400-dpi PNG. Captions carry detailed interpretation.

| Diagnostic | PDF | PNG | Caption |
| --- | --- | --- | --- |
| Standardised semivariogram and models | [PDF](../figs/lk_variogram_standardised.pdf) | [PNG](../figs/lk_variogram_standardised.png) | [Text](../figs/lk_variogram_standardised_caption.txt) |
| Physical-unit semivariogram | [PDF](../figs/lk_variogram_raw.pdf) | [PNG](../figs/lk_variogram_raw.png) | [Text](../figs/lk_variogram_raw_caption.txt) |
| Directional structure | [PDF](../figs/lk_variogram_directional.pdf) | [PNG](../figs/lk_variogram_directional.png) | [Text](../figs/lk_variogram_directional_caption.txt) |
| Lag-dependent support | [PDF](../figs/lk_variogram_support.pdf) | [PNG](../figs/lk_variogram_support.png) | [Text](../figs/lk_variogram_support_caption.txt) |
| Robust and fixed-cohort sensitivity | [PDF](../figs/lk_variogram_sensitivity.pdf) | [PNG](../figs/lk_variogram_sensitivity.png) | [Text](../figs/lk_variogram_sensitivity_caption.txt) |
| Sampling and standardisation | [PDF](../figs/lk_variogram_sampling.pdf) | [PNG](../figs/lk_variogram_sampling.png) | [Text](../figs/lk_variogram_sampling_caption.txt) |

## Reproduction and provenance

```bash
conda activate bom_cases
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python scripts/analyse_lk_variograms.py --analysis-id spatial_structure_v1
```

The first calculation requires a fresh analysis directory. Full per-time
statistics, per-storm distance weights, selected feature geometries and
source metadata are saved outside the repository at
`~/data/alan/psteps_advect_data/runs/lk_variograms/spatial_structure_v1/`.
Collection-source snapshots and separate checksum-addressed analysis-source
snapshots accompany these results; refitting preserves earlier snapshots. The
[figure provenance](../figs/lk_variogram_provenance.json) records output hashes
and renderer identity. To refit from the cache without database access:

```bash
python scripts/analyse_lk_variograms.py --from-cache \
  ~/data/alan/psteps_advect_data/runs/lk_variograms/spatial_structure_v1
```

To rerender only, replace `--from-cache` with `--render-only`. No synthetic
configuration is recalibrated by this analysis. Cross-component covariance and
longitudinal/transverse vector structure are not fitted here; separate marginal
spatial fits do not establish independence of U and V.

## Follow-up q=2 scaling evaluation

The [model-independent structure-function analysis](lk_q2_scaling.md) examines
power laws directly in the existing empirical variogram, without fitting a
Matérn. It finds an approximately stable shared longer-range exponent:
$\zeta_2=0.5627$ over 30–100 km (bootstrap interval [0.5275, 0.5965]), with
similar estimates under longer-range endpoint changes. Shorter separations
have a steeper, changing slope; one power law over 5–100 km is inadequate.
The longer-range interval spans less than a decade. This supports proceeding
to a q-dependent scaling comparison over a fixed candidate interval, while
retaining the finite-range and LK-support qualifications. The q=2 result alone
does not establish simple scaling or calibrate a latent Matérn smoothness.

The subsequent [moment-order sweep](lk_q_sweep.md) finds concave exponent
behaviour over q=1–4, already present for q=1–3. This constrains how the
observed structure should be described, while leaving the preferred shared
isotropic covariance family unchanged. A Gaussian latent Matérn assumption
and the LK observation process should be assessed jointly in known-truth
synthetic trials before adding generator complexity.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
