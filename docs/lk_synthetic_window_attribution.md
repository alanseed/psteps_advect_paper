# Synthetic attribution of the LK spatial transition

The observed change in the second-order structure function around 20–40 km
motivates a controlled synthetic test. The 30 km endpoint in the observational
fits is an exploratory analysis boundary, not an estimated change point. This
experiment asks whether LK processing can produce a similar transition when the
prescribed motion has a single spectral power law. It concerns apparent rainfall
motion, including pattern evolution; it does not estimate wind velocity or tune
LK parameters.

## Selection of the rainfall environment

[The selection script](../scripts/select_synthetic_lk_case.py) reads the completed
`syd_2025_fixed_lk_v1` and `syd_2025_fields_v1` runs in `BOM_advection`. The
107 storms each supply one median feature count and one median WAR, regardless
of duration. Detected Shi–Tomasi features, before tracking success or outlier
filtering, define density. WAR uses rain rate at least 1 mm/h and the entire
250×250-pixel domain as denominator.

The upper-tercile boundaries are 138.667 detected features and WAR 0.117579.
Among storms in both upper terciles, additional requirements are at least 95%
valid LK pairs, less than 5% of frames at the 1,000-corner cap, lower-quartile
feature count at least 100, and a broad feature footprint. Nine deterministically
evenly spaced valid times assess the latter: median x/y spans at least 150 km,
median occupancy of at least 30 of the 100 25-km tiles, and at least 30 detected
feature pairs in every separation interval 5–10, 10–20, 20–30, 30–50, 50–75 and
75–100 km at every sampled time. These are exploratory selection criteria, fixed
before the synthetic outcomes. Nine samples screen geometry; they do not certify
every frame. Among ten eligible storms, minimise squared distance to the 75th
percentile on both equal-storm midrank axes; storm ID breaks ties.

The selected storm is **29 April 2025, 00:55–23:25 UTC**, ID
`6b02748b146d6af5e47fae33`, with 271 consecutive valid pairs:

| Descriptor | Value |
|---|---:|
| Median detected / accepted features | 160 / 157 |
| Lower-quartile detected features | 131 |
| Median WAR | 0.135536 |
| Detected-count / WAR midrank | 0.7897 / 0.7523 |
| Frames reaching the feature cap | 0 |
| Median sampled x / y span | 230 / 239 km |
| Median occupied 25-km tiles | 41 of 100 |
| Minimum sampled separation-bin pair count | 39 |

The rainfall parameter vector is one **coherent observed field**, rather than
independently combining marginal medians. Within the selected storm, minimise
squared distance to the median in the within-storm midranks of latent dBR mean,
latent dBR standard deviation, WAR and both rainfall spectral slopes; earliest
time breaks ties. The resulting field is **29 April 18:25 UTC**:

| Parameter | Observed source value |
|---|---:|
| WAR | 0.128928 |
| Latent dBR mean | 3.429629 |
| Latent dBR standard deviation | 4.651463 |
| Rainfall low-frequency slope, beta1 | −1.792915 |
| Rainfall high-frequency slope, beta2 | −3.114863 |
| Rainfall spectral break | 15 km |

The existing generator resolves these values through its documented generation
QA and inverse calibration. The complete resolved parameter document is saved in
each member file. For this source, generation QA resolves the active mean and
standard deviation to 5.050438 and 3.536908 dBR; the rainfall spectral slopes and
WAR remain as above. These generation-stage moments differ from the source
lower-truncated fit and are not reported as new observed estimates. The parent-domain rainfall marginal is the generation target;
the central crop need not reproduce that target exactly in each realisation.
The observed field supplies rainfall texture and marginal conditions; it is not
replayed as a truth-bearing synthetic event.

## Controlled design

[The experiment configuration](../configs/experiments/lk_window_attribution_v1.json)
and [runner](../scripts/run_synthetic_lk_attribution.py) implement a file-only
pilot, with no writes to either BOM database. Six independent member seeds are
specified before examining results. Each has one five-minute pair in each of two
conditions. Correlated frames are not treated as independent replicates.

The previously developed stochastic-event generator is reused from the
classified-advection experiment. Its source is copied into the external run
archive and checked against the configuration's SHA256. The runner imports that
snapshot explicitly; database-publishing functions are never called. Native
`pysteps_param` supplies the calibrated rainfall generator and sparse LK stages.
The execution manifest records participating source hashes and package versions.

Generate independent isotropic Gaussian U and V components with a single
full-plane spectral-density exponent $\beta=2.562662$ at every resolved nonzero
frequency, extrapolated to the grid Nyquist. This is an exploratory choice based
on the observed longer-range $\zeta_2+2$, not an independently calibrated latent
motion model. There is **no imposed 30-km motion-spectrum break**. Finite parent
size, the grid Nyquist and central cropping still affect realised structure.
The 1,000×1,000-pixel parent is normalised to the selected storm's median
accepted component means $(4.2191,3.4162)$ m/s and standard deviations
$(2.1479,2.0503)$ m/s. Observed component variance includes LK and evolution
contributions, so these amplitudes are experimental conditions, not estimates
of error-free underlying velocity. Component independence is an explicit trial
assumption, not an observational finding. The central 250×250 km uses the
existing 1-km custom Bureau Albers coordinates; no EPSG identifier is invented.

Generate rain using the existing calibrated model, seven cascades and AR2
configuration, including its explicit synthetic temporal law and 24-step burn-in
on the parent. The two conditions fork from exactly the same post-burn-in rain:

1. **Transport only:** apply one semi-Lagrangian step to the transformed dBR
   image, with no subsequent intensity evolution or marginal renormalisation.
   This is the log-intensity tracer seen by LK; it is not a conservative
   rain-volume transport experiment.
2. **Rainfall evolution:** apply the existing cascade AR2 update, transport and
   calibrated marginal normalisation, including seeded innovations.

The second condition's growth and decay affect apparent motion; departures from
prescribed transport are not automatically algorithmic error. The first
condition isolates tracking plus numerical rendering effects. Bilinear transport
itself changes small-scale texture; it is not a perfect continuous material
experiment. Rainfall retains its 15-km spectral break, which is a separate
possible source of tracking-scale behaviour.

### Pyramid control

Direct inspection of the installed OpenCV build shows that a 250-pixel image
supports maximum pyramid level 3 with 15- and 31-pixel windows, but only level 2
with a 61-pixel window. A nominally fixed `nr_levels=3` would confound window
size and available depth. The primary comparison therefore fixes maximum level
**2** for windows **15, 31 and 61 pixels**. A **31-pixel, maximum-level-3** run
retains the operational baseline as a separate control. Levels are zero based.
Other settings match the frozen observed run: 1,000 corners, quality 0.025,
minimum spacing 5 pixels, minimum eigenvalue threshold $3\times10^{-5}$,
3-pixel morphological opening, outlier threshold 3.5 and neighbourhood size 20.
No declustering or dense interpolation enters these diagnostics.

Each member/condition uses identical source detections across all settings,
verified by exact coordinate equality. Analyse both each setting's own tracked
and accepted samples, plus the exact intersection of successful tracks across
**all four** settings. A common-accepted intersection is archived as a further
sensitivity. This separates changing vector locations from changes in the
estimated vectors; all four settings influence common-sample eligibility.

### Truth and spatial diagnostics

Save both the prescribed Eulerian component grids and the effective transport
velocity. For the latter, invert the exact numerical destination-to-source map
used by the semi-Lagrangian renderer; divide its forward displacement by 300 s.
Require an inversion residual below $10^{-4}$ pixels at every target grid point.
Local prescribed velocity times timestep is not assumed to equal finite-interval
transport displacement. This distinction matters for a spatially variable field.
Bilinear sampling supplies co-located references at LK source locations, with
x eastward and array rows increasing projected northing.

Estimate component-wise standardised $S_2(h)$ using the observational lag bins
and minimum support: 20 vectors per sample and 30 unordered pairs per bin.
Standard deviations use `ddof=0`. Average U/V equally and members equally.
Calculate full-grid truth from all grid-point pairs using nonperiodic FFT
correlations, avoiding an interpolated LK field. The primary figure compares common-accepted-track
LK structure with transport truth at the same points and with full-grid truth;
a companion figure retains common successful tracks before outlier removal.
The ratio to sampled truth removes much of the feature-location effect, but
separate standardisation means it measures shape rather than physical variance.
Physical-unit transport-reference RMSE and bias are archived separately.

Descriptive power laws over 5–30 and 30–100 km use equal log-bin residuals and
actual within-bin separation quadrature, matching the observational estimator.
The two slopes summarise curvature; this pilot does not fit a change point or
perform a formal rejection test. A transition cannot be attributed to LK simply
because a prescribed spectral power law was used: first inspect realised
full-grid truth, sampled truth and the paired differences across windows.
Six members support qualitative assessment; more independent members and
rainfall environments would be needed for a robust attribution claim.

## Reproduction and archived outputs

External archive:
`~/data/alan/psteps_advect_data/runs/synthetic_lk/window_attribution_v1/`.
It contains all 107 storm rankings (CSV/JSON), the selection manifest with sampled
payload hashes, frozen configuration and generator source, per-member images and
motion grids, source detections/tracks/outlier flags, seeds, resolved generation
parameters, checksums, standardised structure functions, metrics and summaries.
Member NPZ files are written atomically and verified before reuse. Execution
identity prevents silently resuming with changed participating sources or
configuration. A new experiment requires a new archive and configuration.

```bash
# Completed selection and initial configuration; do not repeat in the same archive.
conda run --no-capture-output -n bom_cases python scripts/select_synthetic_lk_case.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/run_synthetic_lk_attribution.py --configure

# Resume existing immutable member files, or reproduce extraction and figures.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/run_synthetic_lk_attribution.py

# Produce both presentation figures and independent archive validation.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/summarise_synthetic_lk_attribution.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/verify_synthetic_lk_attribution.py
```

The primary common-accepted figure is
[PDF](../figs/lk_synthetic_window_attribution_accepted.pdf) /
[400-dpi PNG](../figs/lk_synthetic_window_attribution_accepted.png), with its
[caption](../figs/lk_synthetic_window_attribution_accepted_caption.txt).
The companion common-tracked figure is [PDF](../figs/lk_synthetic_window_attribution.pdf) /
[400-dpi PNG](../figs/lk_synthetic_window_attribution.png), with a separate
[caption](../figs/lk_synthetic_window_attribution_caption.txt) and
[provenance](../figs/lk_synthetic_window_attribution_provenance.json).


## Pilot findings: 23 November 2026

**The experiment demonstrates window-dependent suppression of short-scale
structure, including in the transport-only condition.** It supports a tracking
contribution to the observational transition, but does not establish that the
entire observed 20–40 km transition is an LK artefact or identify a universal
30-km break.

Six independent members produced 12 image pairs and 48 tracking runs. Common
accepted populations contain 334–562 vectors for transport-only and 345–562 for
evolving rain. All bins used in the 5–100 km diagnostics meet support requirements
in every member. The unused 0–5 km bin can be unsupported because feature
spacing is constrained; missing estimates stay missing. Initial crop WAR ranges
from 0.051264 to 0.191952 (about 5.1–19.2%), illustrating substantial finite-crop
variation around the common parent target. No member was selected or discarded
according to its outcome.

The table reports equal-member mean component RMSE relative to effective
transport truth and descriptive exponents of the **aggregate** common-accepted
standardised structure functions. These are not independent-event confidence
intervals, optimised parameter choices, or estimated motion-spectrum breaks.
For evolving rain, transport-reference RMSE includes apparent pattern changes
associated with growth/decay as well as tracking departures.

| Condition | Window / max level | Common accepted n (range) | Transport-reference RMSE (m/s) | Short / long exponent |
|---|---:|---:|---:|---:|
| transport_only | 15 / 2 | 334–562 | 3.104 | 0.744 / 0.637 |
| transport_only | 31 / 2 | 334–562 | 0.816 | 1.572 / 1.022 |
| transport_only | 61 / 2 | 334–562 | 0.950 | 1.680 / 1.598 |
| transport_only | 31 / 3 | 334–562 | 0.816 | 1.572 / 1.022 |
| evolving | 15 / 2 | 345–562 | 1.862 | 0.752 / 0.511 |
| evolving | 31 / 2 | 345–562 | 0.937 | 1.398 / 0.885 |
| evolving | 61 / 2 | 345–562 | 0.992 | 1.516 / 1.497 |
| evolving | 31 / 3 | 345–562 | 0.937 | 1.398 / 0.885 |

The realised full-grid prescribed-velocity exponents are 0.661 over 5–30 km and
0.697 over 30–100 km, despite an input spectral exponent of 2.562662. Effective
finite-interval transport truth gives 0.751 and 0.730. Thus the nominal
$\beta-2$ asymptotic relation must not be substituted for the actual realised
reference on this finite grid, crop and transport scheme. At the common accepted
feature locations, transport-truth exponents are about 0.748/0.725 (transport
condition) and 0.745/0.724 (evolving condition). Sampling alone causes little
change here compared with the much larger LK changes.

For the 31-pixel window under transport only, LK/sample-truth standardised
$S_2$ ratios are 0.228 at 5–10 km, 0.559 at 20–25 km, 0.706 at 30–35 km and
0.955 at 80–90 km. For the 61-pixel window the corresponding values are
0.092, 0.252, 0.373 and 0.909. The larger window pushes the approach to truth
towards longer separations. These are shape ratios after separate
standardisation; they are not fractions of physical velocity variance.
The operational 31-pixel/level-3 control closely matches the 31-pixel/level-2
run in this pilot, including the displayed exponents and RMSE to three decimals.
This suggests that the observed window effect here is not principally due to
the additional pyramid level.

The 15-pixel curve lies above sampled truth at short separations rather than
showing the same smoothing. Its six common-accepted transport-reference RMSEs
are 0.972, 0.828, 0.722, 1.025, 9.593 and 5.484 m/s. Large departures in two
members survive the local outlier filter and raise the mean to 3.104 m/s. This
also shows why matching a standardised scaling exponent alone would be an
inadequate tracking validation. The companion common-tracked figure retains the
additional effects removed by outlier filtering. This pilot does not recommend
changing the fixed operational window.

Rainfall evolution increases short-scale structure relative to the
transport-only 31/61-pixel cases. At 31 pixels its short/long exponents are
1.398/0.885 rather than 1.572/1.022. Evolution therefore changes the measured
spatial structure, but the window-dependent suppression is already present
without it. The result concerns apparent rainfall motion; it is not a claim
about wind covariance or an error-free decomposition of observed motion.

The present evidence justifies treating LK's spatial response as a material
part of any subsequent inference about latent motion scaling. A defensible next
stage would assess independent seeds and additional rainfall textures, retaining
paired truth comparisons and explicit tracking failures. A claim about the
specific observed transition would also need agreement in realised truth,
feature geometry and the scale-dependent response, rather than a nominal
window-size coincidence. The rainfall generator's 15-km spectral break remains
a separate experimental condition that this pilot has not varied.

## Validation

The repository suite passes **64 tests**, including five new checks of numerical
transport-map inversion against known translation/shear, exact feature-identity
matching, full-grid FFT structure functions against directly enumerated grid
pairs, standardisation invariance and missing support. Selection was repeated
independently and reproduced exactly. The archive verification checks every
member checksum, finite image/truth grids, identical detections across settings,
common-track counts independently reconstructed from coordinate intersections,
all fitted-bin support, numerical inversion residuals and available pyramid
levels. The maximum inversion residual is below $10^{-4}$ pixels. A source ZIP
and per-source hashes retain the current participating Python implementations.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
