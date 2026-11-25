# Affine inverse calibration: method and findings

## Purpose and interpretation

Implement the proposed affine correction of recovered spectral exponent,

$$
\beta_{\mathrm{corrected}} = a + b\widehat\beta_{\mathrm{raw}}.
$$

This calibrates a parameter estimator; it does not change the Gaussian motion
filter, LK settings or the forward relationship between input beta and observed
standardised structure function. In particular it cannot repair the observed
curve or physical component-spread mismatches reported in the
[staged generator study](staged_latent_advection_generator.md).

The [implementation](../src/psteps_advect/affine_inverse.py) provides
`fit_affine`, `apply_affine` and an independently seeded simulation runner.
The public application function returns an unavailable value for boundary
estimates or raw estimates outside the uncensored anchor range. No extrapolated
estimate is silently supplied to the generator. The existing candidate adoption
guard remains in effect; no accepted generator is exported by this analysis.

## Bias-calibration data

Reuse the previous 320-pair study's recovery results as **bias-calibration data**.
They cease to provide independent validation of the corrected estimator.
The beta = 2.3 recovery hit the lower search boundary at 2.2. Treat it as censored
and exclude it from ordinary least-squares anchors. Fit prescribed beta against
recovered beta using the two interior pairs:

| Prescribed beta | Raw recovery |
| --- | --- |
| 2.7 | 2.4326557494 |
| 3.1 | 2.7091610422 |

This gives

$$
\beta_{\mathrm{corrected}}=-0.8191452939
 +1.4466269199\widehat\beta_{\mathrm{raw}}.
$$

Its local raw-estimate range is 2.432656–2.709161, corresponding to anchor
inputs 2.7–3.1. There are only two usable anchors and zero residual degrees of
freedom. Exact agreement at these anchors is a construction, not validation;
regression residuals cannot supply a credible uncertainty interval here.
The coefficients are conditional on the frozen rainfall environment, physical
motion amplitudes, LK implementation and finite forward ensemble. They do not
measure an LK-output spectral slope or establish a universal ratio adjustment.

## New simulation and support policy

The [configuration](../configs/experiments/transport_affine_v1.json) freezes the
correction before generating 32 new members at each input beta = 2.3, 2.7, 3.1:
96 image pairs and **32 independent rain/motion blocks**, paired across beta.
Use master seed 2026112305, validation namespace 1, disjoint from the original
master 2026112304 streams. Original classifier namespaces remain reserved.
Reuse the exact fresh-rain, transport-only protocol, fixed physical moments,
operational LK settings and numerical transport reference of Stage 1. Preserve
all outcomes; no seed redraw, truth-based rejection or rain-coverage selection.

Freeze the original seven forward curves and their checksum. Invert each new
ensemble median using the same equal-bin log-S2 objective and fixed 5–100-km
bins. Retain the original requirement of at least 24 supported members in each
bin. Separately compute a clearly labelled exploratory recovery if a nonempty
bin fails that threshold; this never turns a failed support check into passed
validation. An entirely unsupported bin still prevents fitting.

## Findings

All 96 new trials completed and their payloads remain archived. Several bins
have only 23 eligible members; others have 24–26. **Every beta condition fails
the predeclared fixed-bin support requirement.** The following numerical results
are exploratory, rather than successful independent validation:

| Input beta | Raw recovery | Affine recovery | Interpretation |
| --- | --- | --- | --- |
| 2.3 | 2.2000 | Unavailable | Boundary-censored |
| 2.7 | 2.5584 | 2.8820 | Within local anchor range |
| 3.1 | 3.0134 | Unavailable | Outside local anchor range |

At beta = 2.7, absolute error increases from 0.1416 to 0.1820 after correction.
Only one condition supports a local corrected estimate; averaging that error
must not be presented as recovery skill across all three inputs. The raw
beta = 3.1 estimate is substantially closer to its input than in the previous
ensemble (3.0134 versus 2.7092), showing that the earlier apparent recovery bias
was not a stable deterministic correction across these finite ensembles.
These results do not establish how much comes from finite-ensemble variation,
rainfall-support variability or forward-curve uncertainty. They do show that
this two-anchor affine adjustment is **not yet defensible for adoption**.
It remains implemented and available for explicit diagnostic use.

This leaves the original scientific conclusion unchanged: a numerical beta
correction alone has not established a latent generator that reproduces both
the observed spatial structure and physical spread. Further calibration should
characterise ensemble uncertainty and intended rainfall support before adopting
an estimator correction or using it to select classifier truth fields.

## Figures and reproducibility

[Variograms for the three input betas](../figs/transport_affine_variograms.pdf)
([PNG](../figs/transport_affine_variograms.png),
[caption](../figs/transport_affine_variograms_caption.txt)) compare full-grid
finite-interval transport truth with accepted LK estimates. Each field/component
uses its own population variance; U/V are equally averaged. Semivariance is
$\gamma(h)=S_2(h)/2$. Lines are ensemble medians; bands show pointwise 10th–90th
percentiles of individual realisations, **not confidence bands**. Truth uses all
32 members, whereas LK has bin-dependent support. Ordinary nonwrapping pairs
are used despite periodic latent generation. The full truth versus LK contrast
combines sampling and tracking effects; it does not isolate LK error.

[Exploratory recovery](../figs/transport_affine_recovery.pdf)
([PNG](../figs/transport_affine_recovery.png),
[caption](../figs/transport_affine_recovery_caption.txt)) shows raw and available
corrected results. Both figures are greyscale PDF/400-dpi PNG, with captions and
provenance sidecars.

The immutable trial archive is
`~/data/alan/psteps_advect_data/runs/lk_inverse/transport_affine_v1/`.
It contains configuration, original frozen forward curves, checksummed trials,
source snapshots, fitted correction, summary and analysis provenance. The
initial analysis stopped explicitly on inadequate support; subsequent analysis
preserves the gate and publishes exploratory results and figures. Generation
sources remain frozen under `source/`; the revised analysis source is recorded
separately under `analysis_source/`. No generated trials were altered or rerun.

```bash
# Regenerate analysis/figures from the existing checksummed trials.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/calibrate_affine_inverse.py --analyse-only

# New experiment: select a fresh archive; never overwrite an existing one.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 conda run --no-capture-output -n bom_cases \
  python scripts/calibrate_affine_inverse.py --configure --archive NEW_PATH --workers 4
```

A future new experiment must also choose an explicitly new random-stream policy
if it is intended as additional independent evidence: changing only the archive
path deliberately reproduces the configured seeds. No database writes occur.

## Verification

All **97 repository tests pass**, including affine censoring, rejection of
unidentified/reversed responses, range-limited application, disjoint paired
random streams, and preservation of failed support status despite an exploratory
fit. The archive audit verifies all 96 payload checksums, frozen generation and
analysis snapshots, disjoint streams, identical initial rain across paired beta
conditions, transport-reference convergence, and figure provenance. A separate
linear-system solve reproduces the affine coefficients. Explicit pair enumeration
in nine trials reproduces accepted-LK standardised S2 with maximum absolute
difference 1.44e-13. Both publication figures were visually inspected.

## Repository migration notice

This study originated in the Bureau cases checkout. Source paths and commands
above document that experiment; completed external archives remain immutable.
Use the [migration record](repository_migration.md) for current installation,
new-run paths and safe figure regeneration. Do not resume a pre-migration run
with renamed source files or replace its execution hashes.
