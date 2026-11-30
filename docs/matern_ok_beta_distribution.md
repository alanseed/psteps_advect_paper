# Effective beta of the Sydney Matérn/OK fields

Analysis date: 26 November 2026. All times are UTC. This calculation uses the
standard rainfall spectral estimator directly for consistency with earlier rain
field modelling. It supersedes the custom annular/Hann calculation initially
reported in `syd_2025_matern_ok_beta_v1`; that archive is retained as provenance,
not as the primary estimate.

## Method and conventions

For each U and V field, call
[`power_spectrum_1D`](../../../wrnz/pysteps_param/src/pysteps_param/rain_stats_compute.py)
with `scale_break=None`. No taper, new annular bins, vector-power pooling or
additional detrending is introduced. The routine subtracts the mean and divides
by standard deviation, computes a real FFT, and radially averages squared
amplitudes with conjugate-frequency multiplicities. It uses its own logarithmic
bin edges, arithmetic frequency-bin centres, and regression interval unchanged.
It averages density within rings rather than summing annular energy.

The returned rainfall-model beta is a **signed slope**:

$$
P(k) \propto k^{\beta_{\mathrm{native}}}.
$$

For comparison with E2's positive roughness exponent, convert each estimate
before calculating percentiles:

$$
\beta_{\mathrm{E2}}=-\beta_{\mathrm{native}}.
$$

Here $k$ is radial frequency in cycles/km on the 1-km grid. Percentile order
reverses under this sign conversion; simply negating a reported P05 would give
the positive-exponent P95. Both distributions are stored explicitly.

The default fit uses the native `start_idx=2` and upper-frequency cutoff
`10 log10(k) < -4`. On this 250 × 250 grid, 87 populated regression bins span
wavelength-bin centres **2.5850–82.5373 km**. This is the exact standard-method
result, including its short wavelengths.

For the previously discussed exclusion of higher frequencies, also fit a
single equal-bin straight line to the **same returned radial spectrum**, using
only native regression bins with wavelength centres in 20–100 km. Thirty bins
remain, spanning **20.2104–82.5373 km**. This is a labelled band restriction,
not a replacement spectral estimator. No scale break is fitted in either case.

The standard routine returns no model for standard deviation below 0.1, which
here means **0.1 m/s**. Preserve that rule without rescaling low-variance fields
to force their inclusion. Missing fields and ineligible components have no beta.
There is no additional fit-quality filtering. Report U and V separately rather
than introducing a nonstandard combined-vector spectrum.

## Inputs and weighting

Use all 107 storms in `syd_2025_matern_ok_motion_v1`, following the cases
[correction acceptance](../../pysteps_param_bom_cases/docs/matern_ok_motion_correction.md).
The accepted LK observations were unchanged; the dense fields use Matérn
covariance and Ordinary Kriging. Lagrangian parameters were explicitly retained
and are not inputs here. Each corrected int16 checkpoint field is decoded at
0.01 m/s and verified against its checksum. The original source catalogue supplies
only storm/time identity; its old IDW motion statistics are not used.

Report P05, P25, P50, P75 and P95 with:

- **Equal storm weighting:** every eligible storm has total weight one, spread
  equally across its eligible fields; use the inverse weighted empirical CDF.
  This is the primary guide for E2's storm-environment choices.
- **Equal time weighting:** every eligible five-minute field has equal weight;
  use NumPy linear sample quantiles.
- **Storm medians:** take each storm's median first, then ordinary sample
  quantiles of the storm medians.

These are descriptive spreads, not confidence intervals. Temporal correlation,
kriging regularity, observation error, sparse support and Fourier boundary
behaviour all affect the results. Matching the rainfall estimator makes the
calculation consistent; it does not turn a reconstructed-field slope into an
independent estimate of latent beta.

## Results

All **23,134 catalogue records** are accounted for: 23,112 available fields,
22 missing outcomes and 107 storms. The native low-variance rule excludes
25 available U components and 24 V components, leaving **23,087 U** and
**23,088 V** estimates, each spanning all 107 storms.

Standard routine, default regression interval, **equal storm weighting**,
positive E2 exponent:

| Component | P05 | Q1 / P25 | Median / P50 | Q3 / P75 | P95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| U | 2.2609 | 2.5484 | 2.7359 | 2.9207 | 3.1957 |
| V | 2.3175 | 2.5695 | 2.7543 | 2.9406 | 3.2229 |

The same results in the routine's **signed-slope convention**, with percentile
order calculated in that convention:

| Component | P05 | Q1 / P25 | Median / P50 | Q3 / P75 | P95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| U | -3.1957 | -2.9207 | -2.7359 | -2.5484 | -2.2609 |
| V | -3.2229 | -2.9406 | -2.7543 | -2.5695 | -2.3175 |

Higher-frequency exclusion: **same standard radial spectra**, restricted to
20–100 km, equal storm weights, positive E2 exponent:

| Component | P05 | Q1 / P25 | Median / P50 | Q3 / P75 | P95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| U | 3.8505 | 4.2035 | 4.4723 | 4.7460 | 5.1395 |
| V | 3.8425 | 4.2110 | 4.4899 | 4.7618 | 5.1321 |

For comparison, the default-fit positive exponents with **equal time weights**:

| Component | P05 | Q1 / P25 | Median / P50 | Q3 / P75 | P95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| U | 2.2559 | 2.5289 | 2.7135 | 2.8967 | 3.1830 |
| V | 2.2852 | 2.5443 | 2.7275 | 2.9140 | 3.1957 |

Distribution of **107 storm medians**, default-fit positive exponents:

| Component | P05 | Q1 / P25 | Median / P50 | Q3 / P75 | P95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| U | 2.4323 | 2.6338 | 2.7323 | 2.8217 | 2.9275 |
| V | 2.4838 | 2.6664 | 2.7558 | 2.8553 | 2.9982 |

Median per-time fit $R^2$ is 0.8225 (U) and 0.8258 (V) for the default interval,
versus 0.6099 and 0.6188 for the restricted interval. The restricted fits are
both steeper and less well represented by a single line. All components that
meet the native variance threshold are retained, regardless of fit quality.

**E2 implication:** under the standard default fit, 2.7 is near the median and
2.3–3.1 provides a useful qualitative lower-to-upper challenge range. This does
not validate those values as latent-motion quantiles: the coarse-band slopes
are substantially steeper, and the dense fields include interpolation and
boundary effects. Keep the proposed E2 values as prescribed sensitivity levels,
with this empirical context and explicit fitting-range dependence.

## Reproduction and evidence

Use [`motion_beta_distribution.py`](../src/psteps_advect/motion_beta_distribution.py)
in the `bom_cases` environment:

```bash
python -m psteps_advect.motion_beta_distribution \
  --source /home/alanseed/data/alan/psteps_advect_data/runs/motion_reconstruction/syd_2025_matern_ok_motion_v1 \
  --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/motion_beta/syd_2025_matern_ok_beta_standard_v2
```

The output directory must be new. It contains per-time signed and positive beta
estimates and fit diagnostics, percentile summaries, experiment settings,
software identity, analysis source, and the exact rainfall-estimator source and
its checksum. The corrected motion source and earlier analysis archive remain
unchanged.

Validation: all corrected-field checksums and the complete source inventory
matched. On six sampled fields, the component eligibility decisions and default
slopes matched direct standard-API calls exactly; independent SciPy regression
reproduced the restricted-band slopes within $10^{-12}$. All equal-time
quantiles were independently recalculated from the exported CSV and matched the
summary. The source rainfall-estimator checksum was unchanged after execution.
The earlier six-field native BOM/checkpoint parity check is referenced by path
and checksum in `analysis_verification.json`; the motion inputs were unchanged.

Four focused tests passed: constant-field exclusion, direct API identity and
low-variance eligibility, recovery of a known power-density slope, and unequal
storm weighting with missing values. No E2 advected-rainfall pairs were generated.

## Publication figure: 29 November 2026

The two-panel greyscale [figure](../figs/motion_power_spectra_2025.pdf) shows
the equal-storm-weighted pointwise median spectrum separately for $U$ and $V$.
Its [editable caption](../figs/motion_power_spectra_2025_caption.txt) accompanies
the figure. The dashed reference uses the median of individual positive-beta
estimates, not a regression on the median spectrum. Grey envelopes show the
pointwise equal-storm-weighted 25th–75th percentiles of the observed reconstructed
spectral power, describing variability across the spectra rather than fitted
slopes or confidence intervals. The horizontal axis is wavelength in km,
decreasing from left to right on a logarithmic scale. The reference amplitude
is selected by least squares in log power for the median-beta reference.
Reference curves are displayed only over the native
regression interval, with the observed spectrum also shown outside it down to
the axial Nyquist wavelength of 2 km.

The smooth reconstructed structure and steeper spectra at wavelengths above
approximately 20 km are affected by interpolating sparse LK features onto a
regular grid. That contribution cannot readily be separated from the motion
structure. The coarse-band fit is therefore not used to infer a latent beta or
to correct the displayed spectrum. The figure retains the standard estimator
without tapering or alternative radial bins.

Following comparison with `psteps_param_paper/workflows/illustrate_power_spectra.py`
and `workflows/summarize_power_spectra.py`, the displayed power uses the same
Parseval normalisation: for $M=250\times250$ pixels and a zero-mean,
unit-variance dense component grid $z$, the mode power is
$|\mathrm{FFT}(z)|^2/M^2$. The sum over the complete Fourier plane is one;
radial means do not themselves sum to one. The native API's cached decibel
power is reduced by $20\log_{10}(M)$ before aggregation. This is a constant
scaling, so it changes neither spectral shape nor beta. Only frequencies at
or below 0.5 cycles/km are displayed, matching the rainfall paper and excluding
the previously displayed sub-2-km corner modes. No taper or visual smoothing
has been introduced.

The rainfall population workflow weights individual fields equally and uses
0.1-dB histogram approximations to its quantiles; this motion figure retains
the agreed equal-storm weighting and exact weighted empirical quantiles.
Its dashed line retains the median of individual-field beta estimates, while
the rainfall population figure fits its median spectrum. These are explicit
aggregation/model-summary differences, not differences in the grid-level FFT.

Reproduce using the `bom_cases` environment:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
  /home/alanseed/miniconda3/envs/bom_cases/bin/python \
  scripts/figure_motion_power_spectra.py --workers 8
```

The initial calculation requires a new `data/motion_power_spectra_2025_v1/`
directory in this checkout. This ignored derived cache stores all returned
spectra, positive slopes, field/storm identities, copied analysis and estimator
sources, and a verification record. It does not modify the source archive or
MongoDB. Every available field is checksum-verified and its eligibility and
slope compared with the previous per-time CSV. The entire checkpoint inventory
must match the previous analysis. Missing outcomes remain missing.

Use `--render-only` to redraw from the completed cache without recalculating
the spectra. Outputs under `figs/motion_power_spectra_2025*` include PDF,
400-dpi PNG, editable SVG, caption text, plotted-curve CSV and provenance JSON.
The provenance records the exact fit limits, shading definition, source identities,
eligibility counts and checksums of the figure products.

Completed checks: all 23,112 field checksums and the full checkpoint inventory
matched; regenerated component eligibility and beta estimates agreed exactly
with the earlier CSV (maximum beta difference zero). Independent CDF-inequality
checks verified every plotted observed 25th, 50th and 75th percentile bin;
wavelength values decrease from left to right. Regression of the
reference curves recovered their declared positive beta values within
$10^{-12}$. The 2880 × 1400 PNG has identical RGB channels throughout. A visual
inspection confirmed readable labels and legends; the native spectral
oscillations and high-frequency behaviour are retained without cosmetic
smoothing. These checks are recorded in
`figs/motion_power_spectra_2025_validation.json`.

Rainfall-paper consistency was checked directly with that paper's
`radial_spectrum` function on six evenly spaced available dense fields
(12 component grids). The full-plane normalised power sums were one to
floating-point precision. Displayed radial powers agreed with the corrected
native-API spectra after division by $M^2$, with maximum relative discrepancy
below $7\times10^{-10}$. The same radial oscillations occur with the rainfall
paper's routine on these motion inputs; normalisation changes their amplitude
scale but not their shape. Re-run this parity comparison and all plotted
quantile checks using:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
  /home/alanseed/miniconda3/envs/bom_cases/bin/python \
  scripts/verify_motion_power_spectra.py
```

The subsequent [interpolation audit](motion_interpolation_audit.md) compares
three full-grid reconstructions with an independent direct-kernel solver and
includes a noise-free known-truth sampling control. It finds no implementation
error in those cases, but reproduces the spectral oscillations after kriging
the known truth. This strengthens the interpretation of beta as a descriptor
of the reconstruction and its finite-domain Fourier analysis.
