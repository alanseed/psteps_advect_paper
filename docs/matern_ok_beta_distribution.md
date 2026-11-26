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
