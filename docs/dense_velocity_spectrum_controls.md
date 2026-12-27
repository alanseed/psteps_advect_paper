# Finite-domain power spectra of reconstructed velocity fields

## Finding

A separable Hann taper gave the most consistent recovery of the prescribed power-law slope across these reference crops. Under the same estimator, noise-free sampling at observed LK locations followed by the Sydney ordinary-kriging procedure substantially reduced power and steepened the reconstructed spectra. The untapered slope can lie close to the reference even when the spectrum has strong grid-axis peaks.

## Design

We generated 16 independent scalar Gaussian velocity fields at each of three power-density exponents, $\beta=2.0,2.7,3.4$. Each field was generated on a periodic 750 km square grid at 1 km spacing, with zero DC, expected variance one and expected modal power proportional to $k^{-\beta}$. A central 250 km crop supplied the finite-domain reference. Components were exchangeable in this control. Pairing used the identical crop for every geometry and estimator.

We selected six real geometries from the corrected Sydney source inventory. Within five-percentile-wide accepted-count strata centred at the 10th, 50th and 90th percentiles, we drew 32 candidates per stratum and ranked them by occupied 25 km square cells. We took the fourth and twenty-ninth entries in ascending order. The six selected times spanned 44–301 vectors and 13–72 of the 100 cells. These are contrasting examples with equal representation in the experiment. They do not estimate the frequency of such conditions in the catalogue.

At each location we bilinearly sampled the known crop and predicted a dense field with the archived Sydney Matérn ordinary-kriging configuration, including its fixed nugget-to-sill ratio of 0.7722. There was no additional observation error, LK retrieval or rainfall masking. This produced 288 reconstructions from 48 independent crops.

## Estimators

We compared an untapered transform, a separable Tukey taper with $\alpha=0.25$, and a separable Hann taper. For a field $u$, taper $w$ and $M=250^2$ pixels, we removed the window-weighted mean $\bar u_w=\sum wu/\sum w$. The physical modal power was

$$
P_w=\frac{|\operatorname{FFT}[w(u-\bar u_w)]|^2}{M\sum w^2}.
$$

For comparisons of normalised shape we divided each spectrum by the unwindowed population variance of its own field. A nonuniform taper weights spatial regions differently, so total normalised power can vary by realisation. The exponent is invariant to scalar normalisation. Full-plane mode powers were averaged within the rainfall estimator's native logarithmic radial bins. There was no padding. The native regression uses equal bin weights over 87 centres from 2.59 to 82.54 km. The axis diagnostic measures the median peak above interpolated neighbouring bins for axis-containing bins at 10–50 km. The analytical parent target averages the expected power of the Fourier modes actually present in each crop bin and includes the conversion to per-mode crop power.

## Results

Full-band slope RMSE across the 16 independent reference crops per exponent:

| Prescribed exponent | Untapered | Tukey | Hann |
|---:|---:|---:|---:|
| 2.0 | 0.05 | 0.06 | 0.10 |
| 2.7 | 0.06 | 0.06 | 0.09 |
| 3.4 | 0.54 | 0.17 | 0.09 |

The Hann median reference slopes were 1.93, 2.68 and 3.37. For the same inputs, the ranges of geometry-specific median reconstructed Hann slopes were 4.46–4.55, 4.60–4.76 and 4.70–4.86. The responses overlap for the latter two exponents. The geometry-specific medians reuse the same 16 crops and are dependent.

For $\beta=2.7$, the median untapered reconstructed axis peak was 5.70–8.72 dB across the geometries. Tukey reduced it to 0.26–0.83 dB and Hann to −0.18 to 0.05 dB. The untapered reconstructed median slopes were 2.66–3.04 despite the power distortion.

Median reconstructed variance divided by crop variance ranged from 0.044 to 0.470 at $\beta=2.7$. Power loss persisted after separate variance normalisation. The table shows Hann reconstruction/crop power ratios in dB. We calculated paired log ratios for each crop and bin, then took the median over bins in each band and over realisations for each geometry. The limits are the lowest and highest geometry medians. Band endpoints are nominal and include only native fit bins.

| Wavelength band (km) | Physical power ratio (dB) | Variance-normalised power ratio (dB) |
|---|---:|---:|
| 40–85 | −30.2 to −11.3 | −16.7 to −3.6 |
| 20–40 | −39.1 to −19.9 | −26.4 to −14.3 |
| 10–20 | −47.7 to −27.8 | −33.7 to −21.4 |
| 5–10 | −53.3 to −33.0 | −39.0 to −27.0 |
| 2.5–5 | −56.2 to −35.5 | −41.8 to −29.5 |

## Implication for the Sydney analysis

Adopt the separable two-dimensional Hann taper with window-weighted centring and the power correction above for primary spectral estimates of dense velocity fields, including synthetic and reconstructed grids. Use Tukey for sensitivity to spatial weighting and the untapered estimate for rainfall-method comparison. Apply the Hann taper when measuring the spectrum. Use the original velocity field for transport. On a steep reference field Hann suppressed leakage with the smallest slope RMSE, while performance was comparable in absolute terms on the other reference fields. The weighting towards the domain centre matters when LK support is uneven.

Use 2.59–82.54 km as a common *display and comparison* interval. None of the five tested bands established reliable recovery of both spectral amplitude and shape for the reconstructed fields across geometries. For example, the shortest-band reconstructed slope under Hann was 2.66–2.78 for input 2.7, yet its normalised power was at least 29 dB below the crop. At longer wavelengths results were closer in amplitude but varied strongly by geometry. A single fitted exponent across the interval is a method-specific descriptive statistic. It is unsuitable here as a calibration of a latent velocity exponent. Plot the observed curves before deciding whether a slope summary is informative for the Sydney data.

The controls concern idealised isotropic fields, three exponents, six fixed geometries and the catalogue interpolation settings. The reference is available everywhere within each synthetic crop. A recorded dry rainfall pixel measures a known value, whereas a velocity between LK tracks must be predicted. These controls do not assess whether a different kriging regularisation would recover more power.

## Verification and outputs

The experiment checked source payload hashes, Parseval energy for every tapered transform, production-API agreement for two component predictions at every geometry and exponent, and agreement of the untapered radial spectra with the native rainfall estimator for one realisation per geometry and exponent. The output contains the geometry coordinates and identities, settings, seed in copied source, per-realisation spectra and statistics, fit summaries, wavelength and band comparisons, and file hashes.

[Experiment figure](../results/dense_velocity_spectrum_controls_v1/wavelength_comparison.pdf). The upper panels compare ensemble-mean physical crop power to the analytical parent target. Lower panels show the median paired ratio of variance-normalised Hann reconstruction power to crop power at each wavelength. Colours identify count strata and line styles identify coverage within strata.

[Experiment code](../scripts/dense_velocity_spectrum_controls.py) and [summary code](../scripts/summarise_dense_velocity_spectrum_controls.py). Run both in that order in the bom_cases environment, with one BLAS thread. Cached geometry coordinates allow replay without fetching the sparse payloads.
