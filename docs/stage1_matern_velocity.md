# Stage 1. Matérn transport fields viewed through the Gaussian8 LK response

## Question and outcome

Can an isotropic Gaussian Matérn generator, observed through the established LK spatial response, reproduce the within-time standardised semivariograms of accepted Sydney LK vectors? The best candidate on the original development grid had $\nu=0.20$ and $\rho=100$ km. It improved the 30–100 km held-out score relative to using the observed sparse-fit parameters directly. We adopt this isotropic Matérn model ($\nu=0.20$, $\rho=100$ km) for the latent $U$ and $V$ fluctuations in the targeted E5 experiments. Use the Stage 1 FFT convention and central 250 km crop of a 750 km parent, with the physical component means and amplitudes specified by the E5 condition. The latent field drives transport directly. The unit-gain Gaussian response with $\sigma=8$ km applies when predicting the velocity that LK observes. The parameter search, finite parent size and component discrepancies limit inference about latent structure.

## Method

- The target was the empirical omnidirectional semivariogram from the Sydney 2025 catalogue. We retained the archived split of 86 development and 21 held-out storms. Each observed curve uses every eligible field in its split, separately for U and V, with equal valid-time weight within a lag bin. A field requires at least 20 accepted vectors and a bin requires 30 pairs. The short-lag comparison uses 5–30 km and the primary comparison uses 30–100 km.
- For computation, we drew two eligible times uniformly without replacement per storm. These gave 172 development and 42 held-out geometries, spanning 22–616 and 32–499 accepted locations respectively. Each simulated geometry was weighted by the eligible-time count in its storm divided by two, with a separate denominator per supported bin. The respective eligible-time counts before lag screening were 18,354 and 4,696.
- White Gaussian noise was FFT filtered on a periodic 750 km square lattice with 1 km pixels. The amplitude filter was proportional to $[2\nu/\rho^2+(2\pi f)^2]^{-(\nu+1)/2}$ for radial frequency $f$ in cycles/km. DC was removed and the expected parent variance set to one. The central 250 km square contained the observed locations. Applying the unit-gain separable Gaussian kernel ($\sigma=8$ km, truncated at $4\sigma$) on the parent before sampling supplied complete filter support around that square. Bilinear sampling used the archived accepted pixel coordinates. Each scalar realisation was divided by its own standard deviation across the sampled locations when calculating its semivariogram. Translation and physical amplitude cancel in this statistic.
- One shared marginal model was compared with both component targets. Two independent scalar fields per development geometry and 16 per held-out geometry were used, with common white noise across candidates. The 20 development candidates crossed $\nu=0.2,0.5,0.8802,1.5$ with $\rho=12,24,39.16,65,100$ km. The primary score was the square root of the equally weighted mean squared curve discrepancy across components and primary lag bins. The observed-fit starting values came from the full catalogue. They are a pre-existing comparator. New candidate selection used development data only.
- This controls the effect of the nominal response and observed sampling geometry. Synthetic fields are independent of the selected rain scenes. Spatially varying LK errors, feature selection in response to the new transport, rain evolution, gridded interpolation and component cross-covariance are outside this experiment. Values near the crop boundary use the generated parent halo. For native transport in a later experiment, validity will depend on the actual saved displacement and boundary support. Hann tapering is for dense spectral measurement. The comparison here uses sparse increments directly.

## Held-out results

| Candidate | Development RMSE, 30–100 km | Held-out RMSE, 30–100 km | Held-out U / V RMSE, 30–100 km | Held-out RMSE, 5–30 km |
|---|---:|---:|---:|---:|
| Sparse-fit starting values, $\nu=0.8802$, $\rho=39.16$ km | 0.1358 | 0.1106 | 0.1355 / 0.0780 | 0.0369 |
| Selected candidate, $\nu=0.20$, $\rho=100$ km | 0.0827 | 0.0542 | 0.0725 / 0.0249 | 0.0323 |

Resampling the 21 held-out storms together with their observed fields and simulated geometry summaries gave a paired 95% percentile interval of 0.0242–0.0656 for the reduction in primary RMSE (point estimate 0.0563, 2,000 draws). This conditions on the selected simulations and geometries. It excludes parameter-selection and additional simulation uncertainty. The observed U and V curves themselves differed by RMS 0.0614 over the primary lags.

At 7.5 km, the selected model gave 0.053, compared with 0.081 for observed U and 0.086 for observed V. These increments are measured after within-time, within-component scaling. Additional short-scale variation, including observation error, could contribute to this discrepancy. Its cause cannot be inferred from these curves alone.

As a geometry check, the observed curves calculated from only the 42 weighted held-out geometry times differed from the full held-out observations by RMS 0.0422 over the primary bins. The predicted-versus-observed RMSE on those same 42 times was 0.0757. This gives context for the precision attainable with the chosen geometry sample.

## Development-only boundary sensitivity

The original selection lay at both edges of its grid. Keeping the same development geometries and random draws, extending $\rho$ from 100 to 180 km at $\nu=0.2$ reduced primary RMSE from 0.0827 to 0.0762, while short-lag RMSE increased from 0.0365 to 0.0461. At $\nu=0.08$, $\rho=100$ km, the two scores were 0.0883 and 0.0108. This trade-off and the finite 750 km parent argue against a precise parameter claim. The original 100 km candidate remains the one evaluated on held-out storms. [Boundary sensitivity scores](../results/stage1_matern_velocity_v1/development_boundary_check/scores_0.csv)

## Reproduction and artifacts

In the bom_cases environment run the experiment and summary scripts with the worktree's src directory on PYTHONPATH. The development-only boundary check is a separate script. The archived inventory records UTC times, storm identifiers, row indices, weights and sparse payload hashes. The experiment checked the original field-statistics and summary hashes, the payload hash of every selected geometry, reproduction of the observed component semivariograms at all selected times, the finite Gaussian response against spatial convolution, and simulated increments against the repository estimator.

[Held-out figure](../results/stage1_matern_velocity_v1/heldout_semivariograms.pdf) · [Per-bin curves and pointwise paired intervals](../results/stage1_matern_velocity_v1/heldout_curves.csv) · [Development search](../results/stage1_matern_velocity_v1/scores_0.csv) · [Held-out score summary](../results/stage1_matern_velocity_v1/heldout_summary.json) · [Experiment implementation](../scripts/stage1_matern_velocity.py)
