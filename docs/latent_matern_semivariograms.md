# Calibrating the latent Matérn velocity field to Sydney LK vectors

The 4 December 2026 Stage 1 experiment selected a shared isotropic Gaussian Matérn model for the latent $U$ and $V$ fluctuations. The [paper figure](../figs/paper_figs/latent_matern_semivariograms.pdf) compares the model prediction with sparse Lucas–Kanade (LK) velocities from 21 held-out storms in the 2025 Sydney catalogue. Both components have Gaussian marginal distributions by construction. The fit assesses the spatial dependence of standardised velocities. Agreement of the full marginal distributions would require a separate distributional comparison. Physical component means and standard deviations are specified by the transport experiment and cancel under standardisation.

## Generator and observation model

| Quantity | Stage 1 specification |
|---|---|
| Matérn smoothness $\nu$ | 0.20 |
| Matérn range parameter $\rho$ | 100 km, with inverse length $\kappa=\sqrt{2\nu}/\rho$ |
| Parent field | Periodic 750 km square at 1 km spacing, zero spatial mean and unit expected variance |
| Transport domain | Central 250 km square of the latent field |
| LK spatial response | Unit-gain separable Gaussian with standard deviation 8 km, truncated at four standard deviations |

The generator filters Gaussian white noise in Fourier space. At radial frequency $f$ in cycles per kilometre, the amplitude multiplier is proportional to $[2\nu/\rho^2+(2\pi f)^2]^{-(\nu+1)/2}$. The generator removes the zero-frequency mode and normalises the remaining power. The latent velocity drives transport. To predict the LK measurements, the experiment smooths the parent field and bilinearly samples it at accepted track locations within the crop.

## Estimation and held-out comparison

Within each valid time, each component is centred and divided by its population standard deviation across the accepted vectors. For standardised velocities $z_i$ and $N_h$ distinct location pairs in a separation bin, the omnidirectional semivariance is $\hat\gamma(h)=\sum_{(i,j)\in h}(z_i-z_j)^2/(2N_h)$. An observed field requires at least 20 accepted vectors and each retained bin requires at least 30 pairs at that time. The observed points average the available estimates with equal weight per valid time within each bin.

The development grid crossed four smoothness values (0.20, 0.50, 0.8802, 1.50) with five range parameters (12, 24, 39.16, 65, 100 km). Selection minimised root mean square error (RMSE) over the 30–100 km bins against both observed components, weighting bins and components equally. Simulations used two sampled track geometries per storm, with two independent scalar realisations per development geometry and 16 per held-out geometry. Each simulated geometry received half its storm’s eligible-time count as weight, with weights renormalised among geometries supporting each bin.

The selected parameters lay on the edges of the original development grid. A development-only extension to 180 km at the same smoothness improved the 30–100 km score but worsened the 5–30 km score. The plotted 100 km candidate is the one carried into held-out evaluation. Its 30–100 km RMSE was 0.0542 overall, 0.0725 for $U$ and 0.0249 for $V$. At 7.5 km it predicted 0.053 against observed values of 0.081 and 0.086 respectively. The figure therefore shows both the agreement at the calibration scales and the short-lag discrepancy.

## Figure reproduction

The experiment worktree is on branch `experiment/synthetic-dense-velocity`. Its run directory is `~/.codex/worktrees/e17e/psteps_advect_paper/results/stage1_matern_velocity_v1/`. It contains the archived experiment and aggregation scripts, geometry inventory, simulation arrays, score tables and verification hashes. The [local curve table](../figs/paper_figs/latent_matern_semivariograms_curves.csv) is an exact copy of its `heldout_curves.csv` (SHA-256 `603bf8ed536f46818c40d11189dc6519b8f5806cc5d096d18da5d1867208de0f`).

Run the following from the paper repository in the `bom_cases` environment.

```bash
python scripts/figure_latent_matern_semivariograms.py
```

The [plotting script](../scripts/figure_latent_matern_semivariograms.py) places the observed component estimates at the archived bin midpoints and connects the common simulated prediction in the `selected` column. Shading identifies the development fitting interval. The figure uses the 16 reported bins spanning 5–125 km and is exported as vector PDF and 350 dpi PNG.
