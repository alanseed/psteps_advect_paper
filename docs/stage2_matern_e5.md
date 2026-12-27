# Stage 2. Sparse LK estimates with Matérn transport and evolving rainfall

## Experiment

We replayed original E5 blocks 0, 8, 16 and 24 in each of the six rainfall environments, paired with the original $\beta=2.7$ motion results. Both original fluctuation amplitudes (0.75 and 1.50 times the E5 component reference SDs) and the three original evolution histories were retained. The 24 independent blocks gave 144 histories and 288 new image pairs. The matched archive supplied a further 288 pairs. The same block appears in multiple conditions. Each block's archived centred rain seed and all 13 innovations were verified by checksum. The 12-step spin-up used the new transport, so the evolved rainfall at step 12 can differ between motion generators. Within each history the evolving final step and its transport-only control have exactly the same step-12 rain, advection and final valid-pixel mask.

The latent generator used the Stage 1 isotropic Matérn amplitude filter ($\nu=0.2$, $\rho=100$ km) on a periodic 750 km square parent. The crop used the same 250 km white-noise arrays as the original E5 components. The parent halo used independent seeded noise. After filtering, each crop was given the original E5 U/V means (1.829, −0.949 m/s) and component SDs (2.329, 2.111 m/s times the amplitude). The prescribed mean came from the credible whole-image global translation at 2025-02-19 14:20 UTC. The reference SD for each component was the median across 107 storms of the storm-median within-time SD of accepted sparse LK vectors. The later dense ordinary-kriging grid moments were used in the revised advection-only E2 experiment. The original direct-grid power-law generator was also replayed against the archived motion to verify the shared seed convention. The generator comparison includes the change of domain convention along with the spectral filter.

The unfiltered Matérn crop transported the rain. Native backward LK was run on each final five-minute pair. For error scoring the saved destination-to-source displacement supplied finite-interval truth, which was also filtered with the unit-gain 8 km Gaussian. Eligibility required acceptance, endpoint and boundary validity and complete Gaussian8 and truth support as in E5. All fields contained at least 60 eligible tracks under Matérn. The original E5 implementation and its baseline tracking settings define the comparison.

## Accepted sparse-vector statistics

[Four-panel figure](../results/stage2_matern_e5_v1/sparse_summary.pdf). Upper panels show equal-field histograms of within-field standardised components, displayed over ±4 SD. Lower panels show the standardised semivariograms at the accepted positions, with at least 20 tracks per field and 30 within-field pairs per bin. Transport-only averages cover all three prehistories. The other curves each use that rate's evolving final step. The unit of replication is the seeded block.

| Matérn final-step group | Fields | Mean accepted tracks | Mean occupied 25 km cells out of 100 | Mean within-field SD U / V (m/s) | Mean field median Gaussian8 error (m/s) |
|---|---:|---:|---:|---:|---:|
| Transport only | 144 | 246 | 62.7 | 17.00 / 8.30 | 0.79 |
| Slow | 48 | 311 | 74.3 | 17.40 / 12.07 | 1.00 |
| Median | 48 | 278 | 70.6 | 14.95 / 9.35 | 1.12 |
| Fast | 48 | 231 | 62.5 | 15.84 / 10.90 | 1.69 |

Sparse-vector SD includes gross tracking errors, especially in U. The peaked marginal densities and high excess kurtosis (mean field U excess kurtosis 18–35) should be interpreted alongside the residual exceedances. The U semivariance at 7.5 km was 0.16–0.18 across the four groups. The four conditions show much clearer separation in the typical Gaussian8 residual than in this short-lag statistic. Measurements in the figure use all accepted vectors. Error labels use the subset with known reference support.

## Paired large-error results

Large error is the norm of the accepted backward LK velocity minus its Gaussian8 reference exceeding 10 m/s (3 km displacement over 300 s). Each field contributes equal weight. The matched control in each row has the same preceding evolution history. Intervals are percentile intervals from 4,000 paired bootstrap draws of the four blocks within each of the six fixed environments, retaining both amplitudes. These intervals describe this targeted subset.

| History | Matérn transport only | Matérn evolving | Evolving minus control, percentage points (95% interval) | Matched original E5 evolving |
|---|---:|---:|---:|---:|
| Slow | 1.75% | 2.52% | +0.77 (−0.05 to +1.67) | 2.99% |
| Median | 2.72% | 2.91% | +0.19 (−0.82 to +1.14) | 3.28% |
| Fast | 2.55% | 6.07% | +3.52 (+1.22 to +5.95) | 6.75% |

The rise under fast evolution persists with the Matérn generator. The paired evolving Matérn-minus-power-law contrasts include zero at every rate. For fast evolution the difference is −0.68 percentage points (−1.90 to +0.52). This subset establishes neither equivalence nor a precise change in the tail due to generator choice. Against the unfiltered interval truth, approximately 6.6% of fast-evolution Matérn vectors exceeded 10 m/s. There was no truth-based censoring.

## What can be detected before interpolation?

We evaluated two observable scores among accepted tracks. Neighbour disagreement is the Euclidean distance between the measured velocity and the componentwise median of the six nearest other accepted velocities. The patch score is one minus the correlation between an 11 × 11 destination rainfall patch and the bilinearly sampled source patch at the tracked displacement. Scores used only rainfall images, accepted positions and LK displacements. Truth supplied retrospective error labels.

Each threshold was set at the weighted 95th percentile among development tracks with error at most 10 m/s (environments 0, 2 and 4). The other three environments (1, 3 and 5) supplied 21,778 eligible evaluation tracks. Weighting gave equal mass to each of the four reporting groups, each field within group and each eligible track within field. These precision estimates inherit those condition weights and the simulated error prevalence.

| Observable diagnostic | Development threshold | Transfer recall | Transfer false-flag rate | Transfer precision |
|---|---:|---:|---:|---:|
| Six-neighbour disagreement | 3.46 m/s | 97.1% | 4.9% | 51.7% |
| Rain-patch mismatch | 1.053 | 27.7% | 4.4% | 25.4% |

The neighbour diagnostic is the stronger candidate for further investigation. Among fast evolving fields its false-flag rate reached 9.5%, versus 2.1% for transport-only. Among tracks below the gross-error threshold with a known large genuine local departure in Gaussian8 velocity (at least 1.29 m/s, development 90th percentile), 10.9% were falsely flagged, compared with 3.3% for smaller departures. The true neighbour departure was unavailable for 20.2% of the weighted negative class because one or more neighbours lacked Gaussian8 support. The observable distance to the sixth neighbour also mattered. False flags reached 13.9% when that distance exceeded approximately 27.6 km, versus 4.2% with closer neighbours. These findings support evaluating flags with local density and genuine spatial variability in mind. This experiment covers sparse diagnostics only. It estimates no effects of removing or replacing a vector.

## Verification and reproducibility

All 288 new and 288 archived payloads passed checksum checks during analysis. An independent readback checked each new support mask, error label frequency and mean component bias. Fresh native LK runs for 12 pairs reproduced feature locations, displacements, acceptance masks, Gaussian8 eligibility and reference predictions. The two final steps of all 144 histories were checked for identical input rain, backward displacement and valid-pixel mask.

[Generation](../scripts/stage2_matern_e5.py) · [Analysis](../scripts/summarise_stage2_matern_e5.py) · [Neighbour sensitivity](../scripts/stage2_neighbour_sensitivity.py) · [Verification](../scripts/verify_stage2_matern_e5.py). Run these in that order in the bom_cases environment with the worktree src directory on PYTHONPATH and single-threaded BLAS. The runner uses a frozen manifest, a lock and per-pair checkpoints.

[Per-field statistics](../results/stage2_matern_e5_v1/field_statistics.csv) · [Group statistics, including bias and RMSE against both references](../results/stage2_matern_e5_v1/group_summary.csv) · [Paired contrasts](../results/stage2_matern_e5_v1/paired_effects.csv) · [Transfer diagnostic performance](../results/stage2_matern_e5_v1/diagnostic_transfer.csv) · [Neighbour sensitivity](../results/stage2_matern_e5_v1/neighbour_sensitivity.csv) · [Verification inventory](../results/stage2_matern_e5_v1/verification.json).
