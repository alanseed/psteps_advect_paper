# Banked E5 finding: residual tails and a possible mixture

Recorded 26 November 2026. All dates and times are UTC.

The [E5 main findings](e5_main_findings.md) establish a broad evolution response
in accepted Lucas–Kanade (LK) residuals. This note banks the subsequent discussion
of the exceedance-curve shoulder and its relevance to later reliability and
censoring work. The conditional diagnostic below is proposed follow-up, not an
additional completed E5 experiment.

## Observed result

Lead with the [unscaled paper figure](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/paper_figure_v1/absolute_exceedance.pdf),
entitled **Lucas–Kanade residuals under rainfall evolution**. The
[median-scaled companion](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/median_scaled_exceedance.pdf)
is a secondary diagnostic of relative shape. Both use uncensored vector
estimation residuals relative to the fixed Gaussian8 prediction, not raw LK
speeds. The unscaled plot preserves the units most directly relevant to advection.

There are 219,640 / 193,180 / 159,619 eligible vectors for slow/median/fast,
respectively, from 1,152 fields and the same 192 independent blocks per rate.
Fields, motion conditions and environments receive the declared equal weights;
correlated vectors are not treated as independent replicates. Pointwise 95%
intervals resample blocks within the six fixed rainfall environments.

In the unscaled plot, fast evolution has greater exceedance than slow and
median evolution through most of the supported tail, down to approximately
$10^{-3}$. At 10 m/s, exceedance is 2.02% / 2.77% / 5.93%, with exceedances in
159 / 168 / 187 blocks. The curve separation is distributed across cases.
At roughly 50 m/s, 117 / 103 / 100 blocks contribute exceedances.

The median-scaled curves cross around 20–30 within-field medians. Faster
evolution broadens the intermediate relative tail, but its farthest relative
tail is not uniformly heavier. At approximately 50 medians the exceedance
probabilities are 0.85% / 1.04% / 0.63%, from 116 / 97 / 66 blocks. The saved
paired pointwise bootstrap interval for fast minus slow at this threshold is
negative. This does not establish a simultaneous ordering over the whole tail.

Omitting the two largest residuals globally within each rate changes the
unscaled exceedance probability by at most **0.0025 percentage points** on the
saved threshold grid. Omitting the two largest median-scaled residuals per rate
also leaves the relative-tail crossover. For that diagnostic the original
within-field medians are held fixed. The curves displayed remain uncensored.
The [saved omission diagnostic and presentation provenance](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/paper_figure_v1/provenance.json)
record the values, indices and maximum changes. A few large residuals can strongly
influence MSE without explaining the main exceedance-curve separation.

## Possible mixture: interpretation, not an identified model

The shoulder is consistent with two broad error-producing regimes:

- Ordinary tracking errors broaden as rainfall evolution accelerates.
- Gross feature mismatches produce much larger residuals and also occur at
  slow evolution and in the post-burn-in transport controls.

These regimes could help explain an evolution-sensitive central/intermediate
tail and more similar extreme absolute tails. Slow fields have smaller typical
residuals, so median scaling can make their gross failures relatively more
extreme. This explanation is plausible; its mechanism has not been established.

The plotted distribution already pools six rainfall environments, three motion
beta values, two fluctuation amplitudes and many fields with different textures
and feature populations. Heterogeneous scales and error behavior can themselves
produce a shoulder. The existing evidence therefore does **not** identify two
latent populations, their mixing proportions, component distributions or a
universal tail law. Do not fit or label a two-component model from this shape alone.

## Bounded follow-up to distinguish these explanations

Use existing archived residuals; no new rainfall generation, LK run or E5 matrix
extension is needed for the initial diagnostic.

1. Declare one fixed motion-beta/amplitude condition before inspecting its curves.
2. Plot separate unscaled exceedance curves for each rainfall environment, retaining
   the three evolution rates and block support/uncertainty information.
3. Check whether a shoulder persists within conditions and whether it occurs in
   multiple independent fields, rather than arising only when fields are pooled.
4. If it persists, retain distinct tracking-error regimes as a stronger hypothesis.
   If it weakens or disappears, assess pooling heterogeneity as an explanation.
   A within-condition shoulder alone still does not prove two populations.

Stop after that diagnostic and bank the outcome. Formal mixture fitting,
component assignment, predictor selection and operational identification of
egregious vectors belong to the later censoring/reliability work. The separate
[advection-magnitude follow-up](lk_advection_magnitude_followup.md) remains banked.
The diagnostic above has not been executed as part of this note.

## Nowcasting perspective

A sustained 10 m/s (36 km/h) advection error gives displacement errors of 3 km
in five minutes, 18 km in 30 minutes and 36 km in an hour. Such errors are
practically consequential. E5 measures individual accepted LK residuals relative
to Gaussian8. Their temporal persistence, spatial organization and effect on the
reconstructed dense motion field determine the eventual rainfall-nowcast damage.
The sparse-vector exceedance probability is not itself a probability of a
catastrophic nowcast.

The paper title change is presentation only. The [paper caption](../../../data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1/analysis_exceedance_v1/paper_figure_v1/caption.md)
retains the Gaussian8 reference, weighting, uncertainty and support definitions.
The original figure and all numerical curve inputs are preserved and checked
by checksum in the presentation provenance.
