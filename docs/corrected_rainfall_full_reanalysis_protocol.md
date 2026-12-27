# Full corrected E2/E5 re-analysis

Authorised 2026-12-01 following review of the compact corrected pilots. The known rain-fraction bias and native stochastic spectral calibration limits are accepted limitations for this test. Input rain fraction is unchanged: no 0.025 inflation, inverse calibration, additional spectral gate or seed selection is introduced.

## Frozen design

Use the original 192 blocks: 32 seeds within each of six fixed rainfall environments. Retain all source-screen decisions from `corrected_pilots_v2`, including the same-storm replacement for environment 3. Generate every main result afresh; the two pilot blocks per environment overlap the main seed bank and must never be counted as extra replicates. The transfer conditions have been seen in that small pilot, so describe the full split as preserved environmental transfer evaluation, not pristine blinded validation.

E2: 1,728 pairs, beta 2.3/2.7/3.1 and component SD 0.7/1.1/1.9 m/s, mean (−0.1, 1.7) m/s, using frozen maps from `e2_ok_main_v1`. Preserve the original three-environment development and three-environment transfer split and 32 blocks per environment. Gaussian8 remains the declared unit-gain reference. Refit the original development-only four-fold width/gain comparison, freeze it before transfer reporting, and repeat the original 1,000-draw calibration and transfer analyses. Report vector adequacy and spatial-support adequacy separately.

E5: 6,912 pairs, beta 2.3/2.7/3.1, amplitude 0.75/1.5, three original evolution rates, and transport/evolving conditions. Motion maps, parent mean and reference SD remain those of `e5_evolution_main_v1`; they deliberately differ from E2's newer OK-grid calibration. Use the same 13 innovations across all motion/rate settings in a block. For each setting, advance 12 burn-in steps and fork its update-12 state into final transport-only and thirteenth evolving outputs. Never interpret differences as an additive evolution-noise decomposition: tracked feature populations can change.

## Observation, time and QA

Retain the [verified pilot observation contract](corrected_rainfall_observation_protocol.md): continuous internal dBR → native inverse transform with rates below 1 mm/h set dry → finite/nonnegative/200 mm/h output QA → native int16 packing/decoding at 0.1 mm/h → dBR with dry value −0.1. Preserve unavailable transport inflow as NaN. Never clip upper extremes or feed thresholded output back into the evolving histories, apart from observed initial-history initialisation.

Both experiments detect in the later image at t0 and track backwards to t−5 minutes. The saved destination-to-source renderer map already has the correct sign; use its direct backward velocity at t0 feature locations. Keep 1 km spacing, 300 s interval, native LK/rescaling settings, outlier handling, complete-filter support and the 10 km endpoint-clearance rule unchanged.

Screen source parameters before generation. A genuine output-QA failure regenerates the whole block with deterministic alternate rain and innovation streams, holding all motion maps fixed, for at most five attempts. Feature count, error magnitude, spectral calibration tolerance and realised rain fraction never trigger regeneration. A block checkpoint publishes all 9 E2 and 36 E5 pairs together. Partial blocks are not accepted as completed results.

## Analysis and uncertainty

Preserve sparse support. Report Gaussian8-only and all-kernel common support separately, including unavailable fields and bins. A field needs at least 20 eligible vectors for the reported E5 population summaries. E5 ordinary results use Gaussian8-eligible vectors. As in earlier analysis, also report a sensitivity retaining the smallest residual norms after removing the largest ceil(n/20) per field; this changes support and is not a validated error-removal scheme.

Separate total error (LK minus unfiltered truth), smoothing distortion (Gaussian8 truth minus unfiltered truth), estimation residual (LK minus Gaussian8 truth), and the signed cross term. Export physical and truth-component-variance-normalised budgets with numerical closure checks. Report component variances, vector RMSE and vector-norm exceedance at 2/5/10 m/s; distinguish vector RMSE from the historical equal-component RMSE. Export absolute and within-field-median-scaled residual exceedance curves and sparse residual variograms. No new covariance family, classifier or encoding is selected in this re-analysis.

E5 descriptive summaries average fields within each environment/motion cell and then cells equally. For uncertainty and evolution contrasts, resample the 32 blocks within each environment, retaining all six motion settings and all rates/conditions together. Incomplete six-motion blocks are explicitly counted and omitted from paired block inference rather than filled. Six fixed environments do not represent storm-population uncertainty. Retained-population tail curves describe the selected population only.

## Execution and acceptance

Worktree: `/home/alanseed/alan/psteps_advect_observation`, branch `experiment/rainfall-observations`. Archive: `/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_main_v1`. Earlier archives and pilot source remain unchanged. The execution identity freezes the accepted pilot numerics, new main runner, native dependencies/OpenCV, source documents, original parent manifests, seeds and parent payload hashes. Main execution uses six single-threaded worker processes.

Preflight reproduced every array in a 15-pair pilot block exactly; 22 focused tests passed. Complete acceptance requires all 192 block markers and exact pair inventories, independent readback of every observation/map/support/score, fresh selected native LK runs, six full evolution sequence replays, signed-budget closure, development-model provenance checks, a no-recomputation restart check, review figures/reports and a final checksum inventory. Passing numerical checks does not erase documented generator or support limitations.

No manuscript/DOCX edits, rescaling optimisation, rain-fraction correction or remote publication are included.
