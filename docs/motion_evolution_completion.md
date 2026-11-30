# Completed motion-field experiment

The experiment is concluded and banked on `experiment/motion-evolution`. Resume paper work in `/home/alanseed/alan/psteps_advect_paper` on `main`; this experiment worktree is retained separately.

The chronological [discussion, method and results](motion_evolution_experiment.md) records the scientific decisions, numerical verification, figures and limitations. The [starting-point inventory](motion_evolution_starting_point.json) identifies the copied paper context. The [completion inventory](motion_evolution_archive_inventory.json) identifies all six verified runs, external archives, configuration hashes and animation checksums.

## Conclusion

At +60 minutes, the tested residual-transport and background-evolution refinements produced small, event-dependent changes in mean rain-rate correlation. The frozen-total controls already use hierarchical tracking: these experiments do not isolate its benefit relative to uncompensated LK.

| Refinement | July mean paired correlation change | February mean paired correlation change |
| --- | ---: | ---: |
| Transport residual using the issue-time background | -0.0125 | +0.0141 |
| Future analysed background with fixed residual | -0.0084 | -0.0007 |

The original within-comparison masks, eligibility and scoring rules were retained, without added persistence tests. Five-minute issue times overlap; two selected events do not establish independent-storm significance. The dense reconstruction is an effective rainfall-pattern transport field whose construction and evolution should be evaluated in the intended forecast application. The smoothness/detail question remains open.

Bowler, Pierce and Seed (2006), QJRMS 132, 2127–2155, doi:10.1256/qj.04.100, section 5(a) and Figure 2, provides the relevant related future-velocity comparison. Its spatial/temporal smoothing and MSE metric differ from this experiment.

## Review outputs

- July hierarchical tracking: `figs/experiment1_hierarchical/`.
- July animation previews, player and provenance: `figs/experiment1_animations/`.
- July residual transport and future background: `figs/experiment2_residual_transport/` and `figs/experiment3_oracle_background/`.
- February rain-only case review: `figs/convective_case_review/`.
- February residual transport and future background: `figs/experiment4_february_residual_transport/` and `figs/experiment4_february_oracle_background/`.
- February LK/total/residual maps: `figs/experiment4_february_motion_maps/`, including individual figures, a ten-page PDF and gallery.

Static figures, captions, CSV scores, summaries, scripts, tests and configuration are committed. The large MP4 files remain local and are verified against the external archive locations in the completion inventory. To view the committed animation player after cloning, restore those three MP4s into `figs/experiment1_animations/`. Pilot map previews are preserved in the completion archive. ZIP downloads, rainfall inputs, trajectory grids, dense fields and other numerical payloads remain outside Git, following the existing data policy; maps can be downloaded locally as the generated ZIP or reviewed as committed PDFs.

## Reproducibility and closure checks

Use the `bom_cases` environment with `PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. The experiment depends on the existing `pysteps_param`, `pysteps_param_bom_cases` and source database/data installations. Frozen source copies, original input identities, configurations, checkpoints and verification reports are retained under `~/data/alan/psteps_advect_data/runs/motion_evolution/`; outputs are also in `BOM_motion_evolution`. Credentials are read from local environment files and are not committed.

The three numerical modules are `hierarchical_tracking.py`, `residual_transport.py` and `oracle_background.py` under `src/psteps_advect/`. Their corresponding test files contain 19 tests. Six run-specific verification reports passed; every source hash was checked again before banking. The February frozen-control forecasts exactly match between the two comparisons, and map/PDF/ZIP checks and visual review are recorded in the chronological document. No raw source rain or original global-motion archive was modified.
