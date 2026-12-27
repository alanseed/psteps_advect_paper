# Hybrid rainfall advection experiments

**Research closed 28 December 2026.** The selector reduced displacement error in
synthetic rainfall. In the five Sydney storms, native dense Lucas–Kanade scored
slightly higher than selection with Matérn kriging at both thresholds and all
three leads. We retained the native method and concluded manuscript preparation
without publication. The [final comparison](https://github.com/alanseed/psteps_advect_paper/blob/archive/lk-vector-selection/docs/lk_vector_selection.md)
records the evidence. The original plans below describe the historical workflow.

Reproducible experiments for a scientific paper evaluating rainfall apparent
motion, stochastic latent transport and classification of egregious tracking
errors. Apparent rainfall motion includes pattern evolution; it is not wind
velocity. The original classified-advection worktree supplies methods and
provenance rather than a history-wide merge.

## Ownership and layout

The [Bureau cases repository](../pysteps_param_bom_cases/README.md) owns acquisition,
remapping/ingestion, the storm catalogue, archive LK extraction and rainfall
field-parameter processing. This repository consumes those versioned products
and owns study selection, statistics, synthetic experiments, evaluation and paper
outputs. Reusable runtime algorithms remain in pysteps_param and pySTEPS.

- `src/psteps_advect/`: installable paper analysis and experiment package.
- `scripts/`: analysis, experiment and figure entry points.
- `configs/experiments/`: scientific settings and inherited configuration records.
- `experiments/`: frozen specifications and migration inventories.
- `docs/`: methods, findings, provenance and next-experiment designs.
- `tests/`: numerical and scientific-contract checks.
- `figs/`: selected greyscale PDF/PNG figures, captions and provenance sidecars.

Bulk inputs and run payloads stay outside Git under
`~/data/alan/psteps_advect_data/`. Pre-migration archives retain their exact
sources, manifests and adoption outcomes. New paper outputs default to
`runs/paper/`, leaving original archives as read-only inputs. Missing rainfall
is never converted to observed dry. Preserve data attribution/licence separately
from code licensing.

## Environment and use

Initially share the existing `bom_cases` environment with editable installs of
the native core and Bureau cases package. Install this package without changing
resolved dependencies:

```bash
conda activate bom_cases
python -m pip install --no-deps --no-build-isolation -e /home/alanseed/alan/psteps_advect_paper
cd /home/alanseed/alan/psteps_advect_paper
python -m pytest -q
python scripts/analyse_lk_variograms.py --help
```

Run from this checkout for the relative script paths. The installed `psteps_advect`
package also imports from other working directories. Current scientific library
versions are captured in the external migration recovery archive; see the
[migration record](docs/repository_migration.md). Declared runtime dependencies
are in [pyproject.toml](pyproject.toml).

New synthetic pilot configuration requires `--cases-config PATH` and
`--generator-source PATH`; new legacy temporal calibration requires
`--temporal-source PATH`. Existing configuration JSON files are retained as
historical records, not edited to claim a new run. Paper source identity and
cases source identity are recorded for newly published configuration/execution
metadata. Source renaming does not authorise resuming old runs.

## Scientific work

Start with the [paper synthesis and evidence plan](docs/paper_synthesis_and_evidence_plan.md)
for the current paper outline, completed evidence, outstanding questions and
prioritised experiments. Historical plans below retain their original scope;
the synthesis explains which directions are complete, superseded or optional.

- [Storm-based characterisation strategy](docs/storm_characterisation_strategy.md).
- [E1 event/global-motion findings](docs/event_characterisation_findings.md) and
  [research database contract](docs/event_characterisation_database.md): completed
  per-time metadata, event summaries, descriptor strata and observed persistence.
- [LK feature support plan](docs/lk_feature_support_plan.md): fixed-origin
  occupancy at 5, 10, 25 and 50 km, with the 10-km fraction primary for E1.
  The [full-population support findings](docs/lk_feature_support_findings.md)
  include per-time/event records and publication figures.
- [Marginal diagnostics](docs/lk_marginal_diagnostics.md),
  [spatial structure](docs/lk_spatial_structure.md),
  [q=2 scaling](docs/lk_q2_scaling.md) and [q sweep](docs/lk_q_sweep.md).
- [Generator validation](docs/motion_generator_250_validation.md) and
  [sampling/tracking attribution](docs/lk_sampling_attribution.md).
- [Staged latent generator](docs/staged_latent_advection_generator.md) and
  [affine inverse findings](docs/affine_inverse_calibration.md).
- **Forward response and evolution:** [experiment proposal](docs/small_scale_motion_power_proposal.md).
  The [E2 transfer protocol](docs/e2_gaussian_response_protocol.md) defines
  the completed advection-only Gaussian8 validation across E1 rainfall environments,
  generating rainfall and motion directly on the 250-km target, with separate
  residual accounting and boundary verification. Its outcome is bounded
  Gaussian8 transfer or dependence on rainfall environment, latent beta or
  fluctuation amplitude. The [advection-magnitude discussion](docs/lk_advection_magnitude_followup.md)
  is banked for a separate error-prediction study.
  The [E2 implementation and pilot](docs/e2_implementation_and_pilot.md) preserve
  the original pilots and centring diagnostic. Centring is now standard rainfall
  preprocessing, followed by native NaN-inflow transport and backward LK with
  direct map truth. The accepted centred pilot has 63/72 common-support pairs.
  The [main experiment](docs/e2_main_findings.md) contains all 1,152 pairs, audited
  with a 10-km endpoint buffer and maximum Gaussian12 comparator. Development
  calibration was frozen before transfer generation.
  The [E5 evolution protocol](docs/e5_evolution_protocol.md) fixes 12 burn-in
  updates on the 250-km domain, shared seed rainfall and innovations across
  slow/median/fast branches, and the Gaussian8 response. The
  [implementation and pilot](docs/e5_implementation_and_pilot.md) contain 432
  audited pairs and document accepted LK tails that dominate ordinary scores.
  E5 now reports 95%-retained MSE/RMSE alongside ordinary scores and uncensored
  P95/P99, preserving tail growth as part of the evolution response.
  The [E5 main findings](docs/e5_main_findings.md) report all 6,912 audited pairs,
  ordinary/retained normalized budgets and relative tail broadening. Typical
  retained fields shift toward residual dominance as evolution increases;
  even retained ensemble means remain affected by extreme fields.
  The [banked mixture discussion](docs/e5_residual_mixture_followup.md) records
  alternative explanations for the shoulder and a bounded conditional follow-up.
  The [Matérn/OK beta distribution](docs/matern_ok_beta_distribution.md) checks
  the prescribed motion-beta range against the corrected native dense fields,
  with component, storm-weighting and spectral-band sensitivity.
  [Step 1 engineering findings](docs/lk_response_engineering.md) are complete;
  Gaussian8/unit gain was banked for the completed E2 validation and fixed-width
  E5 comparison linked above.
  [Stage A filter-distortion findings](docs/filter_distortion_stage_a.md) are
  complete under the [joint response-and-residual plan](docs/lk_joint_response_residual_plan.md).
  [Stage B response and residual findings](docs/lk_joint_response_stage_b.md)
  now separate effective smoothing, ordinary residuals and rare large errors.
  [Stage C findings](docs/lk_stage_c_findings.md) provide known-response controls,
  a conditional stochastic-field prototype and prior/residual sensitivity tests.
  Controlled field evolution is reported in the E5 main findings linked above.
  The [concrete experiment plan](docs/lk_response_experiment_plan.md) specifies
  multi-environment calibration/validation and the later conditional motion
  perturbation application for nowcast ensembles.

The [migration plan](docs/experiment_repository_migration_plan.md) and
[migration record](docs/repository_migration.md) document the move from cases.
See [data provenance](docs/data.md) for the initial source decisions; the cases
acceptance documents provide the subsequent completed ingestion and processing.
