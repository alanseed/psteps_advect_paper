# Plan: separate Bureau archive processing from paper experiments

Prepared 24 November 2026. The accepted plan is preserved below. Execution and validation are recorded in
[the migration record](repository_migration.md). No new scientific experiment
was started as part of migration.

## Outcome and repository boundary

The existing ownership statements in both repositories already support this
separation. Implement it before the proposed LK spatial-filter experiment.

| Owner | Responsibility |
| --- | --- |
| `pysteps_param_bom_cases` | Source acquisition, remapping/ingestion, configured storm catalogue, repeatable event-based LK extraction, rainfall field-parameter processing, storage access and operational QA |
| `psteps_advect_paper` | Statistical characterisation, representative study-event selection, synthetic experiments, calibration, independent evaluation, scientific figures and methods/findings |
| `pysteps_param` and pySTEPS | Existing reusable algorithms and storage interfaces; no core migration in this change |

Observed LK extraction remains an archive-processing product even though the
paper consumes it. Selecting representative storms or fitting a spatial model
to that product belongs in the paper. Retain existing database names, record
identities, missingness semantics, coordinate/velocity conventions and fixed LK
parameters. This is a repository separation, not a scientific-method change.

The destination checkout exists at `/home/alanseed/alan/psteps_advect_paper` and
was clean at inspection. Its README already proposes `src/psteps_advect/`.
Use that namespace and a small installable `psteps-advect-paper` distribution.
For figures retain the user's established `figs/` convention in the paper
repository, updating its current README reference to `results/figures/` rather
than introducing a second output directory during this move.

## Concrete file map

All paths in this section are relative to their respective repository roots.
Names remain unchanged except for the Python package namespace.

### Cases files retained

- Package: `__init__.py`, `ingest.py`, `event_lk.py`, `field_parameters.py`,
  `research_store.py` under `src/psteps_advect/`.
- Scripts: `fetch_nci_rainfields.py`, `ingest_rainfields.py`,
  `extract_event_lk.py`, `generate_field_parameters.py`,
  `plot_event_lk_pilot.py`. The last remains archive-product QA, using the shared
  rain-view style, rather than becoming a paper experiment.
- Tests: `test_fetch_nci_rainfields.py`, `test_ingest.py`, `test_event_lk.py`,
  `test_field_parameters.py`.
- `configs/db/config_bom_data.json`, existing environment records and
  `run/install_local_core.sh`.
- Operational/source documents: `rainfields3.md`, `environment.md`,
  `ingestion.md`, `syd_1km_domain.md`, `2025_ingestion_and_storms.md`,
  `event_lk_extraction_plan.md`, `event_lk_usage.md`, `field_parameters.md`,
  `2025_lk_and_field_parameters.md`. These describe the archive and its products.
- Six existing `figs/pilot*` QA assets and their figure inventories.

Update the cases README and `docs/configuration_scope.md` to link to paper
methods and synthetic configurations. Retain the configured storm definition
and frozen catalogue in cases; move the research sampling strategy below.

### Python modules moved

Move these **15 modules** from `src/psteps_advect/` to
`src/psteps_advect/` in the paper repository:

```text
affine_inverse.py               lk_density.py
lk_inverse.py                   lk_marginals.py
lk_q_sweep.py                   lk_sampling_attribution.py
lk_scaling.py                   lk_variograms.py
q_sweep_figures.py              spatial_structure.py
synthetic_lk.py                 transport_inverse.py
transport_reference.py          validate_motion_generator.py
variogram_figures.py
```

Add the destination package initializer and packaging metadata. Move internal
imports to `psteps_advect`; leave archive/storage dependencies explicit as
imports from the cases package. Do not create a reverse dependency from cases
to the paper or leave the same experimental implementation maintained twice.

### Scripts moved

Move these **18 scripts** to the paper's `scripts/`, updating package imports:

```text
analyse_lk_marginals.py          analyse_lk_q_sweep.py
analyse_lk_sampling.py           analyse_lk_scaling.py
analyse_lk_variograms.py         calibrate_affine_inverse.py
calibrate_lk_structure.py        calibrate_transport_motion.py
check_lk_inverse_controls.py     plot_lk_sampling_attribution.py
repair_lk_sampling_references.py review_lk_inverse.py
run_synthetic_lk_attribution.py   select_synthetic_lk_case.py
summarise_lk_sampling_uncertainty.py
summarise_synthetic_lk_attribution.py
validate_motion_generator.py    verify_synthetic_lk_attribution.py
```

Legacy repair/review scripts move with their experiments but remain explicitly
historical tools; do not execute them against completed archives as a migration
check. Review script side effects before treating any invocation as read-only.

### Tests moved

Move these **10 files** to the paper's `tests/`, preserving their assertions
and updating imports and script-location references:

```text
test_affine_inverse.py           test_lk_inverse.py
test_lk_marginals.py              test_lk_q_sweep.py
test_lk_sampling_attribution.py  test_lk_scaling.py
test_motion_generator_validation.py
test_spatial_structure.py        test_synthetic_lk.py
test_transport_inverse.py
```

### Configurations, documents and outputs moved

- Move all five current `configs/experiments/*.json` files to the same relative
  directory in the paper: `config_synthetic_event.json`,
  `lk_window_attribution_v1.json`, `lk_inverse_q2_chi30_v1.json`,
  `transport_inverse_v1.json`, `transport_affine_v1.json`.
- Move scientific documents to the paper's `docs/`: marginal diagnostics,
  spatial structure, q=2 scaling, q sweep, synthetic window attribution,
  sampling attribution, direct-250 generator validation, inverse structure
  calibration, staged latent generator, affine calibration and the next
  spatial-filter proposal. Preserve their present filenames.
- Move `storm_characterisation_strategy.md` and `advection_reuse_inventory.md`
  with the research protocol; leave links from the relevant cases documents.
- Move **102 non-pilot files** from `figs/` to the paper's `figs/` (about 7.3 MB):
  plots, captions, numerical figure summaries and provenance sidecars together.
  Initially preserve all these selected outputs rather than curating away
  negative/diagnostic results during migration.
- Place this migration plan in the paper's documentation at cutover; leave a
  concise ownership/migration note in cases.

Exact inventories and hashes must be refreshed immediately before execution.
These counts describe the inspected working tree, not an immutable future list.

## Dependency and path work

The main boundary imports are `atomic_json` from `event_lk` and
`canonical`, `digest`, `ResearchStore` from `research_store`. Keep these cases
implementations unchanged during the first move and consume them through a
small documented paper-side adapter. This avoids changing operational source
identities merely to relocate utility functions. Restrict paper analysis access
to the read methods it needs; storage publication remains an explicit runner
operation, not a side effect of imports or figure regeneration.

Use the existing `bom_cases` environment initially, installing both checkouts
editably with dependency resolution disabled after inspecting installed versions.
Record both repository revisions **and working-tree source hashes**: a Git HEAD
alone does not identify the substantial currently untracked experiment work.
Add paper runtime/development dependency declarations based on actual imports
(including plotting/tracking libraries); do not claim the cases package's
current dependency list is a complete paper environment. Creating a separate
Conda environment is optional later and is not needed for this separation.

Audit and fix these concrete path assumptions:

- Module-relative repository roots and all `figs/` destinations.
- Tests dynamically loading sibling scripts.
- Synthetic configuration loading of `configs/db/config_bom_data.json` from
  the same repository. Accept an explicit cases configuration/input descriptor,
  then snapshot the required domain/cascade values into new run manifests.
  Do not copy a second authoritative database setup into the paper repository.
- External WRNZ generator paths. Preserve the existing frozen generator and
  expected hash; require an explicit source for genuinely new configurations
  rather than silently selecting a developer's other checkout.
- Absolute paths embedded in existing configurations and provenance. Historical
  records remain unchanged; prospective configurations use explicit inputs.
- Documentation and figure links crossing the new boundary.

## Scientific provenance and compatibility

The external root `~/data/alan/psteps_advect_data/` stays in place. Do not move
rainfields, database contents, frozen event/LK products or completed experiment
archives. Do not rewrite their source snapshots, execution hashes, summaries,
seeds, adoption status or figure provenance to make them appear generated by
the paper repository. Copy selected published figures byte-for-byte initially;
record relocation separately from their original generation provenance.

Before changing or removing sources, capture a migration manifest containing
source and destination paths, byte hashes, tracked/untracked state, both Git
revisions, environment identity and the planned import/path transformations.
Preserve a recoverable snapshot of the exact pre-move experiment tree outside
Git, including untracked files. The cases tree must not be cleaned until the
paper copy is verified. User changes made during migration must be detected
rather than overwritten.

A package rename changes source/execution identity. Existing coordinators may
correctly refuse to resume old archives with the migrated code. **Do not bypass
that check or replace stored hashes.** Historical replay must use the recorded
sources/environment; new development uses new run IDs/archives and records the
paper and cases identities. Recomputed figures/summaries use a separate derived
output directory, leaving the original completed run untouched.

Temporary destination copies are a migration stage, not a long-term duplicate
implementation. Do not add paper imports to cases as compatibility shims.
Document relocated experimental commands and remove their source copies only
after acceptance. Keep the three operational cases console entry points intact.

## Execution order and acceptance

1. **Preflight:** inspect both checkouts, instructions, installed import paths
   and active processes. Inventory all changed/untracked files, test baselines,
   external input identities and destination conflicts. No resets or cleaning.
2. **Preserve:** create the exact-source recovery snapshot and migration manifest.
   Record figure bytes and selected numerical reference outputs before edits.
3. **Populate paper:** copy the mapped files; add packaging and the explicit
   cases adapter; change imports and prospective output/configuration paths.
   Keep scientific numerical code and assertions unchanged.
4. **Validate before removal:** run both test suites in the same environment;
   audit imports and script entry points without launching full runs. Compare
   deterministic kernels and saved-array variogram/fit calculations against
   the pre-move implementation, including support counts and missing values.
   Use scratch outputs and read-only archived inputs. No year-long processing,
   database publication or new scientific sweep is needed.
5. **Check ownership and provenance:** destination figures/captions initially
   match source hashes; old archive manifests/source snapshots match preflight;
   cases imports without requiring the paper; paper imports resolve to its own
   installed package and the intended cases checkout. Check local Markdown links
   and installation from a neutral working directory.
6. **Cut over:** after those checks pass, remove only the explicitly mapped
   cases experiment files, update both READMEs/links and replace old command
   references. Run both suites again after source removal to detect accidental
   imports from the old location. Record failures separately from baselines.
7. **Handoff:** publish a concise migration record with file/hash map, validation
   results, remaining legacy constraints and the exact paper command/environment
   to use for the next filter experiment. Commits/pushes are separate actions;
   this plan does not perform or require either.

If validation fails, retain the cases sources and report the blocking mismatch;
do not leave a partly removed source tree. Rollback restores only explicitly
migrated files from the recorded snapshot, preserving unrelated user work.

No workspace switch is required to inspect or edit the other repository during
migration. This chat remains in the current cases workspace unless the user
explicitly changes it. After cutover, continue scientific development from the
paper checkout and begin with the
[forward-filter proposal](small_scale_motion_power_proposal.md).
