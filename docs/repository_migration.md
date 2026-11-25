# Experiment repository migration

On 24 November 2026, the user authorised the
[migration plan](experiment_repository_migration_plan.md) separating Bureau
archive processing from paper-specific research. The maintained experiment
package is now `psteps_advect` in this repository. This document records the
cutover and the constraints on future replay.

## Scope

The move transfers 15 analysis/experiment modules, 18 scripts, 10 existing test
files, five synthetic/experiment configurations, 14 scientific/planning documents,
and 102 selected figure/caption/provenance files: 164 original files in total.
The [file manifest](../experiments/migrations/20261124_cases_to_paper.json)
records old/new paths, original hashes, transformed hashes and tracked status.
Many source files were untracked: Git HEAD alone did not identify this work.

Cases retains acquisition, remapping/ingestion, storm-catalogue configuration,
archive LK extraction, rainfall field-parameter processing, storage helpers and
six pilot QA assets. The core library is unchanged. The paper's
[cases adapter](../src/psteps_advect/cases_io.py) imports the authoritative
storage/serialization helpers without opening a database on import. No reverse
cases-to-paper dependency or experiment compatibility copies are introduced.

Figures and configuration JSON files were copied byte-for-byte. Their historical
provenance is preserved rather than rewritten to claim generation in this
repository. Documentation links and Python imports were adjusted separately.

## Environment and prospective use

Use `bom_cases`, with editable installations of native pysteps_param, Bureau
cases and this package. Installation of the paper distribution used
`--no-deps --no-build-isolation`; the resolved scientific dependencies were not
upgraded. Runtime dependencies are declared in [pyproject.toml](../pyproject.toml).

```bash
conda activate bom_cases
cd /home/alanseed/alan/psteps_advect_paper
python -m pytest -q
python scripts/analyse_lk_variograms.py --help
```

For a read-only figure redraw into a separate derived directory, for example:

```bash
python scripts/analyse_lk_marginals.py \
  --render-only /home/alanseed/data/alan/psteps_advect_data/runs/lk_marginals/normal_marginals_v1/summary.json \
  --fig-dir /tmp/psteps_advect_marginal_preview
```

This redraw reads an old summary, writes only the specified new figure directory,
and does not recalculate or overwrite that run. Use the selected committed/moved
figures when exact historical rendering is required.

New default run outputs are under `~/data/alan/psteps_advect_data/runs/paper/`.
Historical inputs such as observed variogram caches and frozen generator sources
keep their old paths. New synthetic pilot configuration requires explicit
`--cases-config PATH` and `--generator-source PATH`; the older temporal
calibration requires `--temporal-source PATH`. Required domain/cascade values and
input hashes are captured in new configuration manifests. Do not duplicate an
authoritative database setup inside the paper repository.

New configuration/execution/analysis metadata publications also record
`paper_software_identity.json`, containing both repositories' revisions and
current source hashes. Existing copied configurations are historical settings;
using identical seeds in a new directory is replay, not new independent evidence.

## Completed archives and historical tools

Bulk data, databases and completed runs remain at their original locations.
The [historical run inventory](../experiments/migrations/20261124_historical_runs.json)
is used by the paper package to reject writes into pre-migration archives.
Read-only inputs and figure redraws to separate destinations remain supported.

Package renaming changes execution identity. Do not modify old execution hashes
or resume those archives using the new source. Exact historical replay uses its
frozen sources and recorded environment. A full copy of the pre-move cases
working tree, including untracked code and scripts, is preserved in the recovery
archive below. Legacy repair/review scripts moved for provenance; their write
paths require new derived archives, not editing completed original runs.

The legacy synthetic/temporal protocols remain available but are not adopted
latent generators. The move does not change their scientific findings or
candidate-only status. The
[next forward-filter proposal](small_scale_motion_power_proposal.md) remains a
design; no filter-calibration experiment was started during migration.

## Recovery and validation

External recovery archive:
`~/data/alan/psteps_advect_data/runs/repository_migration/20261124_cases_to_paper/`.
It includes exact before-trees, original Git status/revisions, file hashes,
Conda/pip environment records, a preflight inventory of 2202 external run files,
numerical parity results and test logs. Existing operational Python sources
retain their original bytes. No database write was required.

Before cutover the original cases suite passed all 97 tests and the migrated
paper suite passed 60 (56 transferred tests plus four repository-boundary tests).
Numerical parity checks reproduced the frozen forward inverse fit and sparse
variograms/counts/missingness for three saved trials exactly. One deterministic
beta=3.4/member=5 transport-only replay reproduced every returned image, vector,
truth, mask, S2 and report array **bit for bit**. It was an engineering check,
not a new scientific ensemble or a write into the original archive.

After source removal, **41 cases tests and 61 paper tests pass** (102 total), including a
post-cutover test of source-identity publication for new analysis metadata.
All 18 scripts and 17 paper modules import from a neutral working directory;
the retired cases experiment namespace is absent. The original three cases
console commands remain installed. Final external-file and link verification
are recorded in the [acceptance record](../experiments/migrations/20261124_acceptance.json). No commits or pushes are included in this action.
