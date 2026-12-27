# Corrected observation compact pilots, v2

Completed 2026-12-01 on `experiment/rainfall-observations`, based on `32bcb3d`.

- [Shared protocol](../../../docs/corrected_rainfall_observation_protocol.md)
- [E2 report](../../../docs/e2_corrected_observation_pilot.md): 108 pairs.
- [E5 report](../../../docs/e5_corrected_observation_pilot.md): 72 pairs.

Both detect at t0 and track backwards to t−5. Twelve paired blocks, six fixed environments; earlier archives are preserved. Full payload archive: `/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_pilots_v2`. The adjacent v1 archive contains superseded preparation only. This folder contains compact review copies; source BSON, pair arrays, block checkpoints, full per-pair JSON, source snapshots and candidate-screen inventory remain external.

From the worktree, using the `bom_cases` interpreter:

```bash
export PYTHONPATH=src
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python -m psteps_advect.corrected_pilots run --output /home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_pilots_v2
python scripts/report_corrected_pilots.py --archive /home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_pilots_v2 --figures figs/corrected_observation
```

The first command validates and skips the completed blocks. The report command repeats full independent verification and rewrites derived reports/figures; it does not regenerate numerical pairs. `prepare --output NEW_PATH` requires the original read-only parent archives, E1 characterization and BOM source documents; use a new directory for a new experiment identity. The execution snapshot rejects changed numerical code/dependencies. A rerun of a reporting command changes derived artefacts and should be followed by a new acceptance inventory.

`acceptance_manifest.json` hashes the external archive and review/source snapshots at closure. It excludes itself, transient Python caches and the empty coordinator lock. Focused tests: 22 passed; the existing native reverse-LK control emitted one singular-matrix outlier warning. All 372 block/pair files retained both hashes and modification times on resume.

These are conditional development results, not full-run acceptance. The report documents the parameter replacement, initial-field calibration/occurrence limits, changing feature support and different E2/E5 parent motion calibrations. No full run, encoding optimisation, new covariance fit, commit or push is included in this task.
