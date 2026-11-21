# Hybrid rainfall advection experiments

Reproducible experiments for a scientific paper evaluating hybrid global translation
and Lucas–Kanade advection. The earlier classified-advection worktree is a source
of methods and provenance; its full experiment history is not imported here.

## Layout

- `src/psteps_advect/` — paper-specific experiment and verification code (add when needed).
- `scripts/` — paper experiment and figure-generation entry points (add when needed).
- `configs/` — versioned data, domain and method settings.
- `experiments/` — frozen experiment definitions, train/development/test splits,
  random seeds and run specifications.
- `docs/` — scientific protocol, data provenance and design decisions.
- `tests/` — targeted correctness and scientific-contract checks.
- `results/figures/`, `results/tables/` — selected paper outputs with run identifiers.

Bulk data live outside Git at `~/data/alan/psteps_advect_data/`:

```text
psteps_advect_data/
├── metadata/nci_rainfields3/                 # source guide, README, licence
├── raw/nci_rainfields3/71/YYYY/prcp-crate/   # original daily ZIPs
├── rainfields/nci_rainfields3/71/YYYY/MM/DD/ # native NetCDF files
├── manifests/nci_rainfields3/71/YYYY/        # catalogue, inventory, daily hashes/gaps
├── processed/                              # future versioned grid/mask products
└── runs/<experiment>/<run-id>/              # future arrays, diagnostics and logs
```

Keep the raw archives immutable. Native NetCDFs can be regenerated from them.
Processed products must record source hashes, grid transformations, units and masks.
Run records should include the Git revision, environment, configuration hash and
input manifest. Preserve unavailable data as missing, never as observed dry.
Select event splits before tuning; keep independent evaluation separate from
classifier training and development. Publish compact manifests and selected outputs
with the paper; do not commit the rainfall archive.

## Bureau acquisition and processing

The [pysteps_param_bom_cases repository](https://github.com/alanseed/pysteps_param_bom_cases)
owns NCI acquisition, Bureau source decoding, domain processing and future archive
runners. Follow its README to run the downloader with `--year 2025`; it defaults
to the external data directory above. The downloader and its tests live there.
The study owner accepted 2025 coverage. Retain the native Albers projection,
with a likely 1 km analysis grid pending aggregation validation.

This repository owns study event selection, frozen method configurations,
independent verification and paper outputs. Record the Bureau cases revision and
input manifest in each experiment. Reusable algorithms belong in their runtime
packages rather than being duplicated between cases and paper repositories.

See [data provenance and study decisions](docs/data.md).
