# E1 research database records and usage

The [characterisation protocol](event_characterisation_protocol.md) defines the
statistics. This is the database/query contract. Outputs are in `BOM_advection`;
operational rainfall in `BOM` and the original LK records are not modified.

## Collections and identities

| Collection | Identity | Contents |
| --- | --- | --- |
| `characterisation_runs` | `_id`: characterisation run name | Manifest/hash, status, source LK/field runs, conventions, frozen estimator settings, source identities and completion summary |
| `advection_characterisation` | Unique `(run_id, source_pair_id)` and `(run_id, storm_id, valid_time)` | One compact descriptor document per planned pair, including unavailable inputs |
| `event_characterisation` | Unique `(run_id, storm_id)` | Within-event distributions, availability, persistence, descriptor terciles and descriptive development/holdout label |

Per-time and event `_id` values are deterministic hashes of their run/source
identity. Every document has a `document_sha256`; completed documents are
insert-once and must match exactly on resume. Results must be selected using a
completed run from `characterisation_runs`. Documents from a partial run may
exist for checkpointing and must not be mistaken for a completed population.
No per-feature arrays or new GridFS uploads are made by E1.

Per-time source references include source pair ID/hash, source payload ID/hash,
source LK run, rainfall-parameter ID/run/hash, storm generation and storm ID.
Definitions common to all records are stored in the run manifest: domain/grid,
edge origin, source-location stage, units, moment convention, box sizes, global
estimator/gate, temporal lags, code hashes and package versions.

## Per-time fields

- `valid_time`, `nominal_previous_time`, `actual_times`,
  `actual_interval_seconds`: MongoDB UTC dates and physical elapsed seconds.
- `source_outcome`, `status`: original LK outcome and successful descriptor
  computation. `status: complete` can include missing input or non-credible
  global motion; inspect each component's status to determine its availability.
- `counts`: detected, tracked, rejected-outlier and accepted counts, or null
  when input tracking was unavailable. `rejected_fraction` uses tracked count
  as denominator and is null when that denominator is zero/unavailable.
- `lk`: status, n, `mean_u`, `mean_v`, `sd_u`, `sd_v`, `cov_uv`, `corr_uv`,
  component medians and MAD-based SD estimates. Velocities are projected x/y
  in m/s, covariance in m2/s2; SD/covariance use `ddof=0`. These describe
  feature-sampled apparent motion, not wind or guaranteed domain means.
  MAD scales use 1.4826022185 times median absolute departure from the component
  median, as a Normal-consistent robust scale convention.
- `support_status`, `support`: at keys `"5"`, `"10"`, `"25"`, `"50"`, store
  occupied/total boxes and fraction. `occupancy_10km` exposes the primary scalar
  directly. All tilings originate at the lower domain cell edge.
- `global_motion`: status, success, credible, `u`, `v`, displacement in pixels,
  correlation, valid pixel count, evaluations, runtime and optimizer message.
  Successful finite but non-credible values remain as diagnostics. Query
  `credible: true` for accepted global-motion summaries. Numerical success does
  not guarantee optimizer convergence or spatial representativeness.
- `local_global`: mean-component differences and RMS vector departure in m/s,
  defined only when local observations and credible global motion exist.
- `rainfall`, `rainfall_spectrum_status`: compact current-field descriptors,
  including WAR (`rain_fraction`), wet dBR moments, latent marginal fit moments,
  physical rain moments and **rainfall** spectral `beta_1`, `beta_2`. These are
  joined from the completed field-parameter run and are not latent motion beta.

Unavailable input produces null LK moments/counts/support and global
`unavailable_input`. A valid zero-feature case has zero occupancy with undefined
moments; a singleton has a mean but undefined variability/correlation. Constant
components have zero variability and undefined correlation. Null is never a
zero-motion fallback. Current rainfall metadata remain available when only the
predecessor is missing.

## Event fields

Each event contains its start/end/span, planned pair count, source/global outcome
counts, zero-feature count and `statistics`. Each scalar statistic includes
available n, median, quartiles, IQR and 10th/90th percentiles. Time points are
equally weighted within each event, including valid zeros. Global aggregate
statistics use credible estimates only, independently of local availability.

`persistence` records exact timestamp-matched 5/15/30/60-minute correlations and
pair counts for LK means, credible global U/V and primary occupancy. At least
ten matched pairs and nonconstant components are required. Missing values are
not filled. These descriptive correlations cannot separate latent persistence
from persistence of estimation errors.

`strata` contains equal-event midrank fractions and terciles for selected
descriptors; tied values remain together. The run summary records scalar
quantile boundaries and a candidate six-environment panel for review. Tercile
membership follows the recorded midrank rule, rather than assuming numerical
quantile boundaries split ties. `split` retains the prior 86/21 SHA256 storm
division; it is descriptive, not an untouched final forecast-validation split.

## Example queries

In a Mongo shell connected to the local research database:

```javascript
db.characterisation_runs.findOne({_id: "syd_2025_characterisation_v1", status: "complete"})

db.advection_characterisation.find(
  {run_id: "syd_2025_characterisation_v1",
   occupancy_10km: {$gte: 0.2}, "global_motion.credible": true},
  {storm_id: 1, valid_time: 1, "counts.accepted": 1,
   occupancy_10km: 1, lk: 1, global_motion: 1})

db.event_characterisation.find(
  {run_id: "syd_2025_characterisation_v1",
   "strata.rain_rain_fraction.tercile": 3},
  {storm_id: 1, start: 1, end: 1, split: 1,
   "statistics.occupancy_10km": 1, "statistics.global_speed": 1})
```

Indexes support run/pair/time identity, per-time accepted count, primary support
and global credibility. Event records are small enough to filter the 107-storm
population without adding an index for every statistic.

## Running and recovery

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/characterise_events.py --workers 12

# Resume only the same source/configuration/code identity; completed records are reused.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/characterise_events.py --workers 12 --resume
```

The external archive is under
`~/data/alan/psteps_advect_data/runs/paper/event_characterisation/RUN_ID/`.
A pilot requires `--pilot --run-id SEPARATE_PILOT_ID`; its partial event summaries
are engineering outputs, not annual descriptive statistics. Errors stop the
coordinator and leave the run incomplete for a compatible resume. A source/code
change requires a new run ID, never relabelling old completed records.
