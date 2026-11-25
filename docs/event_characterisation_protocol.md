# E1 event and global-motion characterisation protocol

25 November 2026. Implementation protocol following the accepted metadata design
and [paper evidence plan](paper_synthesis_and_evidence_plan.md). This describes
the intended calculation before the full run; results will be reported separately.

**Completed:** the [full-run findings](event_characterisation_findings.md) and
[database contract](event_characterisation_database.md) now describe the published
records. The run archive retains the original pre-result protocol snapshot.

## Sources and publication

Use completed `syd_2025_fixed_lk_v1` and `syd_2025_fields_v1` in `BOM_advection`,
the former's frozen 107-storm generation, domain, rainfall transform and input
identities. No acquisition, LK extraction or field-parameter estimation is
repeated. Read rainfall from `BOM` with missing values preserved and validate
the catalogue against the frozen source identity on every load.

Publish versioned records in three new `BOM_advection` collections:
`characterisation_runs`, `advection_characterisation`, and
`event_characterisation`. Unique run/pair and run/storm keys prevent duplicates.
Original research records and operational `BOM` are read-only. Completed derived
runs are immutable. Record source and configuration hashes, source code, units,
conventions, summaries and verification in a new external archive. Interrupted
runs resume only under the same manifest and source identities. A run becomes
complete only after read-back reconciliation, including unavailable outcomes.

## Per-time metadata

- Source LK run/pair/payload reference and checksum; rainfall-parameter reference;
  storm generation/ID, domain/product, nominal previous/current slots, actual
  observation times and actual elapsed seconds. Use UTC MongoDB dates.
- Source outcome and component-specific statistics/global/support availability.
- Detected/tracked/rejected/accepted counts and rejection fraction of tracked.
- Accepted-feature mean U/V and population (`ddof=0`) SDs, U–V covariance and
  correlation. Include component medians/MAD scales as compact robust diagnostics.
  Zero accepted vectors gives null motion; a single vector has a defined mean
  but null spatial variability/correlation, explicitly flagged. Constant components
  have zero SD and undefined correlation. These are projected x/y components in
  m/s, not geographic east/north or wind estimates.
- [Fixed-origin occupancy](lk_feature_support_findings.md) at 5/10/25/50 km,
  occupied and total counts, with the 10-km fraction directly searchable. Use
  accepted source locations, before declustering/interpolation, and lower cell
  edges as origin. Valid no-feature outcomes have zero support; unavailable pairs
  have null support.
- Global translation, displacement, physical U/V, correlation, valid pixel count,
  evaluations/runtime and optimizer message. Retain success/credibility separately.
- LK-mean minus global U/V and RMS accepted-vector departure from global, only
  when global translation is credible and local observations exist.
- Compact joined rainfall descriptors (WAR, wet dBR moments, physical rain moments,
  rainfall spectral slopes and fit status), including current fields whose
  predecessor is unavailable. Rainfall beta is explicitly labelled rainfall beta;
  latent-advection beta is not inferred or stored as a measured parameter.

## Global estimator

Reuse the core `estimate_global_translation` function through a single paper
adapter; its implementation source is hashed because it currently resides in
an internal core module. Apply the frozen cases rainfall transform to both
fields, retaining NaNs. Use the existing core defaults: maximum displacement
20 pixels per component, coarse factor 4, minimum 1000 valid pixels and maximum
80 refinement iterations. This is not a new global or LK parameter optimisation.
Convert displacement by pixel size divided by the recorded actual interval.

Credibility uses the existing global gate: successful finite estimate,
correlation at least 0.5, and absolute displacement below 0.95 times the search
limit in each component. Keep finite non-credible estimates as diagnostics, not
as zero motion. The core success flag denotes a usable finite fit, not necessarily
optimizer convergence; retain the optimizer message. Credibility does not prove
constant translation adequately represents deformation or establish accuracy.

## Event summaries and selection

Within each storm, summarize frame-level quantities with available counts,
median, quartiles/IQR and 10th/90th percentiles. Do not pool vectors across an
event or weight by vector count. Include valid zeros and preserve per-descriptor
availability; unavailable global motion must not suppress valid LK/rainfall
statistics. Record storm span, planned/available pairs and global outcome counts.

For motion/global/support persistence, calculate descriptive correlations at
nominal 5, 15, 30 and 60-minute separations, with matched-pair counts and a minimum
of ten available pairs per estimate. Match exact timestamps within each event;
never fill missing values. These are observed-descriptor correlations, not
latent/error persistence estimates. Their components are not independent samples.

Compute event-level tercile ranks/boundaries for WAR, texture, LK count, 10-km
occupancy, motion amplitude and global speed where defined, with tied values
sharing a midrank. Do not make a Cartesian classification across all axes.
Retain the previous SHA256 storm split (21 descriptive held-out storms, 86
development storms); these storms have appeared in descriptive analyses and
must not be called pristine final nowcast validation. Provide a six-case
candidate panel: one development and one held-out source in each WAR tercile,
contrasting rainfall texture where possible. This is reproducible selection
metadata for review, not approval to launch a synthetic matrix.

## Boundaries and validation

The run completes the agreed per-time/event metadata, global translation,
descriptive persistence and candidate strata. It does not implement latent-beta
inference or a calibrated Sydney chi30 rainfall-evolution estimator. Global
image correlation is retained, but must not be renamed chi30 or an independent
growth/decay timescale. The evidence plan's cadence-scaled evolution calibration
remains explicit follow-up before setting Sydney-representative evolution trials.

Check a small multi-storm pilot, including an unavailable predecessor and the
single-vector field. Test moment/missingness/constant-component handling,
global sign and interval conversion, credibility, idempotent publication,
resume identity guards and event aggregation. Benchmark throughput before the
full run. On full read-back, reconcile every source pair, source counts, document
checksums, field links, occupancy against the completed support archive and all
event counts. Independently recalculate selected moments and global image
correlations. Export searchable scalar tables and publication-ready greyscale
figures with captions. Numerical data remain outside Git.
