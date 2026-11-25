# Study data and processing decisions

Bureau acquisition and source documentation are maintained in
[pysteps_param_bom_cases](https://github.com/alanseed/pysteps_param_bom_cases).
Use its Rainfields3 downloader and retain raw ZIPs and native NetCDFs outside Git.

## Selected dataset: Terry Hills (71), 2025

A filename inventory audit on 20 November 2026 found 362 of 365 daily ZIPs in the
NCI catalogue. The missing archives were 13 April, 19 June and 18 November.
The 6 April ZIP contained no matching rainfields. Available ZIP inventories
contained 101,436 distinct timestamps versus 105,120 expected five-minute slots
(96.5% by count, not validated five-minute completeness).

The longest interval between available timestamps was about 58 hours on
17–19 November; another was about 44 hours on 18–20 June. Irregular scan times
also occur. These are archive coverage findings, not confirmed radar outage
causes. The audit read ZIP central-directory filenames only: internal time
coordinates, CRCs and spatial pixel coverage remain to be validated.

Audit details and the audit script are stored under the external data root at
`manifests/nci_rainfields3/71/2025/`. The audit did not download the full year.

On 20 November 2026, the study owner accepted the observed 96.5% availability
and selected 2025. Retain the native Albers Equal Area projection. A 1 km
analysis grid is the preferred direction; the aggregation and mask policy
remain to be validated. Download native 500 m files unchanged.

## Ownership and scientific contracts

- Bureau cases package: acquisition, native decoding, grid preparation and
  archive ingestion/runners.
- This paper repository: fixed event splits, experiment definitions, evaluation,
  figures and tables.
- Shared runtime packages: reusable algorithms and suitable storage/grid tools.

The original classified method was registered for 1 km / 300 s input; native
Rainfields3 grids are 500 m. Initially prefer a documented aggregation in the
native Albers projection, subject to geometry and mask validation. Any different
projection requires an explicit, independently checked remapping method.

## Decisions still to freeze

- Event and sequence eligibility in the presence of the accepted archive gaps.
- Finalise the likely 1 km aggregation, including its missing-pixel policy.
- Radar-domain boundary, missing-area and temporal alignment policies.
- Baselines, classifier-training provenance and independent event splits.

Acquisition must not fill outages or replace missing pixels with zero. Rain-rate
fields must not undergo the WRNZ timestep-depth conversion. Keep CC BY-NC 4.0
data terms separate from code licensing; retain source attribution and licence.

## Processing status at the 24 November repository migration

The earlier audit and pending choices above describe initial study setup.
Ingestion, the 107-storm catalogue, fixed-LK processing and field-parameter
processing have since completed. See the cases
[ingestion/storm acceptance](../../pysteps_param_bom_cases/docs/2025_ingestion_and_storms.md)
and [LK/field-parameter acceptance](../../pysteps_param_bom_cases/docs/2025_lk_and_field_parameters.md)
for the actual processing contracts, domain, missing-data policy and results.
Scientific analysis now lives here; those operational products and completed
external runs retain their original identities. See the
[migration record](repository_migration.md).
