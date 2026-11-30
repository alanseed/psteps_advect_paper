# LK perimeter and enhanced-detection experiments

This directory publishes the numerical summaries, configurations and
verification records for three completed, paired synthetic analyses:

| Directory | Analysis | Independent pairs | Conditions per pair |
| --- | --- | ---: | ---: |
| `middle_tercile_v2` | Threshold/contrast changes to detection and tracking | 16 | 9 |
| `enhanced_detection_v1` | Enhanced detection, original dBR tracking | Same 16 | 22 |
| `enhanced_detection_kriging_v1` | Fixed Matérn kriging of experiment-2 vectors | Same 16 | 22 times 2 models |

All use the same observed middle-tercile rainfall parameter environment,
matched dense U/V moments, motion beta 2.5 and advection-only transport.
The three analyses are not independent validation cohorts.

The findings and full methods are documented in:

- [Perimeter proof of concept](../../docs/lk_perimeter_proof_of_concept.md)
- [Enhanced detection](../../docs/lk_enhanced_detection_experiment.md)
- [Matérn kriging comparison](../../docs/lk_detection_kriging_reanalysis.md)

Each subdirectory contains the frozen configuration, per-member metrics,
aggregate summaries and verification records copied byte-for-byte from its
accepted numerical archive. `publication_manifest.json` records archive
locations and checksums for these published files and the related source,
tests, reports and figures. Acceptance records describe the state when each
analysis was accepted, before this publication commit.

The original-rain fixed-grid RMSE is 0.60176 m/s for baseline IDW and
0.59948 m/s for its combined detector union. With Matérn fits to observed
LK components, the corresponding values are 0.59083 and 0.59126 m/s.
Additional eligible vectors therefore increase sampling density but provide
no detectable reconstruction benefit under the observed-component Matérn
fits in this selected environment. The older archived Matérn specification
gives a modest benefit with larger absolute errors. See the reports for
conditional uncertainty, oracle comparisons and limitations.

Large rainfall arrays, observation payloads, selected BSON source documents,
transport maps and source snapshots remain outside Git in the recorded
archives under `~/data/alan/psteps_advect_data/runs/paper/lk_perimeter/`.
The development `middle_tercile_v1` archive is superseded and is not published.
The tracked metrics and figures can be reviewed without those raw files;
rerunning the full numerical workflow requires the archived inputs and the
documented Python environment. No database records or paper manuscript were
modified.
