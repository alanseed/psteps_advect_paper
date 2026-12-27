# E2 compact corrected-observation pilot

Completed 2026-12-01: 108 backward-tracked pairs, two blocks in each of six environments, nine motion conditions. The [shared protocol](corrected_rainfall_observation_protocol.md) defines screening, storage-equivalent observations, t0 → t−5 tracking, direct backward truth and provenance. This is a conditional development pilot.

## Result

All 108 fields have at least 20 Gaussian8-eligible vectors. Support shared across every comparator kernel is available in 97/108 fields. Gaussian10 has the lowest equal-field mean loss among the tested Gaussians in all nine conditions; Gaussian8's penalty is only 0.9–3.3%. This suggests a small response shift after correcting the observations, while retaining Gaussian8 as a reasonable reference for the next analysis. It does not establish a new optimum or justify silently recalibrating the main experiment.

| Motion beta | Component SD (m/s) | Gaussian8 support | Common support | Lowest Gaussian sigma (km) | Gaussian8 excess loss |
|---:|---:|---:|---:|---:|---:|
| 2.3 | 0.7 | 12/12 | 10/12 | 10 | 0.93% |
| 2.3 | 1.1 | 12/12 | 11/12 | 10 | 2.47% |
| 2.3 | 1.9 | 12/12 | 11/12 | 10 | 2.87% |
| 2.7 | 0.7 | 12/12 | 11/12 | 10 | 1.98% |
| 2.7 | 1.1 | 12/12 | 11/12 | 10 | 2.74% |
| 2.7 | 1.9 | 12/12 | 11/12 | 10 | 3.34% |
| 3.1 | 0.7 | 12/12 | 11/12 | 10 | 1.80% |
| 3.1 | 1.1 | 12/12 | 10/12 | 10 | 2.90% |
| 3.1 | 1.9 | 12/12 | 11/12 | 10 | 1.49% |

The comparator set is identity, Gaussian sigma 4/6/8/10/12 km, and disk radius 15 km. Loss is mean squared error per velocity component, evaluated on the *same common vector locations* within each field and averaged equally across supported fields. Ratios compare Gaussian8 with the lowest supported mean Gaussian loss. The 5% line in the figure is a descriptive guide, not a pre-powered equivalence test. All-kernel support excludes more fields than Gaussian8-only support; neither demonstrates full spatial-variogram support.

![Corrected E2 pilot](../figs/corrected_observation/corrected_e2_pilot.png)

Editable caption: [text](../figs/corrected_observation/corrected_e2_pilot_caption.txt). Machine-readable losses and support counts: `experiments/rainfall_observation/corrected_pilots_v2/summary.json` and `per_pair_metrics.csv`.

## Interpretation and next step

Observed rainfall limits remove subthreshold internal texture and can change feature populations. The corrected numerical pipeline and backward direction are verified; this does not validate population fidelity. Only 8/12 initial scenes met native spectral calibration tolerance, realised rain fractions are lower than inputs, one environment required a parameter replacement, and rounding changed placement slightly in five nonreplacement blocks. These limits are detailed in the shared protocol.

A full corrected E2 rerun should retain Gaussian8 as the declared reference, evaluate the same comparator set and preserve support distinctions. Before freezing that rerun, review realised rainfall occurrence and spectral fidelity and explicitly decide whether the existing native calibration policy remains adequate. Preserve the original archive and do not treat these 12 reused development blocks as independent held-out validation. No full run or filter retuning is authorised by this pilot report.
