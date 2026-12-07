# Forward Eulerian velocity persistence in Sydney

All 107 storms contribute at each of the 12 nominal five-minute lags through one hour. The [primary figure](../figs/paper_figs/forward_eulerian_temporal_semivariograms.pdf) shows the signed velocity components analysed separately using the wet-endpoint semivariogram in the [protocol](eulerian_velocity_persistence_protocol.md). The [curve table](../figs/paper_figs/forward_eulerian_temporal_semivariograms_curves.csv) includes storm, time-pair and cell-pair counts, actual lag extrema, pointwise storm-bootstrap intervals, and estimates after spatial centring on the common mask. The [rain-support sensitivity](../figs/paper_figs/forward_eulerian_temporal_semivariograms_sensitivity.pdf) and [distance-to-track curves](../figs/paper_figs/forward_eulerian_temporal_semivariograms_distance.pdf) have separate editable captions.

| Lag | Time pairs | Wet cell pairs | U semivariance (m²/s²) | V semivariance (m²/s²) |
|---:|---:|---:|---:|---:|
| 5 min | 23,005 | 166,874,884 | 11.43 | 6.17 |
| 30 min | 22,470 | 121,947,253 | 14.06 | 8.62 |
| 60 min | 21,828 | 102,933,326 | 13.79 | 9.78 |

The five-minute RMS changes from the equal-storm mean semivariances are 4.78 and 3.51 m/s. Across storms, the medians of the individual storm RMS changes are 1.34 and 1.13 m/s. The three largest storm contributions for each component account for 55% of the five-minute U estimate and 41% of the V estimate. This contrast matters when using the curves to describe a typical storm. Adjacent analyses share one radar scan; agreement between them measures reconstructed-field persistence and provides no independent velocity truth.

## Inputs and verification

The reconstruction archive contained 23,112 available forward fields and 22 missing records due to missing or uncatalogued rainfall input. The code checked the dense and sparse payload hashes and matched rain to the earlier image of each interval. Of the available fields, 23,095 have an actual interval of exactly 300 seconds. Six track-origin times differ from their nominal times. For nominal five-minute lag pairs the observed elapsed times range from 180 to 420 seconds.

An independent database readback for the first storm in catalogue ID order reproduced wet-cell and time-pair counts at all 12 lags and agreed with both component semivariances within $1.1\times10^{-15}$ m²/s². The first two available July fields have origins at 03:55 and 04:00 UTC on 30 June 2025. Their 3,662 eligible wet cells give U and V semivariances of 0.150 and 0.463 m²/s². Numerical checks cover signed linear increments, partitioning of support bands, five-minute equality of wet-endpoint and continuous-rain masks, and invariant support in the fixed-cohort sensitivity.

Run in this worktree with the BOM cases environment and the original reconstruction archive and BOM database available.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python scripts/forward_eulerian_curves.py --workers 10
python scripts/verify_forward_eulerian.py
python scripts/report_forward_eulerian.py
```

The local run directory `results/forward_eulerian_v1` contains restartable storm checkpoints, per-storm estimates and verification reports. The forward curves use physical velocities as archived. The backward-tracking and previous-field versus current-track experiments remain separate.
