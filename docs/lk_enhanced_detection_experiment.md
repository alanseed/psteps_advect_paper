# Experiment 2: enhanced detection with original-image tracking

## Outcome

Separating feature detection from tracking works as intended. It supplies
additional usable locations without the tracking-error increase found when
enhanced-contrast images were also used for tracking in experiment 1.
The combined detector union increases mean eligible vector count from 91.0
to 107.9 and lowers mean sparse-vector RMSE from 0.5821 to 0.5738 m/s.

On a fixed grid within the original raining area, the mean IDW reconstruction
RMSE decreases from 0.60176 to 0.59948 m/s, approximately **0.38%**. Error in
the original large support gaps is essentially unchanged. This is a small
conditional gain, not a substantial improvement in recovering unsampled motion.
Simple binary-mask detection captures most of the gain observed here.

Archive:
`~/data/alan/psteps_advect_data/runs/paper/lk_perimeter/enhanced_detection_v1/`.
Worktree: `/home/alanseed/alan/psteps_advect_perimeter`, branch
`experiment/lk-perimeter`. Experiment 1, the paper checkout, and the database
are unchanged. No new rainfall or motion realisations are generated.

## Paired design

Reuse all 16 checksummed synthetic pairs from
`middle_tercile_v2`, the accepted [experiment-1 archive](lk_perimeter_proof_of_concept.md).
The observed parameter source is 9 August 2025, 08:25 UTC: latent mean
3.1881 dBR, latent SD 4.5859 dBR, rain-fraction input 0.096, all in their
respective middle terciles. Mean realised rain fraction above the generator's
positive-dBR cutoff is 0.07398. Retain the same spectral parameters, native
rain-rate transport over 300 seconds, dense U/V means and SDs, and motion
beta 2.5. There is no rainfall evolution, periodic wrapping or new seed selection.

Feature detection uses ten representations of the first image:

- Original dBR, threshold 1 mm/h and 0.1 dBR below-threshold contrast.
- Enhanced dBR at thresholds 1, 2 and 5 mm/h, each with contrasts 3 and 10 dBR.
- Binary masks at thresholds 1, 2 and 5 mm/h.

For enhanced dBR, retain 10 log10(rain rate) above threshold T and use
10 log10(T) minus the chosen contrast below it. Binary masks use one above
the threshold and zero below. Threshold comparisons are strict. Missing
pixels remain missing. Each representation passes through the same native
three-pixel morphological opening and Shi-Tomasi detector, including pySTEPS'
per-image scaling to 0–255 and uint8 conversion.

Evaluate each detector alone, each alternative in union with the original
detector, and three larger unions: original plus all enhanced dBR detectors;
original plus all binary detectors; original plus every detector. There are
**22 conditions and 352 member/condition evaluations**.

Every condition tracks the supplied coordinates using the **same original
dBR pair**, with threshold 1 mm/h and dry value -0.1 dBR, and unchanged
pySTEPS preparation, image scaling, LK settings and outlier rejection.
The proposed fixed offset/multiplier for tracking-image conversion is deferred.

The orchestration calls existing pySTEPS detection and tracking functions;
it does not replace OpenCV's tracker or modify the installed packages.

## Unions and provenance

Keep all original detections first, then consider additional detectors in a
fixed declared order, using each detector's native quality-ranked ordering.
Reject additions closer than five pixels to any retained candidate. Cap the
combined list at 1,000 points, matching the existing detector maximum; the
cap does not constrain these realised unions. No comparisons between corner
scores from different image representations are used.

Save each raw detector list, each combined coordinate list, and the source
detector supplying every retained coordinate. For each condition also retain
successful tracks, native outlier flags, availability masks, transport truth,
errors, perimeter proximity and distances from original baseline support.

Unions preserve original **detections**, but native outlier rejection is
recalculated on each resulting vector population. Consequently an original
track may become accepted or rejected. In the combined union, seven baseline
eligible tracks are lost across the 16 members and one previously ineligible
baseline location becomes eligible. All shared-source velocity estimates
remain **exactly identical** to baseline. Sparse RMSE changes therefore reflect
the selected population, not improved estimation at unchanged coordinates.

Use the experiment-1 novelty definition: a gained eligible location is more
than two pixels from every eligible original baseline location. The
five-pixel union separation generally makes additions more widely separated.
Perimeter proximity is within two pixels of any of the 1, 2 or 5 mm/h
retained-side contours. Of the combined union's 278 gained eligible locations
across members, all 278 satisfy that perimeter definition. One of these is
the original-detector location restored by changed outlier rejection.

## Truth and fixed-grid evaluation

Retain experiment 1's forward finite-interval displacement reference from
inverting the saved renderer pullback map. Do not approximate it as Eulerian
velocity multiplied by the image interval. Eligible tracks must pass native
outlier rejection and have source, estimated destination and true destination
at least 20 km from the relevant image edge or unavailable pixel.

Construct each member's evaluation grid **before inspecting detector outputs**:
all integer source-pixel centres with initial rain rate greater than 1 mm/h,
finite transport truth, and source/true-destination clearance of at least
20 km. The same grid and truth are used for every condition, including
detectors using 2 or 5 mm/h thresholds. There are an average of 3,296 grid
points per member.

Interpolate each condition's eligible sparse estimates to that grid using
eight-neighbour IDW with distance power 1.25, without declustering. This fixes
the reconstruction rule while changing the observations. It is a diagnostic
reconstruction, not a fitted kriging model or operational nowcast validation.

Also assess the fixed subset more than 10 km from any eligible original
baseline vector: an average of 231 grid points per member. The gap subset
is defined from baseline once and stays unchanged in every condition.
Repeat the grid comparison using 40-km source/true-destination clearance.
The sparse observations retain their original 20-km eligibility in this
40-km **evaluation-grid** sensitivity; it is not a rerun removing all sparse
observations within 40 km. Neither endpoint buffer guarantees complete
multiscale pyramid support.

Finally, repeat IDW using exact transport truth at the eligible observation
coordinates. This oracle diagnostic measures the utility of the selected
locations without tracking error. It is not an achievable estimator.

## Results

Values below are equal-member means. Sparse RMSE and reconstructed RMSE are
Euclidean-vector RMSE in physical m/s. The enhanced labels specify threshold
in mm/h followed by contrast in dBR. Every row tracks on original dBR images.

| Detector configuration | Eligible tracks | Sparse RMSE | Fixed-grid RMSE | Gap-grid RMSE |
| --- | ---: | ---: | ---: | ---: |
| Original | 91.0 | 0.5821 | 0.60176 | 0.84655 |
| Enhanced 1 / 3 alone | 97.9 | 0.5908 | 0.60273 | 0.84931 |
| Enhanced 1 / 10 alone | 101.4 | 0.5848 | 0.60090 | 0.84072 |
| Binary 1 alone | 107.8 | 0.5830 | 0.59920 | 0.83764 |
| Original + enhanced 1 / 10 | 99.7 | 0.5796 | 0.60090 | 0.85062 |
| Original + binary 1 | 104.1 | 0.5762 | 0.59996 | 0.84603 |
| Original + all enhanced | 102.1 | 0.5785 | 0.60049 | 0.85152 |
| Original + all binary | 106.8 | 0.5748 | 0.59946 | 0.84668 |
| Original + all detectors | 107.9 | 0.5738 | 0.59948 | 0.84702 |

The combined union adds 6.6 occupied 10-km boxes and loses 0.4 on average,
increasing total occupancy from 74.2 to 80.4 boxes. This is spatial support,
not a count of statistically independent observations.

For the combined union, the mean paired fixed-grid RMSE change is
-0.00228 m/s. A 4,000-draw paired member-bootstrap interval is approximately
-0.00440 to -0.00038 m/s, and 12 of 16 members improve. This interval describes
Monte Carlo variation for the selected environment. It is exploratory,
unadjusted for the 22 comparisons, and does not establish a population-level
winner or independent validation.

The combined union's change on the fixed gap subset is +0.00047 m/s, with
bootstrap interval -0.00757 to +0.00730 m/s. The 40-km evaluation-grid change
is -0.00139 m/s, with interval -0.00411 to +0.00085 m/s. Thus the small primary
gain is not compelling evidence of improved estimation in the larger support
gaps, and its interval includes zero under the larger grid buffer.

### Information in the new tracks

Across the 278 combined-union gained locations, pooled tracking RMSE is
0.5293 m/s versus 0.5379 m/s for a prediction from the original baseline
vectors at those locations. This is a small aggregate local advantage,
consistent with the small reconstruction improvement. It differs from
experiment 1, where tracking on enhanced images degraded the gained estimates.

The oracle fixed-grid reconstruction improves from 0.4738 to 0.4564 m/s,
approximately 3.7%. The selected locations have geometric value, but the
gain is substantially reduced when using their actual LK estimates.
This comparison does not partition errors additively: interpolation and
tracking errors can interact and covary.

Binary masks provide a useful simple source of extra candidates. Original
plus all binary masks achieves almost the same reconstruction RMSE as the
larger combined union. Higher-threshold detectors used alone select fewer,
often easier tracks: their sparse errors are lower (roughly 0.52–0.53 m/s),
but their fixed-grid reconstruction errors rise to about 0.62–0.73 m/s.
This illustrates why accuracy on a changing vector population alone is
insufficient for judging useful information.

The finding supports separating detection and tracking as an engineering
option. In this low-motion-variability environment, expanding candidate
support has a modest realised benefit. Broader rainfall/motion environments
and an independent evaluation set are needed before selecting a configuration
for the core package or making a general optimisation claim.

## Verification, artifacts and reproduction

- [Counts, sparse errors and paired reconstruction changes](../figs/enhanced_detection/enhanced_detection_summary.png)
- [Original and gained locations for fixed member zero](../figs/enhanced_detection/enhanced_detection_locations.png)
- [Fixed-grid error maps for fixed member zero](../figs/enhanced_detection/enhanced_detection_grid_errors.png)

PDF equivalents and editable captions accompany these figures. Member zero
is fixed by seed order, without choosing an illustrative outcome after analysis.
The complete 22-condition table is `summary.csv` in the numerical archive.

All 25 targeted tests pass, with one existing singular-matrix warning in the
E2 reverse-LK control. Verification reads every parent/output checksum and
all 352 results, confirms exact agreement of baseline with experiment 1,
checks fixed grid/gap membership and transport-map closure, and independently
reconstructs IDW predictions and errors. It reruns all ten native detectors
and all 22 tracking/outlier conditions for member zero. Maximum shared-track
velocity difference is zero, and maximum transport closure is below
0.0001 pixels. Sources, package versions, parent identities, per-member
checkpoints and review artifacts are archived separately from experiment 1.

```bash
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/home/alanseed/miniconda3/envs/bom_cases/bin/python
# Prepare requires a NEW output directory; run is restartable with frozen identity.
$PY -m psteps_advect.enhanced_detection prepare \
  --parent /path/to/middle_tercile_v2 --output /path/to/NEW_ARCHIVE
$PY -m psteps_advect.enhanced_detection run --output /path/to/NEW_ARCHIVE
$PY scripts/verify_plot_enhanced_detection.py \
  --archive /path/to/NEW_ARCHIVE --figures figs/enhanced_detection
$PY -m pytest -q tests/test_enhanced_detection.py tests/test_perimeter_experiment.py \
  tests/test_e2_experiment.py tests/test_e2_backward.py
```
