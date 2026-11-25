# E1: LK feature box-occupancy methods and findings

Completed 25 November 2026 under the [agreed support plan](lk_feature_support_plan.md).
This completes the support-descriptor component of E1; full event motion
statistics, global translation and the other E1 components remain separate work.
No fractal dimension or latent beta was fitted, and LK was not rerun.

## Population and geometry

Read the complete `syd_2025_fixed_lk_v1` sparse archive from `BOM_advection`,
referencing its frozen 107-storm population. The analysis reconciles all 23,134
pairs: 23,112 available vector records, 22 unavailable predecessors, and
3,454,812 accepted vectors. There are no valid zero-accepted-feature records
in this source run. The single-vector field is included: occupancy has no
minimum-count or standardisation requirement.

Use accepted source feature locations, before declustering/interpolation, in
the ascending projected-y coordinate convention. Rejected tracks do not occupy
boxes. Check source pixel locations against stored projected locations for every
decoded payload.

The stored domain `start_x` and `start_y` are first-pixel centres at −124,500 m.
The fixed box origin is therefore the domain's lower cell edge, (−125,000,
−125,000) m. Each side of the footprint is 250 km. This half-pixel distinction
is important: anchoring at the first centre would shift the intended tiling.

At 5, 10, 25 and 50 km count respectively 2,500, 625, 100 and 25 complete boxes.
All selected scales tile this domain exactly. A box is occupied if at least
one accepted source location lies in it. Half-open boxes assign an internal
edge to its positive-side box. There is no wrapping, origin averaging, partial-
box correction or rainfall-area normalisation.

The occupied fraction is occupied boxes divided by total complete boxes.
The primary descriptor is the 10-km fraction, retained alongside feature count;
all four scales form the occupancy curve. This describes observation support
over the full latent-motion estimation domain. It is not the fraction of
rainfall sampled, a 10-km resolution claim or an uncertainty/error estimate.

Unavailable pairs have null fractions and accepted counts. A valid processed
pair with no accepted features would have zero fractions; tests exercise this
case even though it does not occur in the present archive. Invalid coordinates
or inconsistent source arrays fail validation rather than being clipped or
silently omitted.

## Results

Across all 23,112 available valid times, with equal time weights:

| Box side (km) | Median occupied fraction | Interquartile range | 10th–90th percentile range |
| --- | ---: | ---: | ---: |
| 5 | 0.0424 | 0.0256–0.0744 | 0.0184–0.1296 |
| **10** | **0.1280** | **0.0800–0.2128** | **0.0576–0.3520** |
| 25 | 0.3100 | 0.2200–0.4500 | 0.1500–0.6300 |
| 50 | 0.5200 | 0.4000–0.6800 | 0.2800–0.8400 |

The median primary fraction corresponds to 80 occupied boxes out of 625.
These are descriptive population quantiles, not confidence intervals; longer
storms contribute more valid times. Occupancy changes markedly between cases
and scales, providing the intended compact support description without a
scaling fit.

Event records retain pair/availability/zero-feature counts and the median,
quartiles, IQR and 10th/90th percentiles of accepted count and each occupancy
fraction. Available times, including any valid zeros, receive equal weight
within each event. Features are not pooled across times. The median across the
107 event-specific median 10-km fractions is 0.1072, with an interquartile range
of 0.0816–0.1672. This equal-event summary differs from the equal-time summary
above and must not be substituted without changing the stated estimand.

The population remains the qualifying Sydney 2025 storms, not an unconditional
or long-term rainfall climatology. No observed relationship between this support
metric and motion-estimation error has been established here.

## Figures

- [Occupancy distribution and multiscale summary](../figs/lk_feature_support_occupancy.pdf)
  ([PNG](../figs/lk_feature_support_occupancy.png),
  [caption](../figs/lk_feature_support_occupancy_caption.txt)).
- [Accepted locations on the fixed 10-km grid](../figs/lk_feature_support_examples.pdf)
  ([PNG](../figs/lk_feature_support_examples.png),
  [caption](../figs/lk_feature_support_examples_caption.txt)).

The example panel uses low, middle and high occupancy ranks among the first
available pair per storm. These are reproducible geometry illustrations, not
annual-population terciles or a new scientific case-selection rule. Dates,
counts and fractions are in the caption. Figures are greyscale PDF and 400-dpi
PNG, with a separate rendering/hash provenance record.

## Verification and outputs

The six-storm engineering pilot completed first. All source payload checksums
and array inventories were verified in the full pass, with accepted/rejected
count and pixel-to-projected-coordinate checks. All source outcomes, storm
identities and accepted-vector totals reconcile with the completed run. The
source publication was checked again before completing the output.

An independent histogram2d calculation on the first available field in each of
107 storms agrees with floor/index counting at all four scales. Archive
read-back verifies file hashes, every CSV fraction/count bound and all event
medians using the standard-library median implementation. The suite passes
**90 tests**, including nine new occupancy tests for the cell-edge origin,
denominators, half-open boundaries, duplicates, partial edge strips, invalid
coordinates, empty/single-feature sets, missing-versus-zero and event weighting.

The [completed analysis archive](../../../data/alan/psteps_advect_data/runs/paper/feature_support/syd_2025_support_v1/)
contains:

- `per_time.csv`: one row for every planned pair, including unavailable outcomes.
- `per_event.csv` and `per_event.json`: summaries for all 107 storms.
- `experiment.json`, `source_inventory.json` and `summary.json`: definitions,
  source references, payload identities and descriptive summaries.
- `feature_support_source.py` and `paper_software_identity.json`: frozen numerical
  source and paper/cases source identities.
- `examples.npz`, `verification.json`, `readback_verification.json` and
  `status.json`: plotted locations, checksums, numerical/read-back checks and
  completion record.

These are linked derived analysis products outside MongoDB. The source database
and existing LK payloads were read only; no operational or sparse records were
modified. E1 can join the per-time/event records by source run, storm and time
using the recorded inventory. Database publication, if needed later, is a
separate integration step.

Implementation: [occupancy analysis module](../src/psteps_advect/feature_support.py),
[runner](../scripts/analyse_lk_feature_support.py) and
[tests](../tests/test_feature_support.py).

```bash
# A new run requires a new archive directory; existing archives are not overwritten.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/analyse_lk_feature_support.py \
  --archive ~/data/alan/psteps_advect_data/runs/paper/feature_support/NEW_RUN

# Regenerate figures from the completed checksummed archive without database access.
python scripts/analyse_lk_feature_support.py --render-only \
  --archive ~/data/alan/psteps_advect_data/runs/paper/feature_support/syd_2025_support_v1
```

For an engineering-only run use `--pilot` with a distinct archive and figure
directory. The pilot reads the earliest vector pair in six evenly spaced source
storm identities. It is an implementation check and is not used for population
summaries. Numerical and figure products for the full run remain separate.
