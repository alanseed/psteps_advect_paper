# E1 plan: LK feature support from box occupancy

Agreed 25 November 2026. This records the selected support metric and its
implementation plan. The pilot and full 107-storm pass are now complete; see
the [methods and findings](lk_feature_support_findings.md).
It forms part of [E1 event characterisation](paper_synthesis_and_evidence_plan.md).

## Decision and scope

Describe the spatial support of accepted LK features using occupied-box
fractions at **5, 10, 25 and 50 km**. Use the **10-km fraction as the primary
scalar**, alongside the accepted feature count. Keep all four fractions as the
occupancy curve.

Boxes are fixed to the domain origin. Count only boxes completely inside the
domain, with no shifted-grid averaging or partial-box correction. This is a
simple geometric descriptor of observation support for latent-motion estimation.
It does not estimate a fractal dimension, latent beta, tracking accuracy or
motion resolution. Rainfall-related clustering is part of the geometry being
described, not something to remove or test against a uniform network.

This decision supersedes the proposed D2/box-dimension experiment in the
[earlier feature-dimension proposal](lk_feature_dimension_proposal.md). A minimum-
count calibration, thinning study, scaling fit and nearest-neighbour comparison
are not prerequisites for E1 support metadata.

## Per-valid-time calculation

Use the accepted sparse feature locations at the same recorded location stage
as the existing spatial analyses, before dense interpolation or declustering.
Verify their source/endpoint convention and convert to projected domain-relative
kilometres consistently. Derive the domain origin and footprint from its grid
metadata, not the minimum/maximum occupied locations or pixel-centre span.
The 250-pixel domain at 1-km spacing has a 250-km footprint.
Its origin is the lower cell edge: the stored first-cell centre minus half a
pixel in both projected axes (−125,000 m for the current Sydney domain).

For a rectangular domain of width Lx and height Ly, at box size b use

$$
n_x=\lfloor L_x/b\rfloor,\qquad n_y=\lfloor L_y/b\rfloor,
\qquad B_b=n_xn_y.
$$

Tile from the fixed origin. The counted region is
$[0,n_xb)\times[0,n_yb)$; any remaining edge strips are outside the counted
boxes. Assign locations using half-open boxes, so a point on an internal edge
belongs to exactly one box. Do not wrap, move or clip points into boxes.
Invalid or out-of-domain coordinates are reported as a data-validation problem.
If there are no complete boxes at a requested scale, that fraction is undefined.

A box is occupied if it contains at least one accepted feature, irrespective
of the number of additional features in it. Calculate

$$
f_b=\frac{B_{b,\mathrm{occupied}}}{B_b}.
$$

For the current 250 x 250-km domain every selected scale tiles the domain exactly:

| Box side (km) | Grid of complete boxes | Total boxes |
| --- | --- | ---: |
| 5 | 50 x 50 | 2500 |
| 10 | 25 x 25 | 625 |
| 25 | 10 x 10 | 100 |
| 50 | 5 x 5 | 25 |

Thus the primary metric is $f_{10}=B_{10,\mathrm{occupied}}/625$. No minimum
feature count is needed. A valid processed pair with no accepted features has
zero occupied boxes and zero fractions. An unavailable input/tracking outcome
has null fractions and an explicit status, not zero support. Preserve the
source pipeline's distinction between genuine no-feature outcomes and failures.

## Records and event summaries

For each valid time retain source run/pair/event references, accepted count,
box sizes, occupied and total box counts, fractions, and calculation status.
Record method version, domain identity, fixed origin and location convention
in the characterisation-run metadata. The 10-km fraction should be directly
accessible as the primary support descriptor. Keep derived records linked to
the existing sparse archive; do not replace or regenerate LK vectors.

At event level summarize each fraction by its median, interquartile range and
10th/90th percentiles across available valid times, together with available,
zero-feature and unavailable counts. Include valid zero fractions. Give each
eligible time equal weight within the event; do not weight by vector count or
pool all feature locations across the event. Pooling would conceal times of
poor support. Retain event identity for subsequent population weighting.

## Implementation and verification sequence

1. Implement a small pure occupancy calculation using the existing coordinate
   and domain contracts. Check hand-constructed examples: empty sets, several
   points in one box, distinct occupied boxes, internal boundaries, excluded
   partial edge strips, and invalid coordinates. Reconcile the four denominators
   above and verify fractions remain between zero and one.
2. Apply it to a small existing-archive pilot and inspect feature overlays with
   the fixed 10-km grid to confirm origin and orientation. This is an engineering
   check, not a new statistical support experiment or LK run.
3. Generate the per-time descriptors for the frozen 107-storm population as
   part of E1, reconcile source-pair outcomes and aggregate event summaries.
   Archive the configuration, source identity and results under a new run ID.
4. Add methods and descriptive results to the E1 report, including the primary
   10-km distribution and the four-scale occupancy summary. Any publication
   figures use the established greyscale style and separate captions.

The support metric can later be evaluated as a predictor of estimation
uncertainty, but that relationship is not assumed or calibrated by E1.
