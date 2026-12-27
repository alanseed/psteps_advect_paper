# E2 revision using observed OK-grid moments

Agreed 29 November 2026. All experiment times are UTC.

The target is plausible realisations of the observed Matérn/ordinary-kriging
dense apparent-motion fields used for backward Lagrangian advection. It is not
an independently observed physical velocity field outside rainfall support.

Compute each available field's U/V grid means and population SDs (ddof=0), then
pool those per-field statistics with equal field weights across the 107 storms.
The checksum-verified corrected OK archive has 23,112 available fields and 22
missing outcomes. Its Q1/median/Q3 values, in m/s, are:

| Statistic | Q1 | Median | Q3 |
| --- | ---: | ---: | ---: |
| Mean U | -4.8383 | -0.1236 | 5.6652 |
| Mean V | -3.4757 | 1.7468 | 6.8072 |
| SD U | 0.6630 | 1.1411 | 1.9279 |
| SD V | 0.6587 | 1.1263 | 1.9192 |

Use rounded mean U/V (-0.1, 1.7) m/s and equal U/V component SD levels
0.7, 1.1 and 1.9 m/s. These are simple representative settings, not claimed
joint quantiles or recovered latent-motion parameters. The runner retains its
component reference SDs (1.1, 1.1) m/s and uses factors 0.7/1.1, 1 and 1.9/1.1.
Archive keys round factors for filenames only; generation uses full precision.

Retain the original six rainfall environments, centred-rainfall preprocessing,
rainfall and motion random seeds, beta levels 2.3/2.7/3.1, direct 250-by-250
1-km domain, 300-s native transport, NaN transport inflow, backward LK,
10-km endpoint rule, Gaussian widths 4/6/8/10/12 km and existing controls.
Moment targets apply to prescribed grids; interval truth is never renormalized.

The pilot has 12 independent blocks and 108 pairs. If the unchanged pilot gates
pass, the main experiment has 192 independent blocks and 1,728 pairs, with 864
development and 864 transfer pairs. Freeze the development-selected width/gain
before generating transfer pairs. Retain all outcomes and original support
requirements. The response width is selected afresh; 8 km is the candidate
being assessed, not an imposed outcome.

New inventory/pilot/main archives are e2_ok_inventory_v1, e2_ok_pilot_v1 and
e2_ok_main_v1 under the existing external paper/lk_response directory.
Freeze this addendum alongside the existing protocol, source snapshots and
moment evidence. Preserve previous archives and paper artifacts. Revised
analysis figures and captions are written separately; the Word draft is not
modified by this rerun.
