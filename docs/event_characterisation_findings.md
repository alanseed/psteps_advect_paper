# E1 event characterisation and global-motion findings

Completed 25 November 2026 under the
[characterisation protocol](event_characterisation_protocol.md). The full run
is `syd_2025_characterisation_v1` in `BOM_advection`. The
[database contract and example queries](event_characterisation_database.md)
describe how to use its records.

## Publication and accounting

Three new collections contain versioned, searchable research metadata:

| Collection | Full-run records | Purpose |
| --- | ---: | --- |
| `characterisation_runs` | 1 | Completed manifest, conventions and summary |
| `advection_characterisation` | 23,134 | Per-time LK, support, rainfall and global-motion descriptors |
| `event_characterisation` | 107 | Within-event distributions, availability, persistence and strata |

A separately named engineering pilot also occupies these collections. Always
select the full run explicitly and check its completed status. The original LK
run, its sparse GridFS payloads, rainfall-field parameters and operational
`BOM` database are unchanged. No new per-feature arrays were stored in MongoDB.

All 23,134 source pairs reconcile: 23,112 have accepted vectors, and 22 have an
unavailable predecessor. The accepted count totals 3,454,812. Current rainfall
descriptors are linked for all pairs, including those with unavailable tracking
inputs. All 107 source events have complete derived summaries.

The run reads the original sparse arrays and calculates accepted-feature means,
population SDs, U–V covariance/correlation, component medians and MAD scales,
rejection fractions, and the [agreed box occupancy](lk_feature_support_findings.md).
The single-vector field has a defined mean and occupancy but null spatial
variability/correlation. Available records with more than one vector number
23,111. No valid zero-feature records occur in this source population.

## Global translation

The existing core whole-image correlation estimator is applied to the frozen
cases dBR transform of consecutive rainfall fields. Missing input is preserved;
physical velocity uses each pair's actual source interval. The core defaults
and the correlation/search-boundary credibility gate are frozen in the manifest,
not fitted to these outcomes.

| Global outcome | Pairs |
| --- | ---: |
| Credible finite estimate | 23,061 |
| Finite estimate failing the credibility gate | 50 |
| No usable global estimate | 1 |
| Unavailable input | 22 |

The single unusable fit is 23 June 2025 at 20:50 UTC: insufficient finite spatial
variance for the coarse search. The 50 non-credible fits retain raw diagnostic
estimates and optimizer messages. Their global statistics are excluded from
credible-motion summaries and local–global comparisons, but their valid local
LK, rainfall and support statistics remain available. No zero-motion substitution
or replacement of original LK vectors is performed.

Global translation and the feature-sampled LK mean agree closely in most cases,
with visible departures. This is agreement between estimates from the same
imagery, not validation against latent truth. A credible global fit does not
imply that uniform translation represents local deformation accurately.

## Descriptive motion statistics

The following are equal-valid-time summaries over available observations.
Components are projected x/y velocities in m/s, not wind or necessarily
geographic east/north. They describe the qualifying 2025 storm population,
not all weather or a long-term regional climatology.

| Quantity | Available times | Median | 10th–90th percentile range |
| --- | ---: | ---: | ---: |
| Mean LK U (m/s) | 23,112 | −0.157 | −9.165–14.057 |
| Mean LK V (m/s) | 23,112 | 1.688 | −8.194–11.891 |
| Within-field U SD (m/s) | 23,111 | 2.077 | 1.042–4.845 |
| Within-field V SD (m/s) | 23,111 | 2.111 | 1.031–4.603 |
| Within-field U–V correlation | 23,111 | −0.152 | −0.673–0.491 |
| Credible global U (m/s) | 23,061 | −0.944 | −8.863–14.685 |
| Credible global V (m/s) | 23,061 | 1.796 | −8.230–12.100 |
| Credible global speed (m/s) | 23,061 | 9.214 | 2.855–19.153 |
| RMS accepted-vector departure from credible global (m/s) | 23,061 | 3.333 | 1.757–7.181 |

The within-field component SD distributions are similar, consistent with using
a shared standardized spatial-shape candidate while retaining separate physical
amplitudes. The broad within-field U–V correlation distribution is a reason to
test component dependence; it does not independently identify latent U/V
dependence because support, tracking errors and field structure also contribute.
RMS departure from global translation includes genuine spatial variation and
estimation error and is not itself an LK-error estimate.

The 10-km support median remains 0.1280, with the same full occupancy curves as
the earlier support study. Frame distributions and event distributions are
retained separately: pooling vectors through a storm would conflate changing
mean motion with spatial variability.

## Event distributions, persistence and candidate environments

Each event contains available n, median, quartiles/IQR and 10th/90th percentiles
for motion, support and joined rainfall descriptors, plus source/global outcomes
and zero-feature counts. Within-event time weighting is equal. Monthly export
tables provide counts and descriptive medians; a storm can touch more than one
month, so monthly distinct-storm counts must not be summed as an annual total.

Temporal correlations use exact nominal timestamp separations within events,
without compacting away missing values, and require at least ten matched pairs
and nonconstant components. All 107 events support the reported component/lag
correlations. Event medians are:

| Separation (minutes) | LK mean U | LK mean V | Global U | Global V |
| --- | ---: | ---: | ---: | ---: |
| 5 | 0.879 | 0.891 | 0.911 | 0.876 |
| 15 | 0.820 | 0.840 | 0.844 | 0.798 |
| 30 | 0.785 | 0.762 | 0.775 | 0.760 |
| 60 | 0.694 | 0.628 | 0.646 | 0.632 |

These estimates motivate temporally coherent motion modelling, but combine
latent changes, feature-selection changes and persistent errors. They do not
calibrate a Kalman transition or establish that latent beta changes slowly.

Event-level midrank terciles are recorded for median WAR, wet dBR variability,
accepted count, primary support, component-variability amplitude and credible
global speed. Ties remain together. For orientation, the event-median WAR
one-third/two-thirds quantiles are 0.06138 and 0.11758; membership uses the
recorded midrank rule. No multidimensional Cartesian classification is imposed.

The previous SHA256 ordering is retained: 86 development and 21 descriptive
holdout storms. These have already contributed to descriptive studies and are
not pristine final nowcast test data. A six-source panel, one source from each
split in each WAR tercile, selects lower development and upper holdout texture
quantiles within the corresponding pools:

| WAR tercile | Split | Storm start (UTC) | Median WAR | Median wet dBR SD |
| --- | --- | --- | ---: | ---: |
| Lower | Development | 16 September 2025 09:35 | 0.0575 | 3.039 |
| Lower | Descriptive holdout | 15 November 2025 02:30 | 0.0599 | 4.135 |
| Middle | Development | 6 December 2025 06:50 | 0.0620 | 2.946 |
| Middle | Descriptive holdout | 10 December 2025 07:45 | 0.0787 | 4.993 |
| Upper | Development | 12 October 2025 05:40 | 0.1567 | 2.982 |
| Upper | Descriptive holdout | 17 May 2025 07:45 | 0.1200 | 3.648 |

These are candidate source environments for review, not adopted synthetic
settings or observed environment frequencies. The texture/split association is
deliberate in this bounded challenge panel; it does not separate texture from
split effects. Future trials should choose coherent source-field parameter
vectors within the selected storms, not assemble a synthetic field from unrelated
event-median parameters. No new synthetic trials have been launched.

## July challenge-event time series

The long coastal-low event illustrates temporal variation alongside the annual
summaries: [global and mean-LK U,V time series](../figs/e1_july_motion_timeseries.pdf)
([PNG](../figs/e1_july_motion_timeseries.png),
[caption](../figs/e1_july_motion_timeseries_caption.txt)). The full catalogue
window is **30 June 03:55–2 July 23:20 UTC**, storm
`6b02748b146d6af5e47fae42`. All 810 nominal five-minute slots are retained;
809 have both accepted LK vectors and credible global translation. The first
pair lacks its predecessor and remains missing. There is no temporal smoothing
or interpolation.

Global U is initially negative and becomes predominantly positive later,
ranging from −11.32 to 12.07 m/s. Global V strengthens from near zero to strongly
positive values, with a full range of −1.73 to 27.98 m/s. Mean accepted LK
components broadly follow the global estimates, with episodes of disagreement
and short-term variation. These are descriptive extrema, not uncertainty bounds;
agreement does not establish accuracy against truth.

The researcher's rain-view inspection identified pronounced rotation and shear.
The series complements that qualitative assessment by showing temporal changes;
changing U,V alone does not measure spatial rotation or shear. Components
describe apparent rainfall-pattern motion, including growth and decay effects,
rather than wind velocity. Spatial diagnostics and decisions about replacing
anomalous vectors belong to subsequent experiments. The
[five-case shortlist](sydney_2025_severe_weather_candidates.md#agreed-challenge-shortlist-25-november-2026)
records this observation and the contrasting near-stationary storm area on
12 December.

The [plotting script](../scripts/plot_e1_july_motion.py) reads frozen E1 exports
without database writes and verifies their recorded hashes. A separate
[derived archive](../../../data/alan/psteps_advect_data/runs/paper/event_characterisation/july_timeseries_utc_v2/)
retains the plotted CSV, plotting-source copy and summary. Figure hashes and
source provenance are in the [rendering record](../figs/e1_july_motion_timeseries.json).
Counts, missingness, cadence and UTC endpoints were checked, and the
rendered figure inspected. Reproduce into a fresh archive with:

```bash
python scripts/plot_e1_july_motion.py --archive /path/to/new/july_timeseries_run
```

This adds an E1 illustration without changing the frozen population or database.

## Verification and reproducibility

A 26-pair pilot includes 25 vector outcomes (including the singleton) and one
unavailable predecessor across 25 source storms. The pilot passed database
read-back, moment/availability checks, compatible completed-run resume and an
incompatible-population rejection check. Its partial event summaries are not
used as annual results. The full pass with 12 workers took approximately four
minutes, including calculation, publication and its initial source/read-back
audit; timings depend on the machine and cache state.

All derived document checksums, source links and counts were checked. The
frozen pair/field-parameter snapshot and 23,241 distinct source catalogue
identities were rechecked before publication completed. Every occupancy fraction
and count matches the completed support archive. All LK means/SDs reconcile
with the original extraction summaries under the singleton convention. The
RMS local/global identity agrees within 2.85e-14 m/s.

An independent check decodes 24 fields, selecting lowest/highest accepted count
per month. Standard-library mean/population SD calculations agree within
2.85e-14 and 3.56e-15 m/s. Independently written bilinear interpolation and
correlation at stored global displacements agree within 9.13e-14. The repository
suite passes **98 tests**. No per-feature error labels or latent truth enter
these observed-data metadata.

The [completed archive](../../../data/alan/psteps_advect_data/runs/paper/event_characterisation/syd_2025_characterisation_v1/)
retains frozen protocol/source/manifest, source snapshot hashes, per-time/event
JSONL exports, verification reports, scalar CSV exports, monthly summaries,
candidate selection and rendering provenance. The numerical source and completed
database documents are immutable; supplementary reporting can be regenerated.

Implementation: [numerical/database module](../src/psteps_advect/event_characterisation.py),
[runner](../scripts/characterise_events.py),
[independent verifier](../scripts/verify_event_characterisation.py),
[report exporter](../scripts/report_event_characterisation.py), and
[focused tests](../tests/test_event_characterisation.py).

## Figures

- [Mean LK versus global motion](../figs/e1_local_global_motion.pdf)
  ([PNG](../figs/e1_local_global_motion.png), [caption](../figs/e1_local_global_motion_caption.txt)).
- [Component dependence and spatial variability](../figs/e1_motion_variability.pdf)
  ([PNG](../figs/e1_motion_variability.png), [caption](../figs/e1_motion_variability_caption.txt)).
- [Observed descriptor persistence](../figs/e1_motion_persistence.pdf)
  ([PNG](../figs/e1_motion_persistence.png), [caption](../figs/e1_motion_persistence_caption.txt)).

- [July challenge-event component time series](../figs/e1_july_motion_timeseries.pdf)
  ([PNG](../figs/e1_july_motion_timeseries.png), [caption](../figs/e1_july_motion_timeseries_caption.txt)).

All are greyscale PDF and 400-dpi PNG with separate captions and hashes. Display
limits and omitted tails are explicit in captions; source/statistical exports
retain all observations. Population ranges describe variation, not independent-
sample confidence intervals or calibrated latent-motion uncertainty.

## Remaining boundary of E1

The agreed searchable metadata, event summaries, global translation, support,
descriptive persistence and candidate strata are complete. Latent beta remains
the subject of its [separate inference proposal](latent_beta_inference_proposal.md).
No calibrated Sydney chi30 rainfall-evolution estimate has been produced.
Global image correlation is available but is not an independently measured
growth/decay timescale. Its relation to scale-dependent evolution must be
calibrated before claiming Sydney-representative evolution terciles for E5.
