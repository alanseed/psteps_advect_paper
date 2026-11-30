# Motion-field transport and evolution experiment

Created 30 November 2026 (Australia/Melbourne). Status: worktree prepared; no new experiment implemented or run.

Worktree: `/home/alanseed/alan/psteps_advect_motion_evolution`
Branch: `experiment/motion-evolution`
Base commit: `164ff44` (`Experiment E2 completed`).
Paper worktree: `/home/alanseed/alan/psteps_advect_paper`, on `main`; its uncommitted work is preserved there.

## Scientific question

Which dense apparent-motion reconstruction and temporal forecast model best serve backward Lagrangian rainfall mapping? Do successive reconstructed motion patterns persist better in fixed Eulerian coordinates or in a frame translated with the weather system, and what evolution remains after translation?

Compare three candidate assumptions: motion frozen on the ground; differential motion frozen in a translating frame; and translating motion with additional temporal evolution. Separate the domain-wide translation from spatial velocity departures. The velocity transporting the pattern need not equal each local rainfall velocity. These are hypotheses to test, not an agreed implementation or validated physical model.

The immediate diagnostic proposed in discussion is a lag- and spatial-scale-dependent comparison of successive dense fields, before and after global translation. Account explicitly for changing accepted LK support, reconstruction effects, domain boundaries and missing observations. Eulerian fluctuations alone do not demonstrate either intrinsic temporal evolution or a scaling law. Candidate reconstructions should ultimately be assessed through transport mappings and preservation of rainfall evolution, rather than resemblance to an assumed latent truth.

## Starting observations

The July event is storm `6b02748b146d6af5e47fae42`, from 2025-06-30 03:55 to 2025-07-02 23:20 UTC, with 810 five-minute rain fields and 809 motion fields. Database: `BOM`; domain: `syd_1km`, 250 by 250 at 1 km. Read using `pysteps_param.get_db(target_db="BOM")`.

The current dense method is `dense_lucaskanade_1000_matern_ok_v1`. Sparse accepted vectors and their source identities are in `BOM_advection`. Dense fields are reconstructed apparent rainfall motion, not independent atmospheric wind observations. Rain threshold is strictly greater than 1 mm/h. Missing is never dry or zero motion.

Point A is the offshore maximum (row 108, column 161; projected x=36.5 km, y=-16.5 km), with 39 wet hours. Point B is the southwestern-patch maximum (row 7, column 67; x=-57.5 km, y=-117.5 km), with 38.5 wet hours. Their time series show coherent initial motion even with distant LK support; this establishes behaviour, not prediction accuracy.

The copied `figs/e1_july_eulerian*` files and the two plotting scripts reproduce the existing diagnostic starting point. `docs/motion_evolution_starting_point.json` inventories copied files and hashes, and points to external archives containing frozen catalogue inventories, source snapshots, occurrence grids and verification records. Keep those source archives unchanged. The copied scripts retain their original source/archive references; use distinct output destinations for future experiments.

Copied E2, E5 and interpolation-audit notes provide context. Their presence does not imply that all uncommitted E2/E5 implementation from the paper checkout has been copied. E2 motion amplitudes derived from OK grids are representative scenarios, not independent evidence of OK optimality.

## Environment and isolation

Use `/home/alanseed/miniconda3/envs/bom_cases/bin/python`. Its editable paper-package installation may point to the paper checkout. For work in this tree, explicitly set `PYTHONPATH=/home/alanseed/alan/psteps_advect_motion_evolution/src` and verify `psteps_advect.__file__` before running. Do not reinstall the shared environment merely to switch worktrees.

No database writes, publication changes, long scientific runs or new forecasting implementation have been started by the worktree setup. Discuss and freeze the bounded experimental protocol before implementation. Store new outputs under a distinct experiment archive with UTC times, source/configuration hashes and missing/boundary handling; preserve the existing paper outputs.

## Discussion record 0001 — 30 November 2026: background translation plus residual LK

### User proposal and aim

Use one time-dependent vector to describe the background translation on the 250 km domain, taking the current global-advection estimates as the first-stage background. Account for that translation before running LK. Interpret the resulting tracks as residual apparent motion and reconstruct the total dense velocity as background plus an ordinary-kriging reconstruction of the residual vectors.

The single-vector approximation is an explicit first hypothesis. It may be adequate for many small-domain cases, but may fail for particular 250 km events and for larger multi-radar domains. A future spatially varying background would require an explicit deformation-map composition; it cannot automatically inherit the simple constant-translation addition rule.

The immediate application is the July event spanning several days. Develop and diagnose the background-compensated estimator before attempting to forecast transport or temporal evolution of the residual motion pattern. This is a proposal recorded for discussion; algorithm implementation and event execution have not begun.

### Interpretation and working hypotheses

The decomposition is total apparent motion = estimated global translation + reconstructed residual apparent motion. A global image-matching translation is not necessarily the spatial mean of the local velocity field. Do not force the residual sample or grid mean to zero: a nonzero residual mean is itself a diagnostic of disagreement with the background estimate.

Running LK after background compensation is a different estimator from subtracting the global vector from tracks obtained on the original images. Image alignment changes the tracking problem, interpolation, boundary support and potentially accepted features. Both constructions are useful comparison arms, but must remain separately named.

The word local initially means residual relative to the chosen global translation. It does not guarantee small spatial scales. Broad shear, rotation, multiple motion regimes, or background error can remain. Less low-frequency temporal structure at fixed Eulerian points is a testable expectation, not an acceptance condition. Do not remove trends, enforce zero means, or filter the residual merely to obtain that appearance.

### Proposed method and coordinate contract

1. Reuse the existing credible, pair-specific global estimate, frozen with its provenance. Use the actual source time interval, native projected x/y convention and physical m/s. No temporal smoothing in the first experiment. Missing or noncredible global estimates leave this estimator unavailable with an explicit reason; do not silently substitute zero background.
2. Let P be the previous transformed rainfall image, Q the current image, and g the estimated forward global displacement in grid pixels over their interval. Create the globally aligned previous image A by sampling P at x-g for each current-grid location x. Thus pure global translation gives Q approximately equal to A. Use one documented spatial resampling method and preserve validity masks. Outside-source locations are missing, never periodic wraparound or dry rainfall.
3. Run backward LK from Q to A. Feature origins then lie on the current image. Let r be the residual backward displacement: Q at x tracks to A at x+r. Its original previous-image source is x+r-g. This coordinate composition, rather than informal vector addition, defines the intended mapping.
4. Report residual forward-equivalent velocity as -r times pixel spacing divided by the actual interval; report background velocity as g times pixel spacing divided by that interval. Total forward-equivalent velocity at a current-image origin is their sum. The corresponding backward departure is x minus total velocity times interval divided by spacing. Verify the signs using known translations before interpreting observed maps. These destination-indexed effective components are not automatically the same estimand as the old previous-origin forward LK field at the same grid index.
5. Detect and track afresh using the established LK configuration, retaining its source identity. Record raw tracks, outlier classifications, accepted residual vectors, endpoint and patch validity, and counts. Fix how residual outlier rejection operates before comparisons; do not assume old accepted tracks remain accepted after compensation.
6. Apply the current Matérn/ordinary-kriging settings to accepted residual velocities at current-image feature origins, without declustering or replacing observations. Reuse the existing settings initially to isolate estimator changes; do not claim they are newly optimal for residual motion. Add the constant background vector to the resulting grid to obtain total motion. Keep sparse observations distinct from their dense reconstruction.
7. Store new local experiment outputs, frozen configuration/source hashes, source and global-estimate identities, masks, support diagnostics and status/reason fields in a distinct archive. Leave BOM, the original dense-motion archive and paper artifacts unchanged.

Implementation must settle transformed-image resampling and LK valid-patch handling explicitly. Masked boundaries must not generate tracking features or masquerade as zero rain. The current rain-view projection helper accepts the domain's custom Terry Hills Albers WKT and uses cell-centre origins; use that geometry rather than inventing an EPSG identifier.

### Comparison arms

- Existing archived dense total motion and existing point A/B time series: historical reference, with their original feature-origin convention stated.
- Newly extracted uncompensated backward LK plus the same residual-reconstruction settings: control for tracking direction and current-image feature origins.
- That uncompensated backward estimator with the global vector subtracted from its accepted velocities: subtraction-only diagnostic, not the proposed estimator.
- Background-compensated backward LK, residual OK reconstruction and recomposed total motion: proposed estimator.

The two fresh backward arms should share the same nominal detection/LK configuration and documented support rules. Feature counts and locations may differ. Compare on common valid image support and report both matched observations where defensible and each estimator's full support. Differences from the old forward-origin archive cannot all be attributed to background compensation.

### July-event evaluation and requested figures

Use storm `6b02748b146d6af5e47fae42`, 2025-06-30 03:55 through 2025-07-02 23:20 UTC, five-minute cadence. Retain all planned slots and explain unavailable ones. Reuse the two rain-selected points without choosing locations again from the motion results:

- A: row 108, column 161; x=36.5 km, y=-16.5 km; 39 wet hours.
- B: row 7, column 67; x=-57.5 km, y=-117.5 km; 38.5 wet hours.

Produce rain maps with accepted sparse LK vectors through the event using the psteps-rain-view map conventions and reusable functions. Inspection found `make_map_projection` and `RainFieldViewer.plot_rain_field` in `pysteps_param.cli.rain_view`. Reuse projection, rain rendering and geographic overlays in an offline plotting adapter; determine during implementation how much of the current GUI plotting method can be called without constructing the interactive viewer. Add clearly distinguished residual and total-vector panels, a global-vector reference, consistent physical arrow scales, UTC labels, and A/B markers. Show observed sparse vectors separately from any sampled dense arrows. Choose a fixed sequence of map times before viewing residual outcomes, and add any subsequently selected examples with their selection reasons.

At A and B, plot the new dense residual U/V time series in fixed Eulerian coordinates, preserving the original local rain >1 mm/h markers. Show background and recomposed total components as companion panels or curves so that removing the background is directly inspectable. Add nearest accepted residual-LK distance and accepted-count/support diagnostics; compensation changes feature support, so old distances cannot be reused. Retain the old point series as a comparison, explicitly identifying its different estimator convention.

Quantify residual component mean/SD, five-minute increment SD, and lag-dependent temporal increments or correlations for residual and total motion. Fix the lag set before inspecting outcomes and report available sample/pair counts. Wet/dry increments require both endpoints in the stated category. If frequency-domain spectra are added, specify treatment of missing data and avoid silently interpolating gaps. Multi-scale temporal variation and scaling exponents require measured evidence; a visual series is not proof of scaling.

Inspect global-only and recomposed rainfall alignment on the same valid support, accompanied by raw image differences, vector coverage and tracking-quality summaries. Reduced alignment residual is descriptive evidence, not proof of correct transport: genuine rainfall evolution can be absorbed into apparent displacement. This single-event stage evaluates behaviour and engineering correctness, not general forecast skill or independent physical velocity accuracy.

### Verification and staged scope

Before the event run, verify zero residual under pure known global translation within numerical tracking tolerance; recover a known additional residual translation; check both component signs, m/s conversion, origin/source coordinate composition and source validity. Include a noninteger global shift to expose resampling effects. Test missing global input and empty residual-track handling. Zero observed residual is distinct from missing residual observations. If no residual vectors are available, any background-only product must be separately labelled as a fallback, not a measured zero-residual dense field.

Then run the July diagnostic with frozen inputs and configurations, inspect the maps and both point series, and append a results entry here with the exact archive paths, hashes, verification outcome, findings and limitations. Do not advance automatically to a translating/evolving residual forecast model or broader event population; those are later stages to discuss after these results.

### Results and decisions at this entry

No new algorithm or experiment results yet. The worktree and copied baseline observations are available. Current activity is discussion and protocol recording. The proposed first stage narrows the earlier moving-frame forecast question to building and examining a background-compensated residual-motion estimator. It does not yet establish that the residual is small-scale, temporally stationary, or more accurately estimated.

### Continuing record

Keep this document as the chronological record of discussion, aims, methods, results and decisions. Append each new experiment or substantive revision at the end, with a UTC creation timestamp, status, frozen inputs/settings, artifact paths, validation, findings and limitations. Add corrections as dated entries referring to the earlier entry; preserve previous interpretations as historical records. Do not replace earlier results when scope or conclusions change.

## Discussion record 0002 — 2026-11-29 23:25 UTC: backward direction and isolated MongoDB storage

### Direction and interpretation confirmed by the user

LK is calculated using the current rainfall image r(t) and the preceding image r(t-1), for the backward Lagrangian advection method. This means tracking from current-image feature origins toward their previous-image sources; it is not a pointwise subtraction of image intensities. For the compensated estimator the image order is current rain, then globally aligned preceding rain. Keep native backward residual displacements and total backward departure mappings as first-class stored quantities. Forward-equivalent components are derived views for comparison and plotting and must not silently replace the native backward convention.

With forward global displacement g and residual backward displacement r, the original previous-image source is x+r-g. Thus total backward displacement is r-g. If physical forward-equivalent components are shown, residual velocity is -r times pixel spacing divided by the interval, and total velocity is (g-r) times pixel spacing divided by the interval. Signs, origins and units must be explicit in array names and metadata.

The user confirms that the local mean residual will tend to be closer to zero, but is not constrained to zero. Long-range structure should be reduced rather than absent: rotation and other departures from uniform background translation remain. This clarifies the intent of record 0001; do not enforce zero mean, remove trends, or high-pass the residual.

### Storage setup and method

Created the dedicated MongoDB database `BOM_motion_evolution`. Existing rainfall remains in `BOM`; original LK observations and global-estimate provenance remain in `BOM_advection` or their frozen source archives. New results will reference those sources; the setup did not modify either source database.

Used the existing administrator credentials from the home-directory administrator dotenv file to add only a `readWrite` role for the new database to the existing research user. All prior roles were preserved. Routine experiment code connects through `pysteps_param.get_db(target_db="BOM_motion_evolution")` using the existing research-user credentials. No password, connection URI or credential value was written to this document, source snapshots or verification output. No existing role or credential file was replaced.

Initialised `experiment_metadata`, `runs`, `events`, `pairs`, `reconstructions`, and `sparse_oflow`/`dense_oflow` GridFS collections. Pair and reconstruction identities are uniquely indexed by run_id, storm_id and valid_time; separate estimators/configurations require separate immutable run identities. GridFS chunks have unique file/chunk indexes. Do not use the generic forward-origin sparse-store stage metadata without adapting it to this experiment's current-origin backward convention.

Stored one setup metadata document, `_id=background_residual_lk_v1`, recording the coordinate/direction contract, source identities, residual interpretation and missing-data policy. It is explicitly marked `ready_no_experiment_started`; no scientific run, event, pair or payload has been published.

The reproducible setup utility is `scripts/initialize_motion_evolution_db.py`. It checks existing metadata before setup, adds rather than replaces roles, and supports an unchanged rerun. An initial post-setup verification assertion incorrectly inspected PyMongo's index-key representation; this check was corrected and the idempotent rerun passed. No scientific products were involved.

### Verification and results

Verification archive: `/home/alanseed/alan/psteps_advect_motion_evolution/results/database_setup_20261129T232551Z/`, containing `verification.json` and `setup_source.py`.

Verified normal-user metadata write/read, preservation of prior roles, source read access, the compound unique pair index, and empty scientific collections. There is one metadata document and zero runs, events, pairs, reconstructions or GridFS payloads. The verification report's `database_scoped_role_added=false` refers to the successful rerun: the role had already been added on the initial setup attempt. Algorithm development and July-event execution remain pending.

## Experiment 1 — 2026-11-29 23:40 UTC: development of a hierarchical tracking framework

Status at entry: implementation and synthetic controls prepared; July pilot and event evaluation pending. This entry freezes the first implementation choices before viewing event results. Later findings will be appended rather than replacing this entry.

### Aim and bounded method

Develop background-compensated backward LK, then compare its supported sparse tracks and OK grids with a fresh uncompensated backward-LK control on the July event. Reuse frozen E1 global estimates rather than refitting or smoothing the background. Residuals are not constrained to have zero mean or short-range structure. This stage does not forecast the motion field or establish physical velocity truth.

Implementation: `src/psteps_advect/hierarchical_tracking.py`; runner: `scripts/run_hierarchical_tracking.py`; synthetic controls: `tests/test_hierarchical_tracking.py`. Planned run ID: `e1_hierarchical_july_v1`, output database `BOM_motion_evolution`, external archive `~/data/alan/psteps_advect_data/runs/motion_evolution/e1_hierarchical_july_v1/`.

Both arms detect on r(t) and track toward r(t-1). For the hierarchical arm the second image is the preceding transformed rain image shifted by forward background displacement g. Bilinear resampling requires complete finite source support; no wraparound or dry fill is allowed. Accepted tracks must pass the original LK outlier test plus strict observed endpoint and base-patch checks on both input images. Both arms use the same patch rule; record the additional support exclusions. Base-patch support does not certify the complete pyramid footprint.

Retain native backward displacements, total backward displacements and explicitly labelled forward-equivalent residual and total velocities. Reconstruct using unchanged Matérn/OK settings. No supported vectors means no dense residual product, not a zero residual. No credible global estimate means the hierarchical arm is unavailable; no implicit fallback. Dense payloads use float32 (not packed int16); sparse measurements remain float64. Save current-origin locations and support masks with sparse payloads.

One pair document contains both arms, keyed by immutable run/storm/time; reconstruction records reference its dense payload. Freeze source catalogue identities, global estimates, LK/OK settings, code hashes and copied source before processing. Publish GridFS payloads before their catalogue records. Pair checkpoints and a file lock permit restart without rerunning completed pairs or starting duplicate workers. Source rainfall and earlier experiments remain read-only.

Use synthetic known translations for sign, zero-residual, nonzero-residual, fractional-shift and exact departure-map composition checks, plus missing-boundary and no-feature cases. Initial result: six tests passed; the exact constant-residual control produced an outlier-covariance singularity warning, retained in test output, without failing recovery checks.

Preselected event map indices: 1, 97, 241, 385, 529, 673, 809. Pilot indices: 0, 1, 97, 385, 673, 809 (spanning missing input, early, middle and late event). Point A/B and event endpoints remain those in record 0001. Common-support transformed-rain alignment MSE is a descriptive secondary diagnostic; it is not a motion-accuracy score or independent forecast verification.


## Experiment 1 progress — 2026-11-29 23:35:21 UTC

Timestamp correction: the preceding Experiment 1 entry labelled 23:40 UTC was written before the run and its label was a clerical error. The authoritative manifest creation time is 2026-11-29T23:31:12.347408+00:00. Configuration SHA-256: `4a3ee5aa536bc06532b2d2b7f9a08c31f9511ab7399eaf8c0dd2619bdbe133cb`.

Pilot completed at indices 0, 1, 97, 385, 673 and 809. Index 0 is unavailable because the predecessor is missing; five available pairs produced both supported backward-LK arms and dense reconstructions. The full run is in progress with pair checkpoints. Supplemental dependency versions and the rain-I/O source snapshot are in `environment.json` and `source/supplemental_rain_io.py` in the archive.

An independent augmented-system Matérn/OK solve using direct Bessel correlations was evaluated at A/B for indices 1, 385 and 809, for both arms. Its maximum discrepancy from stored float32 residual predictions was 1.41e-7 m/s. This verifies interpolation arithmetic in these samples, not observational velocity accuracy. Pilot map rendering uses the rain-view projection helper and rainfall style; no GUI or source database changes were needed. Preliminary previews are explicitly separate from final event figures.


## Experiment 1 support clarification — 2026-11-29 23:36:55 UTC

Point B is only seven grid rows from the lower edge, while the supported-track rule requires both 31 by 31 base patches to be observed. Current-image origins must therefore be at least 15 pixels from the outer edge. The nearest supported vector to B cannot generally be as close as an unfiltered archived feature could be; the geometric lower bound from the current-image patch requirement alone is 8 km. Both new arms use this same rule. Differences from original archived nearest-vector distances must not all be attributed to background compensation. Store the original LK outlier classification separately from the additional support acceptance mask so this choice can be revisited explicitly in a new run. No change to the frozen configuration has been made.


## Experiment 1 results — 2026-11-29 23:48:27 UTC

Run `e1_hierarchical_july_v1` completed and verified. This is the July development-event evaluation, not independent motion truth or forecast validation. The implementation uses a single global translation per pair; residual-field forecasting remains unimplemented.

Archive: `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e1_hierarchical_july_v1`. Frozen analysis/figure snapshot: `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e1_hierarchical_july_v1/analysis_20261129T234827Z`. Configuration SHA-256: `4a3ee5aa536bc06532b2d2b7f9a08c31f9511ab7399eaf8c0dd2619bdbe133cb`.

### Availability, publication and numerical verification

810 planned pairs: 809 have both dense backward-LK reconstructions; the initial pair remains unavailable because its predecessor is missing. All planned timestamps are retained. Point A has 468 wet samples (39 h), and B has 462 (38.5 h). Sources were read without modification.

All sparse/dense GridFS payload hashes, corresponding local files, source-code/input hashes, pair identities, point samples and nearest-vector distances passed verification. No orphan GridFS files were found. Fresh LK extraction after independently aligning the images matched saved tracks exactly at indices 1, 385 and 809 for both arms. Independent direct-Bessel augmented-system OK predictions at A/B differed from stored fields by at most 1.41e-07 m/s. Float32 recomposition and departure identities passed their stated tolerances. The six synthetic controls passed; the exact constant-residual case produced an outlier-covariance singularity warning, without a recovery failure.

### Point variability

Sample SDs over all available event times. Components are forward-equivalent m/s at current-image origins. Residual means are neither removed nor constrained.

| Point/component | Total SD (m/s) | Residual SD (m/s) | Residual mean (m/s) | 4-hour increment SD: total / residual (m/s) |

| --- | ---: | ---: | ---: | ---: |

| A / U | 5.827 | 1.811 | 0.179 | 4.811 / 2.787 |

| A / V | 7.476 | 2.467 | 0.706 | 5.061 / 3.278 |

| B / U | 4.895 | 3.308 | -1.880 | 3.375 / 4.476 |

| B / V | 7.521 | 3.119 | -0.985 | 4.307 / 4.209 |


The event-scale component SD and lagged-increment curves describe how much variation remains after removing the global estimate. They do not by themselves establish a scaling exponent, a stationary residual process or physical transport accuracy.

### Effect of compensating before tracking

| Point | RMS vector difference: hierarchical minus uncompensated total (m/s) | P95 vector difference (m/s) |

| --- | ---: | ---: |

| A | 0.951 | 0.898 |

| B | 0.710 | 1.514 |


At exact current-image feature origins accepted by both arms, the pooled RMS vector difference is 1.254 m/s across 196831 matched observations. This is agreement between estimators, not a truth-based error estimate.


Both fresh arms share current-image origins and supported-patch acceptance. The original forward-origin archive is retained as historical context and is not used as a direction-matched control.

### Common-support rainfall alignment

Equal-time means of transformed-rain alignment MSE, in squared dBR units, over the same finite pixels for global-only and both reconstructed maps. Dry pixels are included. These are descriptive development scores; rainfall evolution can be absorbed into displacement.

| Method | Mean per-pair alignment MSE |

| --- | ---: |

| Global only | 1.4065 |

| Uncompensated backward LK + OK | 0.9790 |

| Hierarchical backward LK + OK | 0.9832 |


Hierarchical alignment has lower MSE than the uncompensated control in 180/809 pairs. No statistical independence or general superiority is inferred from this count.

### Initial scientific interpretation

At A, global removal reduces both event-wide component SDs and the 4-hour increment SDs. At B, event-wide SDs are also lower, but the residual U 4-hour increment SD is larger than that of total U, while V is similar. Background removal therefore does not uniformly suppress long-lag variation; substantial evolving spatial departures remain at B. This is compatible with a background that does not capture all differential motion, but does not identify rotation or a particular physical mechanism.

The residual increment SD is larger than total-motion increment SD at the 5-minute lag for both components at both points. Estimated background fluctuations can move into the residual through subtraction; these curves alone cannot separate real differential motion from global-estimation error and tracking/reconstruction effects. No stationary residual process or scaling exponent is inferred.

Hierarchical mean common-support alignment MSE is 0.43% higher than the fresh uncompensated backward control. This development diagnostic provides no alignment advantage for compensation in this event/configuration. The hierarchical decomposition is implemented, but its superiority or optimality is not established.

### Review artifacts and limits

Figures are under `figs/experiment1_hierarchical/`: `point_A_timeseries`, `point_B_timeseries`, `temporal_increments`, and seven preselected `map_NNNN` views, each as PNG/PDF. CSVs preserve point samples and increment statistics; `summary.json` and `caption.txt` document provenance and interpretation. Map arrows show supported sparse observations, with matching velocity scales across panels.

The residual retains broad spatial structure and a nonzero mean by construction of the unconstrained estimator. Point B is near the lower boundary, so the 31-pixel patch-support rule excludes origins within 15 pixels of that edge; its nearest supported tracks cannot be interpreted like the earlier unfiltered archive. Base-patch validity does not certify the full LK pyramid. Image alignment adds a bilinear resampling step, and the single-vector background may leave rotation/shear or multiple motion regimes. No residual mean removal, temporal smoothing, high-pass filtering or covariance retuning was applied.

### Next decision

Review the July maps and point series before extending to a spatially varying background, tuning residual covariance, or testing transport/evolution of the residual pattern. This entry completes the first bounded algorithm-development/event-diagnostic stage; it does not settle the optimal field for forecasting.


## Discussion record 0003 — 2026-11-30 00:16:18 UTC: animation of reconstructed residual motion

### Motivation and interpretation

The user observes that removing background translation changes the temporal behaviour differently across the domain, and finds relative-motion maps particularly informative for identifying local departures, including apparent rotation and convergence. They propose animating an interpolated dense residual field to assess subjectively how its spatial structures translate and evolve. Possible future use as severe-weather guidance is a research motivation, not an evaluated operational outcome.

Different temporal responses at A and B establish spatial heterogeneity of these diagnostics. They do not alone establish formal temporal nonstationarity of the residual process. Organised vector patterns can suggest rotation/convergence of apparent rainfall-pattern motion, but interpretation as atmospheric vorticity/convergence or a severe-weather predictor requires separate evidence.

### Proposed next diagnostic

Use the existing 809 saved `hier_residual_forward_equivalent_m_s` grids from run `e1_hierarchical_july_v1`, each 2 by 250 by 250. These already interpolate accepted residual observations only; no total-field subtraction after interpolation, LK rerun, covariance refit or new reconstruction is needed for this first animation. Display native five-minute samples over the complete 810-slot event, preserving the unavailable initial slot explicitly.

Begin in fixed Eulerian map coordinates. Show dense residual magnitude with regularly spaced residual arrows sampled from the saved grid, using fixed colour and arrow scales throughout. A roughly 10 km arrow lattice is a reasonable initial display density; the underlying grid remains 1 km. Distinguish sampled dense arrows from observed sparse vectors. Include coastline, UTC valid time, the A/B markers, background U/V, and supported-vector count. A faint rain >1 mm/h outline and optional accepted-feature markers can show observational context without masking the residual field outside rain. Do not impose an arbitrary support threshold as if it were validated prediction confidence. Retain a view or indicator of sparse support so changes in interpolation constraints are visible.

Each frame is the reconstructed residual field at its own observed time. Do not integrate the residual arrows as particle trajectories or use them to move the map: local residual velocity is not the velocity transporting the residual pattern. Initial animation should have no temporal smoothing, frame interpolation or extra spatial smoothing. Any later presentation smoothing must be separately labelled and compared with the original. Fixed scales must retain an explicit indication of any values exceeding the displayed colour range.

An MP4 at 10 frames/s would display the 810 five-minute slots in 81 seconds. This is a proposed presentation rate, not a scientific temporal resampling. Selected static frames and the underlying data/provenance should accompany it for inspection.

After reviewing the fixed-frame animation, short moving-frame comparisons may help distinguish pattern translation from intrinsic evolution. Restrict those to intervals and spatial overlap supported by the finite radar domain. A cumulative global translation over several days would carry a frame well beyond this fixed 250 km observational window and cannot supply unobserved motion fields. Quantitative lag/translation comparisons remain a subsequent step.

### Status

Discussion/proposal only. Verified that all 809 dense residual payloads exist and contain the required component grids. No animation has been generated, no scientific estimator changed, and the completed Experiment 1 results remain unchanged.


## Experiment 1 animation production — 2026-11-30 00:22:29 UTC

Authorised generation of fixed-grid residual, total and side-by-side animations. Native five-minute slots at 10 fps (81 s); no scientific estimator changes. Initial frames at indices 0, 385 and 809 were rendered and inspected. The first layout preview is preserved at `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e1_hierarchical_july_v1/animations_layout_preview_20261130T002229Z`; final rendering adjusts footer spacing and uses white arrows with dark edges for contrast on speed shading, with faint white rain contours. Fixed scales, sparse support markers and A/B locations are unchanged. Source, configuration, source-payload hashes and frame checkpoints will be frozen in `animations_fixed_grid_v1`. No database writes.


## Experiment 1 animation results — 2026-11-30 00:25:54 UTC

### Animation outputs — animations_fixed_grid_v1

Created fixed-grid residual, total and side-by-side H.264 MP4s from the existing verified grids. No LK, kriging, scientific settings or database products were changed. Source animation manifest, source snapshots, all rendered PNG frames, per-frame source/frame checksums, encoder log and verification are preserved at `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e1_hierarchical_july_v1/animations_fixed_grid_v1`.

Outputs are under `figs/experiment1_animations/`: `relative_motion.mp4`, `total_motion.mp4`, `comparison.mp4`, and `watch.html` with playback-rate and frame-step controls. All movies contain 810 five-minute slots, at 10 fps, lasting 81 s. The initial slot explicitly displays missing predecessor/no motion. Residual and total crops are 960 by 1080; the comparison is 1920 by 1080. Codec, pixel format, decoded frame counts, rates, dimensions and duration were independently inspected with ffprobe.

Display: fixed 10 km arrow lattice sampled from the 1 km grids; identical arrow scale equivalent to 900 seconds in both panels; fixed relative-speed range 0–15 m/s and total range 0–40 m/s. Overflow is shown through colourbar extensions and per-frame percentages, without truncating arrow magnitudes. Current rain >1 contours, accepted LK origins, coastline, A/B points, UTC time, background U/V, supported-vector count and maximum speed provide context. Maximum speeds across frames are 57.74 m/s (residual) and 70.02 m/s (total). 160 residual frames and 2 total frames contain some values beyond their colour scale. No extra spatial/temporal smoothing, frame interpolation, rain masking of the reconstructed field or particle integration.

These movies support subjective inspection of pattern translation, deformation and changing tracking support. They are not a new motion estimator, a test of residual stationarity or independent evidence of atmospheric convergence/rotation or severe-weather skill. Visual observations will be recorded separately after review.


### Animation verification — 2026-11-30 00:26:09 UTC

Verified every rendered-frame checksum and image size, all source/video/output hashes, the complete 810-slot UTC sequence at exactly 300 s spacing, and the explicit initial missing-motion frame. ffprobe decoded all 810 frames in each H.264/yuv420p movie, confirming 10 fps and 81 s duration. Independently decoded indices 0, 385 and 809 from each of the three videos matched the expected rendered frame/crop within lossy encoding tolerance (mean absolute RGB error below 5/255); decoded sample images and full metrics are retained in `animations_fixed_grid_v1/decoded_review/` and `independent_verification.json`. These checks establish rendering/encoding integrity, not physical motion accuracy.


### Animation completion review — 2026-11-30 00:26:31 UTC

Inspected initial missing-motion, mid-event and final render layouts and the decoded mid-event residual movie frame. Footer/colour-scale labels are separated and arrows remain readable after H.264 encoding. The standalone videos are about 53 MiB (relative) and 59 MiB (total); the combined movie is about 112 MiB. The largest residual-colour overflow fraction is 15.8592% of pixels in a frame; the event median is 0%, and every frame explicitly reports its overflow fraction and maximum speed. Values above 15 m/s retain their full arrow lengths; colour saturation is a display choice, not censoring of the source grids. No physical interpretation has been inferred from the animation alone.

Final checks confirmed all public output hashes, independent movie verification and unchanged original paper starting artifacts. Production/verification logs have been copied into the animation archive. All work remains in the experiment worktree; no database writes or changes to the completed tracking estimator were made.


## Discussion record 0004 — 2026-11-30 00:35:53 UTC: is tracking the residual field worthwhile?

### Question and provisional judgement

The user is uncertain whether to track the relative-motion fields. Provisional recommendation: a bounded test of coherent pattern translation is worthwhile; development of another LK tracking layer is not yet justified. The residual is an estimated, regularised field whose patterns can change as accepted-feature support and global estimates change. Tracking these patterns may measure reconstruction behaviour as well as evolving rainfall-pattern motion. Organised residual vectors do not imply that the residual field itself behaves as an advected tracer.

### Proposed inexpensive diagnostic, not yet implemented

Compare successive saved residual vector grids at prespecified lags such as 5, 15, 30 and 60 minutes. Compare fixed-Eulerian persistence, translation by the latest available global velocity, and a single translation estimated jointly from both residual components. Do not track speed magnitude alone: direction changes carry information and speed maps can obscure them. For pattern matching only, a separately labelled mean-centred comparison could assess sensitivity to uniform offsets caused by background-estimation changes; do not modify the stored scientific residuals or force their means to zero.

Require common observed-domain overlap, report its area and sparse-support changes, and inspect whether the similarity peak identifies a reasonably sharp translation rather than an arbitrary shift across a smooth field. A fitted shift necessarily improves its own matching objective; fitting and evaluating on the same images cannot establish predictive benefit. Estimate a candidate pattern velocity from earlier fields and test whether translating the next field improves held-out later-field prediction relative to Eulerian persistence and translation by the latest available global background. Never use future global estimates to define a forecast baseline. Restrict claims to scales and regions with useful support.

### Decision rule and limits

Proceed to a transport/evolution model only if translating residual patterns gives a reproducible held-out gain and reasonably coherent inferred motion, rather than gains tied mainly to changing feature coverage or domain overlap. If translated prediction does not improve on these simple baselines, stop this tracking branch and retain the residual as a diagnostic and potentially an evolving component without a separate pattern-advection velocity. Lack of translation skill would not remove the residual maps' diagnostic value. This is a decision test for the application, not recovery of a uniquely physical latent velocity. No new experiment or tracker has been run by this discussion entry.


## Experiment 2 proposal and protocol — 2026-11-30 00:44:33 UTC: transporting the residual fields

### Objective and user-selected score

Test whether transporting the reconstructed residual by the issue-time global background improves a +60 minute advection-only rainfall nowcast. The user selected rain rate for verification. Primary score: per-issue spatial Pearson correlation between forecast and observed rain rate (mm/h) at exactly +3600 s. No logarithmic transform or rain-only mask is used for this primary score.

### Causal paired forecast models

At issue time t0, use only the existing globally compensated backward-LK residual grid w0 and global forward-equivalent vector G0 estimated from r(t0), r(t0-1). Hold G0 constant through the forecast. Compare: (1) background only, v=G0; (2) frozen Eulerian total motion, v(x,tau)=G0+w0(x); (3) residual translated by background, v(x,tau)=G0+w0(x-G0*tau). No future observed rainfall or future global/LK estimates enter any forecast. There is no intrinsic residual evolution, new LK estimation, rainfall growth/decay, stochastic perturbation, mean removal or covariance retuning.

For model 3, translating coordinates z=x-G0*tau gives dz/dtau=w0(z). Integrate this autonomous residual flow backward from z=x-G0*T at T=3600 s to obtain the initial rainfall source. Model 2 integrates G0+w0 backward from x. Both use the same midpoint integrator, bilinear velocity sampling and a single final bilinear interpolation of the original rain-rate image. This avoids adding a rainfall-resampling penalty solely to the transported arm. Background-only departure is x-G0*T. Native backward LK and the derived forward-equivalent velocity conventions remain those of Experiment 1.

### Numerical and boundary contract

Initial integration step: 60 s; preselected convergence cases use 30 s for comparison. Track validity at starting, midpoint and updated coordinates at every step. A frozen-field trajectory must stay within the initial velocity grid; a transported-field trajectory must stay within the initial residual grid in translating coordinates. Outside-source velocity is not observed, and missing rainfall is never dry. Numerical nearest-edge velocity evaluation, if used internally to keep arrays finite, must never make an outside trajectory valid again. Final rainfall sampling requires all contributing source pixels finite. No periodic wrap, dry inflow, extrapolated velocity eligibility or repeated intermediate rainfall resampling.

Synthetic controls: zero residual, zero background, spatially uniform residual, known affine residual flow with an analytic departure map, known translating-field rainfall forecast, missing/edge support, and correlation undefined for constant fields. Compare the frozen-flow integrator with native pySTEPS midpoint departures on common valid paths. Check timestep convergence before inspecting full-event skill: maximum per-case absolute correlation change below 0.001 and 99th-percentile departure change below 0.05 pixels on common support. If these fail, refine integration under a new documented configuration before the main comparison. Convergence issue indices: 1, 97, 241, 385, 529, 673, 797.

### July sample and fair verification

Use the same 810-slot July event and all issue slots with a +60 minute target inside the event: indices 0 through 797 (798 planned issues). Index 0 has unavailable initial motion, so 797 issue times are expected to be scorable if the target and common support permit it. For each issue compute all three correlations on the identical intersection of valid forecast and observed pixels. Include dry pixels and report the common pixel count/fraction and observed wet fraction. Undefined correlation due to too few points or zero variance remains missing with a reason. Target rainfall is used only after forecasts are produced, for verification.

Primary comparison: paired correlation difference, transported minus frozen, by issue time; report mean, median, fraction positive and temporal plots. Include the background-only baseline and predeclared six-hour issue-time block summaries, recognising serial dependence and the single-event development scope. Do not claim 797 independent replicates or general forecast superiority. Preserve numerical source/configuration hashes, exact initial/target identities, maps, validity masks, forecasts, metrics and restartable checkpoints in a new archive and new experiment run. Experiment 1 and source BOM databases remain unchanged. This protocol records the agreed objective and implementation choices before the new run; results will be appended.


### Experiment 2 numerical pilot — 2026-11-30 00:46:55 UTC

Seven synthetic controls passed. All seven preselected real-case timestep convergence checks passed before the main comparison. Largest absolute correlation change from 60 s to 30 s integration was 7.05e-06, and largest per-case 99th-percentile departure change was 0.00182 pixels. Retained the prespecified 60 s integration step. No main-case skill advantage was used to select numerical settings.

Main run started with configuration SHA-256 `3a7fdf79d1600d8bd3616903a1b3bd4f7a7d469ecc3b4400c04d52c6f27d1afb`, archive `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e2_residual_transport_july_v1`, and run ID `e2_residual_transport_july_v1` in `BOM_motion_evolution`. Frozen manifest and source copies, input snapshot, convergence results and case checkpoints are preserved. This is a new run; Experiment 1 and the original paper checkout are unchanged.


### Experiment 2 trajectory-integration clarification — 2026-11-30 00:49:42 UTC

The user asked whether the calculation iterates over the 12 five-minute forecast intervals rather than using a single displacement vector. Confirmed: the hour-long trajectories use 60 one-minute midpoint steps, a finer integration than 12 five-minute steps. Velocity is sampled along each path; in the transported case the translating-frame formulation accounts for residual-pattern position at forecast time. Only the constant global translation can be evaluated as a single analytic displacement. Initial rainfall is sampled once after the full trajectory integration, avoiding repeated rain-image resampling without replacing the spatially varying path by one initial vector.


### Experiment 2 requested valid-time series — 2026-11-30 00:54:39 UTC

The user requested correlation at each valid time. Plot every available +60 minute correlation against its verifying valid time at the native five-minute cadence, for background-only, frozen-total and transported-residual forecasts, with paired difference and coverage panels. Preserve both issue and target valid UTC times in the CSV. The prespecified six-hour issue-time block summaries remain separately labelled; no smoothing or time averaging is applied to the main correlation series.


## Experiment 2 results — 2026-11-30 01:00:31 UTC

### Completed experiment and verification

Run `e2_residual_transport_july_v1` completed. Frozen archive: `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e2_residual_transport_july_v1`; review snapshot: `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e2_residual_transport_july_v1/analysis_20261130T010031Z`. Configuration SHA-256: `3a7fdf79d1600d8bd3616903a1b3bd4f7a7d469ecc3b4400c04d52c6f27d1afb`.

798 planned issue times, 797 paired correlation cases; excluded issue indices: [0]. Issue 0 has missing initial motion. Rainfall forecasts are advection only and causal: no observed future motion, rainfall evolution or marginal adjustment. Primary verification is spatial Pearson correlation in rain rate at exactly +60 minutes, including dry pixels on a common valid mask across all three methods.

Seven synthetic controls and all seven 60 s versus 30 s timestep gates passed before the main run. All published forecast payload hashes, local files, source identities and configuration hashes passed verification. NumPy covariance-based correlation recomputation differs from saved scores by at most 8.77e-14. Native pySTEPS departures independently agree with stored frozen and moving-frame paths at indices 1, 385 and 797 within float32 map-rounding tolerance. There are no orphan new-run payloads; the Experiment 1 run remains complete and unchanged.

### Primary rain-rate correlation results

| Forecast model | Mean spatial correlation | Median |

| --- | ---: | ---: |

| Background only | 0.291056 | 0.264220 |

| Frozen total motion | 0.335016 | 0.353031 |

| Background-transported residual | 0.322539 | 0.323329 |


Paired correlation difference (transported minus frozen): mean -0.012477, median -0.002564, range -0.252696 to +0.160321. Transported correlation is higher in 46.05% of paired cases. These are correlation points, not percentages of skill.

Common valid area: mean 74.46%, minimum 52.21%, maximum 93.77% of the 250 by 250 grid. Each issue uses the identical pixel subset for all methods; gray regions in example maps are excluded from all scores.


Model-specific valid coverage (before intersection) is also recorded:
background_only: mean 76.36%; frozen_total: mean 78.53%; transported_residual: mean 74.76%. Common-support correlation does not score the additional area unavailable to a model.

### Temporal consistency

| Six-hour UTC block start | Cases | Mean transported-minus-frozen correlation | Fraction positive |

| --- | ---: | ---: | ---: |

| 2025-06-30T00:00:00+00:00 | 24 | +0.000644 | 75.0% |

| 2025-06-30T06:00:00+00:00 | 72 | +0.003563 | 63.9% |

| 2025-06-30T12:00:00+00:00 | 72 | +0.008165 | 73.6% |

| 2025-06-30T18:00:00+00:00 | 72 | +0.017411 | 73.6% |

| 2025-07-01T00:00:00+00:00 | 72 | -0.055513 | 20.8% |

| 2025-07-01T06:00:00+00:00 | 72 | -0.025419 | 22.2% |

| 2025-07-01T12:00:00+00:00 | 72 | -0.033387 | 6.9% |

| 2025-07-01T18:00:00+00:00 | 72 | -0.063416 | 25.0% |

| 2025-07-02T00:00:00+00:00 | 72 | +0.003389 | 48.6% |

| 2025-07-02T06:00:00+00:00 | 72 | +0.011361 | 59.7% |

| 2025-07-02T12:00:00+00:00 | 72 | -0.003553 | 59.7% |

| 2025-07-02T18:00:00+00:00 | 53 | -0.001266 | 41.5% |


### Interpretation and limits

For this event and the prescribed models, transporting the residual gives lower mean +60 minute rain-rate correlation than holding the same total field fixed on the ground. This is the measured result of the paired comparison, not evidence that all residual structures are material tracers or that one model is universally optimal. Inspect block summaries and individual cases for temporal variation.

All three models freeze the issue-time global vector for the hour. The transported model is v(x,tau)=G0+w0(x-G0*tau), evaluated through translating-frame trajectories; it includes no intrinsic residual evolution. Trajectories use 60 one-minute midpoint steps and one final rainfall sample, not a single local-vector shift and not 12 repeated rain-image resamplings. Domain loss and unknown incoming motion/rainfall remain missing.

Forecasts are issued every five minutes and verify one hour later, so the cases overlap and are serially dependent. Six-hour blocks are descriptive, not independent replicate storms. This single July event is a development evaluation, without fitted forecast parameters; it is not a multi-event independent validation. Correlation measures spatial association and does not diagnose uniform intensity bias. No significance test treating all cases as independent has been applied.

### Artifacts and next decision

Review `figs/experiment2_residual_transport/correlation_timeseries.png`, `paired_comparison.png`, and the three prespecified `nowcast_case_NNNN.png` panels (with PDF companions). `per_issue_scores.csv` contains every planned issue, exact target time, common coverage and scores; `six_hour_blocks.csv`, `summary.json` and `caption.txt` preserve the summaries and score definition. Forecasts, departure maps and validity masks are frozen in the external archive and new `BOM_motion_evolution.nowcasts`/`nowcast_fields` records.

Review these results before changing the residual model, tuning lead-dependent evolution or extending to another event population. Experiment 1 and the original paper checkout remain unchanged.


## Experiment 3 protocol — 2026-11-30 01:10:56 UTC: analysed evolving background with a fixed residual

### User objective and interpretation

The user parks background transport of the residual following Experiment 2 and proposes retaining the initial residual on the Eulerian grid while using analysed future background U/V during the forecast. The aim is a retrospective benchmark of the value of predicting background evolution correctly. Call these arms oracle-background benchmarks, not operational forecasts. Future analysed global translation is estimated apparent rainfall motion, not exact physical transport truth, and imperfect frozen residuals can compensate or amplify its errors. Consequently this is a conditional oracle comparison, not a strict mathematical upper bound on the best achievable skill.

### Four fixed-residual comparison arms

Use (1) frozen issue-time background only; (2) frozen issue-time background plus initial residual w0(x); (3) analysed future background only; (4) analysed future background plus initial residual w0(x). The residual is fixed in Earth/Eulerian coordinates throughout; it is neither transported nor intrinsically evolved. Arm 4 has velocity G_analysed(t0+tau)+w0(x). Initial rainfall is the same observed rain-rate grid for all arms; no rainfall evolution, noise, mean removal or intensity adjustment.

### Alignment of analysed background intervals

The E1 analysed vector timestamped t covers the image pair (t-5 min,t]. For a forecast issued at t0, apply the analysed vector at t0+5 min over the first future interval, then t0+10 min over the second, through t0+60 min over the twelfth. Do not lag this sequence by applying G(t0) to the first future interval. Hold each analysed vector constant within its own five-minute interval, without additional temporal filtering or interpolation. Both midpoint stages of a one-minute step use the background for that interval. Backward tracing processes these intervals in reverse chronological order. All 12 backgrounds must be credible and finite; otherwise label the oracle case unavailable, without replacing it by zero or persistence.

This intentionally uses future rainfall-derived motion, including the final verifying image in the final analysed pair. Metadata must explicitly identify future-information use. The two frozen-background controls must remain invariant when future background vectors are changed.

### Integration, cases and verification

Retain Experiment 2's +60 minute lead, one-minute midpoint trajectory steps, single final bilinear rainfall sample, raw rain-rate Pearson correlation, dry-pixel inclusion and explicit non-wrapping/no-dry-inflow validity. Velocity trajectories must remain within the available fixed residual grid, retaining invalidity across all interval boundaries. Background-only trajectories have an analytically known spatially uniform vector everywhere; their final initial-rain sources still require finite support. Halve steps to 30 s at the same preselected indices 1, 97, 241, 385, 529, 673 and 797. Retain the prespecified correlation-convergence bound 0.001 and 99th-percentile departure bound 0.05 pixels. Synthetic controls must test chronological background ordering, analytic piecewise affine flow, constant future background, no-future influence on controls and validity across domain exit/re-entry.

Use all 798 planned July issues with +60 minute targets inside the event; expect 797 with initial motion. Score all four arms on their common finite forecast/observed intersection. Recompute frozen-control correlations on this new common area: Experiment 2's published means cannot be reused as directly comparable baselines because its mask included a different model. Report model-specific and common valid areas. Plot every correlation at its verifying valid UTC time, with oracle-total minus frozen-total difference, the same descriptive six-hour issue-time blocks, and the same three prespecified example indices 97, 385 and 673. This is one development event with overlapping cases; do not claim independent forecast validation. Freeze a new run/configuration, source and inputs and append results without changing Experiments 1/2 or the paper checkout.


### Experiment 3 full-domain background clarification — 2026-11-30 01:11:11 UTC

The user requires the background for the entire domain, rather than recomputing it from the shrinking rain/forecast footprint. Reuse the stored E1 global translation analysed from each original full-domain image pair, at each future valid time, and apply that same vector uniformly everywhere. Do not refit or condition background estimates on surviving advected rainfall, model-specific valid regions or the common scoring mask. Domain validity affects forecast availability and scoring only; it does not feed back into the analysed background sequence.


### Experiment 3 numerical pilot and start — 2026-11-30 01:12:39 UTC

Six synthetic controls passed. All seven preselected timestep checks passed: maximum absolute correlation change 7.48e-06, and maximum per-case 99th-percentile departure difference 0.002092 pixels. Retained 60 one-minute steps across the hour, with background changes only at five-minute boundaries.

Started run `e3_oracle_background_july_v1`, configuration SHA-256 `02f72dfdd15f43a4c3406c62e8dd1e747b5d1a68fb5fcaab8d0394c3f77c79b3`, external archive `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e3_oracle_background_july_v1`. Source files and input references are frozen, case publication is restartable, and prior experiments remain unchanged. The full-domain background is read from the existing analyses only; no forecast-footprint-dependent background estimation is performed.


## Experiment 3 results — 2026-11-30 01:27:41 UTC

### Retrospective oracle-background benchmark

Run `e3_oracle_background_july_v1` complete. Archive `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e3_oracle_background_july_v1`; review snapshot `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e3_oracle_background_july_v1/analysis_20261130T012741Z`; configuration SHA-256 `02f72dfdd15f43a4c3406c62e8dd1e747b5d1a68fb5fcaab8d0394c3f77c79b3`.

798 planned issues and 797 scored paired cases. Excluded issue indices: [0]. The initial motion is unavailable at issue 0. The oracle arms intentionally use future analysed motion and are not operational forecasts.

The residual w0(x) is fixed in Eulerian coordinates. For each future five-minute interval, the oracle uses the stored translation analysed from the full original domain, timestamped at the end of that interval. The same vector applies everywhere; no background is re-estimated from surviving rain, trajectories, common masks or forecast footprints. Twelve future vectors, through t0+60 min, are applied in reverse chronological order when tracing backward. Sixty one-minute midpoint steps and one final rain-rate interpolation are used. No extra rainfall or residual evolution.

### Verification

Six synthetic controls and seven 60 s versus 30 s convergence cases passed. All published/local payload hashes, source/configuration identities and interval assignments passed. All 797 available frozen-control forecast grids, validity masks and departure grids exactly match Experiment 2. Full-domain analysed background values, source pair IDs and interval times match the original E1 records. Native pySTEPS piecewise-background departure checks passed at issue indices 1, 385 and 797 within float32 map precision. Independently recomputed correlations differ by at most 7.36e-14; no orphan new-run payloads were found.

### Primary +60 minute rain-rate correlations

Scores include dry pixels on the identical common valid observed/forecast intersection across all four models per issue. These are new paired-mask scores; the frozen means may differ from Experiment 2 even though their forecast grids are identical.

| Model | Mean correlation | Median | Mean model-specific valid area |

| --- | ---: | ---: | ---: |

| Issue-time background only | 0.291142 | 0.262863 | 76.36% |

| Issue-time background + fixed residual | 0.334324 | 0.347813 | 78.53% |

| Analysed future background only | 0.292863 | 0.267275 | 76.28% |

| Analysed future background + fixed residual | 0.325941 | 0.328398 | 78.13% |


Primary paired oracle-total minus frozen-total correlation difference: mean -0.008383, median -0.002401, range -0.225614 to +0.134346. Oracle-total is higher at 42.53% of paired valid times.

Background-only oracle minus frozen-background-only mean correlation difference: +0.001720. Common scoring area averages 73.31% (range 49.77–91.97%). Model-specific losses outside that intersection are reported separately and are not scored as dry.

### Temporal consistency

| Six-hour issue-time block start (UTC) | Cases | Mean oracle-total minus frozen-total correlation | Fraction positive |

| --- | ---: | ---: | ---: |

| 2025-06-30T00:00:00+00:00 | 24 | -0.016946 | 33.3% |

| 2025-06-30T06:00:00+00:00 | 72 | +0.000123 | 47.2% |

| 2025-06-30T12:00:00+00:00 | 72 | -0.001720 | 43.1% |

| 2025-06-30T18:00:00+00:00 | 72 | -0.003420 | 37.5% |

| 2025-07-01T00:00:00+00:00 | 72 | -0.008665 | 40.3% |

| 2025-07-01T06:00:00+00:00 | 72 | -0.012235 | 23.6% |

| 2025-07-01T12:00:00+00:00 | 72 | -0.034257 | 22.2% |

| 2025-07-01T18:00:00+00:00 | 72 | -0.015084 | 45.8% |

| 2025-07-02T00:00:00+00:00 | 72 | -0.024129 | 40.3% |

| 2025-07-02T06:00:00+00:00 | 72 | +0.003469 | 56.9% |

| 2025-07-02T12:00:00+00:00 | 72 | +0.006023 | 63.9% |

| 2025-07-02T18:00:00+00:00 | 53 | +0.003733 | 52.8% |


### Interpretation and limits

Within this July event and fixed-residual model, replacing the persisted issue-time background with its future analysed sequence decreases mean +60 minute rain-rate correlation. Temporal differences are shown without smoothing at every five-minute verifying valid time and in descriptive block summaries.

This estimates the conditional benefit of knowing future analysed whole-domain background vectors; it is not a strict physical or mathematical upper bound. The analysed background is imperfect apparent rainfall motion, is influenced by changing rain coverage in the original full-domain analyses, and may interact with errors or offsets in the frozen initial residual. It is never refitted using a shrinking forecast footprint. The oracle deliberately uses future image pairs, including the final verifying image, so the result is not achievable forecast skill unless that background evolution can itself be predicted.

The issue times overlap and belong to one development event; no independent-storm inference or significance test treating them as independent was made. Correlation measures pattern association and does not establish unbiased rain intensity. A different verification mask from Experiment 2 prevents direct comparison of its table means without rescoring.

### Review artifacts and next decision

See `figs/experiment3_oracle_background/correlation_timeseries.png`, `paired_comparison.png`, the three prespecified `nowcast_case_NNNN.png` examples and their PDFs. `per_issue_scores.csv` retains both issue and verifying valid UTC times, scores and coverage; `six_hour_blocks.csv`, `summary.json` and `caption.txt` document the full comparison. All new forecast/departure/validity arrays are checkpointed in the archive and published under the new run in `BOM_motion_evolution.nowcasts` and `nowcast_fields`.

Review this oracle result before implementing any causal background predictor, smoothing rule or residual evolution. Experiments 1/2 and the original paper checkout remain unchanged.


## Discussion and convective-case review — 2026-11-30 01:54:40 UTC

### Motivation and interpretation of July

The user relates the July findings to Bowler's conclusion about the priority of advection errors and proposes a strongly convective significant event as a contrast. The July results directly concern these refinements of motion during an advection-only forecast: they do not establish that advection itself is negligible, and no no-advection persistence reference was included. Recommend adding R_forecast(x,t0+60)=R(x,t0) as an explicit reference in the next comparison, scored on the same common support. No particular Bowler statement is newly verified or quoted by this entry.

### Previously shortlisted candidates and selection

Reviewed the existing significant-event shortlist and live BOM catalogue for 10 February, 29 April and 12 December 2025. Recommend 10 February first: it was already selected for documented convective urban flash flooding, independently of the forecast results. Rechecked primary sources: the Bureau February 2025 summary reports Sydney thunderstorm rainfall and flash flooding on 10 February; NSW SES reports more than 20 metropolitan flood rescues that Monday afternoon. Sources: https://www.bom.gov.au/clim_data/IDCKGC1AR0/202502.summary.shtml and https://www.ses.nsw.gov.au/news/flash-flooding-sydney-thunderstorm-sweeps-city . The earlier shortlist's quoted one-hour gauge figure was not needed for selection and was not reverified here.

Candidate storm `6b02748b146d6af5e47fae1c`: catalogue window **2025-02-09 14:05 to 2025-02-10 07:25 UTC**, 209 five-minute rain slots, all fully observed. There are 208 available archived dense fields and 207 credible original full-domain global estimates. Noncredible global slots: 9 February 14:05 and 21:55 UTC. Of 197 planned +60 minute issue times within the event, 195 have initial global/sparse availability and 183 also have all twelve future backgrounds credible. These are inventory counts only: new current-origin compensated backward residual extraction is still required and may introduce additional missing outcomes. Keep every planned time and explicit reasons; do not fill the noncredible backgrounds.

### Rainfall-only inspection, performed before forecast evaluation

Rendered six preselected frames at 9 February 18:00 and 10 February 00:00, 02:00, 04:00, 06:00 and 07:00 UTC, using the rain-view map projection and rain-rate style. The 00:00–02:00 UTC views show an organised intense line crossing the domain, followed by a weaker wake and isolated features. This is a clear morphological contrast with the July coastal-low case, but the complete 17-hour catalogue window is not uniformly convective. Rain-rate threshold area and mean-rate curves document the change in activity. Do not choose or rank cases using the frequently repeated decoded maximum of 99.4 mm/h alone; no cause for that repeated ceiling has been diagnosed by this review.

Figures: `figs/convective_case_review/february10_rain_overview.png` and `february10_activity.png`, with PDFs, CSV, caption and summary. Review archive: `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/convective_case_review_20261130T015237Z`; it contains the frozen catalogue/domain/characterisation inventory, source and figure snapshot. All output hashes passed and both figures were visually inspected. No database writes or new forecast scores were produced.

### Proposed next experiment, not yet executed

Repeat the existing hierarchical extraction and the frozen-background, residual-transport and oracle-background comparisons with unchanged settings and the +60 minute rain-rate correlation metric. Add the no-advection persistence reference. Reuse backgrounds from the original full domain, never from shrinking forecast footprints. Report the whole catalogue window and the convective line-passage phase separately; define any focused issue/valid-time window from the rain-only review before inspecting forecast skill. Use explicitly matched issue-time cohorts and common pixel masks, because the 195 initial-background cases and 183 complete-oracle cases differ. This is another deliberately selected development challenge, not an untouched independent validation case. The current entry completes case discovery and visual review; no Experiment 4 implementation or forecast run has started.


## Experiment 4: unchanged convective-case replication — 2026-11-30 02:28:00 UTC

### Discussion and corrected reference
The user requests the original comparisons without adding any no-advection persistence test. The earlier case-review suggestion of that additional test is withdrawn. The frozen-background and frozen-total advection controls remain essential original comparison arms.

The supplied reference is Bowler, N. E., Pierce, C. E. and Seed, A. W. (2006), *STEPS: A probabilistic precipitation forecasting scheme which merges an extrapolation nowcast with downscaled NWP*, QJRMS **132**, 2127–2155, doi:10.1256/qj.04.100. Local source: `docs/2006-QJRMS-Bowler-STEPS.pdf`. Its abstract (p. 2127) identifies uncertainty in precipitation-pattern evolution as more important than motion uncertainty. This corrects the reference for our recent interpretation; it does not invalidate the separate 2004 optical-flow-method reference. Our deterministic +60-minute experiments test two particular motion refinements, not the paper's complete stochastic uncertainty comparison.

### Aim and frozen method
Repeat the July Experiment 2 and Experiment 3 protocols unchanged on the preselected 10 February convective event, storm `6b02748b146d6af5e47fae1c`. Full catalogued window: 2025-02-09 14:05 to 2025-02-10 07:25 UTC, 209 five-minute observations and 197 planned +60-minute issues. No phase selected after viewing forecast scores. Fresh hierarchical current-to-previous LK extraction uses identical global compensation, acceptance/support, and fixed Matérn ordinary kriging. Existing original-full-domain analysed backgrounds are frozen; none are recomputed from a surviving forecast footprint.

The causal comparison remains background-only, frozen background + fixed residual, and frozen background + transported residual, scored on its three-arm common finite mask. The retrospective comparison remains frozen background-only, frozen total, future analysed background-only, and future analysed background + fixed residual, scored on its four-arm common finite mask. Raw rain-rate Pearson correlation includes dry pixels. Identical 60-second midpoint trajectory integration, single final bilinear rain interpolation, invalid inflow, twelve future five-minute background intervals, no rainfall evolution, and five-minute issue spacing apply. No added persistence arm, tuning, smoothing or skill-based sample selection. Separate masks and eligibility are retained; their raw means must not be compared directly between comparisons.

Only event identity, slot counts, run/output paths, and diagnostic sample indices change. Seven numerical convergence issues fixed before scoring: 1, 25, 60, 110, 145, 175, 196; illustration issues: 60, 110, 175. Existing 60-versus-30-second tolerances remain 0.001 correlation and 0.05-pixel departure p99. Known noncredible backgrounds at slots 0 and 94 are unavailable, never filled. Expected causal/oracle eligibility is 195/183, subject to fresh supported LK reconstruction. The oracle requires every future background, and excludes all affected windows. Append results and availability accounting after independent verification. Source modules and July outputs remain untouched.

### Direct link to Bowler et al. (2006), section 5(a), pp. 2138–2139
Their test closely anticipates the oracle comparison: advect the initial rain image with the current diagnosed velocity versus sequential future diagnosed velocities. Figure 2 reports no significant forecast MSE difference below three hours and roughly 10% of total error attributable to advection by six hours. They explicitly caution that the conclusion may depend on the strong spatial smoothing of their diagnosed velocity. Their velocity analysis also used exponential temporal smoothing with a roughly 90-minute time scale. Our future-background-only replacement retains the initial spatial residual and uses spatial correlation at one hour, rather than replacing the entire future velocity field and comparing MSE. Therefore this is a related conditional test, not an exact replication of their experiment. The broader conclusion concerns relative error contributions, not a claim that advection is unimportant or that all motion prediction improvements must fail.


## Experiment 4 verified results — 2026-11-30 02:34:34 UTC

The full 10 February convective-case replication is complete. No no-advection persistence test was added. The July numerical motion/transport modules are unchanged. Fresh hierarchical backward tracking provides 207 available pairs out of 209; noncredible/missing backgrounds remain unavailable. All 19 existing synthetic controls passed. Both comparisons passed all seven unchanged 60-versus-30-second convergence gates.

| Comparison | Paired cases | Frozen total mean correlation | Alternative mean correlation | Mean paired difference | Alternative higher | Mean common area |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Transport residual with background | 194 | 0.163983 | 0.178054 | +0.014071 | 65.98% | 81.54% |
| Analysed future background; fixed residual | 182 | 0.170158 | 0.169412 | -0.000746 | 45.05% | 80.29% |


Each row uses its original within-comparison common mask and eligibility. Differences between the frozen-total means in the two rows reflect those masks/cohorts; compare alternatives only within a row. Correlations include dry rain-rate pixels; no missing inflow is treated as dry.


### Transport comparison detail

Run `e4_residual_transport_february10_v1`; configuration SHA-256 `8356f5a953cd7cbf7a60f1ca97b294c5f006c9d752ef8ddfb2f329666636ebf9`. 197 issues planned; 194 scored. Unavailable/undefined indices: [0, 94, 95]. Median paired difference +0.003377, range -0.069509 to +0.175280.

| Model | Mean rain-rate correlation | Median | Mean model valid area |
| --- | ---: | ---: | ---: |
| background_only | 0.163275 | 0.147589 | 85.90% |
| frozen_total | 0.163983 | 0.140088 | 83.73% |
| transported_residual | 0.178054 | 0.150704 | 82.05% |


| Six-hour issue block start UTC | Cases | Mean paired difference | Fraction positive |
| --- | ---: | ---: | ---: |
| 2025-02-09T12:00:00+00:00 | 46 | +0.002543 | 58.7% |
| 2025-02-09T18:00:00+00:00 | 70 | +0.011771 | 52.9% |
| 2025-02-10T00:00:00+00:00 | 72 | +0.024776 | 81.9% |
| 2025-02-10T06:00:00+00:00 | 6 | +0.000839 | 83.3% |


Independent NumPy covariance recomputation checked every published correlation (maximum absolute error 6.13e-14); all local and MongoDB payload hashes passed, and native pySTEPS trajectory checks passed at indices 1, 110 and 196. No orphan run payloads. Review figures, PDF versions, per-valid-time CSV, descriptive six-hour blocks, caption and summary are in `figs/experiment4_february_residual_transport`. All forecast/departure/validity arrays are checkpointed under `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e4_residual_transport_february10_v1` and published to `BOM_motion_evolution`.


### Oracle comparison detail

Run `e4_oracle_background_february10_v1`; configuration SHA-256 `ce7781945252771f70fe60b4ee66f0b362fa6cb85cfc5ef464dcd21ae9271782`. 197 issues planned; 182 scored. Unavailable/undefined indices: [0, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95]. Median paired difference -0.002554, range -0.128402 to +0.289947.

| Model | Mean rain-rate correlation | Median | Mean model valid area |
| --- | ---: | ---: | ---: |
| frozen_background | 0.175510 | 0.164987 | 86.41% |
| frozen_total | 0.170158 | 0.148161 | 83.71% |
| oracle_background | 0.178996 | 0.165938 | 86.95% |
| oracle_total | 0.169412 | 0.140213 | 83.71% |


| Six-hour issue block start UTC | Cases | Mean paired difference | Fraction positive |
| --- | ---: | ---: | ---: |
| 2025-02-09T12:00:00+00:00 | 46 | -0.001490 | 58.7% |
| 2025-02-09T18:00:00+00:00 | 58 | -0.010185 | 24.1% |
| 2025-02-10T00:00:00+00:00 | 72 | +0.006059 | 52.8% |
| 2025-02-10T06:00:00+00:00 | 6 | +0.014531 | 50.0% |


Independent NumPy covariance recomputation checked every published correlation (maximum absolute error 9.83e-14); all local and MongoDB payload hashes passed, and native pySTEPS trajectory checks passed at indices 1, 110 and 196. No orphan run payloads. Review figures, PDF versions, per-valid-time CSV, descriptive six-hour blocks, caption and summary are in `figs/experiment4_february_oracle_background`. All forecast/departure/validity arrays are checkpointed under `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e4_oracle_background_february10_v1` and published to `BOM_motion_evolution`.


All 183 available oracle-comparison frozen controls (including one with undefined correlation) exactly match their causal-comparison forecast arrays, validity and departure maps; their correlations are independently rescored on the oracle comparison mask. Its background-only mean gain is +0.003486. The noncredible background at slot 94 excludes oracle issue windows 82–94, as well as initial slot 0. No background was recomputed from a forecast footprint.

### Interpretation and limits

These are two individual events, with strongly overlapping five-minute forecast cases; six-hour block summaries are descriptive. No significance claim assumes independent issue times. The retrospective oracle deliberately uses future rainfall-derived background analyses and retains the initial residual. It is a conditional motion experiment, not an operational forecast or strict upper bound on every possible motion model. Correlation diagnoses spatial association and is insensitive to uniform intensity scaling. Bowler et al. (2006), section 5(a), provides the appropriate related comparison, with the smoothing and metric differences recorded above.


### Availability accounting and scientific interpretation
The causal run produced 195 forecast payloads; the oracle produced 183. Both have one undefined paired score at issue index 95 (2025-02-09 22:00 UTC, verifying 23:00 UTC), because at least one field has zero variance on that comparison's common finite mask. The causal background-only forecast is constant there; correlation is not assigned zero. The final scored sample sizes are therefore 194 and 182. All 183 oracle frozen-control payloads, including the undefined-score case, exactly match their causal-run equivalents. Mean common areas in the overview summarize all available forecast payloads (195/183), whereas mean correlations and model-specific valid-area summaries use the scored paired cohorts (194/182), preserving the original analysis code.

For this convective case, transporting the residual improves mean correlation by 0.0141, with a median gain of 0.00338 and improvements at 66.0% of scored valid times. The six-hour issue block starting 10 February 00:00 UTC has the largest block-average gain, 0.0248, with 81.9% positive differences. This contrasts with the July decrease of 0.0125; the July conclusion that transport was not worthwhile does not generalise to both events. The overall gain remains modest, with substantial variation across valid times and no independent-event significance claim.

Replacing the frozen background with its future analysed sequence while retaining a fixed residual is nearly neutral overall: mean difference -0.00075, median -0.00255, positive at 45.1% of scored valid times. The background-only replacement adds 0.00349 on average. Thus, as in July, this particular one-hour background refinement provides little average benefit. This is compatible with the related Bowler et al. (2006) short-lead result; it does not by itself quantify the fraction of error attributable to precipitation evolution or rule out other motion models.

Both valid-time correlation figures and a coastlined forecast/observation example were visually checked. All 16/35/37 archived files in the three run-specific review inventories passed independent hash readback, and all three experiment runs are recorded complete in MongoDB. July source hashes and complete statuses remain unchanged. No additional persistence test was introduced.


## Experiment 4 motion-vector maps — 2026-11-30 02:45:33 UTC

User requested the Experiment 1 LK, hierarchical-total and hierarchical-residual map set for the February case. Reused the original map function and verified February sparse payloads; no new motion estimates or forecasts. Ten snapshots: the seven run-manifest indices plus fixed 00:00, 01:00 and 02:00 UTC maps through the convective phase. The July A/B markers are omitted because their rainfall-duration selection applies to July.

10 February 2025 convective event, Experiment 1 map conventions. Left: uncompensated current-to-previous LK total velocity. Centre: hierarchical total velocity after accounting for the global background before tracking. Right: hierarchical residual velocity relative to that background. Black arrows are accepted, base-patch- and endpoint-supported sparse LK observations, not samples of an interpolated dense grid. All arrows show forward-equivalent physical velocity in m/s although tracking is backward from the current image. The same 900-second velocity-to-arrow-length scale is used in all panels, with 20 m/s total and 5 m/s residual keys. Titles report the current image time in UTC, original full-domain background U/V, and supported vector counts. Rain uses the existing rain-view projection and rain_style colours with 1:10m coastlines. No extra tracking, smoothing, thinning, interpolation or forecast calculations. Seven predeclared event snapshots are supplemented by 00:00, 01:00 and 02:00 UTC maps through the convective phase. July A/B point markers are omitted because those were selected from July rainfall duration and have not been selected for February.

| Index | Current-image valid time UTC | Supported LK | Supported hierarchical |
| ---: | --- | ---: | ---: |
| 1 | 2025-02-09T14:10:00+00:00 | 34 | 34 |
| 25 | 2025-02-09T16:10:00+00:00 | 37 | 36 |
| 60 | 2025-02-09T19:05:00+00:00 | 7 | 7 |
| 110 | 2025-02-09T23:15:00+00:00 | 111 | 110 |
| 119 | 2025-02-10T00:00:00+00:00 | 158 | 158 |
| 131 | 2025-02-10T01:00:00+00:00 | 235 | 234 |
| 143 | 2025-02-10T02:00:00+00:00 | 274 | 271 |
| 145 | 2025-02-10T02:10:00+00:00 | 315 | 310 |
| 175 | 2025-02-10T04:40:00+00:00 | 237 | 233 |
| 208 | 2025-02-10T07:25:00+00:00 | 9 | 9 |

Output `figs/experiment4_february_motion_maps`: individual PNG/PDF figures, combined `february_motion_maps.pdf`, gallery `index.html`, `motion_maps.zip`, caption and provenance summary. Review archive `/home/alanseed/data/alan/psteps_advect_data/runs/motion_evolution/e4_hierarchical_february10_v1/motion_maps_20261130T024533Z`. Every selected sparse payload checksum, accepted-vector count and plotted finite velocity passed verification before rendering.

Final map checks: all ten frozen source-rain catalogue identities and native grids passed; all ten PNG files passed image integrity checks; the combined PDF has ten pages; ZIP CRC and all listed output hashes passed. Maps at 23:15 and 01:00 UTC were visually reviewed.


## Discussion: purpose and evaluation of the dense transport field — 2026-11-30 02:51:19 UTC

The user summarises the experiments as showing little material improvement in +60-minute advection-nowcast correlation from the hierarchical transport model, while helping develop a conceptual framework: the dense field is principally needed to perform the transport calculation and should be evaluated in that application.

We agree with the application-centred interpretation, with an essential scope qualification. The forecast experiments compared transport/evolution choices within the hierarchical reconstruction: frozen total versus transported residual, and frozen background versus future analysed background with the residual held fixed. The frozen-total controls already use hierarchical tracking and reconstruction. These comparisons do not isolate the forecast benefit of hierarchical tracking itself relative to uncompensated LK plus interpolation, or establish that the decomposition has no value.

The supported empirical summary is that the tested refinements gave small, event-dependent changes in mean +60-minute rain-rate correlation, without a consistent improvement across the two events. Residual transport changed mean correlation by -0.0125 in July and +0.0141 in February; analysed future background with a fixed residual changed it by -0.0084 and -0.0007, respectively. February therefore shows a modest transport gain rather than a uniformly negative result. Overlapping issue times and two selected events limit generalisation; these results are not a formal equivalence or significance test.

A useful conceptual model is an effective rainfall-pattern transport field, reconstructed from rain-supported apparent-motion observations and extended over the grid to make backward trajectory integration possible. Its extension away from observed rain is an analysis assumption, not uniquely observed motion or demonstrated latent truth. Spatial and temporal detail is useful to the extent that it improves the intended forecast or another explicitly assessed application. The present evidence does not settle whether a latent field should retain all observed high-frequency variability; small net skill changes may also reflect compensating errors or the limitations of the model and score.

For advection nowcasting, judge reconstruction and evolution choices through the resulting forecast, including common support and boundary behaviour. Motion-field plausibility, sparse-vector agreement and residual diagnostics remain useful checks and may support other applications, but do not themselves demonstrate forecast benefit. Correlation is the present pattern-skill measure and does not assess uniform intensity scaling or all application-relevant errors. No new model, forecast experiment or metric is introduced by this discussion.


## Experiment concluded and banked — 2026-11-30 02:58:02 UTC

The user considers the experiment complete and requests committing/pushing the experiment branch and returning to the paper worktree. The scope qualification discussed above is accepted: the experiments test refinements within the hierarchical framework, rather than a direct forecast-skill comparison of hierarchical versus uncompensated tracking. No further experiment is planned as part of this closure.

See `docs/motion_evolution_completion.md` for the final scientific summary, output index and reproduction limits, and `docs/motion_evolution_archive_inventory.json` for verified run identities and archive locations. Code, configurations, records, starting context, tests and final static review outputs are banked in Git; large movies and intermediate pilot maps remain verified in their external archives. The original paper worktree and its uncommitted work are preserved. Git publication will be verified separately after the commit.
