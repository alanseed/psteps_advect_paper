# Lucas–Kanade tracking for five-minute rainfall nowcasts

**Project decision, 9 December 2026.** Retain the current LK tracker, its native outlier filter and operational inverse-distance weighting (IDW). They were sufficient for five-minute rainfall nowcasts in the five Sydney cases tested. There is little evidence that further refinement of LK tracking is on the critical path for improving nowcast skill. [Evidence and archived results](#evidence-for-retaining-the-current-tracker)

## Question and scope

Does adding the previous dense advection analysis at each current Lucas–Kanade (LK) vector location to the eight Auckland predictors improve selection of LK displacements? The primary outcome is dense displacement error in current rain. The end-use outcome is the placement of rain five minutes later over the entire valid field. Compare selectors on the same synthetic storms, valid times and candidate vectors.

## Assumption about motion over five minutes

Assume that local motion generally evolves slowly enough over adjacent five-minute intervals for the previous dense analysis at the same grid location to inform selection. At each current LK origin $x_i$, sample the previous all-LK analysis at $x_i$. Hold the current analysis fixed in grid coordinates while advecting the rainfall to $t_{+1}$. The synthetic experiment measures the value of this assumption under stationary prescribed motion and evolving rainfall. Disagreement with the previous analysis is one predictor of LK error, with its weight estimated from the development storms.

The Sydney fixed-location analysis of reconstructed forward motion covered 107 storms. At five minutes the median storm-level RMS changes in the two components were 1.34 and 1.13 m/s, with substantially larger changes in some storms. Adjacent reconstructions share a radar scan. In the two-event nowcast experiment, translating the residual motion by the background flow changed mean 60-minute rainfall correlation by $-0.0125$ in July and $+0.0141$ in February. The absence of a consistent gain motivates sampling the previous field in place for this five-minute experiment. [Sydney persistence results](../../psteps_advect_eulerian_persistence/docs/forward_eulerian_results.md) and [motion-translation comparison](../../psteps_advect_motion_evolution/docs/motion_evolution_completion.md).

## Dense analysis and reference

Index consecutive five-minute fields by $-1,0,+1$ and record valid times in UTC. At $t_0$, a backward displacement $b_0(x)$ maps a destination $x$ to its departure point $x+b_0(x)$ at $t_{-1}$. Let $A$ contain every vector returned by the specified LK configuration before experimental selection. For each $i\in A$, pair its displacement $d_i$ with the synthetic backward interval displacement $d_i^\star$ at the same destination $x_i$. Establish the coordinate anchor, component signs, interval and conversion to km from the generator and tracker. Where the generator supplies a departure map, use its interval displacement. Record any unavailable truth and its effect on evaluable times.

Let $I$ be the dense interpolation procedure. Use the same grid, interpolator configuration and boundary convention throughout. Construct the reference once per valid time and the estimated analysis for each retained set $S\subseteq A$:

$$
B^\star=I\{(x_i,d_i^\star):i\in A\},\qquad B_S=I\{(x_i,d_i):i\in S\}.
$$

On the valid grid cells $M_0$ where $R_0(x)\geq1\ \mathrm{mm\,h^{-1}}$, score the two displacement components jointly:

$$
E(S)=\sqrt{\frac{1}{|M_0|}\sum_{x\in M_0}\|B_S(x)-B^\star(x)\|_2^2}.
$$

The target subset minimises $E(S)$ in km per five-minute interval. Prefer the larger subset in an exact tie and report fraction retained. The operational rule can use only information available at $t_0$. Its achieved error can be measured even when the theoretical minimum over all subsets is unknown. Use fixed scoring support for paired comparisons. Record empty masks, inadequate vector support and failed analyses explicitly, including their frequency by selector.

## Selector comparison

The Auckland logistic regression used the following eight predictors, as recorded in the local [classifier configuration](/home/alanseed/wrnz/pysteps_param/src/pysteps_param/config/classified_advection/lk_classify_v1.json).

| Motion and matching | Rain and sampling context |
| --- | --- |
| `departure_m_s` | `previous_rain_mm_h` |
| `lk_patch_quality` | `previous_texture_dbr` |
| `global_patch_advantage` | `rain_boundary_distance_km` |
| `closure_km` | `neighbour_count_25km` |

Refit the predictors for inclusion using their native units. Compare compact and full predictor sets, each with and without the magnitude of the departure from the previous all-track dense analysis sampled at $x_i$. Both displacements refer to one five-minute interval.

For the first paired test, form the previous analysis from all LK vectors in the preceding interval. This gives both selectors a common history. Record gaps and times without a previous analysis. Evaluate any later use of the selector's own previous analysis in chronological order as a separate comparison.

A proposed logistic training label is exceedance of a large individual displacement-error threshold. Choose its definition on development data. Separately tune the rejection threshold against dense RMSE. Include the all-LK analysis as a baseline. A development diagnostic can remove vectors in descending order of true individual error to show how sample retention and spatial coverage affect the dense analysis. Distinguish this truth-assisted ranking from an attainable selector.

### Stage 3 workflow for inclusion

1. Start each time with one row per successful backward LK track in $A$. Keep the measured displacement, original track ID, outlier flag and patch support. The flags document which tracks the Auckland workflow would have excluded.
2. Calculate the eight predictors on these rows using the Auckland measurement routines. Record unavailable measurements and their reasons. For the proposed neighbour count, use all other successful origins within 25 km, fixed before selection. As an implementation check, reproduce the Auckland features on its original population first, then quantify how the full candidate population changes the neighbour counts. Resolve missing predictors using a common development-fitted rule for both models and report retention and errors for tracks with incomplete evidence.
3. Fit four logistic risk rankings on identical successful tracks. Compact uses LK patch correlation and forward–backward closure. Compact + time adds local temporal departure. Full uses the eight Auckland predictors and full + time adds temporal departure. An observation is labelled high error when its Euclidean displacement error exceeds 1.5 km per five minutes (5 m/s). Impute each unavailable predictor with its training median, standardise on the fitting partition, and use L2 logistic regression with $C=1$.
4. Use all 32 seeded blocks in each of the three development environments. Select one evolving member per block before reading scores, at $\beta=2.7$, rotating slow, median and fast evolution by block number and alternating the two amplitudes every three blocks. This samples six combinations and preserves the seeded block as the pairing unit. Leave one entire development storm out in turn. In the other storms fit on blocks 0–23 and choose the per-field rejection fraction on blocks 24–31. Test on all blocks in the omitted storm. Freeze a final rule for transfer using the same fitting/tuning block partitions across all three development storms.
5. Test rejection fractions 0, 0.05, 0.10, 0.20, 0.35 and 0.50. Remove the floor of that fraction times the number of tracks, highest estimated risk first, breaking equal-risk ties by original order. Choose minimum equal-storm mean dense RMSE, retaining more in an exact tie. Compare with all tracks and the native LK outlier filter. Also report whole-field CSI at 1 and 5, retention and RMSE on wet cells more than 10 km from any original track.
6. Favour the smaller model in this prespecified order: compact, compact + time, full, full + time. Promote a challenger only if it reduces the incumbent's equal-storm mean cross-validated RMSE by at least 5% and improves on each of the three development storms. Report paired uncertainty by resampling blocks within storm. The 5% margin is a practical requirement. Three development storms give limited precision for population-level inference. Keep the transfer storms sealed.

## Five-minute rainfall verification

Hold $B_S$ stationary and use backward semi-Lagrangian advection of $R_0$ for one interval. Compare the resulting forecast with the synthetic $R_{+1}$ on the **entire common valid verification grid**, including locations dry at $t_0$. Fix boundary support across forecasts and report excluded area. Missing and out-of-domain values are unavailable observations or forecasts.

For threshold $q$, a rain event is a rate $\geq q$ at $t_{+1}$. Count hits $H$, misses $M$ and false alarms $F$, and compute $\mathrm{CSI}=H/(H+M+F)$. Retain the counts and flag an empty union as undefined. The primary threshold is $1\ \mathrm{mm\,h^{-1}}$. Stage 1 established $5\ \mathrm{mm\,h^{-1}}$ as the secondary threshold. Compare with Eulerian persistence, the all-LK forecast and the forecast using $B^\star$, with identical valid support. The reference-field forecast measures the end-use performance of the defined reference under stationary advection and rainfall evolution.

## Stages and decisions

| Stage | Work | Evidence or decision to record |
| --- | --- | --- |
| 1. Inventory | Identify synthetic sequences with consecutive rainfall fields, interval truth, full LK output and sufficient history for the temporal feature. Locate the exact Auckland extractor and dense interpolation configuration. | Input paths and versions, cadence, storms and members, coverage and gaps, usable rain thresholds. Group members from each storm together for development or held-out evaluation. |
| 2. Construction checks | Build one reference, all-LK analysis and five-minute forecast. Check a known translation and run the full-set true-displacement identity through the analysis and scoring code. | Departure direction and anchors, km conversion, zero reference RMSE for exact inputs, valid masks and CSI counts. Agree handling of inadequate support and absent history. |
| 3. Development | Evaluate the four prespecified predictor sets, examine dense RMSE versus retention, and select the operating rule. | Training label, temporal predictor and sampling convention, fitted models, threshold, storm weighting, higher CSI threshold and paired uncertainty method. Freeze these before held-out evaluation. |
| 4. Held-out evaluation | Compare the accepted three-predictor rule, ordinary LK outlier filtering and all successful LK tracks without filtering on the same transfer cases. Report paired differences against ordinary filtering as the primary comparison. | Dense RMSE, retained counts and fractions, failed analyses, whole-field CSI and contingency counts, uncertainty and any dependence on rainfall evolution. |
| 5. Interpretation | Relate changes in displacement accuracy to changes in rainfall placement. Inspect cases where the two outcomes disagree. | Supported conclusions, limitations, figures and tables, and any separately identified follow-up. |

## Results and decision record

| Stage | Status | Result or evidence |
| --- | --- | --- |
| Setup | Complete | Experiment worktree created from paper repository revision `a353572d80e2e45ca8278a51f3d6955961382b6f`. Agreed objectives and proposed implementation choices recorded here. |
| 1 | Complete | Sydney archive inventory and development threshold check below. |
| 2 | Complete for one development member | Four-frame replay, translation, reference identity and five-minute verification below. |
| 3 | Complete | Four prespecified predictor sets evaluated by omitted development storm. Three-predictor rule frozen below. |
| 4 | Complete | All 96 transfer cases scored with the frozen rule and both baselines. Results below. |
| 5 | Banked | Primary conclusion, evolution-group interpretation and proposed port scope recorded below. |

Append a dated entry after each stage. Give the UTC date, input inventory and code/configuration revisions, run identifier, artifact paths, cases attempted and scored, measured results, exclusions and the decision for the following stage. Keep development and held-out estimates identifiable. For final comparisons, retain per-storm counts and paired differences alongside the aggregate estimates.

### 2026-12-08 UTC · Stage 1 · Sydney archive inventory

The source is the corrected Sydney rainfall-observation archive, `runs/paper/rainfall_observation/corrected_main_v1` under `~/data/alan/psteps_advect_data`. All 17,280 pair payload and sidecar **names** matched the 192 block manifests. These contain 1,728 E2 transport pairs and 6,912 E5 pairs. The inventory checked names across the bank and the payload checksum for the construction member. The [measured inventory](lk_selection_checks.json) includes the archive manifest hash, source storm IDs and UTC parameter times.

Six Sydney storms supply one fixed rainfall environment each. Each environment has 32 seeded blocks. Retain the source split, with environments 0, 2 and 4 for development and 1, 3 and 5 for transfer. Members, motion settings, evolution rates and transport/evolving pairs within an environment share its source storm. The three transfer environments permit a paired transfer check with limited storm-level replication.

Each archived E5 observation pair covers updates 12 and 13 on a 250 by 250 grid with 1 km cells and a 300 s interval. It contains decoded rainfall, backward tracks and outlier flags, and the destination-to-source displacement map. The block record holds generation seeds and intermediate field hashes. Previous images for the temporal feature require replay. Pair files for different conditions cannot be concatenated into a time series. E2 provides a single transport step. E5 supplies the AR rainfall evolution and uses fixed prescribed motion within each sequence. This tests the temporal feature under stationary true motion. It cannot establish how that feature responds to a changing true motion field.

Threshold availability was measured on all 96 development blocks for one fixed E5 condition ($\beta=2.7$, amplitude 0.75, median evolution rate). Counts refer to pixels available at both ends of the archived interval. A changed pixel crossed the threshold in either direction, including changes due to rainfall evolution.

| Development environment | Pairs | Verifying pixels at or above $5\ \mathrm{mm\,h^{-1}}$ | Pixels crossing $5\ \mathrm{mm\,h^{-1}}$ |
| --- | ---: | ---: | ---: |
| 0 | 32 | 15,605 | 4,091 |
| 2 | 32 | 14,372 | 4,850 |
| 4 | 32 | 52,626 | 16,943 |

Every sampled pair contained a change at both thresholds. Adopt $5\ \mathrm{mm\,h^{-1}}$ as a secondary whole-field CSI threshold alongside the primary $1\ \mathrm{mm\,h^{-1}}$. These counts establish coverage in the sampled development condition. The transfer outcomes were left for Stage 4.

### 2026-12-08 UTC · Stage 2 · Construction checks

The development case was `e0_m000_b2.7_a0.75_median_evolving`. All 13 generated internal field hashes matched. The decoded rainfall at updates 12 and 13 reproduced the archived observations under their respective archive masks. For this experiment, apply the generator's geometric inflow availability at each of updates 10, 11, 12 and 13, treated as $t_{-2},t_{-1},t_0,t_{+1}$. Each frame had 61,823 available pixels. Time here is relative to the simulation. The UTC source time identifies the observed parameter field.

Track from the later image towards the earlier image. Use every successful Sydney LK track, including local outlier flags. Interpolate with the paper's archived Matérn ordinary kriging settings (smoothness 0.23, scale 120 km, nugget-to-sill ratio 0.7722155). Bilinearly sample the unfiltered backward displacement at each current track origin. The generator's lag-one departure coordinates agreed with grid coordinates plus the saved map to $10^{-10}$ pixels. One pixel corresponds to 1 km displacement or $1000/300\ \mathrm{m\,s^{-1}}$. For the forecast, sample the current rain rate bilinearly at grid coordinates plus the analysed backward displacement, once. Out-of-domain departures remain missing.

| Construction check | Measured result |
| --- | --- |
| Known translation | Expected $(-3,+2)$ pixels. Median of 238 LK tracks was $(-2.99999,+2.00007)$. Transport with the known displacement recovered the independently shifted rainfall to $10^{-13}\ \mathrm{mm\,h^{-1}}$ and CSI was 1 on 15,750 valid cells. |
| Full candidate population | 74 current tracks, including three flagged outliers. All 74 had valid synthetic displacement truth. |
| Previous analysis | 87 previous tracks. Both components of the interpolated previous analysis were available at all 74 current origins. Median temporal departure was 0.194 km per interval. |
| Dense reference identity | Substituting true displacements at all 74 locations gave exactly 0 km vector RMSE. |
| All-LK analysis | Vector RMSE was 1.100 km per interval over 2,773 currently raining pixels. |

Whole-field forecast verification used the same 60,611 of 62,500 cells for all three forecasts, including initially dry cells. The 1,889 excluded cells lacked support for at least one input or forecast. Values below are single-case construction results.

| Forecast | Hits / misses / false alarms at 1 | CSI at 1 | Hits / misses / false alarms at 5 | CSI at 5 |
| --- | --- | ---: | --- | ---: |
| Eulerian persistence | 1,939 / 668 / 770 | 0.574 | 416 / 70 / 80 | 0.735 |
| All-LK dense analysis | 1,896 / 711 / 521 | 0.606 | 433 / 53 / 61 | 0.792 |
| Reference dense analysis | 2,003 / 604 / 373 | 0.672 | 438 / 48 / 53 | 0.813 |

**Implications for Stage 3.** The production Auckland feature extractor in `pysteps_param.advection.classified.ClassifiedAdvection.diagnostics` applies the sparse outlier and missing-window filters before assembling the feature matrix. With the later rain image passed first to establish the backward tracking direction, it returned 57 matching origins from the 74 current tracks. Three predictor columns had 54 finite values among those 57. Preserve the 74-row candidate population when adapting the features. Validate common rows against production, retain missing-feature reasons, and document the neighbourhood population used to calculate neighbour count. In backward order, the legacy “previous rain” and “previous texture” names refer to the first tracking image at $t_0$. The new temporal predictor comes from the separate $t_{-1}$ analysis.

For evaluation, flag intervals without a previous analysis and report their frequency separately from the paired temporal comparison. A missing truth value at any full-set origin makes that time ineligible for the specified full-set reference. An empty retained set gives an unavailable analysis. A single retained vector gives the native constant-field estimate and should be counted separately. Establish common spatial support across the frozen methods and report excluded area and failed times. Record the limited motion variability before interpreting the temporal predictor.

The [executable check](../scripts/check_lk_selection_stages.py) uses the corrected observation worktree and the archive's hash-checked E5 generator. Reproduce it from this experiment worktree with the following command. The [JSON record](lk_selection_checks.json) contains full-precision results and source identities.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
PYTHONPATH=/home/alanseed/alan/psteps_advect_observation/src \
~/miniconda3/envs/bom_cases/bin/python scripts/check_lk_selection_stages.py /tmp/lk_selection_checks.json
```

### 2026-12-08 UTC · Stage 3 · Predictor evaluation and frozen choice

**Select patch correlation, closure distance and local temporal departure.** All 96 prespecified Sydney development members were eligible, with 11,053 successful backward tracks. Each omitted-storm result uses coefficients, imputation statistics and a rejection fraction learned on the other two storms. Each field has equal weight within its storm. CSI pools contingency counts within storm and then averages storm scores equally. The full [evaluation record](lk_selection_stage3.json) includes fold assignments by environment and block, fitted parameters, tuning curves, per-field counts, checkpoint identities and the final rule.

| Inclusion rule | Wet-area dense RMSE (km) | Retained (%) | Sparse wet-area RMSE (km) | CSI at 1 | CSI at 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| All tracks | 0.709 | 100.0 | 0.949 | 0.6467 | 0.7728 |
| Ordinary LK outlier filter | 0.517 | 96.3 | 0.561 | 0.6512 | 0.7736 |
| Patch correlation and closure | 0.699 | 65.4 | 0.880 | 0.6393 | 0.7702 |
| Patch correlation, closure and temporal departure | 0.358 | 83.7 | 0.351 | 0.6546 | 0.7738 |
| Eight Auckland predictors | 0.353 | 90.4 | 0.341 | 0.6568 | 0.7741 |
| Eight Auckland predictors and temporal departure | 0.352 | 90.4 | 0.341 | 0.6569 | 0.7741 |

Sparse wet-area scores use wet cells more than 10 km from the nearest original track. Each case contributed between 53 and 365 such cells. CSI used 59,190 to 61,521 common valid cells per field for every selector, persistence and the reference-field forecast. Retention is averaged by field. The three-predictor rule retained 9,451 of 11,053 tracks when pooled across fields.

| Omitted Sydney environment | Two predictors | Three predictors | Eight predictors | Nine predictors |
| --- | ---: | ---: | ---: | ---: |
| 0 | 0.825 | 0.375 | 0.395 | 0.394 |
| 2 | 0.476 | 0.307 | 0.289 | 0.289 |
| 4 | 0.797 | 0.391 | 0.375 | 0.374 |

Entries are mean dense vector RMSE in km. Adding temporal departure to the two direct tracking measures reduced equal-storm RMSE by 48.8%, a paired gain of 0.341 km (95% within-storm block bootstrap interval 0.225 to 0.480 km). Adding the six remaining Auckland predictors to the three-predictor model gained 1.5%, or 0.005 km (interval −0.027 to 0.029 km), with higher error in environment 0. The eight-predictor model likewise gained 1.4% on average and had higher error in environment 0. Neither full model met the prespecified 5% gain and all-storm improvement requirements. The intervals condition on these three fixed environments and the fitted fold rules. Rainfall CSI differences are small, particularly at the higher rain threshold.

**Feature coverage.** All successful tracks entered the comparison. On block 0 in each development storm, the adapted measurements agreed with the production extractor on its own population (62, 38 and 89 rows). The experiment then counted neighbours over all successful tracks. In total 1,006 tracks lacked one or more of the nine predictors. LK patch correlation, global patch advantage, reverse closure and endpoint rain-boundary distance had 737, 805, 758 and 26 missing values, respectively. Patch scores require paired rainfall support and variation, closure requires successful reverse tracking, and boundary distance requires valid endpoint evidence. The checkpoints retain the per-track missing values. Specific patch-failure causes within the unavailable correlations were not recorded separately. All tracks had a previous local displacement. The three-predictor model retained 517 of the 1,006 partially observed tracks under the fold rules.

**Frozen transfer rule.** The final fit uses the first 24 blocks from each development storm and the final eight from each for tuning. For each field rank tracks by the three-predictor fitted risk and omit the highest-risk $\lfloor 0.20|A|\rfloor$ tracks. Retain their original order to break ties. The fraction is fixed even on times when the overall risk level changes. The 83.7% retained in the table comes from fold-specific fractions of 0.20, 0.20 and 0.10. Exact imputation, scaling and coefficients are in `final.compact_time` in the evaluation record. The previous analysis uses all tracks at the previous time. Transfer evaluation remains pending.

**Reproduction and checks.** The source archive and native LK, rainfall and interpolation code are those used for Stage 2. From this worktree, run the commands below using the Stage 2 environment. Bulk checkpoints are under `~/data/alan/psteps_advect_data/runs/paper/lk_selection_stage3_v1`. The committed report records the payload hashes. The readback check verified all 96 feature checkpoints, per-model retention counts and six aggregate score rows. It also independently solved the augmented ordinary-kriging equations for the selected field in one member per development storm and recovered wet-area RMSE to within $10^{-10}$ km.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=/home/alanseed/alan/psteps_advect_observation/src
PYTHON=~/miniconda3/envs/bom_cases/bin/python
$PYTHON scripts/lk_selection_features.py --workers 8
$PYTHON scripts/evaluate_lk_selection.py /tmp/lk_selection_stage3.json --workers 8
$PYTHON scripts/verify_lk_selection.py
```

### 2026-12-08 UTC · Accepted predictor set

The experiment owner accepted **LK patch correlation, forward–backward closure distance and local temporal departure** as the optimal predictor set among the four evaluated under the prespecified Stage 3 criterion. The three-predictor rule achieved a mean dense displacement RMSE of 0.358 km per five minutes on the omitted development storms. Adding six predictors reduced RMSE by only 1.5% and increased error in one storm.

Use the [frozen Sydney inclusion rule v1](../configs/experiments/lk_inclusion_sydney_v1.json) for Stage 4. It fixes the predictor order, temporal reference, imputation and scaling constants, logistic coefficients, and 20% rejection fraction. Its SHA-256 is `81ec5b24d3303960e78e9611d6ab420f8e1831f9c62c1ae3d969a64f407e518b`. Transfer evaluation will apply this version directly.

### 2026-12-08 UTC · Stage 4 comparison agreed

Evaluate three sets of observations at each transfer valid time. The accepted rule ranks all successful backward LK tracks and excludes the highest-risk 20%, rounded down. Ordinary filtering retains the tracks that pass the native LK outlier filter. No filtering retains every successful track, including those flagged as outliers. Interpolate all three sets with the same kriging configuration and score them against the same reference and on common verification support. The primary paired gain is ordinary-filter RMSE minus accepted-rule RMSE, so a positive value favours the accepted rule.

### 2026-12-08 UTC · Stage 4 · Held-out Sydney transfer results

All 96 planned evolving members scored, with 32 blocks in each of environments 1, 3 and 5. All cases had previous analyses, a nonempty wet mask, full-set synthetic truth and three available analyses. The accepted rule from revision `9522212` retained 8,199 of 10,203 tracks. Ordinary filtering retained 9,793. Training medians supplied missing predictors where needed (956 tracks with at least one missing predictor). This evaluation used the Stage 3 block-to-condition assignment and applied the frozen coefficients and rejection fraction directly.

| Inclusion method | Dense RMSE in current rain (km) | Retained (%) | RMSE in sparsely sampled current rain (km) | Whole-field CSI at 1 | Whole-field CSI at 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Accepted three-predictor rule | 0.352 | 80.4 | 0.368 | 0.5969 | 0.7659 |
| Ordinary LK outlier filtering | 0.602 | 95.8 | 0.678 | 0.5925 | 0.7640 |
| All successful LK tracks | 0.850 | 100.0 | 1.105 | 0.5863 | 0.7618 |

Retention and dense RMSE are averaged by field within each storm, then equally across storms. The sparse-area diagnostic uses wet cells more than 10 km from any original track. Five-minute CSI pools contingency counts within each storm before averaging storm scores. Between 57,777 and 61,608 of 62,500 cells per field were common to verification and all forecasts, including persistence and the reference-field forecast. Those two forecast benchmarks gave CSI of 0.5295 and 0.6131 at 1 mm/h, and 0.6906 and 0.7735 at 5 mm/h, respectively.

| Transfer environment | Accepted RMSE (km) | Ordinary RMSE (km) | Unfiltered RMSE (km) | Ordinary minus accepted (km) |
| --- | ---: | ---: | ---: | ---: |
| 1 · November | 0.405 | 0.829 | 1.261 | 0.424 |
| 3 · December | 0.328 | 0.366 | 0.565 | 0.038 |
| 5 · May | 0.324 | 0.612 | 0.723 | 0.288 |

The accepted rule reduced mean wet-area displacement RMSE by 0.250 km per five minutes (41.5%) against ordinary filtering. Its gains averaged 0.033, 0.190 and 0.554 km in the slow, median and fast rainfall-evolution groups. Prescribed motion was stationary within each sequence. Gains in whole-field CSI against ordinary filtering were 0.00441 at 1 mm/h and 0.00192 at 5 mm/h. Environment 1 supplied most of the CSI improvement. At 1 mm/h environment 3 had a small decrease of 0.00089.

Paired 95% percentile intervals from 10,000 block resamples within each fixed transfer environment were 0.133 to 0.393 km for the primary RMSE gain, 0.00138 to 0.00773 for CSI gain at 1 mm/h, and 0.00014 to 0.00412 at 5 mm/h. These describe member variability conditional on the three storm environments.

The [full transfer record](lk_selection_stage4.json) includes case identities, support, exclusions, retained counts, contingency tables, paired intervals and source hashes. The [runner](../scripts/run_lk_selection_transfer.py) uses the same environment variables and interpreter as Stage 3. Bulk checkpoints and copied source are under `~/data/alan/psteps_advect_data/runs/paper/lk_selection_stage4_v1`. The [readback check](../scripts/verify_lk_selection_transfer.py) verifies all checkpoint payload hashes and retention counts, recomputes the equal-environment scores, and independently solves for all three dense analyses plus the reference in one case per environment. It also checks forecast contingency counts for those cases.

### Banked conclusion and scope of a tracking-utility port

The criterion for this analysis is dense backward displacement RMSE over valid cells with current rain of at least $1\ \mathrm{mm\,h^{-1}}$. The frozen three-predictor rule reduced that RMSE from 0.602 to 0.352 km per five minutes against ordinary filtering, with a positive mean gain in each of the three held-out Sydney environments.

| Prescribed rainfall evolution | Blocks per environment | Mean RMSE gain (km) | Fields improved over ordinary filtering |
| --- | ---: | ---: | ---: |
| Slow | 11 | 0.033 | 11/33 |
| Median | 11 | 0.190 | 22/33 |
| Fast | 10 | 0.554 | 25/30 |

The fast group showed the largest mean benefit in each environment (0.727, 0.185 and 0.750 km in environments 1, 3 and 5). In the slow group the median field-level gain was negative in each environment despite a small positive overall mean. This makes rapidly evolving rainfall a priority for operational evaluation. Each rate used a separate set of seeded blocks. Motion was stationary within each sequence. These results describe performance by rainfall-evolution group, with limited evidence for a benefit on a typical slowly evolving field.

Whole-field CSI remains a secondary end-use diagnostic. Its numerator and denominator both change with the rain threshold. For example, in environment 1 the accepted forecasts had 52,037 hits out of 101,512 pixels in the forecast–observation union at 1 mm/h, and 22,617 out of 30,612 at 5 mm/h. The higher overlap fraction at 5 mm/h is compatible with the nested exceedance areas. The small paired CSI gains and three source environments limit claims about operational rainfall forecast skill.

**Proposed port.** Add an opt-in inclusion method in the tracking utilities. Take raw successful backward LK tracks, measure patch correlation and reverse closure with the existing tracking routines, and sample the previous all-track backward dense analysis at each current origin. Apply the frozen preprocessing and ranking, expose the retained mask, and pass the original retained displacements to the existing Matérn ordinary kriging routine. Carry the all-track analysis forward as explicit state alongside the selected analysis. At start-up or after a gap, ordinary filtering with a recorded fallback reason is a proposed operational policy requiring separate verification. First check parity against banked transfer cases for predictor values, retained track IDs, physical units and dense fields. Real radar replay would then test behaviour in operations.

### Port to the tracking utilities

The opt-in Python API `pysteps_param.advection.track_backward_lk` is implemented on local branch `feature/sydney-lk-inclusion`, revision `fd45555b8e9796aa11ef396865f557b8c5da2dd8`. Supply chronological rain grids, UTC valid times, square pixel size and the preceding all-track history. The result contains the selected backward displacement in km per interval, the next all-track history, aligned diagnostics and retained track mask. Start-up and discontinuous history use ordinary LK filtering with a recorded reason. See the [tracking guide](/home/alanseed/wrnz/pysteps_param-lk-inclusion/docs/guides/backward-lk-inclusion.md).

The source checkout passed 23 focused tests. The packaged wheel reproduced all 96 held-out analyses from three consecutive rain grids per case. Track origins, measured displacements and retained IDs matched (10,203 candidates, 8,199 retained). All three predictor columns, the all-track and selected dense grids, and the accepted-rule wet-area RMSE agreed with the banked calculation to absolute tolerance $10^{-10}$; ranking probabilities agreed to $10^{-12}$. The rule resource matched the SHA-256 recorded at acceptance.

The replay inputs, extraction and verification scripts, wheel, build log and verification output are archived under `~/data/alan/psteps_advect_data/runs/paper/lk_selection_port_v1`. Wheel SHA-256 is `183e978847c33e4974b90c9cc72149bba7fb707f85a4bb12ffb7585ed557091a`. The next study is paired nowcast-skill verification on observed significant-weather cases, stratified by low, median and fast $\chi_{30}$ terciles. Design and execution of that study remain pending.

### Bounded synthetic wake update · 2026-12-09 UTC

The [36-sequence update experiment](lk_wake_update.md) found that retaining local motion in the wake improved native-truth accuracy, particularly where nearby tracks disappeared. On the agreed full-location reference, recursive Matérn updating increased wet-area dense RMSE from 0.368 to 0.394 km per interval. The direct selected-track method remains the baseline for operational evaluation.

### 2026-12-09 UTC · Decision for the observed Sydney evaluation

Close the wake experiment and carry the ported direct analysis forward. At each issue time, krige the displacements of the currently retained tracks. Keep the preceding all-track analysis for the frozen temporal-departure predictor. The synthetic comparison gave insufficient benefit on the agreed reference to justify carrying a recursive displacement analysis into the observed replay.

The question for the replay is whether the gain in dense-field accuracy under rapid synthetic rainfall evolution translates into a gain in five-minute rainfall nowcast skill on observed significant-weather cases. Pair the frozen three-predictor analysis with ordinary LK filtering at identical issue times, using the same interpolation, backward transport and verifying radar grid. Report whole-field CSI at $1\ \mathrm{mm\,h^{-1}}$ on common valid support. Retain the contingency counts, event contributions and the number of paired forecasts per stratum so the stability of the score can be assessed. CSI at $5\ \mathrm{mm\,h^{-1}}$ is supplementary where exceedance support permits. Report start-up and gap fallbacks explicitly.

The [agreed Sydney challenge panel](sydney_2025_severe_weather_candidates.md) has the following coverage in the archived characterisation table (`syd_2025_characterisation_v1/per_time.csv`). These counts describe source pairs. Forecast eligibility also requires contiguous analysis history and a valid verifying observation.

| 2025 case | Source pairs with vectors | Unavailable pairs |
| --- | ---: | ---: |
| 10 February | 208 | 1 |
| 29 April | 271 | 0 |
| 1–3 July | 809 | 1 |
| 10–11 September | 525 | 0 |
| 12 December | 234 | 0 |

**Proposed stratification.** Estimate $\chi_{30}=\Delta t/\tau_{30}$ at each issue time from preceding and current radar observations using one common motion reference for both methods. The Sydney event archive stores Lagrangian cascade lag correlations and their wavelengths. Check their physical scales, usable lag estimates and coverage before choosing how to estimate $\tau_{30}$ at 30 km. Freeze the estimator and the two empirical tercile boundaries on eligible Sydney archive times outside the challenge panel before scoring. Apply those boundaries unchanged to the five cases. Report undefined estimates and show results by storm within each tercile. The [synthetic settings](lk_inverse_structure_calibration.md) represent prescribed evolution conditions. The [Sydney characterisation](event_characterisation_findings.md) has yet to establish observed terciles.

### 2026-12-09 · Observed Sydney evolution at each issue time

The replay design uses deterministic advection of the observed rain rate for one five-minute step, with paired CSI at $1$ and $5\ \mathrm{mm\,h^{-1}}$. Both forecasts receive the same issue-time evolution index from the archived tracking algorithm. Tracking error can contribute to measured Lagrangian decorrelation, so the strata describe evolution relative to that common motion reference.

The complete run `syd_2025_archive_v2` stores seven measured cascade lag pairs and central wavelengths in `BOM.params`. Its motion reference is `dense_lucaskanade_1000_v1` (IDW). The three radar grids used end at the parameter valid time. The experiment database `BOM_advection` contains the corresponding frozen pair inventory and per-field rainfall statistics. All 23,134 (storm, UTC time) keys matched its `syd_2025_fixed_lk_v1` pair inventory exactly across 107 storms.

For each time, use the native one-sided AR(2) autocorrelation sum including lag zero to obtain timescales in minutes from the measured lag pairs at 21.093732 and 42.044772 km. Interpolate log timescale linearly in log wavelength to 30 km, then set $\chi_{30}=5\,/\,\tau_{30}$ with $\tau_{30}$ in minutes. Require finite positive times at both levels. The [extraction script](../scripts/calculate_observed_chi30.py) uses read-only queries. The [per-time CSV](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_chi30_v1/per_time.csv) retains both lag pairs, both timescales, parameter ID, case, estimate and exclusion reason. The [summary](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_chi30_v1/summary.json) records coverage and hashes. A separate CSV readback recovered both scale times and the index over all rows using the AR(2) zero-frequency spectral density.

There are 22,250 defined indices. The other 884 comprise 840 undefined bracketing AR(2) estimates, 22 missing motions and 22 missing or partial cascade histories. The five challenge storms contribute 2,011 defined indices from 2,049 event times. The remaining 102 storms contribute 20,239 from 21,085 times. Freeze tercile boundaries after applying the agreed issue-time eligibility rules outside the challenge panel. A defined index alone does not establish eligibility for a paired forecast.

### 2026-12-09 · Paired observed five-minute replay

Each catalogue issue time $t$ required Sydney 1-km QPE with observed support at $t-10$, $t-5$, $t$ and $t+5$ minutes, with the actual source UTC times matching those slots. Radar just outside a storm window was allowed to supply history or verification. The previous backward pair required at least one successful track, and the current pair required at least one ordinarily retained track. Availability of an evolution estimate determined eligibility for a tercile score only. The [issue inventory](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/issue_inventory.csv) lists the four source filenames, UTC issue and verification times, track counts and eligibility reasons. The [source catalogue snapshot](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/radar_sources.csv) includes actual source UTC times and payload identifiers.

Before generating the forecasts, the 20,194 eligible issue times with defined $\chi_{30}$ in the 102 non-panel storms gave empirical one-third and two-thirds quantiles of 0.0958602860 and 0.1607083071. Each issue time received equal weight for these quantiles. Equality with a boundary belongs to the lower stratum. [Frozen boundaries and inventory hash](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/freeze.json).

Of 2,049 panel times, 2,039 met the forecast criteria. Six February issues were excluded, two at start-up with missing history inputs and four affected by one off-cadence scan. Two July issues lacked history inputs at start-up. The last April and September issues lacked verifying scans. These exclusions keep ordinary-filter start-up or gap fallbacks out of the selector comparison. At 34 included times the common evolution index was undefined. Their forecasts contribute to the overall case scores and a separate undefined group.

Both methods use the same current backward tracks, fixed Matérn ordinary kriging, and bilinear transport of the issue-time rain rates. The selector uses the preceding all-track analysis. The baseline uses the native ordinary outlier mask. Out-of-domain and missing rainfall samples are invalid. For each pair, threshold exceedances use the intersection of finite pixels in both forecasts and the verifying radar grid. Within each storm and stratum, CSI equals pooled hits divided by pooled hits, misses and false alarms combined. The five-storm summary averages those within-storm CSIs equally, following the synthetic comparison. The supplementary pixel-pooled summary gives more weight to storms with larger forecast–observation exceedance unions.

| Evolution group | Paired forecasts | Ordinary CSI at 1 | Selected CSI at 1 | Ordinary CSI at 5 | Selected CSI at 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 2,039 | 0.85555 | 0.85360 | 0.72733 | 0.72572 |
| Slow | 313 | 0.82501 | 0.82315 | 0.70996 | 0.70853 |
| Middle | 687 | 0.86088 | 0.85900 | 0.73523 | 0.73356 |
| Fast | 1,005 | 0.85277 | 0.85074 | 0.71599 | 0.71432 |
| Undefined | 34 | 0.78066 | 0.77718 | 0.63152 | 0.63021 |

The frozen selector gave slightly lower five-minute CSI in each of the five storms at both thresholds, including within each storm's fast stratum. The synthetic displacement-error gain under rapid evolution did not translate into a rainfall CSI gain in this challenge panel. Ordinary filtering retained 483,957 of 490,850 current tracks, and the selector retained 393,498. Common valid support ranged from 59,384 to 62,151 of 62,500 cells per issue. Across all times at 1 mm/h, selection lost 40,706 hits and added 30,512 false alarms. Pooled CSI also decreased, by 0.00185 at 1 mm/h and 0.00149 at 5 mm/h.

The [per-issue counts](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/per_issue_counts.csv) list every scored issue. The [case, stratum and pooled scores](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/scores.csv) retain denominators, and the [equal-storm summary](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/equal_storm_scores.csv) gives the comparison above. The [independent readback](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1/verification.log) checked the frozen terciles, every aggregate, and five individual issue times using fresh tracker calls, explicit bilinear weights and independently tabulated contingency counts. Reproduce with the banked wheel on PYTHONPATH in the bom_cases environment, single-thread BLAS and OpenMP, running the [replay](../scripts/replay_sydney_selection.py) with stages `freeze` and `score`, followed by the [verification script](../scripts/verify_sydney_selection_replay.py).

## Evidence for retaining the current tracker

**Would more LK estimates help?** Adding detections increased sampling density, but the gain in synthetic dense-field accuracy was small and depended on the interpolator. With the Matérn fits to observed Sydney displacement components, mean fixed-grid vector RMSE rounded to $0.591$ m/s for both the original and expanded detections. A plausible explanation is that tracks in raining areas already sample much of the motion that LK resolves. A Gaussian response with $\sigma = 8$ km described the effective smoothing in the synthetic tests. That scale helps explain the limited return from denser sampling, although the experiments do not establish it as the cause. [Detector-density and kriging comparison](../../psteps_advect_observation/docs/lk_detection_kriging_reanalysis.md) · [Effective spatial response](e2_main_findings.md)

**Would better track selection help?** Across three held-out synthetic environments, the frozen selector reduced wet-area dense displacement RMSE from $0.602$ to $0.352$ km per five minutes. In the observed replay, the native outlier filter gave higher CSI in each of the five storms at both thresholds. Giving each storm equal weight, switching to the selector changed CSI by $-0.00195$ at $1$ mm/h and $-0.00161$ at $5$ mm/h. Individual issues did benefit, but in all six combinations of threshold and defined evolution group the fifth-percentile loss exceeded the 95th-percentile gain in magnitude. The median paired change was negative even in the high-evolution group. These distributions give each issue equal weight. [Issue-time CSI distributions](../figs/sydney_replay_csi_distributions.png) · [Paired CSI differences](../figs/sydney_replay_paired_difference_distributions.png) · [Quantiles](../results/tables/sydney_replay_csi_quantiles.csv)

**Did Matérn kriging earn its additional complexity?** The interpolation replay kept the native outlier filter and scored all three forecasts on common valid pixels across the same 2,039 issues. The first two methods used identical retained tracks, isolating interpolation. The third reproduced the operational eight-pixel declustering step. The table gives CSI from pooled contingency counts within each storm, averaged equally across the five storms.

| Dense displacement calculation | Five-minute CSI at 1 mm/h | Five-minute CSI at 5 mm/h |
|---|---:|---:|
| Archived Matérn ordinary kriging | 0.85553 | 0.72732 |
| IDW on identical retained tracks | 0.85669 | 0.72918 |
| Operational IDW with declustering | 0.85660 | 0.72906 |

Both IDW methods scored slightly higher than Matérn in every storm at both thresholds. On identical tracks, IDW gained $0.00115$ and $0.00186$ CSI at the two thresholds. Declustering changed those IDW scores by less than $0.00013$. The IDW advantage also held in the slow, middle and fast evolution groups when averaged across storms. This replay tested the archived fixed Matérn specification. The separate component-wise variogram fits were evaluated only for synthetic reconstruction. [Case and stratum scores](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_interpolation_v1/scores.csv) · [Equal-storm scores](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_interpolation_v1/equal_storm_scores.csv) · [Per-issue counts](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_interpolation_v1/per_issue_counts.csv) · [Reproduction instructions](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_interpolation_v1/README.md) · [Independent verification](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_interpolation_v1/verification.log)

### 2026-12-10 · Longer-lead Sydney replay and tracker decision

The longer leads tested whether subpixel differences in five-minute displacement could accumulate enough to improve rainfall nowcasts. We compared native pySTEPS dense LK (ordinary filtering, declustering and IDW) with the frozen three-predictor selector and Matérn ordinary kriging. Of the original 2,039 eligible issues, 2,033 had exact verifying scans at all three leads. Each forecast followed its issue-time displacement field in five-minute steps and sampled the original rain field once per lead. At each lead we scored both forecasts on common valid pixels, pooled contingency counts within each storm and averaged the five storm CSIs equally.

| Lead (min) | Mean separation (km) | Native CSI at 1 mm/h | Candidate CSI at 1 mm/h | Native CSI at 5 mm/h | Candidate CSI at 5 mm/h |
|---:|---:|---:|---:|---:|---:|
| 5 | 0.39 | 0.8567 | 0.8537 | 0.7291 | 0.7258 |
| 15 | 1.14 | 0.7274 | 0.7205 | 0.5470 | 0.5413 |
| 30 | 2.22 | 0.6138 | 0.6069 | 0.4139 | 0.4096 |

Separation measures the distance between the locations from which the two forecasts sampled the issue-time rainfall, averaged over common valid cells where either forecast reached $1$ mm/h and then equally across storms. By 15 minutes the forecasts sampled locations more than one grid cell apart on average. At $1$ mm/h the candidate’s CSI deficit grew from $0.0030$ at five minutes to $0.0069$ at 15 minutes and remained $0.0069$ at 30 minutes. [Equal-storm scores](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_lead_v1/equal_storm_scores.csv) · [Per-storm and evolution-stratum scores](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_lead_v1/storm_scores.csv)

**Decision.** Retain native pySTEPS dense LK. The selector improved dense displacement accuracy in the synthetic experiments, but the complete candidate gave lower rainfall CSI in each of the five observed storms at both thresholds and all three leads. The observed skill comparison provides no gain to justify the additional complexity of three-predictor selection and kriging. [Replay protocol and reproduction instructions](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_lead_v1/README.md) · [Independent verification](/home/alanseed/data/alan/psteps_advect_data/runs/paper/lk_observed_lead_v1/verification.log)
