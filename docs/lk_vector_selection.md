# Selecting LK vectors for dense backward advection

## Question and scope

Does adding the previous dense advection analysis at each current Lucas–Kanade (LK) vector location to the eight Auckland predictors improve selection of LK displacements? The primary outcome is dense displacement error in current rain. The end-use outcome is the placement of rain five minutes later over the entire valid field. Compare selectors on the same synthetic storms, valid times and candidate vectors.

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

Reuse the feature definitions and their native units. Refit for retention or omission. The Auckland coefficients were fitted for a global-motion replacement decision. Compare the eight-predictor fit with an otherwise identical fit using the previous dense analysis sampled at $x_i$. Preserve both sampled components. The proposed ninth predictor is the magnitude of the difference between $d_i$ and the previous local displacement, expressed on the same interval basis.

For the first paired test, form the previous analysis from all LK vectors in the preceding interval. This gives both selectors a common history. Record gaps and times without a previous analysis. Evaluate any later use of the selector's own previous analysis in chronological order as a separate comparison.

A proposed logistic training label is exceedance of a large individual displacement-error threshold. Choose its definition on development data. Separately tune the rejection threshold against dense RMSE. Include the all-LK analysis as a baseline. A development diagnostic can remove vectors in descending order of true individual error to show how sample retention and spatial coverage affect the dense analysis. Distinguish this truth-assisted ranking from an attainable selector.

## Five-minute rainfall verification

Hold $B_S$ stationary and use backward semi-Lagrangian advection of $R_0$ for one interval. Compare the resulting forecast with the synthetic $R_{+1}$ on the **entire common valid verification grid**, including locations dry at $t_0$. Fix boundary support across forecasts and report excluded area. Missing and out-of-domain values are unavailable observations or forecasts.

For threshold $q$, a rain event is a rate $\geq q$ at $t_{+1}$. Count hits $H$, misses $M$ and false alarms $F$, and compute $\mathrm{CSI}=H/(H+M+F)$. Retain the counts and flag an empty union as undefined. The primary threshold is $1\ \mathrm{mm\,h^{-1}}$. Consider $5\ \mathrm{mm\,h^{-1}}$ if enough independent development storms contain moving or changing exceedance areas. Choose any higher threshold before inspecting selector performance. Compare with Eulerian persistence, the all-LK forecast and the forecast using $B^\star$, with identical valid support. The reference-field forecast measures the end-use performance of the defined reference under stationary advection and rainfall evolution.

## Stages and decisions

| Stage | Work | Evidence or decision to record |
| --- | --- | --- |
| 1. Inventory | Identify synthetic sequences with consecutive rainfall fields, interval truth, full LK output and sufficient history for the temporal feature. Locate the exact Auckland extractor and dense interpolation configuration. | Input paths and versions, cadence, storms and members, coverage and gaps, usable rain thresholds. Group members from each storm together for development or held-out evaluation. |
| 2. Construction checks | Build one reference, all-LK analysis and five-minute forecast. Check a known translation and run the full-set true-displacement identity through the analysis and scoring code. | Departure direction and anchors, km conversion, zero reference RMSE for exact inputs, valid masks and CSI counts. Agree handling of inadequate support and absent history. |
| 3. Development | Fit the paired logistic models, examine dense RMSE versus retention, and select the operating rule. | Training label, temporal predictor and sampling convention, fitted models, threshold, storm weighting, higher CSI threshold and paired uncertainty method. Freeze these before held-out evaluation. |
| 4. Held-out evaluation | Apply both frozen selectors to the same independent storms. Compare against the baselines and summarise paired differences by storm. | Dense RMSE, retained counts and fractions, failed analyses, whole-field CSI and contingency counts, uncertainty and any dependence on rainfall evolution. |
| 5. Interpretation | Relate changes in displacement accuracy to changes in rainfall placement. Inspect cases where the two outcomes disagree. | Supported conclusions, limitations, figures and tables, and any separately identified follow-up. |

## Results and decision record

| Stage | Status | Result or evidence |
| --- | --- | --- |
| Setup | Complete | Experiment worktree created from paper repository revision `a353572d80e2e45ca8278a51f3d6955961382b6f`. Agreed objectives and proposed implementation choices recorded here. |
| 1–5 | Pending | No experiment runs or performance estimates recorded. |

Append a dated entry after each stage. Give the UTC date, input inventory and code/configuration revisions, run identifier, artifact paths, cases attempted and scored, measured results, exclusions and the decision for the following stage. Keep development and held-out estimates identifiable. For final comparisons, retain per-storm counts and paired differences alongside the aggregate estimates.
