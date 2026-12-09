# Updating the backward displacement field

## Fixed development protocol · 2026-12-09 UTC

Use Sydney E5 development environments 0, 2 and 4, blocks 0–11 per environment. Inherit the Stage 3 assignment at $\beta=2.7$, two blocks for each of the six amplitude and rainfall-evolution combinations per environment. Replay the 13 archived updates, verify each internal field hash, continue the same innovation stream and stationary prescribed motion through update 17. Use updates 11–13 to obtain the frozen selector's previous all-track history and the initial accepted-track analysis at update 13. Evaluate updates 14–17 at five-minute intervals. Preserve the corrected observation and geometric availability conventions. Record failed sequences or missing support explicitly.

All methods use identical current track IDs from Sydney inclusion v1. The direct analysis $D_t$ interpolates the accepted backward displacements by the archived Matérn ordinary kriging. The persistence control is $D_{t-1}$. Use the two ordinary-kriging generalised least-squares component means over current accepted tracks for the global displacement $G_t$. Accumulate those vectors in $P_t$. For a cell whose last supported analysis at $s$ was $U_s$, save its local anomaly $a_s=U_s-G_s$. Its background at $t$ is $G_t+C_M(\|P_t-P_s\|)a_s$. Never-supported cells start at $G_t$. Use the structured Matérn correlation (smoothness 0.23, scale 120 km), with asymptotic decay and no additional cutoff. Use the same covariance, observation nugget ratio 0.7722155247954949 and numerical jitter in zero-mean simple kriging of current accepted displacements minus bilinearly sampled background at track origins. Add the kriged residual to the background. After analysis, refresh the saved anomaly and support time only within 10 km of an accepted origin.

Compare five analyses: current direct, previous direct persisted, one-step Matérn update initialised afresh from supported cells of the previous direct analysis, recursive Matérn update, and recursive undamped update (weight one for previously supported cells). Initialise memory from supported cells at update 13. Require one-step and damped recursive equality on the first update. Include no truth in selection, background or gain computation.

Primary endpoint: vector RMSE over valid current rain at or above 1 mm/h against the reference constructed by kriging unfiltered interval truth at all current LK origins. Also score against the native interval map. Report lost, regained and continuing support, wake errors by age and net storm travel since last support, including available dry cells as a separate diagnostic. Measure wake-anomaly relaxation before current corrections and error after them. Average intervals within sequence, then sequences within environment and finally environments equally. Resample entire seeded sequences within environment for paired uncertainty. Inspect fourth-update performance and the one-step control before considering recursive use. These 36 development sequences have stationary true motion; they cannot independently validate operational motion evolution.

## Results · 2026-12-09 UTC

All 36 development sequences passed the 13-update replay check and all 144 subsequent analysis times scored. Every method received the same frozen selection of current tracks. Values below are mean field-level vector RMSE in km per five-minute interval, in current rain of at least 1 mm/h.

| Method | Primary full-location reference | Native interval displacement | Primary at update 4 | Native at update 4 |
| --- | ---: | ---: | ---: | ---: |
| Current selected-track ordinary kriging | 0.368 | 0.753 | 0.381 | 0.767 |
| Previous selected analysis persisted | 0.388 | 0.765 | 0.377 | 0.764 |
| One-step Matérn update | 0.385 | 0.731 | 0.399 | 0.747 |
| Recursive Matérn update | 0.394 | 0.721 | 0.411 | 0.731 |
| Recursive undamped update | 0.403 | 0.722 | 0.426 | 0.733 |

Against the primary reference, recursion increased RMSE by 0.026 km relative to current ordinary kriging (paired 95% sequence-bootstrap interval for the increase 0.018–0.033 km). Current ordinary kriging had lower mean primary RMSE in each environment and in each rainfall-evolution group. Recursion also exceeded one-step RMSE by 0.008 km on average and exceeded persistence at the fourth update. Matérn damping improved over undamped recursion by 0.010 km (interval 0.009–0.011 km).

Against the native interval displacement, recursion reduced RMSE by 0.032 km relative to current ordinary kriging (interval 0.026–0.038 km), including a 0.035 km reduction at the fourth update. Past observations can carry spatial structure missing from the current track geometry. The primary reference, by construction, represents only structure recoverable by ordinary kriging at this time's full set of LK locations. The secondary endpoint measures error against the actual prescribed interval map.

| Wet-region diagnostic | Current direct, primary | Recursive, primary | Current direct, native | Recursive, native |
| --- | ---: | ---: | ---: | ---: |
| Lost local support since last step | 0.466 | 0.426 | 0.951 | 0.793 |
| Regained local support since last step | 0.436 | 0.497 | 0.812 | 0.839 |
| Supported at both steps | 0.278 | 0.303 | 0.656 | 0.605 |
| Previously supported, currently unsupported (all wake ages) | 0.489 | 0.441 | 0.968 | 0.826 |

The wake benefit is measurable under both references. Recursion incurred a cost on newly supported wet cells under both references. In available dry wake cells, native RMSE was 0.801 km with recursion and 0.895 km with current kriging, while primary-reference RMSE was 0.377 and 0.315 km, respectively.

Net global travel across the four steps ranged from 1.34 to 3.66 km among sequences. All observed wake travel distances fell in the first (0–5 km) bin. Mean pre-correction Matérn weights over available wake cells ranged from 0.877 to 0.960 across analysis times. This experiment tests short-distance memory. It provides little leverage on the shape of decay at larger distances; native wet-area RMSE differed by less than 0.001 km between damped and undamped recursion.

**Decision.** Keep the ported direct selected-track analysis as the operational comparison for the planned real-radar evaluation. The recursive scheme did not meet the agreed primary and fourth-update criteria. Preserve the native-truth and support-transition results as evidence that history can improve reconstruction of stationary local motion after nearby tracks disappear. All intervals quoted here condition on the three development environments.

## Verification and reproduction

The one-step and recursive Matérn analyses matched on the first update in every sequence. All input payloads passed checksum readback. For the fourth update of block 0 in each environment an independent computation reconstructed the age-dependent background, sampled it with a separate interpolator and solved the zero-mean kriging linear system directly. Full fields and both wet-area scores agreed within $10^{-10}$ km. The [numerical summary](lk_wake_update_summary.json) includes uncertainty, support counts, wake-age and distance bins, condition breakdowns and per-sequence score checksums. Full scores, inputs, archived source, logs and check arrays are under `~/data/alan/psteps_advect_data/runs/paper/lk_wake_update_v1`.

Run from the experiment worktree with the BOM interpreter and single-threaded BLAS. Generation uses the corrected-observation checkout; analysis uses the verified Sydney inclusion wheel.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHON=~/miniconda3/envs/bom_cases/bin/python
PYTHONPATH=../psteps_advect_observation/src "$PYTHON" scripts/prepare_lk_wake.py
export PYTHONPATH=~/data/alan/psteps_advect_data/runs/paper/lk_selection_port_v1/wheel_contents
"$PYTHON" scripts/run_lk_wake.py
"$PYTHON" scripts/report_lk_wake.py
```
