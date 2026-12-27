# Corrected rainfall observations: compact E2/E5 pilot

Completed 2026-12-01. Branch `experiment/rainfall-observations`, based on `32bcb3d`. This is the bounded correction pilot, not a full E2/E5 reanalysis. Earlier experiment archives and the separate uint8-rescaling worktree are preserved.

## Observation contract

The synthetic internal dBR field is converted to mm/h using the native inverse transformer. Rates below 1 mm/h become zero. Available pixels must then be finite, nonnegative and no greater than 200 mm/h; upper extremes cause rejection, never clipping. Apply the actual writer's int16 rounding at 0.1 mm/h and decode it. Finally transform decoded rainfall back to dBR: dry pixels are −0.1 dBR and wet pixels use the native logarithmic transform. The order matters: QA precedes rounding. A NetCDF write/read test independently checks this storage-equivalent operator.

Internal transport and evolution use continuous dBR states. Each emitted observation is checked and transformed for LK, without feeding the output threshold/packing back into the evolving histories. The initial two history slots contain the observed initial scene, matching an observed-history initialisation. Native transport inflow remains unavailable/NaN; dry is valid. Declared transport masks are preserved and distinguished from unexpected nonfinite data. Newly exposed pixels from initial integer scene placement are dry under the existing placement rule.

## Parameter screening and retries

Screen the parameter set before generation: finite latent mean, positive latent SD, valid rain fraction and ordered negative spectral slopes, plus compatibility of the generator's native upper quantile with the output ceiling. The generator uses a 0.001 CDF tail bound; its upper 0.999 quantile must map to at most 200 mm/h. Redrawing a random seed cannot fix an incompatible theoretical ceiling.

| Environment | Selected source (UTC) | Generator upper limit (mm/h) | Decision |
|---|---|---:|---|
| 0 | 2025-09-16T20:05:00Z | 30.98 | Retained |
| 1 | 2025-11-15T06:20:00Z | 134.60 | Retained |
| 2 | 2025-12-06T11:00:00Z | 18.23 | Retained |
| 3 | 2025-12-10T10:50:00Z | 154.09 | Replacement |
| 4 | 2025-10-12T09:20:00Z | 38.27 | Retained |
| 5 | 2025-05-17T16:55:00Z | 65.71 | Retained |

Environment 3's original source, 2025-12-10T12:15:00Z, permits 359.19 mm/h. Its replacement is the closest eligible QA-compatible field to the original storm's representative descriptors, using the original IQR-normalised distance within the same storm. The replacement parameters are latent mean 4.39310 dBR, latent SD 5.65801 dBR, rain fraction 0.080048, and slopes −2.20131/−3.12772. Selection metadata and source BSON documents are frozen. Other five parameter sets are unchanged.

After screening, any genuine output-QA failure restarts the whole paired block, retaining its frozen motion but changing the paired rain/innovation streams deterministically. Five attempts are allowed; exhaustion fails explicitly rather than silently returning invalid data. All initial states and all 13 evolution outputs are checked. No redraw is allowed for poor spectral calibration, feature count, support, or tracking errors. All 12 blocks passed on attempt one; the retry mechanism was exercised with manufactured failures in tests.

## Shared time and reference convention

For **both E2 and E5**, features are detected in the later observation at t0 and tracked backwards to the earlier observation at t−5 minutes. LK receives `[after_dbr, before_dbr]` through the same scoring entry point. Truth is the saved destination-to-source displacement map indexed at t0, converted using 1 km pixels and 300 seconds. Its direction already agrees with the LK estimate: no sign reversal or inverse-map solve is applied. E5 updates 12 and 13 are labelled t−5 and t0. A manufactured translation test exercises both experiment labels and checks direction, units and reference.

The native frozen LK configuration is retained: Shi–Tomasi up to 1000 corners, quality 0.025, minimum spacing 5 pixels; LK window 31 pixels, 3 pyramid levels and minimum eigenvalue 0.00003; native outlier and support handling. The shared existing image preparation/uint8 rescaling is retained. This correction does not compare alternative encodings or pyramid settings.

Vectors must pass outlier, endpoint, finite-reference and 10 km endpoint-clearance rules. Gaussian8 support and support shared across all comparator kernels are reported separately. A field is considered supported here with at least 20 eligible vectors; this is not a full spatial-support criterion. Estimates remain sparse observations, not a regular-grid truth reconstruction.

## Scope and physical calibration

Twelve blocks comprise two seed blocks in each of six fixed rainfall environments. Repeated motion settings, evolution rates and paired controls are not independent replicates. E2 has 108 pairs: motion beta 2.3/2.7/3.1 and component SD 0.7/1.1/1.9 m/s, with forward-generator mean (−0.1, 1.7) m/s, matching its OK-grid parent. E5 has 72 pairs: three evolution rates and transport/evolving controls, beta 2.7 and amplitude 0.75, retaining its older parent mean (1.82944, −0.94927) m/s and reference SD (2.32901, 2.11064) m/s. Reference SD is multiplied by 0.75. These intentionally distinct parent calibrations prevent a direct E2–E5 error comparison. These means describe forward generators; reported vectors and truth are backwards.

E2 transports the continuous scene using the frozen parent maps, then observes both frames. E5 retains 12 burn-in updates followed by a thirteenth scored update. All rates share the same 13 innovation fields; each rate forks the same update-12 state into its own final transport-only and evolving outputs. The full evolved field passes QA before the common final transport-availability mask is applied. Native bilinear/nonperiodic transport and known parent motion maps are retained.

## Fidelity limits

Thresholding, packing and centring alter realised descriptors. The realised centred initial rain fractions are:

| Environment | Input rain fraction | Realised blocks 0, 1 |
|---|---:|---|
| 0 | 0.0604 | 0.0383, 0.0428 |
| 1 | 0.0644 | 0.0402, 0.0356 |
| 2 | 0.0587 | 0.0412, 0.0515 |
| 3 | 0.0800 | 0.0566, 0.0576 |
| 4 | 0.1753 | 0.1137, 0.0947 |
| 5 | 0.1122 | 0.0856, 0.0681 |

Only 8/12 generated initial fields met the native spectral calibration tolerance; the generator otherwise returns its closest permitted candidate. This is recorded, not an extra acceptance gate or a reason to redraw. Latent mean/SD are not the observed wet-pixel moments. Initial unplaced rain fractions, observed wet moments, spectra, coverage, calibration distances and placement shifts are archived for review. Full-domain descriptive FFTs fill unavailable pixels with dry values solely for that descriptive calculation; the LK/reference masks remain unchanged.

All ten nonreplacement initial raw generated fields exactly match their legacy counterparts. Storage-equivalent rounding changes the wet-centroid integer placement by about one pixel in 5/10 nonreplacement blocks. Together with the environment-3 replacement, this means old/new differences cannot all be attributed solely to thresholding. The corrected control/evolving comparisons are paired internally, under the same new observation convention.

## Reproducibility and numerical verification

Archive: `/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_pilots_v2`. `corrected_pilots_v1` contains preparation only and is superseded by v2.

The frozen execution inventory includes local and native numerical source, OpenCV binary/package identity, original configurations and parent-map hashes, source BSON, seeds, copied E5 implementation, each pair's internal and observed arrays, motion maps, masks and sparse outputs. Block commit markers publish all 15 pairs together. Restart verifies committed payload hashes and skips completed blocks.

Independent readback verified all 108 E2 and 72 E5 pairs, 360 observations, masks/packing/QA, direct truth, boundary support, errors and filter losses. Eighteen native LK extractions were repeated, and six complete 13-update median-rate evolution sequences reproduced exactly. Independent renderer and truth discrepancies were zero. Focused tests and the unchanged-payload restart check are recorded in the acceptance manifest.

Reports: [E2](e2_corrected_observation_pilot.md) and [E5](e5_corrected_observation_pilot.md). Machine-readable review summaries are under `experiments/rainfall_observation/corrected_pilots_v2/`; large pair payloads remain in the external archive. No full reanalysis or rescaling optimisation has been launched.
