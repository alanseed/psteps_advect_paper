# Banked discussion: advection magnitude as a predictor of LK errors

Recorded 26 November 2026 (UTC). **Deferred follow-up, not an E2 requirement or
an executed experiment.** This preserves the discussion while keeping the
[E2 protocol](e2_gaussian_response_protocol.md) focused on Gaussian8 transfer
across rainfall environments, prescribed latent roughness and fluctuation
amplitudes. No displacement sweep, predictor or acceptance threshold is frozen.

## Motivation and evidence

The researcher recalled displacement-dependent underestimation in
[Bowler, Pierce and Seed (2004)](2004-JoH-Bowler-Optical%20Flow.pdf),
Section 3.1 and Figure 3, printed page 79 (PDF page 6). Reading the paper
distinguishes two spatial supports:

* A 15 x 15-pixel image-smoothing mask, with $L_s=7$, precedes finite-difference
  estimation of the optical-flow derivatives. Figure 3's translating single-rain-
  pixel control shows increasing speed underestimation beyond approximately
  10 pixels per interval, followed by a pronounced downturn beyond about 14.
* Separate 24 x 24-pixel blocks supply the least-squares velocity estimates
  (Section 3.2). The Figure 3 limit is associated with derivative estimation and
  the smoothing mask, not simply the least-squares block width.

This is evidence for that algorithm and control, not a measured bias curve for
the current LK implementation. Iterative pyramidal LK shifts the second patch
using the current estimate, then solves for remaining misalignment at successive
resolutions. Its local linear approximation therefore acts on residual motion,
not necessarily the full original displacement. See
[Bouguet's algorithm derivation](https://web.stanford.edu/class/cs231m/references/pyr-lucas-kanade-feature-tracker-bouget.pdf)
and [OpenCV's LK documentation](https://docs.opencv.org/4.x/dc/d6b/group__video__track.html).
Do not transfer Bowler's numerical threshold to the 31-pixel LK window.
Texture, deformation, interpolation, convergence and boundaries can still
produce errors; neither the sign nor magnitude of a current-LK speed bias has
been established here.

## Separate questions worth evaluating later

1. **Controlled displacement response:** does otherwise identical rainfall
   translated at different known speeds/directions produce systematic LK bias,
   greater scatter, tails or tracking loss with all LK settings fixed?
2. **Error prediction:** does an application-time measure of advection magnitude
   help predict LK errors beyond rainfall texture, feature support and other
   available quality information?

Mean translation, spatial fluctuation amplitude and within-window deformation
are different quantities. A larger component SD in E2 challenges Gaussian8
transfer; it does not isolate the role of mean displacement or establish a
speed-based error predictor. Distinguish speed in m/s from displacement in
pixels per actual source interval, and report the actual pyramid levels used.

## Possible progression, to specify before execution

Start with uniform translation of paired initial rainfall fields, using the
native transport/interpolation and NaN inflow on the directly generated
250 x 250, 1-km domain. Retain fixed LK settings, all unavailable outcomes and
the original acceptance policy. Include subpixel and integer shifts, directions
and speeds over a declared range; choose its levels and independent sample size
in a separate protocol. Score common valid/interior support and availability
over the complete planned population. Boundary loss must not masquerade as a
change in interior tracking accuracy. Do not wrap or invent external rainfall.

For constant motion on complete kernel support, Gaussian smoothing preserves
truth. In E2 notation, smoothing distortion $d=0$, so total error $e=r$.
Estimated-versus-prescribed component curves, signed along-motion bias, transverse
errors, untrimmed tails and track survival would give an LK counterpart to
Bowler's Figure 3 without confounding attenuation of spatially varying motion.
Then add prescribed spatial variability/deformation in paired controls to
distinguish large translation from violations of constant motion within a patch.

For an eventual predictor, separately target total LK error and residual error
relative to Gaussian8, retaining their different meanings and the signed cross
term. Known synthetic speed may explain a mechanism, but is not an observable
runtime predictor. Estimated local LK speed shares its own errors with the
target; association alone can therefore be misleading. Global translation is
also estimated from the same images and is not an independent truth source.
Compare candidates with and without magnitude information on untouched grouped
cases, using only inputs available at analysis time. Preserve paired conditions
within member blocks and whole-storm separation where observed sources are
shared. Distinguish improvement in typical-error prediction, tail-risk prediction
and downstream replacement decisions; they are not the same endpoint.

The earlier E2 draft's 192 extra pairs with means $0$, $0.5m$, $2m$ and a
90-degree rotation of $m$ are retained here only as an **unadopted design idea**.
Those conditions also contained spatial deformation and would not replace the
uniform-translation control. No sample allocation is carried into E2.

## Decision for E2

Defer this study. Keep only zero/constant-translation and NaN-boundary checks
needed to verify E2's implementation. Record actual displacements as provenance
and support diagnostics, without fitting a speed-based error model or adding
a displacement-bias acceptance gate. A later scientific study needs its own
frozen protocol and independent validation; E2 completion does not depend on it.
