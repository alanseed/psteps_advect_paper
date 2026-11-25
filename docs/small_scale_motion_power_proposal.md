# Next experiment: calibrating the spatial response of LK

Updated following the 24 November 2026 discussion. **The agreed next direction
is to identify and model the spatial power loss imposed by LK without prescribing
a power-law filter. Step 1 engineering controls are complete; no LK filter has
been adopted and the prospective scientific matrix has not started.**
Review and freeze the remaining choices before starting the experiment.

## Motivation and revised sequence

The initial proposal was to add power-law small-scale variance to latent motion.
The user has refined this: first estimate the spatial filter that maps known
transport truth to the LK variogram, then consider what that response permits
us to infer about latent structure. Direct small-scale augmentation is deferred;
it is a possible later inverse construction, not the next experiment.

The [three-beta variograms](../figs/transport_affine_variograms.pdf) show
short-separation attenuation between numerical transport truth and LK estimates,
with sampling and tracking effects both present. The
[affine inverse correction](affine_inverse_calibration.md) adjusts an estimated
beta without modelling this forward response and remains diagnostic.

The next question is: **can we design a spatial filter that reproduces LK power
loss and its variogram over a range of latent-motion and rainfall situations?**
The response shape, its usable scale range and its transfer between situations
are experimental outcomes. A power law is an optional comparison if supported
by the results, not the assumed filter family.

The immediate aims are to:

1. Estimate a flexible effective scale response from known transport truth and
   matched LK observations.
2. Test whether spatial averaging explains that response, and whether a compact
   averaging kernel can replace the flexible description without losing skill.
3. Establish whether one shared filter works across situations, or document the
   conditions under which a conditional filter or a residual model is needed.

## Mechanistic basis, without a prescribed shape

LK pools image-gradient information in a local least-squares displacement fit;
pyramidal tracking repeats estimation at multiple image resolutions. This
motivates a spatial-averaging hypothesis, but not an exact uniform average of
the true motion field. Effective weights depend on rainfall gradients and their
orientations, feature selection, displacement and iterative convergence.
See the [OpenCV LK formulation](https://docs.opencv.org/4.x/d4/dee/tutorial_optical_flow.html)
and [pyramidal tracking interface](https://docs.opencv.org/4.x/dc/d6b/group__video__track.html).

There is no established a priori reason here for a power-law LK response.
Averaging filters have their own characteristic responses: for example, a
one-dimensional uniform average of width L has

$$
H(k)=\frac{\sin(\pi kL)}{\pi kL},
$$

whereas Gaussian averaging with spatial standard deviation $\sigma$ has

$$
H(k)=\exp(-2\pi^2\sigma^2k^2).
$$

These are illustrative mechanisms, not proposed exact descriptions of LK. The
actual square tracking window is not an isotropic averaging kernel, and its
width alone does not specify the effective response of pyramidal tracking.

## Working forward model

For apparent-motion component U, write

$$
\widehat U_{\mathrm{LK}}(\mathbf{x})
\approx (H*U_T)(\mathbf{x})+\epsilon_U(\mathbf{x}),
$$

and analogously for V. Here $U_T$ is numerical finite-interval transport truth,
$H$ is an effective spatial filter, and $\epsilon$ contains departures not
explained by that filter. Begin with one shared isotropic H for U and V.
This is a working approximation to the fixed LK observation process, not an
assertion that feature tracking is linear or spatially invariant.

A candidate filter is described by its Fourier amplitude response H and power
transmission

$$
T(k)=|H(k)|^2.
$$

Here k is radial spatial frequency in cycles per kilometre. Estimate a small
number of smooth band gains or spline coefficients, with explicit regularisation
rather than independent unconstrained gains at every Fourier mode. Choose model
complexity and smoothing on development members, then freeze them before testing.
Begin with a symmetric, zero-phase response; if its amplitude is constrained
nonnegative, record that as an additional modelling assumption, not a measured
property of LK. Variograms alone cannot identify the filter's phase.

Compare this flexible response with identity, Gaussian smoothing and a uniform
spatial-average baseline. Use an isotropic averaging kernel for the primary
shared-isotropic comparison; a square box matching the window geometry can be
a separately labelled diagnostic. Any oscillations/sign changes in a box
filter's amplitude must be retained when predicting vectors, even though its
power transmission is nonnegative. A power-law segment can be assessed later
if the inferred response supports it.

Do not impose a 30-km break, monotonic attenuation or an exact low-frequency
gain merely to reproduce the current visual interpretation. Decide and document
gain bounds and behaviour outside the identifiable band before fitting; report
if a flexible fit asks for amplification rather than treating that as physical
attenuation. Approximately 30 km remains a motivating diagnostic scale. A spectral
wavelength and a variogram separation are not interchangeable scale cutoffs:
the variogram receives contributions from a range of frequencies.

Preserve component means when filtering centred truth. Do not renormalise the
filtered fluctuations to their original SD; the variance attenuation is part
of the response being estimated. Filter boundary handling needs explicit
validation: the periodic prescribed motion and the cropped finite-interval
transport truth are distinct fields, so a periodic FFT on the latter must not
silently introduce an edge discontinuity.

## Calibration protocol

1. Retain Stage 1's fresh-rain, advection-only image generation at five-minute
   cadence and fixed operational LK settings. No rainfall growth/decay is added.
2. Start with a reuse inventory of the checksummed transport-only archives.
   Their full-grid interval truth, accepted LK locations, estimates and outlier
   masks may support this experiment without rerunning image generation. Assess
   saved float32 grid precision and filtering-boundary treatment explicitly.
3. Apply each candidate H to full-grid numerical transport truth, then sample
   it at the actual accepted LK locations. Compare filtered truth and LK using
   the **same point pairs and bin support**. Do not grid or FFT the sparse LK
   observations merely to estimate a transfer function.
4. Construct q=2 physical-unit variograms for each component and member.
   Alternatively use a common truth-based variance scale applied to both fields.
   Do not standardise each field by its own variance in the primary fit: that
   would conceal attenuation of total variance. Retain own-standardised plots
   as secondary shape diagnostics.
5. Estimate the flexible response jointly across several input beta values,
   initially the existing 2.3, 2.7 and 3.1 conditions. Compare ensemble curves
   with a fixed-bin log discrepancy, retaining matched support and explicit
   weights. Compare filtered truth vectors directly with LK at the same
   locations as a complementary check: agreement of variograms does not ensure
   agreement of the realised motion field. Freeze the objective, aggregation,
   fitting band, filter complexity, regularisation, bounds and support policy
   before evaluating the final held-out data. Equal weighting across
   beta/components can prevent a single condition dominating; the exact
   convention remains to be agreed.
6. Freeze the fitted H and compare it with the simple averaging baselines on
   disjoint member blocks, including both within-environment validation and
   transfer to rainfall situations excluded from fitting. Conditions paired
   across beta are not independent Monte Carlo replicates. Any archive used for
   fitting ceases to be independent validation of this filter.
7. Retain unsupported outcomes, inversion failures, vector counts and untrimmed
   error tails. Use independent member blocks for uncertainty, preserve paired
   resampling across beta, and do not redraw poor cases or lower failed support
   requirements retrospectively.

The previously used bins wholly within 5–100 km are a starting point for
review, not a newly frozen filter-calibration band. Any restricted attenuation
band must be justified and accompanied by diagnostics outside the fitting band.

## Range of situations and transfer

The existing three-beta ensembles provide an initial reuse study, but they
share one selected rainfall-parameter environment. Random crop coverage within
that environment is useful variation, not proof of transfer across rainfall
populations. The intended experiment must explicitly assess variation in:

- Latent spatial spectrum, starting with the three existing beta values.
- Rainfall coverage and spatial organisation/texture, using prospectively
  selected representative environments from the observed archive.
- Motion variability and mean displacement, with physical component amplitudes
  and mean motion recorded separately from spectral shape.

Keep operational LK settings and five-minute cadence fixed for this experiment;
LK parameter optimisation remains out of scope. The situation matrix, member
counts and environment split are still to be frozen. Initial calibration remains
advection-only. Rainfall growth/decay is a later extension and must not be mixed
into the first estimate of the transport-only response.

First test a single shared U/V filter. Report discrepancy and uncertainty by
situation, not only a pooled optimum. If transfer fails, compare that shared
model with explicitly conditional responses using development data; reserve
fresh validation before claiming the conditional model works. A demonstrated
limit on transfer is a valid experimental result.

## Residual and attribution checks

Keep unfiltered full-grid truth, unfiltered truth on LK support, filtered truth
on that same support, and LK estimates. This distinguishes spatial sampling
from the proposed filter response. Inspect physical variograms, component SDs,
residual spatial structure, and variation between members and beta conditions.
Report matched-location vector bias/RMSE and alignment with truth alongside
variograms, so a second-order statistical match is not mistaken for accurate
vector prediction. Keep error-tail reporting separate from central filter skill.

Compute paired residuals $\epsilon=\widehat U_{\mathrm{LK}}-H*U_T$ at the
accepted locations. A residual may be correlated with filtered truth. In terms
of increments, the identity is

$$
\gamma_{\mathrm{LK}}(h)=\gamma_{H*U_T}(h)+\gamma_\epsilon(h)
+\operatorname{E}[\Delta(H*U_T)\,\Delta\epsilon],
$$

with identical pair averaging in each term. Do not assume the cross term is
zero or interpret the difference of two variograms as a positive noise
variogram. A filter should not silently absorb correlated errors and occasional
egregious tracking failures. Retain those failures in archived results and
untrimmed diagnostics; any robust ensemble summary must be specified in advance.

A useful result could be either a transferable filter or evidence that the
response depends materially on spectrum, rainfall support or tracking errors.
If smoothing alone does not explain the response, report that limitation before
introducing a residual model or more filter parameters.

## Expected deliverables

- A calibrated filter implementation and frozen specification, or a documented
  finding that one transferable smoothing filter is inadequate.
- Effective amplitude/power response curves with member-level uncertainty and
  the scale range actually constrained by the data.
- Comparisons with identity and averaging baselines: predicted versus LK
  physical variograms and matched-location vector diagnostics by situation.
- A transfer/limitations table, residual and cross-term diagnostics, and methods
  documentation distinguishing calibrated attenuation from unexplained error.

Figures should follow the existing greyscale publication style, with minimal
panel detail, comprehensive captions and provenance. No successful inverse
reconstruction is required to complete this forward-response experiment.

## Later inverse interpretation

Only after evaluating forward transfer should we consider correcting observed
LK spatial statistics or generating latent stochastic fields. Strongly
attenuated modes cannot be recovered reliably by unrestricted division by H.
Missing phases cannot be reconstructed by adding spectral power. A defensible
inverse would therefore need regularisation and potentially conditional
stochastic realisations, with a compatible family of latent spectra rather
than a unique reconstructed true field.

An independent small-scale Gaussian component remains one possible stochastic
completion. Its power, transition and variance allocation would be informed by
the calibrated forward response and residual uncertainty. It would enter latent
motion before rainfall advection, not rainfall intensities or post hoc LK
vectors. This inverse construction is outside the immediate experiment.

## Decisions to settle at the next session

- Inventory reusable ensembles and select genuinely independent fitting/test
  blocks, with an explicit rule for inadequate support.
- Choose a flexible low-dimensional response representation and its
  regularisation; specify the identity, Gaussian and uniform-average baselines.
  Do not prescribe a power law or breakpoint.
- Freeze frequency conventions, finite-grid boundary treatment and numerical
  checks before interpreting attenuation.
- Fix q=2 fitting bins, physical/common normalisation, ensemble aggregation,
  component/beta weights, matched-vector diagnostics and prospective transfer
  criteria. Define whether vector agreement is a diagnostic or part of fitting.
- Select the rainfall/motion situation matrix and held-out environments. Decide
  how rainfall support conditions the scope; do not claim one environment
  characterises the year-long population.

The endpoint remains a defensible stochastic latent **rainfall apparent-motion**
generator for classifier validation, not atmospheric wind reconstruction.
Controlled rainfall evolution remains a later stage after reviewing the
transport-only model. No new runs are scheduled or started by this document.

## Concrete experiment plan and ensemble application

The [experiment plan](lk_response_experiment_plan.md) now proposes a reuse and
engineering stage followed by a prospective multi-environment matrix, flexible
response estimation, averaging baselines and independent transfer tests. It also
sets out the subsequent use in **conditional perturbations of observed advection
for nowcast ensembles**, distinguishing spatial power restoration from a
validated conditional motion ensemble and from demonstrated rainfall forecast
skill. The proposed matrix and remaining freeze points are documented there;
the [Step 1 engineering report](lk_response_engineering.md) records completed
known-filter and precision checks. The larger scientific experiment remains
pending review of the short-scale identification issue found in those controls.

The [joint response-and-residual study](lk_joint_response_residual_plan.md) now
sets out that review: quantify filter-only distortion first, then estimate LK's
effective response and its residual jointly, including their covariance. Large
total LK error is not assigned automatically to independent post-filter noise.
