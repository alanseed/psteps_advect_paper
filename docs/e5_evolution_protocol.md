# E5: controlled rainfall evolution and Gaussian8 estimation residuals

Agreed 26 November 2026. All dates and times are UTC. This is a comparison of
slow, median and fast evolution, not a fully equilibrated rainfall climatology.
The [completed E2 experiment](e2_main_findings.md) remains immutable.

## Fixed decisions

- Generate/use one centred seed rainfall for each E2 rainfall parameter set and
  independent member. Use the same seed field to initialise all three temporal
  branches and the same prescribed E2 motion fields within each condition.
- Everything is on the **250 x 250 km, 1-km target domain**: rainfall, motion,
  innovations, cascade history, burn-in and scoring. No 1,000-km parent or crop.
- Use native `pysteps_param` cascade AR(2) evolution, with fixed spatial/marginal
  parameters, cascade settings, LK settings and Gaussian8/unit-gain response.
- Initialise both AR history slots from the common seed rainfall. This explicit
  initial condition need not be stationary. The branches may differ after burn-in.
- Apply **exactly 12 five-minute updates**, then score the transition from field
  12 to field 13. Remaining large-scale seed coherence is accepted. No 24-step
  comparison, convergence gate or attempt to remove all seed memory is required.
- Use common seeded innovations across rates, beta and amplitude within each
  independent member. Temporal branches differ only through their lag parameters.
- Rates are qualitatively guided by quartiles of within-storm median positive
  native BOM `corl_zero`, with equal storm weights. Larger times mean slower
  evolution. Recalculate cascade correlations for the actual 250-km configuration.
  Preserve the source export and hashes. These motion-dependent estimates were
  not regenerated after the Matérn/OK correction and are not evolution truth.
- Retain original and realised rainfall statistics, prescribed lags and realised
  cascade correlations, all feature/outlier masks, support counts and unavailable
  cases. Do not redraw seeds, tune rates from LK errors or refit Gaussian8.

## Last-step paired control and truth

For each branch after 12 updates, fork two second images from its current field:
(i) native transport alone, and (ii) the thirteenth native AR(2) update including
transport and innovations. This controls for the branch's post-burn-in texture.
The older E2 pairs are background evidence; they do not share that texture.

Native cascade advection uses zero padding of normalized cascade anomalies,
which is not zero motion truth. Its finite output is needed for FFT history.
For the scored rainfall images, impose the same final-step source-availability
mask as the native NaN-inflow transport control. Keep both endpoints at least
10 km from edges and NaNs. No wrap occurs in transport. Record internal padding
and distinguish it from the final image's missing-data mask. This protocol does
not claim that 12 updates on a finite domain eliminate all boundary influences.

Track each scored pair backward from field 13 to field 12 with fresh native LK.
Use the saved destination-to-source map as interval truth and Gaussian8-smoothed
truth at each run's actual locations. The truth-valid mask comes from the
transport geometry, not from the intensity changes introduced by evolution.

For each scored population define smoothing distortion:

$$
d=S(H_8t)-S(t).
$$

Define the estimation residual:

$$
r=y-S(H_8t).
$$

Keep the exact total error identity:

$$
e=y-S(t)=d+r.
$$

Keep the signed second-moment identity:

$$
\langle e^2\rangle=\langle d^2\rangle+\langle r^2\rangle+2\langle dr\rangle.
$$

Score Gaussian8-specific complete support (not a Gaussian12 common-width
restriction), with at least 20 accepted vectors and at least 30 identical pairs
per variogram bin. Other widths are recorded by the existing measurement code
only as provenance; there is no new width/gain selection. Keep both full accepted
populations and a secondary exact-location intersection where available. The
intersection is selected by feature survival, so it is a sensitivity comparison,
not an unbiased fixed sampling population.

## Allocation and reporting

Reuse the frozen E2 initial fields and motion seeds, not new spatial cases.
A pilot checks the first four development blocks in each environment: 12 blocks,
72 spatial/motion conditions, three rates, 216 temporal branches and 432 scored
LK pairs including their transport controls. Main allocation is 192 blocks,
1,152 spatial/motion conditions, 3,456 temporal branches and 6,912 scored pairs.
Pilot blocks overlap the main design; do not count them as extra replicates.

Report branch-level changes in residual bias/MSE/tails, centred covariance,
signed budgets and spatial structure, together with detected/tracked/accepted
counts, lost support and realised rainfall/evolution descriptors. Compare slow,
median and fast branches with their own post-burn-in transport controls and
report paired rate contrasts. Blocks are the independent units, not vectors,
burn-in frames or the six motion conditions. Preserve paired condition draws
for any cross-condition uncertainty. Growth/decay must not be represented as
independent additive velocity noise. Do not infer Gaussian8 width stability
under evolution solely from a residual-only fixed-width comparison.

## Agreed E5 censoring and tail-response reporting

Following review of the numerical pilot, report both central tracking performance
and the uncensored tail. Identify egregious residuals operationally in later
work; E5 introduces no classifier, truth-based change to LK acceptance, or width
refit. Tail growth may be an evolution response of interest rather than a
contaminant to discard from the scientific record.

For each field, start with the unchanged accepted, finite, Gaussian8-supported
vectors. Rank the Euclidean magnitude of the Gaussian8 residual. Exclude the
largest **5% by rank**, using one shared vector mask for U and V. With $N$
eligible vectors exclude $\lceil N/20\rceil$; stable original track order breaks
exact ties. The integer rule may exclude slightly more than 5% in small fields.
Require at least 20 retained vectors for censored scores and report lost support.

Compute component MSE/RMSE and equal-component MSE using the retained vectors.
Average field MSE within condition with equal block weights; obtain condition
RMSE as the square root of that averaged equal-component MSE, not the mean of
field RMSE. Report ordinary counterparts, paired evolved-minus-own-control
contrasts, and block-bootstrap intervals. Reuse block draws across rates,
beta/amplitude and controls within each environment. Preserve signed
smoothing/residual budgets on both labelled populations; do not censor the
original spatial variograms implicitly.

Retain uncensored component/vector P50/P90/P95/P99/maxima, the effective cutoff,
excluded counts, removed residual-energy fraction and P99/P50. These separate
central performance from the magnitude and concentration of the tail. Removing
5% in each field fixes the removed count fraction by construction; it cannot
itself establish a growing frequency of egregious errors. Increasing absolute
tail quantiles alone also does not establish heavier scale-normalized tails.

Apply this analysis with `python -m psteps_advect.e5_censoring --output ...` after
the numerical audit and ordinary report. It writes a new immutable
`analysis_censored95_v1` directory, including retained track masks, per-field
scores, paired/aggregated summaries, provenance, verification and figures. The
original images, vectors, acceptance masks and ordinary results remain unchanged.
Use a new analysis version name for a changed scoring rule.

## Main-result normalized second-moment budgets

Report ordinary and 95%-retained budgets using the E2 normalization. For each
field and component, use the variance of the full valid interval-truth grid as
the denominator for every term, including censored scores. Average components
equally, blocks within each environment/beta/amplitude condition, then conditions
equally. Preserve individual component terms and the signed closure check.

The total error is $e=y-t$, where $y$ denotes an accepted LK estimate and $t$
the interval truth at that feature location.

The smoothing distortion is $d=p-t$, where $p$ is the unit-gain Gaussian8
prediction at that location.

The estimation residual is $r=y-p$.

The componentwise normalized identity is:

$$
\frac{\langle e^2\rangle}{\operatorname{Var}(t)}=
\frac{\langle d^2\rangle}{\operatorname{Var}(t)}+
\frac{\langle r^2\rangle}{\operatorname{Var}(t)}+
\frac{2\langle dr\rangle}{\operatorname{Var}(t)}.
$$

Evaluate whether smoothing contributes substantially at slow evolution and is
outweighed by estimation residuals at faster evolution; do not assume the result
is monotonic. The approximately 0.2 smoothing term is an empirical E2/pilot
reference, not a fixed imposed value. Compare both evolving fields and their
own post-burn-in transport controls. Feature populations can change with rate.

Treat accepted LK tail magnitude and relative tail concentration as scientific
outcomes relevant to later identification of egregious estimates. Ordinary and
censored budgets must be reported together. Rank censoring is a retrospective
synthetic-truth diagnostic and does not supply an operational detection method.
