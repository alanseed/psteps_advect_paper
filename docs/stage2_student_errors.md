# Student’s t models for Stage 2 residuals

The Sydney fit described the signed difference between the accepted LK component mean and credible whole-image translation across 23,061 image pairs. Its fitted degrees of freedom were 1.98 for U and 2.18 for V, with scales 0.670 and 0.699 m/s. We repeated the field-level comparison on the 288 synthetic Stage 2 pairs using backward global translation estimated in the same direction as backward LK. All global estimates passed the original E1 credibility gates. For the frozen Sydney density we reflected the location to account for the reversed tracking direction. Reflection leaves absolute-tail probabilities unchanged.

The individual-track comparison used the accepted, Gaussian8-eligible signed component residual against the synthetic reference. It included 43,654 tracks. Each field had equal weight within a reporting condition, each track had equal weight within its field, and each of the four conditions had equal weight overall. The field-level analysis gave each image pair equal weight, following the original Sydney fit. Fits used uncensored values in m/s. Normal, Laplace and location-scale Student’s t models were separately fitted by maximum likelihood on environments 0, 2 and 4, then scored on environments 1, 3 and 5 (144 fields and 21,778 eligible tracks). Separate fits by evolution condition used the same split. Degrees of freedom and scale are parameters of univariate component marginals. We made no joint U/V independence assumption.

| Held-out absolute component residual above 10 m/s | Observed | Development-fitted t | Frozen Sydney field-level t |
|---|---:|---:|---:|
| Field mean U minus global U | 25.00% | 2.44% | 0.46% |
| Field mean V minus global V | 2.08% | 1.47% | 0.34% |
| Track U minus Gaussian8 U | 4.42% | 0.99% | — |
| Track V minus Gaussian8 V | 3.51% | 1.03% | — |

The refitted t had the highest average transfer log density among the three families at both levels and for both components. For track errors the gain over Laplace was 1.90 and 0.78 natural-log units per observation for U and V respectively. Paired 95% percentile intervals were [1.23, 2.67] and [0.48, 1.16] using 4,000 resamples of complete seed blocks within the three fixed transfer environments. The field-level V advantage over Laplace was less certain (0.12, interval −0.05 to 0.32). Intervals condition on the fitted models and these environments.

The field-level U discrepancy was concentrated: 24 of 36 transfer exceedances came from environment 3, all on the negative side. For individual tracks the fitted t degrees of freedom were 1.64 and 1.57, with scales 0.68 and 0.64 m/s. The evolving-fast condition had fitted scales of 1.01 and 0.97 m/s compared with 0.54 and 0.51 m/s for transport alone. Even with fast-specific fitting, observed U/V absolute-component exceedances at 10 m/s were 6.49% / 5.77% against predictions of 2.22% / 2.35%. The individual-track rates concern component magnitudes; the Stage 2 gross-error label used the two-dimensional residual norm.

These results support a t density as a descriptive marginal for these baseline LK estimates. Using it to assign gross-error probabilities in new environments would understate the observed risk. A single-stage marginal fit also supplies no direct conditional probability for a track given its neighbourhood.

[Held-out tail figure](../results/stage2_student_errors_v1/tail_calibration.pdf) · [All condition-specific scores and exceedance probabilities](../results/stage2_student_errors_v1/transfer.csv) · [Paired uncertainty](../results/stage2_student_errors_v1/paired_logscore.csv) · [Analysis script](../scripts/stage2_student_errors.py).
