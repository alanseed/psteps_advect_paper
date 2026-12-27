# Bounded audit of motion interpolation and spectral oscillations

29 November 2026. All times are UTC. This diagnostic investigates whether the
jagged observed spectral quantiles could be caused by an interpolation bug.
It does not alter the database, interpolation implementation, existing beta
analysis, or publication figure.

## Inputs and independent calculation

Use the corrected `syd_2025_matern_ok_motion_v1` archive. Select the available
fields at accepted-vector-count quantiles 0.25, 0.5 and 0.9, before examining
their numerical results:

| UTC field time | Accepted vectors |
| --- | ---: |
| 2025-11-20 08:35 | 64 |
| 2025-10-25 23:55 | 106 |
| 2025-01-06 13:40 | 327 |

Read unchanged accepted sparse locations and physical velocities from the
research database. Verify their payload checksums and each archived dense-field
checksum. Recompute the complete grids using production kriging, and compare
with an independently assembled augmented ordinary-kriging system and direct
Matérn/Bessel correlation evaluation. Production uses GLS means and Cholesky
residual coefficients; the independent system solves jointly for coefficients
and constant means. It bypasses the production covariance lookup table.

## Numerical findings

Across the three full-grid cases:

- Independent direct evaluation and production with lookup disabled agree to
  a maximum absolute difference of $3.65\times10^{-14}$ m/s.
- The largest production lookup-versus-direct difference is
  $4.50\times10^{-6}$ m/s. Relative RMS errors are below $1.24\times10^{-8}$.
- Permuting observation order changes predictions by at most
  $2.49\times10^{-14}$ m/s.
- Swapping location coordinates transposes the output exactly.
- Changing the prediction chunk size from 4096 to 997 makes no difference.
- The archived packed fields match production within 0.005 m/s, their rounding
  tolerance. Packing does not create the spectral oscillations.
- A constant-vector control on a rectangular 20-by-30 grid passes.

The same oscillations are present in the independent full-grid predictions.
These checks find no evidence of a solver, lookup, coordinate-order, chunking
or packing error in this bounded sample. They do not prove correctness for
every possible input or establish the scientific adequacy of the covariance
model and regularisation.

## Known-truth control

Generate one periodic 250-by-250 pair of component fields with a prescribed
power-density exponent $\beta=2.7$. Sample it at the actual 106-vector case's
locations, with no added LK error, and reconstruct with the same Matérn/OK
settings. Both production and the independent direct solve introduce similar
axis-bin oscillations.

| Diagnostic, 10–50 km wavelengths | Truth U | Reconstructed U | Truth V | Reconstructed V |
| --- | ---: | ---: | ---: | ---: |
| Axis-mode share of spectral power | 0.085 | 0.329 | 0.097 | 0.204 |
| Median axis-bin peak above neighbouring-bin interpolation (dB) | -0.08 | 6.06 | -0.33 | 5.10 |
| Opposite-edge jump RMS / adjacent-pixel increment RMS | 1.09 | 81.73 | 0.94 | 36.46 |

The axis-aligned modes comprise 4.44% of the modes in this band. The local-peak
diagnostic subtracts the line between adjacent bins in log frequency and log
power; it is descriptive, not a model fit. The truth and reconstructed grids
use the same native spectral estimator. The independent reconstruction's peak
values differ from production by less than $2\times10^{-6}$ dB.

This is one synthetic realisation and one observation geometry, not a
population validation. It nevertheless demonstrates that noise-free sampling
followed by correctly solved interpolation can generate the pattern, without
LK estimation errors. The finite-domain kriging estimate is smooth but does
not impose periodic agreement between opposite edges. Strong edge differences
relative to interior increments are consistent with axis-aligned Fourier
leakage; alternating radial-bin inclusion of those modes preserves the pattern
across many reconstructed fields. Interpolation smoothness, spatial support,
boundary treatment and radial binning jointly affect the result.

The reconstructed-field beta distribution therefore remains a method-dependent
descriptor, not an independently established latent-motion distribution. Any
alternative spectral preprocessing should be evaluated as a declared
sensitivity analysis; it should not silently replace the established
rainfall-paper estimator merely to make the curve smooth.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
  /home/alanseed/miniconda3/envs/bom_cases/bin/python \
  scripts/audit_motion_interpolation.py
```

The [audit script](../scripts/audit_motion_interpolation.py) reads MongoDB and
the frozen source archive, and writes a new timestamped directory under
`results/`. This run is
`results/motion_interpolation_audit_20261129T015505Z/`, containing `report.json`,
copied audit source and the synthetic truth/reconstruction arrays. All checks
completed successfully. The source archive also retains its earlier separate
six-case, 256-probe and fresh LK/OK verification; this diagnostic adds full-grid
direct-kernel comparisons and spectral controls.
