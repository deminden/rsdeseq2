# Negative-binomial posterior precision in 0.8.0

The Portable replay uses 274 coefficients from the fixed-prior
apeglm captures, including the two GTEx rows whose nuisance modes
were sensitive to the prefit. The independent 100-digit solution uses
the recorded counts, offsets, weights, dispersions and prior scales.
[Numerical specification](../provenance/specs/converged_nb_posterior.md)

| Output | Mode | Median relative error | 99th percentile | Maximum |
| --- | --- | ---: | ---: | ---: |
| 268 nonzero coefficients | Compatible | 1.51e-5 | 1.26e-1 | 35.4 |
| 268 nonzero coefficients | Converged | 1.29e-16 | 2.16e-13 | 2.20e-13 |
| 252 Laplace standard deviations | Compatible | 3.46e-6 | 4.14e-1 | 7.28 |
| 252 Laplace standard deviations | Converged | 1.27e-16 | 5.86e-14 | 7.39e-14 |

Converged's maximum absolute error on the six analytically zero modes
is `4.99e-17`. All tested modes and SDs satisfy the precision gate.
[Three-way comparison](../data/precision_apeglm.tsv)

On row 3 (zero-based) of the narrow-prior fixture, Compatible
and apeglm reach a mode at about `0.578046` for the effect coefficient.
Converged reaches the second mode at `0.0159007`. In the 100-digit
calculation this central mode has a log posterior higher by `0.575747`.
Across the panel, 214 coefficient values for 110 row and fixture
pairs move by more than `1e-6` in natural log units.
[All reported mode changes](../data/precision_apeglm_mode_changes.tsv)

Reproduce the fixture with
`python3 scripts/oracle/negative_binomial_posterior.py` and the tables
with `python3 scripts/validation/check_apeglm_precision.py --output-dir docs/data`.
The fixed-prior comparison isolates the mode optimizer from prior
scale estimation.
