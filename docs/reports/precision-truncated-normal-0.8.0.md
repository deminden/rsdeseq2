# Truncated Gaussian posterior moments in 0.8.0

The Portable comparison uses 487 intervals with independent 100-digit
normal tail and moment calculations. The cases include both tails,
one-sided truncation, intervals as narrow as `2^-29` standard errors,
and asymmetric limits around the location. The acceptance threshold
is `1e-10` relative for each mean and variance.
[Numerical specification](../provenance/specs/converged_truncated_normal.md)

| Output | Mode | Median relative error | 99th percentile | Maximum | Maximum ULP |
| --- | --- | ---: | ---: | ---: | ---: |
| Mean | Compatible | 6.76e-17 | 3.25e-13 | 3.86e-13 | 1,736 |
| Mean | Converged | 3.29e-17 | 2.17e-16 | 5.91e-16 | 5 |
| Variance | Compatible | 2.37e-15 | 2.99e-4 | 2.99e-4 | 1.88e12 |
| Variance | Converged | 5.25e-16 | 2.68e-15 | 2.68e-15 | 24 |

The largest Compatible variance error occurs on the interval
`[2.25, 2.25025]` with location `0.25` and standard error `0.125`.
Converged passes the acceptance threshold on every case.
[Absolute, relative and ULP metrics](../data/precision_truncated_normal.tsv)

The original half-uniform fixture at observation `-40` and standard
error `0.15` places all representable posterior mass on `[-3,0]`.
Its oracle posterior SD is `0.0006080781280583807` and the R ashr
capture gives `0.0006100314077021023`, a relative error of `0.003212`.
Both Portable modes agree with the oracle within one ULP for this
particular SD. The plan's approximate SD of `0.000536` is reproduced
by the separate positive interval `[2,100]` with the same observation
and standard error. Its oracle SD is `0.0005356937882296428`.

The truncated-normal prior test also conditions a normal prior with
mean zero and SD one on `[2,100]`. Converged keeps finite probability
mass and agrees with the oracle SD of `0.0005351200290243953` within
the same relative gate.

Reproduce the metrics with
`python3 scripts/validation/check_truncated_normal_moments.py`.
The 100-digit fixture comes from
`python3 scripts/oracle/truncated_normal_moments.py`. The two host math
profiles are outside the Portable precision measurements.
