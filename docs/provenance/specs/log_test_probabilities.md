# Log probabilities for inference

Optional `log_pvalue` and `log_padj` columns use natural logarithms.
They follow the same test, threshold, missing-value, Cook's filtering and
independent-filtering rules as the existing columns. The optional columns
are available with either precision mode. Default result outputs retain
their present arithmetic and column set.

## Raw probabilities

For a standard normal tail, use the existing normal log survival function.
Its far-tail evaluation follows the error-function expansion.
[NIST DLMF §7.12](https://dlmf.nist.gov/7.12)

For Student's t, let `x = df / (df + q²)`. The upper tail for nonnegative
`q` is one half of `I_x(df/2, 1/2)`. Use the same incomplete-beta
series or continued fraction as the ordinary tail, retaining the logarithm
of its prefactor and adding the logarithm of the positive factor.
For the large-degree-of-freedom integral, keep the full log-density
exponent and take the logarithm of the scaled positive integral. Near a
probability of one, use the directly evaluated complementary tail and
`log1p`. [NIST DLMF §8.17](https://dlmf.nist.gov/8.17)

For LRT, the chi-square survival probability is `Q(df/2, statistic/2)`.
Evaluate the upper-tail continued fraction on the log scale as its
logarithmic prefactor minus the logarithm of its denominator. On the
near-mean uniform-expansion branch, scale both terms by the same normal
tail exponent before combining them. Use the directly evaluated lower
tail and `log1p` wherever the survival probability is near one.
[NIST DLMF §8.9](https://dlmf.nist.gov/8.9)
· [NIST DLMF §8.12](https://dlmf.nist.gov/8.12)

Apply the existing Wald alternatives to the same shifted statistics and
degrees of freedom. Compose sums by adding the larger log value to
`log1p(exp(smaller - larger))`. Multiply a tail by two by adding
`log(2)`. Clamp log probabilities above zero to zero. A test whose ordinary
probability underflows retains a finite log value when the mathematical
probability is positive and its logarithm is representable.

The UPSHOT normal alternative averages the upper tail over the interval
between the two shifted statistics. Integrate with
`F(q) = phi(q) - q Q(q)`, evaluating the difference of integrated tails
on the log scale. For positive far-tail arguments, substitute
`t = q (z - q)` in the integral for `F` and expand
`exp(-t² / (2 q²))`. The resulting prefactor is `phi(q)/q²` times the
series with coefficients `(-1)^k (2k+1)!! q^(-2k)`. Stop before terms
grow or after reaching rounding resolution. For narrow intervals, use
four-point Gauss–Legendre quadrature on the average of the upper tail.
[NIST DLMF §3.5](https://dlmf.nist.gov/3.5)

## Adjustment

Sort the selected finite log p-values in ascending order, with
`-infinity` retained as a true probability of zero. For ascending rank
`i` and the existing adjustment population size `m`, compute
`min(0, log_p[i] + log(m) - log(i))`. Scan in descending rank order,
taking the running minimum. Place each value at its original row index
and preserve the existing missing and independent-filtered rows.
[Benjamini and Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

Compare directly with arbitrary-precision log tails through probability
`1e-10000`. The gate is `1e-13` relative error on nonzero log
probabilities. The grid includes near-one probabilities, underflow of the
ordinary tails, transitions between the numerical methods, and tied or
filtered inputs to adjustment.
