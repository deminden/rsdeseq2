# Binary64 special-function accuracy checks

The Portable profile is the subject of the sweep. Generate each input as a
binary64 value and lift that exact value to multiple precision before applying
the reference formula. Round the reference result to binary64 once. Compare
nonzero results by ordered representable values, treating signed zeros as the
same point for distance. Check domain errors and infinities by their expected
category.

The gamma, log-gamma and digamma definitions come from DLMF §5.2. The real
log-gamma reference takes the logarithm of the magnitude for negative
arguments in its domain. Trigamma is the first derivative of the digamma.
For the incomplete gamma evaluate the lower and upper integrals directly
on their respective sides. Use the regularized beta integral for F and
Student quantiles and tails, including the complement where appropriate.
Compute normal tails using the complementary error function. Invert a
distribution in its smaller tail to avoid losing the probability to
subtraction. [Gamma and psi functions](https://dlmf.nist.gov/5.2)
· [Polygamma functions](https://dlmf.nist.gov/5.15)
· [Incomplete gamma](https://dlmf.nist.gov/8.2)
· [Incomplete beta](https://dlmf.nist.gov/8.17)
· [Error functions](https://dlmf.nist.gov/7.2)

For `expm1mx` and `log1pmx`, use the corresponding Taylor series with
terms of degree at least two near zero. The expression-level functions
`language_exp`, `language_log1p` and `language_expm1` have their own
documented first-order behavior, which the oracle checks on the specified
small-argument branches.

Sample binary exponents across the subnormal and normal ranges, the
neighbors of integer poles and zeros, the neighbors of switching points,
the angular range-reduction domain, and the interiors and extreme edges
of each probability domain. Include paired shapes and arguments near
distribution transitions. Use sufficient precision to evaluate the
smallest inputs and tails without cancellation. Re-evaluate the rounded
references at increased precision and reject any whose rounding changes.

Limits are one unit in the last place for elementary functions and two
for the gamma family and distribution tails. A documented exception
must identify the operation and exact arguments, record the observed
error, and explain the limitation. Compare the reduced grid in CI
against the same limits and the recorded maximum errors for individual
exceptions. Run the broader grid for release validation.

## Large normal-density arguments

The standard normal density decreases with the magnitude of its argument.
At magnitude 39 its logarithm is below `-760`. The logarithm of half the
least positive binary64 value is `-1075 log(2)`, about `-745.13`.
Return zero at and beyond magnitude 39, before splitting the square.
This keeps the rounded result at zero for finite arguments whose square
overflows, while retaining the existing computation in the representable
range. NaN propagates.

## Gamma-family and chi-square corrections

The positive digamma trial used the common root-centered evaluator on
the positive domain. It retained the sign and precision of small values
near the positive zero. The change needs to preserve the ranking of
nearly equal beta-binomial posterior tail probabilities used for s-values.

The trigamma trial retained the recurrence for arguments below 8 and
used the asymptotic expansion
`1/z + 1/(2 z²) + sum(B[2k] / z^(2k+1))` through `B[24]`.
The Bernoulli polynomial at the shifted argument `z` was evaluated in
`z^-2`. For positive `z >= 8` the next term has magnitude below
`6e-19`. The expanded series changed the dispersion-prior fit and
requires the eleven-contrast compatibility gate before adoption.
[Polygamma recurrence and expansion](https://dlmf.nist.gov/5.15)
· [Bernoulli numbers](https://dlmf.nist.gov/24.2)

In chi-square quantile inversion, evaluate the lower incomplete gamma
ratio directly when bracketing a lower tail. At large degrees of freedom
the upper tail can round to one even when the lower tail is representable.
Subtracting that binary64 upper tail would push the inversion onto the
wrong part of the distribution. Keep the existing large-shape upper-tail
evaluation for upper-tail requests.
[Incomplete gamma ratios](https://dlmf.nist.gov/8.2)

### Gamma near the binary64 range limits

Portable evaluates the mathematical gamma function at the range limits.
For positive arguments below the host gamma overflow guard, use
`Gamma(x) = Gamma(1+x)/x`. The omitted constant Laurent term and all
successive terms are far below one ULP there, so return the rounded
reciprocal. At large positive arguments let the scaled recurrence
overflow on its final division. The function is already above the
binary64 limit at 172 and increasing there.

For negative nonintegers below the host underflow guard, use the same
recurrence with an initial product of `2^-128`. Evaluate the quotient
before restoring that scale to keep the very small results representable.
At and below -185, reflection bounds the magnitude below half the smallest
subnormal. The sine magnitude is at least twice the distance to the
nearest integer, and a binary64 noninteger there is at least `2^-45`
away from that integer. Use the sign of the reduced sine for zero.
The host profiles keep their observed R range guards.
[Gamma recurrence and reflection](https://dlmf.nist.gov/5.5)
