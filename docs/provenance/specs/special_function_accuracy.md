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
