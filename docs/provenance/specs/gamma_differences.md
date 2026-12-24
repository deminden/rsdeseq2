# Specification for gamma-family differences at integer offsets

The inputs are a positive finite binary64 shape `a` and an integer count
`y`. Write `G(a,y) = ln Gamma(a+y) - ln Gamma(a)`, `D = dG/da`, and
`T = dD/da`. The output is zero when `y = 0`. Invalid shapes produce NaN.
The numerical gate covers `1e-8 <= a <= 1e12` and `0 <= y <= 1e9`.

## Finite recurrence

Repeated application of the gamma and digamma recurrences gives
`G = sum(ln(a+k))`, `D = sum(1/(a+k))`, and
`T = -sum(1/(a+k)^2)` over `0 <= k < y`. Use compensated accumulation.
Carry the residual of `a+k` into the recurrence term and use fused
multiply-add to compensate reciprocal and square rounding.

The sole cancellation in the log recurrence occurs when `a < 1` and
the sum is small in magnitude. In that case compute the rising factorial in
three binary64 components. Fused multiply-add gives each rounded
product's residual and error-free two-sum propagates the addition
residuals. Near one, take `ln_1p(product - 1)` after subtracting one
from the expansion. Farther away, use the logarithm of the leading
component plus the first-order residual correction.

## Long counts

Advance the lower endpoint to `b >= 16` using the finite recurrence,
leaving an integer distance `n = a+y-b`. Set `x = n/b`,
`L = ln_1p(x)`, `h = 1/(1+x)` and `q = n/(b+n)`.
For powers in Stirling's series use

```text
P(j) = b^(-j) q (1 + h + ... + h^(j-1))
```

which is `b^(-j) - (b+n)^(-j)`. With `c_j = B_(2j)/(2j(2j-1))`,
subtract the Stirling series symbolically before evaluating:

```text
G_tail = n ln(b) + (n-1/2)L + b(L-x) - sum(c_j P(2j-1))
D_tail = L + P(1)/2 + sum(B_(2j)/(2j) P(2j))
T_tail = -P(1) - P(2)/2 - sum(B_(2j) P(2j+1))
```

The truncation uses the first eight Bernoulli terms. Evaluate `L-x`
with the existing stable logarithmic remainder.

The score also uses the integral remainders `J = ln_1p(y/a) - D`
and `K = T + 1/a - 1/(a+y)`. In the finite recurrence, writing
`s = 1/(a+k)`, the respective terms are `log1pmx(s)` and
`-s³/(1+s)`. For the tail, `J = -P(1)/2 - sum(B_(2j) P(2j)/(2j))`
and `K = -P(2)/2 - sum(B_(2j) P(2j+1))`. The integrals telescope
across the shift, so add the head and tail without another correction.

## Negative-binomial kernel and derivatives

Set `r = 1/alpha`, `v = mu/r`, and `q = v/(1+v)`. Omit terms that
are independent of dispersion. Near the Poisson limit, compute
`G(r,y) - y*ln(r)` directly using `sum(ln_1p(k/r))` or the centered
Stirling expression. Then the likelihood kernel is that centered
gamma difference minus `(r+y)*ln_1p(v)`. Away from the Poisson limit
use the ordinary gamma difference and the same log-mean terms.

When the count and mean are close in the logarithmic mean term, let
`d = (y-mu)/(r+mu)`. The identity
`ln_1p(v) = ln_1p(y/r) - ln_1p(d)` gives the score and curvature.

```text
S = r (J - log1pmx(d))
Curvature = -S + r (r K + d² / ((1+v)(1+d)))
```

Use this form for `abs(d) <= 0.5`. It covers the small-dispersion
limit and tightens the scale used to estimate score rounding error
during root refinement for high counts.
Otherwise evaluate the equivalent direct score
`r*(ln_1p(v)-D) + (y-mu)/(1+v)` and differentiate that expression.
Leave Compatible arithmetic and reduction order intact. Apply the
same Converged kernel to the MAP likelihood before adding the prior.
When used for a GLM log likelihood, retain the terms independent of
dispersion that are needed to recover the full log probability.

## Acceptance

Compare binary64 results to directly evaluated log-gamma and
polygamma differences from the multi-precision oracle. Include both
sides of the recurrence cutoff, shape shifts, adjacent inputs around
log-gamma zeros, and the range limits. The ULP distance must be at
most two. At `y = mu = 1` and `log(alpha) = -25`, the score must
match the oracle to 12 significant digits with the same sign.

- [DLMF 5.5, Gamma and digamma recurrences](https://dlmf.nist.gov/5.5)
- [DLMF 5.11, Stirling series and remainder bounds](https://dlmf.nist.gov/5.11)
- [DLMF 5.15, polygamma derivative and recurrence](https://dlmf.nist.gov/5.15)

## Reusing repeated counts during a dispersion solve

The gamma-family terms depend only on the inverse dispersion and the
integer count. During each Converged solve, sort the counts with their
sample indices and assign repeated counts to slots. The likelihood,
score and curvature request the same scalar functions as before.
A slot is valid only for the exact binary64 inverse dispersion that
produced it. The centered and ordinary functions occupy separate slots
because the centered functions cancel terms before rounding.

Read the terms in the original sample order and keep the weighted
accumulation unchanged. A gene with unique counts skips the cache.
The count assignment and values belong to the solve, so neither the
ordering nor the cache contents depend on the worker count. Retain the
scalar evaluation when the optional cache allocation fails.

The dispersion workspace retains storage for the ordered samples,
sample-to-slot indices and gamma-family slots. Each solve clears the
active lengths before assigning slots and initializes the slots from the
new counts. Only storage capacity persists between genes. After warming
at a given sample count, preparation and reuse at that size or smaller
require zero allocations. Check a second gene with a different
sample-to-slot mapping and the same inverse dispersion to detect stale
values. Verify both Portable manifests.

## Recurrences shared between counts

For counts up to 32, and for the shift to the asymptotic range of larger
ones, each function sums a recurrence from step zero. At one inverse
dispersion, the sum for a count is therefore a prefix of the sum for any
larger count. Every evaluation keeps one compensated sum per function,
extends it when a larger count asks for more steps, and stores the value
after every step. The first nonfinite term or partial sum is the value of
all later steps, as in the scalar recurrence.

The log-gamma difference replaces small totals at shapes below one with
the logarithm of a product. Apply that rule to the stored value and keep
the product for its count.

The asymptotic range starts at the same shifted shape for every count.
Its coefficients, powers of the inverse shape and the logarithm of the
start are calculated once per evaluation. The remaining factors depend on
the count and are evaluated as before.

Check every function bit for bit against the scalar evaluation for counts
in any order, on both sides of the cutoff, and for subnormal, large, zero
and NaN shapes. Check exact Portable fit output.
