# Converged negative binomial GLM

The model, log link and quadratic coefficient penalty follow
[Love, Huber and Anders (2014)](https://doi.org/10.1186/s13059-014-0550-8).
Two existing fit routes use different estimating equations. The Converged
stopping rules below preserve the route, mean floor, likelihood and ridge of
each route. Compatible retains the existing stopping behavior.

## IRLS fixed point

Let `b` be the coefficient vector on the natural-log scale. For sample `i`,
let `mu[i] = offset[i] exp(x[i] b)`, and let `m[i] = max(mu[i], min_mu)`.
The fixed point of the existing weighted least squares update solves

```text
X' [weight[i] m[i] (log(m[i] / mu[i]) + y[i]/m[i] - 1) /
    (1 + dispersion m[i])] - ridge b = 0.
```

In the region where no floor is active, this is the smooth penalized
negative-binomial score. The oracle solves the floored equation for IRLS
comparisons and records separately when the smooth score has a different root.
The floor can create a locally flat direction with a small ridge, where
successive coefficients can improve slowly even when the deviance has
stabilized.

In Converged mode, after the usual deviance rule first passes, stop when the
updates are at most eight ULPs in all coefficients or the maximum absolute
update fails to improve over two consecutive iterations. Keep the existing
iteration budget and fallback policy. Compare binary64 values using the ULP of
the coefficient of greater magnitude, including subnormal coefficients.

Very small coefficients can meet that floating-point stopping rule while
roundoff in the fitted means dominates their relative error. After the
stopping rule, if a coefficient has magnitude at most `1e-3`, perform a
local residual correction for the same fixed-point equation. Accumulate
the row predictor and score with two binary64 words, using error-free sums
and fused products. Reduce the exponent with a two-word representation of
`log(2)` and sum the Taylor series on an interval of width `log(2)`.
Refine a binary64 logarithm by adding `(x - exp(log(x))) / exp(log(x))`
when the floored score needs logarithms. The analytic slope is the
observed negative-binomial information above the floor and
`weight[i] m[i] / (1 + dispersion m[i])` below it. Solve for a correction
in the existing local positive-definite system. If the correction is
unavailable, keep the IRLS iterate. Accept a rounded candidate when its
score improves and discard any correction that leaves the range of a
local rounding correction. When rounding the larger coefficients dominates the
score, accept a corrected vector whose score is within the bound obtained from
the largest information-matrix entry and the sum of coefficient ULPs. The
matched oracle uses the binary64 inputs
of the production solve when assessing coefficients sensitive to input
rounding.

## Smooth fallback

Use the existing bounded starting point followed by damped Newton refinement
of the same smooth penalized negative-binomial objective. For log2 coefficient
`beta`, use `mu[i] = offset[i] 2^(x[i] beta)`, `L = log(2)` and
`lambda[j] = L^2 ridge[j]`. The gradient and Hessian of the minimized objective are

```text
g = -L X' [weight[i] (y[i] - mu[i]) / (1 + dispersion mu[i])]
    + lambda beta
H = L^2 X' diag(weight[i] mu[i] (1 + dispersion y[i]) /
              (1 + dispersion mu[i])^2) X + diag(lambda).
```

At a coefficient bound, hold that coordinate fixed if the gradient points
outside the feasible region in the descent direction. Solve the remaining
positive-definite Newton system using Cholesky factorization. Halve the step
when the objective increases. A rounded objective tie may advance when the
projected score decreases. Calculate the objective change directly between two
points. With `d = L x[i] (beta_new - beta_old)` and
`q = dispersion mu[i] / (1 + dispersion mu[i])`, its mean-dependent term is

```text
(y[i] + 1/dispersion) log1p(q expm1(d)) - y[i] d.
```

For modest steps, evaluate this expression as
`(mu[i] - y[i]) d / (1 + dispersion mu[i])` plus the two second-order
remainders obtained by subtracting the linear term in `expm1` and `log1p`.
Accumulate the weighted change and the difference of the ridge squares in sample
and coefficient order using compensated sums. Use the existing fitted mean,
covariance, Cook's leverage and output policies.

Estimate the gradient rounding scale for each column from the absolute term
sum and the representable error in the fitted mean. Stop when every projected
gradient component is within the rounding scale, or the effective Newton
correction is at the representable coefficient limit. Report failure to
converge when the Hessian is singular, the line search cannot improve a result
above rounding level, or the budget is exhausted. Validate on matched fixed
inputs before comparing complete workflows.
