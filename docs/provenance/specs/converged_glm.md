# Converged negative binomial GLM

The model, log link and quadratic coefficient penalty follow
[Love, Huber and Anders (2014)](https://doi.org/10.1186/s13059-014-0550-8).
Both routes estimate the same negative-binomial model with the same ridge.
Compatible accepts the existing IRLS and bounded-optimizer stopping rules.
Converged requires the smooth penalized score to vanish at the reported
coefficients.

## IRLS fixed point

Let `b` be the coefficient vector on the natural-log scale. For sample `i`,
let `mu[i] = offset[i] exp(x[i] b)`, and let `m[i] = max(mu[i], min_mu)`.
The fixed point of the existing weighted least squares update solves

```text
X' [weight[i] m[i] (log(m[i] / mu[i]) + y[i]/m[i] - 1) /
    (1 + dispersion m[i])] - ridge b = 0.
```

In the region where no floor is active, this is the smooth penalized
negative-binomial score. A fixed point with an active floor is an
initial estimate for smooth refinement. An IRLS limit or an unusable
covariance also invokes the existing fallback policy. The matched oracle
always uses the smooth score for the release precision check.

In Converged mode, after the usual deviance rule first passes, transfer
an active-floor row to the smooth solver. For other rows, stop when the
updates are at most eight ULPs in all coefficients or the maximum absolute
update fails to improve over two consecutive iterations. Keep the existing
iteration budget. Compare binary64 values using the ULP of
the coefficient of greater magnitude, including subnormal coefficients.

Very small coefficients can meet that floating-point stopping rule while
roundoff in the fitted means dominates their relative error. After the
stopping rule, if a coefficient has magnitude at most `1e-3`, perform a
local residual correction for the smooth score. Accumulate
the row predictor and score with two binary64 words, using error-free sums
and fused products. Reduce the exponent with a two-word representation of
`log(2)` and sum the Taylor series on an interval of width `log(2)`.
Evaluate the degree-24 Taylor polynomial as its even and odd parts
in `r^2`, each in descending degree order. Add the even result to
`r` times the odd result.
For degree `j`, store the rounded binary64 value of the exact rational
`1/j!` and the rounded residual after subtracting that value from the
rational. This gives the same polynomial as the nested Taylor divisions
using two-word multiply and add operations. The exact truncation error
on the reduced interval is bounded by `exp(abs(r)) abs(r)^25 / 25!`.
The analytic slope is the observed negative-binomial information.
Use the two-word scale factor for predictors, score, curvature and ridge
when the starting coefficients are expressed in log2 units. Solve for a correction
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

Start damped Newton refinement from the existing fallback initializer.
A bounded optimizer can supply a recovery starting point after an
unsuccessful Newton attempt. The IRLS threshold and the bounded search
limits guard those algorithms. Converged Newton iterations stop on the
smooth score, including when a coefficient passes the bounded search
limit. For log2 coefficient
`beta`, use `mu[i] = offset[i] 2^(x[i] beta)`, `L = log(2)` and
`lambda[j] = L^2 ridge[j]`. The gradient and Hessian of the minimized objective are

```text
g = -L X' [weight[i] (y[i] - mu[i]) / (1 + dispersion mu[i])]
    + lambda beta
H = L^2 X' diag(weight[i] mu[i] (1 + dispersion y[i]) /
              (1 + dispersion mu[i])^2) X + diag(lambda).
```

Solve the positive-definite Newton system using Cholesky factorization.
Halve the step when the objective increases or its evaluation leaves the
finite domain. A rounded objective tie may advance when the score decreases.
Calculate the objective change directly between two
points. With `d = L x[i] (beta_new - beta_old)` and
`q = dispersion mu[i] / (1 + dispersion mu[i])`, its mean-dependent term is

```text
(y[i] + 1/dispersion) log1p(q expm1(d)) - y[i] d.
```

For modest steps, evaluate this expression as
`(mu[i] - y[i]) d / (1 + dispersion mu[i])` plus the two second-order
remainders obtained by subtracting the linear term in `expm1` and `log1p`.
Accumulate the weighted change and the difference of the ridge squares in sample
and coefficient order using compensated sums. Use the reported means in the
Converged log-likelihood and in the information for the reported covariance.
The working mean floor still bounds the initial IRLS iterations. Compatible
uses the floored information after fallback and both modes retain the
existing Cook's leverage policy.

For a converged coefficient vector, let `W[i] = w[i] mu[i] / (1 + alpha mu[i])`,
where `mu[i]` is evaluated at that vector. Use the existing covariance
equations `F = X' W X`, `A = F + diag(ridge)`, and
`covariance = A^-1 F A^-1` on the natural-log scale. Convert to log2
as before. This computes uncertainty at the same model parameters as
the coefficients and likelihood. In particular, replacing near-zero
predictions with the working floor can add information on observations
from groups with almost no fitted counts. When the fallback reused
such information, the smooth coefficient and the floored standard
error could produce a small p-value even when the exact information at
the fitted means gave a large p-value.

When a reported mean lies below the IRLS floor, forming the covariance
as two products with the inverse of `F + diag(ridge)` can lose precision
in nearly empty directions. Form the augmented weighted design
`Z = [sqrt(W) X; sqrt(diag(ridge))]` and apply the existing Householder
routine to obtain `Z = Q R`. For column `j`, solve `R' v = e[j]` and
apply the stored reflectors in reverse order to the zero-padded vector
`v`. The top sample rows form column `j` of `Q_data R^-T`. Take
column inner products over those sample rows to obtain the covariance.
This equals `A^-1 F A^-1` and avoids subtracting large terms to get a
small diagonal. Keep ridge rows in the QR and exclude them from the
inner products. Use per-fit scratch, with its allocation reused across genes.
[Householder convention](householder_qr.md)

Estimate the gradient rounding scale for each column from the absolute term
sum and the representable error in the fitted mean. Stop when every
gradient component is within the rounding scale, or the effective Newton
correction is at the representable coefficient limit. Report failure to
converge when the Hessian is singular, the line search cannot improve a result
above rounding level, or the budget is exhausted. Validate on matched fixed
inputs before comparing complete workflows. Include coefficient solutions
beyond the starting bounds and rows below the working-mean floor in the
matched check.

The Newton gradient-rounding test controls score error. In a weakly
identified direction, a small score error can still move a coefficient.
For each coordinate, propagate the per-column score roundoff bounds
through the absolute entries of the inverse observed information.
Use Cholesky solves on scaled unit columns. When the accumulated bound
could exceed `1e-13` of a coefficient's magnitude, apply the two-word
residual correction. Restrict each correction to `1e-10` times the
larger of 1 and that coefficient's magnitude for the ordinary local
correction. In the log2 fallback a larger finite coefficient correction
can still be local when the information is weak in its direction.
Allow it when the natural-log predictor change `log(2) X delta` is at
most `sqrt(binary64 epsilon)` in every sample. The squared predictor
change is then at the binary64 relative rounding scale for the local
Taylor expansion, and the ridge term is quadratic in the coefficients.
Use the same two-word score-improvement and coefficient-rounding
checks for the resulting trial. This safeguard changes neither the
ordinary IRLS correction nor any validation tolerance.

## Significance attribution

For each adjusted p-value threshold crossing, evaluate the same smooth
GLM oracle twice on fixed dispersion and offsets. The first replay uses
the recorded DESeq2 inputs and the second uses the reported Rust inputs.
The first replay isolates the contribution of the GLM solver at DESeq2's
inputs. The difference between the two replay values measures inherited
changes in dispersion and offsets. The second replay also tests actual
Rust coefficients, covariance and the raw Wald probability at its own
inputs.

In the full cohort, recompute the tested gene's Benjamini–Hochberg
adjustment after substituting its Rust p-value into the DESeq2
population. Also substitute its DESeq2 p-value into the Rust
population. These two substitutions test whether either change is
sufficient to cross the threshold. Compute the adjustment as the
minimum of `1` and the rank-scaled probabilities at and after the
tested gene's rank. The fixed precision panel and its inputs stay
intact. [Benjamini and Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

## Starting a replacement refit

The full model in a Converged Cook's replacement refit can start from
the preceding fit for the same gene and design. Convert its reported
log2 coefficients to the natural-log units of IRLS. Use the existing
count-based start when a preceding row is missing, its coefficients
violate the IRLS bounds, or those coefficients give unusable fitted
means with the refit offsets. The refit still solves its own likelihood
with its counts, offsets, weights, dispersions and ridge. The previous
solution only sets the initial iterate. Compatible and the reduced
likelihood-ratio model use their original starting rules.

Check changed-count and newly all-zero rows on a replacement fixture.
Compare fitted coefficients, test probabilities, optimizer routes,
iterations and paired end-to-end times against the existing start
before enabling the new start.
