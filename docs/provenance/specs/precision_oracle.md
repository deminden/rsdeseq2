# Specification for the negative-binomial precision oracle

The development oracle evaluates the published negative-binomial model at
arbitrary precision. It takes explicit inputs for each stage so that a result
can measure the stage's own error with its inputs held fixed. The default
working precision is 80 decimal digits and the minimum is 60. Counts enter as
integers and other numerical values enter as decimal strings.

The model, dispersion trend and prior follow equations (1), (2), and (5)–(9)
in Love, Huber and Anders (2014). The dispersion adjustment is the
Cox–Reid adjustment in equation (7). The score expressions below are
derivatives of those equations. The precision oracle is independent of the
Rust fit routines and of the R reference outputs.

## Input and output

Given a row of counts `y`, a design matrix `X`, positive per-sample offset
multipliers `o`, and optional nonnegative observation weights `w`, the oracle
returns the following stage outputs as decimal strings.

- Gene-wise and MAP dispersion at given preliminary means and dispersion
  bounds. The MAP stage also takes the trend value and the log-dispersion prior
  variance. Return each optimum's route and number of stationary points found.
- Fixed-dispersion GLM coefficients on the natural-log scale, fitted means,
  coefficient covariance, and full deviance `-2 log L`. The caller provides
  the dispersion and nonnegative ridge penalties. A separate information floor
  can be supplied for a conditional comparison to reported standard errors.
- Wald contrast estimate, standard error, statistic, and natural-log p-value
  for a supplied contrast vector. If given a nested reduced design and its
  ridge, also return its GLM fit and the likelihood-ratio statistic and log
  p-value. Full and reduced fits use the same dispersion.

Omitted observation weights are all one. Reject mismatched dimensions,
nonfinite entries, a rank-deficient information matrix, and any nonconvergent
solve. Keep all-zero genes in the panel metadata and label stage outputs that
the analysis does not estimate for those genes.

## Fixed-mean dispersion

Let `a = exp(t)`, `r = 1/a`, and `v = a mu`. The negative-binomial log
probability of an integer count at a fixed positive mean is

```text
L_nb(y, mu, a) =
    logGamma(r + y) - logGamma(r) - logGamma(y + 1)
    + y log(v) - (r + y) log1p(v)

d L_nb / d t =
    r [log1p(v) - (digamma(r + y) - digamma(r))]
    + (y - mu) / (1 + v)
```

In the Cox–Reid term, select the supplied design rows above the observation
weight threshold, remove columns that are zero on those rows, and set
`b = mu/(1 + v)` and `q = v/(1 + v)` on the selected rows. Each likelihood
term still uses its own observation weight. The information matrix and
its derivative give the adjusted objective and score.

```text
I = X' diag(b) X
J = X' diag(b q) X
L_cr(t) = sum(w L_nb) - log(det(I))/2
L_cr'(t) = sum(w d L_nb / d t) + trace(solve(I, J))/2
```

When the Cox–Reid adjustment is disabled, omit the determinant and trace.
For a supplied prior with centre `m = log(trend)` and variance `s2`, add
`-(t-m)^2 / (2 s2)` to the objective and `-(t-m)/s2` to its score. Use the
assigned closed log-dispersion interval. Evaluate both endpoints and search
for every sign change of the analytic score on an evenly spaced grid. Refine
each interval while retaining its bracket and compare the objective at all
candidates. Report whether the chosen point is a lower bound, an upper bound,
or an interior root. Endpoint signs alone do not rule out an interior optimum.

The grid searches for sign changes rather than proving their absence. Audit
the selected optimum with a finer grid and increased arithmetic precision on
the panel. Check score residuals and one-sided endpoint signs. Compare scores
with numerical differentiation in small fixtures that exercise the weighted
adjustment and the prior.

## Fixed-dispersion GLM

Let `eta = X beta` and `mu = o exp(eta)`. The maximized objective is the
weighted negative-binomial likelihood plus a diagonal ridge penalty.
The gradient and the negative Hessian are

```text
L_beta = sum(w L_nb(y, mu, a)) - sum(lambda beta^2)/2
g = X' [w (y - mu) / (1 + a mu)] - diag(lambda) beta
H = X' diag(w mu (1 + a y) / (1 + a mu)^2) X + diag(lambda)
```

Use damped Newton updates with an objective check until the coefficient
correction is below the requested accuracy. Evaluate the objective gain
directly. For a predictor change `d = X delta`, the logarithm in the changed
negative-binomial term is `log1p(q expm1(d))`, where
`q = a mu / (1 + a mu)`. The linear term changes by `y d` and the
ridge contribution changes by `-sum(lambda delta (beta + delta/2))`.
This expression evaluates small accepted gains without subtracting two
rounded totals. Compute the deviance from the unpenalized
log probability at the solution. A mean floor used by a working-weight
implementation is a numerical policy. Report when it would bind, alongside
the solution for the published log link.

For the coefficient covariance, form the Fisher information `F` from
`w mu / (1 + a mu)`. If an information floor is specified, use
`max(mu, floor)` in this expression only. The covariance of the linearized
ridge estimate is `A F A'` with `A = (F + diag(lambda))^-1`. This follows
by propagating the covariance of the score through the regularized solve.

## Tests and log tails

For a Wald contrast `c`, compute `c' beta` and `sqrt(c' Cov c)`. Their
ratio is the signed statistic `z`, and the two-sided log p-value is
`log(erfc(abs(z)/sqrt(2)))`. Coefficients and standard errors can both be
divided by `log(2)` for comparison with outputs reported on the log2 scale.

For the nested model test, let `d = 2 (L_full - L_reduced)` using the
unpenalized log likelihoods and `k` be the positive difference in design rank.
Report `d` and the natural log of the upper regularized incomplete gamma
at shape `k/2` and argument `max(d, 0)/2`. When a penalty is supplied,
the sign of the likelihood difference can be affected by the penalty.

Verify the independent oracle against intercept-only problems with known
coefficients, a one-column Cox–Reid determinant, and equal-model likelihoods
on the positive-degree-of-freedom tail calculation. Retain the decimal
solutions in the generated oracle panel so that neither display rounding
nor underflow in binary64 erases the reference.

## GTEx panel

The selection contains 2,000 distinct gene identifiers. Use the committed
512-gene compact selection in the blocked condition contrast and retain every
distinct contrast–gene pair named as a maximum in the committed dispersion
comparison. If the same gene is a maximum in several contrasts, keep the
separate cases for that gene. Record each selection reason.

Fill the remaining slots from the full blocked-condition counts. Stratify
unselected genes by the number of decimal digits in the total count and
whether expression is absent, present in up to one tenth of samples, present
in up to half, or present in more than half. Order each stratum by a SHA-256
hash of a fixed selection seed and gene ID. Visit strata in round-robin
order. Assign each newly selected gene a contrast by rotating through the
11 frozen designs. Verify the input and reference hashes before fitting.

The R observation script records preliminary means, iteration metadata,
size factors, and the dispersion prior for the selected cases. It fits the
full cohort to preserve size-factor and trend inputs, then exports only
the selected rows. The new observations are written separately from the
frozen reference and include the session identification.

The Rust observation program uses the public analysis entry point on the
same full count and design tables, once stopping after MAP for preliminary
means and once completing the Wald test. It writes the fitted outputs
without changing the analysis options used by the frozen comparison.

For the conditional baseline, supply the observed preliminary means and
parametric-trend prior to the dispersion equations and the observed final
dispersion to the GLM. Use the same offset vector for both model fits.
The reduced design omits the last, tested column. Apply the default
ridge of `1e-6` on log2 coefficients. On the oracle's natural-log scale,
the penalty precision is `1e-6 / ln(2)^2`. Apply this conversion to both
models and record the effect of the 0.5 information floor on the
covariance. The panel output stores provenance
hashes of the selection and stage inputs. Each nonzero row is solved twice
with different decimal precisions and dispersion grids. Compare the chosen
routes and values to at least 40 decimal places on the natural output scale.

## References

- [Love, Huber and Anders (2014), Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8)
- [Cox and Reid (1987), Parameter orthogonality and approximate conditional inference](https://doi.org/10.1111/j.2517-6161.1987.tb01422.x)
