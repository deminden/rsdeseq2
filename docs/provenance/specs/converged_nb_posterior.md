# Converged negative-binomial posterior modes

The model is the negative-binomial log-link likelihood with fixed
dispersion and independent zero-centred Cauchy or Gaussian coefficient
priors. Keep the existing observation weights, offsets, adaptive
prior parameters and initial optimization routes. The optional
Converged iteration polishes the same posterior mode.
[Zhu, Ibrahim and Love (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581436/)

For a count `y`, size `r = 1/dispersion`, linear predictor `eta`,
and `c = eta - log(r)`, let `p` and `q` be the logistic probabilities
of `c` and `-c`, evaluated from a single nonpositive exponential.
Apart from constants independent of the coefficients, each negative
log-likelihood term is

```text
r log(1 + exp(c)) + y log(1 + exp(-c)).
```

Its predictor derivative is `r p - y q` and its predictor curvature is
`(r + y) p q`. Multiply by the observation weight and the design row
or its outer product to obtain the score contribution and Hessian.
Evaluate the two softplus terms without overflow and sum the score with
compensation. The Cauchy prior of scale `s` adds
`2 beta/(s²+beta²)` to the score and
`2(s²-beta²)/(s²+beta²)²` to the Hessian diagonal.
For a Gaussian nuisance prior the contributions are `beta/s²` and
`1/s²`. A Cauchy derivative uses beta and scale divided by their
larger magnitude before squaring.

Use the existing optimizer result as the starting point. When the
compiled opposite-start check finds distinct candidates, refine both
and retain the better stationary solution. If a candidate extends past
the inflection point of a Cauchy prior, also try the centre of its prior
with the current nuisance coefficients. This covers the central basin
when the local optimizer starts in a separate tail basin. A row with
zero effective observation weight has its analytic prior mode.
For an explicitly bounded
optimizer, stop at a boundary only when the projected score satisfies
the sign condition. Solve the Newton system on the free coordinates.
If the analytic Hessian is indefinite, increase a diagonal damping
until the solver supplies a descent direction. Halve the step until
it improves the objective, or until a tied rounded objective has a
smaller score. Terminate when the projected score is at its estimated
rounding level, or when the proposed step cannot change the
coefficients. Retain the best accepted solution and record failures to
reach the stopping criterion through the convergence code. Use the
analytic Hessian at the resulting mode for the Laplace covariance.

Generate a 100-digit oracle from the objective and gradient, with
several starts for ambiguous Cauchy modes. Compare modes at
`1e-10` relative on the selected panel. A mode that is exactly zero
by data symmetry or zero observation weight is checked to eight
machine epsilons in absolute terms. Preserve Compatible modes,
convergence decisions and finite-difference covariance. The generic
user-supplied likelihood and the beta-binomial methods keep their
existing derivative rules.
