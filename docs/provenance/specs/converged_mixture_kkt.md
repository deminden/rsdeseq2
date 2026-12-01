# Converged finite-mixture proportions

The convex fit minimizes the negative log likelihood with weights on
the probability simplex. With row-normalized component densities
`L[i,j]`, observation weights `a[i]`, Dirichlet pseudo-counts
`b[j] = dirichlet[j] - 1`, total mass `N` and the selected likelihood
offset `tau`, the objective on the simplex is

```text
F(w) = -(sum_i a[i] log(dot(L[i], w) + tau)
          + sum_j b[j] log(w[j] + tau)) / N
w[j] >= 0, sum_j w[j] = 1.
```

Differentiate this expression for the gradient and Hessian. The
gradient includes an arbitrary common additive constant because every
feasible direction sums to zero. At an optimum the gradient is
constant on positive weights and is at least that constant on zero
weights. Report the maximum positive-weight gradient minus the minimum
gradient over every weight, together with the simplex feasibility
error. Their maximum is the residual. Converged requires it to be at
most `1e-10`. Report the residual at the actual normalized weights
returned to the caller. Variational Bayes uses posterior
concentrations and a different objective.

Start from the existing normalized optimizer result. Retain the
requested likelihood offset and pseudo-counts. Use the analytic
Hessian of the full likelihood, even when the initial optimizer uses
a low-rank approximation. Positive components and the lowest-gradient
component define the current face. Eliminate the sum constraint with
directions `e[j]-e[k]`, where `k` is a largest positive component.
Solve the positive-definite reduced Hessian system for a descent step.
If the system is singular or its direction cannot move into the
simplex, transfer mass from the highest-gradient positive component to
the lowest-gradient component.

Limit a Newton step to one or the first boundary, whichever comes
first. Minimize along that direction by solving for zero directional
derivative if the derivative crosses zero, and otherwise take the
limiting step. The derivative is nondecreasing. Compute it from the
likelihood's directional changes and the analytic one-dimensional
curvature, using the existing bracketed root solver. Treat a boundary
where a positive-weight term has zero mass as a positive infinite
directional derivative. Retain the current feasible solution if the
iteration budget expires, and report its residual and convergence
status.

Compatible keeps its existing optimizer weights, stopping diagnostics
and tie handling. Tests use analytically tractable interior and
boundary solutions, weighted observations with pseudo-counts and an
offset, and identical columns that give a singular Hessian.

[Kim, Carbonetto, Stephens and Anitescu (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7986967/) ·
[Boyd and Vandenberghe, Convex Optimization](https://stanford.edu/~boyd/cvxbook/)
