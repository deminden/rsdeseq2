# Specification: shared terms and plain loops in the fits

Status: own design. Every rule below keeps the arithmetic operations of the
scalar calculation and the order of its sums, so results keep their bits.

## Plain loops with a checked replay

Fitted means, working weights, likelihoods, crossproducts, leverages, base
statistics and the refit objective are calculated without a check after each
operation, which lets the compiler use vector instructions. The inputs are
checked for their domain in a pass of their own, and the completed sums for
finiteness: a nonfinite intermediate stays nonfinite through later additions
and multiplications. Operations that could hide one, such as the reciprocal of
an infinite denominator, need an explicit bound first. On any failure, repeat
the calculation with the checked loop, which names the first failing sample.

Terms can be calculated in blocks, but are added in sample order.

## Terms shared between the counts of a gene

At one dispersion, a gamma term depends on the count alone. For Compatible
fits under the Portable profile, list the distinct counts of a gene once:
counts below 64 in ascending order, each larger count on its own. Every
evaluation calculates the log-gamma, digamma or centred gamma terms of the
list, in blocks of eight, and each sample reads its term. Blocks use the
operations of the scalar functions; a series runs until its last lane has
converged, and a converged lane keeps its value.

## Terms shared between evaluations

- The line search takes a slope where it has just evaluated the objective.
  Both use `ln(1 + mu * alpha)` and the Cox-Reid weights, which are kept with
  the exact binary64 dispersion they belong to.
- The final log likelihood of a coefficient fit is that of its last step when
  no mean lies at the floor.
- The refit optimizer evaluates the objective and its gradient at the same
  coefficients. They share the linear predictors and means, compared by bits.
  Parts of the log probability without the mean are calculated once per gene.

Each worker owns this storage and clears it for every gene.

## Design products

A group indicator equals its square and its product with the intercept. For
designs of up to sixteen columns, calculate the products of all column pairs,
keep each distinct one once, and sum those. Each sum runs in sample order.
Products that are zero for more than three quarters of the samples are summed
from a list of their nonzero values: adding a zero leaves a sum that started
at zero unchanged. The same argument lets linear predictors visit only the
nonzero values of sparse columns.

Rebuild the products when the design of the next gene differs.

## Refit stencil

A centered difference in one coefficient changes only the samples with a
nonzero value in its column, provided all means are in the ordinary range. The
others add exact zeros to a compensated sum, which can still move its
roundoff once; stop adding zeros when neither word changes.

## Work spread over the workers

Blocks of result rows are formatted in parallel and written in order. The
deviance terms of the parametric trend are calculated in parallel and added
in gene order. The number of workers does not affect any bit.

## Acceptance

Unit tests compare each shared or blocked calculation with its scalar or
checked form bit for bit, including subnormal, infinite and NaN inputs. Both
Portable manifests and the result tables of the validation panels must not
change, with one and with several workers.
