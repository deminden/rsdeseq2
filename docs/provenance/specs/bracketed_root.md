# Specification for a safeguarded score root

The scalar solver receives two finite points in increasing order and
the score at each. A zero score at an endpoint is a solution.
Otherwise the endpoint scores must have opposite signs. The caller
supplies the continuous score, its first derivative and an absolute
estimate of score rounding error for interior evaluations.

Start at the midpoint. For each interior evaluation, retain the
subinterval with opposite score signs. Return the evaluated point if
the score is zero or its magnitude is within the supplied rounding
error. Also stop when the retained interval is at most four local
binary64 spacings wide or its midpoint rounds to an endpoint. In that
case use the endpoint with the smaller absolute score.

A caller may supply a first trial strictly between the endpoints. Use
the midpoint when it is absent or outside that interval. The bracket,
rounding and iteration checks apply to either first trial.

Try Newton's proposal `x - score / derivative` when it is strictly
inside the bracket. Use the midpoint when the proposal is non-finite,
lies outside the bracket, or the previous Newton evaluation reduced
the retained width by less than half. An unavailable derivative is
equivalent to an unusable Newton proposal. Count the interior score
evaluations separately from the supplied endpoints. Propagate caller
errors and report an invalid bracket, invalid score, or exhausted
iteration budget as failure.

The dispersion caller works on the closed interval
`[ln(min_disp), ln(max_disp)]`. Scan a fixed grid for sign changes
and exact sampled zeros on 32 intervals. Refine each crossing before comparing the
objective at the stationary points and both endpoints. Equal signs
at the interval endpoints can still enclose an interior optimum.
A sampled score of zero at a bound belongs to that bound. Report
the number of interior roots and the selected route. Gene-wise and
MAP callers choose the same optimizer policy, with the MAP prior
added to the objective and both derivatives.
Generate the fixed score-grid points as each score is requested.
The dispersion bounds are positive finite binary64 values, so their
logarithms lie between -745 and 710. The span, its division by 32,
the products by indices from 1 through 32 and the final additions
are therefore finite. Evaluate them in the same order as in the
variable grid. Evaluate the left endpoint directly.
During refinement the score-rounding estimate is four binary64
epsilons times the sum of absolute contributions before cancellation.
When the score satisfies a finite rounding bound, the caller returns
the score and bound without evaluating curvature. The scalar solver
accepts that trial using the score alone. Other trials still evaluate
curvature for the safeguarded Newton proposal.

The Converged path retains the maximizing candidate. The existing
Compatible checks for a small objective change and a grid fallback
belong to its stopping and recovery policy. Exact and approximate
score evaluations can remain separate when scanning and refining.

## Starting a MAP refinement

For a Converged MAP crossing from a positive to a negative score, use
the previous gene-wise estimate and the trend to propose the first
trial. Let `g` be the log gene-wise estimate, `m` the log trend and
`v` the prior variance. Approximate the slope `s` of the MAP score by
the secant through the crossing endpoints. The prior contributes
`-(x - m) / v`, so the slope of the gene-wise score in this approximation
is `s + 1/v`. Linearizing the data score around its gene-wise zero
gives `s*(x - g) + (m - g)/v = 0`, or
`x = g + (m - g) * ((-1/v) / s)`.

Use the proposal when the gene-wise estimate lies strictly within the
dispersion bounds, the mixing fraction is strictly between zero and one,
and the proposed log dispersion is strictly inside the crossing. It
must be closer than the midpoint to the secant crossing of the MAP
score. Retain the midpoint for other cases, including when both input
estimates coincide or only the trend is available. Keep the global grid
scan, objective comparison, and rounding bounds. Keep the reported MAP
starting dispersion and the Compatible search independent of the trial
hint.

Verify route identity and the `1e-12` relative bound on the matched-input
oracle panel. Compare the distribution of score evaluations and paired
compact timings with the midpoint start.

## Estimates and single-gene diagnostics

The batch gene-wise and MAP callers use the selected dispersion,
objective endpoints, route, and iteration diagnostics. Computing the first
and second derivative again after the optimizer has selected a point has
no effect on that selection. Report the extra derivatives only for the
single-gene diagnostic entry point. The batch path still computes the
same objective endpoints and performs every derivative evaluation used to
make an optimizer decision. Compatible iteration counts still count
Armijo trials. Converged iteration counts report the score evaluations
that the requested path actually made, including the two additional
scores in the single-gene trace.

- [DLMF 3.8, Newton iteration and bisection](https://dlmf.nist.gov/3.8)
