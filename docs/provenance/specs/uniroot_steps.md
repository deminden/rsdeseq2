# Root search for apeglm's adaptive prior variance

apeglm adapts the scale of its Cauchy prior from the maximum-likelihood
estimates: it finds the variance `A` on `[1e-6, 400]` at which the weighted
mean of `x^2 - s^2`, with weights `1 / (2 (A + s^2)^2)`, equals `A`, using R's
`uniroot` at its default tolerance `EPS^(1/4)` (about 1.2e-4), and returns
the lower end when the function is already negative there. Black-box runs of
apeglm's internal estimator confirm the interval and the tolerance.

At that tolerance the answer depends on how the search steps, not only on the
root: on `airway` (`~ dex`), R's search stops at 0.0649428 while the root is
0.0649202. A search that steps differently stops elsewhere inside the same
tolerance; rsdeseq2 0.8.0 stopped at 0.0649087, which moved apeglm's
shrunken fold changes by up to 4.4e-3 on 535 genes. With the prior fixed,
rsdeseq2's fold changes equal apeglm's to 5e-13, so the step rule was the
only cause.

## Rule

The search is Brent's method (Brent 1973, *Algorithms for Minimization
without Derivatives*, chapter 4) with this bookkeeping:

1. Start with `a`, `b` the interval ends and `c = a`.
2. At the top of each pass, `previous_step = b - a`. If `|f(c)| < |f(b)|`,
   rotate so that `b` holds the better point: `a = b, b = c, c = a`.
3. Stop with `b` when `|c - b| / 2 <= 2 EPS |b| + tolerance / 2` or
   `f(b) = 0`.
4. The default step is the bisection step `(c - b) / 2`. When
   `|previous_step|` is at least the tolerance above and `|f(a)| > |f(b)|`,
   try the secant step (when `a = c`) or the inverse quadratic step through
   `a`, `b`, `c`, and take it when twice its numerator is below both
   `3 m q - |tol q|` and `|previous_step q|`, with `m` the bisection step.
5. Steps shorter than the tolerance become the tolerance, towards `c`.
6. Set `a = b`, step `b`, evaluate. If `f(b)` has the sign of `f(c)`, set
   `c = a`.

What Brent's book leaves open, and what this rule fixes from black-box runs,
is which earlier step gates and bounds interpolation (here the one just
taken, measured afresh each pass) and when the far end `c` is reset (here
right after the evaluation).

## Evidence

[`scripts/provenance/probe_uniroot_steps.R`](../../../scripts/provenance/probe_uniroot_steps.R)
records every point `uniroot` evaluates for 98 functions: 38 prior-variance
equations on simulated estimates, 30 cubics and 30 shifted exponentials, at
random intervals ([observations](../observations/uniroot_steps_r462/)).
The rule reproduces all 98 sequences point for point, and its root bit for
bit. The 30 cubic sequences are replayed by the unit test in
`crates/rcompat-shrinkage/src/shrinkage/heavy_tail/prior.rs`; the
exponential ones depend on the platform's `exp` in the last bits.
