# Compatible MAP stopping near the objective cutoff

The Compatible MAP line search stops after accepting a step whose gain
is below `dispTol`. The subtraction of two rounded objectives can move
the gain across this cutoff when the objectives are large. Estimate the
resolution as binary64 epsilon times the larger absolute objective. The
normal stopping comparison is used away from a band of twice this
resolution.

For a Portable MAP step accepted using the rounded objective, inspect
an apparent gain just above the cutoff if it is inside that band and the
step has width at most 0.001 in log dispersion. Reuse
the two-point Gauss–Legendre estimate that already checks short Armijo
proposals. Accept convergence if the integrated gain is below the cutoff
by more than twice the objective resolution. Preserve the current
continuation when the integration fails or its estimate remains close
to the cutoff. The guarded path performs extra score evaluations only
for accepted MAP steps whose rounded gain is near and above `dispTol`.

The gain is the integral of the score between the two log-dispersion
values. With width `h`, evaluate the score at `start + h * (1/2 ±
1/sqrt(12))` and multiply the average by `h`. The Compatible score and
the accepted proposal remain unchanged. The band is a conservative
roundoff screen for the observed discrepancy. It does not bound every
error in the likelihood or reproduce the reference's objective bits.

The DESeq2 1.54.0 stage replay for `unblocked_random_rep02` and
`ENSG00000167580.7` found rounded gains of `9.990762919e-7` with DESeq2's
inputs and `1.000240445e-6` with Rust's. The integrated gains were both
about `9.98332776e-7`. For `blocked_random_rep05` and
`ENSG00000140937.13`, the integrated gain remains inside the uncertainty
band. Preserve its continuation. Compare the eleven frozen contrasts,
the Portable manifests and paired runtime before accepting a change.
[Reference stage capture](../../../scripts/provenance/probe_precision_stages.R)
