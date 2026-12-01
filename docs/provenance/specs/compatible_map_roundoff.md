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

## Fused log-gamma replay at the cutoff

The R 4.6.2 arm64 observation evaluated both trial endpoints for 61
samples. The uncentered Stirling log-gamma numerator differed from R's
`lgamma` in 22 of 122 evaluations. The arguments and their natural
logarithms agreed. At the same rounded logarithm, evaluating the
leading product `(x - 0.5) ln(x)` and adding `ln(sqrt(2 pi))` with one
binary64 rounding reproduced all 122 values. Continue to subtract `x`
and add the correction in their existing order. The Stirling terms and
the cutoff for the correction are unchanged.

An independent grid from just above 10 to 2³⁰ used geometric spacing
and count-plus-reciprocal shapes. The ordinary Portable evaluation
matched 1,187 of 1,591 R observations. It matched 1,577 with the fused
addition. With R's own logarithms as input, 1,588 matched. The remaining
three values differed by two ULPs. [R probe](../../../scripts/provenance/probe_map_log_gamma.R)
· [Observations](../observations/map_log_gamma_r462_arm64.tsv)

The trial evaluated the two posteriors with this fused addition when
both endpoints were on the uncentered branch and the ordinary gain was
within the existing cutoff band. A positive replayed gain below
`dispTol` let the fit stop at the current proposal. The existing
integrated-score check and ordinary proposal and acceptance values
remained in use.

The trial recovered R's ten-step result with R's captured inputs. The
Portable inputs still took eleven steps. The R black-box fit also took
eleven steps on these inputs. The trial introduced an extra stopping
difference on the independent blocked random split 05 and was discarded.
[Matched stage replays](../observations/map_cutoff_matched_replay_1.54.0.tsv)
· [Fused trial results](../observations/map_cutoff_fused_trial_1.54.0.tsv)

The DESeq2 1.54.0 stage replay for `unblocked_random_rep02` and
`ENSG00000167580.7` found rounded gains of `9.990762919e-7` with DESeq2's
inputs and `1.000240445e-6` with Rust's. The integrated gains were both
about `9.98332776e-7`. For `blocked_random_rep05` and
`ENSG00000140937.13`, the integrated gain remains inside the uncertainty
band. Preserve its continuation. Compare the eleven frozen contrasts,
the Portable manifests and paired runtime before accepting a change.
[Reference stage capture](../../../scripts/provenance/probe_precision_stages.R)
