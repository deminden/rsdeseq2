# GLM coefficient precision in 0.8.0

## Smooth score on the DESeq2 1.54.0 inputs

The matched-input replay fixes counts, size factors, design and final
dispersion for 1,868 fitted gene–contrast cases. Converged finishes the
smooth penalized likelihood when the IRLS mean floor is active. The
first smooth-score replay retained the working-mean floor for the
covariance. The current fit uses the reported means for both the
likelihood and covariance.

| Route and output | Compared values | Maximum relative error |
| --- | ---: | ---: |
| IRLS coefficients | 3,572 | 8.53 × 10⁻¹³ |
| IRLS standard errors | 3,572 | 6.91 × 10⁻¹⁵ |
| Smooth fallback coefficients | 2,624 | 2.13 × 10⁻¹⁴ |
| Smooth fallback standard errors | 2,624 | 1.11 × 10⁻¹⁴ |

752 cases exceeded the coefficient target in the prior replay, with
a maximum relative error of 506. All cases now pass the `1e-12` relative
gate. Forty cases reach coefficients beyond the bounded optimizer's
starting range. The largest magnitude is 34.3320. The output was
bit-identical with one and four workers on macOS, and all 1,868
Compatible results matched the prior implementation exactly.

Seven alternating paired timings of the fixed-input probe, which runs
both modes, took a median of 0.207 s before and 0.291 s after with one
worker. The four-worker medians were 0.116 s and 0.136 s. These timings
measure the added Converged work on the fixed panel, including input
parsing and output. The end-to-end replay is assessed separately.
[Before](../data/precision_1.54.0_smooth_glm_before.tsv)
· [After](../data/precision_1.54.0_smooth_glm_after.tsv)
· [Changed routes](../data/precision_1.54.0_smooth_glm_routes.tsv)

The two-sided Wald log p-values on the same panel have a maximum
relative error of 6.62 × 10⁻¹³. The independent log-tail tests now
include 209 extra normal and Student t values, with statistics as
small as `1e-300`. This checks probabilities near one using the central
probability mass, as well as very small probabilities in the tails.
[Log probability specification](../provenance/specs/log_test_probabilities.md)

## Covariance at the fitted means

In the first complete smooth-score replay, the floored information
overstated precision for sparse genes. At dispersion 61, the independent
oracle for `blocked_random_rep01/ENSG00000278267.1` gives a log2
coefficient of 13.7118 and a standard error of 170.142 using the fitted
means. Evaluating the same information equation with a floor of 0.5
gives a standard error of 2.93934. The two-sided p-values are about
0.936 and 0.00000309, respectively.

Reusing the ordinary normal-equation inverse at the fitted means
left the matched fallback standard errors up to 5.74 × 10⁻⁹ away
from the oracle. The augmented QR evaluates the same covariance
through weighted design projections. Its maximum matched fallback
standard error and log p-value relative errors are 1.11 × 10⁻¹⁴
and 2.35 × 10⁻¹⁴, respectively, and the matched results have identical
bits at one and four workers. The frozen oracle coefficients and
panel selection were reused. The audit derives the unfloored
covariance from the archived exact means.
[Specification](../provenance/specs/converged_glm.md)
· [Normal-equation replay](../data/precision_1.54.0_unfloored_covariance_before.tsv)
· [Augmented QR replay](../data/precision_1.54.0_unfloored_covariance_after.tsv)
· [Matched routes](../data/precision_1.54.0_unfloored_covariance_routes.tsv)

## Earlier route-specific comparison

The first matched-input replay used the floored IRLS fixed point and
the smooth bounded fallback likelihood as separate oracle equations.
It compared very small coefficients on identical binary64 inputs.
[Specification](../provenance/specs/converged_glm.md)
· [Provenance ledger](../provenance/ledger.md)

| Route and output | Compared values | Compatible median relative error | Converged median relative error | Converged p99 relative error | Converged maximum relative error |
| --- | ---: | ---: | ---: | ---: | ---: |
| IRLS coefficients | 6,108 | 5.87 × 10⁻⁷ | 5.15 × 10⁻¹⁶ | 6.65 × 10⁻¹⁴ | 5.50 × 10⁻¹³ |
| IRLS standard errors | 6,108 | 6.74 × 10⁻¹⁰ | 1.13 × 10⁻¹⁵ | 6.10 × 10⁻¹⁵ | 9.53 × 10⁻¹⁵ |
| Fallback coefficients | 88 | 1.91 × 10⁻⁵ | 2.71 × 10⁻¹⁶ | 5.73 × 10⁻¹⁴ | 5.73 × 10⁻¹⁴ |
| Fallback standard errors | 88 | 5.97 × 10⁻⁸ | 9.26 × 10⁻¹⁶ | 7.02 × 10⁻¹⁵ | 7.02 × 10⁻¹⁵ |

Two genes reached the original IRLS iteration limit under the tighter
stopping rule and went through the smooth fallback. The route table shows
their identities and gradient norms. Its coefficients are compared with
the smooth equation for both modes, so the large Compatible gaps in those
rows include a route change. The matched replay was byte-identical with
one and four workers on macOS. Compatible also retained all 8,032
Portable golden fields.
[Matched-input comparisons](../data/precision_glm_accuracy.tsv)
· [Changed routes](../data/precision_glm_routes.tsv)

## End-to-end replay

The full workflow uses its own starting dispersions and refits the global
trend and prior. Against the frozen conditional oracle, the median absolute
preliminary-mean gap fell from 3.73 × 10⁻¹² to 3.12 × 10⁻¹⁵, and its
99th-percentile gap fell from 5.90 to 0.0724. Compared with the bracketed
dispersion replay before the tighter coefficient fit, the median absolute
coefficient gap fell from 2.76 × 10⁻⁴ to 2.51 × 10⁻⁴. The median Wald
p-value gap remained 1.47 × 10⁻³. These workflow gaps include the effects
of stage inputs and the retained differences between the IRLS and fallback
equations in the sparse cases.
[Before the GLM changes](../data/precision_bracketed_dispersion_three_way.tsv)
· [After the GLM changes](../data/precision_glm_three_way.tsv)
· [Workflow routes](../data/precision_glm_workflow_routes.tsv)
