# GLM coefficient precision in 0.8.0

The matched-input replay fixes counts, size factors, design and final
dispersion. Converged IRLS uses the existing working-mean floor and
continues after the deviance test to refine the coefficients. Converged
fallback refines the existing smooth bounded likelihood with the analytic
gradient and Hessian. The oracle solves the estimating equation for the
route taken. A coefficient with very small magnitude is compared on
identical binary64 inputs on both sides.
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
