# GLM coefficient precision in 0.8.0

## Smooth score on the DESeq2 1.54.0 inputs

The matched-input replay fixes counts, size factors, design and final
dispersion for 1,868 fitted gene–contrast cases. Converged finishes the
smooth penalized likelihood and evaluates the covariance at the reported
means. The independent oracle uses the same fixed inputs.

| Route and output | Compared values | Maximum relative error |
| --- | ---: | ---: |
| IRLS coefficients | 3,572 | 8.53 × 10⁻¹³ |
| IRLS standard errors | 3,572 | 6.91 × 10⁻¹⁵ |
| Smooth fallback coefficients | 2,624 | 2.13 × 10⁻¹⁴ |
| Smooth fallback standard errors | 2,624 | 1.11 × 10⁻¹⁴ |

All 1,868 cases pass the `1e-12` relative coefficient gate. Forty cases
reach coefficients beyond the bounded optimizer's starting range. The
largest coefficient magnitude is 34.3320. The output was bit-identical
with one and four workers on macOS.
[Matched-input results](../data/precision_1.54.0_smooth_glm_after.tsv)
· [Route comparisons](../data/precision_1.54.0_smooth_glm_routes.tsv)

The two-sided Wald log p-values on the same panel have a maximum
relative error of 6.62 × 10⁻¹³. The independent log-tail tests
include normal and Student t values with statistics as
small as `1e-300`. This checks probabilities near one using the central
probability mass, as well as very small probabilities in the tails.
[Log probability specification](../provenance/specs/log_test_probabilities.md)

## Covariance at the fitted means

The IRLS working floor can overstate precision for sparse genes. At dispersion 61, the independent
oracle for `blocked_random_rep01/ENSG00000278267.1` gives a log2
coefficient of 13.7118 and a standard error of 170.142 using the fitted
means. Evaluating the same information equation with a floor of 0.5
gives a standard error of 2.93934. The two-sided p-values are about
0.936 and 0.00000309, respectively.

The augmented QR evaluates the covariance through weighted design
projections. Its maximum matched fallback
standard error and log p-value relative errors are 1.11 × 10⁻¹⁴
and 2.35 × 10⁻¹⁴, respectively, and the matched results have identical
bits at one and four workers. The frozen oracle coefficients and
panel selection were reused. The audit derives the unfloored
covariance from the archived exact means.
[Specification](../provenance/specs/converged_glm.md)
· [Augmented QR replay](../data/precision_1.54.0_unfloored_covariance_after.tsv)
· [Matched routes](../data/precision_1.54.0_unfloored_covariance_routes.tsv)

## End-to-end precision

The full workflow estimates dispersions and refits the global trend and
prior. End-to-end comparisons measure inherited differences and final
significance calls with DESeq2 1.54.0. [Converged significance checks](precision-deseq2-1.54.0.md#converged-significance-checks)
