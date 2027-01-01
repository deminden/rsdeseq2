# Summation rules

Which reduction each R primitive imitation uses. Changing a rule is a
NUMERIC task: it moves results and needs reference evidence.

| R primitive | Used for | Rust rule | Location |
| --- | --- | --- | --- |
| `rowMeans(log(counts))` | Size-factor geometric means | Compensated (Neumaier) sum of logs, then divide by n | `normalization::checked_compensated_sum` |
| `rowMeans(normalized)` | `baseMean` | Scale-normalised mean `((Σ x/s)/n)·s`, `s = max|x|` | `numeric::checked::mean` |
| `rowVars` / `var` | `baseVar` | Two-pass: scaled centred squares, `(Σ((x−m)/s)²/(n−1))` rescaled | `normalization::checked_sample_variance` |
| `median` | Size factors | Sort, middle value or `a/2 + b/2` | `math::median` |
| `quantile(type = 7)` | Beta-prior variance, local VST, filtering thresholds | `lo + f·(hi − lo)`; beta-prior keeps equal endpoints unchanged | `quantile_type7_*` |
| `mean(x, trim)` | Cook's replacement counts | Plain sum of the central values / count; median for `trim >= 0.5` | `cooks::r_trimmed_mean` |
| `sum` | Likelihoods, Wald contrasts | Sequential sum, or scale-normalised sum where overflow is possible | `numeric::checked::{sum, scaled_sum}` |

## Fitting and result assembly

| Reduction | Order and arithmetic | Location |
| --- | --- | --- |
| Compatible dispersion likelihood, score and curvature | Sample order, with each weight multiplication rounded before adding to its sum | `dispersion/gene_est/implementation/likelihood.rs`, `portable_sums.rs` |
| Converged dispersion likelihood, score and curvature | Sample order with separate compensation for the weighted terms. The absolute score scale is accumulated in the same order. | `dispersion/gene_est/implementation/converged_likelihood.rs` |
| Integer-count gamma differences | Exact recurrence terms in increasing count order, summed with compensation before the asymptotic cutoff. Counts of one evaluation share the running sum. | `rcompat-numeric/src/numeric/gamma_difference.rs` |
| IRLS linear predictor | Coefficient order with separately rounded products. Accumulate in units of the largest product magnitude seen so far and rescale when that magnitude increases. | `glm/irls/means.rs` |
| Bounded fallback linear predictor and stencil | The predictor uses fused multiply-add in coefficient order. The Portable stencil accumulates signed loss differences with compensation in sample order before adding the ridge difference. | `glm/irls/means.rs`, `glm/irls/objective.rs` |
| Converged coefficient rounding correction | Accumulate in coefficient and sample order using two binary64 words to keep the residual needed for the correction. | `glm/irls/refine_coefficients.rs` |
| GLM weighted crossproducts | Sample order for each pair of design columns | `glm/irls/linear_algebra.rs` |
| Cox–Reid crossproducts | Add weighted upper-triangle products in sample order and mirror the lower triangle after the reductions. Equal products of design columns share one sum. Weighted fits keep the order of the retained sample subset. | `dispersion/gene_est/implementation/cox_reid.rs`, `cox_reid/narrow.rs` |
| Sparse fitted-mean covariance | Inner products over sample rows of the weighted design projections. Full groups of eight use eight interleaved lanes, combined as `(s0+s4) + (s1+s5) + (s2+s6) + (s3+s7)` before the sequential tail. | `glm/irls/converged_covariance.rs`, `rcompat-numeric/src/math/dense.rs` |
| Dispersion trend | Selected genes stay in input order when accumulating the normal equations and the deviance. | `dispersion/trend/parametric.rs` |
| BH adjustment | Stable ascending probability sort, then reverse cumulative minimum in the retained population. Log BH uses `log1p((population-rank)/rank)`. | `multiple_testing.rs` |
| Resample mean and centred squares | Welford updates in resample order for each sample, whether the file is stored by resample or by transcript. The Pearson statistics of the samples are added in input order. | `transcript/resamples.rs`, `transcript/rta.rs` |
| Usage tests | Samples in order within a transcript, then transcripts in input order. Statistics subtract sums of half deviances. | `transcript/usage/shared_fit.rs` |

Parallel gene-wise dispersion, MAP and GLM fits assign each gene to an
indexed result row. The sample and coefficient reductions inside that row
retain their order across worker counts. Loops that calculate terms in
blocks still add them in this order.
[Specification](provenance/specs/shared_fit_terms.md)

## Formula evaluation and shrinkage

| Reduction | Order and arithmetic | Location |
| --- | --- | --- |
| `scale()` column center and scale | Sum the present samples in row order. Center with the ordinary mean and scale from the sum of squares divided by `max(1, count - 1)`. | `rcompat-formula/src/design/numeric_transform.rs` |
| `poly()` center and recurrence terms | The scalar center uses a second pass over residuals. Use sequential row order for squared norms and recurrence coefficients. The orthogonal basis uses the shared Householder reductions. | `rcompat-formula/src/design/numeric_transform/polynomial.rs`, `rcompat-numeric/src/math/householder.rs` |
| Mixture marginal likelihood and EM updates | Sum component contributions in their grid order. Apply each observation's contribution to the component totals in input order. | `rcompat-shrinkage/src/shrinkage/mixture_fit/em.rs` |
| Converged mixture weights | Sum the simplex weights in component order. Accumulate the likelihood along the feasible search direction in observation order. | `rcompat-shrinkage/src/shrinkage/mixture_fit/converged.rs` |
| Posterior integration grid | Sum even and odd Simpson nodes separately in increasing grid order. The rectangular probability accumulation also visits nodes in increasing order. | `rcompat-shrinkage/src/shrinkage/heavy_tail/grid.rs` |

## Known mismatch

`baseMean` imitates `rowMeans` with the scale-normalised mean, while the
geometric means imitate `rowMeans` with a compensated sum. R uses the same
extended-precision accumulator for both. The scaled mean is kept because it
matches the committed DESeq2 references within the documented bounds; moving
`baseMean` to the compensated rule is a NUMERIC candidate that needs the
Phase 6.4 parity metrics (log10 differences and significance flips) before and
after.
