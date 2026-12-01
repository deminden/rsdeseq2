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
| Compatible dispersion likelihood, score and curvature | Sample order, with each weight multiplication rounded before adding to its sum | `dispersion/gene_est/implementation/likelihood.rs` |
| Converged dispersion likelihood, score and curvature | Sample order with separate compensation for the weighted terms. The absolute score scale is accumulated in the same order. | `dispersion/gene_est/implementation/converged_likelihood.rs` |
| Integer-count gamma differences | Exact recurrence terms in increasing count order, summed with compensation before the asymptotic cutoff | `rcompat-numeric/src/numeric/gamma_difference.rs` |
| GLM linear predictor | Coefficient order, using a fused product and addition. The rounding correction uses two binary64 words. | `glm/irls/means.rs`, `glm/irls/refine_coefficients.rs` |
| GLM weighted crossproducts | Sample order for each pair of design columns | `glm/irls/linear_algebra.rs` |
| Sparse fitted-mean covariance | Inner products over sample rows of the weighted design projections. Full groups of eight use eight interleaved lanes, combined as `(s0+s4) + (s1+s5) + (s2+s6) + (s3+s7)` before the sequential tail. | `glm/irls/converged_covariance.rs`, `rcompat-numeric/src/math/dense.rs` |
| Dispersion trend | Selected genes stay in input order when accumulating the normal equations. | `dispersion/trend/parametric.rs` |
| BH adjustment | Stable ascending probability sort, then reverse cumulative minimum in the retained population. Log BH uses `log1p((population-rank)/rank)`. | `multiple_testing.rs` |

Parallel gene-wise dispersion, MAP and GLM fits assign each gene to an
indexed result row. The sample and coefficient reductions inside that row
retain their order across worker counts.

## Known mismatch

`baseMean` imitates `rowMeans` with the scale-normalised mean, while the
geometric means imitate `rowMeans` with a compensated sum. R uses the same
extended-precision accumulator for both. The scaled mean is kept because it
matches the committed DESeq2 references within the documented bounds; moving
`baseMean` to the compensated rule is a NUMERIC candidate that needs the
Phase 6.4 parity metrics (log10 differences and significance flips) before and
after.
