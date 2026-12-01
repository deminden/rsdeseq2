# Specification for the GTEx stage replay

The current three-way scoreboard compares Portable rsdeseq2, DESeq2 1.54.0 and
the independent oracle on the frozen eleven-contrast GTEx panel. It uses
the data and arithmetic of [the conditional oracle](precision_oracle.md)
and [the error summaries](precision_metrics.md).

## Normalization and preliminary means

For each complete contrast, discard rows with any zero count for the
median-of-ratios size estimator. Let `g_i` be the arithmetic mean of the
log counts over samples in an eligible gene. For sample `j`, take the
median of `log(count_ij)-g_i` across eligible genes and exponentiate it.
Compute each gene's base mean as the sample average of normalized counts.

Project normalized counts onto the column space of the design. In a
saturated design (as many distinct rows as columns), multiply the projected
counts by offsets and floor at 0.5. Otherwise use the documented method of
moments and rough dispersion starts with the projected counts floored at 1.
Divide the rough Pearson sum by residual degrees of freedom. The normalized
sample variance has denominator `n-1`. Clamp the smaller dispersion
estimate to `[1e-8, max(10,n)]`. Fit the negative-binomial GLM at that
dispersion using the default ridge converted from log2 to natural-log
coefficients, and floor the fitted preliminary means at 0.5. The comparison
records a binding mean floor and incomplete stage diagnostics explicitly.

## Full-cohort trend and prior

Use the frozen full reference cohort for a conditional trend measurement.
For eligible rows with `dispGeneEst > 1e-6` and positive mean `m_i`, let
`x_i = (1, 1/m_i)`, `y_i = dispGeneEst_i`, and `t_i = x_i' b`. The
Gamma identity-link log likelihood, up to scale and constants, is
`-sum(y_i / t_i + log(t_i))`. The gradient and negative Hessian are
`sum(x_i (y_i-t_i)/t_i^2)` and
`sum(x_i x_i' (2y_i-t_i)/t_i^3)`. Solve to a stationary point for the
selected rows using damped updates, preserving positive coefficients.
Start the robust outer loop at `b = (0.1, 1)`. Before each inner fit
retain only ratios `1e-4 < y_i/t_i < 15`. Continue until the selected
rows are unchanged at the solved coefficients.

For residual degrees of freedom above three, take the squared scaled
median absolute deviation of `log(dispGeneEst_i) - log(t_i)` over
`dispGeneEst >= 1e-6` and subtract the trigamma of half the residual
degrees of freedom. The dispersion prior variance is the larger of that
value and 0.25. For the compatibility-policy replay use the documented
1.4826 factor for the scaled deviation. The outlier cutoff is two
scaled deviations above the trend.

## Scope of the comparisons

Size factors, base mean and preliminary means are independent estimates
from the input counts and designs. For the conditional comparisons of
gene-wise dispersion, MAP, coefficients, standard errors and test
statistics, use the DESeq2 stage inputs preserved with the panel. This
holds normalization, preliminary means, prior and dispersions fixed where
the estimating equation takes them as input. For trend and prior, use the
whole frozen population and identify the observed stage inputs that define
the conditional reference.

A counterfactual that substitutes exact upstream stages for panel genes
leaves the off-panel cohort rows at their frozen values. The reported
attribution applies to the measured GTEx panel with those cohort inputs.
Report algorithm and bound routes separately from whether they reach
the same solution. A recorded iteration count does not establish a
specific fallback branch when the path is ambiguous.

## Final p-value attribution

Start with a common all-oracle replay. Each exact stage receives the
previous exact outputs. Refit the trend and prior to the panel's changed
values while holding off-panel values at the frozen DESeq2 baseline.

For each implementation, introduce observed stages in analysis order and
replay all downstream equations from that boundary. The boundaries are
size factors, base mean, preliminary means, gene-wise dispersion, trend,
prior variance, final dispersion, coefficients, standard errors, Wald
statistic and p-value. Use the source's full-cohort base means and
gene-wise dispersions once the gene-wise boundary is reached, so their
effects on the trend are charged to that boundary. Re-evaluate the exact
prior at each supplied trend and the exact covariance at the supplied
coefficients.

The contribution of a stage is the change in the signed rsdeseq2 minus
DESeq2 p-value gap from the preceding boundary. These contributions
telescope to the observed gap for each gene. Sum the magnitudes by stage
and report each stage's share of the sum of all magnitudes. Use
high-precision p-values for the intermediate replays. The observed
endpoints retain their file values, including rounded zeros.

## References

- [Anders and Huber (2010), Differential expression analysis for sequence count data](https://doi.org/10.1186/gb-2010-11-10-r106)
- [Love, Huber and Anders (2014), Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8)
