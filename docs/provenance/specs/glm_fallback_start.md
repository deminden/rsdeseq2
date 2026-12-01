# Negative-binomial optimizer fallback starting values

The bounded fallback objective and ridge are parameterized in log2
coefficient units. The IRLS initializer uses the natural-log link, so its
original coefficients are on the natural-log scale. When the fallback can
reuse a finite interior IRLS estimate, use its existing log2 value.
Otherwise initialize from the original natural-log coefficients converted
by division by `ln(2)`, then apply the log2 bounds. An estimate on a
bound invokes the same initialization as an estimate beyond the bound.

The current DESeq2 release documents the conversion for rows whose IRLS
coefficients are missing or have absolute value at least 30. The
returned fit and Cook's diagnostics can move on those rows because the
bounded iterations start at a different point. This change uses the
published release note, the repository's existing link-scale
representations, and black-box checks of the fitted rows.
[DESeq2 1.54.0 release notes](https://bioconductor.org/packages/3.24/bioc/news/DESeq2/NEWS)

Use the converted start in both precision modes. Keep the existing
fallback objective, bounds, inference arithmetic and routing.

## Accepting the result

The bounded finite-difference fit supplies the Compatible coefficients
when the solver reports success. A separate analytic fit can recover
from an unsuccessful search, using the existing objective and
coefficient disagreement checks for that recovery. Both precision
modes use this same acceptance rule. Converged can then refine the
accepted coefficients under its own stopping rule.

In the 40-gene mixed Cook's replacement probe, DESeq2 1.54.0 returned
after 33 gradient evaluations on the gene expressed in just one
sample. The Rust finite-difference fit returned at the same evaluation
count with a close result. The prior unconditional analytic retry
displaced those coefficients and moved the original fitted mean and
the retained Cook's distance. Validate the successful result using the
original fit as well as the replacement output. Compare the eleven
frozen GTEx contrasts and the independent full fixed-dispersion panel
before accepting the change.
