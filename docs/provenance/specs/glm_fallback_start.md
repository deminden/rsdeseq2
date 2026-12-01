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
