# DESeq2 1.54.0 compatibility measurements

The current stable DESeq2 reference is 1.54.0 in Bioconductor 3.24.
Its documented GLM fix converts the fallback starting coefficients
to log2 when the IRLS coefficients are unusable. The Rust shared
fallback now uses the same units. The change also affects the GLM means
used by the dispersion fit.
[DESeq2 release notes](https://bioconductor.org/packages/3.24/bioc/news/DESeq2/NEWS)
· [Fallback specification](../provenance/specs/glm_fallback_start.md)

The comparison uses eleven independently captured GTEx contrasts
with R 4.6.2 and DESeq2 1.54.0. The comparison ran both the released
0.7.0 binary and the corrected Compatible implementation under
Portable on the same counts, designs and R results. Count and design
hashes agree with the historical fixture. All result columns match
the R missingness pattern. There were zero significance flips at
adjusted p-value cutoffs of 0.05 and 0.1.
[Frozen input and reference hashes](../data/gtex_deseq2_1.54.0_reference_sha256.tsv)
· [Per-contrast errors](../data/precision_1.54.0_compatible.tsv)
· [Significance checks](../data/precision_1.54.0_significance.tsv)

| Output | 0.7.0 maximum absolute error | Current maximum absolute error |
| --- | ---: | ---: |
| Gene-wise dispersion | 2.96e-4 | 2.13e-4 |
| Final dispersion | 2.96e-4 | 3.17e-4 |
| Log2 fold change | 1.74e-3 | 8.45e-5 |
| Standard error | 2.83e-5 | 6.18e-5 |
| Wald statistic | 1.25e-3 | 1.95e-4 |
| p-value | 5.28e-4 | 7.25e-5 |
| Adjusted p-value | 6.48e-4 | 4.15e-4 |

The largest final-dispersion and standard-error gaps still exceed
the matched 0.7.0 baseline. Those fields remain part of the 0.8.0
release gate.

The fixed-dispersion Wald check passes on the compact 512-gene panel
and on all 56,200 genes in the frozen blocked contrast. Its largest
log2 fold-change error is `2.79e-6` on the full cohort. The compact
panel uses its original genes and recomputes adjusted p-values within
that panel. The upstream version change is reflected in 832 of the
8,032 Portable golden fields, including downstream results and fit
diagnostics.
