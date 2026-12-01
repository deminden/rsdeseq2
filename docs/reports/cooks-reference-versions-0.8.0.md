# Cook's replacement in DESeq2 1.52.0 and 1.54.0

The probe runs the same 40-gene fixture under R 4.6.2 with each
DESeq2 version. It covers the Wald and likelihood-ratio tests, a
mixed refit and an all-zero-only replacement, with Cook's replacement
enabled and disabled. It calls public DESeq2 and SummarizedExperiment
entry points and reads the resulting assays and row metadata.
[Probe](../../scripts/provenance/probe_cooks_replacement_versions.R)
· [Affected rows and controls](../provenance/observations/cooks_versions_r462_macos.tsv)

The versions mark the same genes and samples, produce identical
replacement counts, and agree on the all-zero states. With replacement
enabled, fold changes, standard errors, test statistics and p-values
agree at the captured precision for all rows, including missing values. The difference is in
the Cook's distances for `gene2`, the gene that becomes all-zero
after replacing its only nonzero count. Its diagnostic row keeps the
original Cook's distances, which differ before any refit.

| Scenario | Cook's distance for `gene2`, sample 8, 1.52.0 | 1.54.0 |
| --- | ---: | ---: |
| Mixed | 46.2958448282235 | 46.3106037216386 |
| All-zero-only | 46.0088890470851 | 46.0089261502235 |

With replacement disabled, the same Cook's differences are already
visible. In the mixed Wald case the reported fold change for that
row moves from `23.6031078073189` to `23.4866145235728`. The fitted
dispersion values are identical in the captures. The 1.54.0 diagnostic
difference is therefore present in the original fit and carried through
replacement. The specific upstream fitting decision remains undetermined.

The macOS comparison uses the prebuilt DESeq2 1.54.0 arm64 package
and resolves its runtime library references against the same
R 4.6.2 and BLAS used for 1.52.0. Compatible targets DESeq2 1.52.0.
The 1.54.0 lane is advisory.
[Bioconductor package information](https://bioconductor.org/packages/3.24/bioc/html/DESeq2.html)
