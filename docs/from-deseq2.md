# Moving from DESeq2

The R package keeps DESeq2's function names and defaults, so most scripts need
only a different `library()` call. This page lists what changes. The reference
is DESeq2 1.54.2; [compatibility](compatibility.md) records how closely the
numbers agree.

## Minimal change

```r
library(DESeq2)     # still needed to build the DESeqDataSet
library(rsdeseq2)   # attached last, so DESeq(), results() etc. are rsdeseq2's

dds <- DESeqDataSetFromMatrix(counts, colData, ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "B", "A"))
```

Call the functions as `rsdeseq2::DESeq()` if both packages are attached in the
other order. A dataset fitted by `DESeq2::DESeq()` cannot be passed to
`rsdeseq2::results()`; fit it with `rsdeseq2::DESeq()`.

rsdeseq2 follows DESeq2 1.54.2. The development version 1.55 changes its method; see
[versions of DESeq2](compatibility.md#versions-of-deseq2-and-r).

## Function by function

| DESeq2 | rsdeseq2 | What changes |
|---|---|---|
| `DESeq(dds)` | `DESeq(dds)` | Same defaults, including outlier replacement at 7 replicates. New: `precision`, `nproc`. Not supported: `betaPrior`, `modelMatrixType`, `useT`, `minmu`, `parallel`, `BPPARAM`, `fitType = "glmGamPoi"`. |
| `results(dds, ...)` | `results(dds, ...)` | New: `logProbabilities`. Not supported: `tidy`, `format`, `saveCols`, `test`, `addMLE`, `filter`, `theta`, `filterFun`, `minmu`, `parallel`, `BPPARAM`. |
| `resultsNames(dds)` | `resultsNames(dds)` | Model-matrix column names: `conditionB` rather than `condition_B_vs_A`. |
| several `results()` calls | `resultsList(dds, requests)` | One validated pass over the fit for many contrasts. |
| `lfcShrink(dds, coef, type)` | `lfcShrink(dds, coef, type)` | `normal`, `ashr` and `apeglm` run in Rust; ashr and apeglm need not be installed. `coef` takes the names from `resultsNames()`. Not supported: `parallel`, `BPPARAM`, `format`, `saveCols`, `returnList`. |
| `vst()`, `varianceStabilizingTransformation()`, `rlog()` | same | New: `nproc`. Not supported: `fitType = "glmGamPoi"`. |
| `DESeq(dds, test = "LRT", reduced = ~ 1)` | same | Unchanged. |
| `DESeqDataSetFromTximport(txi, ...)` | same, then `DESeq(dds)` | Average transcript lengths become normalization factors, as in DESeq2. For transcripts with resamples, `DESeqDataSetFromTranscriptsRust()` also divides the counts by their quantification uncertainty. [Guide](transcripts.md) |
| custom functions in the design formula | precomputed numeric model matrix | Formulas may use supported built-in transforms only. |

Unsupported arguments stop with an error naming them; nothing is silently
ignored.

## Coefficient names

DESeq2 renames treatment coefficients to `factor_level_vs_reference`.
rsdeseq2 keeps the model-matrix names, so a script that uses
`name = "condition_B_vs_A"` or `coef = "condition_B_vs_A"` needs one of:

```r
results(dds, name = "conditionB")
results(dds, contrast = c("condition", "B", "A"))
lfcShrink(dds, coef = "conditionB", type = "apeglm")
```

## Messages and warnings

The wording is rsdeseq2's own. Warnings carry classes, so handlers can test
for them rather than match text:

- `rsdeseq2_many_outliers` from `DESeq()`, when more than
  `warnOutliersFraction` of genes have an outlier;
- `rsdeseq2_unscaled_covariates` from `DESeq()`, when numeric covariates in raw
  units make the design badly conditioned;
- `rsdeseq2_not_converged` from `DESeq()`, with the number of genes whose fit did
  not converge;
- `rsdeseq2_overshot_dispersions` from `DESeq()`, with the number of genes whose
  dispersion search stopped at its lower bound;
- `rsdeseq2_replaced_sign_disagreement` from `lfcShrink()`, when a significant
  replaced gene changes sign after shrinkage;
- `rsdeseq2_shrinkage_warning`, plus one class per kind, from ashr and apeglm
  shrinkage. The [R guide](r-wrapper.md#shrinkage-warnings) lists the kinds.

The unscaled-covariate, convergence and dispersion warnings concern fits that
[DESeq2 gets wrong too](reports/covariate-scaling-0.11.0.md). Centre and scale
numeric covariates, as with `scale()`, or use `precision = "converged"`.

## Precision

`precision = "compatible"` (the default) follows DESeq2's fitting and stopping
rules. `precision = "converged"` solves the fitting equations to tighter
tolerances; standard errors and significance calls can then differ from
DESeq2's, and the fit takes about eight times as long. Use it for numerical
validation, not to reproduce a DESeq2 analysis.

In designs with about 80 coefficients or more, such as 80 pairs, the default
departs from DESeq2 on purpose, because
[DESeq2's dispersions can be wrong there](deseq2-quirks.md#where-the-default-differs-from-deseq2).
`precision = "deseq2"` is `"compatible"` with DESeq2's behaviour in those
designs too; use it to reproduce a DESeq2 analysis.

## Threads

`nproc` sets the number of worker threads. Results are the same for any value.

## Without a DESeqDataSet

`DESeq()` also accepts a count matrix with a numeric `design` matrix, or a list
with `counts` and `design`, and needs neither DESeq2 nor SummarizedExperiment
for that. The [R guide](r-wrapper.md) covers these inputs and the low-level
`*Rust` functions.
