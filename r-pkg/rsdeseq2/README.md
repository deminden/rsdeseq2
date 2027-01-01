# rsdeseq2 R Package

This package provides R access to the `rsdeseq2` Rust core. It builds and
statically links the core from source, so Rust and Cargo are required to install
the package. It supports matrix and formula-driven Wald/LRT workflows and
selected DESeq2-shaped helpers, but not every Bioconductor object operation.

For `DESeqDataSet` inputs, the fit attaches Rust `mu` and original `cooks`
assays, fitted row metadata, and per-coefficient MLE/SE columns. It performs
Cook's outlier replacement and refits eligible rows by default when the design
has samples with at least seven replicates. Set `minReplicatesForReplace = Inf`
to disable replacement, or lower the threshold (minimum 3) for smaller designs.
Original counts and Cook's distances are retained. When genes are replaced,
the dataset also gets `replaceCounts` and `replaceCooks` assays.
`results()` metadata includes the replacement threshold, eligible samples, and
refit rows.

The R package uses R 4.6.2 and DESeq2 1.54.2 as its compatibility
reference. Each fixture records its reference versions. The development version of
DESeq2, 1.55, changes its method and gives other results.
[Versions of DESeq2](../../docs/compatibility.md#versions-of-deseq2-and-r)

## Installation

The package is installed from source and compiles its Rust core during
installation, so it needs:

- R 4.6 or later with the usual tools for building packages from source
  (Xcode Command Line Tools on macOS, Rtools on Windows, a C compiler on Linux);
- Rust 1.96 or later with Cargo, from <https://rustup.rs>;
- the Bioconductor packages `DESeq2` and `SummarizedExperiment` for
  `DESeqDataSet` input, `lfcShrink()` and the transformations. Matrix and list
  input needs neither.

Each [GitHub release](https://github.com/deminden/rsdeseq2/releases) carries
the checked source package, `rsdeseq2_<version>.tar.gz`, listed in its
`SHA256SUMS`:

```r
install.packages(
  "https://github.com/deminden/rsdeseq2/releases/download/v0.14.3/rsdeseq2_0.14.3.tar.gz",
  repos = NULL, type = "source"
)
```

The source package contains every Rust crate it needs, so the build runs
offline. From a repository checkout, run `scripts/release/build_r_source.sh .`
and install the archive it writes; the package directory alone lacks those
crates.

A clean install took 23 seconds on the release machine (Apple M5, 10 cores),
20 of them compiling Rust; expect longer on machines with fewer cores.
Coming from DESeq2? See [Moving from DESeq2](../../docs/from-deseq2.md).

## Run an Analysis

```r
library(rsdeseq2)

counts <- matrix(
  c(10L, 12L, 20L, 24L,
    5L,  7L,  6L,  8L,
    100L, 80L, 90L, 120L),
  nrow = 3L,
  byrow = TRUE
)
design <- cbind(Intercept = 1, condition = c(0, 0, 1, 1))
fit <- DESeq(list(counts = counts, design = design), fitType = "mean")
results(fit, independentFiltering = FALSE)
```

`DESeq()` also accepts a numeric model matrix through `design`, and a
Bioconductor `DESeqDataSet` when `SummarizedExperiment` is installed. Formula
design metadata is parsed in R; supported formula expressions, frames, offsets,
and model matrices are calculated in the shared Rust core. Custom formula
functions are rejected before execution. LRT calls require a reduced design
matrix or formula. The returned `rsdeseq2RustFit` stores coefficient estimates,
covariance, size factors, the Rust result table, count matrix, and design
metadata. `results()` supports named coefficients and DESeq2-style contrasts.
Existing dataset size factors, normalization factors, observation-weight
assays, and formula offsets are forwarded into the Rust fit.
When input is a `DESeqDataSet`, `DESeq()` returns that dataset with fit state
attached in metadata; matrix and list inputs return `rsdeseq2RustFit`.
`estimateDispersionsRust()` returns the final per-gene dispersion estimates
from the same Rust workflow.

For transcript counts with bootstrap or Gibbs samples, see
[transcript-level analysis](../../docs/transcripts.md). Bootstrap samples that kallistors
wrote with `--bootstrap-matrix` are read by the command line only.

For `DESeqDataSet` inputs, `vst()` and
`varianceStabilizingTransformation()` return `DESeqTransform` objects, while
`rlog()` also supports reuse of supplied frozen gene intercepts and a shared
sample-effect prior variance. The main transformation fits run in Rust and honor
design/blind mode, normalization factors, observation weights, and formula
offsets. `lfcShrink()` supports `type="normal"` for a named or indexed Wald
coefficient or an expanded-design factor-level, numeric, or list contrast from
a dataset fitted with `rsdeseq2::DESeq()`; the contrast route uses the Rust
expanded-model refit. Numeric contrasts require a supplied result table; list
contrasts average selected expanded coefficients and need supplied results
when their names are absent from the unshrunk design. The returned
`DESeqResults` records the estimated beta-prior variances. `type="ashr"` returns native posterior means/SDs and s-values, while
`type="apeglm"` uses native negative-binomial fitting for
named/indexed coefficients and returns posterior SDs and s-values. Formula
interactions are rejected for normal shrinkage. Cleaned coefficient aliases
work for transformed-factor formulas; factor-level contrast syntax remains
unsupported when DESeq2 cannot resolve its coefficient names.

The default optional shrinkage workflows, general apeglm likelihoods,
`nbinomR` and beta-binomial `betabinR`/`betabinCR`/`betabinC` run in Rust.
General likelihood functions are translated from
restricted expressions without R execution. MAP-only `nbinomC*` and `betabinC*`
use native random starts with portable R state import/export. The
[current supported contract](../../docs/native-supported-contract.md) records
method/analysis options and explicit unsupported cases.
Ordered factors use
polynomial coordinates; select their named coefficients or supply numeric
contrasts rather than treatment-style factor-level contrasts.

## Supported Helpers

The package also exposes `estimateSizeFactorsRust()`, `normalizedCountsRust()`,
`baseMeanRust()`, `baseMetadataRust()`, `applyCooksCutoffRust()`,
`resultsTableRust()`, `waldFitRust()`, `lrtFitRust()`, `nbinomWaldTestRust()`,
`nbinomLRTRust()`, `resultsNames()`, `resolveResultsContrastRust()`, and
`applyIndependentFilteringRust()`.

These helpers call Rust through registered `.Call` bridges. Legacy `native`
arguments remain accepted for source compatibility; they no longer select an R
implementation. Full DESeq2 diagnostic assays and every DESeq2 fitting option
remain outside this package's implemented scope.

The Rust core validation summary and benchmark scope are documented in the
[repository README](../../README.md#validation) and
[benchmark report](../../docs/benchmarks.md).

Native ashr likelihoods/optimizers, apeglm grid and uncertainty analysis,
restricted expressions, random states and work controls are described in the
[current R guide](../../docs/r-wrapper.md). All supported statistics use the
standalone Rust engine; R handles translation and objects.
