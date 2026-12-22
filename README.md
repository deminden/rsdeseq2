# rsdeseq2

[![crates.io](https://img.shields.io/crates/v/rsdeseq2.svg)](https://crates.io/crates/rsdeseq2)
[![docs.rs](https://img.shields.io/docsrs/rsdeseq2)](https://docs.rs/rsdeseq2)
[![Rust](https://github.com/deminden/rsdeseq2/actions/workflows/rust.yml/badge.svg)](https://github.com/deminden/rsdeseq2/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

`rsdeseq2` runs DESeq2's RNA-seq differential expression analysis in Rust,
with DESeq2's defaults and results. Use it from the command line, as a Rust
library, or as an R package; the command line and library need neither R nor
DESeq2.

On eleven GTEx v8 kidney cortex contrasts of 56,200 genes each, run one after
another with one worker on an Apple M5:

| | rsdeseq2 0.9.0 | DESeq2 1.54.2 |
| --- | ---: | ---: |
| Total time, default settings | 67.6 s | 189.6 s |
| Peak memory, default settings | 416 MiB | 1,851 MiB |
| Total time, masking, replacement and filtering off | 34.2 s | 175.5 s |

At default settings rsdeseq2 was 2.8× faster; with 4 workers it took 23.7 s.
In all eleven contrasts both tools called the same genes significant at
adjusted p-values below 0.05 and 0.1, with no difference in which values were
missing; the largest adjusted p-value difference was 2.06e-4.
[Benchmarks](docs/benchmarks.md#090-comparison-with-deseq2)
· [Agreement data](docs/data/defaults_agreement_0.9.0_deseq2_1.54.2.tsv)

### Known limitations

- No plotting functions.
- No custom functions in design formulas; precompute a numeric model matrix.
- No `glmGamPoi` fitting.
- Bioconductor objects: `DESeqDataSet` input and the result and transform
  objects DESeq2 returns; other object operations are not covered.
- DESeq2 1.54.2 is the reference version.

[Compatibility guide](docs/compatibility.md) ·
[Moving from DESeq2](docs/from-deseq2.md)

## Installation

### Command line

```sh
cargo install rsdeseq2 --locked
```

This needs Rust 1.96 or newer. Prebuilt binaries for Linux, macOS and
Windows are attached to each [GitHub release](https://github.com/deminden/rsdeseq2/releases),
with a `SHA256SUMS` file to check them against. [CLI guide](docs/cli.md)

### Rust library

```sh
cargo add rsdeseq2
```

Use `DeseqBuilder::run(&Analysis)` to run a full analysis or stop after a
specific stage. [Rust example](crates/rsdeseq2/README.md#rust-usage) ·
[API reference](https://docs.rs/rsdeseq2)

### R package

The R package is installed from source and compiles its Rust core, so it
needs Rust 1.96 or newer and a C toolchain (Xcode Command Line Tools on macOS,
Rtools on Windows). Install the source package attached to the release:

```r
install.packages(
  "https://github.com/deminden/rsdeseq2/releases/download/v0.9.0/rsdeseq2_0.9.0.tar.gz",
  repos = NULL, type = "source"
)
```

[R package guide](r-pkg/rsdeseq2/README.md) ·
[Moving from DESeq2](docs/from-deseq2.md)

### Building from a checkout

```sh
cargo install --path crates/rsdeseq2 --locked   # command line
scripts/release/build_r_source.sh .             # R source package
R CMD INSTALL rsdeseq2_0.9.0.tar.gz
```

## Compare treated and control samples

In `counts.tsv`, put gene IDs in the first column (`gene`) and raw counts
in one column per sample. In `samples.tsv`, use two columns, `sample` and
`condition`. Give each sample a matching ID and label it `control` or
`treated`.

Both examples write `differential_expression.tsv` with per-gene log2 fold
changes and adjusted p-values. Positive log2 fold changes mean higher
expression in the treated group.

### Rust

Save this as `src/main.rs` in your Rust project. Run `cargo run` from the
project directory with both TSV files there.

```rust
use rsdeseq2::io::{
    align_sample_levels_to_samples, read_count_matrix_tsv, read_sample_levels_tsv,
    write_deseq_results_tsv,
};
use rsdeseq2::prelude::{Analysis, DeseqBuilder, DesignMatrix, ResultColumn};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let counts = read_count_matrix_tsv("counts.tsv")?;
    let samples = read_sample_levels_tsv("samples.tsv")?;
    let sample_names = counts.sample_names().ok_or("missing sample names")?;
    let conditions = align_sample_levels_to_samples(&samples, sample_names)?;

    // Each row is an intercept followed by the treated-group indicator.
    let mut values = Vec::with_capacity(2 * conditions.len());
    for condition in conditions {
        let treated = match condition.as_str() {
            "control" => 0.0,
            "treated" => 1.0,
            _ => return Err(format!("unknown condition: {condition}").into()),
        };
        values.extend([1.0, treated]);
    }
    let design = DesignMatrix::from_row_major(
        counts.n_samples(),
        2,
        values,
        Some(vec!["Intercept".into(), "treated_vs_control".into()]),
    )?;

    let analysis = Analysis::new(&counts, &design)
        .result(ResultColumn::Name("treated_vs_control"));
    let output = DeseqBuilder::new().run(&analysis)?;
    let results = output.results().ok_or("analysis returned no results")?;
    write_deseq_results_tsv("differential_expression.tsv", results)?;
    Ok(())
}
```

This request uses the defaults of `DESeq()` and `results()`, including outlier
replacement for groups of seven or more samples. Add
`.replacement(Replacement::Off)` to fit the counts as given.

### R

The R package runs the same comparison.

```r
counts <- as.matrix(read.delim("counts.tsv", row.names = 1, check.names = FALSE))
samples <- read.delim("samples.tsv", row.names = 1)
stopifnot(all(colnames(counts) %in% rownames(samples)))
samples <- samples[colnames(counts), , drop = FALSE]
samples$condition <- factor(samples$condition, levels = c("control", "treated"))

design <- model.matrix(~ condition, data = samples)
fit <- rsdeseq2::DESeq(counts, design = design)
res <- as.data.frame(rsdeseq2::results(fit, name = "conditiontreated"))

write.table(
  data.frame(gene = rownames(res), res),
  "differential_expression.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)
```

For the same workflow from the command line, see the [CLI guide](docs/cli.md).

## Supported Workflows

- Estimate size factors with the ratio or `poscounts` method, or supply
  normalization factors.
- Estimate dispersions and run negative-binomial Wald or likelihood-ratio
  tests. Test coefficients or contrasts and compute adjusted p-values.
- Apply Cook’s distance diagnostics, outlier replacement and refitting, and
  independent filtering.
- Run variance-stabilizing (VST) and regularized log (rlog) transformations,
  or shrink log fold changes with the normal method.

Formula evaluation supports the documented R-style terms. Shrinkage supports
the documented `ashr`- and `apeglm`-style workflows. The R package accepts
selected Bioconductor result objects.
`glmGamPoi`, plotting, and custom formula functions are outside the supported
workflows.
[Compatibility guide](docs/compatibility.md) ·
[Supported methods by interface](docs/native-supported-contract.md)

## Validation

The table gives the largest absolute differences from an independent DESeq2
reference across the same eleven contrasts, with Cook's masking, outlier
replacement and independent filtering switched off. Those three steps set
p-values to missing or change the counts that are fitted, so switching them
off compares the fit of every gene. The result fields had the reference's
missing-value pattern, and no adjusted p-value crossed 0.05 or 0.1.

| Log2 fold change | Standard error | p-value | Adjusted p-value |
| ---: | ---: | ---: | ---: |
| 4.97e-6 | 2.83e-5 | 2.16e-5 | 4.15e-4 |

The largest adjusted p-value difference is one gene,
`ENSG00000198786.2` in `condition_blocked`.
DESeq2 stopped its search for that gene's dispersion one step earlier than
rsdeseq2, because the last improvement fell just under the stopping tolerance
in DESeq2's arithmetic; in exact arithmetic it is just over, and rsdeseq2
takes the extra step. The dispersion difference of 1.19e-4 carries through to
the p-value. It is DESeq2's own rounding noise: given the same samples in four
other orders, DESeq2 takes the extra step as well and returns rsdeseq2's
value, and its adjusted p-value for the gene moves by the same amount.
[Sample-order probe](docs/provenance/observations/sample_order_deseq2_1542/sample_order_condition_blocked.tsv)
[Precision report](docs/reports/precision-deseq2-1.54.0.md)
· [Per-contrast measurements](docs/data/precision_1.54.0_compatible.tsv)

At default settings, on a 3,745-gene GTEx panel with 61 samples whose DESeq2
1.54.2 reference replaced outliers in 50 genes, rsdeseq2 called the same
8 genes significant at 0.1, with
0 differing, and the largest adjusted
p-value difference was 4.21e-14.
[Agreement data](docs/data/defaults_agreement_0.9.0_deseq2_1.54.2.tsv)

## Documentation

- [0.9.0 release notes](docs/releases/0.9.0.md)
- [Algorithms](docs/algorithms.md)
- [Benchmarks](docs/benchmarks.md) and [reproducibility](docs/reproducibility.md)
- [Development guide](docs/development.md) and [release checklist](docs/release.md)

## Support and Citation

When reporting a bug or a difference from DESeq2, include the rsdeseq2 version,
the command or API call, the input dimensions, and the comparison versions of
R and DESeq2. [GitHub Issues](https://github.com/deminden/rsdeseq2/issues)

Cite the exact rsdeseq2 release you used; `CITATION.cff` gives the citation
(GitHub's "Cite this repository"). For the statistical method, cite Love,
Huber, and Anders (2014).
[Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8)

## License

The project’s source code is [MIT-licensed](LICENSE). It is an independent
implementation: the [provenance ledger](docs/provenance/ledger.md) records,
file by file, the papers, documentation and black-box R runs each part was
written from. The [third-party notices](THIRD_PARTY_NOTICES.md) name the
published coefficients and public-domain tables it uses. Every Rust
dependency of the crates, the CLI and the R package, with any features, is
available under MIT, the Unlicense or Zlib
([dependency report](docs/provenance/dependencies.md)); locale collation
comes from the project's own `rcompat-collate` crate.
External validation datasets retain their own terms.

