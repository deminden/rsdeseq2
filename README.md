# rsdeseq2

[![Project license MIT](https://img.shields.io/badge/project%20license-MIT-blue.svg)](LICENSE)

`rsdeseq2` runs DESeq2-compatible RNA-seq differential expression analyses in
Rust. Use it from the command line, as a Rust library, or as an R package.
The CLI and Rust library run without R or DESeq2.

In two paired single-worker runs on an Apple M5, the rsdeseq2 0.7.0 CLI ran
**4.4× as fast as DESeq2** and used **85% less peak RAM** for a differential
expression analysis of 56,200 genes across 61 GTEx samples.
[0.7.0 benchmark measurements](docs/reports/precision-baseline-0.7.0.md#release-measurements)

## Installation

The steps below build the **0.8.0 development version**. You’ll need
**Rust 1.96.0 or newer** with Cargo. For published versions, see
[crates.io](https://crates.io/crates/rsdeseq2) and
[GitHub Releases](https://github.com/deminden/rsdeseq2/releases).

### Rust library

From your application, add the library using the path to your local copy.

```sh
cargo add rsdeseq2 --path /path/to/rsdeseq2/crates/rsdeseq2
```

Use `DeseqBuilder::run(&Analysis)` to run a full analysis or stop after a
specific stage. [Rust example](crates/rsdeseq2/README.md#rust-usage) ·
[Analysis API](docs/design/run-entry-point.md)

### R package

With R and its native build tools installed, run this from the repository root.

```sh
R CMD INSTALL r-pkg/rsdeseq2
```

The R package accepts matrices, lists, formulas, and supported `DESeqDataSet`
inputs. [R usage guide](docs/r-wrapper.md)

### Command line

From the repository root, install the `rsdeseq2` command.

```sh
cargo install --path crates/rsdeseq2 --locked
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

R-style formula evaluation and `ashr`- and `apeglm`-style shrinkage are
experimental. The R package supports selected Bioconductor result objects.
`glmGamPoi`, plotting, and custom formula functions are outside the supported
workflows.
[Compatibility guide](docs/compatibility.md) ·
[Supported methods by interface](docs/native-supported-contract.md)

## Validation and Performance

Compatible mode in 0.8.0 targets the current stable DESeq2 release,
1.54.0 in Bioconductor 3.24. [DESeq2 release](https://bioconductor.org/packages/release/bioc/html/DESeq2.html)
· [0.8.0 compatibility measurements](docs/reports/precision-deseq2-1.54.0.md)

Portable Compatible fits were compared with an independent DESeq2 1.54.0
reference across eleven GTEx v8 Kidney Cortex Wald contrasts. The fits
estimated normalization and dispersions with Cook’s masking, count
replacement and independent filtering disabled. The result fields matched
the reference missingness pattern. There were zero significance changes
at adjusted p-value cutoffs of 0.05 and 0.1. These are the maximum
absolute differences across the eleven contrasts.

| Log2 fold change | Standard error | p-value | Adjusted p-value |
| ---: | ---: | ---: | ---: |
| `4.97e-6` | `2.83e-5` | `2.16e-5` | `4.15e-4` |

[Per-contrast precision measurements](docs/data/precision_1.54.0_compatible.tsv)

### Single-worker benchmark

The paired Portable Compatible benchmark across the eleven full GTEx
contrasts finished in 39.82 seconds after moving per-sample dispersion
and IRLS arithmetic checks out of the hot loops. The preceding build
took 42.00 seconds. The totals sum the median wall time over three
alternating pairs per contrast, including startup, loading inputs,
fitting and writing results. All result files matched byte for byte.
[Timing and memory measurements](docs/reports/0.8.0-hot-loop-checks.md) ·
[Benchmark procedure](docs/benchmarks.md#full-quantification)

## Documentation

- [0.8.0 development notes](docs/releases/0.8.0.md)
- [Algorithms](docs/algorithms.md)
- [Benchmarks](docs/benchmarks.md) and [reproducibility](docs/reproducibility.md)
- [Development guide](docs/development.md) and [release checklist](docs/release.md)

## Support and Citation

When reporting a bug or a difference from DESeq2, include the rsdeseq2 version,
the command or API call, the input dimensions, and the comparison versions of
R and DESeq2. [GitHub Issues](https://github.com/deminden/rsdeseq2/issues)

Cite the exact rsdeseq2 release you used. For the statistical method, cite
Love, Huber, and Anders (2014).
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
