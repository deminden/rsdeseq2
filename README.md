# [![rsdeseq2](docs/rsdeseq2.svg)](https://denisdemin.com/software/rsdeseq2/)

**DESeq2-compatible RNA-seq differential expression in Rust** by [Denis Demin](https://denisdemin.com/)<br>
The CLI and Rust library run without R or DESeq2. The R package wraps the same engine.

[![Download](docs/download.svg)](https://github.com/deminden/rsdeseq2/releases/latest)
[![Docs](docs/guides.svg)](docs/README.md)
[![Project site](docs/site.svg)](https://denisdemin.com/software/rsdeseq2/)

## Installation

[Download a binary](https://github.com/deminden/rsdeseq2/releases/latest) for Linux, macOS, or Windows.
Source builds require **Rust 1.96.0+** and Cargo.

**Command line** · [CLI guide](docs/cli.md)

```sh
cargo install rsdeseq2 --locked
```

**Rust library** · [crates.io](https://crates.io/crates/rsdeseq2) · [API reference](https://docs.rs/rsdeseq2)

```sh
cargo add rsdeseq2
```

**R package** · [R guide](docs/r-wrapper.md)

With R and its native build tools installed, run this from the repository root.

```sh
R CMD INSTALL r-pkg/rsdeseq2
```

<details>
<summary>Build from a local checkout</summary>

From the repository root, install the CLI.

```sh
cargo install --path crates/rsdeseq2 --locked
```

From your Rust project, add a local copy of the library.

```sh
cargo add rsdeseq2 --path /path/to/rsdeseq2/crates/rsdeseq2
```

</details>

<a name="compare-treated-and-control-samples"></a>

## Treated vs. control

- `counts.tsv` — a `gene` column followed by raw counts for each sample.
- `samples.tsv` — matching `sample` IDs and a `condition` of `control` or `treated`.

Both examples write log2 fold changes and adjusted p-values to
`differential_expression.tsv`. A positive log2 fold change means higher
expression in treated samples.

<a name="rust"></a>
<details>
<summary><strong>Rust example</strong> · <code>DeseqBuilder</code></summary>

Save as `src/main.rs` and run `cargo run` with both TSV files in your project directory.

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

[Analysis API](docs/design/run-entry-point.md) ·
[Design matrix example](crates/rsdeseq2/README.md#rust-usage)

</details>

<a name="r"></a>
<details>
<summary><strong>R example</strong> · <code>rsdeseq2::DESeq</code></summary>

Run in the directory containing both TSV files.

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

[Supported R inputs](docs/r-wrapper.md#fitting-and-stored-objects)

</details>

<details>
<summary>Supported methods and limits</summary>

- Ratio and `poscounts` size factors, or supplied normalization factors.
- Dispersion estimation, negative-binomial Wald and likelihood-ratio tests,
  coefficients, contrasts, and adjusted p-values.
- Cook's distance, outlier replacement and refitting, and independent filtering.
- VST, rlog, normal shrinkage, and documented `ashr`- and `apeglm`-style workflows.

R support covers documented formula terms and selected Bioconductor objects.
Custom formula functions, `glmGamPoi`, and plotting are outside this scope.

[Compatibility](docs/compatibility.md) · [Methods by interface](docs/native-supported-contract.md) ·
[Algorithms](docs/algorithms.md)

</details>

## Validation and performance

Across **11 GTEx v8 Kidney Cortex contrasts**, rsdeseq2 0.8.0 and
[DESeq2 1.54.0](https://bioconductor.org/packages/3.24/bioc/html/DESeq2.html)
agreed on every significance call at adjusted p-value cutoffs of 0.05 and 0.1.

<details>
<summary>Precision by result column</summary>

| Result | Maximum absolute difference |
| --- | ---: |
| Log2 fold change | `4.97e-6` |
| Standard error | `2.83e-5` |
| p-value | `2.16e-5` |
| Adjusted p-value | `4.15e-4` |

Missing values matched the independent Bioconductor 3.24 reference in every result column.

[Precision report](docs/reports/precision-deseq2-1.54.0.md) ·
[Per-contrast measurements](docs/data/precision_1.54.0_compatible.tsv) ·
[Significance checks](docs/data/precision_1.54.0_significance.tsv)

</details>

### Release-build benchmark

![rsdeseq2 0.8.0 on Apple M5. One worker took 34.04 s at 249.59 MiB peak memory. Four workers took 12.12 s at 252.62 MiB.](docs/release-timings.svg)

[**0.8.0**](docs/releases/0.8.0.md) · Apple M5 · 11 contrasts · [Timings](docs/data/precision_0.8.0_release_timings.tsv)

<details>
<summary>Benchmark and validation settings</summary>

Both comparisons used Compatible mode with the Portable profile. Wald fits
estimated normalization and dispersions with Cook's masking, count replacement,
and independent filtering disabled.

Wall time sums the per-contrast medians from three alternating pairs.
Peak memory is the highest resident set size across runs.

[Benchmark procedure](docs/benchmarks.md#080-release-build-comparison) ·
[Reproducibility](docs/reproducibility.md)

</details>

## Project and support

[Report an issue](https://github.com/deminden/rsdeseq2/issues) with the version,
command or API call, and input dimensions. For comparisons, include R and DESeq2 versions.

[Releases](https://github.com/deminden/rsdeseq2/releases) · [Contributing](CONTRIBUTING.md) ·
[Development](docs/development.md) · [MIT](LICENSE)

<details>
<summary>Citation and license</summary>

Cite the exact rsdeseq2 release you used. For the method, cite
Love, Huber, and Anders (2014),
[Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8).

rsdeseq2 is an independent [MIT-licensed](LICENSE) implementation.
Its Rust dependencies are available under MIT, the Unlicense, or Zlib across
all feature combinations. External validation datasets retain their own terms.

[Provenance](docs/provenance/ledger.md) · [Third-party notices](THIRD_PARTY_NOTICES.md) ·
[Dependency licenses](docs/provenance/dependencies.md)

</details>

[![Rust build status](https://github.com/deminden/rsdeseq2/actions/workflows/rust.yml/badge.svg?branch=main)](https://github.com/deminden/rsdeseq2/actions/workflows/rust.yml)
