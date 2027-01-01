# rsdeseq2

[![crates.io](https://img.shields.io/crates/v/rsdeseq2.svg)](https://crates.io/crates/rsdeseq2)
[![docs.rs](https://img.shields.io/docsrs/rsdeseq2)](https://docs.rs/rsdeseq2)
[![Rust](https://github.com/deminden/rsdeseq2/actions/workflows/rust.yml/badge.svg)](https://github.com/deminden/rsdeseq2/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

`rsdeseq2` runs DESeq2's RNA-seq differential expression analysis in Rust,
with DESeq2's defaults and results, and is ready for use in differential
expression studies. Use it from the command line, as a Rust library, or as an
R package; the command line and library need neither R nor DESeq2.

**At default settings the command line is 10.7× faster than DESeq2 with 8.2×
less memory, and the R package is 5.2× faster, with the same significant
genes.** With outlier handling and filtering off, the command line is 10.3×
faster with 9.0× less memory. On 1,000 samples in two groups it is 6.8×
faster with one worker and 22.6× faster with four.

## Installation

### Command line

[Download for Linux, macOS or Windows](https://github.com/deminden/rsdeseq2/releases/latest).
Each release includes a `SHA256SUMS` file to verify the download.

To install with Cargo, use Rust 1.96 or newer:

```sh
cargo install rsdeseq2 --locked
```

[CLI guide](docs/cli.md)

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
  "https://github.com/deminden/rsdeseq2/releases/download/v0.14.3/rsdeseq2_0.14.3.tar.gz",
  repos = NULL, type = "source"
)
```

[R package guide](r-pkg/rsdeseq2/README.md) ·
[Moving from DESeq2](docs/from-deseq2.md)

### Building from a checkout

```sh
cargo install --path crates/rsdeseq2 --locked   # command line
scripts/release/build_r_source.sh .             # R source package
R CMD INSTALL rsdeseq2_0.14.3.tar.gz
```

## Speed and memory

Eleven GTEx v8 kidney cortex contrasts of 56,200 genes each, run one after
another on an Apple M5, with one worker for each tool:

| | rsdeseq2 | DESeq2 1.54.2 | Improvement |
| --- | ---: | ---: | ---: |
| **Command line, default settings** | | | |
| Total time | 17.8 s | 190.9 s | **10.7× faster** |
| Peak memory | 225 MiB | 1,851 MiB | **8.2× less** |
| **Command line; masking, replacement and filtering off** | | | |
| Total time | 17.1 s | 176.1 s | **10.3× faster** |
| Peak memory | 198 MiB | 1,781 MiB | **9.0× less** |
| **R package, default settings** | | | |
| `DESeq()` and `results()` | 30.7 s | 159.7 s | **5.2× faster** |
| Peak memory of the R process | 1,126 MiB | 1,792 MiB | **1.6× less** |

Command-line times cover the whole run, reading the counts included. The R
rows time the two calls alone, and their memory includes R and the input.

rsdeseq2 also runs in parallel, with identical results for any number of
workers. With 4 workers the command line took 5.5 s at default settings and
5.2 s with those steps off, with peak memory of 227 MiB and 202 MiB.
[Benchmarks and how to reproduce them](docs/benchmarks.md#0120-comparison-with-deseq2)
· Timing data: [command line](docs/data/benchmark_0.12.0_deseq2_1.54.2_timings.tsv),
[R package](docs/data/benchmark_r_0.12.0_deseq2_1.54.2_timings.tsv)

### Large cohorts

Time grows in step with the number of samples. The command line on 20,000
simulated genes and two groups, at default settings:

| Samples | rsdeseq2, 1 worker | rsdeseq2, 4 workers | DESeq2 | 1 worker | 4 workers |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.9 s | 0.3 s | 9.4 s | **10.8× faster** | **34.8× faster** |
| 250 | 1.9 s | 0.6 s | 16.6 s | **8.6× faster** | **28.7× faster** |
| 500 | 3.9 s | 1.2 s | 29.1 s | **7.5× faster** | **24.9× faster** |
| 1,000 | 8.0 s | 2.4 s | 54.0 s | **6.8× faster** | **22.6× faster** |

[Designs with covariates, memory and method](docs/benchmarks.md#0120-large-cohorts)
· [Timing data](docs/data/benchmark_cohort_0.12.0_deseq2_1.54.2_timings.tsv)

### Agreement

In all eleven contrasts at default settings both tools called the same genes
significant at adjusted p-values below 0.05 and 0.1, with no difference in
which values were missing; the largest adjusted p-value difference was
2.06e-4, no more than DESeq2's own results move when its samples are
reordered. [Validation](#validation)
· [Agreement data](docs/data/defaults_agreement_0.9.0_deseq2_1.54.2.tsv)

### Known limitations

- No plotting functions.
- No custom functions in design formulas; precompute a numeric model matrix.
- No `glmGamPoi` fitting.
- Bioconductor objects: `DESeqDataSet` input and the result and transform
  objects DESeq2 returns; other object operations are not covered.
- DESeq2 1.54.2 is the reference version. In designs with about 80 coefficients
  or more, such as 80 pairs, its dispersions can be wrong; rsdeseq2 corrects
  them by default and reproduces DESeq2 with `--precision deseq2`.
  [Details](docs/deseq2-quirks.md#where-the-default-differs-from-deseq2)
- The development version of DESeq2, 1.55, changes its method and gives other
  results. rsdeseq2 follows the released 1.54.2.
  [What changes](docs/compatibility.md#versions-of-deseq2-and-r)

[Compatibility guide](docs/compatibility.md) ·
[Moving from DESeq2](docs/from-deseq2.md)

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
- Test several contrasts from one fit, with `rsdeseq2 wald-batch` or R's
  `resultsList()`.
- Apply Cook’s distance diagnostics, outlier replacement and refitting, and
  independent filtering.
- Test differential transcript expression and usage from kallisto, kallistors,
  Salmon or RSEM output, with the counts' quantification uncertainty taken into account.
  [Transcript-level guide](docs/transcripts.md)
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

DESeq2 is not reproducible to the last digit. Given the same samples in a
different order, it sums in a different order, and its results move. That
spread is the natural yardstick for how closely a reimplementation can be
expected to match.

On the eleven GTEx contrasts at default settings, the table sets the largest
difference between rsdeseq2 and DESeq2 beside the largest difference between
DESeq2 on the original sample order and DESeq2 on two other orders.

| Field | rsdeseq2 vs DESeq2 | DESeq2 vs DESeq2, reordered |
| --- | ---: | ---: |
| Dispersion | 1.19e-4 | 1.19e-4 |
| Log2 fold change | 5.95e-7 | 9.20e-7 |
| Standard error | 2.83e-5 | 2.83e-5 |
| Wald statistic | 1.95e-4 | 1.95e-4 |
| p-value | 2.16e-5 | 2.64e-5 |
| Adjusted p-value | 2.06e-4 | 2.06e-4 |

Over the eleven contrasts together, in no field is rsdeseq2 further from
DESeq2 than DESeq2 is from itself. Within a single contrast either distance
can be the larger. Neither comparison has a missing-value mismatch or an adjusted p-value on the
other side of 0.05 or 0.1. With Cook's masking, outlier replacement and
independent filtering off, so that every gene is compared, the largest
differences are 4.97e-6 in the log2 fold change, 2.83e-5 in the standard
error, 2.16e-5 in the p-value and 4.15e-4 in the adjusted p-value, again
inside DESeq2's own spread.
[Reordering data](docs/data/gtex_reorder_envelope_deseq2_1.54.2.tsv)
· [Per-contrast measurements](docs/data/precision_1.54.0_compatible.tsv)

The largest adjusted p-value difference is one gene,
`ENSG00000198786.2` in `condition_blocked`. DESeq2's search for its
dispersion stops one step early, because the last improvement falls just
under the stopping tolerance in DESeq2's rounding; in exact arithmetic it is
just over, and rsdeseq2 takes the step. The dispersion difference of 1.19e-4
carries through to the p-value. Given the same samples in four other orders,
DESeq2 takes that step too and returns rsdeseq2's value.
[Sample-order probe](docs/provenance/observations/sample_order_deseq2_1542/sample_order_condition_blocked.tsv)
· [Precision report](docs/reports/precision-deseq2-1.54.0.md)

At default settings, on a 3,745-gene GTEx panel with 61 samples whose DESeq2
1.54.2 reference replaced outliers in 50 genes, rsdeseq2 called the same
8 genes significant at 0.1, with 0 differing, and the largest adjusted
p-value difference was 4.21e-14.
[Agreement data](docs/data/defaults_agreement_0.9.0_deseq2_1.54.2.tsv)

### A second dataset: airway

The `airway` data (Himes et al. 2014) hold 8 samples of airway smooth-muscle
cells from four donors, untreated and treated with dexamethasone. Both
packages ran DESeq2's vignette analysis at default settings on the
22,369 genes with at least ten reads, with design `~ dex`:

| Output | rsdeseq2 vs DESeq2 | DESeq2 vs DESeq2, reversed |
| --- | ---: | ---: |
| Dispersion | 1.44e-7 | 4.01e-8 |
| Wald adjusted p-value | 9.26e-7 | 4.77e-8 |
| Likelihood-ratio adjusted p-value | 9.26e-7 | 7.58e-7 |
| Normal-shrunken log2 fold change | 6.73e-8 | 2.89e-8 |
| apeglm-shrunken log2 fold change | 1.95e-6 | 2.16e-6 |
| VST values | 7.11e-15 | 1.50e-10 |
| rlog values | 1.87e-10 | 4.32e-11 |

No adjusted p-value crosses 0.05 or 0.1. rsdeseq2 fitted the model in
0.26 s, DESeq2 in 1.84 s.
[Comparison data](docs/data/airway_dex_deseq2_1.54.2_comparison.tsv)

ashr shrinkage is the exception, and the cause is ashr. rsdeseq2's
estimates differ from DESeq2's by at most 3.02e-7, yet ashr itself, given
the two sets, fits mixtures whose log-likelihoods differ by 0.34 and returns
shrunken fold changes up to 0.435 apart. Given the same estimates,
rsdeseq2 and ashr agree to 6.35e-14.
[ashr data](docs/data/airway_dex_ashr_inputs.tsv)

With design `~ cell + dex`, three residual degrees of freedom remain. For
so few, DESeq2 estimates the dispersion prior variance by a fixed-seed
simulation, and gets 0.5285; rsdeseq2 computes the value the simulation
estimates, 0.5365, one step of DESeq2's grid away. The dispersions then
differ by up to 0.133 and 14 genes change side of 0.1. Given rsdeseq2's prior
variance, DESeq2's adjusted p-values match rsdeseq2's to 1.71e-6, with
0 genes changing side.
[Comparison data](docs/data/airway_cell_dex_deseq2_1.54.2_comparison.tsv)
· [Prior variance spec](docs/provenance/specs/low_df_prior_variance.md)

## Documentation

- [0.14.3 release notes](docs/releases/0.14.3.md)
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

