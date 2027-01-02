# Testing and numerical parity

Independent original R references check accuracy, and separate standalone and
wrapped runs check interface equality.

<a id="ci-status"></a>

## Validation status

### 0.14.4 validation

| Check | Result |
| --- | --- |
| Portable golden replay | Compatible and Converged fields identical to 0.14.3's |
| `wald` with parametric and local trends, both precisions, on four datasets; `vst` with a local trend | Tables byte-identical to 0.14.3's |
| Direct local fits of `rcompat-locfit` 0.2.2, 360 predictions in 24 random fits | Within 2.2e-13 of a 50-digit calculation, 7.1e-14 in 0.2.1 |
| Repeated sample and gene names with size and normalization factors | Errors that name the repeated label. 0.14.3 wrote a table with a wrong factor |
| Output paths that end in `/` or `/.` | Errors before any file changes. 0.14.3 replaced the file |

### 0.14.3 validation

| Check | Result |
| --- | --- |
| Portable golden replay | Compatible and Converged fields identical to 0.14.2's |
| `transcripts` on three quantifications of a muscle library with 60 bootstraps, GENCODE v50, at transcript and gene level | Tables byte-identical to 0.14.2's |
| Bootstrap matrix of kallistors 0.11.1 against its usual layout, the same library | Overdispersions within 1.2e-4 relative, from the rounding in the file |
| Overdispersions of kallistors 0.11.1 output | Equal to edgeR 5.0.1's to 1e-13 relative |
| `airway`, design `~ dex`, against DESeq2 1.54.2 with R 4.6.2 and with R 4.7.0 under development (r91209) | Adjusted p-values within 1e-6; the same genes below 0.05 and 0.1 |
| R tests with R 4.7.0 under development and DESeq2 1.54.2 | All pass |
| R tests with DESeq2 1.55.19, under development | Comparisons with DESeq2 fail where its method changed. [What changes](compatibility.md#versions-of-deseq2-and-r) |

### 0.14.2 validation

| Check | Result |
| --- | --- |
| Portable golden replay | Compatible and Converged fields identical to 0.14.1's |
| Default and local trends, `vst` and `--precision converged` on simulated counts | Tables byte-identical to 0.14.1's, with the same time and memory |
| Local trend with a span of 0.5, 2,000 and 8,000 genes | Values bit-identical, evaluated 2.3 times faster |

### 0.14.1 validation

| Check | Result |
| --- | --- |
| Portable golden replay | Compatible and Converged fields identical to 0.14.0's |
| Fixture download | A temporary server error is retried twice. A missing file or a wrong checksum fails at once |

### 0.14.0 validation

| Check | Result |
| --- | --- |
| Portable golden replay | Compatible and Converged fields identical to 0.13.0's |
| `transcripts` tables from Salmon and kallisto output | Byte-identical to 0.13.0's |
| Usage statistics | Within 1.3e-12 of a 50-digit calculation, 1.6e-11 in 0.13.0. Changes since 0.13.0 are at most 1e-11, and no p-value crosses 0.05 on 48,360 transcripts |
| Usage statistics against edgeR | All differences as in 0.13.0 |
| Error rates and power in 90 simulated datasets | Result file identical to 0.13.0's. [Report](reports/transcripts-0.14.0.md) |
| Gzip and HDF5 decompression | Files of several members are read; shortened files and flipped bits are errors. Generated input never causes a crash |

### 0.13.0 validation

| Check | Result |
| --- | --- |
| Portable golden replay | Compatible and Converged fields identical to 0.12.0's |
| Quantification overdispersions, five kinds of output | Equal to edgeR 5.0.1's to 3e-15 relative, at transcript and gene level |
| Expression tests of divided transcript counts with length factors | Equal to DESeq2 1.54.2's on the same counts and lengths, to 1e-5 |
| Usage statistics | Equal to a 50-digit calculation to 1e-10 and to edgeR's deviance differences within its stopping tolerance, on 48,360 transcripts |
| Error rates in 90 simulated datasets | False discovery rate at most 0.049 at a nominal 0.05. [Report](reports/transcripts-0.13.0.md) |
| R interface | Usage statistics equal `glm()` fits of the nested models; tximport datasets give DESeq2's factors and results |
| Workers and order | Identical with one and four workers; independent of the order of transcripts |
| Damaged input | 1,400 altered HDF5 files and generated tables give results or errors, never a crash |

### 0.12.0 validation

| Check | Result |
| --- | --- |
| Portable golden replay | 8,032 Compatible and 458 Converged fields identical to 0.11.0's |
| Command line on eleven GTEx contrasts | Result tables at default settings, and result and diagnostic tables with masking, replacement and filtering off, equal to the reviewed hashes, which are also 0.11.0's |
| Command line on GTEx thyroid (24,682 genes, 683 samples) and TCGA lung (26,074 genes, 998 samples) | Wald tables byte-identical to 0.11.0's |
| Converged and `deseq2` precision, likelihood-ratio test, observation weights, raw and scaled covariates | Tables byte-identical to 0.11.0's; weights with one, four and eight workers |
| Shared and blocked calculations | Equal to their scalar form bit for bit, including subnormal, infinite and NaN inputs. [Spec](provenance/specs/shared_fit_terms.md) |
| R's collation orders | Every code point and expansion in the recorded orders, without `unicode-normalization` |

### 0.11.0 validation

| Check | Result |
| --- | --- |
| Portable golden replay | 8,032 Compatible and 458 Converged fields identical to 0.10.1's |
| Command line on GTEx thyroid (24,682 genes, 683 samples) and TCGA lung (26,074 genes, 998 samples) | Wald tables byte-identical to 0.10.1's |
| Command line on 2,239 GTEx genes with raw and with scaled covariates, both precisions | Wald tables byte-identical to 0.10.1's |
| The same genes against DESeq2 1.54.2 | Largest difference in the Wald statistic 0.00007 with raw and 0.006 with scaled covariates |
| Second fits with one and with eight workers | Results and diagnostics byte-identical |
| R package on a GTEx contrast | Fit object, `results()` and dataset columns identical to 0.9.3's |

### 0.10.1 validation

| Check | Result |
| --- | --- |
| Portable golden replay | 8,032 Compatible and 458 Converged fields identical to 0.10.0's |
| Simulated paired designs where 0.10.0 finished, 40 to 75 pairs | Result tables byte-identical to 0.10.0's |
| Simulated paired designs where 0.10.0 failed, 80 to 120 pairs | All finish. Against DESeq2: same missing values, no change of significance at 0.05 or 0.1, gene-wise dispersions within 7% |
| `--precision deseq2` on designs of 80 to 200 pairs | Every gene-wise dispersion within a relative 4e-8 of DESeq2's |
| Recorded designs of 60, 80, 90 and 150 pairs | Dispersions, fold changes, standard errors and p-values of the reproduction mode within a relative 1e-6 of DESeq2 1.54.2's. [Spec](provenance/specs/cox_reid_determinant_range.md) |
| Run time | No measurable change on a GTEx contrast and on 60 pairs |

### 0.10.0 validation

| Check | Result |
| --- | --- |
| Portable golden replay, one and four workers | 8,032 Compatible and 458 Converged fields identical to 0.9.3's |
| Linear fitted means | Equal to the dense matrix product bit for bit for 4 to 515 samples and 1 to 13 genes, with and without a continuous covariate |
| Command line on eleven GTEx contrasts | Wald and likelihood-ratio tables at default settings byte-identical to 0.9.3's |
| Simulated cohorts of 60 to 1,000 samples | Tables byte-identical to 0.9.3's with 1 and 10 workers, for a two-group and a covariate design |
| Simulated cohorts of 100 to 1,000 samples against DESeq2 | Same missing values and same genes below adjusted p-values of 0.05 and 0.1. [Data](data/benchmark_cohort_0.10.0_deseq2_1.54.2_agreement.tsv) |
| R package on a GTEx contrast | Fit object, `results()` and dataset columns identical to 0.9.3's |

### 0.9.3 validation

| Check | Result |
| --- | --- |
| Portable golden replay | 8,032 Compatible and 458 Converged fields identical to 0.9.2's |
| Selected against complete refit | Every field identical with size factors, normalization factors, control genes and formula sample offsets, for the Wald test and the likelihood-ratio test, three trend types and 0 to 7 refitted genes |
| Dispersion starts of refitted genes | `DESeq()`'s gene-wise dispersions of ten refitted genes equal DESeq2's own fit of those genes alone, bit for bit; the R package's agree with `DESeq()`'s to 1e-7. [Spec](provenance/specs/replacement_refit_start.md) |
| `wald-batch` | Every block equals a separate `wald` run, including weights, t tests, replacement settings and missing values, and on a GTEx design with four contrasts |
| Command line on eleven GTEx contrasts | Wald and likelihood-ratio tables at default settings byte-identical to 0.9.2's |
| R package with normalization factors against DESeq2 on eleven GTEx contrasts | Same missing values and same genes below adjusted p-values of 0.05 and 0.1 in every contrast |

### 0.9.2 validation

| Check | Result |
| --- | --- |
| Portable golden replay | 8,032 Compatible and 458 Converged fields identical to 0.9.1's |
| Selected against complete refit | Every field of the fit, the results and the replacement plan identical, for the Wald test and the likelihood-ratio test, three trend types and 0 to 7 refitted genes |
| R package on a GTEx contrast | Fit object, `results()` and dataset columns identical to 0.9.1's, for a matrix and a `DESeqDataSet`; the fit object also for the likelihood-ratio test |
| Command line on eleven GTEx contrasts | Wald and likelihood-ratio tables at default settings byte-identical to 0.9.1's |
| R package against DESeq2 on eleven GTEx contrasts, default settings | Same missing values and same genes below adjusted p-values of 0.05 and 0.1 in every contrast |

### 0.9.1 validation

| Check | Result |
| --- | --- |
| Portable golden replay | 8,032 Compatible and 458 Converged fields identical to 0.9.0's manifests |
| Refitted genes that keep an outlier in a group too small for replacement | R's `results()` has DESeq2 1.54.2's missing values, fold changes and p-values on a design with groups of 7, 7 and 4; the comparison runs in the package tests |
| Eleven GTEx contrasts | Result tables at default settings, and result and diagnostic tables with masking, replacement and filtering off, byte-identical to 0.9.0's, so the 0.9.0 comparisons with DESeq2 below still hold |
| Table-only Wald runs | Same table and same warnings as a run that keeps the complete refit |

### 0.9.0 validation

The checks ran on macOS arm64 (Apple M5) with Rust 1.99.0, R 4.6.2 and
DESeq2 1.54.2. Numerical results equal 0.8.0's except in three places, each
moved towards DESeq2: the dispersion and convergence flag of genes that
replacement leaves all zero, the dispersion prior variance for one to three
residual degrees of freedom, and the adapted apeglm prior scale. The
cross-platform replays of 0.8.0 below still describe the arithmetic; the
hosted workflows repeat them on the tagged commit.

| Check | Result |
| --- | --- |
| Portable golden replay, one and four workers | 8,032 Compatible and 458 Converged fields matched their manifests; 16 Compatible fields changed by design (all-zero rows after replacement, and the toy apeglm fit) |
| Rust and CLI | 1,369 workspace tests passed; Clippy, formatting, licence, provenance and documentation gates passed |
| R source package | R 4.6.2 passed 2,950 test expectations; `R CMD check` reported only the Rust runtime's `_abort` import |
| Rust, CLI and installed R package | All Portable fields matched across the three interfaces, at validated and default settings |
| Eleven GTEx contrasts, masking, replacement and filtering off | Result and diagnostic tables byte-identical to 0.8.0's |
| Eleven GTEx contrasts, default settings | Same significant genes and missing values as DESeq2 1.54.2 run at its defaults. [Agreement data](data/defaults_agreement_0.9.0_deseq2_1.54.2.tsv) |
| Eleven GTEx contrasts against DESeq2 on two other sample orders | In every field rsdeseq2's largest difference from DESeq2 over the 11 contrasts is at most DESeq2's own; within single contrasts it is larger in 55 of 154 field and setting combinations; no missing-value or significance changes in either. [Data](data/gtex_reorder_envelope_deseq2_1.54.2.tsv) |
| `airway`, `~ dex` | Every output within 2e-6 of DESeq2 except ashr, whose own mixture fit moves by 0.435 between DESeq2's and rsdeseq2's estimates; on equal inputs rsdeseq2 equals ashr to 6e-14. [Data](data/airway_dex_deseq2_1.54.2_comparison.tsv) · [ashr](data/airway_dex_ashr_inputs.tsv) |
| `airway`, `~ cell + dex` (three residual degrees of freedom) | DESeq2's simulated prior variance is one grid step from the exact value; given rsdeseq2's value, DESeq2 matches rsdeseq2 to 2e-6 with no significance changes. [Data](data/airway_cell_dex_deseq2_1.54.2_comparison.tsv) |
| Small-design prior variance | 18 recorded designs: equal to an independent oracle in all, to DESeq2 in 11, within 4 grid steps in the rest. [Spec](provenance/specs/low_df_prior_variance.md) |
| Root search for the apeglm prior | 98 recorded searches reproduced point for point. [Spec](provenance/specs/uniroot_steps.md) |

### 0.8.0 validation

The checks used revision `9001d9b`. The Windows PE replay used Rust
1.96.0 and LLVM-MinGW 20261117. Each Portable golden replay checked
one and four workers against the same manifests.

| Check | Result |
| --- | --- |
| macOS arm64 and x86-64 under Rosetta | 8,032 Compatible and 458 Converged fields matched on each target |
| Ubuntu 26.04 arm64 and x86-64 under QEMU user emulation | Rust 1.96.0 builds matched 8,032 Compatible and 458 Converged fields on each target |
| Windows x86-64, LLVM-MinGW UCRT under Windows PE | 8,032 Compatible and 458 Converged fields matched. The weak-GLM fits also matched macOS bit for bit |
| Windows x86-64, MSVC | The library and CLI passed cross-target type checks. The hosted platform workflow runs the MSVC binaries and both manifests on Windows |
| Rust and CLI | Workspace tests, Clippy, the Rust 1.96 workspace check, licence and provenance gates passed |
| Rust source archives | All five crates built offline with all features and passed their packaged library tests |
| R source package | R 4.6.2 passed 2,909 test expectations, with one package-check warning for the Rust runtime's `_abort` import |
| Rust, CLI and installed R package | All 22,528 Portable fields matched across the three interfaces |
| Full fixed-dispersion Wald fit | The 56,200-gene comparison passed with maximum absolute fold-change error of 2.79 × 10⁻⁶ |

The end-to-end Compatible comparisons against DESeq2 1.54.2 (identical
references to 1.54.0) pass the
0.7.0 maximum-error gate in every measured field across the eleven
contrasts. There were zero adjusted p-value threshold crossings at
0.05 and 0.1.
[DESeq2 1.54.0 measurements](reports/precision-deseq2-1.54.0.md)

The [release procedure](release.md#ci-and-artifact-binding) defines the
hosted gates for publication.

## Numerical coverage

- Independent normalization, dispersion, GLM, Wald/LRT, contrast, Cook's,
  filtering, transformation and shrinkage fixtures check both intermediates and results.
- Complete matrix/formula interface panels compare fits and later queries,
  including replacement rows, missing values, warnings, attributes and diagnostics.
- Formula tests cover term order, factors, offsets, expressions, polynomial
  groups, repeated variables and bounded combinatorial expansion.
- Shrinkage tests cover mixture fitting, posterior ownership, selected outputs,
  optimizer policy, likelihood expressions, far tails, random states and work limits.
- Invalid-input and CLI tests use numerical cases where dropped flags change
  results, plus separate process-failure, output-alias and completion-manifest checks.
- Frozen reference files are required. Missing, empty or malformed expectations
  fail; they never turn a numerical comparison into a silent skip.

Large Rust suites use one entry executable and focused child modules. R tests
share data/encoders while keeping independent original-package assertions.
A source-call audit supplements runtime checks with R statistical calls blocked;
it does not replace numerical comparisons.

## Golden output hashes

Refactoring that must not change results is checked with the
[golden harness](../crates/rsdeseq2/tools/validation/README.md#golden-output-harness):
one SHA-256 per output field over raw `f64` bits, for four inputs and the main
workflows at one and four workers. Each release target runs the
Compatible and Converged Portable manifests and the bounded-posterior
checks alongside the host R numerical and CLI panels.

```sh
python3 scripts/references/fetch_pasilla_validation.py
cargo golden --check
cargo golden --check --converged
```

## Compact and full GTEx checks

Ordinary tests fit a fixed-dispersion panel of **512 genes × all 61 samples**,
selected from count/reference tails, quantiles, missingness and deterministic
background coverage. It checks all six result fields and both directions of
missingness. Full-cohort size factors and final dispersions are supplied; the
subset's BH-adjusted p-values are recomputed for that subset. The compact
and full fixed-dispersion replays both enforce a log10 error of at most
`1e-5` for p-values and adjusted p-values.

With Portable, the compact replay requires a maximum absolute log2
fold-change error below `1e-9`. The full replay requires it below
`5e-6`. Both require a 99th-percentile absolute log2 fold-change error
at most `1e-12`. The compact Portable check runs in the main Rust
workflow, and the full check runs in the Parity release workflow.

The opt-in full replay covers all genes and independently checks their
normalization. Release CI runs it under the host R and portable profiles.
Restore the frozen full tables by SHA-256 from Git before running the full
replay or generating new contrasts. See the
[fixture description](../crates/rsdeseq2/tests/data/gtex_v8_real_wald/README.md).

```sh
cargo test --locked --workspace
python3 -m unittest discover -s scripts/tests -p 'test_*.py'
python3 scripts/references/stage_gtex_full_fixture.py --fetch
for profile in r-host portable; do
  RSDESEQ2_NUMERIC_PROFILE="$profile" cargo test --release --locked -p rsdeseq2 \
    --test integration gtex_real_wald_parity::full_gtex_ -- --ignored --nocapture
done
```

Significance agreement on the eleven contrasts (log10 errors of small p-values,
Spearman correlation of the statistic, top-k overlap and significance flips,
which fail the check) comes from
`python3 scripts/validation/gtex_significance.py --output-dir results/checks/significance`;
the compact panel test also fails on any flip at padj 0.05 or 0.1.

The eleven full biological/random contrasts provide a separate acceptance panel;
see [reproducibility](reproducibility.md#eleven-contrast-acceptance).

## R package and interface checks

Use the pinned environment and its restored dependencies. From the repository root:

```sh
mkdir -p results/checks/r
scripts/release/build_r_source.sh results/checks/r
(cd results/checks/r && \
  R CMD check --no-manual --no-build-vignettes rsdeseq2_0.10.0.tar.gz)
cargo build --release --locked -p rsdeseq2 --example evaluate_r_interface
Rscript --vanilla scripts/validation/check_rust_r_identity.R \
  target/release/examples/evaluate_r_interface results/checks/r/rsdeseq2.Rcheck \
  results/checks/primitive-identity
Rscript --vanilla scripts/validation/check_formula_fit_identity.R \
  target/release/examples/evaluate_r_interface results/checks/r/rsdeseq2.Rcheck \
  results/checks/formula-identity
RSDESEQ2_TEST_RSCRIPT="$(command -v Rscript)" \
  python3 -m unittest discover -s scripts/tests -p test_profile_r_workflows.py
```

Use fresh output directories. The [R workflow](../.github/workflows/r.yml) lists the complete
matrix/fresh-fit, expression, factor, frozen-local, mixture, posterior, warning
and live-reference identity panels; it is the executable combined gate.

The Windows x64 job installs the source archive checked by the Linux
reference lane with Cargo offline. It runs
`scripts/validation/check_r_native_install.R LIBRARY` to check registered
routine arities, normalization, recovery after a rejected count buffer and
agreement between one- and two-worker fits. It also checks estimated and
frozen rlog with per-cell factors and an all-zero row against fits on the
active rows.

## Platform arithmetic and native safety

Exact formula panels are compared under the macOS R profile and the portable
profile. Fresh SQP and uniform-posterior outputs remain separate from committed fixtures. Windows and
Intel macOS generate independent uniform CDFs at the existing bounds; other
posterior fields still use their original fixtures. See [platform arithmetic](platform_arithmetic.md).

```sh
python3 scripts/validation/check_posterior_interruption.py \
  --rscript "$(command -v Rscript)" --r-library results/checks/r/rsdeseq2.Rcheck
python3 scripts/validation/check_native_boundary_sanitizers.py \
  --rscript "$(command -v Rscript)" --r-library "$R_LIBS_USER" \
  --output-dir results/checks/native-boundary
```

Sanitizers instrument C with ASan/UBSan and Rust with ASan, including malformed
calls and replacement/formula-owner forced unwinds. R, dependencies and Rust's
standard library remain uninstrumented; leak detection is disabled. Compiler
instrumentation is verified from fingerprints, including Cargo's current layout.
Actual SIGINT, callback thread affinity, shared worker cancellation and reuse
after cancellation have separate tests. Grids poll cancellation every 256
likelihood calls; R polling is throttled to 50 ms and contained by `R_ToplevelExec`.

## Performance acceptance

Use [matched benchmarks](benchmarks.md) after numerical changes. Accepted runs
require frozen input/reference hashes and reviewed native result/diagnostic
exports before timing. Finite wrong values, changed gene coverage, missingness
drift or altered exports fail acceptance. Exploration mode is report-only.
Documentation changes do not require repeating quantification measurements.
