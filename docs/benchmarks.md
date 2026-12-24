# Benchmark procedure

## 0.12.0 comparison with DESeq2

The rsdeseq2 0.12.0 command line, built with Cargo's release profile by Rust
1.99.0, against DESeq2 1.54.2. The machine, inputs, software and matched
runner are those of the [0.9.0 comparison](#090-comparison-with-deseq2)
below: eleven GTEx contrasts, three pairs each, one process at a time, one
fitting worker and one BLAS thread for both tools. Each pair was a job of its
own; a job was discarded and repeated when other programs together used more
than two and a half cores. Totals sum the per-contrast medians; peak memory is
the largest per-process resident set.

| Settings | rsdeseq2 time | DESeq2 time | DESeq2 / rsdeseq2 | rsdeseq2 peak memory | DESeq2 peak memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 17.8 s | 190.9 s | 10.7× | 225 MiB | 1,851 MiB |
| Masking, replacement and filtering off | 17.1 s | 176.1 s | 10.3× | 198 MiB | 1,781 MiB |

With four workers, rsdeseq2 took 5.5 s at default settings (peak 227 MiB)
and 5.2 s with masking, replacement and filtering off (peak 202 MiB).
DESeq2 was not run with more workers. All result tables equal 0.10.0's byte
for byte.
[Raw timings](data/benchmark_0.12.0_deseq2_1.54.2_timings.tsv)

## 0.12.0: large cohorts

The rsdeseq2 0.12.0 command line on the simulated cohorts, designs and settings
of the [0.10.0 measurement](#0100-large-cohorts) below, in the same way: 20,000
genes, three rounds, one process at a time. Times are medians and peak memory
is the largest of the runs.

Two groups (`~ group`):

| Samples | rsdeseq2, 1 worker | rsdeseq2, 4 workers | DESeq2 | DESeq2 / 1 worker | DESeq2 / 4 workers | rsdeseq2 peak memory | DESeq2 peak memory |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.9 s | 0.3 s | 9.4 s | 10.8× | 34.8× | 112 MiB | 1,375 MiB |
| 250 | 1.9 s | 0.6 s | 16.6 s | 8.6× | 28.7× | 242 MiB | 2,104 MiB |
| 500 | 3.9 s | 1.2 s | 29.1 s | 7.5× | 24.9× | 458 MiB | 3,198 MiB |
| 1,000 | 8.0 s | 2.4 s | 54.0 s | 6.8× | 22.6× | 899 MiB | 6,088 MiB |

A continuous covariate, a batch and the group (`~ x + batch + group`):

| Samples | rsdeseq2, 1 worker | rsdeseq2, 4 workers | DESeq2 | DESeq2 / 1 worker | DESeq2 / 4 workers | rsdeseq2 peak memory | DESeq2 peak memory |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 1.2 s | 0.3 s | 9.3 s | 8.0× | 27.4× | 107 MiB | 1,364 MiB |
| 250 | 2.6 s | 0.8 s | 17.2 s | 6.7× | 22.7× | 225 MiB | 1,932 MiB |
| 500 | 5.2 s | 1.5 s | 32.1 s | 6.1× | 20.8× | 419 MiB | 2,507 MiB |
| 1,000 | 10.5 s | 3.2 s | 114.3 s | 10.9× | 35.4× | 820 MiB | 4,386 MiB |

In all eight comparisons both tools had the same missing values and the same
genes below adjusted p-values of 0.05 and 0.1, 12,460 in total at 0.05.
[Raw timings](data/benchmark_cohort_0.12.0_deseq2_1.54.2_timings.tsv) ·
[Agreement](data/benchmark_cohort_0.12.0_deseq2_1.54.2_agreement.tsv)

## 0.12.0: the R package against DESeq2

The rsdeseq2 0.12.0 R package against DESeq2 1.54.2 inside R 4.6.2, measured
like the [0.9.2 comparison](#092-the-r-package-against-deseq2) below:
`DESeq()` and `results()` on a `DESeqDataSet` of each GTEx contrast at default
settings, three pairs, one fitting worker and one BLAS thread.

| | rsdeseq2 | DESeq2 | DESeq2 / rsdeseq2 |
| --- | ---: | ---: | ---: |
| Total time | 30.7 s | 159.7 s | 5.2× |
| Peak memory of the R process | 1,126 MiB | 1,792 MiB | 1.6× |

In every pair both tools had the same missing values and the same genes below
adjusted p-values of 0.05 and 0.1.
[Raw timings](data/benchmark_r_0.12.0_deseq2_1.54.2_timings.tsv) ·
[Script](../scripts/benchmarks/benchmark_gtex_r_package.py)

## 0.12.0: both precision modes

Converged against Compatible with the same build, one pair per contrast at each
worker count, with masking, replacement and filtering off.

| Workers | Compatible time | Converged time | Compatible peak memory | Converged peak memory |
| --- | ---: | ---: | ---: | ---: |
| 1 | 17.1 s | 147.3 s | 198 MiB | 202 MiB |
| 4 | 5.4 s | 41.2 s | 201 MiB | 206 MiB |

Converged took 8.6 times as long as Compatible with one worker and
7.6 times with four.
[Paired precision-mode timings](data/benchmark_0.12.0_precision_modes_timings.tsv)

## 0.10.0 comparison with DESeq2

The rsdeseq2 0.10.0 command line, built with Cargo's release profile by Rust
1.99.0, against DESeq2 1.54.2. The machine, inputs, software and matched
runner are those of the [0.9.0 comparison](#090-comparison-with-deseq2)
below: eleven GTEx contrasts, three pairs each, one process at a time, one
fitting worker and one BLAS thread for both tools. Contrasts ran as jobs of
one or three pairs; a job was discarded and repeated when other programs
together used more than two and a half cores. Totals sum the per-contrast
medians; peak memory is the largest per-process resident set.

| Settings | rsdeseq2 time | DESeq2 time | DESeq2 / rsdeseq2 | rsdeseq2 peak memory | DESeq2 peak memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 31.4 s | 194.2 s | 6.2× | 224 MiB | 1,852 MiB |
| Masking, replacement and filtering off | 30.3 s | 178.5 s | 5.9× | 198 MiB | 1,781 MiB |

With four workers, rsdeseq2 took 9.5 s at default settings (peak 228 MiB)
and 9.3 s with masking, replacement and filtering off (peak 201 MiB).
DESeq2 was not run with more workers. All result tables equal 0.9.1's byte for
byte. On macOS the peak resident set includes freed memory that the system
allocator keeps; with that cache disabled (`MallocLargeCache=0`), 0.10.0 needs
as much memory as 0.9.3.
[Raw timings](data/benchmark_0.10.0_deseq2_1.54.2_timings.tsv)

## 0.10.0: large cohorts

The rsdeseq2 0.10.0 command line against DESeq2 1.54.2 by the number of
samples. Counts of 20,000 genes were simulated from negative-binomial
distributions, with a group effect in a tenth of the genes and an outlier in
one gene of a hundred. Each measurement is one whole process at default
settings, reading and writing included, on the machine of the
[0.9.0 comparison](#090-comparison-with-deseq2) below. Three rounds per row ran
one process at a time, with the tools taking turns to go first; DESeq2 used
one process and one BLAS thread. A round was discarded and repeated when other
programs together used more than two and a half cores. Times are medians and
peak memory is the largest of the runs.

Two groups (`~ group`):

| Samples | rsdeseq2, 1 worker | rsdeseq2, 4 workers | DESeq2 | DESeq2 / 1 worker | DESeq2 / 4 workers | rsdeseq2 peak memory | DESeq2 peak memory |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 1.5 s | 0.4 s | 9.6 s | 6.6× | 22.3× | 110 MiB | 1,375 MiB |
| 250 | 3.4 s | 1.0 s | 16.8 s | 4.9× | 16.9× | 239 MiB | 2,104 MiB |
| 500 | 6.8 s | 1.9 s | 29.3 s | 4.3× | 15.1× | 455 MiB | 3,198 MiB |
| 1,000 | 14.2 s | 4.2 s | 55.2 s | 3.9× | 13.2× | 895 MiB | 6,101 MiB |

A continuous covariate, a batch and the group (`~ x + batch + group`):

| Samples | rsdeseq2, 1 worker | rsdeseq2, 4 workers | DESeq2 | DESeq2 / 1 worker | DESeq2 / 4 workers | rsdeseq2 peak memory | DESeq2 peak memory |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 2.1 s | 0.6 s | 9.7 s | 4.6× | 15.7× | 106 MiB | 1,410 MiB |
| 250 | 4.8 s | 1.3 s | 17.4 s | 3.7× | 13.0× | 222 MiB | 1,933 MiB |
| 500 | 9.7 s | 2.8 s | 31.8 s | 3.3× | 11.6× | 417 MiB | 2,503 MiB |
| 1,000 | 19.6 s | 5.6 s | 119.1 s | 6.1× | 21.2× | 816 MiB | 4,393 MiB |

In all eight comparisons both tools had the same missing values and the same
genes below adjusted p-values of 0.05 and 0.1, 12,460 in total at 0.05.
[Raw timings](data/benchmark_cohort_0.10.0_deseq2_1.54.2_timings.tsv) ·
[Agreement](data/benchmark_cohort_0.10.0_deseq2_1.54.2_agreement.tsv) ·
[Script](../scripts/benchmarks/benchmark_cohort.py) ·
[Simulation](../scripts/benchmarks/simulate_cohort.R)

Up to 0.9.3 one step took time proportional to the number of samples squared
on a single thread: the fitted means that start the dispersion search. 0.10.0
computes them once per distinct design row and spreads them, the likelihoods,
the base statistics and the size factors over the workers.

## 0.9.3: the R package with normalization factors

The rsdeseq2 0.9.3 R package against DESeq2 1.54.2, measured like the
[0.9.2 comparison](#092-the-r-package-against-deseq2) below, with gene and
sample specific normalization factors on every dataset. The factors combine
size factors with simulated transcript-length factors (log-normal, standard
deviation 0.15), the shape a tximport dataset gives `DESeq()`.

| | rsdeseq2 | DESeq2 | DESeq2 / rsdeseq2 |
| --- | ---: | ---: | ---: |
| Total time | 38.8 s | 158.3 s | 4.1× |
| Peak memory of the R process | 1,198 MiB | 1,942 MiB | 1.6× |

In every pair both tools had the same missing values and the same genes below
adjusted p-values of 0.05 and 0.1.
[Raw timings](data/benchmark_r_factors_0.9.3_deseq2_1.54.2_timings.tsv) ·
[Script](../scripts/benchmarks/benchmark_gtex_r_package.py), with
`--normalization factors`

## 0.9.2: the R package against DESeq2

The rsdeseq2 0.9.2 R package against DESeq2 1.54.2, inside R 4.6.2, on the
machine and eleven GTEx contrasts of the
[0.9.0 comparison](#090-comparison-with-deseq2) below, at default settings.
Each measurement is a fresh R process that builds a `DESeqDataSet` and times
`DESeq()` and `results()` together; loading packages and reading files is not
timed. Three pairs per contrast ran one process at a time, in alternating
order, with one fitting worker and one BLAS thread. A pair was discarded and
repeated when other programs together used more than two and a half cores.
Totals sum the per-contrast medians. One rsdeseq2 run of `sex_female_vs_male`
took 4.9 s against 2.9 s for the other two; it is kept in the raw timings, and
the median leaves it out.

| | rsdeseq2 | DESeq2 | DESeq2 / rsdeseq2 |
| --- | ---: | ---: | ---: |
| Total time | 38.8 s | 161.1 s | 4.2× |
| Peak memory of the R process | 1,116 MiB | 1,792 MiB | 1.6× |

Peak memory includes R itself, the loaded packages and reading the count
table, which are the same for both tools. In every pair both tools had the
same missing values and the same genes below adjusted p-values of 0.05 and
0.1; the script fails otherwise.
[Raw timings](data/benchmark_r_0.9.2_deseq2_1.54.2_timings.tsv) ·
[Script](../scripts/benchmarks/benchmark_gtex_r_package.py)

## 0.9.1 comparison with DESeq2

The rsdeseq2 0.9.1 command line, built with Cargo's release profile by Rust
1.99.0, against DESeq2 1.54.2. The machine, inputs, software and matched
runner are those of the [0.9.0 comparison](#090-comparison-with-deseq2)
below: eleven GTEx contrasts, three alternating pairs each, one process at a
time, one fitting worker and one BLAS thread for both tools. Contrasts ran as
separate jobs while no other computation was running; a job that another
program interrupted was discarded and repeated whole. Totals sum the
per-contrast medians; peak memory is the largest per-process resident set.

| Settings | rsdeseq2 time | DESeq2 time | DESeq2 / rsdeseq2 | rsdeseq2 peak memory | DESeq2 peak memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 31.9 s | 188.2 s | 5.9× | 213 MiB | 1,852 MiB |
| Masking, replacement and filtering off | 31.3 s | 176.3 s | 5.6× | 175 MiB | 1,784 MiB |

With four workers, rsdeseq2 took 11.6 s at default settings (peak 216 MiB)
and 11.1 s with masking, replacement and filtering off (peak 178 MiB). DESeq2
was not run with more workers. The default times are for writing the result
table alone; runs with extra diagnostic outputs refit all genes and take
longer. 0.9.2 writes the same Wald tables with the same code path.
[Raw timings](data/benchmark_0.9.1_deseq2_1.54.2_timings.tsv)

## 0.9.1: refitting only affected genes

When `rsdeseq2 wald` writes the result table alone, 0.9.1 refits only the
genes whose counts outlier replacement changed. The change was timed against
the release it was written for, 0.8.0, over the eleven GTEx contrasts below at
default settings, two alternating pairs at each worker count on the same
Apple M5. Totals sum one process per contrast. All eleven tables were
byte-identical.

| Workers | Before | After | Peak memory before | Peak memory after |
| --- | ---: | ---: | ---: | ---: |
| 1 | 65.9 s, 66.8 s | 31.6 s, 31.7 s | 415 MiB | 213 MiB |
| 4 | 22.5 s, 23.1 s | 11.6 s, 11.7 s | 420 MiB | 216 MiB |

The saving applies to the command line without extra diagnostic outputs. In
0.9.1 the R package and `rsdeseq2 lrt` kept the complete refit; 0.9.2 extends
the saving to both. For all eleven contrasts 0.9.1 writes the same bytes as 0.9.0: the
result table at default settings, and the result and diagnostic tables with
masking, replacement and filtering off.
[Totals](data/selected_refit_paired_totals.tsv)

## 0.9.0 comparison with DESeq2

rsdeseq2 0.9.0 at revision `b7e250c`, built with Cargo's release
profile by Rust 1.99.0, against DESeq2 1.54.2 (the Bioconductor 3.24 macOS
arm64 binary) in R 4.6.2 with single-threaded OpenBLAS. Machine: Apple M5,
10 cores, macOS Golden Gate 27.2.1. Inputs: the eleven GTEx v8 kidney cortex
Wald contrasts, 56,200 genes and 52 to 61 samples each.

The matched runner ran three alternating pairs per contrast, one process at a
time, with one fitting worker and one BLAS thread for both tools. Each time
covers the whole process: start-up, reading the inputs, the fit and writing
the result table. Totals sum the per-contrast medians; peak memory is the
largest per-process resident set. Before timing, each rsdeseq2 build was
checked against reviewed output hashes, and every timed rsdeseq2 table
matched them.

| Settings | rsdeseq2 time | DESeq2 time | DESeq2 / rsdeseq2 | rsdeseq2 peak memory | DESeq2 peak memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 67.6 s | 189.6 s | 2.8× | 416 MiB | 1,851 MiB |
| Masking, replacement and filtering off | 34.2 s | 175.5 s | 5.1× | 226 MiB | 1,781 MiB |

With four workers, rsdeseq2 took 23.7 s at default settings (peak 420 MiB)
and 12.1 s with masking, replacement and filtering off (peak 229 MiB). DESeq2
was not run with more workers.

At default settings both tools replace outlier counts and refit those genes,
which is why both take longer and rsdeseq2 needs more memory than with
replacement off. The default-setting tables had the same missing values and
the same significant genes in every contrast.
[Raw timings](data/benchmark_0.9.0_deseq2_1.54.2_timings.tsv)
· [Agreement at default settings](data/defaults_agreement_0.9.0_deseq2_1.54.2.tsv)
· [Reviewed output hashes](data/gtex_native_0.9.0_output_sha256.tsv)

With masking, replacement and filtering off, 0.9.0 writes the same result and
diagnostic tables as 0.8.0 for every contrast, byte for byte.

### Both precision modes

The same build ran Converged against Compatible, one alternating pair per
contrast at each worker count, with masking, replacement and filtering off.

| Workers | Compatible time | Converged time | Compatible peak memory | Converged peak memory |
| --- | ---: | ---: | ---: | ---: |
| 1 | 34.0 s | 325.8 s | 226 MiB | 226 MiB |
| 4 | 12.2 s | 122.1 s | 229 MiB | 230 MiB |

Converged took 9.6 times as long as Compatible with one worker and
10.0 times with four.
[Paired precision-mode timings](data/benchmark_0.9.0_precision_modes_timings.tsv)

### Reproducing

```sh
scripts/release/sync_r_vendor.sh --check
cargo build --release --locked -p rsdeseq2 --bin rsdeseq2
for settings in validated defaults; do
  python3 scripts/benchmarks/benchmark_gtex_native_wald.py --settings "$settings" \
    --binary target/release/rsdeseq2 --rscript "$(which Rscript)" \
    --validated-results-root "$reviewed" --validated-output-hashes docs/data/gtex_native_0.9.0_output_sha256.tsv \
    --repeats 3 --rust-threads 1 --blas-threads 1 --output-dir "results/benchmarks/${settings}_1w"
  python3 scripts/benchmarks/benchmark_gtex_native_wald.py --settings "$settings" --rust-only \
    --binary target/release/rsdeseq2 --rscript "$(which Rscript)" \
    --validated-results-root "$reviewed" --validated-output-hashes docs/data/gtex_native_0.9.0_output_sha256.tsv \
    --repeats 3 --rust-threads 4 --blas-threads 1 --output-dir "results/benchmarks/${settings}_4w"
done
for workers in 1 4; do
  python3 scripts/benchmarks/paired_gtex_rust_timing.py --binary target/release/rsdeseq2 \
    --baseline-binary target/release/rsdeseq2 --precision converged --baseline-precision compatible \
    --allow-output-change --repeats 1 --threads "$workers" --output-dir "results/benchmarks/modes_${workers}w"
done
python3 scripts/benchmarks/collect_release_benchmark.py results/benchmarks --prefix docs/data/benchmark_0.9.0
```

`$reviewed` is a directory with one subdirectory per contrast holding the
reviewed `results.tsv`, `diagnostics.tsv` and `defaults_results.tsv`; their
hashes are the manifest's. `scripts/validation/compare_default_agreement.py`
writes the agreement table from the default-settings run.

## Earlier releases

0.8.0 against 0.7.0, three alternating pairs per contrast on the same machine:
summed medians of 34.04 s against 41.60 s with one worker and 12.12 s
against 14.52 s with four.
[0.8.0 paired release timings](data/precision_0.8.0_release_timings.tsv)
· [0.8.0 precision-mode timings](data/precision_0.8.0_release_mode_timings.tsv)

## Full quantification

Use the same counts, design, normalization, test, trend and filtering/replacement
settings for both tools. Restore the pinned R environment and generate the panel
as described in [reproducibility](reproducibility.md). It includes biological
contrasts and fixed-seed blocked/unblocked random splits, retaining all genes.

The matched runner is `scripts/benchmarks/benchmark_gtex_native_wald.py`.
Accepted mode verifies the DESeq2 1.54.2 manifest and requires reviewed
native results and diagnostics through `--validated-results-root` and
`--validated-output-hashes`. A separate untimed native fit verifies the
outputs before result-only timing. Exploration mode records measurements
for review.

Time and memory cover the entire process: startup, libraries, input parsing,
fitting and output serialization. Peak RSS is per process, not a sum of peaks.
R's interpreter and loaded libraries remain included. Use one fitting/BLAS worker
for comparisons against DESeq2. Record source, executable, package, compiler,
platform, settings and input/reference hashes.

A time ratio is **DESeq2 seconds / Rust seconds**. The aggregate ratio divides
the sums over the same contrasts; it does not average per-contrast ratios.
Group ratios divide group medians. RSS ratios similarly divide DESeq2 peak RSS
by Rust peak RSS. Keep units and scopes explicit.

For routine optimisation, run paired timings on the compact GTEx fixture or
the smallest representative workload. Alternate execution order and keep all
observations. Use the full panel only at the end of a major development phase
or during release validation. Count a full-panel speed improvement at 2%
higher summed throughput with passing numerical gates and acceptable peak
memory. Record attempts in the ignored local optimisation journal. Report
diagnostic-export timing separately from result-only timing.
[Performance checks](development.md#performance-checks)

For Rust-only candidate/baseline pairs, `scripts/benchmarks/paired_gtex_rust_timing.py`
runs the same result-only command for both binaries in alternating order, records
wall time and peak RSS per process, applies the 2% summed-throughput rule and
requires byte-identical results unless `--allow-output-change` is given. It does
not replace the accepted DESeq2 comparison.
To measure the cost of Converged on the same build, use that binary for
both inputs and pass `--precision converged --baseline-precision compatible
--allow-output-change`. Compare output hashes for each mode independently
when replaying across worker counts.

## Pull request timing gate

The Rust workflow builds the base revision and pull request with the same
compiler and `local` profile. The gate runs seven alternating pairs on the
compact GTEx Wald fixture under Portable with one worker. It fails when
the median of the candidate-to-base elapsed-time ratios exceeds 1.10.
Each pair also records peak resident memory. Run the same check locally
with `scripts/benchmarks/check_regression.py` and the two built binaries.

## Primitive and inner-loop measurements

The process runner also compares size-factor and base-mean CLI operations with
original DESeq2 operations. These primitive ratios do not describe whole-workflow
quantification speed.

```sh
python3 scripts/benchmarks/benchmark_speed_memory.py \
  --genes 10000,50000 --samples 16 --repeats 2 \
  --rscript "$CONDA_PREFIX/bin/Rscript" \
  --output results/benchmarks/primitive-comparison.tsv
python3 scripts/benchmarks/benchmark_speed_memory.py \
  --rscript "$CONDA_PREFIX/bin/Rscript" \
  --counts-file /path/to/raw_counts.tsv.gz --repeats 3 \
  --output results/benchmarks/real-primitives.tsv
cargo bench --locked -p rsdeseq2
```

Count tables have gene IDs in the first column; the real-input runner accepts
plain or gzip-compressed TSV. The runners select GNU `/usr/bin/time -v` or native macOS `time -l`
for process resource measurements.

## R workflows

`scripts/benchmarks/profile_r_workflows.py` compares complete fitted/shrinkage/
transformation payloads, process time, peak RSS and stage costs for two installed
R packages. The paired run requires exact payload equality, including floating-point
values and attributes.
Use its `--help` for library and output arguments. Wrapper boundary costs and
Rust-only stages must not be compared with mismatched process scopes.

Keep raw case measurements and provenance with the current report. Do not
present a saved binary's timings as a new measurement of another source version.

## Cook's replacement and rlog prior

The deterministic scale probe covers 20,000 genes × 100 samples and 60,000
genes × 800 samples. Build once, then measure the binary directly to exclude
compilation and Cargo startup. This example uses the macOS resource wrapper.

```sh
cargo build --locked --profile local -p rsdeseq2 --example benchmark_replacement_rlog
for shape in 20k 60k; do
  for workers in 1 2 4 8; do
    RSDESEQ2_NUMERIC_PROFILE=r-host /usr/bin/time -l \
      target/local/examples/benchmark_replacement_rlog "$shape" "$workers"
  done
done
```

Each row reports genes, samples, worker count, replacement and prior elapsed
seconds, the first replacement candidate and the prior's IEEE-754 bits.
On Linux use `/usr/bin/time -v` for peak RSS.
