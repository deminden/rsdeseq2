# Development

Use Rust 1.96.0 or newer (Rust 2024 edition), Python 3.10 or newer, and
`deseq2-r462-native` for independent R comparisons. See
[reproducibility](reproducibility.md) for pinned package restoration.

## Repository responsibilities

| Directory | Responsibility |
| --- | --- |
| `crates/rsdeseq2/` | DESeq2 workflows, CLI, integration tests and benchmarks |
| `crates/rcompat-collate/`, `crates/rcompat-numeric/`, `crates/rcompat-formula/`, `crates/rcompat-shrinkage/` | String collation, shared numerical primitives, formula evaluation and shrinkage |
| `crates/rsdeseq2/tools/validation/` | Standalone protocol and fixture tools; explicit Cargo example targets |
| `r-pkg/rsdeseq2/` | R access package, native bridge and generated vendored core |
| `scripts/` | [Reference, validation, benchmark, environment and release tooling](../scripts/README.md) |
| `config/r-reference/` | Source hashes and environment locks for independent R references |
| `docs/` | Current guides, release notes and supporting evidence |
| `results/` | Ignored datasets, measurements, check outputs and local optimisation journal |

Keep caches, generated archives, OS metadata and machine-specific paths out of
tracked source. `.DS_Store` is excluded from Rust and R packages.

## Code boundaries

Statistical computation belongs to Rust. R handles argument translation,
identifier alignment and object assembly; C validates and marshals buffers.
Reference generators and tests may use original R calculations. Production
interfaces must share the same numerical engine and return identical values.

Builder workflows and stages have private modules under
`core/implementation/builder/`. Formula parsing/evaluation, contrasts,
dispersion trends and CLI execution have focused private modules. Statistical
primitives and stage modules have one-way dependencies, verified by
`scripts/validation/check_module_cycles.py`.
The R results adapter uses `R/results.R` and `R/results-*.R`; function definitions
must remain independent of collation order.

Large integration suites retain one entry executable with topic modules. Shared
fixture setup belongs with its suite. Prefer independent numerical oracles and
cases where ignoring an option changes the answer. Missing fixtures must fail.

After changing the canonical core, regenerate and check its R vendor:

```sh
scripts/release/sync_r_vendor.sh
scripts/release/sync_r_vendor.sh --check
```

Check mode is read-only and verifies notices, generated manifests and package
versions. CI rejects drift rather than repairing source before testing.

## Validation

```sh
cargo fmt --all -- --check
cargo clippy --locked --workspace --all-targets -- -D warnings
python3 scripts/references/fetch_pasilla_validation.py
cargo golden --check
cargo test --locked --workspace
python3 scripts/validation/check_docs.py
python3 -m unittest discover -s scripts/tests -p 'test_*.py'
python3 scripts/validation/check_module_cycles.py
cargo deny check                  # licences (default features: MIT only), advisories, bans, sources
cargo deny --config deny-all-features.toml check   # optional features
python3 scripts/validation/check_provenance.py   # every provenance statement has a resolved ledger row
```

Use the default test profile for routine checks. For optimized local
checks, the `local` profile disables LTO and uses 16 codegen units.
`cargo golden --check` uses that profile and selects Portable arithmetic.
`cargo golden --check --converged` also checks the compact GTEx Wald, LRT
and weighted Wald workflows at one and four workers. The release target
checks run both Portable panels on each supported platform.
The optional `--profile r-host` selects the local R-maths profile for
diagnostic runs. Use `--release` for release
panels and matched benchmarks. Limit `CARGO_BUILD_JOBS` if parallel
thin-LTO builds exceed available memory.

The R package CI checks R calls and floating-point operations in the C
bridge. Run `python3 scripts/validation/check_r_wrapper.py` with R and
Clang available on the path. Use `--rscript` to select the pinned
reference environment's R executable.

The frontend check has two passes. The defaults pass runs each frontend with
no optional arguments on the 3,745-gene end-to-end GTEx panel, where outlier
replacement refits genes, and requires identical result bits. The validated
pass switches replacement, Cook's masking and independent filtering off and
compares Compatible, Converged and the default precision on the 512-gene
GTEx panel, including the optional log probability columns. Converged is an opt-in mode for numerical
validation and investigating unusual fits. [Frontend check](../scripts/validation/check_frontend_precision.py)
· [Fitting precision](compatibility.md#fitting-precision)

Integration tests build as one binary, `integration`
(`crates/rsdeseq2/tests/integration.rs`); each file in `tests/` is a module.
Add a new test file to that list, and run one file's tests with
`cargo test -p rsdeseq2 --test integration <file>::`.

The [fuzz targets](../fuzz/README.md) cover TSV readers, formula parsing and
transport, fixed-dispersion fits, R seed handling, CLI parsing, and output
publication. Stable tests exercise the same target bodies.

[Contributing](../CONTRIBUTING.md) summarises the IDENTICAL/NUMERIC rules and
the pull-request template.

The library denies `unwrap`/`expect` outside tests, `unsafe` code and unsafe blocks without `SAFETY:` comments; impossible
states return `errors::invariant(...)` instead of panicking. `missing_docs`
is denied (workspace `[lints]`): every public item, including examples and
benches, carries documentation. Measure the structural counts with
`python3 scripts/validation/hardening_metrics.py`. [Current state](current-state.md)
Use `--public-api` to list function declarations and `--clone-inventory` to
count exact clone windows of at least eight lines and 70 tokens.

Run affected panels during implementation, then the appropriate combined gate.
Documentation-only edits need `scripts/validation/check_docs.py` and confirmation
that code and retained reference bytes did not change. The check validates
tracked Markdown paths, heading anchors and explicit reference links, plus
Unix/Windows download READMEs and release notes generated by the packaging helper.
It resolves current repository links locally; it does not test external websites
or historical revisions. Keep links in ordinary Markdown syntax (inline or
explicit reference style) so the dependency-free checker can inspect them.
The root README owns the comparison summary; detailed measurements and their
provenance belong in the benchmark report. Package READMEs should link to them.
See [testing and CI](testing-parity.md) for R, full GTEx and sanitizer commands.

## Numerical and performance changes

Keep explicit per-field bounds, operation order and independent provenance.
Use typed options and unsupported-feature errors. Avoid panics in public APIs.
Add hand-computable cases when they provide independent information, plus
reference/stress cases appropriate to the changed behavior.

`PreparedContrastView` borrows shared inference matrices across requests.
Consume each owned result before the next request when scratch-memory bounds
matter. Local worker pools are reusable. Frontend polling callbacks stay on
their originating thread; cancellation returns an error, not partial results.

Develop and compare quantification optimisations on the compact GTEx panel
or the smallest representative workload. Run the eleven full GTEx contrasts
only at the end of a major development phase or during release validation.
At that checkpoint, count a full-panel speed improvement at 2% higher
summed throughput with passing precision gates and acceptable peak memory.
Record attempts in ignored `results/local/OPTIMISATION_LOG.md`. Keep every
observation and report result-only timing and diagnostic export separately.
See [benchmarks](benchmarks.md).

### Performance checks

- Use the compact GTEx fixture for routine speed checks. For a change that
  the compact fixture does not exercise, use the smallest representative
  workload. Alternate baseline and candidate runs with matching build and
  worker settings.
- Run the full GTEx cohort only at the end of a major development phase or
  during release validation. Benchmark the combined changes at that
  checkpoint and record wall time, peak RSS and numerical results.

Run the large synthetic Wald benchmarks with
`RSDESEQ2_NUMERIC_PROFILE=portable cargo bench --locked -p rsdeseq2 --bench deseq_pipeline_bench -- large_wald_mean`.
Criterion reports both precision modes at one and four workers for
20,000 genes × 100 samples and 60,000 genes × 800 samples.

Align the crate, R package, backend, vendor and lockfiles before packaging.
Publishing is a separate explicit action; see [release procedure](release.md).
