# Changelog

Public API and user-visible behaviour changes. Version notes live in [docs/releases](docs/releases/).

## 0.8.0 (in development)

- Use Compatible by default in the crate, CLI and R package, with
  DESeq2 1.54.0 as the reference. Converged is opt-in and uses the
  multiprecision oracle for verification.
- Use `Analysis::expanded_beta_prior` with `ExpandedDesign`, `SuppliedBetaPrior`
  and `ResultColumn` for the supplied-dispersion expanded Wald fit. This
  replaces the 40 `fit_expanded_*_wald_*_results*` functions. Size factors
  and normalization matrices use the same `Offsets` input. The supplied
  beta-prior CLI options now accept `--precision` and `--log-probabilities`.
- R's `results(logProbabilities = TRUE)` includes natural log p-values
  and adjusted p-values for Wald, Student t, and likelihood-ratio tests.
  The log columns retain the ordering of p-values that underflow.
- Formula fits with per-sample normalization keep the effective size
  factors in one vector. Use `DeseqFit::offsets()` to borrow either the
  vector or supplied per-gene normalization factors.
- `DeseqFit::deseq2_mcols_diagnostics()` borrows the fit's diagnostic
  columns. Use `data_frame()` when an owned diagnostic table is needed.

## 0.7.0

Licensing: 0.6.2 declared MIT while some code still traced to BSD (OpenBLAS
reduction schedules), GPL (R's QR rank rule and `qf` limit branch) and
third-party MIT sources. That code is removed or rewritten from written
specifications, published papers and black-box runs of R; see
[the provenance ledger](docs/provenance/ledger.md). With every feature
enabled, all normal dependencies are MIT, Unlicense or Zlib.

### Added

- `docs/provenance/`: the provenance ledger, specifications and black-box
  observations, with `scripts/validation/check_provenance.py` and
  `scripts/provenance/dependency_licences.py`.
- `rcompat-collate` 0.1.0: string comparison in R's order, byte order for
  the `C` collation, the ICU root collation for `"root"` and the locales that
  use it (`en`, `de`, `fr`, `it`, `nl`, `pt` and others), and 29 tailorings
  (`SUPPORTED_LOCALES`: Swedish, Danish, Norwegian, Finnish, Icelandic,
  Spanish, Polish, Czech, Hungarian, Turkish, Russian, Greek, Canadian
  French, German phonebook and others) as rule lists on top of root, with
  the options some need: uppercase first (Danish), accents compared from the
  end of the string (Canadian French), combining marks in canonical order
  and Greek before Latin (Greek). The root collation is rule-based
  (canonical and compatibility decomposition, case, code point ranges) with
  about 62 kB of data, 27 kB of it the radical-and-stroke order of the
  ideographs as a compact byte stream; it reproduces R's order of every code
  point, of 200,778 random strings and of 25,172 strings with expansions, and
  each tailoring R's order of every code point, of the expansion strings and
  of 115,727 strings of accented letters. Everything was derived from
  black-box runs of R ([specification](docs/provenance/specs/collation.md));
  `Collator::new` rejects the other tailored locales, whose rules were not
  derived (Welsh, Esperanto, Vietnamese, traditional Spanish, ...).
- qf references for the Cook's cutoff F quantile (df1 up to 200, df2 up to
  1e5 and beyond 4e5).

- `rcompat_numeric::math::dense`: a column-major `DenseMatrix` with matrix
  products, LU with partial pivoting, inverses and determinants, Cholesky,
  Householder QR with column pivoting, a symmetric Jacobi eigen-solver and a
  one-sided Jacobi SVD.

### Changed

- Rewritten from specifications, without the earlier code: the R `qr()`
  rank rule and the `poly()`/`contr.poly()` Householder QR with their
  reductions (`rcompat_numeric::math::{householder, reduction}`), the F
  quantile limits beyond 400,000 degrees of freedom, the special functions
  and gamma distribution, the apeglm-style unbounded L-BFGS and the
  ashr-compatible mixture SQP policy. Results change in the last digits
  (DESeq2 fields at most 3e-7 relative on the golden panel; no adjusted
  p-value crosses 0.05 or 0.1); a few apeglm-style modes on GTEx genes with
  sensitive refinement move by up to 0.02.
- `rcompat-numeric`, `rcompat-formula` and `rcompat-shrinkage` move to
  0.2.0.
- `rsdeseq2` and `rcompat-shrinkage` no longer depend on `nalgebra` (and
  through it `simba` and `approx`); their linear algebra uses
  `rcompat_numeric::math::dense`. Every normal dependency of the shrinkage
  crate is now MIT-compatible.

- Formula factor levels and string comparisons use `rcompat-collate`
  instead of the ICU4X crates (Unicode-3.0). `EvaluationOptions::default()`
  stays the root collation, and every build supports it.
  `EvaluationOptions::collation` accepts `"C"`, `"POSIX"`, `"root"`, `"und"`,
  `""`, the locales that use the root collation and the supported
  tailorings; other locales, which ICU accepted, are now an error.

### Removed

- The `formula` feature of `rsdeseq2` and the `icu` feature of
  `rcompat-formula`: locale collation is always available.
- The `RLinuxX86` and `RLinuxArm64` numeric profiles (`r-linux-x86_64`,
  `r-linux-arm64`), their x87 and binary128 reduction kernels, their exact
  formula references and golden manifests. Their reduction schedules had been
  taken from OpenBLAS source. `r-host` on Linux now selects `r-binary64`.
  Results on Linux agree with R at the tolerances of the reference tests but
  no longer reproduce Linux R's last bits.
- The API deprecated in 0.6.0. Each replacement gives the same output:
  - `local_vst_inverse_size_factor_mean{,_from_normalization_factors}`: use
    `local_vst_inverse_factor_mean` with `Offsets::PerSample` or
    `Offsets::PerCell`.
  - `vst_with_dispersion_trend_and_{size,normalization}_factors`: use
    `vst_with_dispersion_trend_and_offsets`.
  - `rlog_with_{size,normalization}_factors`,
    `rlog_fit_with_{size,normalization}_factors`,
    `rlog_frozen_with_{size,normalization}_factors` and
    `rlog_with_estimated_prior_and_{size,normalization}_factors`: use
    `rlog_transform`, `rlog_fit`, `rlog_frozen` and
    `rlog_with_estimated_prior` with an `Offsets`.
  - `fit_fixed_dispersion_irls{,_with_weights,_with_normalization_factors,_with_normalization_factors_and_weights}`:
    use `fit_fixed_dispersion_glm` with a `GlmInput`. `fit_irls` stays.
  - `fit_intercept_only_fixed_dispersion{,_with_weights,_with_normalization_factors}`:
    use `fit_intercept_only_glm` with a `GlmInput`.
  - The twelve `fit_glms_with_beta_prior_variance*`,
    `fit_glms_with_estimated_beta_prior_variance*` and
    `fit_expanded_glms_with_estimated_beta_prior_variance*` variants: use
    `fit_glms_with_beta_prior`, `fit_glms_with_estimated_beta_prior` and
    `fit_expanded_glms_with_estimated_beta_prior` with a `GlmInput`
    (`Offsets` for the size-factor or normalization-factor suffix,
    `GlmInput::weights` for the weights suffix).
  - `BetaPriorSizeFactorWeightInput` and
    `BetaPriorNormalizationFactorWeightInput`, which only carried arguments
    to the removed `_and_weights` variants.
  - The twelve `fit_dispersion_{line_search,grid}{,_with_prior,_with_prior_and_weights}`
    and `_no_cr` variants: use `line_search_dispersion` or
    `grid_search_dispersion` with a `DispersionFitInput` (no design for
    `_no_cr`).
  - `WeightedDispersionFitInput`, which only carried arguments to the
    removed `_with_prior_and_weights` variants: use
    `DispersionFitInput::design`, `prior` and `weights`.
  - `rsdeseq2::math::qr`: use `rsdeseq2::math::rank`.

## 0.6.2

- Update `rcompat-numeric`, `rcompat-formula`, and `rcompat-shrinkage` to
  0.1.2. All four workspace crates declare MIT for their source.
- Implement formula reductions and binary128 accumulation in Rust with no
  `rustc_apfloat` dependency. Preserve the rounding rules used by the R
  profiles.
- Read and write TSV using `csv-core`. Rust readers report mismatched widths
  and invalid UTF-8 as structured errors with line numbers.
- Fetch the Pasilla holdout separately for validation and verify its checksums.

## 0.6.1

- Use version 0.1.1 of `rcompat-numeric`, `rcompat-formula`, and
  `rcompat-shrinkage`. Each crate ships a README with a Rust example.
- Validate the packaged Rust crate against the published dependencies in its
  lockfile.

## 0.6.0

### Added

- `Analysis::beta_prior(true)`: DESeq2's `DESeq(betaPrior = TRUE)` through
  `run` (expanded model matrix, prior variances from the standard-design MLE
  fold changes as in `estimateBetaPriorVar`), returning
  `RunOutput::BetaPrior(BetaPriorRunOutput)`. Matches R's DESeq2 1.52.0 to
  1e-11 relative with no significance flips on two reference designs.
  Formula designs without interactions, Wald test, estimated dispersions and
  no Cook's replacement.

- `local_vst_inverse_factor_mean(Offsets)` and
  `vst_with_dispersion_trend_and_offsets`.

- `rlog_transform`, `rlog_fit`, `rlog_frozen` and `rlog_with_estimated_prior`
  take `Offsets` (size factors or normalization factors).

- `fit_fixed_dispersion_glm(GlmInput, design, options)` and
  `fit_intercept_only_glm(GlmInput)`: the fixed-dispersion IRLS fit and the
  intercept-only closed form with size-factor or normalization-factor
  `Offsets` and optional weights.

- `Offsets` (per-sample size factors or a per-cell normalization-factor
  matrix) is now public, with `GlmInput` (counts, offsets, dispersions,
  optional weights) and three beta-prior fits that take it:
  `fit_glms_with_beta_prior`, `fit_glms_with_estimated_beta_prior` and
  `fit_expanded_glms_with_estimated_beta_prior`.

- `DispersionFitInput` with `line_search_dispersion` and
  `grid_search_dispersion`: one input struct (counts, means, optional design,
  prior and weights) for a single gene's dispersion fit, in place of twelve
  argument-combination functions.

- `DeseqBuilder::run(&Analysis) -> RunOutput`: one entry point for the
  whole pipeline. `Analysis` holds the design (matrix, formula, or none for
  size factors only), the test, fixed or estimated dispersions, the mean
  model, the reported column (`ResultColumn`), Cook's replacement, an early
  `Stage` and an optional trend type. Invalid combinations are rejected before
  any work.

- End-to-end parity test against `DESeq()` + `results()` defaults on a
  3,745-gene GTEx kidney-cortex panel (size factors, parametric dispersion
  trend, Cook's replacement, independent filtering). 3,744 genes match R to
  about 1e-13; one very high-count gene (GPX3) ends its MAP line search at a
  different point because the Armijo test there compares log posteriors that
  agree to the last bit. Its dispersion differs by 2.6e-5 on the log scale and
  its p-value by 3.7e-6; no significance call changes.

- `NumericProfile`, `numeric_profile()` and `set_numeric_profile()`, with
  five profiles chosen at run time:
  - `portable` (the library default): pure-Rust elementary and special
    functions and fixed-order reductions, so the same input gives the same
    bits on every OS and architecture. One golden manifest covers all targets.
  - `r-linux-x86_64`: R on Linux x86_64 (x87 extended reductions, the OpenBLAS
    Haswell dot schedule, glibc libm); available on any x86_64 host.
  - `r-linux-arm64` uses binary128 scalar reductions, the OpenBLAS ARMV8
    dot schedule and glibc libm.
  - `r-macos` uses the macOS system math library.
  - `r-binary64` uses binary64 reductions and the host math library.
    Windows uses it as its host R profile.
  `RSDESEQ2_NUMERIC_PROFILE` selects a profile by name. The R package defaults
  to `r-host`, which selects the applicable R profile for the current host.
  Library users can select that same behavior with `RSDESEQ2_NUMERIC_PROFILE=r-host`.
  On full GTEx (56,200 genes, two contrasts, parametric and local trends)
  `portable` differs from `r-linux-x86_64` by at most 1.9e-4 relative in
  p-values and 1.2e-4 in dispersions, with no significance call changing at
  padj 0.01, 0.05 or 0.1; VST values differ by at most 1e-15 relative.

- `_from_reader` forms of the TSV readers that open their own file:
  `read_count_matrix_tsv`, `read_labeled_design_matrix_tsv`,
  `read_labeled_size_factors_tsv`, `read_labeled_geometric_means_tsv`,
  `read_labeled_sample_numeric_tsv`, `read_labeled_gene_numeric_tsv`,
  `read_labeled_wald_t_degrees_of_freedom_tsv` and `read_sample_levels_tsv`.
  They accept any `std::io::Read` (for example a byte slice) and share the
  parsing code of the path forms. `read_count_matrix_tsv_from_reader` is in
  the prelude.

- Cargo features `cli` (the binary and `rsdeseq2::cli`; pulls in clap, sha2 and
  same-file), `formula` (ICU locale collation for formula factor levels and
  string comparisons) and `shrinkage` (`rsdeseq2::shrinkage`). All three are
  on by default, so existing users see no change. Without `formula`, formula
  evaluation accepts only `"C"` collation and reports `UnsupportedFeature`
  otherwise. The R package builds with `formula` and `shrinkage` only.

- `ErrorKind` and `DeseqError::kind()`: a stable coarse classification
  (shape, counts, normalization, dispersion, options, numeric, unsupported,
  I/O, parse) so callers can branch without matching message text.

### Removed

- The 140 legacy `DeseqBuilder::fit_*` workflows, including the LRT
  configuration stored on the builder. Select the test, reduced design,
  contrast, and stage through `Analysis` and call `DeseqBuilder::run`.

- `rsdeseq2::bindings` and its `language_bindings()` placeholder, which only
  returned `UnsupportedFeature`.
- `FitType::GlmGamPoi`. It was never implemented (every path returned
  `UnsupportedFeature`) and neither the CLI nor the R package could select it.
- `ExecutionMode`, `DeseqBuilder::execution_mode` and
  `DeseqBuilder::current_execution_mode`, and the R `DESeq(parityMode = )` /
  `fitRust(parityMode = )` argument. Only the strict mode ever existed in the
  numerical code; "fast" and "diagnostic" were accepted and ignored. Passing
  `parityMode` to the R functions is now an unused-argument error.

### Changed

- The R backend release build uses thin LTO and one codegen unit, with
  panic unwinding enabled for the native boundary.

- The macOS R shared library exports its registration hook and strips
  unused Rust code at link time.

- The minimum supported Rust version is 1.96.0 for the workspace and R
  source package.

- Gene-wise dispersion iterations borrow the selected rows of counts, offsets
  and weights. The same compact ordering is used for results and diagnostics.

- Linear dispersion fitting reuses the projection that supplies starting
  dispersions and scales the fitted means in the same buffer. Linear
  projection and IRLS starting matrices use checked allocation.

- IRLS and Cox-Reid use checked allocation for fit workspaces. An IRLS
  workspace allocation failure carries its context and stops the fit.
  A failed numerical solve still follows the existing refit rules.
  Covariance inversion and the exceptional QR solve reuse existing scratch.

- The mixture optimizer checks allocation sizes for likelihoods, Hessians
  and dense SQP workspaces. SQP reuses its main Hessian, and the interior
  point solver scales its Hessian in place.

- Posterior Hessians and polynomial extrapolation use checked dense
  allocation. The BFGS fit reuses its metric and vector workspaces.

- Size-factor estimation filters unusable geometric means once, reuses one
  log-ratio buffer across samples and selects the median in place.

- The R package's copy of the Rust core is no longer committed. Its
  configure step regenerates it from `crates/` in a git checkout, and
  `scripts/release/build_r_source.sh` builds a self-contained source package
  that also carries every third-party crate (`cargo vendor`) and builds with
  `cargo build --offline`, as CRAN and Bioconductor require. The vendored
  manifest leaves out the CLI's optional dependencies.

- Errors are more structured; every message is unchanged. Out-of-domain
  parameters ("*x* must be finite and positive", and the other phrases in
  `Requirement`) are `DeseqError::InvalidParameter { domain, parameter,
  requirement }` (92 sites), formula parse and evaluation errors are
  `InvalidFormula` (203 sites), missing coefficients are
  `CoefficientNotFound { candidates, .. }`, and internal invariant failures
  are `Internal`. They were `InvalidOptions`, `InvalidDispersion`,
  `InvalidSizeFactors` or `InvalidCounts` before, so code that matches those
  variants for these cases should match the new variants or `kind()` instead.
  `kind()` is unchanged except for formula errors (`ErrorKind::Formula`) and
  invariants (`ErrorKind::Internal`). Design note:
  `docs/design/structured-errors.md`.

- Matrix shape errors in normalization, dispersion, GLM, results and VST
  now expose both axes through `DeseqError::MatrixShapeMismatch`.
  Callers matching `InvalidDimensions` can match the new variant or
  use `ErrorKind::Shape`. The displayed messages are preserved.

- Rank-deficient and non-nested LRT designs now report their computed ranks
  in structured errors. Ambiguous coefficient requests retain their
  candidates and matches. All-zero GLM rows report fit and source indices,
  and intercept-fit arithmetic errors carry the rejected value and its
  gene and sample when available. Existing messages and error kinds are
  preserved for these cases.

- Negative-binomial likelihood errors expose the calculation stage, rejected
  value and available gene and sample indices. A Cox–Reid column-sum overflow
  exposes the gene, sample, column and overflowing sum. These errors retain
  their existing messages and error kinds.

- Formula and contrast name resolution reports ambiguous or missing names
  with structured errors. Ambiguities identify the matching names, and
  factor-level errors identify the role and sample index when applicable.
  Existing messages and error kinds are preserved.

- Dispersion-trend and prior-variance errors retain the rejected value
  and the available gene or coefficient index. Trend selection reports
  the configured dispersion minimum and number of rows when no gene
  qualifies. Single-gene beta priors now report an overflow instead of
  returning an infinite variance for a retained coefficient.

- Posterior errors distinguish cancellation, grid budget and size failures,
  invalid controls, and incompatible inputs or summaries. The variants
  report the relevant limits, dimensions, gene or coefficient and preserve
  the existing messages and error kinds.

- Mixture optimizer errors retain rejected control values, array lengths
  and the offending observation or component. Compiled EM reports the
  text supplied for its numeric method control. Existing messages and
  error kinds are preserved.

- Formula errors distinguish expansion and evaluation limits, unsupported
  functions or namespaces, invalid transport lengths and invalid
  model-matrix responses. They carry the observed resource use, declared
  transport length or response index while preserving prior messages.

- Analysis preflight reports incompatible settings through `InvalidRun`.
  Invalid beta-prior coefficient indices return a bounds error.
  Stored LRT requests, replacement plans, sample metadata and
  beta-binomial parameters expose structured validation details.

- Checked dispersion arithmetic reports the failed operation, value and
  available gene, coefficient or reduction index. Invalid p-values,
  unwritten output files and conflicting LRT normalization offsets expose
  their corresponding indices, output path or sample values. Existing
  messages and error kinds are preserved.

- Missing-prerequisite errors ("Wald fitting requires MAP dispersions") are
  `DeseqError::MissingPrerequisite { domain, operation, prerequisite }`
  (119 sites). 57 of these messages were reworded into the one form
  "*operation* requires *prerequisite*"; for example "MAP dispersions are
  required before Wald fitting" is now "Wald fitting requires MAP
  dispersions". See the [structured error fields](docs/design/structured-errors.md).

- The reusable R-compatibility code is split into crates of the rcompat
  series, which do not depend on rsdeseq2 and keep their own versions:
  - `rcompat-numeric` (0.1.0): numeric profiles, R-exact special functions
    and distributions, checked arithmetic, dense matrices and the error type
    (`rsdeseq2::DeseqError` is its `Error` under the old name);
  - `rcompat-formula` (0.1.0): R formula evaluation and model matrices
    (`rsdeseq2::design`);
  - `rcompat-shrinkage` (0.1.0): ashr- and apeglm-style posteriors
    (`rsdeseq2::shrinkage`).
  `rsdeseq2` depends on them and re-exports every public path unchanged, so no
  user code changes, and its `formula` and `shrinkage` features work as
  before. Releases publish a new rcompat version only when it changed; the R
  package vendors them.

- rlog now fits its sample-effect GLM with the settings DESeq2's `rlogData`
  passes to `fitNbinomGLMs` (`betaTol = 1e-4`, no optim fallback), available as
  `IrlsOptions::deseq2_rlog()`, and rank-deficient designs (every rlog design)
  start IRLS as `fitNbinomGLMs` does (NUMERIC). On pasilla_holdout the largest
  difference from `DESeq2::rlog(blind = TRUE)` drops from 1.06e-2 to 2.5e-14.

- `DesignMatrix::rank`, `is_full_rank` and `validate_full_rank` (used by every
  fit's full-rank check) now follow R's default `qr(x)$rank`, the rule DESeq2's
  `checkFullRank` uses: LINPACK `dqrdc2` with tolerance 1e-7, exposed as
  `math::rank::matrix_rank_r_qr` and `R_QR_TOLERANCE` (NUMERIC). The former
  column-relative elimination at 1e-10 accepted near-collinear designs that
  DESeq2 rejects: 8 of 24 new R 4.6.2 reference cases, plus 2 cases of the
  existing `rank_r462.tsv`. `rank_with_tolerance` is unchanged.

- Dispersion trend fitting follows DESeq2 1.52 `estimateDispersionsFit`
  (NUMERIC): a failed parametric trend falls back to the local trend instead of
  returning an error, and the local trend is fitted only on rows with
  `dispGeneEst > 100 * minDisp` (it previously also used rows from 10 to 100
  times `minDisp`). New `estimate_dispersion_trend(base_mean, disp_gene_est,
  fit_type, min_disp)` exposes this dispatch; `fit_dispersion_trend` now uses
  it. `DeseqFit::dispersion_trend` records the trend actually fitted. The
  golden harness changed only for the toy 4x4 parametric cases, which
  previously errored and now match the local fit bit for bit.

- `NonFiniteValue` errors for a finite value that is out of range (for
  example a negative dispersion) now read "out-of-range value in ..." instead
  of "non-finite value in ...". The variant, its fields and its `ErrorKind`
  are unchanged.

- Error variants that named the wrong input: `bh_adjust_f64` now reports
  invalid p-values as `InvalidOptions` (was `InvalidSizeFactors`);
  `math::median` reports empty input as `InvalidDimensions` with context
  `median input` (was `InvalidSizeFactors`); an impossible LRT chi-square
  distribution is `InvalidOptions` (was `InvalidCounts`). Messages are otherwise
  unchanged.
- `NonFiniteValue` errors report the rejected value instead of `NaN` in 34
  places (normalization, base means and variances, IRLS working weights,
  responses and linear predictors, beta-prior helpers, contrast all-zero
  checks, independent filtering and local VST). Numerical results are
  unchanged.

- Release builds of the workspace use thin LTO and one codegen unit. Outputs
  are bit-identical; the CLI binary is about 16% smaller. The R package build
  keeps its own profile and unwinding panics.

- `DeseqBuilder`, `DeseqFit`, `DeseqResults`, `NbinomGlmFit`, `RlogOutput` and
  the Cook's replacement outputs are `#[must_use]`, so discarding a fit or
  result now warns. Impossible internal states return `InvalidOptions`
  ("internal invariant violated: ...") instead of panicking.

- `DeseqError` is `#[non_exhaustive]`; exhaustive matches need a wildcard arm.

### Fixed

- Portable dispersion fitting computes the small-dispersion negative-binomial
  likelihood using a centered log-gamma difference and `log1p`. This reduces
  cancellation in the likelihood and its log-dispersion derivatives.

- R 4.5 can import likelihood closures with already evaluated captures.
  Reading their cached values preserves the guard against evaluating active
  bindings or delayed expressions.

- `poscounts` size factors in the pipeline (`DeseqBuilder`, `DeseqBuilder::run`,
  the CLI beta-prior paths) now match `DESeq(dds, sfType = "poscounts")`: the
  `DESeqDataSet` method passes its own non-zero geometric means and so
  rescales the size factors to a geometric mean of 1, which the builder did
  not do. `estimate_size_factors_for_dataset` exposes that rule; the
  matrix-level `estimate_size_factors_poscounts*` functions still match
  `estimateSizeFactorsForMatrix` and are unchanged.

- A formula containing a call to an unknown function, such as `~ q(age)` or
  `~ f() + condition`, recursed until the stack overflowed and aborted the
  process (CLI or R session). It now returns the usual "formula variable ...
  is not present" error. Found by the formula fuzz target.

### Deprecated

- `local_vst_inverse_size_factor_mean{,_from_normalization_factors}` and
  `vst_with_dispersion_trend_and_{size,normalization}_factors`: use the
  `Offsets` forms above. Output is unchanged; removal in 0.7.0.

- The eight `rlog_*_with_size_factors` / `rlog_*_with_normalization_factors`
  functions (including `rlog_with_estimated_prior_and_*`): use the four
  `Offsets` forms above. Output is unchanged; removal in 0.7.0.

- `fit_fixed_dispersion_irls{,_with_weights,_with_normalization_factors,_with_normalization_factors_and_weights}`
  and `fit_intercept_only_fixed_dispersion{,_with_weights,_with_normalization_factors}`:
  use `fit_fixed_dispersion_glm` or `fit_intercept_only_glm` with a
  `GlmInput`. Output is unchanged; removal in 0.7.0. `fit_irls` stays.

- The twelve `fit_glms_with_beta_prior_variance*`,
  `fit_glms_with_estimated_beta_prior_variance*` and
  `fit_expanded_glms_with_estimated_beta_prior_variance*` variants: use the
  three `GlmInput` functions above; the size-factor or normalization-factor
  and weights suffixes become `Offsets` and `GlmInput::weights`. Output is
  unchanged; removal in 0.7.0.

- The twelve `fit_dispersion_{line_search,grid}{,_with_prior,_with_prior_and_weights}`
  and `_no_cr` variants: use `line_search_dispersion` or
  `grid_search_dispersion` with a `DispersionFitInput`. `_no_cr` is a
  `DispersionFitInput` without a design. Output is unchanged; removal in 0.7.0.

- `rsdeseq2::math::qr`, renamed to `rsdeseq2::math::rank`: the module computes
  matrix ranks and contains no QR factorization. The old path re-exports the
  same items for one release.
