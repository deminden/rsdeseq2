# Changelog

Public API and user-visible behaviour changes. Version notes live in [docs/releases](docs/releases/).

## 0.9.0

- `Analysis::new` now replaces Cook's outliers and refits, as `DESeq()`, the
  CLI and the R package already did. Before, the library left those genes'
  p-values missing. Restore the old behaviour with
  `.replacement(Replacement::Off)`.
- `Replacement::Default` is the new default variant; `Analysis::replacement`
  selects a variant and `CooksReplacementOptions::deseq2_default` and
  `CooksReplacementOptions::for_design` give DESeq2's options for a design.
- `RunOutput::fit()` returns the final fit, merging replacement refits, as
  `Result<Cow<DeseqFit>, DeseqError>`. `RunOutput::original_fit()` borrows
  the fit before replacement, as `fit()` did.
- CLI: `--disable-cooks-cutoff` now switches off p-value masking only.
  `--min-replicates-for-replace <N|inf>` (default 7) sets outlier replacement.
  The 0.8.0 behaviour of `--disable-cooks-cutoff` is
  `--disable-cooks-cutoff --min-replicates-for-replace inf`. `--cooks-cutoff`
  no longer changes the replacement cutoff.

## 0.8.0

- Use Compatible by default in the crate, CLI and R package, with
  DESeq2 1.54.0 as the reference. Converged is opt-in for numerical
  validation and investigating unusual fits.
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
