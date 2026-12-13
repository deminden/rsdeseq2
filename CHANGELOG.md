# Changelog

Public API and user-visible behaviour changes. Version notes live in [docs/releases](docs/releases/).

## Unreleased

- Run `rsdeseq2 wald-batch` to test multiple labeled numeric contrasts from
  one fit and write a single TSV with separate adjustment per comparison.
- Stored Rust queries and R's `results()` and `resultsList()` now retain
  Cook's outliers in samples ineligible for replacement. Stored Rust results
  clear dispersion for rows that became all-zero.
- Use the original counts when checking whether both sides of a Wald or
  likelihood-ratio contrast are all zero after outlier replacement.
- Report a p-value of one and a log p-value of zero for genes made
  all-zero by replacement, even when no other gene needs refitting.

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
