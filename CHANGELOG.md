# Changelog

Public API and user-visible behaviour changes. Version notes live in [docs/releases](docs/releases/).

## 0.14.4

- The CLI and the `io` alignment helpers now reject repeated sample or gene
  names when matching tables. A repeated name in the counts could use the
  same input twice and leave another row or column unused.
- Output paths must end in a file name. `report.tsv/` replaced the file `report.tsv`.
- `rcompat-locfit` 0.2.2 and `rcompat-lbfgsb` 0.3.3. Local trends with a span or degree other than the
  default can change in their last digits; all other results are bit-identical.

## 0.14.3

- New: `rsdeseq2 transcripts --kallisto` reads the compact bootstrap matrix that kallistors
  writes with `--bootstrap-matrix`.
- A directory with only a class file of kallistors, or without any abundance file, gives an
  error that says what to do.
- `transcripts` needs about a fifth less memory with kallisto and kallistors output.
- `hdf5-pure` 0.49 and other dependencies were updated. Results are bit-identical.
- The weekly fuzz job covers the quantification files, which it skipped for lack of seeds.
- The documentation says what changes in the development version of DESeq2.

## 0.14.2

- Local dispersion trends with a span or degree other than the default, available in the
  library, are about twice as fast to evaluate.
- Requires `rcompat-locfit` 0.2.1 and `rcompat-lbfgsb` 0.3.2. All results are bit-identical.

## 0.14.1

- The README has the downloads and install commands at the top.
- Release and test jobs retry a download that fails with a temporary server error.
- No change in the program, the library, the R functions or any result.

## 0.14.0

- Faster: `rsdeseq2 transcripts` and the differential usage tests, in the command
  line, the library and R. `transcripts` also needs less memory.
- Usage statistics are calculated from differences of coefficients and are more precise.
  They change by 1e-11 or less. All other results are bit-identical.
- The `quantification` feature, part of `cli`, adds the dependency `fdeflate`.

## 0.13.0

- New: transcript-level analysis. `rsdeseq2 transcripts` reads kallisto,
  kallistors, Salmon and RSEM output, estimates the overdispersion that comes from
  assigning reads to transcripts, and writes divided counts and normalization factors.
  `rsdeseq2 usage` tests differential transcript usage. Overdispersions equal
  edgeR's, and usage statistics equal its deviance differences.
- New in the library: the `transcript` module, `DeseqFit::differential_usage`,
  and readers and writers in `io`. The `quantification` feature, part of `cli`,
  adds the dependencies `hdf5-pure` and `flate2` for reading HDF5 and gzip files.
- New in R: `DESeqDataSetFromTranscriptsRust()`, `differentialUsageRust()`,
  `rtaOverdispersionRust()`, `dividedCountsRust()` and `lengthFactorsRust()`.
- Fixed: R's `DESeq()`, `vst()`, `varianceStabilizingTransformation()` and
  `rlog()` ignored the average transcript lengths of a tximport dataset unless
  `estimateSizeFactors()` had been called on it. They now use them as DESeq2 does.
  Results of such datasets change; all other results are bit-identical.

## 0.12.0

- Faster at the same results. With one worker, the eleven GTEx contrasts
  take 43% less time, large cohorts (683 and 998 samples) 46% less and
  `--precision converged` 58% less. With eight workers the contrasts take 39%
  less. Memory use is about the same. The fits now run in vector loops, reuse
  what the previous step calculated, and share gamma terms between the counts
  of a gene. Every result is bit-identical.
- `rcompat-collate` 0.1.1 stores the Unicode decompositions it needs and no
  longer depends on `unicode-normalization`. Its exact version requirement had
  kept rsdeseq2 from being built with crates that need a newer release. Sorting
  is unchanged for every character and collation.
- `rcompat-numeric`, `rcompat-formula` and `rcompat-shrinkage` move to 0.4.1.

## 0.11.0

- Genes that leave the main coefficient loop are refitted over the workers
  instead of one after another. This removes a long single-core stretch in
  large cohorts. Results are bit-identical.
- `wald`, `wald-batch`, `lrt` and R's `DESeq()` warn when statistics can be
  wrong: numeric covariates in raw units, genes that did not converge, and
  genes whose dispersion search stopped at its lower bound. DESeq2 has the same
  problems, so the results themselves do not change. The checks are public as
  `diagnostics::unscaled_covariates` and `DeseqFit::overshot_dispersion_rows`.
- Fixed: `--refit-diagnostics-output` and the other refit outputs failed after
  the whole fit when no gene had been refitted. They now contain only the
  header, and a note says so. Settings that rule out replacement are rejected
  before the fit.

## 0.10.1

- Fixed: runs on designs with about 80 coefficients or more, such as large
  paired designs, stopped with "invalid dimensions for Cox-Reid weighted design
  determinant". The logarithm of the determinant is now computed from its
  pivots when the determinant leaves the `f64` range. Other results are
  unchanged.
- DESeq2 continues with an infinite value there, so the default differs from it
  in such designs. `--precision deseq2`, `precision = "deseq2"` in R's
  `DESeq()`, `DeseqBuilder::cox_reid_determinant` and
  `DispersionFitInput::determinant` with the new `CoxReidDeterminant::Deseq2`
  reproduce DESeq2.
- A singular or non-finite Cox-Reid crossproduct is reported as
  `DeseqError::InvalidCalculation`, with the dispersion and the gene row,
  instead of `InvalidDimensions`.

## 0.10.0

- Fits of large cohorts are much faster. The linear fitted means behind the
  dispersion starts are computed over the workers, once per distinct design
  row, instead of as one dense product on one thread. Results are
  bit-identical.
- Negative-binomial likelihoods, `base_mean`, `base_variance` and size factors
  of a `CountMatrix` are computed over the current worker pool.

## 0.9.3

- CLI: `rsdeseq2 wald-batch` tests several labelled numeric contrasts from one
  fit and writes one table. Every contrast keeps its own filtering and
  adjusted p-values, equal to those of a separate `wald` run.
- Refits after outlier replacement with normalization factors start the
  dispersion search from the factors of the refitted genes, as DESeq2 does,
  instead of those of all genes. Their dispersions, and results that depend
  on them, move towards DESeq2's, usually by less than 1e-5.
- R, `run_merged` and table-only `wald` and `lrt` runs refit only the genes
  whose counts outlier replacement changed when normalization factors (as from
  tximport), control genes or formula sample offsets are used too. All genes
  are still refitted with observation weights or Converged precision.

## 0.9.2

- R: `DESeq()` refits only the genes whose counts outlier replacement changed,
  for the Wald test and the likelihood-ratio test. Every value of the fitted
  object is bit-identical. All genes are still refitted with normalization
  factors, observation weights or `precision = "converged"`.
- CLI: `rsdeseq2 lrt` does the same when it writes the result table alone, as
  `wald` has since 0.9.1.
- `DeseqBuilder::run_merged` returns the final fit, results and replacement
  plan of a run as a `MergedRun`, with the same selected refit.
- R: `results()`, `resultsNames()` and `lfcShrink()` on a fitted `DESeqDataSet`
  verify the stored fit without copying it when no gene was removed or moved.

## 0.9.1

- R: `results()` and `resultsList()` keep a refitted gene's p-value missing
  when a sample in a group too small for replacement is still a Cook's
  outlier, as DESeq2 does. 0.9.0 and earlier reported the p-value. Stored
  Rust queries (`results_for_request_with_replacement`) had the same fault;
  the command line and fresh Rust runs did not.
- Use the original counts when checking whether both sides of a Wald or
  likelihood-ratio contrast are all zero after outlier replacement.
- Report a p-value of one and a log p-value of zero for genes made
  all-zero by replacement, even when no other gene needs refitting.
- Stored Rust queries keep the dispersion and convergence flag of such
  genes, as fresh runs do.
- The CLI and the library reject Wald test and independent-filtering options
  that supplied beta-prior fits do not use, before fitting or touching output
  files. Before, they were ignored.
- `rsdeseq2 wald` refits only the genes whose counts outlier replacement
  changed when it writes the result table alone, releases intermediate
  matrices sooner and reuses gamma terms of repeated small counts. Results
  are bit-identical.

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
- A gene whose counts become all zero after outlier replacement keeps the
  dispersion and convergence flag of its original fit in result tables, as
  DESeq2 reports them; 0.8.0 reported them as missing. No test statistic or
  p-value changes.
- Designs with one to three residual degrees of freedom get the dispersion
  prior variance DESeq2's histogram match aims at, computed exactly instead
  of by quasi-random sampling and a local linear smoother. On 18 recorded
  small designs it equals DESeq2 in 11 and is within 4 steps of its
  1000-point grid in the rest, which is inside the spread DESeq2 shows
  across simulation seeds. Before, such designs could differ from DESeq2 by
  far more (on `airway` with `~ cell + dex`, the dispersions by up to 2.8).
  Designs with four or more residual degrees of freedom do not change.
- apeglm shrinkage adapts its prior scale with the same root search steps as
  apeglm, so the prior equals apeglm's bit for bit. 0.8.0 stopped elsewhere
  inside the search tolerance, and on `airway` its shrunken fold changes
  differed from DESeq2's by up to 4.4e-3 on 535 genes.
- The reference version is DESeq2 1.54.2. Its results equal 1.54.0's on
  every reference, so no numerical result changes.
- R: `DESeq(warnOutliersFraction = 0.01)` warns, with class
  `rsdeseq2_many_outliers`, when more than that fraction of genes have a
  large Cook's distance, and `DESeq(quiet = FALSE)` notes designs with more
  than 50 samples and at most two coefficients, as DESeq2 1.54.2 does.
  `cooks::outlier_rows` counts the rows in Rust.
- R: `lfcShrink(useReplaced = FALSE)` selects the counts for normal and
  apeglm shrinkage, and a warning of class
  `rsdeseq2_replaced_sign_disagreement` lists significant replaced genes
  whose shrunken fold change changes sign, as DESeq2 1.54.1 does.
- Shrinkage warnings are a typed `ShrinkageWarning` with this project's
  own wording instead of strings that reproduced other packages' messages.
  R raises them with the classes `rsdeseq2_<kind>` and
  `rsdeseq2_shrinkage_warning`. The numeric, formula and shrinkage crates
  move to 0.4.0 together because the shrinkage warning fields change type.
- CLI: `--warn-outliers-fraction` (default 0.01) prints the many-outliers
  warning to standard error, and `--help` groups the options by purpose.
- R: each user-facing function group has its own help page with an example,
  and [Moving from DESeq2](docs/from-deseq2.md) lists what differs.
- The crate README examples compile as doctests, docs.rs documents every
  feature, and `CITATION.cff` gives the software citation.
- The published `rsdeseq2` crate leaves out the integration tests, their
  R reference data and the validation tools, which stay in the repository;
  the package shrinks from about 6.7 MB to well under 1 MB.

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
