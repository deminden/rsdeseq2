# rsdeseq2 0.14.4

* Updated numerical dependencies. No change in the R functions or their results.

# rsdeseq2 0.14.3

* Updated dependencies. No change in the R functions or their results.
* Tested with the development version of R 4.7.

# rsdeseq2 0.14.2

* Updated numerical dependencies. Results are bit-identical.

# rsdeseq2 0.14.1

* No change in the R functions or their results.

# rsdeseq2 0.14.0

* `differentialUsageRust()` is several times faster and more precise. Its statistics
  change by 1e-11 or less; no other result changes.

# rsdeseq2 0.13.0

* `DESeq()`, `vst()`, `varianceStabilizingTransformation()` and `rlog()` now use the
  average transcript lengths of a dataset from `DESeqDataSetFromTximport()`, as
  DESeq2 does. Before, they ignored them without a message unless
  `estimateSizeFactors()` had been called. Rerun such analyses.
* Transcript-level analysis: `DESeqDataSetFromTranscriptsRust()` divides transcript
  counts by their quantification uncertainty, and `differentialUsageRust()` tests
  differential transcript usage. `rtaOverdispersionRust()`,
  `dividedCountsRust()` and `lengthFactorsRust()` work on matrices.

# rsdeseq2 0.12.0

* `DESeq()` is faster with every design, most of all on large cohorts and with
  `precision = "converged"`. Results are bit-identical.

# rsdeseq2 0.11.0

* `DESeq()` warns when statistics can be wrong, with the classes
  `rsdeseq2_unscaled_covariates`, `rsdeseq2_not_converged` and
  `rsdeseq2_overshot_dispersions`. DESeq2 has the same problems, so the results
  themselves do not change.
* `DESeq()` is faster on large datasets in which some genes need the slower
  second fit, when `nproc` is above one. Results are bit-identical.

# rsdeseq2 0.10.1

* `DESeq()` no longer stops on designs with about 80 coefficients or more, such
  as large paired designs. DESeq2's dispersions can be wrong there; the default
  computes them correctly, and the new `precision = "deseq2"` reproduces
  DESeq2. Other results are unchanged.

# rsdeseq2 0.10.0

* `DESeq()` is much faster on datasets with hundreds of samples, most of all
  with `nproc` above one. Results are bit-identical to 0.9.3's.

# rsdeseq2 0.9.3

* `DESeq()` refits only the genes changed by outlier replacement when the
  dataset has normalization factors, for example from tximport. Fits with
  observation weights or `precision = "converged"` still refit every gene.
* Those refits start the dispersion search from the normalization factors of
  the refitted genes, as DESeq2 does. Dispersions of refitted genes, and
  results that depend on them, move towards DESeq2's, usually by less than
  1e-5. Results without normalization factors are unchanged.

# rsdeseq2 0.9.2

* `DESeq()` is faster on data with outlier counts: after replacing them it
  refits only the genes whose counts changed, for the Wald test and the
  likelihood-ratio test. Results are bit-identical. Fits with normalization
  factors, observation weights or `precision = "converged"` still refit every
  gene.
* `results()`, `resultsNames()` and `lfcShrink()` on a fitted `DESeqDataSet`
  check the stored fit without copying it.

# rsdeseq2 0.9.1

* `results()` and `resultsList()` leave the p-value of a refitted gene missing
  when a sample in a group too small for outlier replacement is still a Cook's
  outlier, as DESeq2 does. Earlier versions reported the p-value, which could
  call such a gene significant. Rerun `results()` for designs that mix groups
  of at least seven samples with smaller ones.
* Contrasts between groups without counts use the original counts, and genes
  made all zero by replacement always get a p-value of one.

# rsdeseq2 0.9.0

* DESeq2 1.54.2 is the reference version. Its results equal 1.54.0's on
  every reference fixture.
* Designs with one to three residual degrees of freedom get the dispersion
  prior variance that DESeq2's simulation estimates, computed exactly, and
  `lfcShrink(type = "apeglm")` adapts its prior scale exactly as apeglm does.
  Both bring results closer to DESeq2's.
* `DESeq()` warns, with class `rsdeseq2_many_outliers`, when more than
  `warnOutliersFraction` (default 0.01) of the genes with non-zero counts
  have an outlier, and notes designs with more than 50 samples and at most
  two coefficients. `quiet = TRUE` hides the note.
* `lfcShrink(useReplaced = FALSE)` chooses between the original and the
  outlier-replaced counts for normal and apeglm shrinkage. A warning of class
  `rsdeseq2_replaced_sign_disagreement` lists significant replaced genes whose
  shrunken fold change changes sign.
* Shrinkage warnings use this package's own wording and carry the classes
  `rsdeseq2_<kind>` and `rsdeseq2_shrinkage_warning`.
* `DESeq()`, `results()`, `lfcShrink()` and the transformations each have a
  help page with a runnable example and a list of the arguments that differ
  from DESeq2.
* Bundle `rsdeseq2` 0.9.0 and version 0.4.0 of the Rust numerical, formula and
  shrinkage crates.

# rsdeseq2 0.8.0

* DESeq2 1.54.0 is the reference for the default Compatible precision.
  Use `DESeq(precision = "converged")` for numerical validation and
  investigating unusual fits.
* Use `results(logProbabilities = TRUE)` to return natural log p-values
  and adjusted p-values, including when ordinary p-values underflow.
* Bundle version 0.3.0 of the Rust numerical, formula and shrinkage crates.
