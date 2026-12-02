# rsdeseq2 0.8.0

* DESeq2 1.54.0 is the reference for the default Compatible precision.
  Use `DESeq(precision = "converged")` for numerical validation and
  investigating unusual fits.
* Use `results(logProbabilities = TRUE)` to return natural log p-values
  and adjusted p-values, including when ordinary p-values underflow.
* Bundle version 0.3.0 of the Rust numerical, formula and shrinkage crates.
