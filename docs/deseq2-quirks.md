# DESeq2 compatibility quirks

Compatible targets DESeq2 1.54.2, whose results equal 1.54.0. These behaviours are recorded through
reference runs, with the Rust implementation and its regression checks listed
below. [Compatibility measurements](reports/precision-deseq2-1.54.0.md)

| Behaviour | Reference workflow | Rust location | Regression check |
| --- | --- | --- | --- |
| In repeated weighted gene-wise dispersion fits, samples come from the active gene and the weights come from the same compact row in the original sequence of expressed genes. Rust preserves this pairing when some rows stop refitting. | `estimateDispersionsGeneEst()` | `crates/rsdeseq2/src/dispersion/gene_est/implementation/estimate.rs` | `tests/observation_weights.rs`, golden `wald_weights` and `lrt_weights` |
| Geometric means for ratio and poscounts size factors use a compensated sum of logs to reproduce the observed `rowMeans(log(x))` accuracy and optimizer routes near a boundary. | `estimateSizeFactorsForMatrix()` | `crates/rsdeseq2/src/normalization.rs` | `tests/size_factors.rs`, GTEx compact panel |
| Local VST uses the mean of inverse size factors when normalization factors are supplied. | `varianceStabilizingTransformation()` with a local trend | `crates/rsdeseq2/src/transform/vst.rs` | `tests/transform.rs` |
| Cook's replacement refits combine the replaced counts with the original normalization. | `DESeq()` with Cook's replacement | `crates/rsdeseq2/src/core/implementation/builder/workflows/replacement.rs` | `tests/replacement_execution.rs` |
| With several hundred samples, the final dispersion search can jump to its lower bound (1e-8) in its first step and stop there, far below the gene's own estimate. `compatible` reproduces this and warns; `converged` does not have it. | `estimateDispersionsMAP()` | `crates/rsdeseq2/src/diagnostics.rs` | `tests/cli/fit_warnings.rs`, [report](reports/covariate-scaling-0.11.0.md) |
| Numeric covariates in raw units can stop the coefficient fit before it converges, and move statistics by up to 20. `compatible` reproduces this and warns; `converged` does not have it. | `nbinomWaldTest()` | `crates/rsdeseq2/src/diagnostics.rs` | `tests/cli/fit_warnings.rs`, [report](reports/covariate-scaling-0.11.0.md) |

## Where the default differs from DESeq2

| Behaviour | DESeq2 1.54.2 | rsdeseq2 default | Reproduce DESeq2 with |
| --- | --- | --- | --- |
| Cox-Reid determinant outside the double range, in designs with about 80 coefficients or more, such as 80 pairs | Continues with an infinite adjustment. Gene-wise dispersions move by up to 7% at 80 to 120 pairs; at 150 pairs and more some are 27 or higher although the true value is 0.1 | Computes the logarithm of the determinant from its pivots | `--precision deseq2`, R's `precision = "deseq2"` or `CoxReidDeterminant::Deseq2` |

Within the double range both give the same result.
[Spec and measurements](provenance/specs/cox_reid_determinant_range.md)
· Regression check: `tests/cox_reid_determinant_range.rs`
