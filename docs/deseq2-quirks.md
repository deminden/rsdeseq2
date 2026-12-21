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
