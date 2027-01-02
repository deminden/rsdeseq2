# rsdeseq2 overview

The Rust crate, CLI and R package use the same analysis pipeline and the
same defaults, including Cook's outlier replacement and refitting.
[0.14.4 release notes](releases/0.14.4.md)
· [Supported workflows](native-supported-contract.md)
· [Provenance ledger](provenance/ledger.md)

The Portable profile is the basis for release precision measurements.
The reference is DESeq2 1.54.2, whose results equal 1.54.0's on every
reference fixture. The eleven-contrast GTEx comparison was measured for
0.8.0 against 1.54.0; 0.9.0 gives byte-identical result and diagnostic
tables for those contrasts. Against DESeq2 1.54.2 run on the same samples in
two other orders, no field's largest difference over the eleven contrasts is
bigger for rsdeseq2 than for DESeq2 against itself. The `airway` data are a
second dataset, where the two agree to 2e-6 apart from ashr shrinkage.
[DESeq2 comparison](reports/precision-deseq2-1.54.0.md)
· [Reordering and airway checks](../README.md#validation)
· [Validation procedure](testing-parity.md)
· [Benchmarks](benchmarks.md)

Compatible is the default for routine analyses. Converged is an opt-in
mode for numerical validation and investigating unusual fits; it takes
about eight times as long. The matched-input reports from 0.8.0 cover
dispersion, coefficients and trend fitting. [Dispersion](reports/precision-dispersion-0.8.0.md)
· [Coefficients](reports/precision-glm-0.8.0.md)
· [Trend](reports/precision-trend-0.8.0.md)
· [Truncated moments](reports/precision-truncated-normal-0.8.0.md)
· [Mixture weights](reports/precision-mixture-0.8.0.md)
· [Posterior modes](reports/precision-apeglm-0.8.0.md)

Transcript-level analysis has edgeR 5.0.1 as its reference for overdispersions and
usage statistics. [Guide](transcripts.md)
· [Comparison with edgeR](reports/transcripts-0.14.0.md)

The typed pipeline shares fit stages between the original analysis
and Cook's replacement. [Pipeline design](design/pipeline.md)
· [Development guide](development.md)
