# rsdeseq2 current state

The working version is 0.8.0. The current published release is 0.7.0.
The crate, CLI and R package use the same Rust analysis pipeline.
[0.8.0 notes](releases/0.8.0.md) · [0.7.0 release record](releases/0.7.0.md)
· [Supported workflows](native-supported-contract.md)
· [Provenance ledger](provenance/ledger.md)

The Portable profile is the basis for release precision measurements.
The 0.8.0 comparisons use DESeq2 1.54.0 across eleven GTEx Wald
contrasts, including a matched 0.7.0 release baseline.
[DESeq2 1.54.0 comparison](reports/precision-deseq2-1.54.0.md)
· [Validation procedure](testing-parity.md)

Compatible is the 0.8.0 default and targets DESeq2 1.54.0 stopping
behavior. Converged is an opt-in mode that solves the estimating
equations to tighter tolerances. The matched-input reports cover
dispersion, coefficients and trend fitting. [Dispersion](reports/precision-dispersion-0.8.0.md)
· [Coefficients](reports/precision-glm-0.8.0.md)
· [Trend](reports/precision-trend-0.8.0.md)
· [Truncated moments](reports/precision-truncated-normal-0.8.0.md)
· [Mixture weights](reports/precision-mixture-0.8.0.md)
· [Posterior modes](reports/precision-apeglm-0.8.0.md)

The typed pipeline shares the fit stages between the original analysis
and Cook's replacement. The 0.8.0 plan records the compatibility and
validation decisions. [Pipeline design](design/pipeline.md)
· [0.8.0 plan](plans/0.8.0.md) · [Development guide](development.md)
