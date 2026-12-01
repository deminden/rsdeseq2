# rsdeseq2 current state

The current release is 0.7.0. Rust owns the numerical routines, and the
crate, CLI and R package expose the supported analyses. The workspace
contains the statistical core and the numerical, formula, shrinkage and
collation crates. [Release notes](releases/0.7.0.md)
· [Supported workflows](native-supported-contract.md)
· [Provenance ledger](provenance/ledger.md)

The Portable profile is the basis for release precision measurements.
The 0.7.0 baseline covers eleven GTEx Wald contrasts against DESeq2 1.52.0,
paired single-worker timings, and the arbitrary-precision comparison
prepared for 0.8.0. [Precision baseline](reports/precision-baseline-0.7.0.md)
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

The approved pipeline design and the 0.8.0 plan describe the remaining
architecture, public API and validation work. [Pipeline design](design/pipeline.md)
· [0.8.0 plan](plans/0.8.0.md) · [Development guide](development.md)

The historical hardening work log is preserved at the 0.7.0 release
revision. [Archived work log](https://github.com/deminden/rsdeseq2/blob/98c8ac95b1a5bdcdf9154bb09191a9cc921458ad/docs/reports/hardening-progress.md)
