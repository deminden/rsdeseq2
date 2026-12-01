# Dispersion precision in 0.8.0

The Converged dispersion solver passed the matched-input gate on all 1,868
fitted GTEx panel cases. Each run used the frozen preliminary means,
design, trend and prior. Maximum relative error against the 80- and
96-digit oracle was 7.40 × 10⁻¹⁴ for gene-wise dispersion and
3.84 × 10⁻¹⁴ for MAP dispersion. All bound and interior routes agreed with
the oracle. The search found no case with multiple stationary points in
this replay. Outputs were byte-identical at one and four workers on macOS.
The Portable golden panels also matched on Linux arm64, Linux x86-64
under QEMU and macOS x86-64 under Rosetta. The Windows library cross-check
passed. [Platform validation](../testing-parity.md#080-validation)
[Matched-input measurements](../data/precision_dispersion_root_accuracy.tsv)

The three gamma-family differences passed a two-ULP gate on 4,356
high-precision cases. For count and mean both 1 at log dispersion −25,
the score was negative and agreed with the oracle to 12 digits.
[Gamma-family specification](../provenance/specs/gamma_differences.md)
· [Root specification](../provenance/specs/bracketed_root.md)
· [Provenance ledger](../provenance/ledger.md)

## End-to-end precision

The eleven-contrast reports compare Compatible and Converged fits with
DESeq2 1.54.0. The Converged report separates differences from gene-wise
and final dispersions, the fitted covariance, and p-value adjustment.
[Precision and significance checks](precision-deseq2-1.54.0.md)
