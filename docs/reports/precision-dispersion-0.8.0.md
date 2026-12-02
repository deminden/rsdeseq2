# Dispersion precision in 0.8.0

The Converged dispersion solver passed the matched-input gate on all 1,868
fitted GTEx panel cases. Each run used the frozen preliminary means,
design, trend and prior. Maximum relative error against the 80- and
96-digit oracle was 7.40 × 10⁻¹⁴ for gene-wise dispersion and
4.20 × 10⁻¹⁴ for MAP dispersion. All bound and interior routes agreed with
the oracle. The search found no case with multiple stationary points in
this replay. Outputs were byte-identical at one and four workers on macOS.
The Portable manifests also match on Linux arm64, Linux x86-64 under
QEMU and macOS x86-64 under Rosetta. The Windows library cross-check
passed. [Platform validation](../testing-parity.md#080-validation)
[Matched-input measurements](../data/precision_dispersion_root_accuracy.tsv)

The three gamma-family differences passed a two-ULP gate on 4,356
high-precision cases. For count and mean both 1 at log dispersion −25,
the score was negative and agreed with the oracle to 12 digits.
[Gamma-family specification](../provenance/specs/gamma_differences.md)
· [Root specification](../provenance/specs/bracketed_root.md)
· [Provenance ledger](../provenance/ledger.md)

## MAP refinement

Converged uses the bracket's score slope to combine the gene-wise
estimate and the fitted trend for the first refinement trial. It keeps
the grid, bounds and rounding checks. On the matched-input panel, this
reduced the MAP score evaluations from 129,703 to 110,687. The median
fell from 75 to 64 and every fitted route agreed with the oracle.

| MAP relative error | Midpoint | Secant-guided start |
| --- | ---: | ---: |
| Median | 3.84 × 10⁻¹⁵ | 3.28 × 10⁻¹⁵ |
| 99th percentile | 2.88 × 10⁻¹⁴ | 2.62 × 10⁻¹⁴ |
| Maximum | 3.84 × 10⁻¹⁴ | 4.20 × 10⁻¹⁴ |

On the compact GTEx fixture, the median paired Converged time fell by
4.3–6.7% across weighted and unweighted fits at one and four workers.
The eleven alternating pairs per setting used Portable release builds
and baseline `95e12860`. All Compatible result and diagnostic fields
matched bitwise, and every Compatible 95% timing interval included
one. Maximum peak RSS was 8.19 MiB before and 8.22 MiB after.
[Paired timings](../data/precision_0.8.0_map_start_timings.tsv)
· [Oracle comparison](../data/precision_0.8.0_map_start_oracle.tsv)

The full four-worker replay covered 534,918 nonzero gene–contrast
cases. The MAP score-evaluation count fell from 35,223,797 to
30,270,519. The median fell from 72 to 62 and the 99th percentile
from 79 to 76. The maximum was 82 in both runs. Preliminary means,
trend and prior fields, dispersion routes and significance decisions
matched the immediate baseline on all eleven contrasts.

The GLM fallback for `condition_blocked/ENSG00000224808.1` reported
convergence after 13 optimizer iterations. The midpoint fit ended
after 122 without reporting convergence. Its p-value and adjusted
p-value retained their exact values. Every other GLM convergence flag
and every IRLS or fallback route matched.

The largest output changes included two `sex_female_vs_male` fits
outside the frozen panel. At matched dispersions, the 96-digit oracle
gave relative standard-error differences of 6.24 × 10⁻¹⁰ before and
6.13 × 10⁻¹⁰ after for `ENSG00000225117.1`, and 5.58 × 10⁻¹⁰ before
and 5.69 × 10⁻¹⁰ after for `ENSG00000241859.6`.

## End-to-end precision

The eleven-contrast reports compare Compatible and Converged fits with
DESeq2 1.54.0. The Converged report separates differences from gene-wise
and final dispersions, the fitted covariance, and p-value adjustment.
[Precision and significance checks](precision-deseq2-1.54.0.md)
