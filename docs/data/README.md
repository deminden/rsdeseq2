# Numerical evidence and active validation inputs

This directory contains records and inputs used by validation tools:

- `ci_0.5.0.json`: archived 0.5.0 run/job identities and downloaded log hashes.
- `native_sqp_warning_native_*` and `gtex_comparison_provenance.json`: the historical
  eleven-contrast original-DESeq2 precision/time/RSS comparison and its provenance.
- `review_fixes_2026-11-12_R.tsv` and `r_workflow_provenance.json`: complete R payload
  checks, measured workflow costs and their original source/measurement scope.
- `gtex_dispersion_reference_sha256.tsv`, `gtex_dispersion_improvement.tsv` and
  `release_0.4.0_gtex_*`: unchanged input/reference, precision and export acceptance gates.
- `release_0.7.0_gtex_*` records the release's eleven-contrast Portable precision
  and result hashes and the paired single-worker benchmark.
- `precision_oracle_panel.tsv` and `precision_oracle.jsonl.gz` contain the
  frozen 2,000-gene selection and arbitrary-precision solutions. The first
  compressed JSON line records inputs and precisions. Each subsequent line
  gives one gene–contrast case.
- `precision_reference_stages.tar.gz` preserves the DESeq2 1.52.0 black-box
  stage observations used to condition the oracle and compare matched inputs.
- `precision_three_way.tsv` and `precision_routes.tsv` record the baseline
  stage errors and per-gene route comparisons. [Precision report](../reports/precision-baseline-0.7.0.md)
- `precision_attribution.tsv` records each stage's contribution to the
  p-value gap by contrast and across the panel.
- `wald_frozen_worst100_r461.tsv`: fixed genes/columns for the hard-row scorer.

Names, generation versions and hashes identify the recorded observations and
accepted inputs. They do not claim a fresh timing run for a different binary.
These records are distinct from operational environment locks in
[`config/r-reference/`](../../config/r-reference/) and test fixtures under the crates/R package.
