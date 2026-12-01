# Repository instructions

## Performance and validation

- Use the compact GTEx fixture for routine speed checks. For a change that
  the compact fixture does not exercise, use the smallest representative
  workload. Alternate baseline and candidate runs with matching build and
  worker settings.
- Run the full GTEx cohort only at the end of a major development phase or
  during release validation. Benchmark the combined changes at that
  checkpoint and record wall time, peak RSS and numerical results.
