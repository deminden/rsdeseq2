# Pinned independent R environment

The environment JSON specifies R, Bioconductor and reference-package versions.
The source TSV pins package source URLs and hashes. The 2026-12-01 lock
uses DESeq2 1.54.0 and keeps the existing versions for the other packages
so comparisons can isolate the DESeq2 update. The 0.7.0 release record
identifies the environment used for historical measurements.

Install/check through `scripts/environment/install_r_reference.py` and its R
helper. CI caches include both lock files and the installer implementations.
Benchmark outputs and validation measurements belong in `docs/data/`, not here.
