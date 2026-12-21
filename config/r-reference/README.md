# Pinned independent R environment

The environment JSON specifies R, Bioconductor and reference-package versions.
The source TSV pins package source URLs and hashes. The lock uses
R 4.6.2 and DESeq2 1.54.2. On macOS arm64 the reference DESeq2 is the
Bioconductor binary named in the environment JSON; install it with
`scripts/environment/install_reference_binary.py` after the source lock.

Install/check through `scripts/environment/install_r_reference.py` and its R
helper. CI caches include both lock files and the installer implementations.
Benchmark outputs and validation measurements belong in `docs/data/`, not here.
