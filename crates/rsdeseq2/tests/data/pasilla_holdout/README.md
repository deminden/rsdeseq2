# Independent Pasilla validation panel

This fixture uses 2,048 genes from all seven samples in `pasilla` 1.40.0, provided by
Wolfgang Huber and Alejandro Reyes. The original experiment is Brooks et al.,
"Conservation of an RNA regulatory map between Drosophila and mammals",
Genome Research 21(2):193–202 (2011), PMID 20921232.

The source package declares `License: LGPL`. Download the counts and design
separately for validation from the repository root:

```sh
python3 scripts/references/fetch_pasilla_validation.py
```

The source archive contains the original data, license metadata and processing
context.
https://bioconductor.org/packages/3.23/data/experiment/src/contrib/pasilla_1.40.0.tar.gz

The archive SHA-256, expression strata and fixed selection rule are recorded in
`provenance.json`. Selection uses expression and gene IDs.
The model adjusts for single-read/paired-end library type and tests treatment.
The LRT removes treatment while retaining library type.

Generate the Wald and LRT references with DESeq2 1.54.0 in the pinned
`deseq2-r462-native` environment described in `R-session.txt`:

```sh
Rscript scripts/references/generate_pasilla_reference.R crates/rsdeseq2/tests/data/pasilla_holdout
```

To reconstruct the counts and design from the recorded source archive, run
`scripts/references/generate_pasilla_validation.py` with that archive and a
fresh output directory.

Keep the independent references unchanged when evaluating a candidate. Use the
holdout at acceptance; do not tune individual optimisation candidates against it.
