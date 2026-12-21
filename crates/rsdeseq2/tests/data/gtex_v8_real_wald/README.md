# GTEx v8 real-data Wald fixture

The source fixture retains all 56,200 gene-count rows and 61 Kidney Cortex
samples from the public GTEx v8 gene-read matrix. The numeric design is
`~ perm_block + condition`, with `conditionB` tested. Original sample IDs,
condition labels and permutation blocks are retained.

The current full reference was generated with R 4.6.2 and DESeq2 1.54.0,
with parametric dispersions, no beta prior, no count replacement, Cook's
cutoff disabled and independent filtering disabled. `source.json` records
versions, source URLs, the upstream matrix hash and dimensions. It came
from a DESeq2 1.54.0 source build; Bioconductor's 1.54.0 and 1.54.2 binaries
both differ from it by at most 4 × 10⁻⁸ relative on knife-edge genes, and
the archive is kept so the compact panel and its analyses stay fixed.

## Routine checks

```bash
cargo test -p rsdeseq2 --test integration gtex_real_wald_parity::
```

The routine Wald fit uses the **512-gene × 61-sample** panel in `compact/`.
Selection covers tails and quantiles of base mean, dispersion, absolute effect,
standard error, test statistic, p-value, maximum count and nonzero sample count;
every reference missingness pattern is represented. Additional background genes
are selected deterministically. `compact/selection.json` records every gene,
selection reasons, original row number and hashes of the four full inputs.

Subsetting changes estimated normalization and the multiple-testing family.
The panel therefore **supplies the original full-cohort size factors and final
dispersions**, and freezes new subset adjusted p-values from R's
`stats::p.adjust(method="BH")`. It does not estimate these from the small panel.
The full replay independently checks size factors across all 56,200 genes.

Both replay sizes check all six result fields, exact gene/sample alignment,
finite values and matching missingness. Absolute error bounds are unchanged:
baseMean/lfcSE/pvalue/padj < 1e-6 and log2FoldChange/stat < 1e-5;
size-factor relative error < 1e-10. The original full reference has no `padj`
column, so its BH oracle is calculated independently from the R p-values.

## Full replay

```bash
python3 scripts/references/stage_gtex_full_fixture.py --fetch
cargo test -p rsdeseq2 --test integration gtex_real_wald_parity::full_gtex_ \
  -- --ignored --nocapture
```

These checks fit every original gene and estimate normalization. The
Parity workflow restores the count table from a pinned Git revision, expands
the tracked reference archive and verifies both SHA-256 hashes against the
compact manifest. Run
the same staging command before generating the eleven benchmark contrasts.
See the [contrast generation procedure](../../../../../docs/reproducibility.md#generate-biological-and-random-gtex-contrasts). The compact fixed-dispersion test does not
replace native dispersion, optimizer, weighted, local-fit or full-contrast gates.

## Reproduce the panel and optimizer oracles

From the repository root, using the pinned reference environment:

```bash
python3 scripts/references/generate_gtex_compact_fixture.py --rscript /path/to/Rscript
/path/to/Rscript --vanilla scripts/references/generate_gtex_optim_reference.R "$PWD"
```

The optimizer generator freezes six independent `stats::optim` cases: three
GTEx dispersion/effect/expression extremes in both objective-only compatibility
and analytic-gradient modes. Counts, design, normalization, starting values,
bounds, controls and R answers are checked in under
`crates/rsdeseq2/src/glm/irls/fixtures/`, so no neighboring repository is required.

To redownload upstream data and recreate the full references:

```bash
python3 scripts/references/generate_gtex_real_wald_fixture.py --rscript /path/to/Rscript
```

This caches the 875 MiB compressed upstream matrix under `target/`. Reference
generation requires DESeq2 1.54.0, jsonlite and BiocManager. The tracked
reference archive captures the 1.54.0 results on R 4.6.2. Refresh the
compact results with `--selection-manifest` to retain the same 512 genes.
The numerical reference and compressed archive are inputs to the Rust checks.
