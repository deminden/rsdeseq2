# Dispersion starts of a refit after outlier replacement

This spec fixes which genes enter the average of the normalization factors
when genes are refitted after Cook's outlier replacement. It rests on
black-box runs of DESeq2 1.54.2:
[probe script](../../../scripts/provenance/probe_replacement_refit_start.R),
[observations](../observations/replacement_refit_start_deseq2_1542/).

## Background

The moments start of a gene-wise dispersion search scales the mean by one
number shared by all genes, the mean over samples of the inverse column means
of the normalization factors ([algorithms](../../algorithms.md)). The search starts from
the smaller of the rough and the moments estimate and stops at DESeq2's
tolerance, so the start can move the reported dispersion.

## Rule

1. A refit after replacement averages the normalization factors over the
   refitted genes alone. In the probe the gene-wise dispersions `DESeq()`
   reports for all ten refitted genes equal, bit for bit,
   `estimateDispersionsGeneEst()` on a dataset holding only those genes, and
   none equals the same call on all genes (`gene_wise_dispersions.tsv`).
2. Genes that are not fitted, because their counts are all zero or their
   weights fail, do not enter the average.
3. Size factors are shared by all genes, so runs without normalization
   factors are unaffected.

The rule applies whichever rows a refit holds. rsdeseq2 may refit the
affected genes alone or, for inputs aligned with every gene, the complete
matrix; both use this average.

## Size of the effect

With factors that vary up to twentyfold between samples in the refitted genes
and hardly at all in the others, as in the probe, averaging over all genes
changes gene-wise dispersions by up to 2.6%. With simulated length factors on
a GTEx contrast the largest change was 2.9e-6 in dispersion and 1.4e-8 in fold
change.
