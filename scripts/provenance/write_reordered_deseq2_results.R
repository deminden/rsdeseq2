#!/usr/bin/env Rscript
# Black-box probe: DESeq2's result table for one contrast with the samples in
# other orders.
#
# Reordering the samples (count columns and design rows together) leaves the
# statistical problem unchanged, so the spread between these tables is DESeq2's
# own floating-point reproducibility. Each table keeps the original gene order
# and the columns of benchmark_gtex_native_wald.R, so it can be compared field
# by field with the original-order reference and with rsdeseq2.
#
# Usage (from the repository root):
#   R_LIBS_USER=<library with DESeq2 1.54.2> Rscript --vanilla \
#     scripts/provenance/write_reordered_deseq2_results.R CONTRAST_DIR OUTPUT_DIR [validated|defaults]
# Writes reversed.tsv and shuffled.tsv (seeded) into OUTPUT_DIR.
suppressPackageStartupMessages({library(DESeq2); library(S4Vectors)})
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("usage: write_reordered_deseq2_results.R CONTRAST_DIR OUTPUT_DIR [validated|defaults]")
settings <- if (length(args) >= 3L) args[[3]] else "validated"
dir.create(args[[2]], showWarnings = FALSE, recursive = TRUE)
ct <- read.delim(file.path(args[[1]], "counts.tsv"), check.names = FALSE)
ds <- read.delim(file.path(args[[1]], "design_matrix.tsv"), check.names = FALSE)
counts <- as.matrix(ct[, -1, drop = FALSE]); storage.mode(counts) <- "integer"; rownames(counts) <- ct[[1]]
design <- as.matrix(ds[, -1, drop = FALSE]); storage.mode(design) <- "double"; rownames(design) <- ds[[1]]
stopifnot(identical(colnames(counts), rownames(design)))

n <- ncol(counts)
set.seed(20261222)
orders <- list(reversed = rev(seq_len(n)), shuffled = sample.int(n))
for (label in names(orders)) {
  order <- orders[[label]]
  dds <- DESeqDataSetFromMatrix(counts[, order], DataFrame(row.names = rownames(design)[order]),
                                design[order, , drop = FALSE])
  if (identical(settings, "validated")) {
    dds <- suppressMessages(DESeq(dds, fitType = "parametric", betaPrior = FALSE,
                                  minReplicatesForReplace = Inf, parallel = FALSE, quiet = TRUE))
    r <- results(dds, name = tail(resultsNames(dds), 1L), cooksCutoff = FALSE, independentFiltering = FALSE)
  } else {
    dds <- suppressMessages(suppressWarnings(DESeq(dds, parallel = FALSE, quiet = TRUE)))
    r <- results(dds, name = tail(resultsNames(dds), 1L))
  }
  write.table(data.frame(gene = rownames(r), dispersion = dispersions(dds), baseMean = r$baseMean,
                         log2FoldChange = r$log2FoldChange, lfcSE = r$lfcSE, stat = r$stat,
                         pvalue = r$pvalue, padj = r$padj),
              file.path(args[[2]], paste0(label, ".tsv")), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}
