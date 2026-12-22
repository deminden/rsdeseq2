#!/usr/bin/env Rscript
# Black-box probe: how much does DESeq2's own answer move when the samples of
# one contrast are given in a different order?
#
# Reordering samples (count columns and design rows together) leaves the
# statistical problem unchanged; only the order of floating-point operations
# differs. Each order is fitted with the validated settings of the GTEx
# comparison (parametric trend, no replacement, no masking or filtering), and
# each result is compared with the original order. Only DESeq2's exported
# functions and the objects they return are consulted.
#
# Usage (from the repository root):
#   R_LIBS_USER=<library with DESeq2 1.54.2> Rscript --vanilla \
#     scripts/provenance/probe_sample_order_sensitivity.R CONTRAST_DIR GENE [output-dir]
# Writes sample_order_<contrast>.tsv (one row per order) into
# docs/provenance/observations/sample_order_deseq2_1542 by default.
suppressPackageStartupMessages({library(DESeq2); library(S4Vectors)})
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("usage: probe_sample_order_sensitivity.R CONTRAST_DIR GENE [output-dir]")
contrast_dir <- args[[1]]
gene <- args[[2]]
out <- if (length(args) >= 3L) args[[3]] else "docs/provenance/observations/sample_order_deseq2_1542"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

ct <- read.delim(file.path(contrast_dir, "counts.tsv"), check.names = FALSE)
ds <- read.delim(file.path(contrast_dir, "design_matrix.tsv"), check.names = FALSE)
counts <- as.matrix(ct[, -1, drop = FALSE]); storage.mode(counts) <- "integer"; rownames(counts) <- ct[[1]]
design <- as.matrix(ds[, -1, drop = FALSE]); storage.mode(design) <- "double"; rownames(design) <- ds[[1]]
stopifnot(identical(colnames(counts), rownames(design)), gene %in% rownames(counts))

fit <- function(order) {
  dds <- DESeqDataSetFromMatrix(counts[, order], DataFrame(row.names = rownames(design)[order]),
                                design[order, , drop = FALSE])
  dds <- suppressMessages(DESeq(dds, fitType = "parametric", betaPrior = FALSE,
                                minReplicatesForReplace = Inf, parallel = FALSE, quiet = TRUE))
  res <- results(dds, name = tail(resultsNames(dds), 1L), cooksCutoff = FALSE,
                 independentFiltering = FALSE)
  list(map = mcols(dds)$dispMAP, iter = mcols(dds)$dispIter, padj = res$padj, pvalue = res$pvalue)
}

n <- ncol(counts)
set.seed(20261221)
orders <- list(original = seq_len(n), reversed = rev(seq_len(n)),
               random1 = sample.int(n), random2 = sample.int(n), random3 = sample.int(n))
reference <- fit(orders$original)
row <- match(gene, rownames(counts))
largest <- function(a, b) {
  keep <- is.finite(a) & is.finite(b)
  if (any(keep)) max(abs(a[keep] - b[keep])) else NA_real_
}
table <- do.call(rbind, lapply(names(orders), function(label) {
  got <- if (identical(label, "original")) reference else fit(orders[[label]])
  rel <- abs(got$map - reference$map) / abs(reference$map)
  data.frame(
    order = label,
    gene = gene,
    gene_dispMAP = sprintf("%.17g", got$map[row]),
    gene_dispIter = got$iter[row],
    gene_padj = sprintf("%.17g", got$padj[row]),
    genes_dispMAP_changed = sum(rel > 0, na.rm = TRUE),
    genes_dispMAP_rel_above_1e_9 = sum(rel > 1e-9, na.rm = TRUE),
    max_abs_dispMAP_change = largest(got$map, reference$map),
    max_abs_pvalue_change = largest(got$pvalue, reference$pvalue),
    max_abs_padj_change = largest(got$padj, reference$padj)
  )
}))
name <- basename(normalizePath(contrast_dir))
write.table(table, file.path(out, sprintf("sample_order_%s.tsv", name)), sep = "\t",
            quote = FALSE, row.names = FALSE)
session <- data.frame(item = c("R", "DESeq2", "platform", "BLAS"),
                      value = c(R.version.string, as.character(packageVersion("DESeq2")),
                                R.version$platform, extSoftVersion()[["BLAS"]]))
write.table(session, file.path(out, "session.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table)
