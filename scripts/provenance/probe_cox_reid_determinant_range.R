#!/usr/bin/env Rscript
# Black-box probe: what does DESeq() report when the determinant in the
# Cox-Reid adjustment overflows or underflows?
#
# Only DESeq2's exported functions and the objects they return are consulted.
# Paired designs (~ pair + condition) are simulated with fixed seeds and a true
# dispersion of 0.1. The mean trend keeps the trend fit out of the comparison.
# docs/provenance/specs/cox_reid_determinant_range.md summarises the result.
#
# Usage (from the repository root):
#   R_LIBS_USER=<library with DESeq2 1.54.2> \
#     Rscript --vanilla scripts/provenance/probe_cox_reid_determinant_range.R [output-dir]
# Writes into docs/provenance/observations/cox_reid_determinant_range_deseq2_1542
# by default: counts and DESeq2 values for each design, and session.tsv.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else
  "docs/provenance/observations/cox_reid_determinant_range_deseq2_1542"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
number <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))

probe <- function(pairs, scale, genes, seed) {
  set.seed(seed)
  mean <- scale * exp(rnorm(genes, 0, 1.2))
  subject <- exp(matrix(rnorm(genes * pairs, 0, 0.3), genes, pairs))
  mu <- mean * cbind(subject, subject)
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 10), genes)
  storage.mode(counts) <- "integer"
  samples <- c(paste0("r", seq_len(pairs)), paste0("t", seq_len(pairs)))
  dimnames(counts) <- list(paste0("g", seq_len(genes)), samples)
  info <- data.frame(row.names = samples, pair = factor(rep(seq_len(pairs), 2)),
                     condition = factor(rep(c("r", "t"), each = pairs)))
  dds <- DESeq(DESeqDataSetFromMatrix(counts, info, ~ pair + condition),
               fitType = "mean", quiet = TRUE)
  result <- results(dds, name = "condition_t_vs_r")
  row <- mcols(dds)
  name <- sprintf("pairs%d_mean%g", pairs, scale)
  write.table(data.frame(gene = rownames(counts), counts), quote = FALSE, sep = "\t",
              row.names = FALSE, file.path(out, paste0(name, "_counts.tsv")))
  values <- data.frame(
    gene = rownames(counts), dispGeneEst = number(row$dispGeneEst),
    dispFit = number(row$dispFit), dispMAP = number(row$dispMAP),
    dispersion = number(row$dispersion), log2FoldChange = number(result$log2FoldChange),
    lfcSE = number(result$lfcSE), pvalue = number(result$pvalue))
  write.table(values, quote = FALSE, sep = "\t", row.names = FALSE,
              file.path(out, paste0(name, "_deseq2.tsv")))
  cat(sprintf("%s: final dispersions %s\n", name,
              paste(signif(quantile(row$dispersion), 3), collapse = " ")))
}
# The seeds are chosen so that the determinant leaves the double range during the
# search for at least one gene of every design but the first.
probe(60, 500, 10, 33)
probe(80, 500, 10, 33)
probe(90, 5, 10, 1)
probe(150, 500, 6, 20261223)
writeLines(c("item\tvalue", paste0("R\t", getRversion()),
             paste0("DESeq2\t", packageVersion("DESeq2")),
             paste0("platform\t", R.version$platform)), file.path(out, "session.tsv"))
