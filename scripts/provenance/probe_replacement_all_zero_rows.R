#!/usr/bin/env Rscript
# Black-box probe: what does DESeq() report for a gene whose counts become all
# zero after outlier replacement?
#
# Only DESeq2's exported functions and the objects they return are consulted.
# Counts are simulated with a fixed seed in a 7-versus-7 design. Five genes are
# zero except for one count in the first sample, of increasing size, so that
# replacing that count leaves the row all zero. Each is fitted with replacement
# on (the default) and off, and the table records the dispersion, results
# columns and replacement flags that docs/provenance/specs/replacement_defaults.md
# summarises.
#
# Usage (from the repository root):
#   R_LIBS_USER=<library with DESeq2 1.54.2> \
#     Rscript --vanilla scripts/provenance/probe_replacement_all_zero_rows.R [output-dir]
# Writes into docs/provenance/observations/replacement_all_zero_rows_deseq2_1542 by default.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else
  "docs/provenance/observations/replacement_all_zero_rows_deseq2_1542"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

n_genes <- 400L
n_samples <- 14L
set.seed(20261221)
mean <- exp(runif(n_genes, log(20), log(2000)))
size <- 1 / (0.04 + 2 / mean)
counts <- matrix(rnbinom(n_genes * n_samples, mu = rep(mean, n_samples), size = rep(size, n_samples)),
                 n_genes, n_samples)
single <- c(5L, 20L, 100L, 500L, 5000L)
for (i in seq_along(single)) {
  counts[i, ] <- 0L
  counts[i, 1L] <- single[[i]]
}
storage.mode(counts) <- "integer"
dimnames(counts) <- list(sprintf("g%03d", seq_len(n_genes)), sprintf("s%02d", seq_len(n_samples)))
coldata <- data.frame(condition = factor(rep(c("A", "B"), each = 7L)), row.names = colnames(counts))

fit <- function(...) {
  dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ condition)
  suppressMessages(suppressWarnings(DESeq(dds, quiet = TRUE, ...)))
}
replaced <- fit()
kept <- fit(minReplicatesForReplace = Inf)
res <- results(replaced, name = "condition_B_vs_A")

genes <- seq_along(single)
replace_counts <- assays(replaced)[["replaceCounts"]]
table <- data.frame(
  gene = rownames(replaced)[genes],
  single_count = single,
  replace_flag = mcols(replaced)$replace[genes],
  row_sum_after_replacement = rowSums(replace_counts[genes, , drop = FALSE]),
  all_zero_after = mcols(replaced)$allZero[genes],
  dispersion_replacement_on = dispersions(replaced)[genes],
  dispersion_replacement_off = dispersions(kept)[genes],
  same_dispersion = dispersions(replaced)[genes] == dispersions(kept)[genes],
  beta_converged_on = mcols(replaced)$betaConv[genes],
  base_mean = res$baseMean[genes],
  log2_fold_change = res$log2FoldChange[genes],
  lfc_se = res$lfcSE[genes],
  stat = res$stat[genes],
  pvalue = res$pvalue[genes],
  padj = res$padj[genes]
)
write.table(table, file.path(out, "all_zero_rows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE,
            na = "NA")
session <- data.frame(item = c("R", "DESeq2", "platform"),
                      value = c(R.version.string, as.character(packageVersion("DESeq2")), R.version$platform))
write.table(session, file.path(out, "session.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table)
