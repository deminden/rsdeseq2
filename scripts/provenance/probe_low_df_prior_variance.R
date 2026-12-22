#!/usr/bin/env Rscript
# Black-box probe: DESeq2's dispersion prior variance for designs with one to
# three residual degrees of freedom.
#
# For such designs the help page of estimateDispersionsPriorVar says the expected
# sampling variance of the log dispersion residuals is found by simulation. This
# probe records, for many small designs drawn from the GTEx counts and for the
# airway data, the residuals DESeq2 uses (log dispersion over trend, for
# gene-wise estimates at least 100 times minDisp) and the prior variance it
# returns, so that a reimplementation can be checked case by case. The
# residuals are kept as their histogram over (-10, 10] in bins of 0.5, counted
# as R's hist() counts them, since the prior variance depends on them only
# through that histogram. Only DESeq2's exported functions and the objects they
# return are consulted.
#
# Usage (from the repository root, DESeq2 1.54.2 and airway on the library path):
#   Rscript --vanilla scripts/provenance/probe_low_df_prior_variance.R [output-dir]
# Writes cases.tsv (one row per design, with the 40 bin counts) into
# docs/provenance/observations/low_df_prior_variance_deseq2_1542 by default.
suppressPackageStartupMessages({library(DESeq2); library(SummarizedExperiment)})
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else "docs/provenance/observations/low_df_prior_variance_deseq2_1542"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

hex <- function(x) sprintf("%a", x)
record <- function(name, dds) {
  dds <- suppressMessages(estimateDispersionsFit(estimateDispersionsGeneEst(estimateSizeFactors(dds))))
  m <- mcols(dds)
  keep <- !is.na(m$dispGeneEst) & m$dispGeneEst >= 100 * 1e-8
  residuals <- log(m$dispGeneEst[keep]) - log(m$dispFit[keep])
  inside <- residuals[residuals > -10 & residuals < 10]
  counts <- hist(inside, breaks = seq(-10, 10, by = 0.5), plot = FALSE)$counts
  mm <- model.matrix(design(dds), as.data.frame(colData(dds)))
  data.frame(case = name, samples = ncol(dds), coefficients = ncol(mm),
             residual_df = ncol(dds) - ncol(mm), residuals = length(residuals),
             prior_variance = hex(estimateDispersionsPriorVar(dds)),
             prior_variance_decimal = sprintf("%.17g", estimateDispersionsPriorVar(dds)),
             bin_counts = paste(counts, collapse = ","))
}

rows <- list()
if (requireNamespace("airway", quietly = TRUE)) {
  data("airway", package = "airway", envir = environment())
  airway$dex <- relevel(factor(airway$dex), "untrt"); airway$cell <- factor(airway$cell)
  d <- DESeqDataSet(airway, design = ~ cell + dex)
  rows[[length(rows) + 1L]] <- record("airway_cell_dex", d[rowSums(counts(d)) >= 10, ])
}
ct <- read.delim("results/benchmarks/gtex_mode_contrasts/sex_female_vs_male/counts.tsv", check.names = FALSE)
cm <- as.matrix(ct[, -1]); rownames(cm) <- ct[[1]]; storage.mode(cm) <- "integer"
cm <- cm[rowSums(cm) > 0, ]
set.seed(20261222)
specs <- list(c(3, 1), c(3, 1), c(3, 1), c(4, 2), c(4, 2), c(4, 2), c(5, 3), c(5, 3), c(5, 3),
              c(4, 1), c(4, 1), c(5, 2), c(5, 2), c(6, 3), c(6, 3), c(6, 2), c(7, 3), c(6, 1))
for (i in seq_along(specs)) {
  n <- specs[[i]][[1]]; df <- specs[[i]][[2]]; p <- n - df
  cols <- sample(ncol(cm), n)
  cd <- data.frame(row.names = colnames(cm)[cols], g = factor(rep(c("A", "B"), length.out = n)),
                   b = factor(rep(c("x", "y", "z"), length.out = n)))
  design <- switch(as.character(p), "2" = ~ g, "3" = ~ b, "4" = ~ b + g, "5" = ~ b + g)
  if (ncol(model.matrix(design, cd)) != p) next
  d <- DESeqDataSetFromMatrix(cm[, cols], cd, design)
  d <- d[rowSums(counts(d)) >= 10, ]
  rows[[length(rows) + 1L]] <- record(sprintf("gtex_%02d_n%d_df%d", i, n, df), d)
}
table <- do.call(rbind, rows)
write.table(table, file.path(out, "cases.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
session <- data.frame(item = c("R", "DESeq2", "platform", "RNGkind"),
                      value = c(R.version.string, as.character(packageVersion("DESeq2")), R.version$platform,
                                paste(RNGkind(), collapse = "/")))
write.table(session, file.path(out, "session.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table[, c("case", "residual_df", "residuals", "prior_variance_decimal")])
