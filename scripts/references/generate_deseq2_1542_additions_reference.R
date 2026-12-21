#!/usr/bin/env Rscript
# DESeq2 1.54.2 reference for the diagnostics and shrinkage option added in
# 1.54.1 and 1.54.2 (docs/provenance/specs/deseq2_1542_additions.md).
#
# Usage (from the repository root):
#   Rscript --vanilla scripts/references/generate_deseq2_1542_additions_reference.R FRESH_OUTPUT_JSON
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE)
if (length(args) != 1L || file.exists(args[[1L]])) stop("usage: FRESH_OUTPUT_JSON")
stopifnot(getRversion() == "4.6.2", as.character(packageVersion("DESeq2")) == "1.54.2")

simulate <- function(n_genes, n_samples, seed, outliers) {
  set.seed(seed)
  mean <- exp(runif(n_genes, log(20), log(2000)))
  size <- 1 / (0.04 + 2 / mean)
  counts <- matrix(rnbinom(n_genes * n_samples, mu = rep(mean, n_samples), size = rep(size, n_samples)),
                   n_genes, n_samples)
  for (g in seq_len(outliers)) counts[g, 1L] <- as.integer(round(60 * mean[g]))
  dimnames(counts) <- list(sprintf("g%03d", seq_len(n_genes)), sprintf("s%02d", seq_len(n_samples)))
  storage.mode(counts) <- "integer"
  counts
}
groups <- function(n) data.frame(group = factor(rep(c("a", "b"), length.out = n)),
                                  row.names = sprintf("s%02d", seq_len(n)))
warnings_of <- function(expr) {
  seen <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, conditionMessage(w)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = value, warned = length(seen) > 0L)
}
matrix_rows <- function(m) unname(lapply(seq_len(nrow(m)), function(i) unname(m[i, ])))

# Outlier fraction: 4 and 5 planted outliers of 400 genes, 3 versus 3.
outlier_cases <- lapply(c(4L, 5L), function(k) {
  counts <- simulate(400L, 6L, 506L + k, k)
  run <- warnings_of(DESeq(DESeqDataSetFromMatrix(counts, groups(6L), ~ group), quiet = TRUE))
  list(name = sprintf("outliers_%d", k), counts = matrix_rows(counts), many_outliers_warning = run$warned)
})

# Shrinkage of replaced genes: six genes where an outlier in group a hides
# that group b is higher.
n <- 16L
counts <- simulate(400L, n, 702L, 0L)
b <- groups(n)$group == "b"
for (g in 1:6) {
  base <- 200 * g
  counts[g, ] <- as.integer(ifelse(b, 1.6 * base, base))
  counts[g, which(!b)[1L]] <- as.integer(base * 80)
}
dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(counts, groups(n), ~ group), quiet = TRUE))
res <- results(dds, name = "group_b_vs_a")
shrink <- list()
for (type in c("normal", "apeglm")) for (use in c(FALSE, TRUE)) {
  run <- warnings_of(lfcShrink(dds, coef = 2, type = type, res = res, quiet = TRUE, useReplaced = use))
  shrink[[length(shrink) + 1L]] <- list(type = type, use_replaced = use,
    log2_fold_change = sprintf("%.17g", run$value$log2FoldChange),
    sign_warning = run$warned)
}
jsonlite::write_json(list(
  source = list(R = as.character(getRversion()), DESeq2 = as.character(packageVersion("DESeq2")),
                apeglm = as.character(packageVersion("apeglm"))),
  outlier_cases = outlier_cases,
  shrinkage = list(counts = matrix_rows(counts), genes = rownames(counts),
                   replaced = unname(mcols(dds)$replace %in% TRUE), cases = shrink)),
  args[[1L]], auto_unbox = TRUE, pretty = FALSE, digits = NA)
