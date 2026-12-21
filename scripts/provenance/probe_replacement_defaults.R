#!/usr/bin/env Rscript
# Black-box probe: when does DESeq() replace outlier counts by default, and
# how do results() options interact with that replacement?
#
# Only DESeq2's exported functions and the objects they return are consulted.
# Counts are simulated here with fixed seeds, one large outlier is planted per
# design, and the answers are written as TSV tables that
# docs/provenance/specs/replacement_defaults.md summarises.
#
# Usage (from the repository root):
#   R_LIBS_USER=<library with DESeq2 1.54.0> \
#     Rscript --vanilla scripts/provenance/probe_replacement_defaults.R [output-dir]
# Writes into docs/provenance/observations/replacement_defaults_deseq2_1540 by default.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.54.0")
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else
  "docs/provenance/observations/replacement_defaults_deseq2_1540"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

n_genes <- 400L
simulate <- function(n_samples, seed) {
  set.seed(seed)
  mean <- exp(runif(n_genes, log(20), log(2000)))
  size <- 1 / (0.04 + 2 / mean)
  counts <- matrix(rnbinom(n_genes * n_samples, mu = rep(mean, n_samples), size = rep(size, n_samples)),
                   n_genes, n_samples)
  # One planted outlier per design: gene 1, first sample, 60 times its mean.
  counts[1L, 1L] <- as.integer(round(60 * mean[1L]))
  dimnames(counts) <- list(sprintf("g%03d", seq_len(n_genes)), sprintf("s%02d", seq_len(n_samples)))
  storage.mode(counts) <- "integer"
  counts
}

fit <- function(counts, coldata, design, ...) {
  dds <- DESeqDataSetFromMatrix(counts, coldata, design = design)
  suppressMessages(DESeq(dds, quiet = TRUE, ...))
}

describe <- function(label, dds, mm) {
  replaced <- "replaceCounts" %in% assayNames(dds)
  replaceable <- if (!is.null(dds$replaceable)) dds$replaceable else rep(FALSE, ncol(dds))
  flags <- mcols(dds)$replace
  m <- nrow(mm); p <- ncol(mm)
  cutoff <- qf(0.99, p, m - p)
  cooks <- assays(dds)[["cooks"]]
  rule <- if (any(replaceable)) {
    apply(cooks[, replaceable, drop = FALSE], 1, function(x) any(x > cutoff, na.rm = TRUE))
  } else rep(FALSE, nrow(dds))
  rule_all <- apply(cooks, 1, function(x) any(x > cutoff, na.rm = TRUE))
  changed <- if (replaced) rowSums(assays(dds)[["replaceCounts"]] != counts(dds)) > 0 else rep(FALSE, nrow(dds))
  cells <- table(apply(mm, 1, paste, collapse = ","))
  data.frame(
    case = label,
    samples = m,
    coefficients = p,
    smallest_cell = min(cells),
    largest_cell = max(cells),
    replace_counts_assay = replaced,
    replaceable_samples = sum(replaceable),
    genes_flagged = if (is.null(flags)) 0L else sum(flags, na.rm = TRUE),
    flags_match_qf99_rule = if (is.null(flags)) NA else identical(unname(as.logical(flags) %in% TRUE), unname(rule)),
    flags_match_qf99_rule_all_samples = if (is.null(flags)) NA else identical(unname(as.logical(flags) %in% TRUE), unname(rule_all)),
    planted_gene_flagged = if (is.null(flags)) FALSE else isTRUE(flags[[1L]]),
    genes_with_changed_counts = sum(changed),
    planted_gene_counts_changed = changed[[1L]],
    stringsAsFactors = FALSE
  )
}

rows <- list()
# 1. Balanced two-group designs: where does replacement start?
for (n in 3:9) {
  counts <- simulate(2L * n, 100L + n)
  cd <- data.frame(group = factor(rep(c("a", "b"), each = n)), row.names = colnames(counts))
  dds <- fit(counts, cd, ~ group)
  rows[[length(rows) + 1L]] <- describe(sprintf("two_groups_%d_vs_%d", n, n), dds, model.matrix(~ group, cd))
}
# 2. Unbalanced: one cell reaches seven, the other does not.
counts <- simulate(10L, 201L)
cd <- data.frame(group = factor(rep(c("a", "b"), c(7L, 3L))), row.names = colnames(counts))
rows[[length(rows) + 1L]] <- describe("unbalanced_7_vs_3", fit(counts, cd, ~ group), model.matrix(~ group, cd))
counts2 <- counts; counts2[1L, ] <- counts[1L, c(8L, 2:7, 1L, 9:10)]
rows[[length(rows) + 1L]] <- describe("unbalanced_7_vs_3_outlier_in_small_cell", fit(counts2, cd, ~ group), model.matrix(~ group, cd))
# 3. Continuous covariate: every sample is its own model-matrix row.
counts <- simulate(16L, 301L)
cd <- data.frame(x = seq(0, 1, length.out = 16L), row.names = colnames(counts))
rows[[length(rows) + 1L]] <- describe("continuous_covariate_16", fit(counts, cd, ~ x), model.matrix(~ x, cd))
cd <- data.frame(group = factor(rep(c("a", "b"), each = 8L)), x = rep(c(0, 1), 8L), row.names = colnames(counts))
rows[[length(rows) + 1L]] <- describe("group_plus_binary_covariate_16", fit(counts, cd, ~ group + x), model.matrix(~ group + x, cd))
cd$x <- seq(0, 1, length.out = 16L)
rows[[length(rows) + 1L]] <- describe("group_plus_continuous_covariate_16", fit(counts, cd, ~ group + x), model.matrix(~ group + x, cd))
# 4. Likelihood-ratio test with eight per group.
counts <- simulate(16L, 401L)
cd <- data.frame(group = factor(rep(c("a", "b"), each = 8L)), row.names = colnames(counts))
dds_lrt <- fit(counts, cd, ~ group, test = "LRT", reduced = ~ 1)
rows[[length(rows) + 1L]] <- describe("lrt_8_vs_8", dds_lrt, model.matrix(~ group, cd))
dds_wald <- fit(counts, cd, ~ group)
rows[[length(rows) + 1L]] <- describe("wald_8_vs_8", dds_wald, model.matrix(~ group, cd))
# 5. A different minReplicatesForReplace moves the threshold.
dds_min9 <- fit(counts, cd, ~ group, minReplicatesForReplace = 9)
rows[[length(rows) + 1L]] <- describe("wald_8_vs_8_min_replicates_9", dds_min9, model.matrix(~ group, cd))
write.table(do.call(rbind, rows), file.path(out, "replacement_cases.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 6. results(cooksCutoff = FALSE) after a replacing DESeq() run.
same <- function(a, b) isTRUE(all.equal(a, b, tolerance = 0)) || identical(a, b)
res_default <- results(dds_wald)
res_nocut <- results(dds_wald, cooksCutoff = FALSE)
res_inf <- results(fit(counts, cd, ~ group, minReplicatesForReplace = Inf))
mask <- data.frame(
  check = c(
    "replaced counts unchanged by results options",
    "log2FoldChange identical, default vs cooksCutoff=FALSE",
    "stat identical, default vs cooksCutoff=FALSE",
    "pvalue NA count, default",
    "pvalue NA count, cooksCutoff=FALSE",
    "planted gene pvalue NA, default",
    "planted gene pvalue NA, cooksCutoff=FALSE",
    "planted gene pvalue NA, minReplicatesForReplace=Inf",
    "log2FoldChange identical, default vs minReplicatesForReplace=Inf"
  ),
  value = c(
    same(counts(dds_wald, replaced = TRUE), assays(dds_wald)[["replaceCounts"]]),
    same(res_default$log2FoldChange, res_nocut$log2FoldChange),
    same(res_default$stat, res_nocut$stat),
    sum(is.na(res_default$pvalue)),
    sum(is.na(res_nocut$pvalue)),
    is.na(res_default$pvalue[1L]),
    is.na(res_nocut$pvalue[1L]),
    is.na(res_inf$pvalue[1L]),
    same(res_default$log2FoldChange, res_inf$log2FoldChange)
  )
)
write.table(mask, file.path(out, "results_options.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 7. Below the threshold, the default run equals an explicit Inf run exactly.
counts <- simulate(6L, 103L)
cd <- data.frame(group = factor(rep(c("a", "b"), each = 3L)), row.names = colnames(counts))
a <- results(fit(counts, cd, ~ group))
b <- results(fit(counts, cd, ~ group, minReplicatesForReplace = Inf))
cols <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
below <- data.frame(column = cols, identical = vapply(cols, function(k) identical(a[[k]], b[[k]]), TRUE))
write.table(below, file.path(out, "below_threshold_identity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(
  sprintf("R\t%s", getRversion()),
  sprintf("DESeq2\t%s", packageVersion("DESeq2")),
  sprintf("platform\t%s", R.version$platform)
), file.path(out, "session.tsv"))
