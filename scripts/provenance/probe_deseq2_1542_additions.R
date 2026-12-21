#!/usr/bin/env Rscript
# Black-box probe: behaviour that DESeq2 1.54.1 and 1.54.2 add on top of
# 1.54.0, as described in their release notes:
#   - DESeq() reports when it replaced outlier counts;
#   - DESeq(warnOutliersFraction=) warns when many genes have large Cook's
#     distances, with a note for designs with many samples and few coefficients;
#   - lfcShrink(useReplaced=) lets apeglm and normal shrinkage use the
#     replaced counts, and lfcShrink() warns when a significant gene's
#     shrunken fold change has the opposite sign of its MLE.
# Only exported functions and their returned objects and conditions are
# consulted. Output: docs/provenance/observations/deseq2_1542_additions/.
#
# Usage (from the repository root):
#   R_LIBS=<library with DESeq2 1.54.2, apeglm> \
#     Rscript --vanilla scripts/provenance/probe_deseq2_1542_additions.R [output-dir]
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else "docs/provenance/observations/deseq2_1542_additions"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

n_genes <- 400L
simulate <- function(n_samples, seed, outliers = 0L) {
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
# Run an expression, recording messages and warnings in order.
conditions <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(expr,
    message = function(m) { seen[[length(seen) + 1L]] <<- c("message", trimws(conditionMessage(m))); invokeRestart("muffleMessage") },
    warning = function(w) { seen[[length(seen) + 1L]] <<- c("warning", trimws(conditionMessage(w))); invokeRestart("muffleWarning") })
  list(value = value, seen = seen)
}
flat <- function(seen) if (length(seen)) paste(vapply(seen, paste, "", collapse = ": "), collapse = " | ") else ""

# 1. DESeq() conditions by design size, outliers and options.
rows <- list()
probe <- function(label, n, outliers, quiet, ...) {
  counts <- simulate(n, 500L + n + outliers, outliers)
  dds <- DESeqDataSetFromMatrix(counts, groups(n), ~ group)
  run <- conditions(DESeq(dds, quiet = quiet, ...))
  dds <- run$value
  cutoff <- qf(0.99, 2, n - 2)
  cooks <- assays(dds)[["cooks"]]
  nonzero <- rowSums(counts(dds)) > 0
  large <- apply(cooks, 1, function(x) any(x > cutoff, na.rm = TRUE)) & nonzero
  rows[[length(rows) + 1L]] <<- data.frame(
    case = label, samples = n, planted_outliers = outliers, quiet = quiet,
    replaced_genes = if ("replaceCounts" %in% assayNames(dds)) sum(mcols(dds)$replace, na.rm = TRUE) else 0L,
    nonzero_genes = sum(nonzero), genes_cooks_above_qf99 = sum(large),
    fraction_cooks_above_qf99 = sum(large) / sum(nonzero),
    conditions = flat(run$seen), stringsAsFactors = FALSE)
}
for (k in c(0L, 2L, 3L, 4L, 5L, 8L, 20L)) probe(sprintf("3v3_outliers_%d", k), 6L, k, FALSE)
probe("3v3_outliers_8_quiet", 6L, 8L, TRUE)
probe("3v3_outliers_8_fraction_0.5", 6L, 8L, FALSE, warnOutliersFraction = 0.5)
probe("3v3_outliers_8_fraction_0", 6L, 8L, FALSE, warnOutliersFraction = 0)
for (n in c(14L, 20L, 40L, 80L)) for (k in c(1L, 8L)) probe(sprintf("%dsamples_outliers_%d", n, k), n, k, FALSE)
probe("14samples_outliers_1_quiet", 14L, 1L, TRUE)
probe("14samples_outliers_1_noreplace", 14L, 1L, FALSE, minReplicatesForReplace = Inf)
write.table(do.call(rbind, rows), file.path(out, "deseq_conditions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 2. lfcShrink(useReplaced=) for normal and apeglm shrinkage.
counts <- simulate(16L, 601L, 6L)
dds <- suppressMessages(suppressWarnings(DESeq(DESeqDataSetFromMatrix(counts, groups(16L), ~ group), quiet = TRUE)))
replaced <- assays(dds)[["replaceCounts"]]
refit <- suppressMessages(suppressWarnings(DESeq(DESeqDataSetFromMatrix(replaced, groups(16L), ~ group),
  quiet = TRUE, minReplicatesForReplace = Inf)))
shrink_rows <- list()
for (type in c("normal", "apeglm")) {
  original <- conditions(lfcShrink(dds, coef = 2, type = type, quiet = TRUE))
  use <- conditions(lfcShrink(dds, coef = 2, type = type, quiet = TRUE, useReplaced = TRUE))
  direct <- conditions(lfcShrink(refit, coef = 2, type = type, quiet = TRUE))
  a <- original$value$log2FoldChange; b <- use$value$log2FoldChange; d <- direct$value$log2FoldChange
  changed <- which(a != b)
  shrink_rows[[length(shrink_rows) + 1L]] <- data.frame(
    type = type, replaced_genes = sum(mcols(dds)$replace, na.rm = TRUE),
    genes_changed_by_useReplaced = length(changed),
    changed_genes_are_replaced = all(mcols(dds)$replace[changed] %in% TRUE),
    max_abs_useReplaced_vs_refit_on_replaced_counts = max(abs(b - d), na.rm = TRUE),
    max_abs_default_vs_refit_on_replaced_counts = max(abs(a - d), na.rm = TRUE),
    conditions_default = flat(original$seen), conditions_useReplaced = flat(use$seen),
    stringsAsFactors = FALSE)
}
write.table(do.call(rbind, shrink_rows), file.path(out, "use_replaced.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Sign disagreement between the MLE and shrunken fold changes. An outlier
# in group a hides that group b is higher; replacement removes it, so the MLE
# (fitted on replaced counts) and shrinkage on the original counts can disagree.
set.seed(701)
n <- 16L
counts <- simulate(n, 702L, 0L)
b <- groups(n)$group == "b"
for (g in 1:6) {
  base <- 200 * g
  counts[g, ] <- as.integer(ifelse(b, 1.6 * base, base))
  counts[g, which(!b)[1L]] <- as.integer(base * 80)
}
dds <- suppressMessages(suppressWarnings(DESeq(DESeqDataSetFromMatrix(counts, groups(n), ~ group), quiet = TRUE)))
res <- results(dds, name = "group_b_vs_a")
sign_rows <- list()
for (type in c("normal", "apeglm")) {
  for (use in c(FALSE, TRUE)) {
    run <- conditions(lfcShrink(dds, coef = 2, type = type, res = res, quiet = TRUE, useReplaced = use))
    s <- run$value
    significant <- !is.na(res$padj) & res$padj < 0.1
    flipped <- significant & sign(s$log2FoldChange) != sign(res$log2FoldChange)
    flipped_any <- sign(s$log2FoldChange) != sign(res$log2FoldChange) & !is.na(res$log2FoldChange)
    sign_rows[[length(sign_rows) + 1L]] <- data.frame(
      type = type, useReplaced = use,
      significant_padj_0.1 = sum(significant), flipped_significant = sum(flipped),
      flipped_any = sum(flipped_any), flipped_genes = paste(rownames(res)[flipped], collapse = ","),
      conditions = flat(run$seen), stringsAsFactors = FALSE)
  }
}
write.table(do.call(rbind, sign_rows), file.path(out, "sign_disagreement.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 4. The many-samples note: sample and coefficient counts where it appears.
note_rows <- list()
for (p in 2:4) for (n in c(seq(40L, 80L, by = 2L), 100L)) for (quiet in c(FALSE, TRUE)) {
  if (quiet && n != 100L) next
  counts <- simulate(n, 800L + n, 0L)
  coldata <- data.frame(group = factor(rep(c("a", "b"), length.out = n)),
                        batch = factor(rep(letters[seq_len(max(1L, p - 1L))], each = 2L, length.out = n)),
                        row.names = colnames(counts))
  design <- if (p == 2L) ~ group else ~ batch + group
  run <- conditions(DESeq(DESeqDataSetFromMatrix(counts, coldata, design), quiet = quiet))
  note <- any(vapply(run$seen, function(x) grepl("coefficient", x[[2L]]), TRUE))
  note_rows[[length(note_rows) + 1L]] <- data.frame(samples = n,
    coefficients = length(resultsNames(run$value)), quiet = quiet, note = note)
}
write.table(do.call(rbind, note_rows), file.path(out, "many_samples_note.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 4b. The boundary of the note in samples, and larger designs with more coefficients.
boundary <- function(n, design_kind) {
  set.seed(900L + n)
  counts <- matrix(rnbinom(200L * n, mu = 200, size = 10), 200L, n,
                   dimnames = list(NULL, sprintf("s%03d", seq_len(n))))
  coldata <- data.frame(group = factor(rep(c("a", "b"), length.out = n)),
                        batch = factor(rep(c("x", "y"), each = 2L, length.out = n)), row.names = colnames(counts))
  design <- switch(design_kind, intercept = ~ 1, group = ~ group, batch_group = ~ batch + group)
  run <- conditions(DESeq(DESeqDataSetFromMatrix(counts, coldata, design), quiet = FALSE))
  data.frame(samples = n, coefficients = length(resultsNames(run$value)), quiet = FALSE,
             note = any(vapply(run$seen, function(x) grepl("coefficient", x[[2L]]), TRUE)))
}
note_rows <- c(note_rows, lapply(48:52, boundary, design_kind = "group"),
               list(boundary(60L, "intercept"), boundary(150L, "batch_group"), boundary(300L, "batch_group")))
write.table(do.call(rbind, note_rows), file.path(out, "many_samples_note.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 5. Does the significance threshold of the sign warning follow results(alpha)?
alpha_rows <- list()
for (alpha in c(0.05, 0.1, 0.2)) {
  res_alpha <- results(dds, name = "group_b_vs_a", alpha = alpha)
  run <- conditions(lfcShrink(dds, coef = 2, type = "normal", res = res_alpha, quiet = TRUE))
  alpha_rows[[length(alpha_rows) + 1L]] <- data.frame(alpha = alpha,
    replaced_flipped_below_0.1 = sum(!is.na(res_alpha$padj) & res_alpha$padj < 0.1 &
      mcols(dds)$replace %in% TRUE & sign(run$value$log2FoldChange) != sign(res_alpha$log2FoldChange)),
    warned = length(run$seen) > 0L, first_line = if (length(run$seen)) strsplit(run$seen[[1L]][[2L]], "\n")[[1L]][[1L]] else "")
}
write.table(do.call(rbind, alpha_rows), file.path(out, "sign_warning_alpha.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(sprintf("R\t%s", getRversion()), sprintf("DESeq2\t%s", packageVersion("DESeq2")),
             sprintf("apeglm\t%s", packageVersion("apeglm")), sprintf("platform\t%s", R.version$platform)),
           file.path(out, "session.tsv"))
