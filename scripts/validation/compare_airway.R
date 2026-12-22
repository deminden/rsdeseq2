#!/usr/bin/env Rscript
# Compare rsdeseq2 with DESeq2 on the airway dataset, the way the DESeq2
# vignette analyses it.
#
# airway (Himes et al. 2014, Bioconductor package `airway`) holds RNA-seq counts
# for four human airway smooth-muscle cell lines, each untreated and treated
# with dexamethasone. Both packages run the same analysis at their defaults:
# genes with at least ten reads in total, design ~ cell + dex, the Wald test
# for dex, the likelihood-ratio test against ~ cell, lfcShrink with the normal,
# apeglm and ashr methods, and the vst and rlog transformations.
#
# For each output the table gives the largest absolute difference between
# rsdeseq2 and DESeq2, and, beside it, the largest difference between DESeq2 on
# the original sample order and DESeq2 on the reversed order, which is the same
# analysis with the floating-point operations in another order. It also counts
# missing-value mismatches and adjusted p-values on different sides of 0.05 and
# 0.1, and records elapsed seconds for the model fit.
#
# Two designs are run. `dex` (~ dex, LRT against ~ 1) leaves six residual
# degrees of freedom. `cell_dex` (~ cell + dex, LRT against ~ cell) leaves three,
# where DESeq2 estimates the dispersion prior variance from a seeded
# Monte-Carlo simulation and rsdeseq2 computes the value that simulation
# estimates (docs/provenance/specs/low_df_prior_variance.md). For that design a
# third DESeq2 run is given rsdeseq2's prior variance, read from the test
# fixture crates/rsdeseq2/tests/data/low_df_prior_variance.tsv, so the table
# also shows how far apart the two packages are once that one number agrees.
#
# Usage (from the repository root, with DESeq2 1.54.2, airway, apeglm, ashr and
# the installed rsdeseq2 package on the library path):
#   Rscript --vanilla scripts/validation/compare_airway.R dex|cell_dex [output.tsv]
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(airway)
})
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
design_name <- if (length(args)) args[[1]] else "dex"
stopifnot(design_name %in% c("dex", "cell_dex"))
output <- if (length(args) >= 2L) args[[2]] else
  sprintf("docs/data/airway_%s_deseq2_1.54.2_comparison.tsv", design_name)
full <- if (identical(design_name, "dex")) ~ dex else ~ cell + dex
reduced <- if (identical(design_name, "dex")) ~ 1 else ~ cell

data("airway", package = "airway", envir = environment())
airway$dex <- relevel(factor(airway$dex), "untrt")
airway$cell <- factor(airway$cell)

prepare <- function(order) {
  se <- airway[, order]
  dds <- DESeq2::DESeqDataSet(se, design = full)
  dds[rowSums(DESeq2::counts(dds)) >= 10, ]
}

# DESeq() step by step, with the dispersion prior variance given.
deseq2_with_prior <- function(dds, prior_variance, test = "Wald") {
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- suppressMessages(DESeq2::estimateDispersionsGeneEst(dds, quiet = TRUE))
  dds <- suppressMessages(DESeq2::estimateDispersionsFit(dds, quiet = TRUE))
  dds <- suppressMessages(DESeq2::estimateDispersionsMAP(dds, dispPriorVar = prior_variance, quiet = TRUE))
  if (identical(test, "Wald")) DESeq2::nbinomWaldTest(dds, quiet = TRUE) else
    DESeq2::nbinomLRT(dds, reduced = reduced, quiet = TRUE)
}

run_deseq2 <- function(order, prior_variance = NULL) {
  dds <- prepare(order)
  if (is.null(prior_variance)) {
    seconds <- system.time(fit <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE)))[["elapsed"]]
    lrt <- suppressMessages(DESeq2::DESeq(dds, test = "LRT", reduced = reduced, quiet = TRUE))
  } else {
    seconds <- NA_real_
    fit <- deseq2_with_prior(dds, prior_variance)
    lrt <- deseq2_with_prior(dds, prior_variance, "LRT")
  }
  coef <- "dex_trt_vs_untrt"
  list(
    seconds = seconds,
    wald = DESeq2::results(fit, contrast = c("dex", "trt", "untrt")),
    lrt = DESeq2::results(lrt),
    normal = suppressMessages(DESeq2::lfcShrink(fit, coef = coef, type = "normal")),
    apeglm = suppressMessages(DESeq2::lfcShrink(fit, coef = coef, type = "apeglm")),
    ashr = suppressMessages(DESeq2::lfcShrink(fit, coef = coef, type = "ashr")),
    vst = assay(DESeq2::vst(dds, blind = FALSE)),
    rlog = assay(DESeq2::rlog(dds, blind = FALSE)),
    dispersion = DESeq2::dispersions(fit)
  )
}

run_rsdeseq2 <- function() {
  dds <- prepare(seq_len(ncol(airway)))
  seconds <- system.time(fit <- suppressMessages(rsdeseq2::DESeq(dds, quiet = TRUE)))[["elapsed"]]
  lrt <- suppressMessages(rsdeseq2::DESeq(dds, test = "LRT", reduced = reduced, quiet = TRUE))
  coef <- "dextrt"
  list(
    seconds = seconds,
    wald = rsdeseq2::results(fit, contrast = c("dex", "trt", "untrt")),
    lrt = rsdeseq2::results(lrt),
    normal = suppressMessages(rsdeseq2::lfcShrink(fit, coef = coef, type = "normal")),
    apeglm = suppressMessages(rsdeseq2::lfcShrink(fit, coef = coef, type = "apeglm")),
    ashr = suppressMessages(rsdeseq2::lfcShrink(fit, coef = coef, type = "ashr")),
    vst = assay(rsdeseq2::vst(dds, blind = FALSE)),
    rlog = assay(rsdeseq2::rlog(dds, blind = FALSE)),
    dispersion = S4Vectors::mcols(fit)$dispersion
  )
}

reference <- run_deseq2(seq_len(ncol(airway)))
reordered <- run_deseq2(rev(seq_len(ncol(airway))))
candidate <- run_rsdeseq2()
matched <- NULL
if (identical(design_name, "cell_dex")) {
  priors <- read.delim("crates/rsdeseq2/tests/data/low_df_prior_variance.tsv")
  matched <- run_deseq2(seq_len(ncol(airway)), priors$oracle[priors$case == "airway_cell_dex"])
}

largest <- function(a, b) {
  keep <- is.finite(a) & is.finite(b)
  if (any(keep)) max(abs(a[keep] - b[keep])) else NA_real_
}
crossings <- function(a, b, cutoff) {
  keep <- is.finite(a) & is.finite(b)
  sum((a[keep] < cutoff) != (b[keep] < cutoff))
}
column <- function(x, name) as.numeric(x[[name]])

rows <- list()
add <- function(output, field, a, b, c, m = NULL) {
  a <- as.numeric(a); b <- as.numeric(b); c <- as.numeric(c)
  stopifnot(length(a) == length(b), length(a) == length(c))
  row <- data.frame(
    output = output, field = field, values = length(a),
    rsdeseq2_max_abs_difference = largest(a, b),
    deseq2_reordered_max_abs_difference = largest(c, b),
    rsdeseq2_missing_mismatches = sum(is.finite(a) != is.finite(b)),
    deseq2_reordered_missing_mismatches = sum(is.finite(c) != is.finite(b)),
    rsdeseq2_padj_crossings_0.05 = NA_integer_, deseq2_reordered_padj_crossings_0.05 = NA_integer_,
    rsdeseq2_padj_crossings_0.1 = NA_integer_, deseq2_reordered_padj_crossings_0.1 = NA_integer_,
    deseq2_given_rsdeseq2_prior_max_abs_difference = if (is.null(m)) NA_real_ else largest(a, as.numeric(m)),
    deseq2_given_rsdeseq2_prior_padj_crossings_0.1 = NA_integer_
  )
  if (identical(field, "padj") && !is.null(m)) {
    row$deseq2_given_rsdeseq2_prior_padj_crossings_0.1 <- crossings(a, as.numeric(m), 0.1)
  }
  if (identical(field, "padj")) {
    row$rsdeseq2_padj_crossings_0.05 <- crossings(a, b, 0.05)
    row$deseq2_reordered_padj_crossings_0.05 <- crossings(c, b, 0.05)
    row$rsdeseq2_padj_crossings_0.1 <- crossings(a, b, 0.1)
    row$deseq2_reordered_padj_crossings_0.1 <- crossings(c, b, 0.1)
  }
  rows[[length(rows) + 1L]] <<- row
}
# Reordered DESeq2 keeps gene order; its assays have samples reversed.
unreverse <- function(m) m[, colnames(reference$vst), drop = FALSE]

add("dispersion", "dispersion", candidate$dispersion, reference$dispersion, reordered$dispersion,
    matched$dispersion)
for (test in c("wald", "lrt")) {
  for (field in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")) {
    add(test, field, column(candidate[[test]], field), column(reference[[test]], field),
        column(reordered[[test]], field), if (!is.null(matched)) column(matched[[test]], field))
  }
}
for (method in c("normal", "apeglm", "ashr")) {
  for (field in c("log2FoldChange", "lfcSE")) {
    add(paste0("lfcShrink_", method), field, column(candidate[[method]], field),
        column(reference[[method]], field), column(reordered[[method]], field),
        if (!is.null(matched)) column(matched[[method]], field))
  }
}
add("vst", "value", candidate$vst, reference$vst, unreverse(reordered$vst))
add("rlog", "value", candidate$rlog, reference$rlog, unreverse(reordered$rlog))
table <- do.call(rbind, rows)
table <- rbind(table, data.frame(
  output = "fit_seconds", field = c("rsdeseq2", "deseq2"), values = NA_integer_,
  rsdeseq2_max_abs_difference = c(candidate$seconds, reference$seconds),
  deseq2_reordered_max_abs_difference = NA_real_, rsdeseq2_missing_mismatches = NA_integer_,
  deseq2_reordered_missing_mismatches = NA_integer_, rsdeseq2_padj_crossings_0.05 = NA_integer_,
  deseq2_reordered_padj_crossings_0.05 = NA_integer_, rsdeseq2_padj_crossings_0.1 = NA_integer_,
  deseq2_reordered_padj_crossings_0.1 = NA_integer_, deseq2_given_rsdeseq2_prior_max_abs_difference = NA_real_,
  deseq2_given_rsdeseq2_prior_padj_crossings_0.1 = NA_integer_))
write.table(table, output, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
writeLines(capture.output(sessionInfo()), sub("\\.tsv$", ".session.txt", output))
print(table, digits = 3)
