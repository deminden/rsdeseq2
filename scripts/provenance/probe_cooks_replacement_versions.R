#!/usr/bin/env Rscript
# Call this from the repository root with each DESeq2 version on .libPaths().

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("usage: probe_cooks_replacement_versions.R EXPECTED_VERSION OUTPUT_TSV")
}
version <- as.character(utils::packageVersion("DESeq2"))
stopifnot(identical(version, args[[1L]]))
source("r-pkg/rsdeseq2/tests/testthat/helper-fit-data.R")

rows <- list()
for (scenario in c("mixed", "all_zero_only")) {
  counts <- .rsdeseq2_test_counts()
  if (scenario == "mixed") counts[1L, 8L] <- 2000L
  counts[2L, ] <- 0L
  counts[2L, 8L] <- 1000L
  samples <- data.frame(
    condition = factor(rep(c("A", "B"), each = 4L), levels = c("A", "B")),
    row.names = colnames(counts)
  )

  for (test in c("Wald", "LRT")) {
    for (replacement in c(TRUE, FALSE)) {
      input <- DESeq2::DESeqDataSetFromMatrix(counts, samples, ~ condition)
      options <- list(
        object = input, test = test, fitType = "mean", quiet = TRUE,
        minReplicatesForReplace = if (replacement) 3L else Inf
      )
      if (test == "LRT") options$reduced <- ~ 1
      fit <- do.call(DESeq2::DESeq, options)
      result <- DESeq2::results(fit, independentFiltering = FALSE)
      assays <- SummarizedExperiment::assays(fit)
      metadata <- S4Vectors::mcols(fit)
      genes <- seq_len(nrow(counts))
      metadata_column <- function(name) {
        if (name %in% names(metadata)) metadata[[name]] else rep(NA, nrow(counts))
      }
      assay_column <- function(name) {
        if (name %in% names(assays)) assays[[name]][, 8L] else rep(NA, nrow(counts))
      }
      assay_rows <- function(name) {
        if (!name %in% names(assays)) return(rep(NA_character_, nrow(counts)))
        apply(assays[[name]], 1L, function(row) paste(sprintf("%.17g", row), collapse = ","))
      }
      can_replace <- SummarizedExperiment::colData(fit)$replaceable
      rows[[length(rows) + 1L]] <- data.frame(
        deseq2 = version, scenario = scenario, test = test, replacement = replacement,
        gene = rownames(counts)[genes], marked = metadata_column("replace"),
        all_zero = metadata_column("allZero"),
        replaceable_samples = if (is.null(can_replace)) NA_integer_ else sum(can_replace),
        original_count = counts[genes, 8L],
        replacement_count = assay_column("replaceCounts"),
        original_cooks = assay_column("cooks"),
        replacement_cooks = assay_column("replaceCooks"),
        replacement_count_row = assay_rows("replaceCounts"),
        original_cooks_row = assay_rows("cooks"),
        replacement_cooks_row = assay_rows("replaceCooks"),
        base_mean = result$baseMean, base_var = metadata_column("baseVar"),
        gene_wise_dispersion = metadata_column("dispGeneEst"),
        fitted_dispersion = metadata_column("dispFit"),
        map_dispersion = metadata_column("dispMAP"),
        dispersion = metadata_column("dispersion"), iterations = metadata_column("betaIter"),
        max_cooks = metadata_column("maxCooks"), lfc = result$log2FoldChange,
        se = result$lfcSE, statistic = result$stat,
        pvalue = result$pvalue, padj = result$padj
      )
    }
  }
}
utils::write.table(do.call(rbind, rows), args[[2L]], sep = "\t", quote = FALSE, row.names = FALSE)
