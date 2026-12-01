#!/usr/bin/env Rscript
# Compare the full-cohort DESeq2 fit with a fixed-dispersion replay of one row.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
stopifnot(utils::packageVersion("DESeq2") == "1.54.0")
directory <- args[[1L]]
gene <- args[[2L]]
read_tsv <- function(file) {
  utils::read.delim(file.path(directory, file), check.names = FALSE)
}

count_table <- read_tsv("counts.tsv")
design_table <- read_tsv("design_matrix.tsv")
counts <- as.matrix(count_table[, -1L, drop = FALSE])
rownames(counts) <- count_table[[1L]]
storage.mode(counts) <- "integer"
stopifnot(gene %in% rownames(counts), identical(colnames(counts), design_table[[1L]]))
design <- as.matrix(design_table[, -1L, drop = FALSE])
rownames(design) <- design_table[[1L]]
samples <- S4Vectors::DataFrame(row.names = colnames(counts))

cohort <- DESeq2::DESeqDataSetFromMatrix(counts, samples, design)
cohort <- DESeq2::DESeq(
  cohort, betaPrior = FALSE, minReplicatesForReplace = Inf, quiet = TRUE
)
factors <- DESeq2::sizeFactors(cohort)
dispersion <- DESeq2::dispersions(cohort)[match(gene, rownames(cohort))]

replay <- function(size_factors, use_optim) {
  single <- DESeq2::DESeqDataSetFromMatrix(counts[gene, , drop = FALSE], samples, ~ 1)
  DESeq2::sizeFactors(single) <- size_factors
  DESeq2::dispersions(single) <- dispersion
  DESeq2::nbinomWaldTest(
    single, modelMatrix = design, betaPrior = FALSE, useOptim = use_optim, quiet = TRUE
  )
}

exact <- replay(factors, TRUE)
rounded <- replay(as.numeric(sprintf("%.15g", factors)), TRUE)
without_fallback <- replay(factors, FALSE)
coefficient <- ncol(design)
fits <- list(cohort[gene, ], exact, rounded, without_fallback)
output <- data.frame(
  route = c("cohort", "single_fixed", "single_rounded", "single_no_fallback"),
  dispersion = sprintf("%.17g", dispersion),
  betaIter = vapply(fits, function(fit) S4Vectors::mcols(fit)$betaIter, numeric(1L)),
  log2FoldChange = vapply(
    fits, function(fit) sprintf("%.17g", stats::coef(fit)[1L, coefficient]), character(1L)
  )
)
utils::write.table(output, sep = "\t", quote = FALSE, row.names = FALSE)
