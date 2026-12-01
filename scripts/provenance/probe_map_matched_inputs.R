#!/usr/bin/env Rscript
# Exercise the installed MAP stage with captured binary64 inputs.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.54.0")
read_capture <- function(name) {
  utils::read.delim(file.path(args[[1L]], paste0("map_cutoff_matched_", name, "_1.54.0.tsv")),
                   check.names = FALSE, colClasses = "character")
}
samples <- read_capture("samples")
scalars <- read_capture("scalars")
sources <- c("DESeq2", "Portable")
means <- lapply(samples[sources], as.double)
parameters <- lapply(scalars[sources], function(column) setNames(as.double(column), scalars$stage))
design_columns <- startsWith(names(samples), "coefficient_")
design <- do.call(cbind, lapply(samples[design_columns], as.double))
colnames(design) <- names(samples)[design_columns]
counts <- matrix(as.integer(samples$count), nrow = 1L,
                 dimnames = list("captured", samples$sample))
input <- DESeqDataSetFromMatrix(counts, S4Vectors::DataFrame(row.names = samples$sample), design)
sizeFactors(input) <- rep(1, ncol(counts))
input <- estimateDispersionsGeneEst(input, quiet = TRUE)

replay <- function(choice, tolerance, series) {
  data <- input
  trend <- parameters[[choice[3L]]][["trend"]]
  dispersionFunction(data) <- function(x) rep(trend, length(x))
  mcols(data)$dispGeneEst <- parameters[[choice[2L]]][["gene_wise"]]
  mcols(data)$dispFit <- trend
  assays(data)[["mu"]] <- matrix(means[[choice[1L]]], nrow = 1L, dimnames = dimnames(counts))
  fit <- estimateDispersionsMAP(data, dispPriorVar = parameters[[choice[4L]]][["prior_var"]],
                                dispTol = tolerance, quiet = TRUE)
  fields <- c(series, sources[choice], sprintf("%.17g", c(tolerance, mcols(fit)$dispMAP)),
              as.character(mcols(fit)$dispIter))
  cat(paste(fields, collapse = "\t"), "\n", sep = "")
}

cat("series\tmeans\tgene_wise\ttrend\tprior_variance\ttolerance\tmap\ttrial_count\n")
for (mask in 0:15) replay(as.integer(intToBits(mask)[1:4]) + 1L, 1e-6, "stage_swap")
for (index in seq_along(sources)) {
  for (tolerance in c(9.89e-7, 9.91e-7, 9.95e-7, 1e-6, 1.005e-6, 1.01e-6, 1.015e-6, 1.03e-6)) {
    replay(rep(index, 4L), tolerance, "tolerance_sweep")
  }
}
