#!/usr/bin/env Rscript
# Replay the frozen high-dispersion GLM inputs with independent DESeq2.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || file.exists(args[[1L]])) {
  stop("usage: Rscript scripts/references/generate_se_covariance_hard_fixtures.R FRESH_OUTPUT_DIR")
}
out_dir <- args[[1L]]

suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(getRversion()) == "4.6.2",
          as.character(packageVersion("DESeq2")) == "1.54.0")

fixture_dir <- "crates/rsdeseq2/tests/data/deseq2_reference"
fixture_name <- function(field) paste0("hard_se_covariance_", field, ".tsv")
read_fixture <- function(field) {
  read.delim(file.path(fixture_dir, fixture_name(field)), row.names = 1L,
             check.names = FALSE)
}

counts <- as.matrix(read_fixture("counts"))
design <- as.matrix(read_fixture("design"))
factors <- read_fixture("size_factors")
dispersion <- read_fixture("dispersions")
samples <- colnames(counts)
genes <- rownames(counts)
stopifnot(identical(samples, rownames(factors)),
          identical(genes, rownames(dispersion)),
          nrow(design) == length(samples))
rownames(design) <- samples

dds <- DESeqDataSetFromMatrix(counts, data.frame(row.names = samples), design = ~1)
sizeFactors(dds) <- factors$sizeFactor
dispersions(dds) <- dispersion$dispersion
fit <- suppressWarnings(DESeq2:::fitNbinomGLMs(
  dds, modelMatrix = design, useQR = FALSE, useOptim = FALSE, minmu = 0.5
))

fields <- c(beta = "betaMatrix", beta_se = "betaSE", mu = "mu", hat = "hat_diagonals")
stopifnot(dir.create(out_dir, recursive = TRUE))
for (field in names(fields)) {
  values <- fit[[fields[[field]]]]
  output <- data.frame(gene = genes, values, check.names = FALSE)
  output[-1L] <- lapply(output[-1L], function(column) sprintf("%.17g", column))
  write.table(output, file.path(out_dir, fixture_name(field)), sep = "\t",
              quote = FALSE, row.names = FALSE)
}
