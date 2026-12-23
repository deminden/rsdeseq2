#!/usr/bin/env Rscript
# Black-box probe: over which genes does DESeq() average the normalization
# factors when it refits genes after outlier replacement?
#
# Only DESeq2's exported functions and the objects they return are consulted.
# Counts are simulated with a fixed seed in a 7-versus-7 design. Ten genes get
# one outlier count and normalization factors that vary strongly between
# samples; the factors of the other genes stay close to one. The gene-wise
# dispersions DESeq() reports for the refitted genes are compared with
# estimateDispersionsGeneEst() on two datasets of replaced counts: the refitted
# genes alone, and all genes. docs/provenance/specs/replacement_refit_start.md
# summarises the result.
#
# Usage (from the repository root):
#   R_LIBS_USER=<library with DESeq2 1.54.2> \
#     Rscript --vanilla scripts/provenance/probe_replacement_refit_start.R [output-dir]
# Writes into docs/provenance/observations/replacement_refit_start_deseq2_1542 by default.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1]] else
  "docs/provenance/observations/replacement_refit_start_deseq2_1542"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

n_genes <- 400L
n_samples <- 14L
planted <- 1:10
set.seed(20261223)
mean <- exp(runif(n_genes, log(20), log(2000)))
size <- 1 / (0.02 + 2 / mean)
factors <- matrix(exp(rnorm(n_genes * n_samples, 0, 0.1)), n_genes, n_samples)
spread <- rep(exp(seq(-1.5, 1.5, length.out = 7L)), 2L)
factors[planted, ] <- factors[planted, ] * rep(spread, each = length(planted))
factors <- factors / exp(rowMeans(log(factors)))
counts <- matrix(rnbinom(n_genes * n_samples, mu = mean * factors, size = rep(size, n_samples)),
                 n_genes, n_samples)
counts[planted, 1L] <- 200000L
storage.mode(counts) <- "integer"
dimnames(counts) <- dimnames(factors) <-
  list(sprintf("g%03d", seq_len(n_genes)), sprintf("s%02d", seq_len(n_samples)))
coldata <- data.frame(condition = factor(rep(c("A", "B"), each = 7L)), row.names = colnames(counts))

dataset <- function(counts, factors) {
  dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ condition)
  normalizationFactors(dds) <- factors
  dds
}
fitted <- suppressMessages(suppressWarnings(DESeq(dataset(counts, factors), quiet = TRUE)))
genes <- which(mcols(fitted)$replace)
replaced <- assays(fitted)[["replaceCounts"]]
gene_wise <- function(rows) {
  dds <- dataset(replaced[rows, ], factors[rows, ])
  dds <- suppressMessages(suppressWarnings(estimateDispersionsGeneEst(dds, quiet = TRUE)))
  mcols(dds)$dispGeneEst[match(genes, rows)]
}
reported <- mcols(fitted)$dispGeneEst[genes]
alone <- gene_wise(genes)
every <- gene_wise(seq_len(n_genes))
table <- data.frame(
  gene = rownames(fitted)[genes],
  reported = reported,
  refitted_genes_alone = alone,
  all_genes = every,
  equals_refitted_genes_alone = reported == alone,
  equals_all_genes = reported == every
)
number <- vapply(table, is.double, logical(1))
table[number] <- lapply(table[number], format, digits = 17)
write.table(table, file.path(out, "gene_wise_dispersions.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
session <- data.frame(item = c("R", "DESeq2", "platform"),
                      value = c(R.version.string, as.character(packageVersion("DESeq2")), R.version$platform))
write.table(session, file.path(out, "session.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table)
