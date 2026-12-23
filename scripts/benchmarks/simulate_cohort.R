#!/usr/bin/env Rscript
# Simulate negative-binomial counts for a cohort of a given size, to time how
# rsdeseq2 and DESeq2 scale with the number of samples.
#
#   simulate_cohort.R SAMPLES OUTPUT_DIR [GENES]
#
# Writes counts.tsv, a two-group design (group.tsv: one coefficient besides the
# intercept) and a covariate design (covariates.tsv: a continuous covariate, a
# batch and the group). A tenth of the genes differ between the groups, with log2
# fold changes of standard deviation 0.5. One gene in a hundred gets an outlier count, so that
# default runs replace outliers and refit. The seed is fixed.
args <- commandArgs(TRUE)
samples <- as.integer(args[[1]])
out <- args[[2]]
genes <- if (length(args) > 2L) as.integer(args[[3]]) else 20000L
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(7)
mean <- exp(runif(genes, log(2), log(5000)))
size <- 1 / (0.05 + 2 / mean)
depth <- exp(rnorm(samples, 0, 0.3))
index <- seq_len(samples) - 1L
group <- index %% 2L
effect <- ifelse(seq_len(genes) %% 10L == 0L, rnorm(genes, 0, 0.5), 0)
counts <- matrix(rnbinom(genes * samples, mu = outer(mean, depth) * 2^outer(effect, group), size = rep(size, samples)), genes)
planted <- sample.int(genes, genes %/% 100L)
cells <- cbind(planted, sample.int(samples, length(planted), replace = TRUE))
counts[cells] <- counts[cells] + as.integer(60 * mean[planted])
storage.mode(counts) <- "integer"
names <- paste0("s", seq_len(samples))
colnames(counts) <- names
write <- function(table, file) {
  write.table(table, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write(data.frame(gene = paste0("g", seq_len(genes)), counts, check.names = FALSE), "counts.tsv")
write(data.frame(sample = names, Intercept = 1L, B = group), "group.tsv")
write(data.frame(sample = names, Intercept = 1L, x = round((index * 37L) %% 101L / 101 - 0.5, 4),
                 batch = index %/% 2L %% 2L, B = group), "covariates.tsv")
