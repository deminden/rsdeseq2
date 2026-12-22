#!/usr/bin/env Rscript
# Reference values for the low-residual-df dispersion prior variance.
#
# For each case recorded by scripts/provenance/probe_low_df_prior_variance.R
# this computes, independently of the Rust code, the variance on DESeq2's grid
# that minimises the smoothed divergence between the observed residual
# histogram and log(chi^2_df / df) + N(0, variance):
#
#   * bin probabilities are integrated over the normal component with 3,200
#     Gauss-Legendre nodes on [-10, 10] (R's pchisq for the chi-square part);
#   * the divergence is sum(obs * log((obs + c) / (sim + c))) with c the smaller
#     of the least positive observed density and one draw in 10,000;
#   * the curve over 200 variances in [0, 8] is smoothed by stats::loess with
#     span 0.2 and its defaults, and minimised over 1,000 points in [0, 8];
#   * the result is floored at 0.25.
#
# Usage (from the repository root):
#   Rscript --vanilla scripts/oracle/low_df_prior_variance.R [output.tsv]
# Writes crates/rsdeseq2/tests/data/low_df_prior_variance.tsv by default.
args <- commandArgs(TRUE)
output <- if (length(args)) args[[1]] else "crates/rsdeseq2/tests/data/low_df_prior_variance.tsv"
cases <- read.delim("docs/provenance/observations/low_df_prior_variance_deseq2_1542/cases.tsv")
breaks <- seq(-10, 10, by = 0.5); grid <- seq(0, 8, length.out = 200); fine <- seq(0, 8, length.out = 1000)
gl <- function(n) { i <- seq_len(n - 1); b <- i / sqrt(4 * i^2 - 1); J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b; e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1, ]^2) }
g16 <- gl(16); edges <- seq(-10, 10, length.out = 201)
zs <- unlist(lapply(1:200, function(p) (edges[p + 1] - edges[p]) / 2 * g16$x + (edges[p + 1] + edges[p]) / 2))
wz <- unlist(lapply(1:200, function(p) (edges[p + 1] - edges[p]) / 2 * g16$w)) * dnorm(zs)
cdf <- function(t, df) pchisq(df * exp(t), df)
bin_density <- function(v, df) {
  p <- if (v == 0) diff(cdf(breaks, df)) else
    sapply(seq_len(length(breaks) - 1), function(b)
      sum(wz * (cdf(breaks[b + 1] - sqrt(v) * zs, df) - cdf(breaks[b] - sqrt(v) * zs, df))))
  p / sum(p) / 0.5
}
divergence <- function(obs, sim) { c <- min(c(obs[obs > 0], 2 / 1e4)); sum(obs * log((obs + c) / (sim + c))) }
rows <- lapply(seq_len(nrow(cases)), function(i) {
  counts <- as.numeric(strsplit(cases$bin_counts[i], ",")[[1]])
  obs <- counts / sum(counts) / 0.5
  df <- cases$residual_df[i]
  curve <- sapply(grid, function(v) divergence(obs, bin_density(v, df)))
  best <- max(fine[which.min(predict(loess(curve ~ grid, span = 0.2), fine))], 0.25)
  data.frame(case = cases$case[i], residual_df = df, deseq2 = cases$prior_variance_decimal[i],
             oracle = sprintf("%.17g", best), floored = !any(fine == best),
             bin_counts = cases$bin_counts[i])
})
table <- do.call(rbind, rows)
write.table(table, output, sep = "\t", quote = FALSE, row.names = FALSE)
steps <- round((as.numeric(table$oracle) - as.numeric(table$deseq2)) / (8 / 999))
cat(sprintf("%d cases; equal to DESeq2 in %d; mean |grid steps| %.2f; max %d\n", nrow(table), sum(steps == 0),
            mean(abs(steps)), max(abs(steps))))
