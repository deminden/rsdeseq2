#!/usr/bin/env Rscript
# Probe R's log-gamma and logarithm on independent and captured arguments.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
if (length(args) == 1L) {
  trials <- utils::read.delim(args[[1L]], check.names = FALSE)
  x <- trials$count + 1 / exp(trials$log_alpha)
} else {
  counts <- c(11, 12, 97, 511, 4095, 65534, 262143, 1e6, 4934720, 1e8, 1e9)
  shapes <- c(1 / 61, 0.3, 1.5, 64.25, 128.125)
  x <- sort(unique(c(2 ^ seq(log2(10), 30, length.out = 1537L),
                    as.vector(outer(counts, shapes, "+")))))
}
x <- x[x > 10]
values <- data.frame(x = x, log_x = log(x), log_gamma = lgamma(x))
for (name in names(values)) values[[name]] <- sprintf("%.17g", values[[name]])
utils::write.table(values, sep = "\t", quote = FALSE, row.names = FALSE)
