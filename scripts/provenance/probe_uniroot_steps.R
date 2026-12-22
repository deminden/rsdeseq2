#!/usr/bin/env Rscript
# Record every point at which stats::uniroot evaluates a function, for a set
# of test functions, at its default tolerance. The sequences fix the step
# rule of the bracketing root finder used for apeglm's adaptive prior
# variance (docs/provenance/specs/uniroot_steps.md).
#
# Black-box only: the functions are written here and uniroot is called as a
# user would call it.
#
# Usage: Rscript --vanilla scripts/provenance/probe_uniroot_steps.R output_dir
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "docs/provenance/observations/uniroot_steps_r462"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(20261222)
# Each case: a function family and its parameters, so the same function can
# be rebuilt elsewhere from the table.
prior_case <- function(n, spread) {
  s <- exp(rnorm(n, -1, spread)); x <- rnorm(n, 0, sqrt(0.3 + s^2)) * sample(c(0.2, 1, 3), n, TRUE)
  list(family = "prior", x = x, s = s, lower = 1e-6, upper = 400)
}
f_prior <- function(c) function(a) { w <- 1 / (2 * (a + c$s^2)^2); sum((c$x^2 - c$s^2) * w) / sum(w) - a }
f_poly <- function(c) function(z) (z - c$r) * (1 + c$k * (z - c$r)^2)
f_exp <- function(c) function(z) exp(c$k * (z - c$r)) - 1
cases <- c(
  lapply(1:40, function(i) prior_case(sample(c(5, 50, 500), 1), runif(1, 0.2, 2))),
  lapply(1:30, function(i) list(family = "poly", r = runif(1, -5, 5), k = 10^runif(1, -3, 2),
                                lower = -10 - runif(1) * 50, upper = 10 + runif(1) * 50)),
  lapply(1:30, function(i) list(family = "exp", r = runif(1, -3, 3), k = 10^runif(1, -1, 0.7),
                                lower = -6 - runif(1) * 4, upper = 6 + runif(1) * 4))
)
rows <- list(); params <- list()
for (i in seq_along(cases)) {
  c <- cases[[i]]
  f <- switch(c$family, prior = f_prior(c), poly = f_poly(c), exp = f_exp(c))
  if (f(c$lower) * f(c$upper) >= 0) next  # no bracket: apeglm returns the lower end
  seen <- numeric()
  g <- function(z) { seen <<- c(seen, z); f(z) }
  u <- uniroot(g, c(c$lower, c$upper))
  rows[[i]] <- data.frame(case = i, family = c$family, lower = sprintf("%a", c$lower), upper = sprintf("%a", c$upper),
                          root = sprintf("%a", u$root), iterations = u$iter,
                          evaluations = paste(sprintf("%a", seen), collapse = ","))
  params[[i]] <- data.frame(case = i, family = c$family,
                            r = if (is.null(c$r)) NA else sprintf("%a", c$r), k = if (is.null(c$k)) NA else sprintf("%a", c$k),
                            x = if (is.null(c$x)) NA else paste(sprintf("%a", c$x), collapse = ","),
                            s = if (is.null(c$s)) NA else paste(sprintf("%a", c$s), collapse = ","))
}
write.table(do.call(rbind, rows), file.path(out, "sequences.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, params), file.path(out, "functions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(R.version.string, paste("tol", format(.Machine$double.eps^0.25, digits = 17))), file.path(out, "session.txt"))
