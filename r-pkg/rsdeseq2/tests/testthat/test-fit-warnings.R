fit_warning_classes <- function(expression) {
  classes <- character()
  withCallingHandlers(expression, warning = function(condition) {
    classes <<- c(classes, class(condition)[[1L]])
    invokeRestart("muffleWarning")
  })
  setdiff(classes, "rsdeseq2_many_outliers")
}

testthat::test_that("covariates in raw units are named in a warning", {
  counts <- outer(seq_len(40), seq_len(16), function(gene, sample) {
    as.integer(40 + 5 * gene + (gene * 7 + sample * 13 + gene * sample) %% 31)
  })
  dimnames(counts) <- list(paste0("g", seq_len(40)), paste0("s", seq_len(16)))
  year <- rep(2001:2008, 2)
  design <- cbind(Intercept = 1, year = year, group = rep(0:1, each = 8))
  testthat::expect_warning(DESeq(counts, design = design, quiet = TRUE), "Centre and scale year,",
                 class = "rsdeseq2_unscaled_covariates")
  design[, "year"] <- (year - mean(year)) / sd(year)
  testthat::expect_false("rsdeseq2_unscaled_covariates" %in%
                 fit_warning_classes(DESeq(counts, design = design, quiet = TRUE)))
})

testthat::test_that("genes with unreliable statistics are counted", {
  results <- list(unscaledColumns = c(FALSE, FALSE), conditionNumbers = c(3, 3),
                  notConverged = 2, nonzeroRows = 9, overshotDispersions = 1)
  classes <- fit_warning_classes(
    rsdeseq2:::.rsdeseq2_fit_warnings(results, c("Intercept", "group")))
  testthat::expect_identical(classes, c("rsdeseq2_not_converged", "rsdeseq2_overshot_dispersions"))
  results[c("notConverged", "overshotDispersions")] <- 0
  testthat::expect_silent(rsdeseq2:::.rsdeseq2_fit_warnings(results, c("Intercept", "group")))
})
