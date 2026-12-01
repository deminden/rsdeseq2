test_that("primitive Wald log tails preserve rank and Student t semantics", {
  effect <- c(50, 45, 2)
  beta <- matrix(effect, ncol = 1, dimnames = list(NULL, "effect"))
  se <- matrix(1, nrow = 3, ncol = 1, dimnames = list(NULL, "effect"))
  fit <- waldFitRust(baseMean = c(4, 5, 6), beta = beta, betaSE = se)

  ordinary <- results(fit, name = "effect", independentFiltering = FALSE)
  result <- results(fit, name = "effect", independentFiltering = FALSE, logProbabilities = TRUE)
  for (column in names(ordinary)) expect_identical(result[[column]], ordinary[[column]])
  expect_identical(result$pvalue[1:2], c(0, 0))
  expected <- log(2) + stats::pnorm(effect, lower.tail = FALSE, log.p = TRUE)
  expect_equal(result$log_pvalue, expected, tolerance = 1e-12)
  expect_equal(result$log_padj, expected + log(c(3, 1.5, 1)), tolerance = 1e-12)

  student <- results(fit, name = "effect", independentFiltering = FALSE, useT = TRUE,
    degreesOfFreedom = c(5, 7, 9), logProbabilities = TRUE)
  expected <- log(2) + stats::pt(effect, df = c(5, 7, 9), lower.tail = FALSE, log.p = TRUE)
  expect_equal(student$log_pvalue, expected, tolerance = 1e-12)
  expect_equal(exp(student$log_padj), student$padj, tolerance = 1e-12)
})

test_that("primitive LRT log tails use the test statistic and preserve missingness", {
  beta <- matrix(c(9, 3, 0, 0), ncol = 1, dimnames = list(NULL, "effect"))
  se <- matrix(1, nrow = 4, ncol = 1, dimnames = list(NULL, "effect"))
  fit <- lrtFitRust(baseMean = 1:4, beta = beta, betaSE = se,
    lrtStat = c(2000, 1500, 2, NA_real_), lrtDf = 2)
  result <- results(fit, name = "effect", independentFiltering = FALSE, logProbabilities = TRUE)
  expect_equal(result$pvalue, c(0, 0, exp(-1), NA_real_))
  expect_equal(result$log_pvalue, c(-1000, -750, -1, NA_real_))
  expect_equal(result$log_padj, c(-1000 + log(3), -750 + log(1.5), -1, NA_real_))
})

test_that("fitted result log tails honor Cook's masking for cached and selected tests", {
  counts <- .rsdeseq2_test_counts()
  counts[1, 8] <- 2000L
  coldata <- data.frame(condition = factor(rep(c("A", "B"), each = 4)),
    row.names = colnames(counts))
  for (test in c("Wald", "LRT")) {
    dds <- DESeq2::DESeqDataSetFromMatrix(counts, coldata, ~ condition)
    fit <- DESeq(dds, fitType = "mean", test = test,
      reduced = if (test == "LRT") ~ 1 else NULL,
      minReplicatesForReplace = Inf)
    cached <- results(fit, independentFiltering = FALSE, logProbabilities = TRUE)
    selected <- results(fit, name = tail(resultsNames(fit), 1),
      independentFiltering = FALSE, logProbabilities = TRUE)
    expect_true(is.na(cached$log_pvalue[1]), info = test)
    expect_identical(is.na(cached$log_padj), is.na(cached$padj), info = test)
    expect_equal(cached$log_pvalue, selected$log_pvalue, tolerance = 1e-8, info = test)
    expect_equal(exp(cached$log_padj), cached$padj, tolerance = 1e-12, info = test)
  }
})
