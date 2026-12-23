# Diagnostics and the shrinkage option added in DESeq2 1.54.1 and 1.54.2,
# against data/deseq2_1542_additions_r462.json
# (scripts/references/generate_deseq2_1542_additions_reference.R).

.additions_reference <- function() {
  jsonlite::fromJSON(test_path("data", "deseq2_1542_additions_r462.json"), simplifyVector = FALSE)
}
.additions_matrix <- function(rows, genes = NULL) {
  counts <- do.call(rbind, lapply(rows, function(row) as.integer(unlist(row))))
  dimnames(counts) <- list(if (is.null(genes)) sprintf("g%03d", seq_len(nrow(counts))) else unlist(genes),
                           sprintf("s%02d", seq_len(ncol(counts))))
  counts
}
.additions_dataset <- function(counts) {
  group <- factor(rep(c("a", "b"), length.out = ncol(counts)))
  DESeq2::DESeqDataSetFromMatrix(counts, data.frame(group = group, row.names = colnames(counts)), ~ group)
}
.capture_classes <- function(expr) {
  classes <- character()
  value <- withCallingHandlers(expr,
    warning = function(w) { classes <<- c(classes, class(w)[[1L]]); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = value, classes = classes)
}

testthat::test_that("DESeq warns when more than warnOutliersFraction of genes have outliers", {
  testthat::skip_if_not_installed("DESeq2")
  reference <- .additions_reference()
  for (case in reference$outlier_cases) {
    run <- .capture_classes(rsdeseq2::DESeq(.additions_dataset(.additions_matrix(case$counts)), quiet = TRUE))
    testthat::expect_identical("rsdeseq2_many_outliers" %in% run$classes, isTRUE(case$many_outliers_warning),
                               info = case$name)
  }
  counts <- .additions_matrix(reference$outlier_cases[[2L]]$counts)
  quiet <- .capture_classes(rsdeseq2::DESeq(.additions_dataset(counts), quiet = TRUE, warnOutliersFraction = 0.5))
  testthat::expect_false("rsdeseq2_many_outliers" %in% quiet$classes)
  testthat::expect_error(rsdeseq2::DESeq(.additions_dataset(counts), warnOutliersFraction = 2),
                         "warnOutliersFraction")
})

testthat::test_that("DESeq notes designs with many samples and few coefficients", {
  testthat::skip_if_not_installed("DESeq2")
  note <- function(samples, quiet) {
    set.seed(samples)
    counts <- matrix(stats::rpois(60L * samples, 100), 60L, samples,
                     dimnames = list(sprintf("g%02d", 1:60), sprintf("s%02d", seq_len(samples))))
    messages <- character()
    withCallingHandlers(rsdeseq2::DESeq(.additions_dataset(counts), quiet = quiet),
      message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") },
      warning = function(w) invokeRestart("muffleWarning"))
    any(grepl("coefficient", messages))
  }
  testthat::expect_false(note(50L, FALSE))
  testthat::expect_true(note(51L, FALSE))
  testthat::expect_false(note(51L, TRUE))
})

testthat::test_that("lfcShrink useReplaced and the sign warning follow DESeq2 1.54.2", {
  testthat::skip_if_not_installed("DESeq2")
  reference <- .additions_reference()$shrinkage
  counts <- .additions_matrix(reference$counts, reference$genes)
  fit <- suppressWarnings(rsdeseq2::DESeq(.additions_dataset(counts), quiet = TRUE))
  testthat::expect_identical(unname(S4Vectors::mcols(fit)$replace %in% TRUE), unlist(reference$replaced))
  res <- rsdeseq2::results(fit, name = "groupb")
  for (case in reference$cases) {
    if (identical(case$type, "apeglm")) testthat::skip_if_not_installed("apeglm")
    run <- .capture_classes(rsdeseq2::lfcShrink(fit, coef = "groupb", type = case$type, res = res,
                                                 quiet = TRUE, useReplaced = case$use_replaced))
    label <- sprintf("%s useReplaced=%s", case$type, case$use_replaced)
    testthat::expect_identical("rsdeseq2_replaced_sign_disagreement" %in% run$classes,
                               isTRUE(case$sign_warning), info = label)
    expected <- as.numeric(unlist(case$log2_fold_change))
    tolerance <- if (identical(case$type, "apeglm")) 1e-4 else 1e-6
    testthat::expect_equal(unname(run$value$log2FoldChange), expected, tolerance = tolerance, info = label)
  }
})

testthat::test_that("precision = \"deseq2\" reproduces DESeq2 when the Cox-Reid determinant underflows", {
  testthat::skip_if_not_installed("DESeq2")
  # The simulation of scripts/provenance/probe_cox_reid_determinant_range.R.
  pairs <- 80L
  set.seed(33)
  mean <- 500 * exp(rnorm(10, 0, 1.2))
  subject <- exp(matrix(rnorm(10 * pairs, 0, 0.3), 10, pairs))
  mu <- mean * cbind(subject, subject)
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 10), 10)
  storage.mode(counts) <- "integer"
  dimnames(counts) <- list(paste0("g", 1:10), paste0("s", seq_len(2 * pairs)))
  info <- data.frame(row.names = colnames(counts), pair = factor(rep(seq_len(pairs), 2)),
                     condition = factor(rep(c("r", "t"), each = pairs)))
  design <- stats::model.matrix(~ pair + condition, info)
  reference <- DESeq2::DESeq(
    DESeq2::DESeqDataSetFromMatrix(counts, info, ~ pair + condition),
    fitType = "mean", quiet = TRUE
  )
  expected <- unname(DESeq2::dispersions(reference))
  reproduced <- rsdeseq2::DESeq(counts, design = design, fitType = "mean", quiet = TRUE, precision = "deseq2")
  default <- rsdeseq2::DESeq(counts, design = design, fitType = "mean", quiet = TRUE)
  testthat::expect_equal(unname(reproduced$dispersions), expected, tolerance = 1e-6)
  testthat::expect_equal(unname(default$dispersions), expected, tolerance = 0.02)
  testthat::expect_gt(max(abs(default$dispersions / reproduced$dispersions - 1)), 1e-5)
})
