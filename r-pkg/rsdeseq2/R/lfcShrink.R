lfcShrink <- function(dds, coef = NULL, type = "normal", res = NULL,
                      contrast = NULL,
                      lfcThreshold = 0, svalue = FALSE,
                      independentFiltering = TRUE, alpha = 0.1,
                      apeAdapt = TRUE, apeMethod = "nbinomCR",
                      useReplaced = FALSE, quiet = FALSE, ...) {
  dots <- list(...)
  if (length(dots) && identical(type, "normal")) {
    argumentNames <- names(dots)
    if (is.null(argumentNames)) argumentNames <- rep("...", length(dots))
    argumentNames[!nzchar(argumentNames)] <- "..."
    stop(sprintf("unsupported lfcShrink arguments: %s", paste(argumentNames, collapse = ", ")), call. = FALSE)
  }
  if (!is.character(type) || length(type) != 1L || is.na(type) ||
      !type %in% c("normal", "ashr", "apeglm")) {
    stop("type must be 'normal', 'ashr', or 'apeglm'", call. = FALSE)
  }
  if (is.null(coef) == is.null(contrast)) {
    stop("supply exactly one of coef or contrast", call. = FALSE)
  }
  if (!is.logical(svalue) || length(svalue) != 1L || is.na(svalue)) {
    stop("svalue must be TRUE or FALSE", call. = FALSE)
  }
  if (svalue && identical(type, "normal")) {
    stop("svalue is not supported by type='normal'", call. = FALSE)
  }
  if (length(lfcThreshold) != 1L || is.na(lfcThreshold) || !is.finite(lfcThreshold) || lfcThreshold < 0) {
    stop("lfcThreshold must be a finite non-negative number", call. = FALSE)
  }
  if (!is.logical(independentFiltering) || length(independentFiltering) != 1L || is.na(independentFiltering)) {
    stop("independentFiltering must be TRUE or FALSE", call. = FALSE)
  }
  if (length(alpha) != 1L || is.na(alpha) || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a finite number between 0 and 1", call. = FALSE)
  }
  if (!is.logical(apeAdapt) || length(apeAdapt) != 1L || is.na(apeAdapt)) {
    stop("apeAdapt must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.character(apeMethod) || length(apeMethod) != 1L || is.na(apeMethod) || !nzchar(apeMethod)) {
    stop("apeMethod must be a non-empty string", call. = FALSE)
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("quiet must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(useReplaced) || length(useReplaced) != 1L || is.na(useReplaced)) {
    stop("useReplaced must be TRUE or FALSE", call. = FALSE)
  }
  if (identical(type, "apeglm")) {
    if (!quiet) {
      message("using 'apeglm' for LFC shrinkage")
    }
    return(.rsdeseq2_lfc_shrink_apeglm(
      dds, coef, contrast, res, lfcThreshold, svalue,
      independentFiltering, alpha, apeAdapt, apeMethod, quiet, dots, useReplaced
    ))
  }
  if (identical(type, "ashr")) {
    return(.rsdeseq2_lfc_shrink_ashr(
      dds, coef, contrast, res, lfcThreshold, svalue,
      independentFiltering, alpha, dots
    ))
  }
  .rsdeseq2_lfc_shrink_dataset(
    dds, coef, contrast, res, lfcThreshold, independentFiltering, alpha, useReplaced
  )
}

# Counts for shrinkage methods that refit them: the replaced counts when the
# caller asks for them and DESeq() replaced any.
.rsdeseq2_shrinkage_counts <- function(dds, useReplaced) {
  if (useReplaced && "replaceCounts" %in% SummarizedExperiment::assayNames(dds)) {
    SummarizedExperiment::assay(dds, "replaceCounts")
  } else {
    SummarizedExperiment::assay(dds, "counts")
  }
}

# The alpha a result table was made with, else the lfcShrink() argument.
.rsdeseq2_result_alpha <- function(res, alpha) {
  candidates <- list(
    tryCatch(S4Vectors::metadata(res)$alpha, error = function(e) NULL),
    tryCatch(S4Vectors::metadata(res)$independentFiltering$alpha, error = function(e) NULL),
    attr(res, "independentFiltering")$alpha)
  for (value in candidates) {
    if (is.numeric(value) && length(value) == 1L && !is.na(value)) return(value)
  }
  alpha
}

# Warn when significant genes had counts replaced and their shrunken fold change
# has the opposite sign to the maximum-likelihood one, as DESeq2 1.54.1 does
# (docs/provenance/specs/deseq2_1542_additions.md).
.rsdeseq2_replaced_sign_warning <- function(type, genes, mle, shrunk, padj, alpha, replaced) {
  if (is.null(replaced) || is.null(padj)) return(invisible(NULL))
  # Opposite signs, compared without arithmetic: positive or negative differ.
  disagree <- !is.na(padj) & padj < alpha & replaced %in% TRUE &
    !is.na(mle) & !is.na(shrunk) & ((mle > 0) != (shrunk > 0) | (mle < 0) != (shrunk < 0))
  if (!any(disagree)) return(invisible(NULL))
  shown <- genes[disagree]
  listed <- if (length(shown) > 5L) paste0(paste(shown[seq_len(5L)], collapse = ", "), ", ...") else
    paste(shown, collapse = ", ")
  message <- sprintf(paste0(
    "%d gene(s) with padj < %s had outlier counts replaced and now have a shrunken ",
    "log2 fold change of the opposite sign to the unshrunken one: %s. %s shrinkage ",
    "refits the original counts while the p-values come from the replaced counts. ",
    "Use useReplaced = TRUE to shrink the replaced counts, or ",
    "DESeq(minReplicatesForReplace = Inf) to keep the counts as given."),
    length(shown), format(alpha), listed, type)
  warning(structure(class = c("rsdeseq2_replaced_sign_disagreement", "warning", "condition"),
                    list(message = message, call = NULL)))
}
