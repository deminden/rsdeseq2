# Validate mutable dataset input before using the retained native fit.
.rsdeseq2_fitted_view <- function(object) {
  fit <- S4Vectors::metadata(object)$rsdeseq2RustFit
  if (is.null(fit) || !inherits(fit, "rsdeseq2RustFit")) {
    stop("DESeqDataSet must be fitted with rsdeseq2::DESeq() before using fitted state", call. = FALSE)
  }
  invalid <- function(field) stop(sprintf("Fitted dataset %s changed; refit with rsdeseq2::DESeq()", field), call. = FALSE)
  counts <- SummarizedExperiment::assay(object, "counts")
  if (!identical(colnames(counts), colnames(fit$counts)) || ncol(counts) != ncol(fit$counts)) invalid("samples")
  if (is.null(rownames(counts)) || is.null(rownames(fit$counts)) || anyDuplicated(rownames(counts))) invalid("gene identities")
  rows <- match(rownames(counts), rownames(fit$counts))
  if (anyNA(rows) || !length(rows)) invalid("genes")
  # A dataset that still holds every gene in order needs no copies of the fit.
  whole <- identical(rows, seq_len(nrow(fit$counts)))
  pick <- function(x) {
    if (whole) x else if (is.null(dim(x))) x[rows] else x[rows, , drop = FALSE]
  }
  equal <- function(a, b) {
    identical(a, b) || identical(dim(a), dim(b)) && length(a) == length(b) &&
      isTRUE(all.equal(as.vector(a), as.vector(b), tolerance = 0, check.attributes = FALSE))
  }
  if (!equal(counts, pick(fit$counts))) invalid("counts")
  cd <- as.data.frame(SummarizedExperiment::colData(object))
  currentOrigin <- .rsdeseq2_formula_origin(methods::slot(object,"design"))
  if(is.null(fit$designOrigin)&&!identical(fit$schemaVersion,2L)) {
    # Older dataset objects still carry their live formula; raw legacy fit
    # lists without that context keep the explicit legacy policy instead.
    .rsdeseq2_result_design_origin(fit)
    fit$designOrigin <- currentOrigin
  } else if(!identical(.rsdeseq2_result_design_origin(fit),currentOrigin)) invalid("formula origin")
  frame <- .rsdeseq2_model_frame(methods::slot(object, "design"), data = cd)
  orderedFactors <- names(frame)[vapply(frame, is.ordered, logical(1))]
  if (!is.null(fit$orderedFactors) && !identical(fit$orderedFactors, orderedFactors)) invalid("ordered factor metadata")
  if (length(orderedFactors)) fit$orderedFactors <- orderedFactors
  design <- .rsdeseq2_model_matrix(methods::slot(object, "design"), data = frame)
  if (!identical(dimnames(design), dimnames(fit$design)) || !equal(design, fit$design)) invalid("design")
  state <- S4Vectors::metadata(object)$rsdeseq2Normalization
  offsets <- .rsdeseq2_model_offsets(frame)
  if (is.null(state) && !is.null(offsets)) invalid("offset provenance")
  if (!is.null(state) && !equal(offsets, state$offsets)) invalid("offsets")
  nf <- DESeq2::normalizationFactors(object)
  storedNF <- if (is.null(fit$normalizationFactors)) NULL else pick(fit$normalizationFactors)
  if (!equal(nf, storedNF)) invalid("normalization factors")
  if (!equal(DESeq2::sizeFactors(object), fit$sizeFactors)) invalid("size factors")
  weights <- if ("weights" %in% SummarizedExperiment::assayNames(object)) SummarizedExperiment::assay(object, "weights") else NULL
  storedWeights <- if (is.null(fit$weights)) NULL else pick(fit$weights)
  if (!equal(weights, storedWeights)) invalid("weights")
  if (!equal(S4Vectors::mcols(object)$dispersion, pick(fit$dispersions))) invalid("dispersions")
  for (name in fit$resultsNames) {
    j <- match(name, fit$resultsNames)
    if (!equal(S4Vectors::mcols(object)[[paste0("MLE_", name)]], fit$beta[rows, j])) invalid("coefficients")
    if (!equal(S4Vectors::mcols(object)[[paste0("SE_", name)]], fit$betaSE[rows, j])) invalid("standard errors")
  }
  for (name in c("mu", "cooks")) {
    if (!equal(SummarizedExperiment::assay(object, name), pick(fit[[name]]))) invalid(name)
  }
  for (name in c("dispFit", "baseMean", "baseVar", "allZero")) {
    if (!equal(S4Vectors::mcols(object)[[name]], pick(fit[[name]]))) invalid(name)
  }
  for (name in c("betaConv", "maxCooks")) {
    stored <- if (name == "betaConv") fit$results$converged else fit$results$maxCooks
    if (!equal(S4Vectors::mcols(object)[[name]], pick(stored))) invalid(name)
  }
  eligible <- any(fit$replaceable)
  if (!equal(S4Vectors::mcols(object)$replace,
             if (eligible) pick(fit$replace) else NULL)) invalid("replacement flags")
  if (!equal(SummarizedExperiment::colData(object)$replaceable,
             if (eligible) fit$replaceable else NULL)) invalid("replacement eligibility")
  for (name in c("replaceCounts", "replaceCooks")) {
    current <- if (name %in% SummarizedExperiment::assayNames(object)) SummarizedExperiment::assay(object, name) else NULL
    stored <- if (fit$nRefit > 0L) {
      if (name == "replaceCounts") pick(fit$replaceCounts) else pick(fit$cooks)
    } else NULL
    if (!equal(current, stored)) invalid(name)
  }
  vectors <- c("baseMean", "baseVar", "allZero", "replace", "refitRows", "newAllZeroRows",
               "dispersions", "dispFit", "rawPvalue", "rawStat", "lrtStat", "lrtPvalue")
  matrices <- c("beta", "betaSE", "mu", "cooks", "replaceCounts", "normalizationFactors", "weights", "counts")
  for (name in vectors) if (!is.null(fit[[name]])) fit[[name]] <- pick(fit[[name]])
  for (name in matrices) if (!is.null(fit[[name]])) fit[[name]] <- pick(fit[[name]])
  if (!whole) fit$betaCovariance <- fit$betaCovariance[rows, , , drop = FALSE]
  fit$results <- pick(fit$results)
  fit$nRefit <- .rsdeseq2_formula_request(list(operation = "evaluate", collation = "C",
    expressions = list(.rsdeseq2_formula_ast(quote(sum(refitRows | newAllZeroRows, na.rm = TRUE)))),
    variables = list(refitRows = fit$refitRows, newAllZeroRows = fit$newAllZeroRows)))[[1L]]
  fit$colData <- cd
  fit
}
