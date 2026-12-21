\name{rsdeseq2-primitives}
\alias{rsdeseq2-primitives}
\alias{estimateSizeFactorsRust}
\alias{normalizedCountsRust}
\alias{baseMeanRust}
\alias{baseMetadataRust}
\alias{applyCooksCutoffRust}
\alias{resultsTableRust}
\alias{waldFitRust}
\alias{lrtFitRust}
\alias{resultsNamesRust}
\alias{resolveResultsContrastRust}
\alias{applyIndependentFilteringRust}
\alias{deseq2McolsDiagnosticsRust}
\alias{rsdeseq2DiagnosticSchemaRust}
\alias{estimateDispersionsRust}
\alias{nbinomWaldTestRust}
\alias{nbinomLRTRust}
\title{Low-level Rust stages}
\description{
Individual stages of the DESeq2 workflow on plain vectors and matrices: size
factors, normalized counts, dispersions, result-table assembly, Cook's masking,
independent filtering and contrast resolution. Most analyses need only
\code{\link{DESeq}} and \code{\link{results}}; these functions serve
pipelines that compute or replace one stage.
}
\usage{
estimateSizeFactorsRust(counts, method = c("ratio", "poscounts"),
  geoMeans = NULL, controlGenes = NULL, native = TRUE)

normalizedCountsRust(counts, sizeFactors = NULL,
  normalizationFactors = NULL, native = TRUE)

baseMeanRust(counts, sizeFactors = NULL, normalizationFactors = NULL,
  native = TRUE)

baseMetadataRust(counts, sizeFactors = NULL, normalizationFactors = NULL,
  weights = NULL, native = TRUE)

applyCooksCutoffRust(pvalue, maxCooks, cooksCutoff, counts = NULL,
  cooks = NULL, lowCountHeuristic = FALSE, native = TRUE)

resultsTableRust(baseMean, log2FoldChange = NULL, lfcSE = NULL,
  stat = NULL, pvalue = NULL, padj = NULL, dispersion = NULL,
  converged = NULL, contrast = NULL, rowNames = NULL)

waldFitRust(baseMean, beta, betaCovariance = NULL, betaSE = NULL,
  resultsNames = NULL, counts = NULL, sampleLevels = NULL,
  factorLevels = NULL, factorReferences = NULL, modelMatrix = NULL,
  colData = NULL, rowNames = NULL)

lrtFitRust(baseMean, beta, betaCovariance = NULL, betaSE = NULL,
  lrtStat, lrtPvalue = NULL, lrtDf = NULL, resultsNames = NULL,
  counts = NULL, sampleLevels = NULL, factorLevels = NULL,
  factorReferences = NULL, modelMatrix = NULL, colData = NULL,
  rowNames = NULL)

resultsNamesRust(object)

resolveResultsContrastRust(contrast, resultsNames, listValues = c(1, -1),
  reference = NULL)

applyIndependentFilteringRust(results, alpha = 0.1, theta = NULL,
  enabled = TRUE)

deseq2McolsDiagnosticsRust(nGenes, test = c("none", "Wald", "LRT"),
  rowNames = NULL, betaConv = NULL, fullBetaConv = NULL,
  reducedBetaConv = NULL, betaIter = NULL, reducedBetaIter = NULL,
  deviance = NULL, maxCooks = NULL)

rsdeseq2DiagnosticSchemaRust(native = FALSE)

estimateDispersionsRust(counts, design,
  fitType = c("parametric", "local", "mean"), nproc = 1L)

nbinomWaldTestRust(baseMean = NULL, beta = NULL, betaCovariance = NULL,
  betaSE = NULL, resultsNames = NULL, counts = NULL,
  sampleLevels = NULL, factorLevels = NULL, factorReferences = NULL,
  modelMatrix = NULL, colData = NULL, rowNames = NULL, object = NULL, ...)

nbinomLRTRust(baseMean = NULL, beta = NULL, betaCovariance = NULL,
  betaSE = NULL, lrtStat = NULL, lrtPvalue = NULL, lrtDf = NULL,
  resultsNames = NULL, counts = NULL, sampleLevels = NULL, factorLevels = NULL,
  factorReferences = NULL, modelMatrix = NULL, colData = NULL,
  rowNames = NULL, object = NULL, ...)
}
\arguments{
\item{counts}{Numeric or integer matrix with genes in rows and samples in columns.}
\item{method}{Size-factor method, either \code{"ratio"} or \code{"poscounts"}.}
\item{geoMeans}{Optional supplied geometric means, one per gene.}
\item{controlGenes}{Optional control-gene subset, as logical, numeric, or row-name values.}
\item{native}{Whether to use the registered native \code{.Call} bridge when
available.}
\item{sizeFactors}{Positive numeric size factors, one per sample. In high-level
fitting, these are used when normalization factors are absent.}
\item{normalizationFactors}{Positive numeric matrix with the same dimensions as
\code{counts}; these preempt size factors in high-level fitting.}
\item{weights}{Optional finite non-negative observation-weight matrix for base
metadata or high-level fitting.}
\item{pvalue}{Numeric p-value vector with values in \code{[0, 1]} or \code{NA}.}
\item{maxCooks}{Numeric vector of maximum Cook's distances, one per p-value.}
\item{cooksCutoff}{For fitted objects, TRUE uses the automatic Cook's cutoff, FALSE or NULL disables masking, and a non-negative finite number sets the cutoff. Explicit masking requires retained fitted Cook's context.}
\item{cooks}{Optional Cook's distance matrix for the low-count heuristic.}
\item{lowCountHeuristic}{Whether to apply the explicit two-group low-count Cook's heuristic.}
\item{baseMean}{Numeric base mean vector, one per gene.}
\item{log2FoldChange, lfcSE, stat}{Optional numeric result vectors, one per gene.}
\item{padj}{Optional BH-adjusted p-values. If omitted and \code{pvalue} is
supplied, they are computed in Rust.}
\item{dispersion}{Optional numeric final dispersion vector, one per gene.}
\item{converged}{Optional logical convergence vector, one per gene.}
\item{beta}{Numeric matrix of log2-scale beta estimates, genes by coefficients.}
\item{betaCovariance}{Optional numeric array of log2-scale beta covariances,
genes by coefficients by coefficients. Required for multi-coefficient
contrast standard errors.}
\item{betaSE}{Optional numeric matrix of coefficient standard errors with the
same shape as \code{beta}.}
\item{lrtStat}{Non-negative LRT statistic vector, one per gene.}
\item{lrtPvalue}{Optional LRT p-value vector, one per gene. If omitted,
\code{lrtDf} is required and p-values are computed from chi-square tails.}
\item{lrtDf}{Optional scalar or per-gene positive LRT degrees of freedom.}
\item{resultsNames}{Coefficient names corresponding to \code{beta} columns.}
\item{sampleLevels}{Optional character vector of factor levels, one per sample,
used for character contrast all-zero handling.}
\item{factorLevels}{Optional named list of factor levels. For character
contrasts, the first level is used as the reference when \code{reference} is
not supplied, matching DESeq2 fitted-object behavior.}
\item{factorReferences}{Optional named character vector or list of factor
reference levels used for character contrast resolution.}
\item{modelMatrix}{Optional numeric model matrix, samples by coefficients, used
for numeric/list contrast all-zero handling.}
\item{colData}{Optional sample metadata used to derive factor levels and
character contrast sample-level vectors.}
\item{contrast}{DESeq2-style contrast specification: character triplet, list, or
numeric vector. For normal \code{lfcShrink}, numeric vectors refer to expanded
design coefficients and require a supplied result table.}
\item{listValues}{Two numeric weights for list contrasts.}
\item{reference}{Optional reference level for factor-level contrast resolution.}
\item{results}{Primitive result data frame containing at least
\code{baseMean}, \code{pvalue}, and \code{padj}.}
\item{alpha}{Target FDR threshold for independent-filter rejection counting.}
\item{theta}{Optional independent-filter quantile grid. When omitted, the
DESeq2-style default grid starts at the fraction of zero \code{baseMean} values
and ends at \code{0.95}, or \code{1.0} if that fraction is at least
\code{0.95}.}
\item{enabled}{Whether to apply independent filtering. If false, regular BH
adjustment is recomputed and filtering metadata records the disabled state.}
\item{nGenes}{Number of genes for diagnostic metadata helpers.}
\item{test}{Diagnostic schema mode.}
\item{rowNames}{Optional row names for diagnostic metadata.}
\item{betaConv, fullBetaConv, reducedBetaConv}{Optional logical convergence vectors.}
\item{betaIter, reducedBetaIter}{Optional non-negative iteration-count vectors.}
\item{deviance}{Optional numeric deviance diagnostic vector.}
\item{object}{A primitive \code{waldFitRust()} or \code{lrtFitRust()} object
for implemented \code{results()} behavior, a list-like primitive Wald/LRT input,
or an already-fitted DESeq2-shaped list/S4-like object with compatible \code{mcols}
fields for direct \code{results()} dispatch, \code{nbinomWaldTestRust()}, or
\code{nbinomLRTRust()}.}
\item{fitType, nproc}{Dispersion trend and thread count.}
\item{design}{Numeric model matrix with one row per sample.}
\item{...}{Additional options passed to the selected optional shrinkage
package. Normal shrinkage rejects unsupported arguments.}
}
\details{
\code{resultsTableRust} assembles already-computed vectors into a result table;
it does not run a test, replacement or independent filtering.
\code{waldFitRust} and \code{lrtFitRust} package already-computed fits, and
\code{nbinomWaldTestRust} and \code{nbinomLRTRust} accept the same fields, or
a list-like object holding them. Explicit arguments override extracted fields,
including \code{NULL} to clear an optional one; unknown arguments are an error.
Overriding an LRT statistic or degrees of freedom recomputes the p-value unless
\code{lrtPvalue} is supplied. \code{resolveResultsContrastRust} resolves
character, list and numeric contrasts with DESeq2's all-zero rules.
\code{applyIndependentFilteringRust} applies filtered BH adjustment and stores
the filter in the \code{"independentFiltering"} attribute. When
\code{normalizationFactors} are supplied they take precedence over
\code{sizeFactors}. All arithmetic runs in Rust.
}
\value{
A numeric vector or matrix, a data frame, or a fit object, depending on the
function.
}
\seealso{\code{\link{DESeq}}, \code{\link{results}}}
\examples{
counts <- matrix(c(10L, 12L, 20L, 24L, 0L, 3L, 5L, 7L, 100L, 80L, 90L, 120L),
                 nrow = 3, byrow = TRUE,
                 dimnames = list(c("g1", "g2", "g3"), paste0("s", 1:4)))
factors <- estimateSizeFactorsRust(counts)
normalizedCountsRust(counts, sizeFactors = factors)
fit <- waldFitRust(c(10, 20), cbind(Intercept = c(1, 1), condition = c(2, -1)),
                   betaSE = matrix(0.5, 2, 2))
results(fit, name = "condition")
}
