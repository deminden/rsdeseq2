\name{results}
\alias{results}
\alias{resultsNames}
\alias{resultsList}
\title{Extract result tables from a fit}
\description{
\code{results} returns the result table for one coefficient or contrast, with
DESeq2's Cook's masking and independent filtering. \code{resultsNames} lists
the coefficient names. \code{resultsList} evaluates several requests on one fit,
reusing the validated fit across bounded native batches.
}
\usage{
results(object, contrast = NULL, name = NULL, listValues = c(1, -1),
  reference = NULL, lfcThreshold = 0,
  altHypothesis = c("greaterAbs", "lessAbs", "greater", "less",
  "greaterAbs2014", "greaterAbsUPSHOT"), useT = FALSE,
  degreesOfFreedom = NULL, alpha = 0.1,
  independentFiltering = TRUE, cooksCutoff = TRUE, ...,
  logProbabilities = FALSE)

resultsNames(object, ...)

resultsList(object, requests, ..., batchSize = 32L)
}
\arguments{
\item{object}{A fit from \code{\link{DESeq}}, a fitted \code{DESeqDataSet}, a
primitive Wald or LRT fit from \code{\link{waldFitRust}} or
\code{\link{lrtFitRust}}, or a compatible list-like object.}
\item{contrast}{A character triplet \code{c(factor, numerator, denominator)},
a list of coefficient names, or a numeric vector over the coefficients.}
\item{name}{A coefficient name, as from \code{resultsNames}.}
\item{listValues}{Weights for the two parts of a list contrast.}
\item{reference}{Optional reference level for a factor-level contrast.}
\item{lfcThreshold}{Non-negative log2 fold-change threshold for the Wald test.}
\item{altHypothesis}{Alternative hypothesis for a thresholded test.}
\item{useT}{Use Student t tails instead of normal tails.}
\item{degreesOfFreedom}{Scalar or per-gene degrees of freedom with
\code{useT = TRUE}.}
\item{alpha}{Target false discovery rate for independent filtering.}
\item{independentFiltering}{Whether to apply independent filtering.}
\item{cooksCutoff}{\code{TRUE} for the automatic Cook's cutoff, \code{FALSE}
or \code{NULL} to switch masking off, or a non-negative number. Masking does
not change which counts \code{DESeq()} replaced.}
\item{...}{For \code{results} and \code{resultsNames}, unused; unknown
arguments are an error. For \code{resultsList}, common \code{results}
arguments, which each request can override.}
\item{logProbabilities}{Add natural-log \code{log_pvalue} and \code{log_padj}
columns, which keep the ordering of p-values too small to represent.}
\item{requests}{A list of argument lists for \code{results}; an empty list
requests the default result. Outer names are kept.}
\item{batchSize}{Maximum native requests per chunk, from 1 to 64.}
}
\details{
Differences from DESeq2: \code{resultsNames} returns the model-matrix column
names, such as \code{conditionB}, where DESeq2 returns \code{condition_B_vs_A};
use those names or a contrast triplet such as
\code{c("condition", "B", "A")}. \code{logProbabilities} is an additional argument.
\code{tidy}, \code{format}, \code{saveCols}, \code{test}, \code{addMLE},
\code{filter}, \code{theta}, \code{filterFun}, \code{minmu}, \code{parallel} and
\code{BPPARAM} are not supported and give an error. For a fitted
\code{DESeqDataSet} the result is a \code{DESeqResults} object; otherwise a
data frame with the same columns. An LRT result reports the requested
coefficient or contrast as its fold change and keeps the full-versus-reduced
statistic and p-value.
}
\value{
\code{results}: a result table with \code{baseMean}, \code{log2FoldChange},
\code{lfcSE}, \code{stat}, \code{pvalue} and \code{padj}.
\code{resultsNames}: a character vector. \code{resultsList}: a list of result
tables in request order.
}
\seealso{\code{\link{DESeq}}, \code{\link{lfcShrink}}}
\examples{
set.seed(1)
counts <- matrix(rnbinom(600, mu = 100, size = 10), nrow = 100,
                 dimnames = list(paste0("g", 1:100), paste0("s", 1:6)))
design <- cbind(Intercept = 1, treated = rep(0:1, each = 3))
rownames(design) <- colnames(counts)
fit <- DESeq(counts, design = design)
resultsNames(fit)
res <- results(fit, name = "treated", alpha = 0.05)
summary(res$padj)
resultsList(fit, list(default = list(), strict = list(name = "treated", alpha = 0.01)))
}
