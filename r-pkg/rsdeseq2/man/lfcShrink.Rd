\name{lfcShrink}
\alias{lfcShrink}
\title{Shrink log2 fold changes}
\description{
Shrinks the log2 fold changes of a fitted \code{DESeqDataSet} with the normal
prior, or with the methods of the ashr or apeglm packages. All fitting runs in
the package's Rust library; ashr and apeglm are not called.
}
\usage{
lfcShrink(dds, coef = NULL, type = "normal", res = NULL, contrast = NULL,
  lfcThreshold = 0, svalue = FALSE, independentFiltering = TRUE,
  alpha = 0.1, apeAdapt = TRUE, apeMethod = "nbinomCR",
  useReplaced = FALSE, quiet = FALSE, ...)
}
\arguments{
\item{dds}{A \code{DESeqDataSet} fitted with \code{rsdeseq2::DESeq()}.}
\item{coef}{A coefficient name or one-based index from \code{resultsNames(dds)}.
Names are the model-matrix column names, such as \code{conditionB}, not
DESeq2's \code{condition_B_vs_A}.}
\item{type}{\code{"normal"}, \code{"ashr"} or \code{"apeglm"}.}
\item{res}{Optional result table with \code{log2FoldChange} and \code{lfcSE};
by default it is computed with \code{\link{results}}.}
\item{contrast}{A contrast instead of \code{coef}. For normal shrinkage a
numeric vector refers to the expanded design and needs \code{res}.}
\item{lfcThreshold}{Non-negative log2 fold-change threshold.}
\item{svalue}{Return s-values instead of p-values (\code{"ashr"} and
\code{"apeglm"} only).}
\item{independentFiltering, alpha}{Passed to \code{\link{results}} when
\code{res} is not supplied.}
\item{apeAdapt}{Whether apeglm adapts its prior from the supplied estimates and
standard errors.}
\item{apeMethod}{apeglm optimization method, such as \code{"nbinomCR"},
\code{"nbinomR"} or \code{"general"}.}
\item{useReplaced}{For \code{"normal"} and \code{"apeglm"}, shrink the
outlier-replaced counts from \code{DESeq()} instead of the original counts.}
\item{quiet}{Whether to suppress messages.}
\item{...}{Further options for \code{"ashr"} and \code{"apeglm"}, such as a
prior family or \code{max.grid.evaluations}. Normal shrinkage rejects them.}
}
\details{
With the default \code{useReplaced = FALSE}, normal and apeglm shrinkage refit
the original counts while the p-values come from the fit on replaced counts.
As in DESeq2 1.54.1, a warning of class
\code{rsdeseq2_replaced_sign_disagreement} then lists significant replaced
genes whose shrunken fold change has the opposite sign to the unshrunken one.

Shrinkage warnings carry the class \code{rsdeseq2_<kind>} and the class
\code{rsdeseq2_shrinkage_warning}; their text is rsdeseq2's own and differs
from ashr's and apeglm's. Differences from DESeq2: \code{parallel},
\code{BPPARAM}, \code{format}, \code{saveCols} and \code{returnList} are not
supported.
}
\value{A \code{DESeqResults} object with shrunken \code{log2FoldChange} and
posterior \code{lfcSE}, and s-values when requested.}
\seealso{\code{\link{DESeq}}, \code{\link{results}}}
\examples{
if (requireNamespace("DESeq2", quietly = TRUE)) {
  set.seed(1)
  counts <- matrix(rnbinom(600, mu = 100, size = 10), nrow = 100,
                   dimnames = list(paste0("g", 1:100), paste0("s", 1:6)))
  colData <- data.frame(condition = factor(rep(c("A", "B"), each = 3)),
                        row.names = colnames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, colData, ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  shrunk <- lfcShrink(dds, coef = "conditionB", type = "normal")
  head(shrunk)
}
}
