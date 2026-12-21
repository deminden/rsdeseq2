\name{vst}
\alias{vst}
\alias{varianceStabilizingTransformation}
\alias{rlog}
\title{Variance-stabilizing and regularized-log transformations}
\description{
Transforms the counts of a \code{DESeqDataSet} to a log2-like scale with
roughly constant variance, as DESeq2's functions of the same names do. The
transformations run in the package's Rust library.
}
\usage{
vst(object, blind = TRUE, nsub = 1000L,
  fitType = c("parametric", "local", "mean"), nproc = 1L)

varianceStabilizingTransformation(object, blind = TRUE,
  fitType = c("parametric", "local", "mean"), nproc = 1L)

rlog(object, blind = TRUE, intercept, betaPriorVar,
  fitType = c("parametric", "local", "mean"), nproc = 1L)
}
\arguments{
\item{object}{A \code{DESeqDataSet}.}
\item{blind}{Whether to ignore the design and fit dispersions with an
intercept-only model.}
\item{nsub}{Number of genes used to fit the fast VST trend, chosen among genes
with mean normalized count above 5. The transform errors if fewer genes
qualify.}
\item{fitType}{Dispersion trend: \code{"parametric"}, \code{"local"} or
\code{"mean"}.}
\item{nproc}{Number of worker threads.}
\item{intercept, betaPriorVar}{Optional frozen gene intercepts on the log2
scale and their shared sample-effect prior variance; supply both together.}
}
\details{
\code{vst} fits the dispersion trend on a subset of \code{nsub} genes;
\code{varianceStabilizingTransformation} uses all genes. Differences from
DESeq2: \code{nproc} is an additional argument and \code{fitType =
"glmGamPoi"} is not supported.
}
\value{A \code{DESeqTransform} object.}
\seealso{\code{\link{DESeq}}}
\examples{
if (requireNamespace("DESeq2", quietly = TRUE)) {
  set.seed(1)
  counts <- matrix(rnbinom(3000, mu = 100, size = 10), nrow = 500,
                   dimnames = list(paste0("g", 1:500), paste0("s", 1:6)))
  colData <- data.frame(condition = factor(rep(c("A", "B"), each = 3)),
                        row.names = colnames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, colData, ~ condition)
  transformed <- vst(dds, nsub = 200L, fitType = "local")
  dim(SummarizedExperiment::assay(transformed))
}
}
