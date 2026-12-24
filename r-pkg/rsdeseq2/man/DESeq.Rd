\name{DESeq}
\alias{DESeq}
\alias{fitRust}
\title{Fit a DESeq2 model in Rust}
\description{
Estimates size factors and dispersions, fits the negative-binomial GLM and
tests each gene, with the defaults of DESeq2's \code{DESeq()}, including
Cook's outlier replacement. All arithmetic runs in the package's Rust
library. \code{fitRust} is another name for \code{DESeq}.
}
\usage{
DESeq(object, fitType = c("parametric", "local", "mean"),
  test = c("Wald", "LRT"), engine = "rust",
  nproc = 1L, design = NULL, reduced = NULL, sizeFactors = NULL,
  normalizationFactors = NULL, weights = NULL,
  minReplicatesForReplace = 7L, quiet = FALSE,
  warnOutliersFraction = 0.01, ...,
  precision = c("compatible", "converged", "deseq2"))

fitRust(object, fitType = c("parametric", "local", "mean"),
  test = c("Wald", "LRT"), engine = "rust",
  nproc = 1L, design = NULL, reduced = NULL, sizeFactors = NULL,
  normalizationFactors = NULL, weights = NULL,
  minReplicatesForReplace = 7L, quiet = FALSE,
  warnOutliersFraction = 0.01, ...,
  precision = c("compatible", "converged", "deseq2"))
}
\arguments{
\item{object}{A count matrix (genes in rows, samples in columns), a list with
\code{counts} and \code{design}, or a \code{DESeqDataSet}.}
\item{fitType}{Dispersion trend: \code{"parametric"}, \code{"local"} or
\code{"mean"}.}
\item{test}{\code{"Wald"} or \code{"LRT"}.}
\item{engine}{Must be \code{"rust"}.}
\item{nproc}{Number of worker threads. Results are identical for any value.}
\item{design, reduced}{Full and reduced numeric model matrices, or formulas for
\code{DESeqDataSet} input. Formula calls must use supported built-in
transforms; custom functions are not supported, so precompute a numeric model
matrix to use one.}
\item{sizeFactors}{Positive size factors, one per sample, used when
normalization factors are absent.}
\item{normalizationFactors}{Positive matrix with the dimensions of the counts;
it takes precedence over size factors.}
\item{weights}{Optional finite non-negative observation-weight matrix.}
\item{minReplicatesForReplace}{Smallest number of samples in a design group for
outlier counts to be replaced and the gene refitted. At least 3, or \code{Inf}
to fit the counts as given. The default is 7.}
\item{quiet}{Whether to suppress messages.}
\item{warnOutliersFraction}{Warn, with class \code{rsdeseq2_many_outliers}, when
more than this fraction of genes with non-zero counts have a sample whose
Cook's distance exceeds the replacement cutoff. The default is 0.01, as in
DESeq2 1.54.2.}
\item{...}{Not used; unknown arguments are an error.}
\item{precision}{The default \code{"compatible"} follows DESeq2 1.54.2
fitting and stopping rules. \code{"converged"} solves the fitting equations to
tighter tolerances for numerical validation and unusual fits; it can give
different standard errors and significance calls and takes about eight times as
long. \code{"deseq2"} is \code{"compatible"} plus DESeq2's arithmetic where
the Cox-Reid determinant leaves the double range, as in paired designs of about
80 pairs or more. DESeq2's dispersions can be wrong there, so use it only to
reproduce DESeq2.}
}
\details{
For matrix and list input the result is an \code{rsdeseq2RustFit} list. For a
\code{DESeqDataSet} it is the dataset with the fit stored in its metadata,
fitted size or normalization factors, and, after replacement, the
\code{replaceCounts} assay and \code{replace} row metadata.

Differences from DESeq2: \code{precision} and \code{engine} are additional
arguments; \code{betaPrior}, \code{modelMatrixType}, \code{useT},
\code{minmu}, \code{parallel} and \code{BPPARAM} are not supported and give an
error; \code{fitType = "glmGamPoi"} is not supported. Messages and warnings use
rsdeseq2's own wording and classes. With more than 50 samples and at most two
coefficients a note suggests modelling technical variation, as DESeq2 1.54.2
does.

Three warnings mark statistics that can be wrong, in DESeq2 as well:
\code{rsdeseq2_unscaled_covariates} names numeric covariates to centre and
scale, \code{rsdeseq2_not_converged} counts genes whose fit did not converge, and
\code{rsdeseq2_overshot_dispersions} counts genes whose dispersion search stopped
at its lower bound. \code{precision = "converged"} avoids all three.
}
\value{
An \code{rsdeseq2RustFit} list for matrix and list input, or the fitted
\code{DESeqDataSet}. Use \code{\link{results}} to extract a result table.
}
\seealso{\code{\link{results}}, \code{\link{lfcShrink}},
\code{\link{vst}}, \code{\link{rsdeseq2-primitives}}}
\examples{
set.seed(1)
counts <- matrix(rnbinom(600, mu = 100, size = 10), nrow = 100,
                 dimnames = list(paste0("g", 1:100), paste0("s", 1:6)))
design <- cbind(Intercept = 1, treated = rep(0:1, each = 3))
rownames(design) <- colnames(counts)
fit <- DESeq(counts, design = design)
head(results(fit, name = "treated"))
}
