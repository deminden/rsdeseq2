#!/usr/bin/env Rscript
# Where the airway ashr difference comes from.
#
# On airway with ~ dex, rsdeseq2's ashr-shrunken fold changes differ from
# DESeq2's far more than any other output. This script runs ashr itself, as
# DESeq2's lfcShrink(type = "ashr") calls it, on DESeq2's maximum-likelihood
# estimates and on rsdeseq2's, and records how far apart the inputs are, how far
# apart ashr's answers are, the log-likelihood of each mixture ashr fits, and
# how far rsdeseq2 is from ashr when both get the same inputs.
#
# Usage (repository root; DESeq2 1.54.2, airway, ashr and rsdeseq2 installed):
#   Rscript --vanilla scripts/validation/probe_airway_ashr_inputs.R [output.tsv]
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(airway)
})
stopifnot(packageVersion("DESeq2") == "1.54.2")
args <- commandArgs(TRUE)
output <- if (length(args)) args[[1]] else "docs/data/airway_dex_ashr_inputs.tsv"
data("airway", package = "airway", envir = environment())
airway$dex <- relevel(factor(airway$dex), "untrt")
dds <- DESeq2::DESeqDataSet(airway, design = ~ dex)
dds <- dds[rowSums(DESeq2::counts(dds)) >= 10, ]

reference <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
candidate <- suppressMessages(rsdeseq2::DESeq(dds, quiet = TRUE))
mle_reference <- DESeq2::results(reference, name = "dex_trt_vs_untrt")
mle_candidate <- rsdeseq2::results(candidate, name = "dextrt")
shrunk_reference <- suppressMessages(DESeq2::lfcShrink(reference, coef = "dex_trt_vs_untrt", type = "ashr"))
shrunk_candidate <- suppressMessages(rsdeseq2::lfcShrink(candidate, coef = "dextrt", type = "ashr"))
ash <- function(mle) ashr::ash(mle$log2FoldChange, mle$lfcSE, mixcompdist = "normal", method = "shrink")
on_reference <- ash(mle_reference)
on_candidate <- ash(mle_candidate)
largest <- function(a, b) max(abs(a - b), na.rm = TRUE)

measures <- c(
  input_log2FoldChange_max_abs_difference = largest(mle_reference$log2FoldChange, mle_candidate$log2FoldChange),
  input_lfcSE_max_abs_difference = largest(mle_reference$lfcSE, mle_candidate$lfcSE),
  ashr_loglik_on_deseq2_inputs = on_reference$loglik,
  ashr_loglik_on_rsdeseq2_inputs = on_candidate$loglik,
  ashr_on_deseq2_inputs_vs_deseq2_max_abs = largest(on_reference$result$PosteriorMean, shrunk_reference$log2FoldChange),
  ashr_on_rsdeseq2_inputs_vs_rsdeseq2_max_abs = largest(on_candidate$result$PosteriorMean, shrunk_candidate$log2FoldChange),
  ashr_on_deseq2_vs_on_rsdeseq2_inputs_max_abs = largest(on_reference$result$PosteriorMean, on_candidate$result$PosteriorMean),
  rsdeseq2_vs_deseq2_max_abs = largest(shrunk_candidate$log2FoldChange, shrunk_reference$log2FoldChange),
  rsdeseq2_vs_deseq2_genes_above_0.001 = sum(abs(shrunk_candidate$log2FoldChange - shrunk_reference$log2FoldChange) > 1e-3, na.rm = TRUE),
  genes = nrow(dds)
)
write.table(data.frame(measure = names(measures), value = sprintf("%.17g", measures)), output,
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), sub("\\.tsv$", ".session.txt", output))
print(measures)
