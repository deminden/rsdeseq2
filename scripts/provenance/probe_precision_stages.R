#!/usr/bin/env Rscript
# Export public DESeq2 stage observations to a fresh directory.

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L)) {
    stop("usage: Rscript probe_precision_stages.R CONTRAST_DIR PANEL_TSV OUTPUT_DIR [MAP_TOLERANCES]")
}
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(packageVersion("DESeq2")) == "1.54.0")

input <- normalizePath(args[[1L]], mustWork = TRUE)
output <- args[[3L]]
if (file.exists(output) || !dir.create(output, recursive = TRUE)) {
    stop("output directory must be new: ", output)
}
read_tsv <- function(path) read.delim(path, check.names = FALSE)
write_tsv <- function(frame, file) {
    for (field in names(frame)) {
        if (is.double(frame[[field]])) {
            values <- frame[[field]]
            frame[[field]] <- ifelse(is.na(values), NA_character_, sprintf("%.17g", values))
        }
    }
    write.table(frame, file.path(output, file), sep = "\t", quote = FALSE,
                row.names = FALSE, na = "NA")
}
ct <- read_tsv(file.path(input, "counts.tsv"))
dt <- read_tsv(file.path(input, "design_matrix.tsv"))
counts <- as.matrix(ct[, -1L, drop = FALSE])
rownames(counts) <- ct[[1L]]
storage.mode(counts) <- "integer"
design <- as.matrix(dt[, -1L, drop = FALSE])
storage.mode(design) <- "double"
stopifnot(identical(colnames(counts), dt[[1L]]))
panel <- read_tsv(args[[2L]])
selected <- panel$gene[panel$contrast == basename(input)]
stopifnot(length(selected) > 0L, !anyDuplicated(selected), all(selected %in% rownames(counts)))

dds <- DESeqDataSetFromMatrix(counts, S4Vectors::DataFrame(row.names = dt[[1L]]), design)
dds <- estimateSizeFactors(dds)
write_tsv(data.frame(sample = colnames(dds), sizeFactor = sizeFactors(dds)), "size_factors.tsv")
dds <- estimateDispersionsGeneEst(dds, quiet = TRUE)
means <- assays(dds)[["mu"]][selected, , drop = FALSE]
write_tsv(data.frame(gene = selected, means, check.names = FALSE), "preliminary_means.tsv")
write_tsv(data.frame(gene = selected, dispGeneEst = mcols(dds)$dispGeneEst[match(selected, rownames(dds))],
                     dispGeneIter = mcols(dds)$dispGeneIter[match(selected, rownames(dds))]),
          "gene_wise.tsv")

dds <- estimateDispersionsFit(dds, fitType = "parametric", quiet = TRUE)
dds <- estimateDispersionsMAP(dds, quiet = TRUE)
trend <- dispersionFunction(dds)
write_tsv(data.frame(fit_type = attr(trend, "fitType"),
                     prior_variance = attr(trend, "dispPriorVar"),
                     log_residual_variance = attr(trend, "varLogDispEsts")),
          "dispersion_prior.tsv")
diagnostics <- as.data.frame(mcols(dds[match(selected, rownames(dds)), ]))
fields <- c("dispFit", "dispMAP", "dispersion", "dispIter", "dispOutlier")
write_tsv(data.frame(gene = selected, diagnostics[, fields, drop = FALSE]), "map.tsv")

if (length(args) == 4L) {
    tolerance <- scan(args[[4L]], quiet = TRUE)
    stopifnot(length(tolerance) > 0L, all(is.finite(tolerance)), all(tolerance >= 0))
    prior <- attr(trend, "dispPriorVar")
    map_tolerance <- lapply(selected, function(gene) {
        fitted <- lapply(tolerance, function(value) {
            estimateDispersionsMAP(dds[gene, ], dispPriorVar = prior,
                                   dispTol = value, quiet = TRUE)
        })
        data.frame(gene = gene, tolerance = tolerance,
                   dispMAP = vapply(fitted, function(fit) mcols(fit)$dispMAP, numeric(1L)),
                   dispIter = vapply(fitted, function(fit) mcols(fit)$dispIter, numeric(1L)))
    })
    write_tsv(do.call(rbind, map_tolerance), "map_tolerance.tsv")
}

dds <- nbinomWaldTest(dds, betaPrior = FALSE, modelMatrix = design,
                     modelMatrixType = "standard", quiet = TRUE)
write_tsv(data.frame(gene = selected, coef(dds)[selected, , drop = FALSE], check.names = FALSE),
          "coefficients.tsv")
write_tsv(data.frame(gene = selected, coef(dds, SE = TRUE)[selected, , drop = FALSE], check.names = FALSE),
          "standard_errors.tsv")
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
