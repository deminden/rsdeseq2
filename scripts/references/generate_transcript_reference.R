# References for the transcript-level tests, from edgeR, DESeq2 and the fixture's
# quantifications.
#
# Rscript generate_transcript_reference.R crates/rsdeseq2/tests/data/transcripts
#
# Writes overdispersions of every quantification at transcript and gene level
# (edgeR), a DESeq2 analysis of the rounded divided counts with length offsets,
# and edgeR's usage statistics at DESeq2's dispersions.
suppressMessages({library(edgeR); library(DESeq2)})
root <- commandArgs(trailingOnly = TRUE)[[1L]]
output <- file.path(root, "reference")
dir.create(output, showWarnings = FALSE)
exact <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))
save <- function(table, name) {
  table[] <- lapply(table, function(x) if (is.numeric(x)) exact(x) else as.character(x))
  write.table(table, file.path(output, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
quiet <- function(expr) { sink(nullfile()); on.exit(sink()); suppressMessages(force(expr)) }
map <- read.delim(file.path(root, "tx2gene.tsv"))
for (tool in c("kallisto", "kallistors", "kallistors_0.11", "salmon_bootstrap", "salmon_gibbs")) {
  dirs <- sort(list.dirs(file.path(root, tool), recursive = FALSE))
  salmon <- startsWith(tool, "salmon")
  options <- list(sample.dirs = dirs, divide = FALSE, remove.version = FALSE, verbose = FALSE)
  fit <- quiet(do.call(if (salmon) catchSalmon else catchKallisto, options))
  save(data.frame(name = rownames(fit), overdispersion = fit$genes$Overdispersion,
    average = fit$genes$AveEffLen, range = fit$genes$Max2MinEffLen), paste0(tool, ".tsv"))
  options <- c(options, list(tx2gene = map, gene.length = "tximport"))
  gene <- quiet(do.call(if (salmon) catchSalmonGene else catchKallistoGene, options))
  save(data.frame(name = rownames(gene), overdispersion = gene$genes$Overdispersion), paste0(tool, "_genes.tsv"))
}
rsem <- quiet(catchRSEM(parent.dir = file.path(root, "rsem"), files = c("sample1.isoforms.results", "sample2.isoforms.results"),
  ngibbs = 200, divide = FALSE, remove.version = FALSE, verbose = FALSE))
save(data.frame(name = rownames(rsem), overdispersion = rsem$genes$Overdispersion), "rsem.tsv")

# Differential expression: DESeq2 on the counts and lengths a tximport user would pass.
counts <- round(fit$counts / fit$genes$Overdispersion)
storage.mode(counts) <- "integer"
colnames(counts) <- basename(dirs)
design <- as.matrix(read.delim(file.path(root, "design.tsv"), row.names = 1))
info <- data.frame(treated = factor(design[, "treated"]), row.names = colnames(counts))
lengths <- fit$other$effective.length
dimnames(lengths) <- dimnames(counts)
txi <- list(counts = counts, abundance = counts, length = lengths, countsFromAbundance = "no")
dds <- quiet(DESeqDataSetFromTximport(txi, info, ~ treated))
wald <- quiet(DESeq(dds)); lrt <- quiet(DESeq(dds, test = "LRT", reduced = ~ 1))
factors <- normalizationFactors(wald)
result <- as.data.frame(results(wald)); ratio <- as.data.frame(results(lrt))
save(data.frame(transcript = rownames(result), result[c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")],
  dispersion = dispersions(wald), lrtStat = ratio$stat, lrtPvalue = ratio$pvalue), "deseq2.tsv")
save(data.frame(transcript = rownames(factors), factors), "deseq2_factors.tsv")

# Differential usage at those dispersions. edgeR's quasi-F times its degrees of
# freedom and quasi-dispersion is the deviance difference.
kept <- which(rowSums(counts) > 0)
qlf <- glmQLFit(counts[kept, ], design, dispersion = dispersions(wald)[kept], offset = log(factors[kept, ]), legacy = TRUE)
splice <- function(fit) diffSplice(fit, coef = 2, geneid = map$gene[match(rownames(counts)[kept], map$transcript)],
  exonid = rownames(counts)[kept], verbose = FALSE)
usage <- splice(qlf)
# Fold changes without edgeR's prior count.
qlf$coefficients <- qlf$unshrunk.coefficients
effects <- splice(qlf)
gene <- as.character(usage$gene.genes$GeneID)
df <- as.integer(table(usage$genes$GeneID)[gene]) - 1L
save(data.frame(gene = gene, df = df, stat = usage$gene.F[, 1] * df * usage$gene.s2.post), "usage_genes.tsv")
position <- match(usage$genes$GeneID, gene)
save(data.frame(transcript = usage$genes$ExonID, stat = usage$t[, 1]^2 * usage$gene.s2.post[position],
  log2FoldChange = effects$coefficients[, 1] / log(2)), "usage_transcripts.tsv")
writeLines(c(R.version.string, paste(c("edgeR", "limma", "DESeq2", "rhdf5"),
  vapply(c("edgeR", "limma", "DESeq2", "rhdf5"), function(p) as.character(packageVersion(p)), ""))),
  file.path(output, "versions.txt"))
