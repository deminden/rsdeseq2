test_that("fitted row policy matches independent masks without R reductions or intermediate BH", {
  counts <- matrix(c(1,5,6,7,0, 1,5,6,0,0, 1,9,5,6,7,
    1,5,6,7,0, 9,5,6,7,0, 1,2,3,4,5),6,5,byrow=TRUE)
  cooks <- matrix(c(10,.1,.2,.3,.4, 10,.1,.2,.3,.4, 10,10,.2,.3,.4,
    NaN,NaN,NaN,NaN,NaN, 5,.1,.2,.3,.4, 10,.1,.2,.3,.4),6,5,byrow=TRUE)
  table <- data.frame(log2FoldChange=seq_len(6)*1.,lfcSE=rep(.5,6),
    stat=seq_len(6)*2.,pvalue=c(.01,.02,.03,.04,.05,.06),cooksOutlier=rep(FALSE,6))
  design <- cbind(1,c(0,0,1,1,1))
  groups <- factor(c("A","A","B","B","B"))
  base <- list(test="Wald",schemaVersion=1L,counts=counts,cooks=cooks,design=design,
    results=list(maxCooks=c(10,10,10,10,5,NA_real_)),
    refitRows=c(FALSE,TRUE,FALSE,FALSE,FALSE,FALSE),
    newAllZeroRows=c(FALSE,FALSE,FALSE,TRUE,FALSE,FALSE))
  variants <- list(matching=list(design=design,colData=data.frame(group=groups)),
    releveled=list(design=design,colData=data.frame(group=relevel(groups,"B"))),
    mismatched=list(design=design,colData=data.frame(group=factor(c("A","B","A","B","B")))),
    numeric=list(design=design,colData=data.frame(group=as.integer(groups))),
    additive=list(design=cbind(design,c(0,1,0,1,0)),colData=data.frame(group=groups)),
    missing=list(design=design,colData=data.frame(group=factor(c("A",NA,"B","B","B")))),
    third_level=list(design=design,colData=data.frame(group=factor(c("A","A","B","B","C")))))
  reference <- function(fit,cutoff) {
    out <- table; zero <- which(fit$newAllZeroRows)
    for(field in c("log2FoldChange","lfcSE","stat")) out[[field]][zero] <- 0
    out$pvalue[zero] <- 1
    out$cooksOutlier[] <- NA
    if(identical(cutoff,FALSE)) return(out)
    if(identical(cutoff,TRUE)) cutoff <- qf(.99,ncol(fit$design),nrow(fit$design)-ncol(fit$design))
    eligible <- ncol(fit$design)==2L && any(vapply(fit$colData,function(x)
      is.factor(x)&&nlevels(x)==2L&&identical(outer(unname(as.character(x)),unname(as.character(x)),"=="),
        outer(unname(fit$design[,2]),unname(fit$design[,2]),"==")),logical(1)))
    maximum <- fit$results$maxCooks; maximum[fit$refitRows|fit$newAllZeroRows] <- 0
    for(gene in seq_len(nrow(counts))) if(!is.na(maximum[gene])) {
      flag <- maximum[gene]>cutoff
      if(flag&&eligible) {
        finite <- which(is.finite(cooks[gene,]))
        index <- if(length(finite)) finite[which.max(cooks[gene,finite])] else integer()
        if(length(index)&&sum(counts[gene,]>counts[gene,index])>=3L) flag <- FALSE
      }
      out$cooksOutlier[gene] <- flag
      if(flag) out$pvalue[gene] <- NA_real_
    }
    out
  }
  policy <- getFromNamespace(".rsdeseq2_fit_cooks_policy","rsdeseq2")
  local_mocked_bindings(.rsdeseq2_bh_adjust=function(...)stop("unexpected preliminary BH"),.package="rsdeseq2")
  cases <- lapply(names(variants), function(name) list(variant=name,cutoff=5))
  cases <- c(cases,list(list(variant="matching",cutoff=0),list(variant="matching",cutoff=FALSE),
    list(variant="matching",cutoff=TRUE),list(variant="additive",cutoff=TRUE)))
  for(case in cases) {
    name <- case$variant;cutoff <- case$cutoff
    fit <- modifyList(base,variants[[name]])
    expected <- reference(fit,cutoff)
    # A production outer product must fail inside the guarded call; the
    # independent reference above deliberately retains the established rule.
    suppressMessages(trace("outer",where=baseenv(),print=FALSE,tracer=quote(stop("R outer used"))))
    actual <- tryCatch(policy(table,fit,cutoff),finally=suppressMessages(untrace("outer",where=baseenv())))
    expect_equal(actual,expected,tolerance=0,info=paste(name,cutoff))
  }
  fit <- modifyList(base,variants$matching)
  corrupt <- fit; corrupt$cooks[1,1] <- Inf
  expect_error(policy(table,corrupt,5),"cooks must contain finite")
  expect_equal(policy(table,fit,5)$cooksOutlier,c(FALSE,FALSE,FALSE,FALSE,FALSE,NA))
  cached <- fit; cached$rawPvalue <- table$pvalue/2
  expect_equal(policy(table,cached,FALSE,cached=TRUE)$pvalue,c(.005,.01,.015,1,.025,.03))
  legacy <- fit; legacy$rawPvalue <- NULL
  expect_error(policy(table,legacy,FALSE,cached=TRUE),"lacks raw p-values")
  legacy$test <- "LRT"; legacy$schemaVersion <- NULL
  expect_error(policy(table,legacy,5),"verified raw statistics")
})

test_that("fitted policy validates probabilities and maxima after replacement overrides", {
  policy <- getFromNamespace(".rsdeseq2_fit_cooks_policy","rsdeseq2")
  out <- data.frame(log2FoldChange=1.,lfcSE=.5,stat=2.,pvalue=.1)
  fit <- list(test="Wald",schemaVersion=1L,results=list(maxCooks=Inf),refitRows=FALSE,newAllZeroRows=FALSE)
  expect_error(policy(out,fit,5),"maxCooks")
  fit$refitRows <- TRUE
  expect_equal(policy(out,fit,5)$pvalue,.1)
  out$pvalue <- 1.2
  expect_error(policy(out,fit,5),"pvalue")
  fit$newAllZeroRows <- TRUE
  expect_equal(policy(out,fit,5)$pvalue,1)
  # Disabled filtering preserves a missing payload and never mutates input.
  out$pvalue <- NA_real_; before <- out
  fit$newAllZeroRows <- FALSE
  expect_identical(policy(out,fit,FALSE),before)
  expect_identical(out,before)
})

test_that("shared fitted policy matches frozen original DESeq2 formula and matrix decisions", {
  r <- jsonlite::fromJSON(test_path("data", "cooks_policy_r462.json"), simplifyVector=FALSE)
  values <- function(x) as.double(unlist(x))
  matrixRows <- function(x, ncol) matrix(values(x), ncol=ncol, byrow=TRUE)
  decode <- function(x) vapply(x,function(v) {
    if(is.null(v)) return(NA_real_)
    bytes <- as.raw(strtoi(substring(v,seq(1,15,2),seq(2,16,2)),16L))
    readBin(bytes,"double",n=1,size=8,endian="big")
  },numeric(1))
  bits <- function(x) lapply(x,function(v) if(is.na(v))NULL else writeBin(v,raw(),size=8,endian="big"))
  expect_length(r$cases,12L)
  for(case in r$cases) {
    fields <- lapply(case$factors,function(f) factor(as.integer(unlist(f$codes)),levels=seq_len(f$levels)))
    names(fields) <- vapply(case$factors,`[[`,character(1),"name")
    cd <- as.data.frame(fields)
    # Original numeric fields are absent from this factor-only context. They
    # must never acquire eligibility from an unrelated two-level factor.
    fit <- list(test="Wald",schemaVersion=2L,
      designOrigin=list(kind=case$kind,variables=as.character(unlist(case$variables))),
      colData=cd,design=matrixRows(case$design,case$coefficients),
      counts=matrixRows(r$counts,r$samples),cooks=matrixRows(r$cooks,r$samples),
      results=list(maxCooks=values(r$maximum)))
    table <- data.frame(log2FoldChange=rep(1,r$genes),lfcSE=rep(.5,r$genes),
      stat=rep(2,r$genes),pvalue=decode(case$raw_pvalue),cooksOutlier=rep(FALSE,r$genes))
    original <- table
    actual <- rsdeseq2:::.rsdeseq2_fit_cooks_policy(table,fit,as.double(r$cutoff))
    expect_identical(bits(actual$pvalue),bits(decode(case$pvalue)),info=case$name)
    expect_identical(bits(rsdeseq2:::.rsdeseq2_bh_adjust(actual$pvalue)),bits(decode(case$padj)),info=case$name)
    expect_identical(is.na(actual$pvalue)&!is.na(table$pvalue),as.logical(unlist(case$masked)),info=case$name)
    expect_identical(actual$cooksOutlier,as.logical(unlist(case$masked)),info=case$name)
    expect_identical(table,original,info=case$name)
  }
})

test_that("a refitted gene can retain a Cook's outlier in an ineligible group", {
  # Groups A and B permit replacement. Group C has only four samples.
  design <- cbind(Intercept = 1, B = as.numeric(1:18 %in% 8:14), C = as.numeric(1:18 > 14))
  counts <- rbind(
    outer(0:5, 0:17, function(i, j) 10 + (i + j) %% 5),
    newZero = c(50000, rep(0, 17)),
    replaced = c(30000, rep(10, 17)),
    mixed = c(30000, rep(10, 16), 30000)
  )
  rownames(counts)[1:6] <- paste0("g", 1:6)
  colnames(counts) <- rownames(design) <- paste0("s", 1:18)
  for (test in c("Wald", "LRT")) {
    fit <- DESeq(list(counts = counts, design = design), fitType = "mean", test = test,
                 reduced = if (test == "LRT") design[, 1, drop = FALSE] else NULL)
    expect_true(fit$refitRows[9])
    expect_true(is.na(fit$results$pvalue[9]))
    expect_true(is.finite(fit$rawPvalue[9]))
    expect_true(fit$newAllZeroRows[7])
    requests <- list(default = list(), contrast = list(contrast = c(0, -1, 1)),
                     unmasked = list(cooksCutoff = FALSE))
    batch <- resultsList(fit, requests)
    expect_identical(batch$default, results(fit))
    expect_identical(batch$contrast, results(fit, contrast = c(0, -1, 1)))
    expect_identical(batch$unmasked$pvalue[9], fit$rawPvalue[9])
    expect_identical(results(fit, cooksCutoff = fit$results$maxCooks[9])$pvalue[9],
                     fit$rawPvalue[9])
    for (output in batch[c("default", "contrast")]) {
      expect_true(is.na(output$pvalue[9]))
      expect_true(is.na(output$padj[9]))
      expect_true(is.finite(output$pvalue[8]))
      expect_equal(output$pvalue[7], 1)
    }
    expect_true(batch$default$cooksOutlier[9])
    expect_equal(batch$default$padj, fit$results$padj, tolerance = 0)
  }
})

test_that("results() masks remaining outliers of refitted genes as DESeq2 does", {
  skip_if_not_installed("DESeq2")
  set.seed(1)
  # Groups A and B permit replacement; C has only four samples.
  condition <- factor(rep(c("A", "B", "C"), c(7, 7, 4)))
  counts <- matrix(stats::rnbinom(400 * 18, mu = 100, size = 5), 400, 18)
  counts[1, c(1, 18)] <- 60000
  counts[2, 1] <- 60000
  counts[3, ] <- c(60000, rep(0, 17))
  storage.mode(counts) <- "integer"
  dimnames(counts) <- list(paste0("g", 1:400), paste0("s", 1:18))
  samples <- data.frame(condition, row.names = colnames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, samples, ~condition)
  reference <- DESeq2::DESeq(dds, quiet = TRUE)
  fit <- suppressWarnings(DESeq(dds, quiet = TRUE))
  expect_true(is.na(DESeq2::results(reference)$pvalue[1]))
  for (k in 2:3) {
    expected <- as.data.frame(DESeq2::results(reference, name = DESeq2::resultsNames(reference)[k]))
    actual <- as.data.frame(results(fit, name = resultsNames(fit)[k]))
    for (column in c("log2FoldChange", "pvalue", "padj")) {
      expect_identical(is.na(actual[[column]]), is.na(expected[[column]]))
      expect_equal(actual[[column]], expected[[column]], tolerance = 1e-6)
    }
  }
})

test_that("refits with normalization factors start where DESeq2's do", {
  skip_if_not_installed("DESeq2")
  set.seed(20261223)
  planted <- 1:10
  mean <- exp(stats::runif(400, log(20), log(2000)))
  factors <- matrix(exp(stats::rnorm(400 * 14, 0, 0.1)), 400, 14)
  # Factors of the refitted genes vary far more than those of the others.
  factors[planted, ] <- factors[planted, ] * rep(rep(exp(seq(-1.5, 1.5, length.out = 7)), 2), each = 10)
  factors <- factors / exp(rowMeans(log(factors)))
  counts <- matrix(stats::rnbinom(400 * 14, mu = mean * factors, size = 1 / (0.02 + 2 / mean)), 400, 14)
  counts[planted, 1] <- 200000L
  storage.mode(counts) <- "integer"
  dimnames(counts) <- dimnames(factors) <- list(paste0("g", 1:400), paste0("s", 1:14))
  samples <- data.frame(condition = factor(rep(c("A", "B"), each = 7)), row.names = colnames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, samples, ~condition)
  DESeq2::normalizationFactors(dds) <- factors
  for (test in c("Wald", "LRT")) {
    arguments <- list(dds, quiet = TRUE, test = test)
    if (test == "LRT") arguments$reduced <- ~1
    reference <- suppressWarnings(do.call(DESeq2::DESeq, arguments))
    fit <- suppressWarnings(do.call(DESeq, arguments))
    expect_true(all(S4Vectors::mcols(fit)$replace[planted]))
    expect_equal(unname(S4Vectors::mcols(fit)$dispersion[planted]),
                 DESeq2::dispersions(reference)[planted], tolerance = 1e-7)
    expected <- as.data.frame(DESeq2::results(reference))
    actual <- as.data.frame(results(fit))
    for (column in c("log2FoldChange", "pvalue", "padj")) {
      expect_identical(is.na(actual[[column]]), is.na(expected[[column]]))
      expect_equal(actual[[column]], expected[[column]], tolerance = 1e-6)
    }
  }
})
