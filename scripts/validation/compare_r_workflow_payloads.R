#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("usage: BASELINE CANDIDATE")

baseline <- readRDS(args[[1L]])
candidate <- readRDS(args[[2L]])
if (!identical(baseline, candidate, num.eq = FALSE, single.NA = FALSE)) {
  stop("Workflow payloads differ: ", args[[1L]], " and ", args[[2L]])
}
