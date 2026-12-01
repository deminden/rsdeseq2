#!/usr/bin/env python3
"""Check that the R and C package sources keep numerical work in Rust."""

import argparse
import json
from pathlib import Path
import re
import shlex
import subprocess

ROOT = Path(__file__).resolve().parents[2]

R_POLICY = r"""
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[[1L]], pattern = "\\.R$", full.names = TRUE)
if (!length(files)) stop("no R wrapper sources")

objects <- strsplit(paste(
  "! != $ %in% & && ( :: < <- <<- <= = == > >= [ [[ { | || ~",
  "all all.equal all.vars any anyDuplicated anyNA as.call as.character as.data.frame",
  "as.double as.environment as.integer as.list as.logical as.matrix as.name as.numeric as.vector",
  "asNamespace assign attr baseenv bindingIsActive bindingIsLocked body break c call character",
  "class colnames data.frame deparse1 dim dimnames emptyenv environment exists for formals",
  "format function get getExportedValue getNamespaceName getOption grep grepl gsub identical",
  "if ifelse inherits integer intersect invisible is.array is.call is.character is.data.frame",
  "is.double is.factor is.finite is.function is.infinite is.integer is.list is.logical is.matrix",
  "is.na is.nan is.null is.numeric is.object is.ordered is.primitive is.symbol is.vector isNamespace",
  "isS4 isTRUE length levels list logical ls make.names match match.arg match.call matrix message",
  "missing names nchar ncol next nlevels nrow numeric nzchar parent.env parent.frame paste paste0",
  "quote rbind rep requireNamespace return rownames search seq.int seq_along seq_len setdiff setequal",
  "sort sprintf startsWith stop storage.mode structure sub substring switch tryCatch typeof",
  "unclass unique unlist unname vector warning which while xor .Call"
), " ", fixed = TRUE)[[1L]]
namespaced <- strsplit(paste(
  "base::icuGetCollate base::levels base::substitute DESeq2::DESeqResults",
  "DESeq2::DESeqTransform DESeq2::dispersionFunction DESeq2::normalizationFactors DESeq2::sizeFactors",
  "S4Vectors::DataFrame S4Vectors::SimpleList S4Vectors::mcols S4Vectors::metadata",
  "SummarizedExperiment::assay SummarizedExperiment::assayNames SummarizedExperiment::assays",
  "SummarizedExperiment::colData methods::is methods::isClass methods::new methods::slot",
  "methods::slotNames stats::formula stats::setNames stats::terms utils::modifyList",
  "utils::packageVersion utils::tail"
), " ", fixed = TRUE)[[1L]]

# These are existing bounds checks, integer indices, and display metadata.
exceptions <- list(
  "arguments.R" = c("fitTypeUsed+1L"),
  "ashr-count-likelihoods.R" = c("-1L"),
  "DESeq.R" = c("seq_len(ncol(design))-1L", 'match(fitType,c("parametric","local","mean"))-1L',
               'match(test,c("Wald","LRT"))-1L', "floor(nproc)", "floor(minReplicatesForReplace)"),
  "estimateSizeFactors.R" = c('match(method,c("ratio","poscounts"))-1L'),
  "formula-frame.R" = c("-1L", "i+1L"),
  "formula-validation.R" = c("length(trusted)+1L", "length(x)-1L", "i+1L", "depth+1L"),
  "frozen-local.R" = c('do.call(base::substitute,list(as.name(name),env))'),
  "lfc-shrink-apeglm.R" = c("floor(coef)", "round(lfcThreshold,3)"),
  "lfc-shrink-ashr.R" = c("floor(coef)"),
  "lfc-shrink-expanded.R" = c("-nrow(expanded)", "-1L", "-1"),
  "lfc-shrink-normal.R" = c("-1L", "interceptIndex-1L", "floor(coef)"),
  "likelihood-expressions.R" = c("length(x)-1L", "i+1L", "depth+1L"),
  "model-matrix.R" = c("1L+is.ordered(value)",
    'match(coding,c("contr.treatment","contr.sum","contr.helmert","contr.poly","contr.SAS"))-1L'),
  "results-contrast-names.R" = c("-1", "nchar(prefix)+1L", "abs(negativeWeight)"),
  "results-list.R" = c("start+batchSize-1L", "start+batchSize",
    "floor(batchSize)", "min(start+batchSize-1L,length(selected))"),
  "results-objects.R" = c('get(symbol,envir=asNamespace(namespace),mode="function")(object)'),
  "results-request.R" = c("-1"),
  "results-statistics.R" = c('match(alternative,c("greaterAbs","greaterAbsUPSHOT","greaterAbs2014","lessAbs","greater","less"))-1L'),
  "transforms.R" = c("-1L", "seq_len(ncol(design))-1L", "floor(nproc)", "floor(nsub)",
    'match(backendFitType,c("parametric","local","mean"))-1L'),
  "compatibility.R" = c("floor(controlGenes)", "floor(nGenes)", "floor(value)")
)
ast_text <- function(node) gsub("[[:space:]]+", "", paste(deparse(node, width.cutoff=500L), collapse=""))
children <- function(node, start=1L) {
  items <- as.list(node)
  ids <- seq_along(items)
  lapply(ids[ids >= start], function(i) {
    if (identical(unname(items[i]), list(quote(expr=)))) NULL else items[[i]]
  })
}
name_of <- function(node) {
  if (is.symbol(node)) as.character(node) else ast_text(node)
}

defined <- character()
gather <- function(node) {
  if (!is.call(node)) return(invisible(NULL))
  op <- name_of(node[[1L]])
  if (op %in% c("quote", "~")) return(invisible(NULL))
  if (op %in% c("<-", "<<-") && is.symbol(node[[2L]]) &&
      is.call(node[[3L]]) && identical(node[[3L]][[1L]], quote(`function`))) {
    defined <<- c(defined, as.character(node[[2L]]))
  }
  for (child in children(node, 2L)) gather(child)
}
sources <- lapply(files, parse, keep.source=FALSE)
for (source in sources) for (node in source) gather(node)

failures <- character()
record <- function(file, node, reason) {
  summary <- paste(deparse(node, nlines=1L), collapse=" ")
  failures <<- c(failures, paste0(file, ": ", reason, " in ", summary))
}
callback_allowed <- function(callback) {
  if (is.symbol(callback)) return(name_of(callback) %in% c(objects, defined))
  if (!is.call(callback)) return(FALSE)
  op <- name_of(callback[[1L]])
  op == "function" || (op == "::" && ast_text(callback) %in% namespaced) ||
    (op == "Negate" && length(callback) == 2L && callback_allowed(callback[[2L]]))
}
visit <- function(node, file) {
  if (!is.call(node)) return(invisible(NULL))
  head <- node[[1L]]
  op <- name_of(head)
  if (op %in% c("quote", "~")) return(invisible(NULL))
  if (op %in% c("lapply", "vapply", "Filter", "Negate")) {
    position <- if (op %in% c("lapply", "vapply")) 3L else 2L
    arguments <- as.list(node)
    if ("FUN" %in% names(arguments)) {
      callback <- arguments[["FUN"]]
    } else {
      callback <- if (length(node) >= position) node[[position]] else NULL
    }
    if (!callback_allowed(callback)) record(file, node, "invalid structural callback")
  } else if (!op %in% c(objects, namespaced, defined) &&
             !(op == "-" && length(node) == 2L && is.numeric(node[[2L]]) &&
               length(node[[2L]]) == 1L && is.finite(node[[2L]]) &&
               abs(node[[2L]]) <= .Machine$integer.max && node[[2L]] == as.integer(node[[2L]])) &&
             !ast_text(node) %in% exceptions[[basename(file)]]) {
    record(file, node, paste("disallowed operation", op))
  }
  if (op == "function") {
    for (default in children(node[[2L]])) visit(default, file)
    visit(node[[3L]], file)
    return(invisible(NULL))
  }
  for (child in children(node, 2L)) visit(child, file)
}
for (index in seq_along(sources)) {
  for (node in sources[[index]]) visit(node, files[[index]])
}
if (length(failures)) {
  writeLines(unique(failures), stderr())
  quit(status = 1L)
}
"""

FLOATING_TYPES = {"float", "double", "long double", "__float128", "_Float16", "_Float128"}
C_SCALAR_TRANSPORT = {
    "Rf_asReal", "Rf_ScalarReal", "REAL_ELT", "SET_REAL_ELT",
    "R_IsNA", "R_IsNaN", "R_finite", "isnan", "isfinite",
    "__builtin_isfinite", "__builtin_isnan", "__builtin_nan", "__builtin_nanf",
    "__builtin_huge_val", "__builtin_huge_valf",
}
C_NONFLOAT_MATH = re.compile(r"^(?:__builtin_)?(?:sincos|ilogb|lround|llround|lrint|llrint)[fl]?$")


def floating(node):
    kind = node.get("type", {})
    name = kind.get("desugaredQualType", kind.get("qualType", ""))
    return re.sub(r"\b(const|volatile|_Atomic)\b", "", name).strip() in FLOATING_TYPES


def direct_callee(node):
    if node.get("kind") == "DeclRefExpr":
        return node.get("referencedDecl", {}).get("name", "")
    children = node.get("inner", [])
    return direct_callee(children[0]) if children else ""


def bridge_findings(node, source, source_dir):
    location = node.get("range", {}).get("begin", {})
    location = location.get("expansionLoc", location)
    if "file" in location and Path(location["file"]).resolve().parent != source_dir:
        return
    children = node.get("inner", [])
    operation = node.get("opcode")
    kind = node.get("kind")
    problem = None
    if kind in {"BinaryOperator", "CompoundAssignOperator"}:
        if operation in {"+", "-", "*", "/", "%", "+=", "-=", "*=", "/=", "%="} and floating(node):
            problem = f"floating-point operator {operation}"
    if kind == "UnaryOperator" and operation in {"+", "-", "++", "--"} and floating(node):
        problem = f"floating-point operator {operation}"
    if kind == "CallExpr":
        callee = direct_callee(children[0]) if children else ""
        if (floating(node) and callee not in C_SCALAR_TRANSPORT) or C_NONFLOAT_MATH.fullmatch(callee):
            problem = f"non-transport floating-point call {callee or '(indirect)'}"
    if problem:
        line = location.get("line")
        if line is None:
            line = source.read_bytes().count(b"\n", 0, location.get("offset", 0)) + 1
        yield f"{source}:{line}: {problem}"
    for child in children:
        yield from bridge_findings(child, source, source_dir)


def check_c(source_dir, compiler, rscript):
    r = subprocess.check_output(
        [rscript, "--vanilla", "-e", "cat(file.path(R.home('bin'), 'R'))"], text=True
    ).strip()
    flags = shlex.split(subprocess.check_output([r, "CMD", "config", "--cppflags"], text=True))
    sources = sorted(source_dir.glob("*.c"))
    if not sources:
        raise SystemExit("no C wrapper sources")
    problems = set()
    for source in sources:
        ast = json.loads(subprocess.check_output(
            [compiler, *flags, "-DRSDESEQ2_TEST_REPLACEMENT_UNWIND",
             "-DRSDESEQ2_TEST_FORMULA_UNWIND", "-fsyntax-only", "-Xclang", "-ast-dump=json", str(source)]
        ))
        current_file = None
        for node in ast.get("inner", []):
            location = node.get("loc", {})
            location = location.get("expansionLoc", location)
            if "file" in location:
                current_file = Path(location["file"]).resolve()
            if current_file is not None and current_file.parent == source_dir:
                problems.update(bridge_findings(node, current_file, source_dir))
    return sorted(problems)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, default=ROOT / "r-pkg/rsdeseq2")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--clang", default="clang")
    args = parser.parse_args()
    package = args.package.resolve()
    r_status = subprocess.run(
        [args.rscript, "--vanilla", "-", str(package / "R")], input=R_POLICY, text=True
    ).returncode
    findings = check_c(package / "src", args.clang, args.rscript)
    if findings:
        raise SystemExit("\n".join(findings))
    if r_status:
        raise SystemExit(r_status)
    print("R and C wrapper checks passed.")


if __name__ == "__main__":
    main()
