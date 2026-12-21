#!/usr/bin/env python3
"""Verify exact Portable outputs across the Rust, CLI and R entry points.

Two passes. The validated pass switches outlier replacement, Cook's masking
and independent filtering off in all three frontends and compares both
precision modes. The defaults pass runs each frontend with no optional
arguments on the end-to-end GTEx panel, where DESeq2's default replacement
refits genes, and requires identical bits in every result column.
"""

import argparse
import csv
import math
import os
from pathlib import Path
import struct
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "crates/rsdeseq2/tests/data/gtex_v8_real_wald"
DEFAULTS_FIXTURE = ROOT / "crates/rsdeseq2/tests/data/gtex_end_to_end"
COLUMNS = ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
LOG_COLUMNS = ("log_pvalue", "log_padj")

R_REPLAY = r"""
args <- commandArgs(trailingOnly = TRUE)
read_matrix <- function(path) {
  matrix <- as.matrix(read.delim(path, row.names=1L, check.names=FALSE))
  storage.mode(matrix) <- "double"
  matrix
}
counts <- read_matrix(args[[1L]])
design <- read_matrix(args[[2L]])
reduced <- if (args[[3L]] == "-") NULL else read_matrix(args[[3L]])
explicit <- args[[4L]] != "default"
options <- list(object=counts, design=design, reduced=reduced,
                test=if (is.null(reduced)) "Wald" else "LRT",
                minReplicatesForReplace=Inf)
if (explicit) options$precision <- args[[4L]]
fit <- do.call(rsdeseq2::DESeq, options)
log_probabilities <- args[[7L]] == "log"
results <- rsdeseq2::results(fit, cooksCutoff=FALSE, independentFiltering=FALSE,
                             logProbabilities=log_probabilities)
fields <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
if (log_probabilities) fields <- c(fields, "log_pvalue", "log_padj")
writeLines(rownames(results), args[[5L]])
values <- as.double(t(as.matrix(as.data.frame(results)[fields])))
writeBin(values, args[[6L]], endian="little")
"""

R_DEFAULTS = r"""
args <- commandArgs(trailingOnly = TRUE)
read_matrix <- function(path) {
  matrix <- as.matrix(read.delim(path, row.names=1L, check.names=FALSE))
  storage.mode(matrix) <- "double"
  matrix
}
fit <- rsdeseq2::DESeq(read_matrix(args[[1L]]), design=read_matrix(args[[2L]]))
results <- rsdeseq2::results(fit)
fields <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
writeLines(rownames(results), args[[3L]])
writeBin(as.double(t(as.matrix(as.data.frame(results)[fields]))), args[[4L]], endian="little")
"""


def tsv_rows(path, columns):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    return [row["gene"] for row in rows], [
        None if row[column] == "NA" else struct.pack("<d", float(row[column]))
        for row in rows for column in columns
    ]


def r_values(path):
    raw = path.read_bytes()
    values = [raw[i:i + 8] for i in range(0, len(raw), 8)]
    return [None if math.isnan(struct.unpack("<d", value)[0]) else value for value in values]


def require_identical(expected, actual, label, columns):
    genes, values = expected
    if genes != actual[0] or len(values) != len(actual[1]):
        raise SystemExit(f"{label}: different result shape or gene order")
    for i, (a, b) in enumerate(zip(values, actual[1])):
        if a != b:
            row, col = divmod(i, len(columns))
            to_float = lambda bit: None if bit is None else struct.unpack("<d", bit)[0]
            raise SystemExit(f"{label}: {genes[row]}/{columns[col]} differs "
                             f"({to_float(a)!r} versus {to_float(b)!r})")


def defaults_pass(args, environment, work):
    """Each frontend with no optional arguments must give the same bits."""
    counts = DEFAULTS_FIXTURE / "counts.tsv"
    design = DEFAULTS_FIXTURE / "design_matrix.tsv"
    core, cli = work / "defaults-core.tsv", work / "defaults-cli.tsv"
    subprocess.run([str(args.probe.resolve()), str(counts), str(design), "-", "defaults", str(core)],
                   check=True, env=environment)
    subprocess.run([str(args.cli.resolve()), "wald", "--counts", str(counts), "--design", str(design),
                    "--output", str(cli)], check=True, env=environment)
    expected = tsv_rows(core, COLUMNS)
    require_identical(expected, tsv_rows(cli, COLUMNS), "defaults/CLI", COLUMNS)
    genes, values = work / "defaults-genes.txt", work / "defaults-values.bin"
    subprocess.run([args.rscript, "--vanilla", "-", str(counts), str(design), str(genes), str(values)],
                   input=R_DEFAULTS, text=True, check=True, env=environment)
    require_identical(expected, (genes.read_text().splitlines(), r_values(values)), "defaults/R", COLUMNS)
    print(f"defaults: {len(expected[1])} Portable fields agree across frontends", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, required=True)
    parser.add_argument("--probe", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--r-library", type=Path, required=True)
    parser.add_argument("--defaults-only", action="store_true",
                        help="run only the defaults pass")
    args = parser.parse_args()
    counts = FIXTURE / "compact/counts.tsv"
    design = FIXTURE / "design_matrix.tsv"
    environment = dict(os.environ, RSDESEQ2_NUMERIC_PROFILE="portable", RAYON_NUM_THREADS="1")
    libraries = [str(args.r_library.resolve()), environment.get("R_LIBS", "")]
    environment["R_LIBS"] = os.pathsep.join(value for value in libraries if value)
    with tempfile.TemporaryDirectory(prefix="rsdeseq2-frontends-") as directory:
        work = Path(directory)
        defaults_pass(args, environment, work)
        if args.defaults_only:
            return
        reduced = work / "reduced.tsv"
        reduced.write_text("".join(line.rsplit("\t", 1)[0] + "\n" for line in design.read_text().splitlines()))
        for test in ("wald", "lrt"):
            reduced_path = str(reduced) if test == "lrt" else "-"
            for mode in ("compatible", "converged", "default"):
                core_mode = "compatible" if mode == "default" else mode
                core, cli = work / "core.tsv", work / "cli.tsv"
                log_probabilities = mode != "default"
                columns = COLUMNS + LOG_COLUMNS if log_probabilities else COLUMNS
                probe = [str(args.probe.resolve()), str(counts), str(design), reduced_path, core_mode, str(core)]
                if log_probabilities:
                    probe.append("--log-probabilities")
                subprocess.run(probe, check=True, env=environment)
                command = [str(args.cli.resolve()), test, "--counts", str(counts), "--design", str(design),
                           "--output", str(cli), "--disable-cooks-cutoff", "--min-replicates-for-replace", "inf", "--disable-independent-filtering"]
                if mode != "default":
                    command.extend(["--precision", mode])
                if log_probabilities:
                    command.append("--log-probabilities")
                if test == "lrt":
                    command.extend(["--reduced-design", reduced_path])
                subprocess.run(command, check=True, env=environment)
                expected = tsv_rows(core, columns)
                require_identical(expected, tsv_rows(cli, columns), f"{test}/{mode}/CLI", columns)

                genes, values = work / "genes.txt", work / "values.bin"
                subprocess.run([args.rscript, "--vanilla", "-", str(counts), str(design), reduced_path,
                                mode, str(genes), str(values), "log" if log_probabilities else "ordinary"],
                               input=R_REPLAY, text=True,
                               check=True, env=environment)
                require_identical(expected, (genes.read_text().splitlines(), r_values(values)),
                                  f"{test}/{mode}/R", columns)
                print(f"{test}/{mode}: {len(expected[1])} Portable fields agree across frontends", flush=True)


if __name__ == "__main__":
    main()
