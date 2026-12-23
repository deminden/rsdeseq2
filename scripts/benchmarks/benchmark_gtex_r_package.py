#!/usr/bin/env python3
"""Time the rsdeseq2 R package against DESeq2 inside R at default settings.

Each measurement is a fresh R process that loads both the counts and the tool,
builds a DESeqDataSet from the design formula (~ group, or ~ block + group), and times DESeq() and results()
together. Loading packages and reading files is not timed. Peak memory is the
largest resident set of the whole process, input reading included. The tools
alternate, one process at a time, with one fitting worker and one BLAS thread.

The two result tables of every repetition are compared: missing values and
genes below adjusted p-values of 0.05 and 0.1 must agree, or the run fails.

  benchmark_gtex_r_package.py --fixture-root DIR --rscript R --output TSV 
      [--contrasts NAME ...] [--repetitions 1 2 3]
      [--normalization size|factors]

R_LIBS must provide DESeq2 1.54.2 and the rsdeseq2 package under test.
"""
from __future__ import annotations

import argparse
import csv
import os
import platform
import re
import subprocess
import sys
import tempfile
from pathlib import Path

R_CODE = r'''
args <- commandArgs(TRUE)
tool <- args[[1]]
suppressPackageStartupMessages({library(DESeq2); library(rsdeseq2)})
stopifnot(packageVersion("DESeq2") == "1.54.2")
counts <- as.matrix(read.delim(file.path(args[[2]], "counts.tsv"), row.names = 1, check.names = FALSE))
storage.mode(counts) <- "integer"
design <- read.delim(file.path(args[[2]], "design_matrix.tsv"), row.names = 1, check.names = FALSE)
stopifnot(ncol(design) %in% c(2L, 4L), identical(rownames(design), colnames(counts)))
samples <- data.frame(group = factor(design[[ncol(design)]]), row.names = rownames(design))
formula <- ~group
if (ncol(design) == 4L) {
  samples$block <- factor(design[[2]] + 2 * design[[3]])
  formula <- ~block + group
}
stopifnot(all(model.matrix(formula, samples) == as.matrix(design)))
dds <- DESeqDataSetFromMatrix(counts, samples, formula)
if (args[[4]] == "factors") {
  # Simulated transcript-length factors on top of the size factors, the shape
  # that a tximport dataset gives DESeq().
  set.seed(1)
  lengths <- matrix(exp(rnorm(length(counts), 0, 0.15)), nrow(counts))
  lengths <- lengths / exp(rowMeans(log(lengths)))
  factors <- t(t(lengths) * estimateSizeFactorsForMatrix(counts / lengths))
  normalizationFactors(dds) <- factors / exp(rowMeans(log(factors)))
  rm(lengths, factors)
}
rm(counts); invisible(gc())
seconds <- system.time({
  if (tool == "rsdeseq2") {
    fit <- suppressWarnings(rsdeseq2::DESeq(dds, quiet = TRUE))
    table <- rsdeseq2::results(fit, name = tail(rsdeseq2::resultsNames(fit), 1L))
  } else {
    fit <- suppressWarnings(DESeq2::DESeq(dds, quiet = TRUE))
    table <- DESeq2::results(fit, name = tail(DESeq2::resultsNames(fit), 1L))
  }
})[["elapsed"]]
table <- as.data.frame(table)
write.table(data.frame(gene = rownames(table), table), args[[3]], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("SECONDS %.4f %s\n", seconds, packageVersion(tool)))
'''


def peak_mib(stderr):
    if platform.system() == 'Darwin':
        return int(re.search(r'(\d+)\s+maximum resident set size', stderr).group(1)) / 1048576
    return int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', stderr).group(1)) / 1024


def significant(path):
    table = {}
    with path.open(newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            missing = row['pvalue'] in ('NA', 'NaN'), row['padj'] in ('NA', 'NaN')
            padj = None if missing[1] else float(row['padj'])
            table[row['gene']] = (*missing, *(padj is not None and padj < cutoff for cutoff in (0.05, 0.1)))
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--fixture-root', type=Path, required=True)
    parser.add_argument('--rscript', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--repetitions', type=int, nargs='+', default=[1, 2, 3],
                        help='numbers of the repetitions to run; DESeq2 goes first in even ones')
    parser.add_argument('--contrasts', nargs='+', help='measure only these contrasts')
    parser.add_argument('--normalization', choices=('size', 'factors'), default='size',
                        help='estimated size factors, or simulated length factors as from tximport')
    args = parser.parse_args()
    contrasts = sorted({path.parent for path in args.fixture_root.glob('*/design_matrix.tsv')}, key=lambda p: p.name)
    if len(contrasts) != 11:
        raise SystemExit(f'expected eleven contrasts, found {len(contrasts)}')
    if args.contrasts:
        unknown = set(args.contrasts) - {path.name for path in contrasts}
        if unknown:
            parser.error(f'unknown contrasts: {sorted(unknown)}')
        contrasts = [path for path in contrasts if path.name in args.contrasts]
    environment = dict(os.environ, RAYON_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                       VECLIB_MAXIMUM_THREADS='1')
    timer = ['/usr/bin/time', '-l' if platform.system() == 'Darwin' else '-v']
    rows = []
    with tempfile.TemporaryDirectory() as work:
        script = Path(work)/'measure.R'
        script.write_text(R_CODE)
        for contrast in contrasts:
            for repetition in args.repetitions:
                order = ('rsdeseq2', 'DESeq2') if repetition % 2 else ('DESeq2', 'rsdeseq2')
                tables = {}
                for tool in order:
                    output = Path(work)/f'{tool}.tsv'
                    run = subprocess.run([*timer, args.rscript, '--vanilla', str(script), tool, str(contrast),
                                          str(output), args.normalization], env=environment, text=True, capture_output=True)
                    if run.returncode:
                        raise SystemExit(f'{contrast.name} {tool}: {run.stderr[-2000:]}')
                    _, seconds, version = re.search(r'^(SECONDS) (\S+) (\S+)$', run.stdout, re.M).groups()
                    tables[tool] = significant(output)
                    rows.append(dict(contrast=contrast.name, normalization=args.normalization, tool=tool, version=version, repetition=repetition,
                                     elapsed_s=seconds, peak_rss_mib=f'{peak_mib(run.stderr):.2f}'))
                    print(rows[-1], flush=True)
                if tables['rsdeseq2'] != tables['DESeq2']:
                    raise SystemExit(f'{contrast.name}: missing values or significant genes differ')
    with args.output.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return 0


if __name__ == '__main__':
    sys.exit(main())
