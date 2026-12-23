#!/usr/bin/env python3
"""Time the rsdeseq2 command line against DESeq2 by the number of samples.

Counts come from simulate_cohort.R. Each measurement is one whole process at
default settings, reading the inputs and writing the result table included:
`rsdeseq2 wald` with each requested number of workers, and DESeq2 1.54.2
through benchmark_gtex_native_wald.R with one BLAS thread. Tools run one at a
time and take turns going first. Peak memory is the largest resident set.

Every pair of result tables is compared; the agreement table counts genes
whose missing values or significance differ and gives the largest differences.

  benchmark_cohort.py --binary RSDESEQ2 --rscript R --cohorts DIR --output TSV
      --agreement TSV [--samples 100 250 500 1000] [--designs group covariates]
      [--workers 1 4] [--repetitions 1 2 3]

R_LIBS must provide DESeq2 1.54.2. Cohorts missing from DIR are simulated.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from benchmark_gtex_r_package import peak_mib  # noqa: E402

COLUMNS = ('log2FoldChange', 'pvalue', 'padj')


def table(path):
    with path.open(newline='') as handle:
        return {row['gene']: [math.nan if row[c] in ('NA', 'NaN') else float(row[c]) for c in COLUMNS]
                for row in csv.DictReader(handle, delimiter='\t')}


def agreement(ours, theirs):
    if ours.keys() != theirs.keys():
        raise SystemExit('the result tables hold different genes')
    pairs = [(ours[gene], theirs[gene]) for gene in ours]
    row = {'missing_mismatches': sum(math.isnan(x) != math.isnan(y) for a, b in pairs for x, y in zip(a, b))}
    for cutoff in (0.05, 0.1):
        row[f'significant_{cutoff}_deseq2'] = sum(b[2] < cutoff for _, b in pairs)
        row[f'significant_{cutoff}_in_one_only'] = sum((a[2] < cutoff) != (b[2] < cutoff) for a, b in pairs)
    for index, column in enumerate(COLUMNS):
        row[f'{column}_max_abs_difference'] = f"{max((abs(a[index] - b[index]) for a, b in pairs if not math.isnan(a[index] - b[index])), default=0.0):.6e}"
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--rscript', required=True)
    parser.add_argument('--cohorts', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--agreement', type=Path, required=True)
    parser.add_argument('--samples', type=int, nargs='+', default=[100, 250, 500, 1000])
    parser.add_argument('--designs', nargs='+', choices=('group', 'covariates'), default=['group', 'covariates'])
    parser.add_argument('--workers', type=int, nargs='+', default=[1, 4])
    parser.add_argument('--repetitions', type=int, nargs='+', default=[1, 2, 3])
    args = parser.parse_args()
    version = subprocess.run([args.binary, '--version'], text=True, capture_output=True, check=True).stdout.split()[1]
    timer = ['/usr/bin/time', '-l' if sys.platform == 'darwin' else '-v']
    timings, agreements = [], []
    with tempfile.TemporaryDirectory() as work:
        for samples in args.samples:
            cohort = args.cohorts/str(samples)
            if not (cohort/'covariates.tsv').exists():
                subprocess.run([args.rscript, '--vanilla', HERE/'simulate_cohort.R', str(samples), cohort], check=True)
            for design in args.designs:
                counts, matrix = cohort/'counts.tsv', cohort/f'{design}.tsv'
                for repetition in args.repetitions:
                    runs = [('rsdeseq2', version, workers) for workers in args.workers] + [('DESeq2', '1.54.2', 1)]
                    for tool, release, workers in runs if repetition % 2 else runs[::-1]:
                        output = Path(work)/f'{tool}_{workers}.tsv'
                        if tool == 'rsdeseq2':
                            command = [args.binary, 'wald', '--counts', counts, '--design', matrix, '--output', output]
                        else:
                            command = [args.rscript, '--vanilla', HERE/'benchmark_gtex_native_wald.R', counts, matrix,
                                       output, 'defaults']
                        environment = dict(os.environ, RAYON_NUM_THREADS=str(workers), OPENBLAS_NUM_THREADS='1',
                                           OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
                        run = subprocess.run([*timer, *map(str, command)], env=environment, text=True, capture_output=True)
                        if run.returncode:
                            raise SystemExit(f'{samples} {design} {tool}: {run.stderr[-2000:]}')
                        elapsed = re.search(r'^\s*([\d.]+) real', run.stderr, re.M)
                        if not elapsed:
                            minutes = re.search(r'Elapsed .*: (?:(\d+):)?(\d+):([\d.]+)', run.stderr).groups(default='0')
                            seconds = 3600 * int(minutes[0]) + 60 * int(minutes[1]) + float(minutes[2])
                        else:
                            seconds = float(elapsed.group(1))
                        timings.append(dict(samples=samples, design=design, tool=tool, version=release, workers=workers,
                                            repetition=repetition, elapsed_s=f'{seconds:.2f}',
                                            peak_rss_mib=f'{peak_mib(run.stderr):.2f}'))
                        print(timings[-1], flush=True)
                    texts = {(Path(work)/f'rsdeseq2_{workers}.tsv').read_bytes() for workers in args.workers}
                    if len(texts) != 1:
                        raise SystemExit(f'{samples} {design}: results depend on the number of workers')
                    if repetition == args.repetitions[-1]:
                        agreements.append(dict(samples=samples, design=design, **agreement(
                            table(Path(work)/f'rsdeseq2_{args.workers[0]}.tsv'), table(Path(work)/'DESeq2_1.tsv'))))
                        print(agreements[-1], flush=True)
    for path, rows in ((args.output, timings), (args.agreement, agreements)):
        with path.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    return 0


if __name__ == '__main__':
    sys.exit(main())
