#!/usr/bin/env python3
"""Record how closely rsdeseq2 at its defaults agrees with DESeq2 at its defaults.

Both tools run with every default on: Cook's masking, outlier replacement for
groups of seven or more samples, and independent filtering at alpha 0.1. Two
sources are summarised:

* the 3,745-gene `gtex_end_to_end` panel, whose DESeq2 1.54.2 table is a frozen
  fixture; the rsdeseq2 table is computed here with the given binary;
* optionally, the eleven full GTEx contrasts from a `--settings defaults` run of
  `benchmark_gtex_native_wald.py`, comparing each repetition-one rsdeseq2 table
  with the DESeq2 table written in the same repetition.

The output is a long table: dataset, contrast, measure, value.
"""
from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT/'crates/rsdeseq2/tests/data/gtex_end_to_end'
COLUMNS = ('baseMean', 'dispersion', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')
CUTOFFS = ('0.05', '0.1')


def read_table(path):
    with path.open(newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if not rows:
        raise ValueError(f'empty table: {path}')
    key = 'gene' if 'gene' in rows[0] else next(iter(rows[0]))
    table = {row[key]: row for row in rows}
    if len(table) != len(rows):
        raise ValueError(f'duplicate genes: {path}')
    return table


def number(value):
    if value in ('NA', 'NaN', ''):
        return math.nan
    return float(value)


def significant(table, cutoff):
    return {gene for gene, row in table.items() if number(row['padj']) < cutoff}


def compare(rust, reference):
    """Measures for one rsdeseq2 table against one DESeq2 table."""
    if rust.keys() != reference.keys():
        raise ValueError('the two tables cover different genes')
    measures = [('genes', len(reference))]
    for column in COLUMNS:
        mismatches, largest, worst = 0, 0.0, ''
        for gene, row in reference.items():
            a, b = number(rust[gene][column]), number(row[column])
            if math.isfinite(a) != math.isfinite(b):
                mismatches += 1
            elif math.isfinite(a) and abs(a - b) > largest:
                largest, worst = abs(a - b), gene
        measures += [(f'{column}_missing_mismatches', mismatches),
                     (f'{column}_max_abs_difference', largest),
                     (f'{column}_max_abs_gene', worst)]
    for cutoff in CUTOFFS:
        rust_set, reference_set = significant(rust, float(cutoff)), significant(reference, float(cutoff))
        measures += [(f'significant_padj_below_{cutoff}_rsdeseq2', len(rust_set)),
                     (f'significant_padj_below_{cutoff}_deseq2', len(reference_set)),
                     (f'significant_padj_below_{cutoff}_in_one_only', len(rust_set ^ reference_set))]
    return measures


def panel_measures(binary):
    with tempfile.TemporaryDirectory(prefix='rsdeseq2-defaults-') as temp:
        output = Path(temp)/'results.tsv'
        subprocess.run([str(binary), 'wald', '--counts', str(PANEL/'counts.tsv'),
                        '--design', str(PANEL/'design_matrix.tsv'), '--output', str(output)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return compare(read_table(output), read_table(PANEL/'reference_results.tsv'))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--binary', type=Path, required=True, help='rsdeseq2 executable')
    parser.add_argument('--benchmark-dir', type=Path,
                        help='output directory of a --settings defaults benchmark run with DESeq2')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    rows = [('gtex_end_to_end', 'sex_male_vs_female', measure, value)
            for measure, value in panel_measures(args.binary)]
    if args.benchmark_dir:
        contrasts = sorted(p for p in args.benchmark_dir.iterdir() if (p/'DESeq2_rep01.tsv').is_file())
        if len(contrasts) != 11:
            raise SystemExit(f'expected eleven contrasts with DESeq2 output, found {len(contrasts)}')
        for directory in contrasts:
            measures = compare(read_table(directory/'rsdeseq2_rep01.tsv'), read_table(directory/'DESeq2_rep01.tsv'))
            rows += [('gtex_full_eleven', directory.name, measure, value) for measure, value in measures]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(('dataset', 'contrast', 'measure', 'value'))
        for dataset, contrast, measure, value in rows:
            writer.writerow((dataset, contrast, measure, repr(value) if isinstance(value, float) else value))
    return 0


if __name__ == '__main__':
    sys.exit(main())
