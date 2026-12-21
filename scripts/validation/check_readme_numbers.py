#!/usr/bin/env python3
"""Check that every number in the root README comes from a committed data file.

Each figure the README states is computed here from the file it comes from and
formatted the way the README writes it; the check fails when the README text
differs. Any other number in the README prose must be on the short list of
fixed facts below (versions, cutoffs, counts that define the data), so a new
figure cannot be added without a source.

  check_readme_numbers.py           check README.md
  check_readme_numbers.py --print   print each figure and its source
"""
from __future__ import annotations

import argparse
import csv
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT/'docs/data'
TIMINGS = DATA/'benchmark_0.9.0_deseq2_1.54.2_timings.tsv'
AGREEMENT = DATA/'defaults_agreement_0.9.0_deseq2_1.54.2.tsv'
PRECISION = DATA/'precision_1.54.0_compatible.tsv'

# Numbers that are facts about the software or the data rather than results.
FIXED = {
    '0.9.0', '1.54.2', '1.54.0', '3.24', '1.96', '4.6', '2014',  # versions, publication year
    '0.05', '0.1', '0.01',  # cutoffs
    '7', '56,200', '3,745', '61', '50',  # replication minimum, panel sizes, replaced genes
    '1', '4',  # worker counts
}
CODE = re.compile(r'^```.*?^```', re.MULTILINE | re.DOTALL)
LINK = re.compile(r'\]\([^)]*\)|https?://\S+|<[^>]+>|`[^`]*`')
NUMBER = re.compile(r'(?<![\w.])\d[\d,]*(?:\.\d+)*(?:e-?\d+)?(?![\w])')


def read(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def scientific(value):
    mantissa, exponent = f'{value:.2e}'.split('e')
    return f'{mantissa}e{int(exponent)}'


def timing_figures():
    medians = defaultdict(dict)
    peaks = defaultdict(float)
    samples = defaultdict(list)
    for row in read(TIMINGS):
        key = (row['settings'], row['workers'], row['tool'])
        samples[key + (row['contrast'],)].append(float(row['elapsed_s']))
        peaks[key] = max(peaks[key], float(row['peak_rss_mib']))
    for (settings, workers, tool, contrast), values in samples.items():
        medians[(settings, workers, tool)][contrast] = statistics.median(values)
    figures = {}
    for (settings, workers, tool), by_contrast in medians.items():
        if len(by_contrast) != 11:
            raise ValueError(f'{settings}/{workers}/{tool}: expected eleven contrasts')
        label = f'{settings} {tool} {workers} worker'
        total = sum(by_contrast.values())
        figures[f'time, {label}'] = (f'{total:.1f} s', total)
        figures[f'peak memory, {label}'] = (f'{peaks[(settings, workers, tool)]:,.0f} MiB', None)
    for settings in ('validated', 'defaults'):
        rust = figures[f'time, {settings} rsdeseq2 1 worker'][1]
        deseq2 = figures[f'time, {settings} DESeq2 1 worker'][1]
        figures[f'speed ratio, {settings}'] = (f'{deseq2 / rust:.1f}×', None)
        rss_rust = peaks[(settings, '1', 'rsdeseq2')]
        rss_deseq2 = peaks[(settings, '1', 'DESeq2')]
        figures[f'memory ratio, {settings}'] = (f'{rss_deseq2 / rss_rust:.1f}×', None)
    return {name: text for name, (text, _) in figures.items()}


def agreement_figures():
    rows = read(AGREEMENT)
    value = {(r['dataset'], r['contrast'], r['measure']): r['value'] for r in rows}
    full = [r for r in rows if r['dataset'] == 'gtex_full_eleven']
    contrasts = sorted({r['contrast'] for r in full})
    figures = {}
    same = sum(all(value[('gtex_full_eleven', c, f'significant_padj_below_{cutoff}_in_one_only')] == '0'
                   for cutoff in ('0.05', '0.1')) for c in contrasts)
    figures['full contrasts with the same significant genes at both cutoffs'] = (
        'all eleven' if same == len(contrasts) == 11 else f'{same} of {len(contrasts)}')
    mismatches = sum(int(value[('gtex_full_eleven', c, f'{column}_missing_mismatches')])
                     for c in contrasts for column in ('log2FoldChange', 'lfcSE', 'pvalue', 'padj'))
    figures['full contrasts, missing-value mismatches'] = 'no' if mismatches == 0 else str(mismatches)
    for column in ('log2FoldChange', 'padj'):
        largest = max(float(value[('gtex_full_eleven', c, f'{column}_max_abs_difference')]) for c in contrasts)
        figures[f'full contrasts, largest {column} difference'] = scientific(largest)
    panel = ('gtex_end_to_end', 'sex_male_vs_female')
    for cutoff in ('0.05', '0.1'):
        figures[f'panel significant at {cutoff}, rsdeseq2'] = value[panel + (f'significant_padj_below_{cutoff}_rsdeseq2',)]
        figures[f'panel significant at {cutoff}, in one only'] = value[panel + (f'significant_padj_below_{cutoff}_in_one_only',)]
    for column in ('log2FoldChange', 'padj'):
        figures[f'panel, largest {column} difference'] = scientific(float(value[panel + (f'{column}_max_abs_difference',)]))
    return figures


def precision_figures():
    figures = {}
    rows = [r for r in read(PRECISION) if r['category'] == 'result']
    for column, label in (('log2FoldChange', 'Log2 fold change'), ('lfcSE', 'Standard error'),
                          ('pvalue', 'p-value'), ('padj', 'Adjusted p-value')):
        largest = max(rows, key=lambda r: float(r['max_abs']) if r['column'] == column else -1)
        figures[f'validated maximum, {label}'] = scientific(float(largest['max_abs']))
    worst = max((r for r in rows if r['column'] == 'padj'), key=lambda r: float(r['max_abs']))
    figures['validated padj worst contrast'] = worst['contrast']
    figures['validated padj worst gene'] = worst['worst_gene']
    dispersion = next(r for r in rows if r['contrast'] == worst['contrast'] and r['column'] == 'dispersion')
    figures['validated dispersion difference at that gene'] = scientific(float(dispersion['max_abs']))
    if dispersion['worst_gene'] != worst['worst_gene']:
        raise ValueError('the largest dispersion and adjusted p-value differences are on different genes')
    return figures


def figures():
    return {**timing_figures(), **agreement_figures(), **precision_figures()}


def prose(text):
    return LINK.sub(' ', CODE.sub(' ', text))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--readme', type=Path, default=ROOT/'README.md')
    parser.add_argument('--print', action='store_true', help='print the figures and exit')
    args = parser.parse_args()
    expected = figures()
    if args.print:
        for name, text in expected.items():
            print(f'{name}: {text}')
        return 0
    text = prose(args.readme.read_text())
    errors = []
    claimed = set()
    for name, figure in expected.items():
        claimed.update(NUMBER.findall(figure))
    for token in NUMBER.findall(text):
        if token not in claimed and token not in FIXED:
            errors.append(f'{token}: not computed from a data file and not a fixed fact')
    for name in REQUIRED:
        if expected[name] not in text:
            errors.append(f'{name}: README should state {expected[name]!r}')
    if errors:
        print('\n'.join(errors), file=sys.stderr)
        return 1
    print(f'{len(REQUIRED)} README figures match their data files.')
    return 0


# Figures the README must state, in the form computed above.
REQUIRED = (
    'time, validated rsdeseq2 1 worker', 'time, validated DESeq2 1 worker',
    'time, defaults rsdeseq2 1 worker', 'time, defaults DESeq2 1 worker',
    'time, defaults rsdeseq2 4 worker', 'speed ratio, defaults',
    'peak memory, defaults rsdeseq2 1 worker', 'peak memory, defaults DESeq2 1 worker',
    'full contrasts, largest padj difference',
    'full contrasts with the same significant genes at both cutoffs',
    'full contrasts, missing-value mismatches',
    'panel significant at 0.1, rsdeseq2', 'panel, largest padj difference',
    'validated maximum, Log2 fold change', 'validated maximum, Standard error',
    'validated maximum, p-value', 'validated maximum, Adjusted p-value',
    'validated dispersion difference at that gene',
)

if __name__ == '__main__':
    sys.exit(main())
