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
TIMINGS = DATA/'benchmark_0.12.0_deseq2_1.54.2_timings.tsv'
R_TIMINGS = DATA/'benchmark_r_0.12.0_deseq2_1.54.2_timings.tsv'
COHORT = DATA/'benchmark_cohort_0.12.0_deseq2_1.54.2_timings.tsv'
AGREEMENT = DATA/'defaults_agreement_0.9.0_deseq2_1.54.2.tsv'
PRECISION = DATA/'precision_1.54.0_compatible.tsv'
ENVELOPE = DATA/'gtex_reorder_envelope_deseq2_1.54.2.tsv'
AIRWAY = DATA/'airway_{}_deseq2_1.54.2_comparison.tsv'
ASHR = DATA/'airway_dex_ashr_inputs.tsv'
LOW_DF = ROOT/'crates/rsdeseq2/tests/data/low_df_prior_variance.tsv'

# Numbers that are facts about the software or the data rather than results.
FIXED = {
    '0.9.0', '0.9.1', '0.9.2', '0.9.3', '0.10.0', '0.10.1', '0.11.0', '0.12.0', '0.13.0', '0.14.0', '0.14.1', '0.14.2', '0.14.3', '0.14.4', '1.54.2', '1.54.0', '1.55', '3.24', '1.96', '4.6', '2014',  # versions, publication year
    '0.05', '0.1', '0.01',  # cutoffs
    '7', '56,200', '3,745', '61', '50',  # replication minimum, panel sizes, replaced genes
    '1', '4',  # worker counts
    '80',  # coefficients at which a determinant can leave the double range
    '20,000', '100', '250', '500', '1,000',  # simulated genes and cohort sizes
    '22,369', '8',  # airway genes with at least ten reads, samples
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


COHORT_SIZES = (100, 250, 500, 1000)


def cohort_figures():
    seconds = defaultdict(list)
    for row in read(COHORT):
        if row['design'] == 'group':
            seconds[int(row['samples']), row['tool'], row['workers']].append(float(row['elapsed_s']))
    if any(len(values) != 3 for values in seconds.values()):
        raise ValueError('cohort timings: expected three runs of each cell')
    figures = {}
    for samples in COHORT_SIZES:
        reference = statistics.median(seconds[samples, 'DESeq2', '1'])
        figures[f'cohort {samples}, DESeq2'] = f'{reference:.1f} s'
        for workers in ('1', '4'):
            value = statistics.median(seconds[samples, 'rsdeseq2', workers])
            figures[f'cohort {samples}, rsdeseq2 {workers} worker'] = f'{value:.1f} s'
            figures[f'cohort {samples}, ratio {workers} worker'] = f'{reference / value:.1f}×'
    return figures


def r_timing_figures():
    seconds = defaultdict(lambda: defaultdict(list))
    peak = defaultdict(float)
    for row in read(R_TIMINGS):
        seconds[row['tool']][row['contrast']].append(float(row['elapsed_s']))
        peak[row['tool']] = max(peak[row['tool']], float(row['peak_rss_mib']))
    total = {}
    figures = {}
    for tool, by_contrast in seconds.items():
        if len(by_contrast) != 11 or any(len(values) != 3 for values in by_contrast.values()):
            raise ValueError(f'R timings, {tool}: expected three runs of eleven contrasts')
        total[tool] = sum(map(statistics.median, by_contrast.values()))
        figures[f'R time, {tool}'] = f'{total[tool]:.1f} s'
        figures[f'R peak memory, {tool}'] = f'{peak[tool]:,.0f} MiB'
    figures['R speed ratio'] = f"{total['DESeq2'] / total['rsdeseq2']:.1f}×"
    figures['R memory ratio'] = f"{peak['DESeq2'] / peak['rsdeseq2']:.1f}×"
    return figures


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


ENVELOPE_FIELDS = ('dispersion', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')


def envelope_figures():
    """rsdeseq2 vs DESeq2 and DESeq2 vs reordered DESeq2 at default settings.

    The README says rsdeseq2 is nowhere further from DESeq2 than DESeq2 is
    from itself and that neither comparison changes a missing value or a
    significance call; those statements are checked here too.
    """
    rows = [r for r in read(ENVELOPE) if r['settings'] == 'defaults']
    figures = {}
    for field in ENVELOPE_FIELDS:
        selected = [r for r in rows if r['field'] == field]
        if len(selected) != 11:
            raise ValueError(f'{field}: expected eleven contrasts')
        ours = max(float(r['rsdeseq2_max_abs']) for r in selected)
        theirs = max(float(r['deseq2_max_abs']) for r in selected)
        if ours > theirs:
            raise ValueError(f'{field}: rsdeseq2 is further from DESeq2 than DESeq2 is from itself')
        figures[f'envelope, rsdeseq2, {field}'] = scientific(ours)
        figures[f'envelope, DESeq2 reordered, {field}'] = scientific(theirs)
    for r in read(ENVELOPE):
        counts = [r[k] for k in r if 'mismatches' in k or 'crossings' in k]
        if any(c not in ('', '0') for c in counts):
            raise ValueError(f'{r["settings"]}/{r["contrast"]}/{r["field"]}: a mismatch or crossing')
    return figures


AIRWAY_ROWS = (('dispersion', 'dispersion'), ('wald', 'padj'), ('lrt', 'padj'),
               ('lfcShrink_normal', 'log2FoldChange'), ('lfcShrink_apeglm', 'log2FoldChange'),
               ('vst', 'value'), ('rlog', 'value'))


def airway_figures():
    figures = {}
    dex = {(r['output'], r['field']): r for r in read(Path(str(AIRWAY).format('dex')))}
    for key in AIRWAY_ROWS:
        row = dex[key]
        figures[f'airway dex, rsdeseq2, {key[0]}'] = scientific(float(row['rsdeseq2_max_abs_difference']))
        figures[f'airway dex, DESeq2 reversed, {key[0]}'] = scientific(float(row['deseq2_reordered_max_abs_difference']))
    for test in ('wald', 'lrt'):
        row = dex[(test, 'padj')]
        if any(row[f'rsdeseq2_padj_crossings_{c}'] != '0' for c in ('0.05', '0.1')):
            raise ValueError(f'airway dex {test}: an adjusted p-value crosses a cutoff')
    for tool in ('rsdeseq2', 'deseq2'):
        figures[f'airway dex fit seconds, {tool}'] = f"{float(dex[('fit_seconds', tool)]['rsdeseq2_max_abs_difference']):.2f} s"
    ashr = {r['measure']: float(r['value']) for r in read(ASHR)}
    figures['ashr, largest input difference'] = scientific(max(ashr['input_log2FoldChange_max_abs_difference'],
                                                               ashr['input_lfcSE_max_abs_difference']))
    figures['ashr, log-likelihood gap'] = f"{abs(ashr['ashr_loglik_on_deseq2_inputs'] - ashr['ashr_loglik_on_rsdeseq2_inputs']):.2f}"
    figures['ashr, shrunken difference'] = f"{ashr['ashr_on_deseq2_vs_on_rsdeseq2_inputs_max_abs']:.3f}"
    if f"{ashr['rsdeseq2_vs_deseq2_max_abs']:.3f}" != figures['ashr, shrunken difference']:
        raise ValueError('the airway ashr difference is not ashr\'s own')
    figures['ashr, same inputs'] = scientific(ashr['ashr_on_rsdeseq2_inputs_vs_rsdeseq2_max_abs'])
    cell = {(r['output'], r['field']): r for r in read(Path(str(AIRWAY).format('cell_dex')))}
    figures['airway cell_dex, dispersion difference'] = f"{float(cell[('dispersion', 'dispersion')]['rsdeseq2_max_abs_difference']):.3f}"
    figures['airway cell_dex, Wald crossings at 0.1'] = cell[('wald', 'padj')]['rsdeseq2_padj_crossings_0.1']
    matched = max(float(cell[(t, 'padj')]['deseq2_given_rsdeseq2_prior_max_abs_difference']) for t in ('wald', 'lrt'))
    figures['airway cell_dex, given rsdeseq2 prior, padj'] = scientific(matched)
    figures['airway cell_dex, given rsdeseq2 prior, crossings'] = str(
        sum(int(cell[(t, 'padj')]['deseq2_given_rsdeseq2_prior_padj_crossings_0.1']) for t in ('wald', 'lrt')))
    prior = next(r for r in read(LOW_DF) if r['case'] == 'airway_cell_dex')
    figures['airway cell_dex prior variance, DESeq2'] = f"{float(prior['deseq2']):.4f}"
    figures['airway cell_dex prior variance, rsdeseq2'] = f"{float(prior['oracle']):.4f}"
    return figures


def figures():
    return {**timing_figures(), **r_timing_figures(), **cohort_figures(), **agreement_figures(), **precision_figures(), **envelope_figures(),
            **airway_figures()}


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
    'time, validated rsdeseq2 4 worker', 'speed ratio, validated', 'memory ratio, validated', 'memory ratio, defaults',
    'peak memory, validated rsdeseq2 1 worker', 'peak memory, validated DESeq2 1 worker',
    'peak memory, defaults rsdeseq2 4 worker', 'peak memory, validated rsdeseq2 4 worker',
    'peak memory, defaults rsdeseq2 1 worker', 'peak memory, defaults DESeq2 1 worker',
    *(f'cohort {samples}, {what}' for samples in COHORT_SIZES for what in (
        'DESeq2', 'rsdeseq2 1 worker', 'rsdeseq2 4 worker', 'ratio 1 worker', 'ratio 4 worker')),
    'R time, rsdeseq2', 'R time, DESeq2', 'R speed ratio',
    'R peak memory, rsdeseq2', 'R peak memory, DESeq2', 'R memory ratio',
    'full contrasts, largest padj difference',
    'full contrasts with the same significant genes at both cutoffs',
    'full contrasts, missing-value mismatches',
    'panel significant at 0.1, rsdeseq2', 'panel, largest padj difference',
    'validated maximum, Log2 fold change', 'validated maximum, Standard error',
    'validated maximum, p-value', 'validated maximum, Adjusted p-value',
    'validated dispersion difference at that gene',
    *(f'envelope, {who}, {field}' for who in ('rsdeseq2', 'DESeq2 reordered') for field in ENVELOPE_FIELDS),
    *(f'airway dex, {who}, {key[0]}' for who in ('rsdeseq2', 'DESeq2 reversed') for key in AIRWAY_ROWS),
    'airway dex fit seconds, rsdeseq2', 'airway dex fit seconds, deseq2',
    'ashr, largest input difference', 'ashr, log-likelihood gap', 'ashr, shrunken difference',
    'ashr, same inputs', 'airway cell_dex, dispersion difference', 'airway cell_dex, Wald crossings at 0.1',
    'airway cell_dex, given rsdeseq2 prior, padj', 'airway cell_dex, given rsdeseq2 prior, crossings',
    'airway cell_dex prior variance, DESeq2', 'airway cell_dex prior variance, rsdeseq2',
)

if __name__ == '__main__':
    sys.exit(main())
