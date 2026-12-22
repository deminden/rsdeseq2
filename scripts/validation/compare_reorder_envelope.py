#!/usr/bin/env python3
"""Compare rsdeseq2's differences from DESeq2 with DESeq2's differences from itself.

For each GTEx contrast and setting, DESeq2 1.54.2 has a table for the original
sample order (the benchmark's DESeq2 run) and for two other orders of the same
samples (write_reordered_deseq2_results.R). Reordering leaves the statistical
problem unchanged, so the spread between DESeq2's tables is its own
floating-point reproducibility. This script writes, per contrast and field:

  rsdeseq2_max_abs   largest |rsdeseq2 - DESeq2 (original order)|
  deseq2_max_abs     largest |DESeq2 (other order) - DESeq2 (original order)|

with missing-value mismatches and adjusted p-values that fall on different sides
of 0.05 and 0.1, for both comparisons.

  compare_reorder_envelope.py --benchmark-root DIR --reordered-root DIR --output TSV
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

FIELDS = ('baseMean', 'dispersion', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')
CUTOFFS = (0.05, 0.1)


def read(path):
    with path.open(newline='') as handle:
        return {row['gene']: row for row in csv.DictReader(handle, delimiter='\t')}


def number(value):
    return math.nan if value in ('NA', 'NaN', '') else float(value)


def compare(candidate, reference, field):
    largest, mismatches, crossings = 0.0, 0, dict.fromkeys(CUTOFFS, 0)
    for gene, row in reference.items():
        a, b = number(candidate[gene][field]), number(row[field])
        if math.isfinite(a) != math.isfinite(b):
            mismatches += 1
            continue
        if not math.isfinite(a):
            continue
        largest = max(largest, abs(a - b))
        if field == 'padj':
            for cutoff in CUTOFFS:
                crossings[cutoff] += (a < cutoff) != (b < cutoff)
    return largest, mismatches, crossings


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--benchmark-root', type=Path, required=True,
                        help='directory with validated_1w/ and defaults_1w/ from benchmark_gtex_native_wald.py')
    parser.add_argument('--reordered-root', type=Path, required=True,
                        help='directory with validated/ and defaults/ from write_reordered_deseq2_results.R')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for settings in ('validated', 'defaults'):
        contrasts = sorted(p.name for p in (args.reordered_root/settings).iterdir() if p.is_dir())
        if len(contrasts) != 11:
            raise SystemExit(f'{settings}: expected eleven contrasts, found {len(contrasts)}')
        for contrast in contrasts:
            run = args.benchmark_root/f'{settings}_1w'/contrast
            reference = read(run/'DESeq2_rep01.tsv')
            rust = read(run/'rsdeseq2_rep01.tsv')
            others = [read(args.reordered_root/settings/contrast/f'{name}.tsv') for name in ('reversed', 'shuffled')]
            for other in others:
                if other.keys() != reference.keys():
                    raise SystemExit(f'{settings}/{contrast}: reordered table covers other genes')
            for field in FIELDS:
                rust_max, rust_missing, rust_cross = compare(rust, reference, field)
                spread = [compare(other, reference, field) for other in others]
                row = dict(settings=settings, contrast=contrast, field=field,
                           rsdeseq2_max_abs=repr(rust_max), deseq2_max_abs=repr(max(s[0] for s in spread)),
                           rsdeseq2_missing_mismatches=rust_missing,
                           deseq2_missing_mismatches=max(s[1] for s in spread))
                for cutoff in CUTOFFS:
                    row[f'rsdeseq2_padj_crossings_{cutoff}'] = rust_cross[cutoff] if field == 'padj' else ''
                    row[f'deseq2_padj_crossings_{cutoff}'] = max(s[2][cutoff] for s in spread) if field == 'padj' else ''
                rows.append(row)
    with args.output.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(f'{len(rows)} rows written to {args.output}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
