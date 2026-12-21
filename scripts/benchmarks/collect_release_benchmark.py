#!/usr/bin/env python3
"""Collect a release benchmark's raw timings into the committed data files.

Reads the output directories of one release benchmark under ROOT:

  validated_1w, defaults_1w   benchmark_gtex_native_wald.py with DESeq2, one worker
  validated_4w, defaults_4w   the same with --rust-only and four workers
  modes_1w, modes_4w          paired_gtex_rust_timing.py, Converged against Compatible

and writes every measured process, unchanged, to

  <prefix>_deseq2_<reference>_timings.tsv  settings, workers, contrast, tool, repetition, ...
  <prefix>_precision_modes_timings.tsv     workers, contrast, precision, repetition, ...

Each source run must have finished: an accepted, complete acceptance.json for
the DESeq2 runner and a summary.json for the paired runner.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


def read(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('root', type=Path)
    parser.add_argument('--prefix', type=Path, required=True, help='e.g. docs/data/benchmark_0.9.0')
    parser.add_argument('--reference', default='1.54.2', help='DESeq2 version in the file name')
    args = parser.parse_args()
    timings = []
    for settings in ('validated', 'defaults'):
        for workers in (1, 4):
            run = args.root/f'{settings}_{workers}w'
            acceptance = json.loads((run/'acceptance.json').read_text())
            if not (acceptance.get('accepted') and acceptance.get('status') == 'complete'
                    and acceptance.get('settings') == settings):
                raise SystemExit(f'{run}: not an accepted, complete {settings} run')
            for row in read(run/'timings.tsv'):
                timings.append(dict(settings=settings, workers=workers, contrast=row['contrast'], tool=row['tool'],
                                    repetition=row['repetition'], elapsed_s=f"{float(row['elapsed_s']):.4f}",
                                    peak_rss_mib=f"{float(row['peak_rss_mib']):.2f}",
                                    result_sha256=row['result_sha256']))
    modes = []
    for workers in (1, 4):
        run = args.root/f'modes_{workers}w'
        summary = json.loads((run/'summary.json').read_text())
        names = dict(candidate=summary['precision'], baseline=summary['baseline_precision'])
        for row in read(run/'timings.tsv'):
            modes.append(dict(workers=workers, contrast=row['contrast'], precision=names[row['tool']],
                              repetition=row['repetition'], order=row['order'], elapsed_s=row['elapsed_s'],
                              peak_rss_mib=row['peak_rss_mib'], result_sha256=row['result_sha256']))
    write(Path(f'{args.prefix}_deseq2_{args.reference}_timings.tsv'), timings)
    write(Path(f'{args.prefix}_precision_modes_timings.tsv'), modes)
    print(f'{len(timings)} DESeq2-comparison and {len(modes)} precision-mode processes collected')
    return 0


if __name__ == '__main__':
    sys.exit(main())
