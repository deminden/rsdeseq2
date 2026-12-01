#!/usr/bin/env python3
"""Fit the frozen GTEx precision panel and audit it at a second precision."""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import sys
import tempfile

import mpmath
from mpmath import mp

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.oracle.negative_binomial import deseq2_default_ridge, evaluate_case
from scripts.oracle.select_gtex_panel import FROZEN, ROOT, fixture_directories, read_rows, sha256

LOWER = "1e-8"
FLOOR = "0.5"


def keyed_rows(path, key, selection=None):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames
        rows = {}
        for row in reader:
            identity = row[key]
            if selection is None or identity in selection:
                if identity in rows:
                    raise ValueError(f"{path}: duplicate {key} {identity}")
                rows[identity] = row
    if selection is not None and rows.keys() != selection:
        raise ValueError(f"{path}: missing selected cases")
    return columns, rows


def cases(directories, panel, reference_root):
    with mp.workdps(112):
        ridge = mp.nstr(deseq2_default_ridge(), 112)
    for contrast, genes in sorted(panel.items()):
        raw = directories[contrast]
        stages = reference_root / contrast
        selected = set(genes)
        count_columns, counts = keyed_rows(raw / "counts.tsv", "gene", selected)
        design_columns, design_rows = keyed_rows(raw / "design_matrix.tsv", "sample")
        samples = count_columns[1:]
        coefficient_names = design_columns[1:]
        if list(design_rows) != samples or not coefficient_names:
            raise ValueError(f"{contrast}: count and design samples must align")
        design = [[design_rows[sample][coefficient] for coefficient in coefficient_names]
                  for sample in samples]

        _, size_factors = keyed_rows(stages / "size_factors.tsv", "sample", set(samples))
        mean_columns, means = keyed_rows(stages / "preliminary_means.tsv", "gene", selected)
        _, mapped = keyed_rows(stages / "map.tsv", "gene", selected)
        if mean_columns[1:] != samples:
            raise ValueError(f"{contrast}: count and reference-mean samples must align")
        (prior,) = read_rows(stages / "dispersion_prior.tsv")
        offsets = [size_factors[sample]["sizeFactor"] for sample in samples]
        width = len(coefficient_names)
        tests = dict(ridge=[ridge] * width, information_floor=FLOOR,
                     contrast=[0] * (width - 1) + [1])
        if width > 1:
            tests.update(reduced_design=[row[:-1] for row in design], reduced_ridge=[ridge] * (width - 1))

        for gene in sorted(genes):
            values = [int(counts[gene][sample]) for sample in samples]
            metadata = dict(contrast=contrast, gene=gene)
            if not any(values):
                yield metadata, None
                continue
            dispersion = dict(
                preliminary_means=[means[gene][sample] for sample in samples],
                bounds=[LOWER, max(10, len(samples))],
                prior=dict(trend=mapped[gene]["dispFit"], variance=prior["prior_variance"]),
            )
            yield metadata, dict(counts=values, offsets=offsets, design=design, dispersion=dispersion,
                                 glm=dict(dispersion=mapped[gene]["dispersion"], **tests))


def assert_stable(first, second, path):
    if isinstance(first, dict):
        if first.keys() == second.keys():
            for name in first:
                assert_stable(first[name], second[name], f"{path}.{name}")
            return
    elif isinstance(first, (tuple, list)):
        if len(first) == len(second):
            for index, (left, right) in enumerate(zip(first, second)):
                assert_stable(left, right, f"{path}[{index}]")
            return
    elif isinstance(first, type(mp.zero)):
        if abs(first - second) <= mp.mpf("1e-40") * max(1, abs(second)):
            return
    elif first == second:
        return
    raise ArithmeticError(f"precision audit failed at {path}: {first} versus {second}")


def fit_row(task):
    metadata, case, digits, intervals = task
    if case is None:
        return json.dumps(dict(**metadata, status="all_zero"), separators=(",", ":"))
    identity = f"{metadata['contrast']}/{metadata['gene']}"
    try:
        with mp.workdps(digits):
            first = evaluate_case(case, intervals)
        with mp.workdps(digits + 16):
            second = evaluate_case(case, 2 * intervals)
            assert_stable(first, second, identity)
            return json.dumps(dict(**metadata, status="fitted", **second),
                              default=lambda value: mp.nstr(value, digits - 20),
                              separators=(",", ":"))
    except (ValueError, ArithmeticError, ZeroDivisionError, TypeError) as error:
        raise RuntimeError(f"{identity}: {error}") from error


def input_provenance(panel_path, reference_root, contrasts, digits, intervals, reference_hashes):
    files = ("size_factors.tsv", "preliminary_means.tsv", "map.tsv", "dispersion_prior.tsv", "sessionInfo.txt")
    return dict(
        kind="metadata", schema=2, mpmath=mpmath.__version__, panel_sha256=sha256(panel_path),
        ridge_log2="1e-6",
        digits=digits, grid_intervals=intervals, audit_digits=digits + 16, audit_grid_intervals=2 * intervals,
        reference_manifest_sha256=sha256(reference_hashes),
        stage_file_sha256={contrast: {name: sha256(reference_root / contrast / name) for name in files}
                           for contrast in sorted(contrasts)},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", type=Path,
                        default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--panel", type=Path, default=ROOT / "docs/data/precision_oracle_panel.tsv")
    parser.add_argument("--reference-stages", type=Path, required=True)
    parser.add_argument("--reference-hashes", type=Path, default=FROZEN)
    parser.add_argument("--output", type=Path, required=True, help="new gzip-compressed JSON Lines file")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--digits", type=int, default=80)
    parser.add_argument("--intervals", type=int, default=48)
    args = parser.parse_args()
    if args.jobs < 1 or args.digits < 60 or args.intervals < 2:
        parser.error("use at least one worker, 60 digits and two grid intervals")
    if args.output.exists():
        parser.error(f"output already exists: {args.output}")

    directories = fixture_directories(args.fixture_root, args.reference_hashes)
    panel = defaultdict(list)
    identities = set()
    for row in read_rows(args.panel):
        contrast, gene = row["contrast"], row["gene"]
        if contrast not in directories or (contrast, gene) in identities:
            parser.error(f"unknown contrast or duplicate pair: {contrast}/{gene}")
        identities.add((contrast, gene))
        panel[contrast].append(gene)
    if len({gene for _, gene in identities}) != 2000:
        parser.error("the panel must contain exactly 2,000 distinct genes")
    provenance = input_provenance(
        args.panel, args.reference_stages, panel, args.digits, args.intervals, args.reference_hashes,
    )
    tasks = ((metadata, case, args.digits, args.intervals)
             for metadata, case in cases(directories, panel, args.reference_stages))
    with tempfile.TemporaryFile(dir=args.output.parent) as output:
        with gzip.GzipFile(filename="", fileobj=output, mode="wb", mtime=0) as compressed:
            compressed.write((json.dumps(provenance, sort_keys=True) + "\n").encode())
            with ProcessPoolExecutor(max_workers=args.jobs) as executor:
                for index, result in enumerate(executor.map(fit_row, tasks, chunksize=4), 1):
                    compressed.write((result + "\n").encode())
                    if index % 100 == 0:
                        print(f"Audited {index}/{len(identities)} panel cases", flush=True)
        output.seek(0)
        with args.output.open("xb") as final:
            for chunk in iter(lambda: output.read(1024 * 1024), b""):
                final.write(chunk)
    print(f"Saved {index} panel cases to {args.output}")


if __name__ == "__main__":
    main()
