#!/usr/bin/env python3
"""Select the fixed 0.8.0 GTEx precision panel from frozen input files."""

from __future__ import annotations

import argparse
from collections import defaultdict, deque
import csv
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.validation.check_gtex_dispersion_improvement import (  # noqa: E402
    read_rows,
    sha256,
    verify_reference_hashes,
)

SIZE = 2000
BLOCKED = "condition_blocked"
SEED = b"rsdeseq2 0.8.0 precision panel\0"
COMPACT = ROOT / "crates/rsdeseq2/tests/data/gtex_v8_real_wald/compact/counts.tsv"
WORST = ROOT / "docs/data/gtex_dispersion_improvement.tsv"
FROZEN = ROOT / "docs/data/gtex_dispersion_reference_sha256.tsv"


def fixture_directories(fixture_root, reference_hashes=FROZEN):
    directories = {name: fixture_root / name
                   for name in (BLOCKED, "sex_female_vs_male", "male_age4_vs_age3")}
    directories.update((path.name, path)
                       for path in sorted((fixture_root / "random_splits").glob("*_random_rep*")))
    manifest = [
        dict(contrast=contrast, file=name, sha256=sha256(path / name))
        for contrast, path in directories.items()
        for name in ("counts.tsv", "design_matrix.tsv", "reference_results.tsv",
                     "reference_fit_diagnostics.tsv")
    ]
    verify_reference_hashes(reference_hashes, manifest)
    return directories


def stratified_order(counts_path, excluded):
    strata = defaultdict(list)
    with counts_path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        n = len(next(reader)) - 1
        for gene, *cells in reader:
            if gene in excluded:
                continue
            counts = list(map(int, cells))
            total = sum(counts)
            present = sum(value > 0 for value in counts)
            prevalence = 0 if not present else 1 + (present * 10 > n) + (present * 2 > n)
            key = len(str(total)), prevalence
            digest = hashlib.sha256(SEED + gene.encode("utf-8")).digest()
            strata[key].append((digest, gene))

    active = deque((key, iter(sorted(rows))) for key, rows in sorted(strata.items()))
    while active:
        key, rows = active.popleft()
        selected = next(rows, None)
        if selected is not None:
            yield selected[1], key
            active.append((key, rows))


def select(directories):
    reasons = defaultdict(set)
    with COMPACT.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for row in reader:
            reasons[(BLOCKED, row[0])].add("compact")
    if len(reasons) != 512:
        raise ValueError(f"expected 512 distinct compact genes, got {len(reasons)}")

    for row in read_rows(WORST):
        if row["worst_gene"]:
            reasons[(row["contrast"], row["worst_gene"])].add(
                f"maximum_{row['category']}/{row['column']}")

    required_genes = {gene for _, gene in reasons}
    remaining = SIZE - len(required_genes)
    contrasts = tuple(directories)
    ordered = stratified_order(directories[BLOCKED] / "counts.tsv", required_genes)
    for index in range(remaining):
        gene, (abundance, prevalence) = next(ordered)
        contrast = contrasts[index % len(contrasts)]
        reasons[(contrast, gene)].add(f"stratified_{abundance}_digits_prevalence_{prevalence}")

    rows = [dict(contrast=contrast, gene=gene, selection=";".join(sorted(source)))
            for (contrast, gene), source in sorted(reasons.items())]
    if len({row["gene"] for row in rows}) != SIZE:
        raise ValueError("the panel must contain exactly 2,000 distinct genes")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", type=Path,
                        default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = select(fixture_directories(args.fixture_root))
    with args.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=("contrast", "gene", "selection"),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Selected {SIZE} genes across {len(rows)} distinct contrast–gene pairs")


if __name__ == "__main__":
    main()
