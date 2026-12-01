#!/usr/bin/env python3
"""Compare Compatible Armijo ablations with the frozen DESeq2 fits."""

import argparse
import csv
from collections import defaultdict
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.select_gtex_panel import fixture_directories  # noqa: E402
from scripts.validation.check_gtex_dispersion_improvement import gene_rows, numeric  # noqa: E402


TABLES = (
    ("diagnostics.tsv", "reference_fit_diagnostics.tsv",
     ("dispGeneEst", "dispFit", "dispMAP", "dispersion")),
    ("results.tsv", "reference_results.tsv", ("log2FoldChange", "lfcSE", "stat", "pvalue", "padj")),
)


def compare(baseline, candidate, reference, columns):
    before = gene_rows(baseline, columns)
    after = gene_rows(candidate, columns)
    expected = gene_rows(reference, columns)
    if before.keys() != after.keys() or before.keys() != expected.keys():
        raise ValueError(f"{candidate}: mismatched gene identities")
    for field in columns:
        changed = closer = farther = missing = 0
        differences = []
        current_max = ablation_max = (0, "")
        for gene, row in expected.items():
            r, current, ablated = map(numeric, (row[field], before[gene][field], after[gene][field]))
            finite = [math.isfinite(value) for value in (r, current, ablated)]
            if not all(finite):
                missing += int(any(finite))
                continue
            a, b = abs(current - r), abs(ablated - r)
            current_max = max(current_max, (a, gene))
            ablation_max = max(ablation_max, (b, gene))
            if current != ablated:
                changed += 1
                closer += b < a
                farther += b > a
                if field in ("dispMAP", "dispersion"):
                    differences.append((field, gene, r, current, ablated, b - a))
        yield (field, changed, closer, farther, missing, *current_max, *ablation_max), differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", required=True, type=Path)
    parser.add_argument("--reference-hashes", required=True, type=Path)
    parser.add_argument("--baseline-stages", required=True, type=Path)
    parser.add_argument("--ablation-root", required=True, type=Path)
    parser.add_argument("--summary", required=True, type=Path)
    parser.add_argument("--genes", required=True, type=Path)
    args = parser.parse_args()
    fixtures = fixture_directories(args.fixture_root, args.reference_hashes)
    with args.summary.open("w", newline="") as summary, args.genes.open("w", newline="") as genes:
        summaries = csv.writer(summary, delimiter="\t", lineterminator="\n")
        changes = csv.writer(genes, delimiter="\t", lineterminator="\n")
        summaries.writerow(("component", "contrast", "field", "changed", "closer", "farther",
                            "missing", "current_max_abs", "current_worst_gene", "ablation_max_abs",
                            "ablation_worst_gene"))
        changes.writerow(("component", "contrast", "field", "gene", "reference", "current",
                          "ablated", "ablated_error_minus_current_error"))
        for component in ("plain", "acceptance", "recovery", "shorter", "same-sign", "cutoff"):
            for name, fixture in sorted(fixtures.items()):
                for stage, r_stage, columns in TABLES:
                    for metrics, differences in compare(
                        args.baseline_stages / name / stage, args.ablation_root / component / name / stage,
                        fixture / r_stage, columns,
                    ):
                        summaries.writerow((component, name, *metrics))
                        changes.writerows((component, name, *gene) for gene in differences)


if __name__ == "__main__":
    main()
