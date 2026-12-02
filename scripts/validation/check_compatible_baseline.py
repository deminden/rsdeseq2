#!/usr/bin/env python3
"""Compare saved Compatible and 0.7.0 exports with the frozen DESeq2 reference."""

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.select_gtex_panel import fixture_directories  # noqa: E402
from scripts.validation.gtex_tables import RESULT_COLUMNS, compare, write_rows  # noqa: E402


TABLES = (
    ("result", "results.tsv", "reference_results.tsv", RESULT_COLUMNS),
    ("dispersion_stage", "diagnostics.tsv", "reference_fit_diagnostics.tsv",
     ("dispGeneEst", "dispFit", "dispMAP", "dispersion")),
)


def field_maxima(rows):
    """Keep each version's worst observation across the complete contrast set."""
    grouped = {}
    for row in rows:
        key = (row["category"], row["column"])
        grouped.setdefault(key, []).append(row)
    for key, group in grouped.items():
        yield (
            key,
            max(group, key=lambda row: row["before_max_abs"]),
            max(group, key=lambda row: row["max_abs"]),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", type=Path, required=True)
    parser.add_argument("--baseline-root", type=Path, required=True)
    parser.add_argument("--candidate-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    fixtures = fixture_directories(args.fixture_root)
    rows = []
    for contrast, fixture in sorted(fixtures.items()):
        for category, export, reference, columns in TABLES:
            baseline = compare(args.baseline_root / contrast / export, fixture / reference, columns)
            candidate = compare(args.candidate_root / contrast / export, fixture / reference, columns)
            for before, after in zip(baseline, candidate):
                if any(row["finite_na_mismatches"] or not row["n_finite"] for row in (before, after)):
                    raise SystemExit(f"{contrast}/{category}/{after['column']} lacks comparable coverage")
                rows.append(dict(
                    contrast=contrast, category=category, before_max_abs=before["max_abs"],
                    before_worst_gene=before["worst_gene"], **after,
                ))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_rows(args.output, rows)

    print("category\tfield\tbaseline_max_abs\tbaseline_worst\tcandidate_max_abs\tcandidate_worst")
    regressions = []
    for (category, field), before, after in field_maxima(rows):
        baseline_max = before["before_max_abs"]
        candidate_max = after["max_abs"]
        print(
            f"{category}\t{field}\t{baseline_max:.17g}\t{before['contrast']}/{before['before_worst_gene']}"
            f"\t{candidate_max:.17g}\t{after['contrast']}/{after['worst_gene']}"
        )
        if candidate_max > baseline_max:
            regressions.append(f"{category}/{field}")
    if regressions:
        raise SystemExit("Maximum error increased: " + ", ".join(regressions))


if __name__ == "__main__":
    main()
