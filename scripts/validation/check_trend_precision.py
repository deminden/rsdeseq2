#!/usr/bin/env python3
"""Verify the Gamma trend fixed point on the eleven frozen GTEx inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
import json
from pathlib import Path
import sys

from mpmath import mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.fit_gtex_panel import keyed_rows  # noqa: E402
from scripts.oracle.select_gtex_panel import FROZEN, fixture_directories  # noqa: E402
from scripts.oracle.workflow import fit_trend_prior  # noqa: E402
from scripts.validation.check_dispersion_roots import run_probe  # noqa: E402
from scripts.validation.check_glm_precision import binary64_bits  # noqa: E402
from scripts.validation.parity_metrics import summarize_numeric_errors  # noqa: E402
from scripts.validation.precision_three_way import decimal, observed, write_rows  # noqa: E402


def replay(task):
    contrast, fixture, executable = task
    _, results = keyed_rows(fixture / "reference_results.tsv", "gene")
    _, diagnostics = keyed_rows(fixture / "reference_fit_diagnostics.tsv", "gene")
    columns, design = keyed_rows(fixture / "design_matrix.tsv", "sample")
    genes = list(results)
    means = [float(results[gene]["baseMean"]) for gene in genes]
    dispersions = [observed(diagnostics[gene]["dispGeneEst"]) for gene in genes]
    n_samples, n_coefficients = len(design), len(columns) - 1
    payload = json.dumps(dict(
        means=list(map(binary64_bits, means)),
        dispersions=[binary64_bits(value if value is not None else float("nan")) for value in dispersions],
        n_samples=n_samples,
        n_coefficients=n_coefficients,
    )).encode()
    native = json.loads(run_probe(executable, payload, 1))
    summary = []
    with mp.workdps(75):
        population = ((gene, mp.mpf(mean), mp.mpf(dispersion))
                      for gene, mean, dispersion in zip(genes, means, dispersions) if dispersion is not None)
        fitted = fit_trend_prior(population, n_samples - n_coefficients)
        exact = [decimal(fitted.trend(mp.mpf(mean))) if mean > 0 else None for mean in means]
        expected = [decimal(getattr(fitted, label)) for label in (
            "asymptotic_dispersion", "extra_poisson", "prior_variance", "log_residual_variance",
        )]
        for mode, output in zip(("compatible", "converged"), native):
            comparisons = [
                (label, [(contrast, output[label], value)])
                for label, value in zip((
                    "asymptotic_dispersion", "extra_poisson", "prior_variance", "log_residual_variance",
                ), expected)
            ]
            comparisons.append(("fitted_dispersion", zip(genes, output["fitted"], exact)))
            for name, pairs in comparisons:
                summary.append(dict(
                    contrast=contrast, precision=mode, field=name,
                    outer_iterations=output["outer_iterations"], irls_iterations=output["irls_iterations"],
                    **summarize_numeric_errors(pairs),
                ))
    return contrast, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--fixture-root", type=Path, default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--reference-hashes", type=Path, default=FROZEN)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    fixtures = fixture_directories(args.fixture_root, args.reference_hashes)
    tasks = [(contrast, directory, args.binary) for contrast, directory in sorted(fixtures.items())]
    report = []
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        for contrast, summary in executor.map(replay, tasks):
            report.extend(summary)
            print(f"Checked {contrast}", flush=True)
    write_rows(args.output, report)
    failures = [row for row in report if row["precision"] == "converged"
                and row["max_rel"] > Decimal("1e-12")]
    if failures:
        for row in failures:
            print(f"{row['contrast']} {row['field']}: max relative {row['max_rel']:.4g}")
        raise SystemExit("Converged trend or prior exceeds the 1e-12 relative error gate")


if __name__ == "__main__":
    main()
