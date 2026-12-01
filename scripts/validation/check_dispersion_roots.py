#!/usr/bin/env python3
"""Verify Converged dispersion fits against the matched-input GTEx oracle."""

import argparse
from collections import defaultdict
from decimal import Decimal
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.fit_gtex_panel import cases  # noqa: E402
from scripts.oracle.select_gtex_panel import FROZEN, fixture_directories  # noqa: E402
from scripts.validation.parity_metrics import summarize_numeric_errors  # noqa: E402
from scripts.validation.precision_three_way import load_oracle, write_rows  # noqa: E402


def input_cases(fixtures, oracle, stages):
    rows = []
    selection = {contrast: list(genes) for contrast, genes in oracle.items()}
    for metadata, case in cases(fixtures, selection, stages):
        if case is None:
            continue
        dispersion = case["dispersion"]
        rows.append(dict(
            **metadata, counts=case["counts"],
            means=list(map(float, dispersion["preliminary_means"])),
            design=[list(map(float, row)) for row in case["design"]],
            bounds=list(map(float, dispersion["bounds"])),
            prior=[float(dispersion["prior"][name]) for name in ("trend", "variance")],
        ))
    return rows


def run_probe(executable, encoded, workers):
    environment = dict(os.environ, RAYON_NUM_THREADS=str(workers), RSDESEQ2_NUMERIC_PROFILE="portable")
    return subprocess.check_output([str(executable.resolve())], input=encoded, env=environment)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--reference-stages", type=Path, required=True)
    parser.add_argument("--reference-hashes", type=Path, default=FROZEN)
    parser.add_argument("--fixture-root", type=Path, default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--panel", type=Path, default=ROOT / "docs/data/precision_oracle_panel.tsv")
    parser.add_argument("--oracle", type=Path, default=ROOT / "docs/data/precision_oracle_1.54.0.jsonl.gz")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    oracle = load_oracle(args.oracle, args.panel, args.reference_stages, args.reference_hashes)
    expected = input_cases(fixture_directories(args.fixture_root, args.reference_hashes), oracle, args.reference_stages)
    encoded = json.dumps(expected).encode()
    single = run_probe(args.binary, encoded, 1)
    if run_probe(args.binary, encoded, 4) != single:
        raise SystemExit("Converged dispersion results differ between one and four workers")
    fitted = json.loads(single)
    if [(row["contrast"], row["gene"]) for row in fitted] != [
        (row["contrast"], row["gene"]) for row in expected
    ]:
        raise SystemExit("Converged results differ from the oracle panel order")

    measurements = defaultdict(list)
    route_errors = defaultdict(int)
    multiple_roots = defaultdict(int)
    for row in fitted:
        contrast, gene = row["contrast"], row["gene"]
        reference = oracle[contrast][gene]
        for stage in ("gene_wise", "map"):
            actual, exact = row[stage], reference[stage]
            measurements[stage].append((f"{contrast}/{gene}", actual["dispersion"], exact["dispersion"]))
            route_errors[stage] += actual["route"] != exact["route"]
            multiple_roots[stage] += actual["stationary_points"] > 1
    output = []
    for stage, pairs in measurements.items():
        metrics = summarize_numeric_errors(pairs)
        output.append(dict(stage=stage, routes_changed=route_errors[stage],
                           multiple_roots=multiple_roots[stage], **metrics))
        print(f"{stage}: max relative {metrics['max_rel']:.4g} ({metrics['worst_rel']})")
    write_rows(args.output, output)
    if any(row["max_rel"] > Decimal("1e-12") for row in output):
        raise SystemExit("Converged dispersion exceeds the 1e-12 relative error gate")


if __name__ == "__main__":
    main()
