#!/usr/bin/env python3
"""Verify fixed-dispersion coefficient fits against their high-precision equations."""

import argparse
from collections import defaultdict
from decimal import Decimal
import json
from pathlib import Path
import struct
import sys

from mpmath import mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.fit_gtex_panel import cases  # noqa: E402
from scripts.oracle.negative_binomial import (  # noqa: E402
    Gene, coefficient_covariance, deseq2_default_ridge, fit_glm, regularize,
)
from scripts.oracle.select_gtex_panel import FROZEN, fixture_directories  # noqa: E402
from scripts.validation.check_dispersion_roots import run_probe  # noqa: E402
from scripts.validation.parity_metrics import summarize_numeric_errors  # noqa: E402
from scripts.validation.precision_three_way import load_oracle, write_rows  # noqa: E402


def input_cases(fixtures, oracle, stages):
    rows = []
    selection = {contrast: list(genes) for contrast, genes in oracle.items()}
    for metadata, case in cases(fixtures, selection, stages):
        if case is None:
            continue
        rows.append(dict(
            **metadata, counts=case["counts"], offsets=list(map(float, case["offsets"])),
            design=[list(map(float, row)) for row in case["design"]],
            dispersion=float(case["glm"]["dispersion"]),
        ))
    return rows


def binary64_bits(value):
    return struct.unpack("<Q", struct.pack("<d", value))[0]


def floored_fit(case, start):
    gene = Gene.prepare(case["counts"], case["offsets"], case["design"])
    dispersion = mp.mpf(case["dispersion"])
    ridge = (deseq2_default_ridge(),) * gene.design.width
    floor = mp.mpf("0.5")
    log_floor = mp.log(floor)
    log_offsets = tuple(map(mp.log, gene.offsets))

    def evaluate(beta):
        log_means = tuple(eta + offset for eta, offset in zip(gene.design.predict(beta), log_offsets))
        means = tuple(map(mp.exp, log_means))
        residuals, slopes = [], []
        for count, log_mean, mean in zip(gene.counts, log_means, means):
            if mean < floor:
                weight = floor / (1 + dispersion * floor)
                residuals.append(weight * (log_floor - log_mean + count / floor - 1))
                slopes.append(weight)
            else:
                denominator = 1 + dispersion * mean
                residuals.append((count - mean) / denominator)
                slopes.append(mean * (1 + dispersion * count) / denominator ** 2)
        score = gene.design.transpose_multiply(residuals)
        for index, value in enumerate(beta):
            score[index] -= ridge[index] * value
        jacobian = -regularize(gene.design.gram(slopes), ridge)
        return score, jacobian, means

    log2 = mp.log(2)
    beta = mp.findroot(lambda *b: evaluate(b)[0], [mp.mpf(value) * log2 for value in start],
                       J=lambda *b: evaluate(b)[1], tol=mp.mpf("1e-110"), maxsteps=100)
    _, _, means = evaluate(beta)
    covariance = coefficient_covariance(gene, means, dispersion, ridge, floor)
    return tuple(value / log2 for value in beta), tuple(
        mp.sqrt(covariance[i, i]) / log2 for i in range(len(beta))
    )


def exact_glm(case, reference, fit, smooth):
    log2 = mp.log(2)
    coefficients = tuple(mp.mpf(value) / log2 for value in reference["coefficients"])
    standard_errors = tuple(mp.sqrt(mp.mpf(row[i])) / log2 for i, row in enumerate(reference["covariance"]))
    if not smooth and not fit["fallback"] and reference["means_below_information_floor"]:
        return floored_fit(case, fit["coefficients"])
    if any(abs(value) < mp.mpf("1e-3") for value in coefficients):
        gene = Gene.prepare(case["counts"], case["offsets"], case["design"])
        ridge = (deseq2_default_ridge(),) * len(coefficients)
        fitted = fit_glm(gene, case["dispersion"], ridge, information_floor="0" if smooth else "0.5")
        coefficients = tuple(value / log2 for value in fitted.coefficients)
        standard_errors = tuple(mp.sqrt(row[i]) / log2 for i, row in enumerate(fitted.covariance))
    elif smooth and reference["means_below_information_floor"]:
        gene = Gene.prepare(case["counts"], case["offsets"], case["design"])
        means = tuple(map(mp.mpf, reference["means"]))
        ridge = (deseq2_default_ridge(),) * len(coefficients)
        covariance = coefficient_covariance(gene, means, case["dispersion"], ridge, mp.zero)
        standard_errors = tuple(mp.sqrt(covariance[i, i]) / log2 for i in range(len(coefficients)))
    return coefficients, standard_errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--reference-stages", type=Path, required=True)
    parser.add_argument("--reference-hashes", type=Path, default=FROZEN)
    parser.add_argument("--fixture-root", type=Path, default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--panel", type=Path, default=ROOT / "docs/data/precision_oracle_panel.tsv")
    parser.add_argument("--oracle", type=Path, default=ROOT / "docs/data/precision_oracle_1.54.0.jsonl.gz")
    parser.add_argument("--smooth", action="store_true",
                        help="require the smooth coefficient equation and its covariance on every row")
    parser.add_argument("--log-probabilities", action="store_true",
                        help="also gate the final coefficient's two-sided Wald log p-value")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--details", type=Path, required=True)
    args = parser.parse_args()
    oracle = load_oracle(args.oracle, args.panel, args.reference_stages, args.reference_hashes)
    expected = input_cases(fixture_directories(args.fixture_root, args.reference_hashes), oracle, args.reference_stages)
    # Send the input bits so JSON parsers cannot perturb near-zero coefficients.
    encoded = json.dumps([
        dict(case, offsets=list(map(binary64_bits, case["offsets"])),
             design=[list(map(binary64_bits, row)) for row in case["design"]],
             dispersion=binary64_bits(case["dispersion"]))
        for case in expected
    ]).encode()
    single = run_probe(args.binary, encoded, 1)
    if run_probe(args.binary, encoded, 4) != single:
        raise SystemExit("Fixed-dispersion GLM results differ between one and four workers")
    fitted = json.loads(single)
    if len(fitted) != len(expected):
        raise SystemExit("Fixed-dispersion GLM results have the wrong panel length")
    measurements, details = defaultdict(list), []
    with mp.workdps(80):
        for case, results in zip(expected, fitted):
            contrast, gene = case["contrast"], case["gene"]
            if (contrast, gene) != (results["contrast"], results["gene"]):
                raise SystemExit("Fixed-dispersion GLM results differ from the oracle panel order")
            reference = oracle[contrast][gene]["glm"]
            current, baseline = results["converged"], results["compatible"]
            fits = (current,) if args.smooth else (current, results["fallback_polished"])
            for fit in fits:
                if fit is None:
                    continue
                route = "fallback" if fit["fallback"] else "irls"
                coeff, se = exact_glm(case, reference, fit, args.smooth)
                fields = [("coefficients", coeff), ("standard_errors", se)]
                if args.log_probabilities:
                    z = abs(coeff[-1] / se[-1]) / mp.sqrt(2)
                    log_p = mp.log1p(-mp.erf(z)) if z < 1 else mp.log(mp.erfc(z))
                    fields.append(("log_pvalue", (log_p,)))
                for field, targets in fields:
                    for mode, result in (("compatible", baseline), ("converged", fit)):
                        values = [result[field]] if field == "log_pvalue" else result[field]
                        if len(values) != len(targets) or any(value is None for value in values):
                            raise SystemExit(f"{contrast}/{gene}: fixed-dispersion result has the wrong width")
                        for col, (actual, exact) in enumerate(zip(values, targets)):
                            label = f"{contrast}/{gene}/{col}"
                            measurements[route, field, mode].append((label, actual, mp.nstr(exact, 60)))
                error = max((abs(mp.mpf(actual) - exact) / abs(exact) if exact
                             else (mp.inf if actual else mp.zero))
                            for actual, exact in zip(fit["coefficients"], coeff))
                if error > mp.mpf("1e-12") or baseline["fallback"] != current["fallback"] or not fit["converged"]:
                    details.append(dict(contrast=contrast, gene=gene, route=route,
                                        floor_active=reference["means_below_information_floor"],
                                        relative_error=mp.nstr(error, 10), converged=fit["converged"],
                                        forced_fallback=fit is not current, iterations=fit["iterations"],
                                        compatible_fallback=baseline["fallback"],
                                        converged_fallback=current["fallback"], gradient_norm=fit["gradient_norm"]))
    summary = [dict(route=route, field=field, mode=mode, **summarize_numeric_errors(values))
               for (route, field, mode), values in sorted(measurements.items())]
    write_rows(args.output, summary)
    write_rows(args.details, details)
    failed = []
    for row in summary:
        if row["mode"] == "converged" and (args.smooth or row["field"] != "standard_errors"):
            threshold = Decimal("1e-10" if not args.smooth and row["field"] == "coefficients"
                                and row["route"] == "fallback" else "1e-12")
            label = f"{row['route']} {row['field']}"
            print(f"{label}: max relative {row['max_rel']:.4g} ({row['worst_rel']})")
            if row["max_rel"] > threshold:
                failed.append(label)
    if failed:
        raise SystemExit(f"Converged GLM precision gate failed for {', '.join(failed)}")


if __name__ == "__main__":
    main()
