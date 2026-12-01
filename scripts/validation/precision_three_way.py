#!/usr/bin/env python3
"""Compare Portable, frozen DESeq2 and the independent GTEx precision oracle."""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import sys

from mpmath import mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.fit_gtex_panel import keyed_rows  # noqa: E402
from scripts.oracle.negative_binomial import Gene, coefficient_covariance, deseq2_default_ridge  # noqa: E402
from scripts.oracle.select_gtex_panel import FROZEN, fixture_directories, read_rows, sha256  # noqa: E402
from scripts.oracle.workflow import fit_trend_prior, median_ratio_size_factors, preliminary_means  # noqa: E402
from scripts.validation.parity_metrics import summarize_numeric_errors  # noqa: E402


def available(value):
    return value not in (None, "", "NA", "NaN")


def observed(value):
    return float(value) if available(value) else None


def decimal(value):
    return mp.nstr(value, 55) if value is not None else None


def bound_route(value, upper):
    if not available(value):
        return "all_zero"
    value = float(value)
    if value <= 1e-8:
        return "lower_bound"
    if value >= upper:
        return "upper_bound"
    return "interior_root"


def line_route(iterations, estimate, *, gene_wise, rust):
    if not available(iterations):
        return "all_zero"
    iterations = int(iterations)
    if gene_wise and iterations == 1:
        status = "single_iteration"
    elif iterations >= 100:
        status = "iteration_limit"
    else:
        return "line_search_converged"
    if not gene_wise or (available(estimate) and float(estimate) > 1e-7):
        return status + ("_grid" if rust else "_grid_inferred")
    return status + "_grid_unknown"


def outlier_route(value):
    if not available(value):
        return "all_zero"
    return "gene_wise" if value.lower() == "true" else "map"


def trend_route(row):
    alpha, fit = row["dispGeneEst"], row["dispFit"]
    if not available(alpha) or not available(fit):
        return "all_zero"
    if float(alpha) <= 1e-6:
        return "excluded_minimum"
    return "included" if 1e-4 < float(alpha) / float(fit) < 15 else "excluded_ratio"


def compare_routes(contrast, gene, rust, reference, oracle, base_mean, prior, upper, native_roots=None):
    records = []

    def record(stage, criterion, rust_route, r_route, exact=None):
        def category(route):
            return route.removesuffix("_inferred")
        rust_differs = exact is not None and category(rust_route) != exact
        r_differs = exact is not None and category(r_route) != exact
        records.append(dict(
            contrast=contrast, gene=gene, stage=stage, criterion=criterion, rsdeseq2=rust_route,
            deseq2=r_route, oracle=exact or "unavailable",
            route_differs=category(rust_route) != category(r_route) or rust_differs or r_differs,
        ))

    dispersion_stages = (
        ("gene_wise_dispersion", "dispGeneEst", "dispGeneIter", True),
        ("map_dispersion", "dispMAP", "dispIter", False),
    )
    if oracle["status"] == "all_zero":
        for stage, _, _, _ in dispersion_stages:
            for criterion in ("bound", "optimizer"):
                record(stage, criterion, "all_zero", "all_zero", "all_zero")
        for stage, criterion in (("trend", "final_screen"), ("final_dispersion", "outlier"), ("glm", "optimizer")):
            record(stage, criterion, "all_zero", "all_zero", "all_zero")
        return records

    for stage, measurement, iteration, genewise in dispersion_stages:
        model = "gene_wise" if genewise else "map"
        exact = oracle[model]["route"]
        if native_roots:
            portable_bound = native_roots[model]
            portable_optimizer = "bracketed_root" if portable_bound == "interior_root" else "score_scan"
        else:
            portable_bound = bound_route(rust[measurement], upper)
            portable_optimizer = line_route(rust[iteration], rust[measurement], gene_wise=genewise, rust=True)
        record(stage, "bound", portable_bound,
               bound_route(reference[measurement], upper), exact)
        record(stage, "optimizer",
               portable_optimizer,
               line_route(reference[iteration], reference[measurement], gene_wise=genewise, rust=False))
    # The conditional cohort fit uses frozen gene-wise estimates for selection.
    eligible = available(reference["dispGeneEst"]) and mp.mpf(reference["dispGeneEst"]) > mp.mpf("1e-6")
    exact_trend = ("included" if gene in prior.included else "excluded_ratio") if eligible else "excluded_minimum"
    exact_outlier = "gene_wise" if prior.outlier(base_mean, mp.mpf(oracle["gene_wise"]["dispersion"])) else "map"
    record("trend", "final_screen", trend_route(rust), trend_route(reference), exact_trend)
    record("final_dispersion", "outlier", outlier_route(rust["dispOutlier"]),
           outlier_route(reference["dispOutlier"]), exact_outlier)

    if available(rust["rustBetaOptimIter"]):
        rust_glm = "fallback"
    else:
        rust_glm = "irls" if rust["betaConv"].lower() == "true" else "irls_nonconverged"
    r_glm = "irls" if reference["betaConv"].lower() == "true" else "fallback_inferred"
    record("glm", "optimizer", rust_glm, r_glm)
    return records


def aliquot_tables(directory, genes):
    return {
        key: keyed_rows(directory / name, "gene", genes)
        for key, name in (
            ("means", "preliminary_means.tsv"), ("beta", "coefficients.tsv"),
            ("se", "standard_errors.tsv"),
        )
    }


def compare_contrast(task):
    with mp.workdps(75):
        return _compare_contrast(*task)


def _compare_contrast(contrast, fixture, native, reference, oracle, factors, unfloored_information):
    genes = set(oracle)
    count_columns, counts = keyed_rows(fixture / "counts.tsv", "gene", genes)
    design_columns, design_rows = keyed_rows(fixture / "design_matrix.tsv", "sample")
    samples, coefficients = count_columns[1:], design_columns[1:]
    design = [[design_rows[sample][coefficient] for coefficient in coefficients] for sample in samples]

    _, frozen_results = keyed_rows(fixture / "reference_results.tsv", "gene")
    _, fitted_dispersion = keyed_rows(fixture / "reference_fit_diagnostics.tsv", "gene")
    _, rust_results = keyed_rows(native / "results.tsv", "gene", genes)
    _, rust_diag = keyed_rows(native / "diagnostics.tsv", "gene", genes)
    roots_path = native / "dispersion_roots.tsv"
    native_roots = keyed_rows(roots_path, "gene", genes)[1] if roots_path.is_file() else {}
    _, r_gene_wise = keyed_rows(reference / "gene_wise.tsv", "gene", genes)
    _, rust_offsets = keyed_rows(native / "size_factors.tsv", "sample", set(samples))
    _, r_offsets = keyed_rows(reference / "size_factors.tsv", "sample", set(samples))
    if unfloored_information:
        _, r_map = keyed_rows(reference / "map.tsv", "gene", genes)
        r_factors = [r_offsets[sample]["sizeFactor"] for sample in samples]
        ridge = (deseq2_default_ridge(),) * len(coefficients)
    (rust_prior,) = read_rows(native / "dispersion_prior.tsv")
    (r_prior,) = read_rows(reference / "dispersion_prior.tsv")
    rust, r = aliquot_tables(native, genes), aliquot_tables(reference, genes)
    for key in ("means", "beta"):
        if rust[key][0] != r[key][0]:
            raise ValueError(f"{contrast}: observed {key} column mismatch")
    if rust["se"][0] != ["gene", *coefficients] or r["se"][0] != ["gene", *(f"SE_{c}" for c in coefficients)]:
        raise ValueError(f"{contrast}: observed standard error column mismatch")

    fitted_population = (
        (gene, mp.mpf(result["baseMean"]), mp.mpf(fitted_dispersion[gene]["dispGeneEst"]))
        for gene, result in frozen_results.items() if available(fitted_dispersion[gene]["dispGeneEst"])
    )
    trend = fit_trend_prior(fitted_population, len(samples) - len(coefficients))
    exact_offsets = [mp.mpf(factors[sample]) for sample in samples]
    estimates = defaultdict(list)

    def record(stage, identity, portable, deseq2, exact):
        estimates[stage].append((f"{contrast}/{identity}", observed(portable), observed(deseq2), decimal(exact)))

    for sample, offset in zip(samples, exact_offsets):
        record("size_factor", sample, rust_offsets[sample]["size_factor"], r_offsets[sample]["sizeFactor"], offset)
    record("prior_variance", "cohort", rust_prior["prior_variance"], r_prior["prior_variance"], trend.prior_variance)

    log_two = mp.log(2)
    routes = []
    for gene in sorted(genes):
        values = [int(counts[gene][name]) for name in samples]
        base_mean, means, _, _ = preliminary_means(values, exact_offsets, design)
        result, ref = rust_results[gene], frozen_results[gene]
        exact = oracle[gene]
        fitted = exact["status"] == "fitted"
        diagnostics = fitted_dispersion[gene] | {"dispGeneIter": r_gene_wise[gene]["dispGeneIter"]}
        record("base_mean", gene, result["baseMean"], ref["baseMean"], base_mean)
        for index, sample in enumerate(samples):
            record("preliminary_mean", f"{gene}/{sample}", rust["means"][1][gene][sample],
                   r["means"][1][gene][sample], means[index] if means is not None else None)
        for field, stage, truth in (
            ("dispGeneEst", "gene_wise_dispersion", mp.mpf(exact["gene_wise"]["dispersion"]) if fitted else None),
            ("dispFit", "fitted_trend", trend.trend(mp.mpf(ref["baseMean"])) if fitted else None),
            ("dispMAP", "map_dispersion", mp.mpf(exact["map"]["dispersion"]) if fitted else None),
        ):
            record(stage, gene, rust_diag[gene][field], diagnostics[field], truth)
        beta = [None] * len(coefficients)
        standard_errors = [None] * len(coefficients)
        statistic = probability = None
        if fitted:
            glm = exact["glm"]
            beta = [mp.mpf(value) / log_two for value in glm["coefficients"]]
            if unfloored_information and glm["means_below_information_floor"]:
                dataset = Gene.prepare(values, r_factors, design)
                covariance = coefficient_covariance(dataset, tuple(map(mp.mpf, glm["means"])),
                    mp.mpf(r_map[gene]["dispersion"]), ridge, mp.zero)
                standard_errors = [mp.sqrt(covariance[i, i]) / log_two for i in range(len(beta))]
                statistic = beta[-1] / standard_errors[-1]
                probability = mp.erfc(abs(statistic) / mp.sqrt(2))
            else:
                standard_errors = [mp.sqrt(mp.mpf(row[i])) / log_two
                                   for i, row in enumerate(glm["covariance"])]
                statistic = mp.mpf(exact["wald"]["statistic"])
                probability = mp.exp(mp.mpf(exact["wald"]["log_pvalue"]))
        for index, coefficient in enumerate(coefficients):
            record("coefficient", f"{gene}/{coefficient}", rust["beta"][1][gene][coefficient],
                   r["beta"][1][gene][coefficient], beta[index])
            record("standard_error", f"{gene}/{coefficient}", rust["se"][1][gene][coefficient],
                   r["se"][1][gene][f"SE_{coefficient}"], standard_errors[index])
        record("wald_statistic", gene, result["stat"], ref["stat"], statistic)
        record("wald_pvalue", gene, result["pvalue"], ref["pvalue"], probability)
        routes.extend(compare_routes(contrast, gene, rust_diag[gene], diagnostics, exact,
                                     mp.mpf(ref["baseMean"]), trend, max(10, len(samples)),
                                     native_roots.get(gene)))
    return contrast, dict(estimates), routes


def load_oracle(path, panel, reference_root, reference_hashes=FROZEN):
    groups = defaultdict(dict)
    with gzip.open(path, "rt") as handle:
        metadata = json.loads(next(handle))
        if metadata["panel_sha256"] != sha256(panel):
            raise ValueError("the oracle uses a different panel manifest")
        if metadata["reference_manifest_sha256"] != sha256(reference_hashes):
            raise ValueError("the oracle uses a different reference manifest")
        for contrast, files in metadata["stage_file_sha256"].items():
            for name, digest in files.items():
                if sha256(reference_root / contrast / name) != digest:
                    raise ValueError(f"{contrast}/{name}: changed oracle stage input")
        for line in handle:
            row = json.loads(line)
            if row["gene"] in groups[row["contrast"]]:
                raise ValueError(f"duplicate oracle case {row['contrast']}/{row['gene']}")
            groups[row["contrast"]][row["gene"]] = row
    expected = {(row["contrast"], row["gene"]) for row in read_rows(panel)}
    if {(contrast, gene) for contrast, values in groups.items() for gene in values} != expected:
        raise ValueError("oracle cases do not match the panel")
    return groups


def write_rows(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "NA" if row.get(key) in (None, "") else row[key] for key in keys})


def summarize(results):
    comparisons = (("rsdeseq2_to_oracle", 1, 3), ("deseq2_to_oracle", 2, 3), ("rsdeseq2_to_deseq2", 1, 2))
    for contrast, estimates in results:
        for stage, pairs in sorted(estimates.items()):
            for name, actual, reference in comparisons:
                metrics = summarize_numeric_errors(((pair[0], pair[actual], pair[reference]) for pair in pairs),
                                                   probability=stage == "wald_pvalue")
                yield dict(contrast=contrast, stage=stage, comparison=name, **metrics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", type=Path, default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--panel", type=Path, default=ROOT / "docs/data/precision_oracle_panel.tsv")
    parser.add_argument("--oracle", type=Path, default=ROOT / "docs/data/precision_oracle_1.54.0.jsonl.gz")
    parser.add_argument("--reference-stages", type=Path, required=True)
    parser.add_argument("--reference-hashes", type=Path, default=FROZEN)
    parser.add_argument("--portable-stages", type=Path, required=True)
    parser.add_argument("--scoreboard", type=Path, required=True)
    parser.add_argument("--routes", type=Path, required=True)
    parser.add_argument("--unfloored-information", action="store_true",
                        help="evaluate oracle covariance at its fitted means for Converged replay")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    fixtures = fixture_directories(args.fixture_root, args.reference_hashes)
    if args.jobs < 1:
        parser.error("use at least one worker")
    oracle = load_oracle(args.oracle, args.panel, args.reference_stages, args.reference_hashes)
    tasks = []
    cache = {}
    with mp.workdps(75):
        for contrast, fixture in sorted(fixtures.items()):
            counts_path = fixture / "counts.tsv"
            digest = sha256(counts_path)
            if digest not in cache:
                cache[digest] = {key: decimal(value) for key, value in median_ratio_size_factors(counts_path).items()}
            tasks.append((contrast, fixture, args.portable_stages / contrast, args.reference_stages / contrast,
                          oracle[contrast], cache[digest], args.unfloored_information))
    estimates_by_contrast = []
    pooled = defaultdict(list)
    routes = []
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        for contrast, estimates, cases in executor.map(compare_contrast, tasks):
            print(f"Compared {contrast}", flush=True)
            estimates_by_contrast.append((contrast, estimates))
            for stage, pairs in estimates.items():
                pooled[stage].extend(pairs)
            routes.extend(cases)
    estimates_by_contrast.insert(0, ("all", pooled))
    write_rows(args.scoreboard, list(summarize(estimates_by_contrast)))
    write_rows(args.routes, routes)


if __name__ == "__main__":
    main()
