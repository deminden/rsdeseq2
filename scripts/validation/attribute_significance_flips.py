#!/usr/bin/env python3
"""Replay fixed-input GLMs and adjustment for the full GTEx threshold crossings."""

import argparse
from bisect import insort
import csv
import math
from pathlib import Path
import sys

from mpmath import mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.fit_gtex_panel import keyed_rows  # noqa: E402
from scripts.oracle.negative_binomial import Gene, deseq2_default_ridge, fit_glm, wald  # noqa: E402
from scripts.oracle.select_gtex_panel import fixture_directories  # noqa: E402
from scripts.validation.parity_metrics import ALPHAS, parse  # noqa: E402


FIELDS = (
    "contrast", "gene", "alpha", "deseq2_pvalue", "converged_pvalue",
    "oracle_log_pvalue_at_deseq2_inputs", "oracle_log_pvalue_at_converged_inputs",
    "deseq2_padj", "converged_padj", "deseq2_population_with_converged_gene",
    "converged_population_with_deseq2_gene", "own_pvalue_sufficient",
    "other_pvalues_sufficient", "deseq2_dispersion", "converged_dispersion",
    "deseq2_log2FoldChange", "converged_log2FoldChange", "deseq2_lfcSE", "converged_lfcSE",
)


def significant(value, alpha):
    return math.isfinite(value) and value < alpha


def adjusted_at(population, gene, pvalue):
    """BH for one gene with the supplied raw p-value and all of its peers."""
    if not math.isfinite(pvalue):
        return math.nan
    peers = sorted(value for other, value in population.items()
                   if other != gene and math.isfinite(value))
    insort(peers, pvalue)
    count = len(peers)
    # Tied ranks have the same adjusted value because the last tie
    # contributes the smallest rank-scaled probability in the group.
    rank = peers.index(pvalue)
    return min(1.0, min((count / (index + 1)) * peers[index]
                        for index in range(rank, count)))


def oracle_log_pvalue(counts, design, factors, dispersion):
    if not math.isfinite(dispersion) or dispersion <= 0 or not any(counts):
        return "NA"
    gene = Gene.prepare(counts, factors, design)
    ridge = (deseq2_default_ridge(),) * len(design[0])
    fit = fit_glm(gene, dispersion, ridge, information_floor="0.5")
    contrast = [0] * (len(design[0]) - 1) + [1]
    return mp.nstr(wald(fit, contrast)["log_pvalue"], 55)


def fitted_inputs(fixture, reference_stages, native_stages, genes):
    count_columns, count_rows = keyed_rows(fixture / "counts.tsv", "gene", genes)
    design_columns, design_rows = keyed_rows(fixture / "design_matrix.tsv", "sample")
    _, reference = keyed_rows(reference_stages / "size_factors.tsv", "sample")
    _, native = keyed_rows(native_stages / "size_factors.tsv", "sample")
    samples = count_columns[1:]
    if list(design_rows) != samples or reference.keys() != native.keys() or reference.keys() != set(samples):
        raise ValueError(f"{fixture}: count, design and offset samples differ")
    design = [[float(design_rows[sample][coefficient]) for coefficient in design_columns[1:]]
              for sample in samples]
    counts = {gene: [int(row[sample]) for sample in samples] for gene, row in count_rows.items()}
    return (design, counts, [float(reference[sample]["sizeFactor"]) for sample in samples],
            [float(native[sample]["size_factor"]) for sample in samples])


def threshold_crossings(reference, native):
    for gene, ref in reference.items():
        fit = native[gene]
        ref_q, fit_q = parse(ref["padj"]), parse(fit["padj"])
        crossings = [alpha for alpha in ALPHAS if significant(ref_q, alpha) != significant(fit_q, alpha)]
        if crossings:
            yield gene, ref, fit, crossings


def audit_contrast(fixture, reference_stages, native_stages):
    _, reference = keyed_rows(fixture / "reference_results.tsv", "gene")
    _, native = keyed_rows(native_stages / "results.tsv", "gene")
    if reference.keys() != native.keys():
        raise ValueError(f"{fixture}: expected and fitted gene identities differ")
    crossings = list(threshold_crossings(reference, native))
    if not crossings:
        return
    ref_population = {gene: parse(row["pvalue"]) for gene, row in reference.items()}
    fit_population = {gene: parse(row["pvalue"]) for gene, row in native.items()}
    design, counts, ref_factors, fit_factors = fitted_inputs(
        fixture, reference_stages, native_stages, {row[0] for row in crossings},
    )
    for gene, ref, fit, alphas in crossings:
        ref_p, fit_p = ref_population[gene], fit_population[gene]
        original_q = adjusted_at(ref_population, gene, ref_p)
        fitted_q = adjusted_at(fit_population, gene, fit_p)
        own_q = adjusted_at(ref_population, gene, fit_p)
        others_q = adjusted_at(fit_population, gene, ref_p)
        with mp.workdps(80):
            exact_ref = oracle_log_pvalue(counts[gene], design, ref_factors, parse(ref["dispersion"]))
            exact_fit = oracle_log_pvalue(counts[gene], design, fit_factors, parse(fit["dispersion"]))
        for alpha in alphas:
            was_significant = significant(parse(ref["padj"]), alpha)
            if (significant(original_q, alpha) != was_significant
                    or significant(fitted_q, alpha) != significant(parse(fit["padj"]), alpha)):
                raise ValueError(f"{fixture.name}/{gene}: cohort does not reproduce the BH decisions")
            yield (
                fixture.name, gene, alpha, ref["pvalue"], fit["pvalue"], exact_ref, exact_fit,
                ref["padj"], fit["padj"], own_q, others_q,
                significant(own_q, alpha) != was_significant,
                significant(others_q, alpha) != was_significant,
                ref["dispersion"], fit["dispersion"], ref["log2FoldChange"], fit["log2FoldChange"],
                ref["lfcSE"], fit["lfcSE"],
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", required=True, type=Path)
    parser.add_argument("--reference-hashes", required=True, type=Path)
    parser.add_argument("--reference-stages", required=True, type=Path)
    parser.add_argument("--converged-stages", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    fixtures = fixture_directories(args.fixture_root, args.reference_hashes)
    with args.output.open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for contrast, fixture in sorted(fixtures.items()):
            rows = list(audit_contrast(fixture, args.reference_stages / contrast,
                                       args.converged_stages / contrast))
            writer.writerows(rows)
            print(f"{contrast}: {len(rows)} threshold crossings", flush=True)


if __name__ == "__main__":
    main()
