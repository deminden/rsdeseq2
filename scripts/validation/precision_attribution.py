#!/usr/bin/env python3
"""Attribute GTEx p-value differences with exact downstream stage replays."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
import sys

from mpmath import mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.oracle.negative_binomial import (  # noqa: E402
    Design, DispersionObjective, Gene, GlmObjective, coefficient_covariance, deseq2_default_ridge, fit_dispersion,
)
from scripts.oracle.select_gtex_panel import FROZEN, fixture_directories, read_rows, sha256  # noqa: E402
from scripts.oracle.workflow import (  # noqa: E402
    fit_trend_prior, median_ratio_size_factors, preliminary_means, prior_from_log_residuals,
)
from scripts.validation.precision_three_way import (  # noqa: E402
    aliquot_tables, available, decimal, keyed_rows, load_oracle, write_rows,
)

STAGES = (
    "size_factor", "base_mean", "preliminary_mean", "gene_wise_dispersion",
    "fitted_trend", "prior_variance", "final_dispersion", "coefficient",
    "standard_error", "wald_statistic", "wald_pvalue",
)


@dataclass(frozen=True)
class Observations:
    offsets: tuple
    means: dict
    beta: dict
    se: dict
    results: dict
    diagnostics: dict
    variance: object
    residual_variance: object

    @classmethod
    def read(cls, directory, samples, coefficients, genes, results_path, diagnostics_path, reference):
        _, offsets = keyed_rows(directory / "size_factors.tsv", "sample", set(samples))
        (_, results), (_, diagnostics) = (
            keyed_rows(results_path, "gene"), keyed_rows(diagnostics_path, "gene"),
        )
        (prior,) = read_rows(directory / "dispersion_prior.tsv")
        observed = aliquot_tables(directory, genes)
        size_factor = "sizeFactor" if reference else "size_factor"
        se_fields = [f"SE_{name}" for name in coefficients] if reference else coefficients

        def matrix(label, columns):
            return {gene: tuple(mp.mpf(observed[label][1][gene][name]) for name in columns)
                    for gene in sorted(genes)}

        return cls(
            tuple(mp.mpf(offsets[sample][size_factor]) for sample in samples),
            matrix("means", samples), matrix("beta", coefficients), matrix("se", se_fields),
            results, diagnostics, mp.mpf(prior["prior_variance"]), mp.mpf(prior["log_residual_variance"]),
        )

    def population(self):
        return {gene: (mp.mpf(self.results[gene]["baseMean"]), mp.mpf(row["dispGeneEst"]))
                for gene, row in self.diagnostics.items() if available(row["dispGeneEst"])}


class Replay:
    def __init__(self, counts, design, samples, coefficients):
        self.coefficients = coefficients
        self.counts = counts
        self.design = design
        self.prepared_design = Design(design, len(samples))
        self.weights = (mp.one,) * len(samples)
        self.ridge = (deseq2_default_ridge(),) * len(coefficients)
        self.floor = mp.mpf("0.5")
        self.bounds = (mp.mpf("1e-8"), max(10, len(samples)))
        self.df = len(samples) - len(coefficients)
        self.dispersion_cache = {}

    def model(self, gene, offsets):
        return Gene(self.counts[gene], offsets, self.weights, self.prepared_design)

    def solve_dispersion(self, gene, offsets, means, prior=None):
        # With means supplied, offsets do not enter the dispersion equation.
        key = gene, means, prior
        if key not in self.dispersion_cache:
            objective = DispersionObjective(self.model(gene, offsets), means, prior)
            self.dispersion_cache[key] = fit_dispersion(objective, self.bounds).dispersion
        return self.dispersion_cache[key]

    def early_stages(self, offsets, *, base=None, means=None):
        rows = {}
        for gene, counts in self.counts.items():
            if means is None:
                mean, fitted, _, _ = preliminary_means(
                    counts, offsets, self.design, None if base is None else base[gene],
                )
            else:
                mean, fitted = base[gene], means[gene]
            gene_dispersion = self.solve_dispersion(gene, offsets, fitted)
            rows[gene] = (mean, fitted, gene_dispersion)
        return rows

    def trend(self, off_panel, staged, initial=None):
        population = [(gene, mean, value) for gene, (mean, value) in off_panel.items()
                      if gene not in staged]
        population.extend((gene, mean, value) for gene, (mean, _, value) in staged.items())
        return fit_trend_prior(population, self.df, initial)

    def exact_dispersion(self, offsets, means, gene, gene_dispersion, trend, variance, residual):
        if mp.log(gene_dispersion / trend) > 2 * mp.sqrt(residual):
            return gene_dispersion
        return self.solve_dispersion(gene, offsets, means, (trend, variance))

    def probability(self, gene, offsets, dispersion, beta=None):
        model = self.model(gene, offsets)
        objective = GlmObjective(model, dispersion, self.ridge)
        if beta is None:
            beta, means = objective.coefficients()
        else:
            means = objective.means(beta)
        covariance = coefficient_covariance(model, means, dispersion, self.ridge, self.floor)
        target = len(self.coefficients) - 1
        return normal_two_sided(beta[target] / mp.sqrt(covariance[target, target]))

    def continue_with_trend(self, offsets, staged, trend):
        return {
            gene: self.probability(gene, offsets, self.exact_dispersion(
                offsets, means, gene, dispersion, trend.trend(base),
                trend.prior_variance, trend.log_residual_variance,
            ))
            for gene, (base, means, dispersion) in staged.items()
        }

    def observed_boundaries(self, source, common_population, initial):
        offsets = source.offsets
        means = {gene: mp.mpf(source.results[gene]["baseMean"]) for gene in self.counts}
        gene_wise = {gene: mp.mpf(source.diagnostics[gene]["dispGeneEst"]) for gene in self.counts}
        population = source.population()
        for options in ({}, {"base": means}, {"base": means, "means": source.means}):
            staged = self.early_stages(offsets, **options)
            trend = self.trend(common_population, staged, initial)
            yield self.continue_with_trend(offsets, staged, trend)

        staged = {gene: (means[gene], source.means[gene], gene_wise[gene]) for gene in self.counts}
        trend = self.trend(population, staged, initial)
        yield self.continue_with_trend(offsets, staged, trend)

        residuals = [mp.log(alpha / mp.mpf(source.diagnostics[gene]["dispFit"]))
                     for gene, (mean, alpha) in population.items()
                     if mean > 0 and alpha >= mp.mpf("1e-6")]
        exact_prior = prior_from_log_residuals(residuals, self.df)
        observed_prior = source.variance, source.residual_variance
        trend_values = {gene: mp.mpf(source.diagnostics[gene]["dispFit"]) for gene in self.counts}
        for variance, log_residual_variance in (exact_prior, observed_prior):
            yield {
                gene: self.probability(gene, offsets, self.exact_dispersion(
                    offsets, source.means[gene], gene, gene_wise[gene], trend_values[gene],
                    variance, log_residual_variance,
                ))
                for gene in self.counts
            }

        final = {gene: mp.mpf(source.diagnostics[gene]["dispersion"]) for gene in self.counts}
        yield {gene: self.probability(gene, offsets, final[gene]) for gene in self.counts}
        log_two = mp.log(2)
        yield {gene: self.probability(gene, offsets, final[gene],
                                      tuple(value * log_two for value in source.beta[gene]))
               for gene in self.counts}
        yield {gene: normal_two_sided(source.beta[gene][-1] / source.se[gene][-1]) for gene in self.counts}
        yield {gene: normal_two_sided(mp.mpf(source.results[gene]["stat"])) for gene in self.counts}
        yield {gene: mp.mpf(source.results[gene]["pvalue"]) for gene in self.counts}


def normal_two_sided(statistic):
    return mp.erfc(abs(statistic) / mp.sqrt(2))


def replay_contrast(task):
    contrast, fixture, native, reference, oracle, factors = task
    with mp.workdps(75):
        return contrast, _replay_contrast(fixture, native, reference, oracle, factors)


def _replay_contrast(fixture, native, reference, oracle, factors):
    genes = {gene for gene, row in oracle.items() if row["status"] == "fitted"}
    count_columns, count_rows = keyed_rows(fixture / "counts.tsv", "gene", genes)
    design_columns, design_rows = keyed_rows(fixture / "design_matrix.tsv", "sample")
    samples, coefficients = count_columns[1:], design_columns[1:]
    design = [[design_rows[sample][coefficient] for coefficient in coefficients] for sample in samples]
    counts = {gene: tuple(int(count_rows[gene][name]) for name in samples) for gene in sorted(genes)}
    original = Observations.read(
        reference, samples, coefficients, genes,
        fixture / "reference_results.tsv", fixture / "reference_fit_diagnostics.tsv", True,
    )
    portable = Observations.read(
        native, samples, coefficients, genes, native / "results.tsv", native / "diagnostics.tsv", False,
    )
    exact_offsets = tuple(mp.mpf(factors[sample]) for sample in samples)
    replay = Replay(counts, design, samples, coefficients)
    population = original.population()
    initial_trend = replay.trend(population, {})
    initial = initial_trend.asymptotic_dispersion, initial_trend.extra_poisson
    exact_stages = replay.early_stages(exact_offsets)
    exact_trend = replay.trend(population, exact_stages, initial)
    exact_p = replay.continue_with_trend(exact_offsets, exact_stages, exact_trend)
    rust = replay.observed_boundaries(portable, population, initial)
    r = replay.observed_boundaries(original, population, initial)
    previous_gap = dict.fromkeys(genes, mp.zero)
    contributions = {gene: [] for gene in counts}
    for rust_p, r_p in zip(rust, r):
        for gene in counts:
            gap = (rust_p[gene] - exact_p[gene]) - (r_p[gene] - exact_p[gene])
            contributions[gene].append(gap - previous_gap[gene])
            previous_gap[gene] = gap
    for gene, values in contributions.items():
        expected = mp.mpf(portable.results[gene]["pvalue"]) - mp.mpf(original.results[gene]["pvalue"])
        if len(values) != len(STAGES) or abs(mp.fsum(values) - expected) > 32 * mp.eps:
            raise ArithmeticError(f"{gene}: the stage contributions do not recover the final gap")
    return {gene: [decimal(value) for value in values] for gene, values in contributions.items()}


def summarize(results):
    for contrast, genes in results:
        columns = list(zip(*genes.values()))
        magnitudes = [mp.fsum(abs(mp.mpf(value)) for value in column) for column in columns]
        total = mp.fsum(magnitudes)
        for index, stage in enumerate(STAGES):
            column = list(map(mp.mpf, columns[index]))
            worst = max(range(len(column)), key=lambda position: abs(column[position]))
            yield dict(
                contrast=contrast, stage=stage, gene_contrasts=len(column),
                sum_abs_contribution=decimal(magnitudes[index]),
                share_abs_contribution=decimal(magnitudes[index] / total if total else mp.zero),
                sum_signed_contribution=decimal(mp.fsum(column)),
                max_abs_contribution=decimal(abs(column[worst])), worst_gene=list(genes)[worst],
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-root", type=Path, default=ROOT / "results/benchmarks/gtex_mode_contrasts")
    parser.add_argument("--panel", type=Path, default=ROOT / "docs/data/precision_oracle_panel.tsv")
    parser.add_argument("--oracle", type=Path, default=ROOT / "docs/data/precision_oracle_1.54.0.jsonl.gz")
    parser.add_argument("--reference-stages", type=Path, required=True)
    parser.add_argument("--reference-hashes", type=Path, default=FROZEN)
    parser.add_argument("--portable-stages", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("use at least one worker")
    fixtures = fixture_directories(args.fixture_root, args.reference_hashes)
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
                          oracle[contrast], cache[digest]))
        pooled = {}
        contrasts = []
        with ProcessPoolExecutor(max_workers=args.jobs) as executor:
            for contrast, cases in executor.map(replay_contrast, tasks):
                print(f"Attributed {contrast}", flush=True)
                contrasts.append((contrast, cases))
                pooled.update({f"{contrast}/{gene}": row for gene, row in cases.items()})
        write_rows(args.output, list(summarize([("all", pooled), *contrasts])))


if __name__ == "__main__":
    main()
