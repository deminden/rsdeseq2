"""Independent estimating equations for the GTEx stage replay."""

from __future__ import annotations

import csv
from dataclasses import dataclass

from mpmath import mp

from scripts.oracle.negative_binomial import Gene, GlmObjective, deseq2_default_ridge


def median(values):
    ordered = sorted(values)
    if not ordered:
        raise ValueError("the median needs observations")
    middle = len(ordered) // 2
    return ordered[middle] if len(ordered) % 2 else (ordered[middle - 1] + ordered[middle]) / 2


def median_ratio_size_factors(path):
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        samples = next(reader)[1:]
        ratios = [[] for _ in samples]
        log_count = {}
        for _, *cells in reader:
            row = tuple(map(int, cells))
            if not all(row):
                continue
            for value in row:
                if value not in log_count:
                    log_count[value] = mp.log(value)
            center = mp.fsum(log_count[value] for value in row) / len(row)
            for sample, value in enumerate(row):
                ratios[sample].append(log_count[value] - center)
    return {sample: mp.exp(median(values)) for sample, values in zip(samples, ratios)}


def preliminary_means(counts, offsets, design, base_mean=None):
    gene = Gene.prepare(counts, offsets, design)
    normalized = [value / offset for value, offset in zip(gene.counts, gene.offsets)]
    if base_mean is None:
        base_mean = mp.fsum(normalized) / len(normalized)
    if not base_mean:
        return base_mean, None, "all_zero", 0

    gram = gene.design.gram(gene.weights)
    coefficients = mp.lu_solve(gram, gene.design.transpose_multiply(normalized))
    projected = gene.design.predict(coefficients)
    if len(set(gene.design.rows)) == gene.design.width:
        fitted = tuple(mean * offset for mean, offset in zip(projected, gene.offsets))
        route = "linear"
    else:
        number = len(counts)
        variance = mp.fsum((value - base_mean) ** 2 for value in normalized) / (number - 1)
        inverse_offset = mp.fsum(1 / offset for offset in gene.offsets) / number
        moments = (variance - inverse_offset * base_mean) / base_mean ** 2
        projected = [max(1, value) for value in projected]
        rough = mp.fsum(((value - mean) ** 2 - mean) / mean ** 2
                       for value, mean in zip(normalized, projected)) / (number - gene.design.width)
        initial = max(mp.mpf("1e-8"), min(max(10, number), moments, rough))
        objective = GlmObjective(gene, initial, [deseq2_default_ridge()] * gene.design.width)
        _, fitted = objective.coefficients()
        route = "glm"
    floor = mp.mpf("0.5")
    return base_mean, tuple(max(floor, mean) for mean in fitted), route, sum(mean < floor for mean in fitted)


def _projection(coefficients, inverse_mean):
    return coefficients[0] + coefficients[1] * inverse_mean


def _gamma_objective(rows, coefficients):
    fitted = (_projection(coefficients, inverse_mean) for _, inverse_mean, _ in rows)
    return -mp.fsum(response / mean + mp.log(mean)
                    for (_, _, response), mean in zip(rows, fitted))


def _gamma_step(rows, coefficients, fisher=False):
    score = ([], [])
    hessian = ([], [], [])
    for _, inverse_mean, response in rows:
        fitted = _projection(coefficients, inverse_mean)
        inverse_fit = 1 / fitted
        relative = response * inverse_fit
        squared = inverse_fit ** 2
        residual = (relative - 1) * inverse_fit
        curvature = squared if fisher else (2 * relative - 1) * squared
        cross = inverse_mean * curvature
        score[0].append(residual)
        score[1].append(inverse_mean * residual)
        hessian[0].append(curvature)
        hessian[1].append(cross)
        hessian[2].append(inverse_mean * cross)
    g0, g1 = map(mp.fsum, score)
    h00, h01, h11 = map(mp.fsum, hessian)
    determinant = h00 * h11 - h01 ** 2
    if h00 <= 0 or determinant <= 0:
        if fisher:
            raise ArithmeticError("singular Gamma trend information")
        return _gamma_step(rows, coefficients, fisher=True)
    delta = ((h11 * g0 - h01 * g1) / determinant, (h00 * g1 - h01 * g0) / determinant)
    return delta, delta[0] * g0 + delta[1] * g1


def _fit_gamma(rows, coefficients):
    objective = _gamma_objective(rows, coefficients)
    accuracy = mp.mpf(10) ** -(mp.dps - 20)
    for _ in range(80):
        delta, improvement = _gamma_step(rows, coefficients)
        if all(abs(step) <= accuracy * value for step, value in zip(delta, coefficients)):
            return coefficients
        scale = mp.one
        rounding = 64 * mp.eps * max(1, abs(objective))
        for _ in range(80):
            proposal = tuple(value + scale * step for value, step in zip(coefficients, delta))
            if min(proposal) > 0:
                value = _gamma_objective(rows, proposal)
                if value > objective or (0 < improvement <= rounding and value >= objective - rounding):
                    coefficients, objective = proposal, value
                    break
            scale /= 2
        else:
            raise ArithmeticError("Gamma trend proposal did not improve the objective")
    raise ArithmeticError("Gamma trend coefficients did not converge")


@dataclass(frozen=True)
class TrendPrior:
    asymptotic_dispersion: object
    extra_poisson: object
    included: frozenset
    prior_variance: object
    log_residual_variance: object
    iterations: int

    def trend(self, base_mean):
        return self.asymptotic_dispersion + self.extra_poisson / base_mean

    def outlier(self, base_mean, dispersion):
        return mp.log(dispersion / self.trend(base_mean)) > 2 * mp.sqrt(self.log_residual_variance)


def prior_from_log_residuals(residuals, residual_df):
    if residual_df <= 3:
        raise ValueError("the parametric trend replay requires more than three residual degrees of freedom")
    center = median(residuals)
    scale = mp.mpf("1.4826") * median(abs(value - center) for value in residuals)
    variance = scale ** 2
    prior = max(mp.mpf("0.25"), variance - mp.polygamma(1, mp.mpf(residual_df) / 2))
    return prior, variance


def fit_trend_prior(population, residual_df, initial=None):
    cutoff = mp.mpf("1e-6")
    lower_ratio = mp.mpf("1e-4")
    population = [(gene, 1 / mean, dispersion)
                  for gene, mean, dispersion in population if mean > 0 and dispersion >= cutoff]
    eligible = [row for row in population if row[2] > cutoff]

    def retained(coefficients):
        return [row for row in eligible if lower_ratio < row[2] / _projection(coefficients, row[1]) < 15]

    coefficients = initial if initial is not None else (mp.mpf("0.1"), mp.one)
    for iteration in range(1, 41):
        selected = retained(coefficients)
        coefficients = _fit_gamma(selected, coefficients)
        if selected == retained(coefficients):
            break
    else:
        raise ArithmeticError("parametric trend selection did not reach a fixed point")

    residuals = [mp.log(dispersion / _projection(coefficients, inverse_mean))
                 for _, inverse_mean, dispersion in population]
    prior, variance = prior_from_log_residuals(residuals, residual_df)
    return TrendPrior(*coefficients, frozenset(row[0] for row in selected), prior, variance, iteration)
