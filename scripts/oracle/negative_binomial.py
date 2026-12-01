#!/usr/bin/env python3
"""Arbitrary-precision, conditional negative-binomial fits for validation."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
from pathlib import Path

from mpmath import mp


def deseq2_default_ridge():
    """Convert the default log2-scale ridge to natural-log coefficients."""
    return mp.mpf("1e-6") / mp.log(2) ** 2


def vector(values, size, name, minimum=None, strict=False):
    result = tuple(map(mp.mpf, values))
    if len(result) != size or any(not mp.isfinite(value) for value in result):
        raise ValueError(f"{name} must have {size} finite elements")
    if minimum is not None and any(
        value < minimum or (strict and value == minimum) for value in result
    ):
        relation = "greater than" if strict else "at least"
        raise ValueError(f"{name} elements must be {relation} {minimum}")
    return result


class Design:
    def __init__(self, rows, sample_count):
        if len(rows) != sample_count or not rows or not rows[0]:
            raise ValueError("the design must have one nonempty row per sample")
        self.width = len(rows[0])
        self.rows = tuple(vector(row, self.width, "design row") for row in rows)
        self.columns = tuple(zip(*self.rows))
        self.crossproducts = {
            (left, right): tuple(
                (index, a * b)
                for index, (a, b) in enumerate(zip(self.columns[left], self.columns[right]))
                if a and b
            )
            for left in range(self.width)
            for right in range(left + 1)
        }

    def gram(self, weights):
        result = mp.matrix(self.width)
        for (left, right), terms in self.crossproducts.items():
            value = mp.fsum(weights[index] if product == 1 else product * weights[index]
                            for index, product in terms)
            result[left, right] = result[right, left] = value
        return result

    def predict(self, coefficients):
        return tuple(dot(row, coefficients) for row in self.rows)

    def transpose_multiply(self, values):
        return mp.matrix([dot(column, values) for column in self.columns])


def dot(left, right):
    return mp.fsum(a * b for a, b in zip(left, right) if a and b)


@dataclass(frozen=True)
class Gene:
    counts: tuple
    offsets: tuple
    weights: tuple
    design: Design

    @classmethod
    def prepare(cls, counts, offsets, design, weights=None):
        n = len(counts)
        if not n or any(type(count) is not int or count < 0 for count in counts):
            raise ValueError("counts must be a nonempty vector of nonnegative integers")
        return cls(
            tuple(counts),
            vector(offsets, n, "offsets", minimum=0, strict=True),
            vector(weights if weights is not None else [1] * n, n, "weights", minimum=0),
            Design(design, n),
        )


def log_probability(count, mean, dispersion, log_gamma_count):
    shape = 1 / dispersion
    product = dispersion * mean
    return (
        mp.loggamma(shape + count) - mp.loggamma(shape) - log_gamma_count
        + count * mp.log(product) - (shape + count) * mp.log1p(product)
    )


class DispersionObjective:
    def __init__(self, gene, means, prior=None, cox_reid=True, weight_threshold="0.01"):
        self.gene = gene
        self.means = vector(means, len(gene.counts), "preliminary means", minimum=0, strict=True)
        self.prior = None
        if prior is not None:
            trend, variance = vector(prior, 2, "trend and prior variance", minimum=0, strict=True)
            self.prior = mp.log(trend), variance

        self.cox_design = None
        if cox_reid:
            (threshold,) = vector([weight_threshold], 1, "weight threshold", minimum=0)
            selected = tuple(index for index, weight in enumerate(gene.weights) if weight > threshold)
            columns = tuple(column for column in gene.design.columns
                            if any(column[index] for index in selected))
            if not columns:
                raise ValueError("the Cox–Reid adjustment has no selected design columns")
            rows = [tuple(column[index] for column in columns) for index in selected]
            self.cox_design = Design(rows, len(selected))
            self.cox_means = tuple(self.means[index] for index in selected)

        self.log_gamma_counts = {count: mp.loggamma(count + 1) for count in set(gene.counts)}

    def information(self, dispersion):
        products = tuple(dispersion * mean for mean in self.cox_means)
        working = tuple(mean / (1 + product) for mean, product in zip(self.cox_means, products))
        return self.cox_design.gram(working), working, products

    def value(self, log_dispersion):
        dispersion = mp.exp(log_dispersion)
        value = mp.fsum(
            weight * log_probability(count, mean, dispersion, self.log_gamma_counts[count])
            for count, mean, weight in zip(self.gene.counts, self.means, self.gene.weights)
            if weight
        )
        if self.cox_design is not None:
            information, _, _ = self.information(dispersion)
            determinant = mp.det(information)
            if determinant <= 0:
                raise ValueError("singular Cox–Reid information matrix")
            value -= mp.log(determinant) / 2
        if self.prior is not None:
            center, variance = self.prior
            value -= (log_dispersion - center) ** 2 / (2 * variance)
        return value

    def score(self, log_dispersion):
        dispersion = mp.exp(log_dispersion)
        shape = 1 / dispersion
        digamma_shape = mp.digamma(shape)
        differences = {count: mp.digamma(shape + count) - digamma_shape
                       for count in self.log_gamma_counts if count}
        differences[0] = mp.zero

        terms = []
        for count, mean, weight in zip(self.gene.counts, self.means, self.gene.weights):
            if weight:
                product = dispersion * mean
                terms.append(weight * (
                    shape * (mp.log1p(product) - differences[count]) + (count - mean) / (1 + product)
                ))
        score = mp.fsum(terms)

        if self.cox_design is not None:
            information, working, products = self.information(dispersion)
            derivative_weights = tuple(weight * product / (1 + product)
                                       for weight, product in zip(working, products))
            adjusted = information ** -1 * self.cox_design.gram(derivative_weights)
            score += mp.fsum(adjusted[index, index] for index in range(adjusted.rows)) / 2
        if self.prior is not None:
            center, variance = self.prior
            score -= (log_dispersion - center) / variance
        return score


def bracketed_root(score, left, right, f_left, f_right, accuracy):
    """Refine a sign-changing bracket with the Illinois false-position rule."""
    previous_side = None
    for _ in range(8 * mp.dps):
        if right - left <= accuracy:
            return (left + right) / 2
        point = left - f_left * (right - left) / (f_right - f_left)
        if not left < point < right:
            point = (left + right) / 2
        value = score(point)
        if value == 0:
            return point
        if mp.sign(value) == mp.sign(f_left):
            left, f_left = point, value
            if previous_side == "left":
                f_right /= 2
            previous_side = "left"
        else:
            right, f_right = point, value
            if previous_side == "right":
                f_left /= 2
            previous_side = "right"
    raise ArithmeticError("dispersion root bracket did not converge")


@dataclass(frozen=True)
class DispersionFit:
    dispersion: object
    objective: object
    score: object
    route: str
    stationary_points: int


def fit_dispersion(objective, bounds, intervals=48):
    lower, upper = vector(bounds, 2, "dispersion bounds", minimum=0, strict=True)
    if not lower < upper or type(intervals) is not int or intervals < 2:
        raise ValueError("dispersion bounds must increase and the grid needs at least two intervals")
    accuracy = mp.mpf(10) ** -(mp.dps - 16)
    grid = mp.linspace(mp.log(lower), mp.log(upper), intervals + 1)
    roots = []
    left = grid[0]
    f_left = objective.score(left)
    for right in grid[1:]:
        f_right = objective.score(right)
        if f_right == 0 and right < grid[-1]:
            roots.append(right)
        elif f_left * f_right < 0:
            roots.append(bracketed_root(objective.score, left, right, f_left, f_right, accuracy))
        left, f_left = right, f_right

    candidates = [(grid[0], lower, "lower_bound"), (grid[-1], upper, "upper_bound")]
    candidates.extend((root, mp.exp(root), "interior_root") for root in roots)
    scored = [(objective.value(point), point, dispersion, route)
              for point, dispersion, route in candidates]
    value, point, dispersion, route = max(scored, key=lambda row: row[0])
    return DispersionFit(dispersion, value, objective.score(point), route, len(roots))


def regularize(matrix, ridge):
    for index, penalty in enumerate(ridge):
        matrix[index, index] += penalty
    return matrix


class GlmObjective:
    def __init__(self, gene, dispersion, ridge):
        self.gene = gene
        (self.dispersion,) = vector([dispersion], 1, "dispersion", minimum=0, strict=True)
        self.ridge = vector(ridge if ridge is not None else [0] * gene.design.width,
                            gene.design.width, "ridge", minimum=0)
        self.shape = 1 / self.dispersion

    def means(self, beta):
        return tuple(offset * mp.exp(eta)
                     for offset, eta in zip(self.gene.offsets, self.gene.design.predict(beta)))

    def gain(self, beta, means, step):
        predictors = self.gene.design.predict(step)
        contributions = []
        for count, mean, weight, delta in zip(self.gene.counts, means, self.gene.weights, predictors):
            if weight and delta:
                product = self.dispersion * mean
                relative = product / (1 + product) * mp.expm1(delta)
                if relative > -1:
                    log_ratio = mp.log1p(relative)
                else:
                    log_ratio = mp.log1p(product * mp.exp(delta)) - mp.log1p(product)
                contributions.append(weight * (count * delta - (count + self.shape) * log_ratio))
        penalty = mp.fsum(ridge * delta * (coefficient + delta / 2)
                          for ridge, coefficient, delta in zip(self.ridge, beta, step))
        return mp.fsum(contributions) - penalty

    def newton_step(self, beta, means):
        residuals = []
        weights = []
        for count, mean, weight in zip(self.gene.counts, means, self.gene.weights):
            denominator = 1 + self.dispersion * mean
            residuals.append(weight * (count - mean) / denominator)
            weights.append(weight * mean * (1 + self.dispersion * count) / denominator ** 2)
        gradient = self.gene.design.transpose_multiply(residuals)
        for index, penalty in enumerate(self.ridge):
            gradient[index] -= penalty * beta[index]
        hessian = regularize(self.gene.design.gram(weights), self.ridge)
        return mp.lu_solve(hessian, gradient)

    def coefficients(self):
        # A weighted projection of log normalized counts initializes the solve.
        design = self.gene.design
        working_response = tuple(
            weight * mp.log((count + mp.mpf("0.5")) / offset)
            for count, offset, weight in zip(self.gene.counts, self.gene.offsets, self.gene.weights)
        )
        beta = mp.lu_solve(design.gram(self.gene.weights), design.transpose_multiply(working_response))
        means = self.means(beta)
        accuracy = mp.mpf(10) ** -(mp.dps - 16)

        for _ in range(200):
            correction = self.newton_step(beta, means)
            if all(abs(step) <= accuracy * max(1, abs(coefficient))
                   for step, coefficient in zip(correction, beta)):
                return beta, means
            scale = mp.one
            for _ in range(80):
                step = scale * correction
                if self.gain(beta, means, step) > 0:
                    beta += step
                    means = self.means(beta)
                    break
                scale /= 2
            else:
                raise ArithmeticError("GLM Newton update did not improve the objective")
        raise ArithmeticError("GLM coefficients did not converge")


@dataclass(frozen=True)
class GlmFit:
    coefficients: tuple
    covariance: tuple
    means: tuple
    deviance: object
    means_below_information_floor: int


def coefficient_covariance(gene, means, dispersion, ridge, floor):
    working = tuple(weight * max(mean, floor) / (1 + dispersion * max(mean, floor))
                    for mean, weight in zip(means, gene.weights))
    fisher = gene.design.gram(working)
    inverse = regularize(fisher.copy(), ridge) ** -1
    return inverse * fisher * inverse.T


def fit_glm(gene, dispersion, ridge=None, information_floor="0"):
    objective = GlmObjective(gene, dispersion, ridge)
    beta, means = objective.coefficients()
    (floor,) = vector([information_floor], 1, "information floor", minimum=0)
    covariance = coefficient_covariance(gene, means, objective.dispersion, objective.ridge, floor)
    likelihood = mp.fsum(
        weight * log_probability(count, mean, objective.dispersion, mp.loggamma(count + 1))
        for count, mean, weight in zip(gene.counts, means, gene.weights) if weight
    )
    return GlmFit(
        tuple(beta), tuple(tuple(row) for row in covariance.tolist()), means,
        -2 * likelihood, sum(mean < floor for mean in means),
    )


def wald(fit, contrast):
    coefficients = fit.coefficients
    contrast = vector(contrast, len(coefficients), "contrast")
    estimate = dot(contrast, coefficients)
    variance = dot(contrast, [dot(contrast, row) for row in fit.covariance])
    if variance <= 0:
        raise ValueError("the Wald contrast must have positive variance")
    standard_error = mp.sqrt(variance)
    statistic = estimate / standard_error
    return dict(estimate=estimate, standard_error=standard_error, statistic=statistic,
                log_pvalue=mp.log(mp.erfc(abs(statistic) / mp.sqrt(2))))


def likelihood_ratio(full, reduced):
    df = len(full.coefficients) - len(reduced.coefficients)
    if df <= 0:
        raise ValueError("the reduced model must have fewer coefficients than the full model")
    statistic = reduced.deviance - full.deviance
    shape = mp.mpf(df) / 2
    log_pvalue = mp.log(mp.gammainc(shape, max(0, statistic) / 2, mp.inf, regularized=True))
    return dict(statistic=statistic, degrees_of_freedom=df, log_pvalue=log_pvalue)


def validate_nested_design(full, reduced):
    if reduced.width >= full.width:
        raise ValueError("the reduced model must have fewer coefficients than the full model")
    gram = full.gram([mp.one] * len(full.rows))
    for column in reduced.columns:
        projection = mp.lu_solve(gram, full.transpose_multiply(column))
        scale = max(1, max(map(abs, column)))
        if any(abs(value - projected) > mp.sqrt(mp.eps) * scale
               for value, projected in zip(column, full.predict(projection))):
            raise ValueError("the reduced design is not nested in the full design")


def evaluate_case(case, intervals):
    gene = Gene.prepare(case["counts"], case["offsets"], case["design"], case.get("weights"))
    result = {}
    if "dispersion" in case:
        options = case["dispersion"]
        means, bounds = options["preliminary_means"], options["bounds"]
        cox = dict(cox_reid=options.get("cox_reid", True),
                   weight_threshold=options.get("weight_threshold", "0.01"))
        result["gene_wise"] = asdict(fit_dispersion(DispersionObjective(gene, means, **cox),
                                                  bounds, intervals))
        if "prior" in options:
            prior = options["prior"]
            posterior = DispersionObjective(gene, means, (prior["trend"], prior["variance"]), **cox)
            result["map"] = asdict(fit_dispersion(posterior, bounds, intervals))
    if "glm" in case:
        options = case["glm"]
        dispersion = options["dispersion"]
        floor = options.get("information_floor", "0")
        full = fit_glm(gene, dispersion, options.get("ridge"), floor)
        result["glm"] = asdict(full)
        if "contrast" in options:
            result["wald"] = wald(full, options["contrast"])
        if "reduced_design" in options:
            reduced_gene = Gene.prepare(gene.counts, gene.offsets, options["reduced_design"], gene.weights)
            validate_nested_design(gene.design, reduced_gene.design)
            reduced = fit_glm(reduced_gene, dispersion, options.get("reduced_ridge"), floor)
            result["reduced_glm"] = asdict(reduced)
            result["likelihood_ratio"] = likelihood_ratio(full, reduced)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="JSON file describing one gene and its fit inputs")
    parser.add_argument("--digits", type=int, default=80)
    parser.add_argument("--intervals", type=int, default=48)
    args = parser.parse_args()
    if args.digits < 60:
        parser.error("the oracle requires at least 60 decimal digits")
    with args.case.open() as handle, mp.workdps(args.digits):
        case = json.load(handle, parse_float=str)
        result = evaluate_case(case, args.intervals)
        print(json.dumps(result, indent=2, default=lambda value: mp.nstr(value, args.digits - 20)))


if __name__ == "__main__":
    main()
