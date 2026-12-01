#!/usr/bin/env python3
"""Compute fixed-prior NB/Cauchy posterior modes for the R reference panel."""

import csv
import json
import struct
import sys
from collections import Counter
from pathlib import Path

import mpmath as mp


ROOT = Path(__file__).resolve().parents[2] / "crates/rsdeseq2/tests/data"
CAPTURES = ("cauchy_posterior_r462.json", "gtex_apeglm_prefit_r462.json")


def binary64(text):
    if text in ("NA", "NaN"):
        return None
    if text.startswith("bits:"):
        return mp.mpf(struct.unpack(">d", bytes.fromhex(text[5:]))[0])
    return mp.mpf(float(text))


def matrix(data):
    return list(zip(*(iter_column(data, col) for col in range(data["columns"]))))


def iter_column(data, j):
    n = data["rows"]
    return map(binary64, data["values"][j * n:(j + 1) * n])


def posterior(counts, design, weights, offsets, dispersion, nuisance, scale, nuisance_sd):
    size = 1 / dispersion
    log_size = mp.log(size)
    p = len(design[0])

    def evaluate(beta, need_hessian):
        losses, gradient = [], [mp.mpf(0) for _ in range(p)]
        hessian = mp.matrix(p, p) if need_hessian else None
        for j, b in enumerate(beta):
            if j in nuisance:
                curvature = 1 / nuisance_sd**2
                losses.append(b * b * curvature / 2)
                gradient[j] = b * curvature
            else:
                denom = scale**2 + b * b
                losses.append(mp.log1p((b / scale)**2))
                gradient[j] = 2 * b / denom
                curvature = 2 * (scale**2 - b * b) / denom**2
            if need_hessian:
                hessian[j, j] = curvature
        for y, row, weight, offset in zip(counts, design, weights, offsets):
            delta = mp.fdot(row, beta) + offset - log_size
            e = mp.exp(delta)
            prob = e / (1 + e)
            loss = size * mp.log1p(e) + y * mp.log1p(1 / e)
            losses.append(weight * loss)
            score = weight * ((size + y) * prob - y)
            for j, x in enumerate(row):
                gradient[j] += x * score
                if need_hessian:
                    curvature = weight * (size + y) * prob * (1 - prob)
                    for k, z in enumerate(row):
                        hessian[j, k] += x * z * curvature
        return mp.fsum(losses), gradient, hessian

    return evaluate


def fit(evaluate, seeds):
    best = None
    objective = lambda *b: evaluate(b, False)[1]
    hessian = lambda *b: evaluate(b, True)[2]
    for seed in seeds:
        try:
            beta = mp.findroot(objective, seed, J=hessian, tol=mp.mpf("1e-82"), maxsteps=35)
            value, _, h = evaluate(beta, True)
            mp.cholesky(h)
        except (ValueError, ZeroDivisionError, OverflowError):
            continue
        if best is None or value < best[0]:
            best = value, beta, h
    if best is None:
        raise ValueError(f"no stationary maximum for seeds {seeds}")
    _, beta, curvature = best
    covariance = curvature**-1
    return [(b, mp.sqrt(covariance[j, j])) for j, b in enumerate(beta)]


def symmetric_columns(counts, design, weights, offsets):
    observed = Counter((y, w, o, row) for y, row, w, o in zip(counts, design, weights, offsets) if w)
    for j in range(len(design[0])):
        reflected = Counter({
            (y, w, o, row[:j] + (-row[j],) + row[j + 1:]): repetitions
            for (y, w, o, row), repetitions in observed.items()
        })
        if observed == reflected:
            yield j


def cases():
    for filename in CAPTURES:
        for case in json.loads((ROOT / filename).read_text())["cases"]:
            if case.get("mle"):
                # The matched posterior compares the optimizer at a fixed prior.
                continue
            n = case["design"]["rows"]
            g = case["counts"]["rows"]
            p = case["design"]["columns"]
            design = matrix(case["design"])
            counts = matrix(case["counts"])
            if case.get("offsets"):
                offsets = matrix(case["offsets"])
            elif case.get("size_factors"):
                offsets = [list(map(lambda x: mp.log(binary64(x)), case["size_factors"]))] * g
            else:
                offsets = [[mp.mpf(0)] * n] * g
            weights = matrix(case["weights"]) if case.get("weights") else [[mp.mpf(1)] * n] * g
            for i, count in enumerate(counts):
                start = [binary64(case["mode"][i + j * g]) for j in range(p)]
                if not any(count) or any(b is None for b in start):
                    continue
                evaluate = posterior(
                    count, design, weights[i], offsets[i], binary64(case["dispersions"][i]),
                    case["nuisance"], binary64(case["scale"]), binary64(case["nuisance_scale"]),
                )
                seeds = [start, [0] * p, [b if j in case["nuisance"] else -b
                                          for j, b in enumerate(start)]]
                modes = fit(evaluate, seeds)
                for j in symmetric_columns(count, design, weights[i], offsets[i]):
                    modes[j] = mp.mpf(0), modes[j][1]
                yield case["name"], i, case.get("genes", list(range(g)))[i], modes


if __name__ == "__main__":
    mp.mp.dps = 100
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["case", "row", "gene", "coefficient", "mode", "sd"])
    for name, row, gene, results in cases():
        for j, (mode, sd) in enumerate(results):
            writer.writerow([name, row, gene, j, mp.nstr(mode, 28), mp.nstr(sd, 28)])
