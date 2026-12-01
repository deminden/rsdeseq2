#!/usr/bin/env python3
"""Write independent truncated Gaussian moments at the exact binary64 inputs."""

import csv
import math
import sys

import mpmath as mp


def oracle(a, b, location, scale):
    a, b, location, scale = map(mp.mpf, (a, b, location, scale))
    if a == b:
        return a, mp.mpf(0)
    if a + b == 2 * location and mp.isfinite(b - a):
        mean = location
    else:
        mean = None
    alpha, beta = (a - location) / scale, (b - location) / scale
    root_two = mp.sqrt(2)
    density = lambda z: mp.exp(-z * z / 2) / mp.sqrt(2 * mp.pi)
    upper = lambda z: mp.erfc(z / root_two) / 2
    if alpha >= 0:
        mass = upper(alpha) - upper(beta)
    elif beta <= 0:
        mass = upper(-beta) - upper(-alpha)
    else:
        mass = 1 - upper(beta) - upper(-alpha)
    first = (density(alpha) - density(beta)) / mass
    boundary = lambda z: z * density(z) if mp.isfinite(z) else mp.mpf(0)
    second = 1 + (boundary(alpha) - boundary(beta)) / mass
    if mean is None:
        mean = location + scale * first
    return mean, scale**2 * (second - first**2)


def cases():
    yield -3.0, 0.0, -40.0, 0.15
    yield 2.0, 100.0, -40.0, 0.15
    yield -math.inf, math.inf, 1.25, 0.3
    yield 2.0, 2.0, -4.0, 0.2
    for location, scale in [(0.0, 1.0), (0.25, 0.125), (12.0, 4.0)]:
        for distance in [0.0, 0.125, 0.99, 1.0, 1.01, 4.0, 8.0, 16.0, 32.0, 250.0, 32768.0]:
            for width in [2.0**-27, 2.0**-20, 0.002, 0.25, 1.0, 8.0, math.inf]:
                low = location + scale * distance
                high = location + scale * (distance + width)
                yield low, high, location, scale
                yield -high, -low, -location, scale
        for left, right in [(0.5, 0.5), (1.0, 2.0), (1.0, math.inf), (2**-31, 2**-29),
                            (8, 8.125), (20, 19), (12.5, 12.75)]:
            yield location - scale * left, location + scale * right, location, scale


if __name__ == "__main__":
    mp.mp.dps = 100
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["lower", "upper", "estimate", "standard_error", "mean", "variance"])
    for a, b, location, scale in cases():
        mean, variance = oracle(a, b, location, scale)
        writer.writerow([a, b, location, scale, mp.nstr(mean, 26), mp.nstr(variance, 26)])
