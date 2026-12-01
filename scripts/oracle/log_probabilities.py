#!/usr/bin/env python3
"""Generate arbitrary-precision log-tail references from distribution integrals."""

import argparse
import csv
import math
from pathlib import Path

from mpmath import mp


def normal(q):
    tail = mp.erfc(abs(q) / mp.sqrt(2)) / 2
    return mp.log1p(-tail) if q < 0 else mp.log(tail)


def student(q, df, two_sided=False):
    if not q:
        return mp.zero if two_sided else -mp.log(2)
    ratio = q * q / df
    if ratio < mp.mpf("0.1"):
        lower = mp.betainc(mp.mpf("0.5"), df / 2, 0, ratio / (1 + ratio), regularized=True)
        if two_sided:
            return mp.log1p(-lower)
        return -mp.log(2) + mp.log1p(lower if q < 0 else -lower)
    tail = mp.betainc(df / 2, mp.mpf("0.5"), 0, 1 / (1 + ratio), regularized=True) / 2
    if two_sided:
        return mp.log(2 * tail)
    return mp.log1p(-tail) if q < 0 else mp.log(tail)


def upper_gamma(shape, x):
    if x < shape:
        lower = mp.gammainc(shape, 0, x, regularized=True)
        if lower < mp.mpf("0.5"):
            return mp.log1p(-lower)
    return mp.log(mp.gammainc(shape, x, mp.inf, regularized=True))


def cases():
    for q in (0, 1e-10, .01, .5, 1, 5, 8, 10, 20, 35, 38, 40, 100, 200, 214):
        for value in (q, -q) if q else (q,):
            yield "normal", value, 0, normal(mp.mpf(value))
    for df in (.25, 1, 2, 5, 20, 31.7, 63.999999, 64, 65, 100, 1000, 10000):
        for q in (0, 1e-10, .03, .5, 1, 5, 15, 35, 40, 100, 200, 350, 1e10, 1e100, 1e250):
            for value in (q, -q) if q else (q,):
                result = student(mp.mpf(value), mp.mpf(df))
                if result and -24000 < result < -mp.mpf("1e-300"):
                    yield "student", value, df, result
    for shape in (.01, .5, 1, 2, 10, 19.999, 20, 20.001, 50, 100, 1000, 10000):
        for x in sorted({0, 1e-12, .001, .5, 1, shape * .75, shape * .99, shape,
                         shape * 1.01, shape + 1, shape * 1.5, 2 * shape,
                         500, 1000, 10000, 22000, 23000}):
            result = upper_gamma(mp.mpf(shape), mp.mpf(x))
            if -24000 < result and (not x or result < -mp.mpf("1e-300")):
                yield "gamma", x, shape, result
    q_values = (0, 1e-300, 1e-200, 1e-100, 1e-20, 1e-12, 1e-8, .01, .125,
                math.nextafter(.125, math.inf), .5, .67448975,
                math.nextafter(.67448975, math.inf), 1, 5, 38, 40, 100, 214)
    for q in q_values:
        z = mp.mpf(q) / mp.sqrt(2)
        result = mp.log1p(-mp.erf(z)) if q <= 0.5 else mp.log(mp.erfc(z))
        yield "normal_two_sided", q, 0, result
    for df in (.25, 1, 2, 10, 63.999999, 64, 65, 100, 1000, 10000):
        for q in q_values:
            yield "student_two_sided", q, df, student(mp.mpf(q), mp.mpf(df), two_sided=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with mp.workdps(110), args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["distribution", "argument", "shape", "log_probability"])
        for distribution, argument, shape, result in cases():
            writer.writerow([distribution, argument, shape, mp.nstr(result, 70)])


if __name__ == "__main__":
    main()
