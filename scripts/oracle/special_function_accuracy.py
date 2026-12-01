#!/usr/bin/env python3
"""Generate rounded binary64 references for the Portable accuracy sweep."""

import argparse
import csv
import math
from pathlib import Path
import struct
import sys

from mpmath import mp

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.oracle.log_probabilities import student


MIN_SUBNORMAL = math.ulp(0.0)
MAX_FINITE = sys.float_info.max


def bits(value):
    return struct.pack(">d", value).hex()


def around(value):
    return (math.nextafter(value, -math.inf), value, math.nextafter(value, math.inf))


def positive_values(full):
    exponents = [-1074, -1050, -1022, -700, -537, -500, -100, -54, -26, 0,
                 20, 100, 300, 511, 512, 700, 1022, 1023]
    if full:
        exponents.extend(range(-1074, 1024, 7))
    for exponent in sorted(set(exponents)):
        for mantissa in (1.0, 1.53) if full else (1.0,):
            yield math.ldexp(mantissa, exponent)
    yield MAX_FINITE
    yield from (0.01, 0.1, 0.125, 0.5, 1.46, 1.5, 2.0, 4.0, 10.0, 32.0, 39.0)
    for boundary in (sys.float_info.min, 0.125, 0.5, 1.0, 2.0, 10.0, 32.0):
        yield from around(boundary)


def signed(values):
    for value in values:
        yield value
        yield -value


def normal_quantile(p):
    if p == 0:
        return -mp.inf
    if p == 1:
        return mp.inf
    if p > mp.mpf("0.5"):
        return -normal_quantile(1 - p)
    return -mp.sqrt(2) * mp.erfinv(1 - 2 * p)


def normal_log_upper(x):
    if x < -40:
        return mp.zero
    if x >= 100000:
        # Integrate the Gaussian tail by parts. Above this point the
        # alternating remainder is bounded by the first omitted term.
        square = x * x
        term = total = mp.one
        index = 1
        while abs(term) > mp.eps:
            term *= -(2 * index - 1) / square
            total += term
            index += 1
        return -square / 2 - mp.log(x) - mp.log(2 * mp.pi) / 2 + mp.log(total)
    tail = mp.erfc(abs(x) / mp.sqrt(2)) / 2
    return mp.log1p(-tail) if x < 0 else mp.log(tail)


def normal_upper(x):
    if x > 40:
        return mp.zero
    if x < -40:
        return mp.one
    return mp.erfc(x / mp.sqrt(2)) / 2


def ln_abs_gamma(x):
    return mp.re(mp.loggamma(x))


def gamma_tail(shape, argument, upper):
    if argument <= 0:
        return mp.one if upper else mp.zero
    bounds = (argument, mp.inf) if upper else (mp.zero, argument)
    return mp.gammainc(shape, *bounds, regularized=True)


def gamma_log_upper(shape, argument):
    if argument < shape:
        lower = gamma_tail(shape, argument, False)
        if lower < mp.mpf("0.5"):
            return mp.log1p(-lower)
    return mp.log(gamma_tail(shape, argument, True))


def inverse_from_log_bracket(center, above):
    left, right = center - 1, center + 1
    step = mp.one
    while above(mp.exp(left)):
        right, left = left, left - step
        step *= 2
    step = mp.one
    while not above(mp.exp(right)):
        left, right = right, right + step
        step *= 2
    for _ in range(120):
        middle = (left + right) / 2
        if above(mp.exp(middle)):
            right = middle
        else:
            left = middle
    return mp.exp((left + right) / 2)


def gamma_quantile(shape, probability, lower):
    if probability == 0:
        return mp.zero if lower else mp.inf
    if probability == 1:
        return mp.inf if lower else mp.zero
    upper = not lower
    target = probability
    if probability > mp.mpf("0.5"):
        upper = not upper
        target = 1 - target
    if upper:
        above = lambda x: gamma_tail(shape, x, True) <= target
    else:
        above = lambda x: gamma_tail(shape, x, False) >= target
    return inverse_from_log_bracket(mp.log(shape), above)


def f_quantile_99(numerator, denominator):
    a, b = numerator / 2, denominator / 2
    target = 1 - mp.mpf(0.99)

    def above(x):
        z = denominator / (denominator + numerator * x)
        if z <= b / (a + b):
            return mp.betainc(b, a, 0, z, regularized=True) <= target
        return mp.betainc(a, b, 0, 1 - z, regularized=True) >= 1 - target

    return inverse_from_log_bracket(mp.zero, above)


def reference(operation, x, y):
    first, second = mp.mpf(x), mp.mpf(y)
    normal_pdf = lambda argument: mp.exp(-argument * argument / 2) / mp.sqrt(2 * mp.pi)
    functions = {
        "ln": mp.ln,
        "exp": mp.exp,
        "log10": mp.log10,
        "log2": lambda z: mp.log(z, 2),
        "log1p": mp.log1p,
        "expm1": mp.expm1,
        "sin": mp.sin,
        "cos": mp.cos,
        "tan": mp.tan,
        "sinh": mp.sinh,
        "asinh": mp.asinh,
        "language_exp": lambda z: 1 + z if abs(z) <= mp.power(2, -26) else mp.exp(z),
        "language_log1p": lambda z: z if abs(z) <= mp.power(2, -52) else mp.log1p(z),
        "language_expm1": lambda z: z if abs(z) <= mp.power(2, -52) else mp.expm1(z),
        "expm1mx": lambda z: mp.expm1(z) - z,
        "log1pmx": lambda z: mp.log1p(z) - z,
        "gamma": mp.gamma,
        "ln_gamma": ln_abs_gamma,
        "digamma": mp.digamma,
        "digamma_positive": mp.digamma,
        "trigamma": lambda z: mp.polygamma(1, z),
        "normal_pdf": normal_pdf,
        "normal_upper": normal_upper,
        "normal_two_sided": lambda z: 2 * normal_upper(abs(z)),
        "normal_log_upper": normal_log_upper,
        "normal_quantile": normal_quantile,
        "normal_upper_quantile": lambda p: -normal_quantile(p),
        "log_half_gamma_ratio": lambda a: mp.loggamma(a + mp.mpf("0.5"))
        - mp.loggamma(a) - mp.log(a) / 2,
        "stirling_correction": lambda a: mp.loggamma(a)
        - ((a - mp.mpf("0.5")) * mp.log(a) - a + mp.log(2 * mp.pi) / 2),
    }
    if operation == "pow":
        return mp.power(first, second)
    if operation == "hypot":
        return mp.sqrt(first * first + second * second)
    if operation == "beta":
        return mp.beta(first, second)
    if operation == "ln_beta":
        return mp.log(mp.beta(first, second))
    if operation in ("gamma_lower", "gamma_upper", "gamma_log_upper"):
        if operation == "gamma_log_upper":
            return gamma_log_upper(first, second)
        return gamma_tail(first, second, operation == "gamma_upper")
    if operation in ("student_upper", "student_log_upper"):
        value = student(first, second)
        return mp.exp(value) if operation == "student_upper" else value
    if operation in ("large_chi_square_upper", "chi_square_lower", "chi_square_upper"):
        return gamma_tail(second / 2, first / 2, operation != "chi_square_lower")
    if operation in ("chi_square_quantile", "chi_square_upper_quantile"):
        return 2 * gamma_quantile(second / 2, first, operation == "chi_square_quantile")
    if operation == "gamma_rate2_quantile":
        return gamma_quantile(second, first, True) / 2
    if operation == "f_99_quantile":
        return f_quantile_99(first, second)
    return functions[operation](first)


def unary(operations, values, limit):
    for value in values:
        for operation in operations:
            yield operation, value, 0.0, limit


def cases(full):
    positive = sorted(set(positive_values(full)))
    both = list(signed(positive))
    yield from unary(("ln", "log10", "log2"), positive, 1)
    yield from unary(("exp", "expm1", "sinh", "asinh", "expm1mx", "language_exp",
                      "language_expm1"), both + [0.0, -0.0, 709.78, -745.13], 1)
    yield from unary(("log1p", "log1pmx", "language_log1p"),
                     [x for x in both if x > -1] + [0.0, -0.0, -1.0], 1)
    angles = both + list(signed(around(math.pi / 2) + around(math.pi)))
    yield from unary(("sin", "cos", "tan"), angles + [0.0, -0.0], 1)
    for index, value in enumerate(positive):
        yield "hypot", value, positive[-1 - index], 1
        yield "hypot", value, value, 1
        for exponent in (-1.5, -0.5, 0.5, 1.5, 2.0):
            yield "pow", value, exponent, 1

    poles = (-175.0, -170.0, -32.0, -12.0, -3.0, -2.0, -1.0, 0.0)
    negative = [math.nextafter(pole, direction)
                for pole in poles for direction in (-math.inf, math.inf)]
    neighbors = list(around(1.4616321449683623) + around(171.61447887182298))
    ordinary = [x for x in positive if x < 172] + neighbors
    yield from unary(("gamma", "ln_gamma", "digamma"), ordinary + negative, 2)
    yield from unary(("ln_gamma", "digamma", "digamma_positive", "trigamma"),
                     [x for x in positive if x >= 172], 2)
    yield from unary(("digamma_positive", "trigamma"), ordinary, 2)
    for first in (MIN_SUBNORMAL, 0.1, 0.5, 1.0, 2.0, 9.99, 10.0, 50.0, 172.0):
        for second in (0.1, 0.5, 2.0, 9.99, 10.0, 50.0, 172.0, 1e10, 1e100):
            for operation in ("beta", "ln_beta"):
                yield operation, first, second, 2

    normal_args = [0.0, *signed(positive), *signed((5.0, 8.0, 10.0, 20.0, 37.0,
                                                     38.0, 38.5, 38.6, 40.0))]
    yield from unary(("normal_pdf", "normal_upper", "normal_log_upper"), normal_args, 2)
    yield from unary(("normal_two_sided",), (x for x in normal_args if x >= 0), 2)
    probabilities = [0.0, 1.0, math.nextafter(1.0, 0.0), *around(0.5),
                     *around(0.075), *around(0.925)]
    probabilities.extend(x for x in positive if x < 1)
    yield from unary(("normal_quantile", "normal_upper_quantile"), probabilities, 2)
    yield from unary(("log_half_gamma_ratio",), (32.0, 64.0, 1024.0, 1e20, 1e100), 2)
    yield from unary(("stirling_correction",), (0.5, 1.0, 10.0, 32.0, 100.0, 1e50), 2)
    shapes = (0.01, 0.1, 0.5, 1.0, 2.0, 9.99, 10.0, 19.99, 20.0, 20.01, 50.0, 1000.0)
    if full:
        shapes += (MIN_SUBNORMAL, 0.25, 1e-200, 1e-8, 32.0, 64.0, 1e4)
    for shape in shapes:
        arguments = (0.0, MIN_SUBNORMAL, 1e-10, 0.01, shape * 0.99, shape, shape * 1.01, shape + 1.0,
                     2 * shape, 500.0, 2000.0)
        for argument in arguments:
            for name in ("gamma_lower", "gamma_upper", "gamma_log_upper"):
                yield name, shape, argument, 2
    for df in (0.1, 0.5, 1.0, 2.0, 30.0, 64.0, 100.0, 1000.0):
        for q in (0.0, *signed((MIN_SUBNORMAL, 1e-10, 0.1, 1.0, 10.0, 40.0, 1e100))):
            yield "student_upper", q, df, 2
            yield "student_log_upper", q, df, 2
        for statistic in (MIN_SUBNORMAL, 0.1, df * 0.99, df, df * 1.01, 2 * df):
            yield "chi_square_lower", statistic, df, 2
            yield "chi_square_upper", statistic, df, 2
            if df >= 64:
                yield "large_chi_square_upper", statistic, df, 2
    for df in (0.5, 2.0, 64.0, 1000.0):
        for probability in (1e-300, 0.01, 0.5, 0.99, math.nextafter(1.0, 0.0)):
            for name in ("chi_square_quantile", "chi_square_upper_quantile", "gamma_rate2_quantile"):
                yield name, probability, df, 2
    for first, second in ((1.0, 1.0), (1.0, 16.0), (2.0, 32.0), (32.0, 2.0),
                          (3.0, 8.0), (64.0, 64.0), (2.0, 400001.0), (400001.0, 2.0)):
        yield "f_99_quantile", first, second, 2


def rounded_reference(operation, first, second):
    estimates = []
    for precision in (400, 440):
        with mp.workdps(precision):
            value = reference(operation, first, second)
            estimates.append(bits(float(value)))
    if estimates[0] != estimates[1]:
        raise ArithmeticError(f"unstable binary64 rounding in {operation}({first}, {second})")
    return estimates[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("operation", "first_bits", "second_bits", "expected_bits", "limit_ulps"))
        unique = set()
        for operation, first, second, limit in cases(args.full):
            key = operation, bits(first), bits(second)
            if key not in unique:
                writer.writerow((*key, rounded_reference(operation, first, second), limit))
                unique.add(key)


if __name__ == "__main__":
    main()
