#!/usr/bin/env python3
"""Generate binary64 reference cases for integer-offset gamma differences."""

import argparse
import math
import random
import struct
from pathlib import Path

from mpmath import mp


def bits(value):
    return struct.pack(">d", float(value)).hex()


def inputs():
    shapes = {10 ** (index / 4) for index in range(-32, 49)}
    for boundary in (1.0, 2.0, 8.0, 15.0, 16.0, 17.0, 32.0):
        shapes.update((math.nextafter(boundary, 0), boundary, math.nextafter(boundary, math.inf)))
    counts = (0, 1, 2, 3, 5, 12, 16, 24, 31, 32, 33, 34, 48, 63, 64, 65,
              255, 1024, 10_000, 1_000_000, 1_000_000_000)
    pairs = {(shape, count) for shape in shapes for count in counts}
    for count in range(2, 13):
        root = float(mp.findroot(lambda x: mp.rf(x, count) - 1, (0, 1),
                                 solver="bisect", maxsteps=400))
        for offset in range(-8, 9):
            root_bits, = struct.unpack(">Q", struct.pack(">d", root))
            shape, = struct.unpack(">d", struct.pack(">Q", root_bits + offset))
            if shape >= 1e-8:
                pairs.add((shape, count))
    rng = random.Random(20261201)
    for _ in range(2048):
        shape = 10 ** rng.uniform(-8, 12)
        count = int(10 ** rng.uniform(0, 9))
        pairs.add((shape, count))
    return sorted(pairs)


def evaluate(shape, count):
    with mp.workdps(96):
        a = mp.mpf(shape)
        b = a + count
        return (
            mp.loggamma(b) - mp.loggamma(a),
            mp.digamma(b) - mp.digamma(a),
            mp.polygamma(1, b) - mp.polygamma(1, a),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with mp.workdps(96), args.output.open("x") as output:
        output.write("shape_bits\tcount\tlog_gamma_bits\tdigamma_bits\ttrigamma_bits\n")
        for shape, count in inputs():
            references = "\t".join(bits(value) for value in evaluate(shape, count))
            output.write(f"{bits(shape)}\t{count}\t{references}\n")


if __name__ == "__main__":
    main()
