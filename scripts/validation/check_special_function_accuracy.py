#!/usr/bin/env python3
"""Audit Portable ULP errors, with explicit per-input exceptions."""

import argparse
import csv
import math
from pathlib import Path
import struct
import sys


KEY_FIELDS = ("operation", "first_bits", "second_bits")
SIGN = 1 << 63


def decode(bits):
    return struct.unpack(">d", bytes.fromhex(bits))[0]


def ordered_bits(bits):
    value = int(bits, 16)
    if value & SIGN:
        return -(value & (SIGN - 1))
    return value


def ulp_distance(expected, actual):
    wanted, got = decode(expected), decode(actual)
    if math.isnan(wanted):
        return 0 if math.isnan(got) else None
    if not math.isfinite(wanted) or not math.isfinite(got):
        return 0 if wanted == got else None
    return abs(ordered_bits(expected) - ordered_bits(actual))


def key_for(row):
    return tuple(row[name] for name in KEY_FIELDS)


def load_exceptions(path):
    if path is None:
        return {}
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    exceptions = {key_for(row): row for row in rows}
    if len(exceptions) != len(rows) or any(not row["reason"].strip() for row in rows):
        raise ValueError("exceptions must have unique inputs and a reason")
    return exceptions


def accept_exception(row, distance, exception):
    if exception is None:
        return False
    if distance is None:
        return row["actual_bits"] == exception["observed_bits"]
    maximum = ulp_distance(row["expected_bits"], exception["observed_bits"])
    return maximum is not None and distance <= maximum


def audit(rows, exceptions, output):
    problems = []
    seen = set()
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow((*KEY_FIELDS, "expected_bits", "actual_bits", "limit_ulps",
                     "observed_ulps", "status"))
    for row in rows:
        key = key_for(row)
        if key in seen:
            raise ValueError(f"duplicate input {key}")
        seen.add(key)
        limit = int(row["limit_ulps"])
        distance = ulp_distance(row["expected_bits"], row["actual_bits"])
        if distance is not None and distance <= limit:
            status = "within_limit"
        elif accept_exception(row, distance, exceptions.get(key)):
            status = "documented_exception"
        else:
            status = "failure"
            problems.append(key)
        writer.writerow((*key, row["expected_bits"], row["actual_bits"], limit,
                         "category" if distance is None else distance, status))
    if not seen:
        raise ValueError("accuracy check has no rows")
    unused = exceptions.keys() - seen
    if unused:
        raise ValueError(f"{len(unused)} exceptions have no matching sweep input")
    return len(seen), len(problems)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--exceptions", type=Path)
    args = parser.parse_args()
    exceptions = load_exceptions(args.exceptions)
    with args.results.open(newline="") as handle, args.report.open("w", newline="") as report:
        audited, problems = audit(csv.DictReader(handle, delimiter="\t"), exceptions, report)
    print(f"{audited} Portable accuracy checks, {problems} unexplained failures", file=sys.stderr)
    return int(problems != 0)


if __name__ == "__main__":
    raise SystemExit(main())
