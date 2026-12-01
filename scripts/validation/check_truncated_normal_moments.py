#!/usr/bin/env python3
"""Replay Compatible and Converged moments and summarize oracle errors."""

import csv
import json
import os
import struct
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

from parity_metrics import summarize_numeric_errors

ROOT = Path(__file__).resolve().parents[2]


def decode(bits):
    return struct.unpack(">d", bytes.fromhex(bits.removeprefix("bits:")))[0]


def half_uniform_reference():
    dataset = ROOT / "crates/rsdeseq2/tests/data/uniform_posterior_r462.json"
    capture = json.loads(dataset.read_text())
    case = next(case for case in capture["cases"] if case["name"] == "halfuniform")
    row = next(
        row for row, (estimate, scale) in enumerate(zip(case["estimates"], case["standard_errors"]))
        if decode(estimate) == -40.0 and decode(scale) == 0.15
    )
    return case["posterior_mean"][row], case["posterior_sd"][row]


def main():
    output = subprocess.run(
        ["cargo", "test", "--locked", "-p", "rcompat-shrinkage", "--lib",
         "truncated_standard::tests", "--", "--nocapture", "--test-threads=1"],
        cwd=ROOT, check=True, stdout=subprocess.PIPE, text=True,
        env=dict(os.environ, RSDESEQ2_NUMERIC_PROFILE="portable",
                 RSDESEQ2_REPORT_TRUNCATED_NORMAL="1"),
    ).stdout
    moments, mixture = [], {"ashr": half_uniform_reference()}
    for line in output.splitlines():
        if "moment\t" in line:
            row = line.split("moment\t", 1)[1].split("\t")
            moments.append(("/".join(row[:4]), row[4:]))
        elif "halfuniform\t" in line:
            mode, mean, sd = line.split("halfuniform\t", 1)[1].split("\t")
            mixture[mode] = mean, sd
    mixture["oracle"] = tuple(
        value if index == 0 else str(Decimal(value).sqrt())
        for index, value in enumerate(next(row[:2] for key, row in moments
                                           if key == "-3.0/0.0/-40.0/0.15"))
    )
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    fields = [f"{stat}_{metric}" for metric in ("abs", "rel", "ulps")
              for stat in ("median", "p99", "max", "worst")]
    writer.writerow(["panel", "field", "candidate", "reference",
                     "n_finite", "n_missing_mismatch", *fields])

    def report(panel, field, candidate, reference, pairs):
        summary = summarize_numeric_errors(pairs)
        writer.writerow([panel, field, candidate, reference, summary["n_finite"],
                         summary["n_missing_mismatch"], *(summary[key] for key in fields)])

    for index, field in enumerate(("mean", "variance")):
        for offset, candidate in enumerate(("Compatible", "Converged"), start=1):
            report("intervals", field, candidate, "oracle",
                   ((key, row[2 * offset + index], row[index]) for key, row in moments))
    for index, field in enumerate(("mean", "sd")):
        for candidate, reference in (
            ("Compatible", "oracle"), ("Converged", "oracle"), ("ashr", "oracle"),
            ("Compatible", "ashr"), ("Converged", "ashr"),
        ):
            report("halfuniform", field, candidate, reference,
                   [("-40.0/0.15", mixture[candidate][index], mixture[reference][index])])


if __name__ == "__main__":
    main()
