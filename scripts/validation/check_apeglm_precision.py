#!/usr/bin/env python3
"""Compare matched-prior posterior modes with the R and 100-digit references."""

import argparse
import csv
import os
import subprocess
from decimal import Decimal
from pathlib import Path

from parity_metrics import summarize_numeric_errors

ROOT = Path(__file__).resolve().parents[2]
TEST = "apeglm_prefit_sensitivity::converged_negative_binomial_posteriors_match_the_independent_oracle"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    output = subprocess.run(
        ["cargo", "test", "--locked", "-p", "rsdeseq2", "--test", "integration",
         TEST, "--", "--nocapture", "--test-threads=1"],
        cwd=ROOT, check=True, stdout=subprocess.PIPE, text=True,
        env=dict(os.environ, RSDESEQ2_NUMERIC_PROFILE="portable",
                 RSDESEQ2_REPORT_APEGLM_PRECISION="1"),
    ).stdout
    rows = [line.split("apeglm\t", 1)[1].split("\t") for line in output.splitlines()
            if "apeglm\t" in line]
    if not rows:
        raise ValueError("the posterior replay emitted no observations")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "precision_apeglm.tsv").open("w", newline="") as stream:
        report(csv.writer(stream, delimiter="\t", lineterminator="\n"), rows)
    with (args.output_dir / "precision_apeglm_mode_changes.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["case", "gene", "coefficient", "Compatible", "Converged",
                         "apeglm", "oracle", "absolute_change"])
        for case, _, gene, coefficient, oracle, _, compatible, converged, r_mode, *_ in rows:
            shift = abs(Decimal(converged) - Decimal(compatible))
            if shift > Decimal("1e-6"):
                writer.writerow([case, gene, coefficient, compatible, converged, r_mode, oracle, shift])


def report(writer, rows):
    fields = [f"{stat}_{metric}" for metric in ("abs", "rel", "ulps")
              for stat in ("median", "p99", "max", "worst")]
    writer.writerow(["field", "candidate", "reference",
                     "n_finite", "n_missing_mismatch", *fields])
    for field, selected, columns in (
        ("mode_nonzero", [r for r in rows if Decimal(r[4])], (4, 6, 7, 8)),
        ("mode_zero", [r for r in rows if not Decimal(r[4])], (4, 6, 7, 8)),
        ("sd", rows, (5, 9, 10, 11)),
    ):
        index = dict(zip(("oracle", "Compatible", "Converged", "apeglm"), columns))
        for candidate, reference in (
            ("Compatible", "oracle"), ("Converged", "oracle"), ("apeglm", "oracle"),
            ("Compatible", "apeglm"), ("Converged", "apeglm"),
        ):
            pairs = [
                ("/".join((r[0], r[2], r[3])), r[index[candidate]], r[index[reference]])
                for r in selected if not (r[index[candidate]] == r[index[reference]] == "NA")
            ]
            summary = summarize_numeric_errors(pairs)
            writer.writerow([field, candidate, reference, summary["n_finite"],
                             summary["n_missing_mismatch"], *(summary[key] for key in fields)])


if __name__ == "__main__":
    main()
