#!/usr/bin/env python3
"""Gate the compact Portable Wald workflow with repeated paired wall timings."""

import argparse
import json
import os
from pathlib import Path
import statistics
import sys
import tempfile

from paired_gtex_rust_timing import ROOT, run_measured

FIXTURE = ROOT / "crates/rsdeseq2/tests/data/gtex_v8_real_wald"
MAX_MEDIAN_RATIO = 1.10


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-binary", type=Path, required=True)
    parser.add_argument("--candidate-binary", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=7)
    args = parser.parse_args()
    if args.repeats < 3 or args.repeats % 2 == 0:
        parser.error("use an odd number of at least three pairs")
    binaries = {"baseline": args.baseline_binary.resolve(), "candidate": args.candidate_binary.resolve()}
    env = dict(os.environ, RSDESEQ2_NUMERIC_PROFILE="portable", RAYON_NUM_THREADS="1")
    pairs = []
    with tempfile.TemporaryDirectory(prefix="rsdeseq2-timing-") as work:
        directory = Path(work)
        for pair in range(args.repeats):
            order = tuple(binaries)
            if pair % 2:
                order = order[::-1]
            record = {"order": order}
            for name in order:
                output = directory / f"{name}-{pair}.tsv"
                command = [
                    str(binaries[name]), "wald", "--counts", str(FIXTURE / "compact/counts.tsv"),
                    "--design", str(FIXTURE / "design_matrix.tsv"), "--output", str(output),
                    "--disable-cooks-cutoff", "--min-replicates-for-replace", "inf", "--disable-independent-filtering",
                ]
                log = directory / f"{name}-{pair}.log"
                try:
                    elapsed, rss = run_measured(command, env, log)
                except SystemExit:
                    print(log.read_text(), file=sys.stderr)
                    raise
                if not output.is_file():
                    raise SystemExit(f"{name} produced no result table")
                record[name] = {"elapsed_s": elapsed, "peak_rss_bytes": rss}
            record["ratio"] = record["candidate"]["elapsed_s"] / record["baseline"]["elapsed_s"]
            pairs.append(record)

    ratio = statistics.median(pair["ratio"] for pair in pairs)
    print(json.dumps({"pairs": pairs, "median_ratio": ratio, "limit": MAX_MEDIAN_RATIO}, indent=2))
    if ratio > MAX_MEDIAN_RATIO:
        raise SystemExit(f"compact Wald throughput regression: median time ratio {ratio:.3f}")


if __name__ == "__main__":
    main()
