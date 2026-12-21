#!/usr/bin/env python3
"""Fail when a packaged crate exceeds the size limit.

crates.io accepts at most 10 MB per crate; the gate keeps 2 MB of headroom.

Usage: check_package_size.py [--limit-mb 8] [CRATE ...]   (default: every published workspace crate)
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--limit-mb", type=float, default=8.0)
    parser.add_argument("crates", nargs="*")
    args = parser.parse_args()
    metadata = json.loads(subprocess.run(["cargo", "metadata", "--no-deps", "--format-version", "1"],
                                         cwd=ROOT, check=True, capture_output=True, text=True).stdout)
    packages = {p["name"]: p for p in metadata["packages"] if p.get("publish") != []}
    names = args.crates or sorted(packages)
    target = Path(metadata["target_directory"]) / "package"
    failed = False
    for name in names:
        version = packages[name]["version"]
        subprocess.run(["cargo", "package", "--locked", "--no-verify", "--allow-dirty", "-p", name],
                       cwd=ROOT, check=True, capture_output=True)
        size = (target / f"{name}-{version}.crate").stat().st_size / 1e6
        over = size > args.limit_mb
        failed |= over
        print(f"{'FAIL' if over else 'ok  '} {name} {version}: {size:.2f} MB (limit {args.limit_mb:g} MB)")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
