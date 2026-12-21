#!/usr/bin/env python3
"""Install the pinned Bioconductor macOS binary of a reference package.

The macOS arm64 references are generated with Bioconductor's binary build
of DESeq2, not a source build: the two differ in the last bits on
knife-edge genes. The binary links against CRAN's R.framework; this script
verifies its hash, unpacks it into the reference library, points its
library references at the active conda R and signs it ad hoc.

Usage: install_reference_binary.py --library DIR [--package DESeq2]
       [--environment config/r-reference/r-reference-environment-2026-12-21.json]
Run after install_r_reference.py, in the conda environment named in the
environment JSON, so CONDA_PREFIX points at that R.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FRAMEWORK = "/Library/Frameworks/R.framework/Versions/4.6/Resources/lib/"
RELINK = {
    "libRlapack.dylib": "lib/liblapack.dylib",
    "libRblas.dylib": "lib/libblas.dylib",
    "libgfortran.5.dylib": "lib/libgfortran.5.dylib",
    "libquadmath.0.dylib": "lib/libquadmath.0.dylib",
    "libR.dylib": "lib/R/lib/libR.dylib",
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--package", default="DESeq2")
    parser.add_argument("--environment", type=Path,
                        default=ROOT / "config/r-reference/r-reference-environment-2026-12-21.json")
    args = parser.parse_args()
    if platform.system() != "Darwin" or platform.machine() != "arm64":
        raise SystemExit("the reference binary applies to macOS arm64 only")
    prefix = os.environ.get("CONDA_PREFIX")
    if not prefix:
        raise SystemExit("activate the reference conda environment first")
    pinned = json.loads(args.environment.read_text())["reference_binaries"][args.package]
    with tempfile.TemporaryDirectory() as directory:
        archive = Path(directory) / "package.tgz"
        subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error", "--max-time", "300",
                        "--output", str(archive), pinned["url"]], check=True)
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        if digest != pinned["sha256"]:
            raise SystemExit(f"{args.package} binary hash {digest} does not match the lock")
        target = args.library / args.package
        if target.exists():
            shutil.rmtree(target)
        args.library.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archive) as bundle:
            # The data filter rejects links and paths outside the library (Python 3.12+).
            extra = {"filter": "data"} if hasattr(tarfile, "data_filter") else {}
            bundle.extractall(args.library, **extra)
    shared = args.library / args.package / "libs" / f"{args.package}.so"
    changes = []
    for name, relative in RELINK.items():
        changes += ["-change", FRAMEWORK + name, str(Path(prefix) / relative)]
    subprocess.run(["install_name_tool", *changes, str(shared)], check=True)
    subprocess.run(["codesign", "--force", "--sign", "-", str(shared)], check=True)
    print(f"installed {args.package} binary into {args.library}")


if __name__ == "__main__":
    main()
