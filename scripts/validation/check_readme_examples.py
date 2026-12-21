#!/usr/bin/env python3
"""Build every Rust example in the root README against the workspace crate.

Each ```rust block becomes a binary in a temporary project that depends on
crates/rsdeseq2 by path, and the project is built. Blocks fenced as
```rust,ignore are skipped.

Usage: check_readme_examples.py [--readme README.md] [--keep DIR]
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FENCE = re.compile(r"^```rust([^\n`]*)\n(.*?)^```\s*$", re.MULTILINE | re.DOTALL)


def examples(text: str) -> list[str]:
    return [body for info, body in FENCE.findall(text) if "ignore" not in info.split(",")]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--readme", type=Path, default=ROOT / "README.md")
    parser.add_argument("--keep", type=Path, help="build in this directory and keep it")
    args = parser.parse_args()
    blocks = examples(args.readme.read_text())
    if not blocks:
        print(f"no Rust examples in {args.readme}", file=sys.stderr)
        return 1
    work = args.keep or Path(tempfile.mkdtemp(prefix="rsdeseq2-readme-"))
    try:
        (work / "src/bin").mkdir(parents=True, exist_ok=True)
        (work / "Cargo.toml").write_text(
            '[package]\nname = "readme-examples"\nversion = "0.0.0"\nedition = "2024"\npublish = false\n\n'
            f'[dependencies]\nrsdeseq2 = {{ path = "{(ROOT / "crates/rsdeseq2").as_posix()}" }}\n\n'
            "[workspace]\n")
        shutil.copyfile(ROOT / "Cargo.lock", work / "Cargo.lock")
        for index, body in enumerate(blocks, 1):
            (work / f"src/bin/example{index}.rs").write_text(body)
        env = dict(os.environ)
        env.setdefault("CARGO_TARGET_DIR", str(ROOT / "target/readme-examples"))
        status = subprocess.run(["cargo", "build", "--quiet", "--bins"], cwd=work, env=env).returncode
        if status == 0:
            print(f"{len(blocks)} README Rust example(s) build against the workspace crate")
        return status
    finally:
        if not args.keep:
            shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
