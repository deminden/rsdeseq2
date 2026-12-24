#!/usr/bin/env python3
"""Write or check crates/rcompat-collate/src/decomposition/data.rs.

The table holds the canonical and compatibility decompositions and the
combining classes of Unicode 17, as reported by the unicode-normalization
0.1.25 crate (MIT OR Apache-2.0). R's collation was observed with the same
characters assigned, so the table stays at this version.

The script builds a small program outside the workspace that depends on that
crate, so the workspace itself does not. With --check it also compares the
crate's own functions with unicode-normalization for every code point and for
random strings.
"""

import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MODULE = ROOT / "crates/rcompat-collate/src/decomposition.rs"
DATA = ROOT / "crates/rcompat-collate/src/decomposition/data.rs"

MANIFEST = """[package]
name = "decompositions"
version = "0.0.0"
edition = "2024"
[dependencies]
unicode-normalization = "=0.1.25"
[workspace]
"""

DUMP = """use unicode_normalization::char::{canonical_combining_class, decompose_canonical, decompose_compatible};
fn main() {
    for c in (0..=0x10_FFFF).filter_map(char::from_u32) {
        if ('\\u{AC00}'..='\\u{D7A3}').contains(&c) { continue; }
        let mut nfd = Vec::new();
        decompose_canonical(c, |x| nfd.push(u32::from(x).to_string()));
        let mut nfkd = Vec::new();
        decompose_compatible(c, |x| nfkd.push(u32::from(x).to_string()));
        let class = canonical_combining_class(c);
        let own = u32::from(c).to_string();
        if class != 0 || nfd != [own.clone()] || nfkd != [own.clone()] {
            println!("{own}\\t{class}\\t{}\\t{}", nfd.join(" "), nfkd.join(" "));
        }
    }
}
"""

COMPARE = """mod decomposition;
use decomposition as own;
use unicode_normalization::{UnicodeNormalization, char as reference};
fn main() {
    let all: Vec<char> = (0..=0x10_FFFF).filter_map(char::from_u32).collect();
    let mut special = Vec::new();
    for &c in &all {
        let (mut a, mut b) = (Vec::new(), Vec::new());
        own::canonical(c, |x| a.push(x));
        reference::decompose_canonical(c, |x| b.push(x));
        assert_eq!(a, b, "canonical {c:?}");
        let changed = b != [c];
        let (mut a, mut b) = (Vec::new(), Vec::new());
        own::compatible(c, |x| a.push(x));
        reference::decompose_compatible(c, |x| b.push(x));
        assert_eq!(a, b, "compatible {c:?}");
        let class = reference::canonical_combining_class(c);
        assert_eq!(own::combining_class(c), class, "class {c:?}");
        if changed || class != 0 { special.push(c); }
    }
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = |n: usize| {
        state ^= state << 13; state ^= state >> 7; state ^= state << 17;
        (state % n as u64) as usize
    };
    for _ in 0..3_000_000 {
        let text: String = (0..1 + next(9))
            .map(|_| if next(4) == 0 { all[next(all.len())] } else { special[next(special.len())] })
            .collect();
        let mut mine: Vec<char> = Vec::new();
        for c in text.chars() { own::canonical(c, |x| mine.push(x)); }
        own::canonical_order(&mut mine);
        assert!(text.nfd().eq(mine.iter().copied()), "{text:?}");
    }
    println!("{} code points and 3000000 strings agree", all.len());
}
"""


COLLATION_INPUT = """use unicode_normalization::UnicodeNormalization;
fn hex(text: &str) -> String {
    text.chars().map(|c| format!("{:04X}", u32::from(c))).collect::<Vec<_>>().join(" ")
}
fn main() {
    for c in (1..=0x10_FFFF).filter_map(char::from_u32) {
        let text = c.to_string();
        let (nfd, nfkd): (String, String) = (text.nfd().collect(), text.nfkd().collect());
        let lower: String = c.to_lowercase().collect();
        let flags = format!("{}{}", if c.is_lowercase() { "l" } else { "" }, if c.is_uppercase() { "u" } else { "" });
        if nfd == text && nfkd == text && lower == text && flags.is_empty() { continue; }
        println!("{}\t{}\t{}\t{}\t{flags}", hex(&text), hex(&nfd), hex(&nfkd), hex(&lower));
    }
}
"""


def run(source: str) -> str:
    with tempfile.TemporaryDirectory() as directory:
        project = Path(directory)
        (project / "src").mkdir()
        (project / "Cargo.toml").write_text(MANIFEST)
        (project / "src/main.rs").write_text(source)
        shutil.copy(MODULE, project / "src")
        shutil.copytree(DATA.parent, project / "src/decomposition")
        return subprocess.run(
            ["cargo", "run", "--quiet", "--release"],
            cwd=project, check=True, capture_output=True, text=True,
        ).stdout


def array(name: str, doc: str, kind: str, items: list[str], per_line: int) -> str:
    lines = [f"/// {doc}", f"pub(super) static {name}: [{kind}; {len(items)}] = ["]
    for i in range(0, len(items), per_line):
        lines.append("    " + ", ".join(items[i : i + per_line]) + ",")
    return "\n".join([*lines, "];"])


def build() -> str:
    classes: list[list[int]] = []
    canonical: list[tuple[int, list[int]]] = []
    compatible: list[tuple[int, list[int]]] = []
    for line in run(DUMP).splitlines():
        code, cls, nfd, nfkd = line.split("\t")
        code, cls = int(code), int(cls)
        nfd, nfkd = ([int(x) for x in field.split()] for field in (nfd, nfkd))
        if cls:
            if classes and classes[-1][0] + classes[-1][1] == code and classes[-1][2] == cls:
                classes[-1][1] += 1
            else:
                classes.append([code, 1, cls])
        if nfd != [code]:
            canonical.append((code, nfd))
        if nfkd != nfd:
            compatible.append((code, nfkd))
    pool: list[int] = []
    seen: dict[tuple[int, ...], int] = {}

    def entries(rows: list[tuple[int, list[int]]]) -> list[str]:
        out = []
        for code, parts in rows:
            key = tuple(parts)
            if key not in seen:
                seen[key] = len(pool)
                pool.extend(parts)
            assert len(parts) < 32 and seen[key] < 1 << 16
            out.append(f"(0x{code << 5 | len(parts):07X}, {seen[key]})")
        return out

    canonical_rows, compatible_rows = entries(canonical), entries(compatible)
    runs = []
    for first, length, cls in classes:
        assert length < 1 << 8
        runs.append(f"(0x{first:05X}, {length}, {cls})")
    chars = [f"'\\u{{{c:X}}}'" for c in pool]
    text = "\n".join([
        "// @generated by scripts/provenance/build_decomposition_table.py from",
        "// unicode-normalization 0.1.25 (Unicode 17). Do not edit.",
        "",
        "//! Decompositions and combining classes, without the Hangul syllables.",
        "",
        array("CLASSES", "Runs of one nonzero combining class: first code point, length, class.",
              "(u32, u8, u8)", runs, 5),
        "",
        array("CANONICAL", "Full canonical decompositions: `code point << 5 | length` and the place in `POOL`.",
              "(u32, u16)", canonical_rows, 5),
        "",
        array("COMPATIBLE", "Full compatibility decompositions where they differ from the canonical ones.",
              "(u32, u16)", compatible_rows, 5),
        "",
        array("POOL", "Characters of the decompositions.", "char", chars, 8),
        "",
    ])
    return subprocess.run(
        ["rustfmt", "--edition", "2024"], input=text, check=True, capture_output=True, text=True,
    ).stdout


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--collation-input", type=Path, metavar="FILE",
                        help="write decompositions.tsv for build_collation_table.py: code point, "
                        "NFD, NFKD, lowercase and case flags (l, u) as Rust's char reports them")
    options = parser.parse_args()
    if options.collation_input:
        options.collation_input.write_text(run(COLLATION_INPUT), encoding="utf-8")
    elif options.check:
        assert build() == DATA.read_text(), f"{DATA} is out of date"
        print(run(COMPARE).strip())
    else:
        DATA.parent.mkdir(exist_ok=True)
        MODULE.touch()
        DATA.write_text(build())


if __name__ == "__main__":
    main()
