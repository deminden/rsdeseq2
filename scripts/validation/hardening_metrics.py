#!/usr/bin/env python3
"""Measure repository structure for the development checks.

All counts are static and dependency-free, so they are reproducible from any
checkout. They are trend indicators, not proofs: the parser strips comments,
string literals and `#[cfg(test)]` items with a brace matcher rather than a
full Rust parser.

Metrics:
  production_unwrap / _expect / _unreachable  `.unwrap()`, `.expect(` and
      `unreachable!` in crate sources outside comments, strings and
      `#[cfg(test)]` items.
  include_sites        `include!(` invocations in crate sources.
  pub_fn               `pub fn` declarations (any `pub(...)` restriction excluded).
  builder_fit_methods  `pub fn fit*` methods in `core/implementation`.
  leaf_methods         `fn leaf_*` declarations in `core/implementation`.
  longest_function_lines / functions_over_200_lines
      Source lines from each production signature through its closing brace.
  mutual_module_pairs  unordered top-level module pairs that reference each
      other through `crate::` paths or `use super::`-free imports.
  integration_test_binaries  Rust files directly under `tests/`.
  platform_cfg_sites   `all(target_os = "linux", target_arch = "x86_64")` in
      `cfg`, `cfg!` and `not(...)` forms.
  clone_share          share of production lines inside a repeated window of
      CLONE_WINDOW consecutive normalized non-trivial lines. The 0.8.0
      measure uses eight lines and a minimum of 70 tokens.
  r_entry_points / r_unwrapped_entry_points  `extern "C" fn rsdeseq2_r_*`
      definitions in the R bridge, and those whose body does not call
      `run_backend` or `guard_value`.
  r_unsafe_uses        `unsafe` tokens in the R bridge sources.
"""
from __future__ import annotations

import argparse
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRATE = ROOT / 'crates/rsdeseq2'
BRIDGE = ROOT / 'r-pkg/rsdeseq2/src/rust/src'
CLONE_WINDOW = 10
PLATFORM_CFG = re.compile(r'all\(\s*target_os\s*=\s*"linux"\s*,\s*target_arch\s*=\s*"x86_64"\s*\)')
CRATE_REF = re.compile(r'\bcrate::([a-z_][a-z0-9_]*)')
PUBLIC_FUNCTION = re.compile(r'\bpub\s+(?:const\s+)?(?:unsafe\s+)?fn\s+(\w+)')
FUNCTION = re.compile(
    r'(?m)^[ \t]*(?:(?:pub(?:\([^)]*\))?|const|async|unsafe|extern "")\s+)*fn\s+(\w+)\b'
)


def integration_test_binaries() -> int:
    """Explicit [[test]] targets when autotests is off, else top-level test files."""
    manifest = (CRATE / 'Cargo.toml').read_text()
    if re.search(r'^autotests\s*=\s*false', manifest, re.M):
        return len(re.findall(r'^\[\[test\]\]', manifest, re.M))
    return len(list((CRATE / 'tests').glob('*.rs')))


def strip_comments_and_strings(text: str) -> str:
    """Blank out comments, string and char literals, keeping line structure."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if text.startswith('//', i):
            j = text.find('\n', i)
            j = n if j < 0 else j
            i = j
        elif text.startswith('/*', i):
            depth, j = 1, i + 2
            while j < n and depth:
                if text.startswith('/*', j):
                    depth, j = depth + 1, j + 2
                elif text.startswith('*/', j):
                    depth, j = depth - 1, j + 2
                else:
                    j += 1
            out.append('\n' * text.count('\n', i, j))
            i = j
        elif c == 'r' and re.match(r'r#*"', text[i:i + 10]) and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == '_')):
            hashes = len(re.match(r'r(#*)"', text[i:]).group(1))
            end = text.find('"' + '#' * hashes, i + 2 + hashes)
            end = n if end < 0 else end + 1 + hashes
            out.append('""' + '\n' * text.count('\n', i, end))
            i = end
        elif c == '"':
            j = i + 1
            while j < n and text[j] != '"':
                j += 2 if text[j] == '\\' else 1
            out.append('""' + '\n' * text.count('\n', i, j))
            i = j + 1
        elif c == "'" and re.match(r"'(\\.|[^\\'])'", text[i:i + 4]):
            m = re.match(r"'(\\.|[^\\'])'", text[i:i + 4])
            out.append("' '")
            i += len(m.group(0))
        else:
            out.append(c)
            i += 1
    return ''.join(out)


def strip_line_comments(text: str) -> str:
    """Drop `//` comment lines (sufficient for attribute/`cfg!` counting)."""
    return '\n'.join(l for l in text.splitlines() if not l.lstrip().startswith('//'))


def strip_cfg_test(text: str) -> str:
    """Remove items annotated `#[cfg(test)]` (modules, functions, impls)."""
    result = []
    i = 0
    marker = re.compile(r'#\[cfg\(test\)\]')
    while True:
        m = marker.search(text, i)
        if not m:
            result.append(text[i:])
            break
        result.append(text[i:m.start()])
        j = m.end()
        brace = text.find('{', j)
        semi = text.find(';', j)
        if brace < 0 or (0 <= semi < brace):
            i = semi + 1 if semi >= 0 else len(text)
            continue
        depth, k = 1, brace + 1
        while k < len(text) and depth:
            depth += {'{': 1, '}': -1}.get(text[k], 0)
            k += 1
        result.append('\n' * text.count('\n', m.start(), k))
        i = k
    return ''.join(result)


def production_sources() -> dict[Path, str]:
    sources = {}
    paths = sorted(path for crate in sorted(CRATE.parent.iterdir()) for path in (crate / 'src').rglob('*.rs'))
    for path in paths:
        text = strip_cfg_test(strip_comments_and_strings(path.read_text()))
        if path.name == 'tests.rs' or '/tests/' in path.as_posix():
            text = ''
        sources[path] = text
    return sources


def crate_prefix(path: Path) -> str:
    """'' for `rsdeseq2`, `<suffix>::` for a sibling crate such as `rcompat-numeric`."""
    crate = path.relative_to(CRATE.parent).parts[0]
    return '' if crate == CRATE.name else crate.removeprefix(CRATE.name + '-') + '::'


def top_module(path: Path) -> str:
    crate = CRATE.parent / path.relative_to(CRATE.parent).parts[0]
    name = path.relative_to(crate / 'src').parts[0]
    return crate_prefix(path) + (name[:-3] if name.endswith('.rs') else name)


def mutual_pairs(sources: dict[Path, str]) -> list[tuple[str, str]]:
    modules = {top_module(p) for p in sources}
    modules = {m for m in modules if m.rsplit('::', 1)[-1] not in ('lib', 'main')}
    edges = defaultdict(set)
    for path, text in sources.items():
        source = top_module(path)
        for name in CRATE_REF.findall(text):
            target = crate_prefix(path) + name
            if target in modules and target != source:
                edges[source].add(target)
    pairs = {tuple(sorted((a, b))) for a in edges for b in edges[a] if a in edges.get(b, set())}
    return sorted(pairs)


def cloned_lines(sources: dict[Path, str], window: int, min_tokens: int = 0):
    lines = []
    for path, text in sources.items():
        for number, line in enumerate(text.splitlines()):
            norm = re.sub(r'\s+', ' ', line).strip()
            if len(norm) > 3 and norm not in ('}', '};', '{', ')', '),', '});', ']', '],'):
                lines.append((path, number, norm))
    windows = defaultdict(list)
    for start in range(len(lines) - window + 1):
        chunk = lines[start:start + window]
        if len({p for p, _, _ in chunk}) != 1:
            continue
        key = tuple(n for _, _, n in chunk)
        if min_tokens and sum(len(re.findall(r'\w+|[^\s\w]', line)) for line in key) < min_tokens:
            continue
        windows[key].append(start)
    cloned = set()
    for starts in windows.values():
        if len(starts) > 1:
            for s in starts:
                cloned.update(range(s, s + window))
    return lines, cloned


def clone_share(sources: dict[Path, str]) -> float:
    lines, cloned = cloned_lines(sources, CLONE_WINDOW)
    return len(cloned) / len(lines) if lines else 0.0


def function_line_counts(source: str):
    for function in FUNCTION.finditer(source):
        nesting = 0
        start = None
        for token in re.finditer(r'[()\[\]{};]', source[function.end():]):
            if token[0] in ('(', '['):
                nesting += 1
            elif token[0] in (')', ']'):
                nesting -= 1
            elif nesting == 0:
                if token[0] == '{':
                    start = function.end() + token.start()
                break
        if start is None:
            continue
        depth = 1
        for brace in re.finditer(r'[{}]', source[start + 1:]):
            depth += 1 if brace[0] == '{' else -1
            if depth == 0:
                yield 1 + source.count('\n', function.start(), start + 1 + brace.start())
                break


def bridge_metrics() -> dict[str, int]:
    # String literals are blanked, so the ABI string appears as `""`.
    entry = re.compile(r'extern\s+""\s+fn\s+(rsdeseq2_r_[a-z0-9_]+)\s*\(')
    entries, unwrapped, unsafe = 0, 0, 0
    for path in sorted(BRIDGE.rglob('*.rs')):
        text = strip_comments_and_strings(path.read_text())
        unsafe += len(re.findall(r'\bunsafe\b', text))
        for m in entry.finditer(text):
            entries += 1
            brace = text.find('{', m.end())
            depth, k = 1, brace + 1
            while k < len(text) and depth:
                depth += {'{': 1, '}': -1}.get(text[k], 0)
                k += 1
            if 'run_backend' not in text[brace:k] and 'guard_value' not in text[brace:k]:
                unwrapped += 1
    return dict(r_entry_points=entries, r_unwrapped_entry_points=unwrapped, r_unsafe_uses=unsafe)


def collect() -> dict:
    sources = production_sources()
    raw = {p: p.read_text() for p in sorted((CRATE / 'src').rglob('*.rs'))}
    all_code = '\n'.join(sources.values())
    stripped_all = {p: strip_comments_and_strings(t) for p, t in raw.items()}
    builder_dir = CRATE / 'src/core/implementation'
    metrics = dict(
        production_unwrap=len(re.findall(r'\.unwrap\(\)', all_code)),
        production_expect=len(re.findall(r'\.expect\(', all_code)),
        production_unreachable=len(re.findall(r'\bunreachable!', all_code)),
        include_sites=sum(len(re.findall(r'\binclude!\s*\(', t)) for t in stripped_all.values()),
        pub_fn=sum(len(PUBLIC_FUNCTION.findall(t)) for t in sources.values()),
        pub_fn_over_60=sum(len(name) > 60 for t in sources.values() for name in PUBLIC_FUNCTION.findall(t)),
        builder_fit_methods=sum(len(re.findall(r'\bpub\s+fn\s+fit(?!_type\b)[a-z0-9_]*\s*[<(]', t))
                                for p, t in sources.items() if builder_dir in p.parents),
        leaf_methods=sum(name.startswith('leaf_')
                         for p, t in sources.items() if builder_dir in p.parents
                         for name in FUNCTION.findall(t)),
        integration_test_binaries=integration_test_binaries(),
        platform_cfg_sites=sum(len(PLATFORM_CFG.findall(strip_line_comments(t))) for t in raw.values()),
        production_lines=sum(len([l for l in t.splitlines() if l.strip()]) for t in sources.values()),
    )
    metrics['production_panics'] = (metrics['production_unwrap'] + metrics['production_expect']
                                    + metrics['production_unreachable'])
    pairs = mutual_pairs(sources)
    metrics['mutual_module_pairs'] = len(pairs)
    metrics['mutual_module_pair_list'] = [f'{a}<->{b}' for a, b in pairs]
    metrics['clone_share_percent'] = round(100 * clone_share(sources), 2)
    lines, cloned = cloned_lines(sources, 8, 70)
    metrics['clone_share_8_lines_70_tokens_percent'] = round(100 * len(cloned) / max(1, len(lines)), 2)
    lengths = [length for source in sources.values() for length in function_line_counts(source)]
    metrics['longest_function_lines'] = max(lengths, default=0)
    metrics['functions_over_200_lines'] = sum(length > 200 for length in lengths)
    metrics.update(bridge_metrics())
    return metrics


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    output = parser.add_mutually_exclusive_group()
    output.add_argument('--json', action='store_true', help='print JSON instead of a table')
    output.add_argument('--public-api', action='store_true', help='list production pub fn declarations')
    output.add_argument('--clone-inventory', action='store_true', help='list exact clone counts at 8 lines and 70 tokens')
    args = parser.parse_args()
    if args.public_api:
        print('source\tline\tfunction')
        for path, source in production_sources().items():
            for match in PUBLIC_FUNCTION.finditer(source):
                line = source.count('\n', 0, match.start()) + 1
                print(f'{path.relative_to(ROOT)}\t{line}\t{match[1]}')
        return 0
    if args.clone_inventory:
        lines, cloned = cloned_lines(production_sources(), 8, 70)
        counts = Counter(lines[i][0] for i in cloned)
        print('source\tcloned_lines')
        for path, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
            print(f'{path.relative_to(ROOT)}\t{count}')
        print(f'total\t{len(cloned)}')
        print(f'production_lines_measured\t{len(lines)}')
        return 0
    metrics = collect()
    if args.json:
        print(json.dumps(metrics, indent=2))
    else:
        for key, value in metrics.items():
            if isinstance(value, list):
                value = ', '.join(value)
            print(f'{key}\t{value}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
