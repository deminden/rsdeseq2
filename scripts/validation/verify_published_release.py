#!/usr/bin/env python3
"""Check a published release the way a new user would meet it.

Run after the crates, the GitHub release and docs.rs are live. Each check
prints PASS or FAIL with a reason; the exit status is non-zero if any check
fails. Checks that need a tool that is missing (R, gh) report SKIP.

  verify_published_release.py --version 0.9.0 [--checks install defaults ...]

Checks:
  install    cargo install rsdeseq2 --version V --locked into an empty root;
             `rsdeseq2 --version` prints V
  defaults   the installed binary at its defaults on gtex_end_to_end has the
             same missing values and significant genes as the DESeq2 table, and
             every field within 1e-4 (the fixture test's loosest tolerance)
  examples   the Rust examples of both READMEs, in a new project depending on
             the crates.io release, give the CLI's table bit for bit (Portable)
  archives   every release archive matches SHA256SUMS; the one for this host runs
  rsource    the released R source package installs into an empty library and
             the README R example gives the CLI's table
  packages   cargo package --list for every crate holds no instruction files and
             each archive is under the size gate (run from the tagged checkout)
  docsrs     docs.rs built every crate, with rsdeseq2::cli and rsdeseq2::shrinkage
  workflows  every workflow run on the tagged commit concluded successfully
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.validation.compare_default_agreement import PANEL, COLUMNS, CUTOFFS, number, read_table, significant  # noqa: E402

REPOSITORY = 'deminden/rsdeseq2'
CRATES = ('rcompat-numeric', 'rcompat-formula', 'rcompat-shrinkage', 'rsdeseq2')
TARGETS = ('linux-x86_64', 'linux-aarch64', 'macos-x86_64', 'macos-aarch64', 'windows-x86_64')
TOLERANCE = 1e-4
PORTABLE = dict(os.environ, RSDESEQ2_NUMERIC_PROFILE='portable', RAYON_NUM_THREADS='1')
FENCE = re.compile(r'^```(rust|r)([^\n`]*)\n(.*?)^```\s*$', re.MULTILINE | re.DOTALL)


class Skip(Exception):
    pass


def run(command, **kwargs):
    return subprocess.run(command, check=True, text=True, capture_output=True, **kwargs)


def fetch(url, destination=None):
    request = urllib.request.Request(url, headers={'User-Agent': 'rsdeseq2 release verification'})
    with urllib.request.urlopen(request, timeout=120) as response:
        data = response.read()
    if destination is not None:
        Path(destination).write_bytes(data)
    return data


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def release_url(tag, name):
    return f'https://github.com/{REPOSITORY}/releases/download/{tag}/{name}'


def checksums(tag):
    sums = {}
    for line in fetch(release_url(tag, 'SHA256SUMS')).decode().splitlines():
        digest, name = line.split(maxsplit=1)
        sums[name.lstrip('*')] = digest
    return sums


def example_inputs(directory):
    """counts.tsv plus samples.tsv/design.tsv for the README examples, from the panel's design."""
    shutil.copy(PANEL/'counts.tsv', directory/'counts.tsv')
    with (PANEL/'design_matrix.tsv').open() as handle:
        rows = list(csv.reader(handle, delimiter='\t'))
    header, body = rows[0], rows[1:]
    if len(header) != 3:
        raise ValueError('expected a sample column, an intercept and one indicator')
    with (directory/'samples.tsv').open('w') as handle:
        handle.write('sample\tcondition\n')
        for sample, _, indicator in body:
            handle.write(f"{sample}\t{'treated' if float(indicator) == 1 else 'control'}\n")
    with (directory/'design.tsv').open('w') as handle:
        handle.write('sample\tIntercept\ttreated\n')
        for sample, intercept, indicator in body:
            handle.write(f'{sample}\t{intercept}\t{indicator}\n')
    return directory/'design.tsv'


def cli_table(binary, directory):
    design = example_inputs(directory)
    output = directory/'cli.tsv'
    run([str(binary), 'wald', '--counts', str(directory/'counts.tsv'), '--design', str(design),
         '--output', str(output)], env=PORTABLE)
    return read_table(output)


def same_values(got, expected, label, relative=0.0):
    if got.keys() != expected.keys():
        raise AssertionError(f'{label}: different genes')
    for gene, row in expected.items():
        for column in COLUMNS:
            if column in row and column in got[gene] and number(row[column]) != number(got[gene][column]):
                a, b = number(row[column]), number(got[gene][column])
                if abs(a - b) <= relative * abs(a):
                    continue
                if not (a != a and b != b):
                    raise AssertionError(f'{label}: {gene} {column} {got[gene][column]} != {row[column]}')


def check_install(args, state):
    root = Path(state['work'])/'install'
    run(['cargo', 'install', 'rsdeseq2', '--version', args.version, '--locked', '--root', str(root)])
    binary = root/'bin'/('rsdeseq2.exe' if os.name == 'nt' else 'rsdeseq2')
    printed = run([str(binary), '--version']).stdout.strip()
    if printed != f'rsdeseq2 {args.version}':
        raise AssertionError(f'--version printed {printed!r}')
    state['binary'] = binary
    return printed


def installed_binary(args, state):
    if 'binary' not in state:
        if args.binary:
            state['binary'] = args.binary
        else:
            check_install(args, state)
    return state['binary']


def check_defaults(args, state):
    binary = installed_binary(args, state)
    with tempfile.TemporaryDirectory() as temp:
        output = Path(temp)/'results.tsv'
        run([str(binary), 'wald', '--counts', str(PANEL/'counts.tsv'), '--design',
             str(PANEL/'design_matrix.tsv'), '--output', str(output)])
        got, reference = read_table(output), read_table(PANEL/'reference_results.tsv')
    largest = 0.0
    for gene, row in reference.items():
        for column in COLUMNS:
            a, b = number(got[gene][column]), number(row[column])
            if (a == a) != (b == b):
                raise AssertionError(f'{gene} {column}: missing in one table only')
            if a == a:
                largest = max(largest, abs(a - b))
    if largest > TOLERANCE:
        raise AssertionError(f'largest difference {largest:.3g} exceeds {TOLERANCE}')
    for cutoff in CUTOFFS:
        if significant(got, float(cutoff)) != significant(reference, float(cutoff)):
            raise AssertionError(f'significant genes differ at padj < {cutoff}')
    return f'largest difference {largest:.3g}'


def readme_blocks(path, language):
    return [body for found, info, body in FENCE.findall(path.read_text())
            if found == language and 'ignore' not in info.split(',')]


def check_examples(args, state):
    binary = installed_binary(args, state)
    blocks = readme_blocks(ROOT/'README.md', 'rust') + readme_blocks(ROOT/'crates/rsdeseq2/README.md', 'rust')
    if not blocks:
        raise AssertionError('no Rust examples found')
    work = Path(state['work'])/'examples'
    work.mkdir()
    expected = cli_table(binary, work)
    run(['cargo', 'new', '--quiet', '--bin', 'readme-example'], cwd=work)
    project = work/'readme-example'
    run(['cargo', 'add', '--quiet', f'rsdeseq2@={args.version}'], cwd=project)
    for index, body in enumerate(blocks, 1):
        (project/'src/main.rs').write_text(body)
        run(['cargo', 'build', '--quiet', '--release'], cwd=project)
        for name in ('counts.tsv', 'samples.tsv', 'design.tsv'):
            shutil.copy(work/name, project/name)
        run([str(project/'target/release/readme-example')], cwd=project, env=PORTABLE)
        same_values(read_table(project/'differential_expression.tsv'), expected, f'example {index}')
    return f'{len(blocks)} examples'


def check_archives(args, state):
    tag = f'v{args.version}'
    sums = checksums(tag)
    host = {('Darwin', 'arm64'): 'macos-aarch64', ('Darwin', 'x86_64'): 'macos-x86_64',
            ('Linux', 'x86_64'): 'linux-x86_64', ('Linux', 'aarch64'): 'linux-aarch64',
            ('Windows', 'AMD64'): 'windows-x86_64'}.get((platform.system(), platform.machine()))
    work = Path(state['work'])/'archives'
    work.mkdir()
    for target in TARGETS:
        name = f'rsdeseq2-{args.version}-{target}' + ('.zip' if target.startswith('windows') else '.tar.gz')
        if name not in sums:
            raise AssertionError(f'{name} missing from SHA256SUMS')
        path = work/name
        fetch(release_url(tag, name), path)
        if sha256(path) != sums[name]:
            raise AssertionError(f'{name}: checksum differs')
        if target == host:
            if name.endswith('.zip'):
                zipfile.ZipFile(path).extractall(work)
            else:
                with tarfile.open(path) as archive:
                    archive.extractall(work)
            unpacked = work/name.removesuffix('.zip').removesuffix('.tar.gz')
            binary = next(path for path in unpacked.glob('rsdeseq2*') if path.is_file())
            printed = run([str(binary), '--version']).stdout.strip()
            if printed != f'rsdeseq2 {args.version}':
                raise AssertionError(f'{name}: --version printed {printed!r}')
    return f'{len(TARGETS)} archives match; host archive {host or "none"} runs'


def check_rsource(args, state):
    rscript = args.rscript or shutil.which('Rscript')
    if not rscript:
        raise Skip('Rscript not found')
    binary = installed_binary(args, state)
    tag = f'v{args.version}'
    name = f'rsdeseq2_{args.version}.tar.gz'
    work = Path(state['work'])/'rsource'
    work.mkdir()
    fetch(release_url(tag, name), work/name)
    if sha256(work/name) != checksums(tag).get(name):
        raise AssertionError(f'{name}: checksum differs')
    library = work/'library'
    library.mkdir()
    r_bin = Path(rscript).with_name('R')
    run([str(r_bin), 'CMD', 'INSTALL', '-l', str(library), str(work/name)])
    expected = cli_table(binary, work)
    # The analysis example, not the install command above it.
    block = [b for b in readme_blocks(ROOT/'README.md', 'r') if 'differential_expression.tsv' in b]
    if not block:
        raise AssertionError('no R example in the README')
    (work/'example.R').write_text(f'.libPaths(c({json.dumps(str(library))}, .libPaths()))\n' + block[0])
    run([rscript, '--vanilla', str(work/'example.R')], cwd=work, env=PORTABLE)
    # write.table prints 15 significant digits.
    same_values(read_table(work/'differential_expression.tsv'), expected, 'R example', relative=1e-14)
    return 'installed and matched the CLI'


def check_packages(args, state):
    run([sys.executable, str(ROOT/'scripts/validation/check_instruction_files.py'), '--package'], cwd=ROOT)
    out = run([sys.executable, str(ROOT/'scripts/validation/check_package_size.py'), '--limit-mb', '8'], cwd=ROOT)
    return out.stdout.strip().splitlines()[-1] if out.stdout.strip() else 'within the gate'


def check_docsrs(args, state):
    versions = dict.fromkeys(CRATES[:3], args.rcompat_version or args.version)
    versions['rsdeseq2'] = args.version
    for crate, version in versions.items():
        status = json.loads(fetch(f'https://docs.rs/crate/{crate}/{version}/status.json'))
        if not status.get('doc_status'):
            raise AssertionError(f'docs.rs has no build of {crate} {version}')
    for module in ('cli', 'shrinkage'):
        fetch(f'https://docs.rs/rsdeseq2/{args.version}/rsdeseq2/{module}/index.html')
    return 'all crates built; cli and shrinkage present'


def check_workflows(args, state):
    if not shutil.which('gh'):
        raise Skip('gh not found')
    tag = f'v{args.version}'
    commit = run(['gh', 'api', f'repos/{REPOSITORY}/commits/{tag}', '--jq', '.sha']).stdout.strip()
    runs = json.loads(run(['gh', 'run', 'list', '--repo', REPOSITORY, '--commit', commit,
                           '--json', 'name,conclusion,status', '--limit', '100']).stdout)
    if not runs:
        raise AssertionError(f'no workflow runs on {commit}')
    # A cancelled duplicate does not matter when the same workflow passed on this commit.
    passed = {r['name'] for r in runs if r['conclusion'] == 'success'}
    failed = [r['name'] for r in runs if r['status'] != 'completed' or r['conclusion'] not in ('success', 'skipped')
              and not (r['conclusion'] == 'cancelled' and r['name'] in passed)]
    if failed:
        raise AssertionError('not green: ' + ', '.join(sorted(set(failed))))
    return f'{len(runs)} runs green on {commit[:12]}'


CHECKS = dict(install=check_install, defaults=check_defaults, examples=check_examples, archives=check_archives,
              rsource=check_rsource, packages=check_packages, docsrs=check_docsrs, workflows=check_workflows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', required=True, help='rsdeseq2 version, without the leading v')
    parser.add_argument('--rcompat-version', help='version of the rcompat crates, if different')
    parser.add_argument('--checks', nargs='+', choices=sorted(CHECKS), default=list(CHECKS))
    parser.add_argument('--binary', type=Path, help='use this rsdeseq2 instead of installing one')
    parser.add_argument('--rscript', help='Rscript for the R source check')
    args = parser.parse_args()
    failures = 0
    with tempfile.TemporaryDirectory(prefix='rsdeseq2-verify-') as work:
        state = dict(work=work)
        for name in args.checks:
            try:
                detail = CHECKS[name](args, state)
                print(f'PASS {name}: {detail}', flush=True)
            except Skip as reason:
                print(f'SKIP {name}: {reason}', flush=True)
            except (AssertionError, subprocess.CalledProcessError, OSError, ValueError, KeyError) as error:
                failures += 1
                detail = error.stderr.strip()[-400:] if isinstance(error, subprocess.CalledProcessError) and error.stderr else error
                print(f'FAIL {name}: {detail}', flush=True)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
