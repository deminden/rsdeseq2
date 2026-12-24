#!/usr/bin/env python3
"""Tell whether crates.io already has a crate version with these sources.

  crate_is_published.py CRATE VERSION

Exit status 0: published with the files of target/package/CRATE-VERSION.crate.
Exit status 1: not published. Exit status 2: published but yanked or with other
files, so the crate needs a new version.

Cargo records the commit and the resolved dependencies in every archive. They
change without a change to the crate, so they are not compared.
"""
import io
import json
import sys
import tarfile
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GENERATED = {'.cargo_vcs_info.json', 'Cargo.lock'}


def sources(archive):
    """The files of a .crate archive, without those Cargo generates."""
    files = {}
    with tarfile.open(fileobj=io.BytesIO(archive)) as package:
        for member in package:
            name = member.name.partition('/')[2]
            if member.isfile() and name not in GENERATED:
                files[name] = package.extractfile(member).read()
    return files


def request(url):
    headers = {'User-Agent': 'rsdeseq2 rcompat release verification'}
    with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=20) as response:
        return response.read()


def main(crate, version):
    api = f'https://crates.io/api/v1/crates/{crate}/{version}'
    try:
        registered = json.loads(request(api))['version']
    except urllib.error.HTTPError as error:
        if error.code != 404:
            raise
        print(f'{crate} {version} is not published')
        return 1
    ours = sources((ROOT / 'target/package' / f'{crate}-{version}.crate').read_bytes())
    if registered['yanked'] or sources(request(f'{api}/download')) != ours:
        print(f'{crate} {version} is yanked or was published with other files', file=sys.stderr)
        return 2
    print(f'{crate} {version} is already published')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main(*sys.argv[1:]))
    except Exception as error:
        print(error, file=sys.stderr)
        sys.exit(2)
