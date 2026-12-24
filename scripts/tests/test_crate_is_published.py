import importlib.util
import io
import tarfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'release/crate_is_published.py'
spec = importlib.util.spec_from_file_location('crate_is_published', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def archive(files):
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode='w:gz') as package:
        for name, text in files.items():
            member = tarfile.TarInfo(f'demo-0.1.0/{name}')
            member.size = len(text)
            package.addfile(member, io.BytesIO(text.encode()))
    return buffer.getvalue()


class SourceComparison(unittest.TestCase):
    BASE = {'src/lib.rs': 'pub fn f() {}', 'Cargo.toml': 'x', 'Cargo.lock': 'a', '.cargo_vcs_info.json': '1'}

    def test_ignores_what_cargo_generates(self):
        other = {**self.BASE, 'Cargo.lock': 'b', '.cargo_vcs_info.json': '2'}
        self.assertEqual(module.sources(archive(self.BASE)), module.sources(archive(other)))

    def test_sees_changed_and_added_files(self):
        for change in ({'src/lib.rs': 'pub fn g() {}'}, {'src/new.rs': ''}):
            self.assertNotEqual(module.sources(archive(self.BASE)), module.sources(archive({**self.BASE, **change})))


if __name__ == '__main__':
    unittest.main()
