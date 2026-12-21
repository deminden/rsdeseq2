"""Tests for the instruction-file check."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))

from check_instruction_files import flagged  # noqa: E402


class InstructionFileTests(unittest.TestCase):
    def test_flags_known_names_anywhere(self):
        for path in ("AGENTS.md", "crates/x/CLAUDE.md", "GEMINI.md", ".cursorrules",
                     ".github/copilot-instructions.md", "docs/agents.md"):
            self.assertTrue(flagged(path), path)

    def test_flags_files_under_tool_directories(self):
        for path in (".claude/settings.json", ".cursor/rules/x.mdc", "sub/.codex/config.toml"):
            self.assertTrue(flagged(path), path)

    def test_keeps_ordinary_files(self):
        for path in ("README.md", "docs/development.md", "CONTRIBUTING.md", "scripts/agents.py"):
            self.assertFalse(flagged(path), path)


if __name__ == "__main__":
    unittest.main()
