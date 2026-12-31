#!/usr/bin/env python3
"""Tests for the support-module check (`check_support_module.py`).

No NCBI counterpart: the checker reads the layout of LOSAT's own tests.
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

CHECKER = Path(__file__).with_name("check_support_module.py")
OLD = 'fn run() { std::process::Command::new(env!("CARGO_BIN_EXE_losat")); }\n'
NEW = "fn run() { crate::support::losat(); }\n"
LIST_HEAD = "# comment\n"


def tree(files: dict[str, str], exceptions: list[str]) -> tempfile.TemporaryDirectory:
    """A repository root with LOSAT/tests/<name> files, one suite that declares them all, and the list."""
    tmp = tempfile.TemporaryDirectory()
    tests = Path(tmp.name, "LOSAT", "tests")
    (tests / "suites").mkdir(parents=True)
    suite = "".join(f'#[path = "../{name}"]\nmod {Path(name).stem};\n' for name in files)
    (tests / "suites" / "blastn.rs").write_text(suite, encoding="utf-8")
    for name, text in files.items():
        (tests / name).parent.mkdir(parents=True, exist_ok=True)
        (tests / name).write_text(text, encoding="utf-8")
    (tests / "support_module_exceptions.txt").write_text(
        LIST_HEAD + "".join(f"LOSAT/tests/{name}\n" for name in exceptions), encoding="utf-8")
    return tmp


def run(root: str, *options: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run([sys.executable, "-I", str(CHECKER), "--root", root, *options],
                          capture_output=True, text=True, check=False)


class SupportModuleTests(unittest.TestCase):
    def test_listed_old_file_and_new_file_are_ok(self) -> None:
        with tree({"a.rs": OLD, "b.rs": NEW}, ["a.rs"]) as root:
            result = run(root)
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_unlisted_old_way_fails_and_names_the_file(self) -> None:
        for text in (OLD, "mod temp_support;\n", "mod reach_support;\n", "mod run_local_support;\n"):
            with tree({"a.rs": text}, []) as root:
                result = run(root)
                self.assertEqual(result.returncode, 1)
                self.assertIn("LOSAT/tests/a.rs", result.stderr)
                self.assertIn("crate::support", result.stderr)

    def test_comments_and_owners_are_not_offenders(self) -> None:
        files = {"a.rs": '// env!("CARGO_BIN_EXE_losat") and mod temp_support;\n' + NEW,
                 "run_local_blastn.rs": "mod run_local_support;\n" + OLD,
                 "support/mod.rs": OLD, "temp_support/mod.rs": OLD}
        with tree(files, []) as root:
            self.assertEqual(run(root).returncode, 0)

    def test_stale_rows_fail_with_the_command_and_fix_removes_only_them(self) -> None:
        files = {"converted.rs": NEW, "old.rs": OLD, "zz.rs": OLD}
        with tree(files, ["zz.rs", "converted.rs", "gone.rs", "old.rs"]) as root:
            result = run(root)
            self.assertEqual(result.returncode, 1)
            self.assertIn("stale row LOSAT/tests/converted.rs", result.stderr)
            self.assertIn("stale row LOSAT/tests/gone.rs", result.stderr)
            self.assertIn("check_support_module.py --fix", result.stderr)
            self.assertEqual(run(root, "--fix").returncode, 0)
            text = Path(root, "LOSAT/tests/support_module_exceptions.txt").read_text(encoding="utf-8")
            self.assertEqual(text, LIST_HEAD + "LOSAT/tests/old.rs\nLOSAT/tests/zz.rs\n")
            self.assertEqual(run(root).returncode, 0)

    def test_fix_never_adds_a_row(self) -> None:
        with tree({"a.rs": OLD}, []) as root:
            result = run(root, "--fix")
            self.assertEqual(result.returncode, 1)
            self.assertIn("LOSAT/tests/a.rs", result.stderr)
            text = Path(root, "LOSAT/tests/support_module_exceptions.txt").read_text(encoding="utf-8")
            self.assertEqual(text, LIST_HEAD)

    def test_unsorted_rows_fail_and_fix_sorts_them(self) -> None:
        with tree({"a.rs": OLD, "b.rs": OLD}, ["b.rs", "a.rs"]) as root:
            self.assertEqual(run(root).returncode, 1)
            self.assertEqual(run(root, "--fix").returncode, 0)
            self.assertEqual(run(root).returncode, 0)

    def test_the_repository_passes(self) -> None:
        root = Path(__file__).resolve().parents[2]
        result = run(str(root))
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
