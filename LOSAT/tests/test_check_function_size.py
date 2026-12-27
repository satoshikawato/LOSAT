#!/usr/bin/env python3
"""Tests for the function size check of pull requests (`check_function_size.py`).

No NCBI counterpart: the check measures LOSAT's own functions. The rule itself is tested in
`function_size_limit.rs`; these tests run the script on a small repository (they need git and rustc).
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TESTS = Path(__file__).resolve().parent
CHECKER = TESTS / "check_function_size.py"


def function(name: str, lines: int) -> str:
    return f"pub fn {name}() {{" + "\n" * (lines - 1) + "}\n"


class FunctionSizeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        scratch = tempfile.TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.root = Path(scratch.name)
        (cls.root / "LOSAT" / "tests").mkdir(parents=True)
        (cls.root / "LOSAT" / "src").mkdir()
        shutil.copy(TESTS / "function_size_limit.rs", cls.root / "LOSAT" / "tests")
        cls.write(function("search", 975))
        cls.git("init", "-q")
        cls.git("add", ".")
        cls.git("-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "base")
        cls.base = cls.git("rev-parse", "HEAD").strip()

    @classmethod
    def git(cls, *words: str) -> str:
        return subprocess.check_output(["git", "-C", str(cls.root), *words], text=True)

    @classmethod
    def write(cls, text: str) -> None:
        (cls.root / "LOSAT" / "src" / "lib.rs").write_text(text, encoding="utf-8")

    def check(self, base: str) -> tuple[int, str]:
        run = subprocess.run(
            [sys.executable, "-I", str(CHECKER), "--root", str(self.root), "--base", base],
            capture_output=True,
            text=True,
        )
        return run.returncode, run.stdout + run.stderr

    def test_a_function_lengthened_into_the_margin_fails(self) -> None:
        self.write(function("search", 981))
        status, output = self.check(self.base)
        self.assertEqual(status, 1, output)
        self.assertIn("LOSAT/src/lib.rs:1 search 981 lines, 975 at the base (limit 1000; in a pull request 980)", output)
        self.assertIn("::error::function size: not passed: lengthened_functions_keep_the_margin", output)
        self.assertNotIn("functions_stay_within_their_caps ... FAILED", output)

    def test_a_function_lengthened_up_to_the_margin_passes(self) -> None:
        self.write(function("search", 980))
        status, output = self.check(self.base)
        self.assertEqual(status, 0, output)
        self.assertIn("lengthened_functions_keep_the_margin ... ok", output)

    def test_a_function_over_the_limit_fails_both_tests(self) -> None:
        self.write(function("search", 1001))
        status, output = self.check(self.base)
        self.assertEqual(status, 1, output)
        self.assertIn(
            "not passed: functions_stay_within_their_caps, lengthened_functions_keep_the_margin", output)

    def test_a_base_that_is_not_there_fails(self) -> None:
        self.write(function("search", 975))
        status, output = self.check("0" * 40)
        self.assertEqual(status, 1, output)
        self.assertIn("::error::git failed with exit status", output)


if __name__ == "__main__":
    unittest.main()
