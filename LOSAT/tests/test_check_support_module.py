#!/usr/bin/env python3
"""Tests for the support-module check (`check_support_module.py`).

No NCBI counterpart: the checker reads the layout of LOSAT's own tests, here in small Git repositories.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

CHECKER = Path(__file__).with_name("check_support_module.py")
OLD = 'fn run() { std::process::Command::new(env!("CARGO_BIN_EXE_losat")); }\n'
NEW = "fn run() { crate::support::losat(); }\n"
XORSHIFT = "fn next(s: &mut u64) -> u64 { *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17; *s }\n"
SHARED = "fn draw() { Random::xorshift(7).below(4); }\n"
GIT = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1",
       "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}


class Repo:
    """A Git repository whose first commit (BASE) holds `base`; `write` then changes the working tree."""

    def __init__(self, base: dict[str, str], suites: bool = True) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.git("init", "-q")
        if suites:
            base = {"suites/blastn.rs": "// suite root\n", **base}
        self.write(base)
        self.git("add", "-A")
        self.git("commit", "-q", "-m", "base")
        self.base = self.git("rev-parse", "HEAD").stdout.strip()

    def git(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(["git", "-C", str(self.root), *args], capture_output=True, text=True, check=True, env=GIT)

    def write(self, files: dict[str, str]) -> None:
        for name, text in files.items():
            path = self.root / ("LOSAT" if name.startswith("src/") else "LOSAT/tests") / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")

    def check(self, base: str | None = None) -> subprocess.CompletedProcess[str]:
        return subprocess.run([sys.executable, "-I", str(CHECKER), "--root", str(self.root), "--base", base or self.base],
                              capture_output=True, text=True, check=False)


class SupportModuleTests(unittest.TestCase):
    def make(self, *args, **kwargs) -> Repo:
        repo = Repo(*args, **kwargs)
        self.addCleanup(repo.tmp.cleanup)
        return repo

    def test_files_that_took_the_old_way_in_the_base_pass_new_way_passes(self) -> None:
        repo = self.make({"a.rs": OLD, "b.rs": NEW, "run_local_blastn.rs": "mod run_local_support;\n"})
        repo.write({"c.rs": NEW})
        result = repo.check()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_a_new_file_with_the_old_way_fails_in_every_spelling(self) -> None:
        spellings = (OLD, "mod temp_support;\n", "pub(crate) mod reach_support;\n", "    pub mod run_local_support;\n",
                     '#[path = "temp_support/mod.rs"]\nmod temp;\n', '#[path = "../reach_support/mod.rs"] mod r;\n')
        for text in spellings:
            repo = self.make({"a.rs": NEW})
            repo.write({"new.rs": text})
            result = repo.check()
            self.assertEqual(result.returncode, 1, text)
            self.assertIn("LOSAT/tests/new.rs", result.stderr)

    def test_a_converted_file_that_goes_back_fails_and_a_converted_one_needs_no_edit(self) -> None:
        repo = self.make({"a.rs": OLD, "b.rs": OLD})
        repo.write({"a.rs": NEW})
        self.assertEqual(repo.check().returncode, 0)
        repo.write({"b.rs": NEW})
        self.assertEqual(repo.check().returncode, 0)
        repo2 = self.make({"a.rs": NEW})
        repo2.write({"a.rs": OLD})
        self.assertEqual(repo2.check().returncode, 1)

    def test_a_new_support_directory_with_its_own_command_fails(self) -> None:
        repo = self.make({"a.rs": NEW})
        repo.write({"x_support/mod.rs": OLD})
        result = repo.check()
        self.assertEqual(result.returncode, 1)
        self.assertIn("LOSAT/tests/x_support/mod.rs", result.stderr)

    def test_comments_and_the_owner_are_not_offenders(self) -> None:
        repo = self.make({"a.rs": NEW})
        repo.write({"b.rs": '// env!("CARGO_BIN_EXE_losat") and mod temp_support;\n//! mod reach_support;\n' + NEW,
                    "support/mod.rs": OLD + '#[path = "../reach_support/mod.rs"]\npub mod reach;\n'})
        self.assertEqual(repo.check().returncode, 0)

    def test_a_renamed_file_keeps_its_old_content(self) -> None:
        repo = self.make({"a.rs": OLD * 5, "b.rs": NEW})
        (repo.root / "LOSAT/tests/moved").mkdir()
        repo.git("mv", "LOSAT/tests/a.rs", "LOSAT/tests/moved/a2.rs")
        self.assertEqual(repo.check().returncode, 0)
        repo.write({"moved/a3.rs": OLD})
        self.assertEqual(repo.check().returncode, 1)

    def test_a_new_generator_in_a_unit_test_file_fails_in_every_spelling(self) -> None:
        spellings = (
            XORSHIFT, "self.0 ^= self.0 << 13;\n", "seed ^= seed >> 12;\n    seed ^= seed << 25;\n", "x = x ^ (x << 13);\n",
            "let x = x ^ (x << 13);\n",
            "state = state\n    .wrapping_mul(6_364_136_223_846_793_005)\n    .wrapping_add(1);\n",
            "s = s.wrapping_mul(1103515245).wrapping_add(12_345);\n",
            "s = s.wrapping_mul(1_664_525_u32).wrapping_add(1_013_904_223);\n",
            *(f"s = s.wrapping_mul({m}).wrapping_add(1);\n"
              for m in ("0x5851_F42D_4C95_7F2D", "0x41C6_4E6D", "0x19660D", "22_695_477", "69_069")),
            "z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);\n")
        for text in spellings:
            repo = self.make({"src/a/old_tests.rs": SHARED})
            names = ("src/a/new_tests.rs", "src/a/tests.rs", "src/a/tests_b.rs", "src/b_tests/case.rs")
            repo.write(dict.fromkeys(names, text))
            result = repo.check()
            self.assertEqual(result.returncode, 1, text)
            for name in names:
                self.assertIn(f"LOSAT/{name}: has a generator", result.stderr, text)

    def test_a_generator_of_the_base_stays_and_a_second_one_fails(self) -> None:
        repo = self.make({"src/a_tests.rs": XORSHIFT, "src/b_tests.rs": XORSHIFT})
        self.assertEqual(repo.check().returncode, 0)
        repo.write({"src/b_tests.rs": SHARED})
        self.assertEqual(repo.check().returncode, 0)
        repo.git("mv", "LOSAT/src/a_tests.rs", "LOSAT/src/moved_tests.rs")
        self.assertEqual(repo.check().returncode, 0)
        repo.write({"src/moved_tests.rs": XORSHIFT * 2})
        self.assertEqual(repo.check().returncode, 1)

    def test_hashes_comments_product_code_and_the_owner_are_no_generators(self) -> None:
        repo = self.make({"src/a_tests.rs": SHARED})
        repo.write({"src/a_tests.rs": "// s ^= s << 13;\n/* let a = 1;\n s ^= s << 13; */\nlet h = h.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(x);\n"
                                      "mask ^= other << 13;\nmask ^= k << 13;\nmask = k ^ (k << 13);\nself.state ^= state << 13;\n"
                                      "let r = Random::xorshift(0xBF58_476D_1CE4_E5B9);\nlet k = (w << 13) | 1;\n",
                    "src/product.rs": XORSHIFT, "src/utils/random_tests.rs": XORSHIFT})
        result = repo.check()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_no_suites_or_an_unreadable_base_is_an_error(self) -> None:
        repo = self.make({"a.rs": OLD}, suites=False)
        result = repo.check()
        self.assertEqual(result.returncode, 2)
        self.assertIn("no suite root", result.stderr)
        repo = self.make({"a.rs": OLD})
        result = repo.check("0" * 40)
        self.assertEqual(result.returncode, 1)
        self.assertIn("not in this repository", result.stderr)

    def test_the_repository_passes_against_its_own_head(self) -> None:
        root = Path(__file__).resolve().parents[2]
        result = subprocess.run([sys.executable, "-I", str(CHECKER), "--root", str(root), "--base", "HEAD"],
                                capture_output=True, text=True, check=False)
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
