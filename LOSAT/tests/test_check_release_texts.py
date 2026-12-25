#!/usr/bin/env python3
"""Tests for `scripts/check_release_texts.py`, each on a repository made in a temporary directory.

No NCBI counterpart: the script reads LOSAT's own release records. The files are short forms of the
real ones, with the lines that the script reads.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/check_release_texts.py"
SPEC = importlib.util.spec_from_file_location("check_release_texts", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
checker = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = checker
SPEC.loader.exec_module(checker)

DATE = "2027-01-05"
RECORD = "docs/release/v0.2.1.md"
INSTALLATION = checker.INSTALLATION


def texts(version: str = "0.2.1", date: str = DATE) -> dict[str, str]:
    minor = version.rpartition(".")[0]
    return {
        "LOSAT/Cargo.toml": f'[package]\nname = "losat"\nversion = "{version}"\n',
        "python/Cargo.toml": f'[package]\nname = "pylosat"\nversion = "{version}"\n',
        "CITATION.cff": f"cff-version: 1.2.0\nversion: {version}\n",
        "web/packages/losat/package.json": f'{{\n  "name": "losat",\n  "version": "{version}"\n}}\n',
        "web/app/package.json": f'{{\n  "version": "0.0.0",\n  "dependencies": {{\n    "losat": "{version}"\n  }}\n}}\n',
        "packaging/bioconda/meta.yaml.template": f'{{% set version = "{version}" %}}\n',
        "CHANGELOG.md": f"# Changelog\n\n## [Unreleased]\n\n## [v{version}] - {date}\n\n## [v0.1.0] - Initial\n",
        "SECURITY.md": f"LOSAT v{version} is published. Fixes go to the latest\nminor version (currently `v{minor}.x`).\n",
        "README.md": f"Version line `BLASTN (LOSAT {version})`.\n",
        INSTALLATION: f"| `LOSAT-{version}-x86_64-unknown-linux-gnu.tar.gz` |\n`losat-{version}.crate`\n",
        "docs/manual/src/from-losat-v0-1.md": "Coming from LOSAT v0.1.0.\n",
        "python/README.md": f"https://github.com/satoshikawato/LOSAT/blob/v{version}/CONTRIBUTING.md\n",
        "web/packages/losat/README.md": "none\n",
    }


class Release(unittest.TestCase):
    """`main` with v0.2.1 published on DATE from an annotated tag, and every text in agreement."""

    def setUp(self) -> None:
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.git("init", "-q", "-b", "main")
        self.commit(texts())
        self.released = self.git("rev-parse", "HEAD").strip()
        self.git("tag", "-a", "v0.2.1", "-m", "LOSAT v0.2.1")
        self.record(self.released)

    def git(self, *args: str) -> str:
        env = {
            **os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1",
            "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
            "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
        }
        return subprocess.run(
            ["git", "-C", str(self.root), *args], env=env, check=True, capture_output=True, text=True
        ).stdout

    def commit(self, files: dict[str, str]) -> None:
        for name, text in files.items():
            (self.root / name).parent.mkdir(parents=True, exist_ok=True)
            (self.root / name).write_text(text)
        self.git("add", "-A")
        self.git("commit", "-q", "--allow-empty", "-m", "c")

    def record(self, commit: str) -> None:
        self.commit({RECORD: f"# v0.2.1\n\nStatus: **published on GitHub on {DATE}** from `{commit}`, tagged `v0.2.1`.\n"})

    def replace(self, path: str, old: str, new: str) -> None:
        text = (self.root / path).read_text()
        self.assertIn(old, text)
        self.commit({path: text.replace(old, new)})

    def run_main(self, *args: str) -> tuple[int, str]:
        output = io.StringIO()
        with mock.patch.dict(os.environ, {"GITHUB_ACTIONS": ""}), contextlib.redirect_stdout(output):
            code = checker.main(["--root", str(self.root), "--ref", "main", *args])
        return code, output.getvalue()

    def check(self) -> tuple[int, str]:
        return self.run_main("--release", "v0.2.1", "--date", DATE)

    def assert_problem(self, *parts: str) -> None:
        code, output = self.check()
        self.assertEqual(code, 1, output)
        problems = [line for line in output.splitlines() if line.startswith("error: ")]
        self.assertEqual(len(problems), 1, output)
        for part in parts:
            self.assertIn(part, problems[0])

    def test_agreement(self) -> None:
        self.assertEqual(self.check(), (0, f"main and the release v0.2.1 ({DATE}): in agreement\n"))

    def test_each_text_that_disagrees_is_named(self) -> None:
        for path, old, new, part in (
            (RECORD, "**published on GitHub on 2027-01-05**", "not tagged yet", "does not say `published"),
            (RECORD, "tagged `v0.2.1`", "tagged", "does not name the tag"),
            (RECORD, self.released, "0" * 40, "does not name the released commit"),
            (RECORD, "Status:", "State:", "no line `Status:`"),
            ("CHANGELOG.md", DATE, "2027-01-03", "has the date 2027-01-03"),
            ("SECURITY.md", "v0.2.1 is published", "v0.2.0 is published", "names 0.2.0"),
            ("SECURITY.md", "v0.2.x", "v0.1.x", "supported version is 0.1"),
            ("python/Cargo.toml", "0.2.1", "0.2.0", "version 0.2.0"),
            ("CITATION.cff", "0.2.1", "0.2.0", "version 0.2.0"),
            ("web/packages/losat/package.json", "0.2.1", "0.2.0", "version 0.2.0"),
            ("web/app/package.json", '"losat": "0.2.1"', '"losat": "0.2.0"', "version 0.2.0"),
            ("packaging/bioconda/meta.yaml.template", "0.2.1", "0.2.0", "version 0.2.0"),
            ("README.md", "0.2.1", "0.2.0", "README.md:1"),
            (INSTALLATION, "losat-0.2.1.crate", "losat-0.2.0.crate", f"{INSTALLATION}:2"),
            (INSTALLATION, "LOSAT-0.2.1-", "LOSAT-", "names no archive"),
            ("python/README.md", "0.2.1", "0.2.0", "python/README.md:1"),
        ):
            with self.subTest(path=path, new=new):
                self.replace(path, old, new)
                self.assert_problem(path, part)
                self.git("reset", "-q", "--hard", "HEAD^")

    def test_missing_record(self) -> None:
        self.git("rm", "-q", RECORD)
        self.git("commit", "-q", "-m", "c")
        self.assert_problem(f"{RECORD} is missing")

    def test_tag_on_a_release_source_names_its_parent(self) -> None:
        self.git("switch", "-q", "--detach", self.released)
        self.commit({"LOSAT/src.rs": "code\n"})
        self.git("tag", "-f", "-a", "v0.2.1", "-m", "LOSAT v0.2.1")
        self.git("switch", "-q", "main")
        self.assertEqual(self.check()[0], 0)
        self.commit({"LOSAT/src2.rs": "code\n"})
        self.git("switch", "-q", "--detach", "v0.2.1")
        self.commit({"LOSAT/src3.rs": "code\n"})
        self.git("tag", "-f", "-a", "v0.2.1", "-m", "LOSAT v0.2.1")
        self.git("switch", "-q", "main")
        self.assert_problem("neither on a commit of main nor on a child of one")

    def test_lightweight_tag_fails_except_the_named_one(self) -> None:
        self.git("tag", "v0.2.0")
        self.assertEqual(self.check()[0], 0)
        self.git("tag", "v0.2.1-1")
        self.assert_problem("tag v0.2.1-1 is not annotated")

    def test_next_release_in_preparation(self) -> None:
        prepared = texts("0.3.0", "2027-02-01")
        prepared["CHANGELOG.md"] = prepared["CHANGELOG.md"].replace("## [v0.1.0]", f"## [v0.2.1] - {DATE}\n\n## [v0.1.0]")
        self.commit(prepared)
        code, output = self.check()
        self.assertEqual(code, 0, output)
        self.assertIn("main prepares v0.3.0", output)
        self.replace("CITATION.cff", "0.3.0", "0.2.1")
        self.assert_problem("CITATION.cff", "version 0.2.1")

    def test_version_below_the_release(self) -> None:
        self.commit(texts("0.2.0"))
        self.assert_problem("LOSAT/Cargo.toml has version 0.2.0, below")

    def test_newest_release_is_read_from_github(self) -> None:
        def release(tag: str, at: str, draft: bool = False, prerelease: bool = False) -> dict[str, object]:
            return {"tag_name": tag, "published_at": at, "draft": draft, "prerelease": prerelease}

        listed = [
            release("web-engine", "2027-01-20T00:00:00Z", prerelease=True),
            release("v0.2.10", "2027-01-04T16:37:06Z"),
            release("v0.2.9", "2027-01-09T00:00:00Z"),
            release("v0.3.0", "", draft=True),
            release("v0.4.0", "2027-01-09T00:00:00Z", prerelease=True),
        ]
        with mock.patch.object(checker, "run", return_value=json.dumps(listed)):
            # 16:37 UTC is the next day in Japan.
            self.assertEqual(checker.newest_release("o/r"), ("v0.2.10", DATE))
        with mock.patch.object(checker, "run", return_value="[]"), self.assertRaises(checker.ReadError):
            checker.newest_release("o/r")

    def test_new_tag(self) -> None:
        self.assertEqual(self.run_main("--new-tag", "v0.2.1"), (0, "tag v0.2.1: in agreement\n"))
        self.commit(texts("0.2.2"))
        self.git("tag", "v0.2.2")
        self.git("tag", "-a", "v0.2.3", "-m", "x")
        for tag, part in (("v0.2.2", "is not annotated"), ("v0.2.3", "has version 0.2.2"), ("0.2.1", "not a release's tag")):
            with self.subTest(tag=tag):
                code, output = self.run_main("--new-tag", tag)
                self.assertEqual(code, 1)
                self.assertIn(part, output)
        self.assertEqual(self.run_main("--new-tag", "v9.9.9")[0], 2)

    def test_release_and_date_go_together(self) -> None:
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.run_main("--release", "v0.2.1")


class Repository(unittest.TestCase):
    def test_every_file_with_a_version_exists_in_this_repository(self) -> None:
        for path in (checker.MANIFEST, INSTALLATION, *(path for path, _ in checker.PACKAGES), *checker.PAGES):
            self.assertTrue((ROOT / path).exists(), path)


if __name__ == "__main__":
    unittest.main()
