#!/usr/bin/env python3
"""Tests for the check of published binaries (`check_published_binary.py`); nothing is downloaded.

No NCBI counterpart: the checker reads LOSAT's own releases.
"""

from __future__ import annotations

import contextlib
import hashlib
import http.client
import importlib.util
import io
import json
import os
import re
import stat
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock


CHECKER_PATH = Path(__file__).with_name("check_published_binary.py")
SPEC = importlib.util.spec_from_file_location("published_binary", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
checker = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = checker
SPEC.loader.exec_module(checker)

LINUX = "x86_64-unknown-linux-gnu"
WINDOWS = "x86_64-pc-windows-msvc"


def release(tag: str, *names: str) -> dict:
    return {"tag_name": tag, "assets": [{"name": name, "browser_download_url": f"https://x/{name}"} for name in names]}


def conda(version: str, build: int, subdir: str = "linux-64", ending: str = ".conda") -> dict:
    return {"version": version, "basename": f"{subdir}/losat-{version}-h_{build}{ending}", "sha256": f"{version}/{build}",
            "attrs": {"subdir": subdir, "build_number": build}}


class SelectionTests(unittest.TestCase):
    def test_only_a_release_tag_names_a_version(self) -> None:
        self.assertEqual(checker.version_of_tag("v0.2.0"), "0.2.0")
        for tag in ("web-engine", "0.2.0", "v0.2", "v0.2.0-rc1", "v0.2.0\n", "v0.2.0 --upload-pack=x"):
            with self.subTest(tag=tag), self.assertRaises(checker.CheckError):
                checker.version_of_tag(tag)

    def test_github_archive_and_its_published_sum(self) -> None:
        tar, archive = f"LOSAT-0.2.0-{LINUX}.tar.gz", f"LOSAT-0.2.0-{WINDOWS}.zip"
        sums = f"{'a' * 64}  {tar}\n{'b' * 64}  {archive}\n".encode()
        found = release("v0.2.0", tar, archive, "SHA256SUMS")
        self.assertEqual(checker.github_file(found, LINUX, lambda url: sums),
                         checker.Published("0.2.0", tar, f"https://x/{tar}", "a" * 64))
        self.assertEqual(checker.github_file(found, WINDOWS, lambda url: sums).name, archive)

    def test_github_archive_without_file_or_sum_is_refused(self) -> None:
        tar = f"LOSAT-0.2.0-{LINUX}.tar.gz"
        with self.assertRaises(checker.CheckError):
            checker.github_file(release("v0.2.0", "SHA256SUMS"), LINUX, lambda url: b"")
        with self.assertRaises(checker.CheckError):
            checker.github_file(release("v0.2.0", tar), LINUX, lambda url: b"")
        with self.assertRaises(checker.CheckError):
            checker.github_file(release("v0.2.0", tar, "SHA256SUMS"), LINUX, lambda url: b"")

    def test_bioconda_newest_version_then_newest_build(self) -> None:
        files = [conda("0.9.0", 3), conda("0.10.0", 0), conda("0.10.0", 1), conda("0.10.0", 2, "osx-64"),
                 conda("0.10.0", 5, ending=".tar.bz2")]
        self.assertEqual(checker.bioconda_file(files, "linux-64", None).name, "linux-64/losat-0.10.0-h_1.conda")
        self.assertEqual(checker.bioconda_file(files, "linux-64", "0.9.0").sha256, "0.9.0/3")
        with self.assertRaises(checker.CheckError):
            checker.bioconda_file(files, "osx-arm64", None)

    def test_crates_newest_version_that_is_not_yanked(self) -> None:
        index = "\n".join(json.dumps({"vers": vers, "yanked": yanked, "cksum": vers})
                          for vers, yanked in (("0.9.0", False), ("0.10.0", False), ("0.11.0", True), ("0.12.0-rc.1", False)))
        self.assertEqual(checker.crates_file(index, None).version, "0.10.0")
        with self.assertRaises(checker.CheckError):
            checker.crates_file(index, "0.11.0")


class ArchiveTests(unittest.TestCase):
    def test_member_of_tar_and_zip(self) -> None:
        tar_bytes, zip_bytes = io.BytesIO(), io.BytesIO()
        with tarfile.open(fileobj=tar_bytes, mode="w:gz") as tar:
            info = tarfile.TarInfo("a/losat")
            info.size = 3
            tar.addfile(info, io.BytesIO(b"elf"))
        with zipfile.ZipFile(zip_bytes, "w") as archive:
            archive.writestr("a/losat.exe", b"exe")
        self.assertEqual(checker.member(tar_bytes.getvalue(), "a/losat"), b"elf")
        self.assertEqual(checker.member(zip_bytes.getvalue(), "a/losat.exe"), b"exe")
        for data in (tar_bytes.getvalue(), zip_bytes.getvalue()):
            with self.assertRaises(checker.CheckError):
                checker.member(data, "a/other")

    def test_compiler(self) -> None:
        self.assertEqual(checker.compiler(b"..GCC: 13\0rustc version 1.100.0 (0ef1bc386 2026-11-09)\0.."),
                         "rustc 1.100.0 (0ef1bc386 2026-11-09)")
        self.assertEqual(checker.compiler(b"../rustc/" + b"0123456789" * 4 + b"/library/std"), "rustc commit 0123456789")
        self.assertEqual(checker.compiler(b"stripped"), "unknown")

    def test_a_package_without_its_one_inner_archive_is_refused(self) -> None:
        package = io.BytesIO()
        with zipfile.ZipFile(package, "w") as outer:
            outer.writestr("info-losat.tar.zst", b"")
        with self.assertRaises(checker.CheckError):
            checker.conda_member(package.getvalue(), "bin/losat", Path("."))


class FetchTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.work = Path(directory.name)

    def test_a_reply_that_is_cut_off_is_asked_for_three_times(self) -> None:
        with (mock.patch.object(checker.time, "sleep"),
              mock.patch.object(checker.urllib.request, "urlopen", side_effect=http.client.IncompleteRead(b"x")) as ask):
            with self.assertRaises(checker.CheckError):
                checker.download("https://x/")
        self.assertEqual(ask.call_count, 3)

    def test_only_the_published_bytes_are_taken(self) -> None:
        name = f"LOSAT-0.2.0-{LINUX}.tar.gz"
        archive = io.BytesIO()
        with tarfile.open(fileobj=archive, mode="w:gz") as tar:
            info = tarfile.TarInfo(f"LOSAT-0.2.0-{LINUX}/losat")
            info.size = 3
            tar.addfile(info, io.BytesIO(b"elf"))
        replies = {f"{checker.RELEASES}/tags/v0.2.0": json.dumps(release("v0.2.0", name, "SHA256SUMS")).encode(),
                   "https://x/SHA256SUMS": f"{hashlib.sha256(archive.getvalue()).hexdigest()}  {name}\n".encode(),
                   f"https://x/{name}": archive.getvalue()}
        # github_file's default argument is the real `download`, so `urlopen` is replaced.
        with mock.patch.object(checker.urllib.request, "urlopen", lambda request, timeout: io.BytesIO(replies[request.full_url])):
            self.assertEqual(checker.obtain("github", LINUX, "0.2.0", self.work)[1].read_bytes(), b"elf")
            replies[f"https://x/{name}"] += b"\0"
            with self.assertRaisesRegex(checker.CheckError, "SHA-256"):
                checker.obtain("github", LINUX, "0.2.0", self.work)

    def repository(self, manifest_version: str) -> tuple[Path, Path]:
        """An `origin` with the tag v0.2.0 on its third commit, and a full clone that has not fetched the tag."""
        origin, clone = self.work / "origin", self.work / "clone"
        environment = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1"}
        for name in ("GIT_AUTHOR_NAME", "GIT_AUTHOR_EMAIL", "GIT_COMMITTER_NAME", "GIT_COMMITTER_EMAIL"):
            environment[name] = "x"

        def git(*words: str) -> None:
            subprocess.run(["git", *words], check=True, capture_output=True, env=environment)
        git("init", "-q", str(origin))
        (origin / "LOSAT").mkdir()
        (origin / "LOSAT/Cargo.toml").write_text(f'[package]\nversion = "{manifest_version}"\n')
        git("-C", str(origin), "add", ".")
        for message in ("1", "2", "3"):
            git("-C", str(origin), "commit", "-q", "--allow-empty", "-m", message)
        git("clone", "-q", str(origin), str(clone))
        git("-C", str(origin), "tag", "v0.2.0")
        return origin, clone

    def test_the_tag_is_fetched_and_a_full_clone_keeps_its_history(self) -> None:
        with mock.patch.object(checker, "ROOT", self.repository("0.2.0")[1]):
            self.assertTrue((checker.export_tag("0.2.0", self.work) / "LOSAT/Cargo.toml").is_file())
            self.assertEqual(checker.git("rev-list", "--count", "HEAD").strip(), b"3")

    def test_a_tag_whose_manifest_has_another_version_is_refused(self) -> None:
        with mock.patch.object(checker, "ROOT", self.repository("0.1.0")[1]):
            with self.assertRaisesRegex(checker.CheckError, "does not say version 0.2.0"):
                checker.export_tag("0.2.0", self.work)

    def test_a_release_run_checks_the_release_that_started_it(self) -> None:
        with mock.patch.dict(os.environ, GITHUB_EVENT_NAME="release", GITHUB_REF_NAME="v0.3.0"):
            self.assertEqual(checker.newest_release(), "0.3.0")
        with (mock.patch.dict(os.environ, GITHUB_EVENT_NAME="schedule", GITHUB_REF_NAME="main"),
              mock.patch.object(checker, "download", lambda url: b'{"tag_name": "v0.2.0"}')):
            self.assertEqual(checker.newest_release(), "0.2.0")


class RunTests(unittest.TestCase):
    """The runs, with small programs in the place of the tag's checkers."""

    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.tree = Path(directory.name)
        self.out = self.tree / "out"
        self.out.mkdir()
        (self.tree / "LOSAT/tests").mkdir(parents=True)
        (self.tree / "docs/evidence/losat_web_e2a").mkdir(parents=True)

    def write(self, subject: str, db: str) -> None:
        (self.tree / "docs/evidence/losat_web_e2a/check_losat.py").write_text(subject)
        (self.tree / "LOSAT/tests/db_search_fixtures.py").write_text(db)

    def fixtures(self) -> tuple[str, list[str]]:
        with contextlib.redirect_stdout(io.StringIO()):
            return checker.run_fixtures(self.tree, Path("losat"), self.out, 4)

    def test_rows_that_are_no_difference(self) -> None:
        counts, bad = checker.read_rows("a\tsame\t\nb\texception\tequal\nc\trejection\t\nd\tDIFF\tstdout\ne\tdiffers\tx\n"
                                        "f\tdevice-skip\t\ng\tother-skip\t\n# rows=7 differing=2\n")
        self.assertEqual(counts, {"same": 1, "exception": 1, "rejection": 1, "DIFF": 1, "differs": 1, "device-skip": 1,
                                  "other-skip": 1})
        self.assertEqual(bad, ["d\tDIFF\tstdout", "e\tdiffers\tx"])

    def test_all_the_same(self) -> None:
        self.write("print('s\\tsame\\t')", "print('d\\tsame\\t\\ne\\trejection\\t')")
        runs = 2 * (len(checker.SUBJECT_PROGRAMS) + len(checker.DB_PROGRAMS))
        counts, failures = self.fixtures()
        self.assertEqual(failures, [])
        self.assertEqual(counts, f"{2 * len(checker.DB_PROGRAMS)} rejection, {runs} same")

    def test_a_difference_a_crash_and_an_empty_run_fail(self) -> None:
        self.write("print('s\\tDIFF\\tline 1'); raise SystemExit(1)", "print('d\\tsame\\t')")
        self.assertEqual(self.fixtures()[1].count("subject-blastn-n1: s\tDIFF\tline 1"), 1)
        for program in ("raise SystemExit('no such file')", "pass", "print('d\\tsame\\t'); raise SystemExit(1)",
                        "print('d\\tdevice-skip\\t\\ne\\tthreads-skip\\t')"):
            with self.subTest(program=program):
                self.write("print('s\\tsame\\t')", program)
                self.assertEqual(len(self.fixtures()[1]), 2 * len(checker.DB_PROGRAMS))

    def test_ci_regressions(self) -> None:
        def program(cases: int, line: str, status: int) -> list[str]:
            (self.tree / "LOSAT/tests/ci_fast_regressions.py").write_text(
                "import sys, pathlib\n"
                f"pathlib.Path(sys.argv[sys.argv.index('--out') + 1], 'summary.json').write_text('{{\"cases\": {cases}}}')\n"
                f"print({line!r}); raise SystemExit({status})\n")
            return checker.run_ci_regressions(self.tree, Path("losat"), self.out, 2)[1]
        self.assertEqual(program(5, "5 cases, 0 failures -> x", 0), [])
        self.assertEqual(program(5, "FAILED: case a", 1), ["FAILED: case a"])
        self.assertEqual(len(program(5, "Traceback", 1)), 1)
        self.assertEqual(len(program(0, "selected programs: none", 0)), 1)
        for all_cases in (False, True):
            with mock.patch.object(checker.subprocess, "run", side_effect=RuntimeError) as run:
                self.assertRaises(RuntimeError, checker.run_ci_regressions, self.tree, Path("losat"), self.out, 2, all_cases)
            self.assertEqual("--all-cases" in run.call_args.args[0], all_cases)


    @unittest.skipIf(os.name == "nt", "the binary's place is taken by a shell script")
    def test_the_binary_must_say_the_version_and_one_failure_stops_no_other_file(self) -> None:
        binary = self.tree / "losat"
        binary.write_text("#!/bin/sh\nprintf 'blastn: 2.17.0+ (LOSAT 0.2.10)\\n'\ntest -z \"$GH_TOKEN\" || echo token\n")
        binary.chmod(binary.stat().st_mode | stat.S_IXUSR)

        def obtain(channel: str, platform: str, version: str | None, work: Path) -> tuple[object, Path]:
            if channel == "bioconda":
                raise zipfile.BadZipFile("not a zip")
            return checker.Published(str(version), "file", "", ""), binary
        text = io.StringIO()
        with (mock.patch.object(checker, "obtain", obtain), mock.patch.object(checker, "export_tag", lambda *_: self.tree),
              mock.patch.object(checker, "run_ci_regressions", lambda *_: ("1 cases", [])),
              mock.patch.object(checker, "run_fixtures", lambda *_: ("1 cases", [])),
              mock.patch.object(checker, "download", lambda url: b'{"tag_name": "v0.2.10"}'),
              mock.patch.dict(os.environ, GH_TOKEN="secret", GITHUB_EVENT_NAME="schedule"),
              contextlib.redirect_stdout(text)):
            os.environ.pop("GITHUB_STEP_SUMMARY", None)
            for tag, failed in (("v0.2.10", 1), ("v0.2.1", 2)):
                with self.subTest(tag=tag), mock.patch.object(sys, "argv", [
                        "x", "--work", str(self.tree / tag), "--tag", tag, "bioconda:linux-64", "github:other"]):
                    self.assertEqual(checker.main(), 1)
                    self.assertEqual(text.getvalue().count("**1 failures**"), failed + (tag == "v0.2.1"))
        self.assertIn("BadZipFile", text.getvalue())
        self.assertIn("does not say LOSAT 0.2.1:", text.getvalue())
        self.assertNotIn("token", text.getvalue())


class WorkflowTests(unittest.TestCase):
    def test_every_native_archive_of_the_newest_release_contract_is_checked(self) -> None:
        contracts = sorted((checker.ROOT / "docs/release").glob("v*_rc_contract.json"),
                           key=lambda path: checker.version_key(path.name.split("_")[0][1:]))
        text = contracts[-1].read_text(encoding="utf-8")
        triples = set(re.findall(r"LOSAT-[0-9.]+-([a-z0-9_-]+)\.(?:tar\.gz|zip)", text))
        native = {triple for triple in triples if not triple.startswith("wasm32")}
        self.assertGreaterEqual(len(native), 5)
        workflow = (checker.ROOT / ".github/workflows/published-binaries.yml").read_text(encoding="utf-8")
        self.assertEqual(native, set(re.findall(r"github:([a-z0-9_-]+)", workflow)))


if __name__ == "__main__":
    unittest.main()
