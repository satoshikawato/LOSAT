#!/usr/bin/env python3
"""Tests for `scripts/check_main_in_dev.py`, each on a repository made in a temporary directory.

No NCBI counterpart: the script reads LOSAT's own branches.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/check_main_in_dev.py"
SPEC = importlib.util.spec_from_file_location("check_main_in_dev", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
checker = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = checker
SPEC.loader.exec_module(checker)

HOUR = 3600


class Branches(unittest.TestCase):
    def setUp(self) -> None:
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.now = int(time.time())
        self.git("init", "-q", "-b", "main")
        self.commit("base", 200)
        self.git("branch", "dev")

    def git(self, *args: str, hours: float = 0) -> str:
        when = f"{int(self.now - hours * HOUR)} +0000"
        env = {
            **os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1",
            "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_AUTHOR_DATE": when,
            "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t", "GIT_COMMITTER_DATE": when,
        }
        return subprocess.run(
            ["git", "-C", str(self.root), *args], env=env, check=True, capture_output=True, text=True
        ).stdout

    def commit(self, name: str, hours: float, text: str = "") -> None:
        (self.root / name).write_text(text or name)
        self.git("add", name)
        self.git("commit", "-q", "-m", name, hours=hours)

    def pull_request(self, number: int, base: str, name: str, hours: float, text: str = "") -> None:
        """A pull request with the file `name`, merged into `base` that many hours ago."""
        self.git("switch", "-q", "-c", f"work-{number}", base)
        self.commit(name, hours, text)
        self.git("switch", "-q", base)
        subject = f"Merge pull request #{number} from owner/work-{number}"
        self.git("merge", "-q", "--no-ff", "-m", subject, f"work-{number}", hours=hours)

    def check(self, *args: str) -> tuple[int, str]:
        output = io.StringIO()
        with mock.patch.dict(os.environ, {"GITHUB_ACTIONS": ""}), contextlib.redirect_stdout(output):
            code = checker.main(["--root", str(self.root), "--main", "main", "--dev", "dev", *args])
        return code, output.getvalue()

    def test_same_branches_pass(self) -> None:
        self.assertEqual(self.check()[0], 0)

    def test_change_older_than_a_day_fails_with_its_pull_request_and_branch(self) -> None:
        self.pull_request(7, "main", "fix", 25)
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("error: dev does not have #7 (branch work-7)", output)

    def test_change_within_the_day_is_named_and_passes(self) -> None:
        self.pull_request(7, "main", "fix", 23)
        code, output = self.check()
        self.assertEqual(code, 0)
        self.assertIn("to merge into dev within 24 h of its merge: #7", output)
        self.assertEqual(self.check("--max-hours", "22")[0], 1)

    def test_merging_main_into_dev_settles_it(self) -> None:
        self.pull_request(7, "main", "fix", 30)
        self.pull_request(8, "dev", "work", 29)
        self.git("switch", "-q", "dev")
        self.git("merge", "-q", "--no-ff", "-m", "main into dev", "main", hours=1)
        self.assertEqual(self.check()[0], 0)

    def test_twin_pull_request_does_not_settle_it(self) -> None:
        self.pull_request(7, "main", "fix", 30)
        self.pull_request(8, "dev", "work", 29)
        self.pull_request(9, "dev", "fix", 28)
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("#7", output)

    def test_twin_with_the_files_of_the_work_branch_does_not_settle_it(self) -> None:
        # Both began at the same commit, so `main` has the files of #9's branch, a commit of `dev`.
        self.pull_request(9, "dev", "fix", 31)
        self.pull_request(7, "main", "fix", 30)
        self.assertEqual(self.git("rev-parse", "main^{tree}"), self.git("rev-parse", "work-9^{tree}"))
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("#7", output)

    def test_port_of_a_line_that_dev_changed_again_is_missing(self) -> None:
        self.pull_request(3, "dev", "fix", 100, "first\n")
        self.pull_request(4, "main", "fix", 90, "first\n")
        self.pull_request(5, "dev", "fix", 50, "second\n")
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("#4", output)

    def test_promotion_branch_that_merged_main_is_not_missing(self) -> None:
        self.pull_request(7, "main", "fix", 70, "main\n")
        self.pull_request(8, "dev", "fix", 60, "dev\n")
        self.git("switch", "-q", "-c", "promote/x", "dev")
        self.git("merge", "-q", "--no-ff", "-s", "ours", "-m", "main, dev's files", "main", hours=55)
        self.git("switch", "-q", "main")
        self.git("merge", "-q", "--no-ff", "-m", "Merge pull request #9 from owner/promote/x", "promote/x", hours=50)
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("1 change(s)", output)
        self.assertIn("#7", output)

    def test_subject_with_a_line_separator(self) -> None:
        self.git("switch", "-q", "main")
        self.commit("other", 60)
        self.git("commit", "-q", "--allow-empty", "-m", "fix \u2028 and\r more", hours=59)
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("2 change(s)", output)

    def test_dev_commit_for_the_next_promotion(self) -> None:
        """CONTRIBUTING.md, step 1 of the promotion: `--dev <sha> --max-hours 0`."""
        self.pull_request(8, "dev", "work", 60)
        self.git("switch", "-q", "main")
        self.git("merge", "-q", "--no-ff", "-m", "Merge pull request #9 from owner/promote/x", "dev", hours=50)
        self.pull_request(10, "dev", "more", 40)
        self.assertEqual(self.check("--max-hours", "0")[0], 0)
        self.pull_request(11, "main", "fix", 5)
        self.assertEqual(self.check("--max-hours", "0")[0], 1)
        self.git("switch", "-q", "dev")
        self.git("merge", "-q", "--no-ff", "-m", "main into dev", "main", hours=4)
        self.assertEqual(self.check("--max-hours", "0")[0], 0)

    def test_promotion_is_not_missing(self) -> None:
        self.pull_request(8, "dev", "work", 60)
        self.git("switch", "-q", "main")
        self.git("merge", "-q", "--no-ff", "-m", "Merge pull request #9 from owner/promote/x", "dev", hours=50)
        self.assertNotEqual(self.git("rev-list", "dev..main"), "")
        self.assertEqual(self.check()[0], 0)

    def test_promotion_over_an_unmerged_change_leaves_both_missing(self) -> None:
        self.pull_request(7, "main", "fix", 70)
        self.pull_request(8, "dev", "work", 60)
        self.git("switch", "-q", "main")
        self.git("merge", "-q", "--no-ff", "-m", "Merge pull request #9 from owner/promote/x", "dev", hours=50)
        code, output = self.check()
        self.assertEqual(code, 1)
        self.assertIn("#7", output)
        self.assertIn("#9", output)

    def test_shallow_clone_or_unknown_branch_is_an_error_of_its_own(self) -> None:
        self.pull_request(7, "main", "fix", 1)
        clone = self.root / "clone"
        self.git("clone", "-q", "--depth=1", f"file://{self.root}", str(clone))
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(checker.main(["--root", str(clone), "--dev", "origin/main"]), 2)
        self.assertIn("shallow", output.getvalue())
        self.assertEqual(self.check("--dev", "no-such-branch")[0], 2)

    def test_annotation_on_github(self) -> None:
        self.pull_request(7, "main", "fix", 25)
        with mock.patch.dict(os.environ, {"GITHUB_ACTIONS": "true"}), \
                contextlib.redirect_stdout(io.StringIO()) as output:
            checker.main(["--root", str(self.root), "--main", "main", "--dev", "dev"])
        self.assertIn("::error::dev does not have #7", output.getvalue())


if __name__ == "__main__":
    unittest.main()
