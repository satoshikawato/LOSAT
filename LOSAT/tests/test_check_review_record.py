#!/usr/bin/env python3
"""Tests for the review record check (`check_review_record.py`).

No NCBI counterpart: the check reads LOSAT's own pull requests. GitHub is a small model here: commits
with their parents and files, branches and pull requests, read through the paths that the check calls.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import re
import subprocess
import sys
import unittest
from pathlib import Path
from unittest import mock
from urllib.parse import unquote

CHECKER_PATH = Path(__file__).with_name("check_review_record.py")
SPEC = importlib.util.spec_from_file_location("review_record", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
checker = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = checker
SPEC.loader.exec_module(checker)

REPO = "owner/name"


def sha(name: str) -> str:
    """A commit's id: its name in the test, as 40 hexadecimal digits."""
    return name.encode().hex().ljust(40, "0")


class GitHub:
    def __init__(self) -> None:
        self.commits: dict[str, tuple[list[str], dict[str, str]]] = {}
        self.branches: dict[str, str] = {}
        self.pulls: dict[int, dict] = {}
        # The commits of each pull request: author, committer, whether the signature is valid.
        self.made: dict[str, list[tuple[str, str, bool]]] = {}
        self.truncated = False

    def commit(self, name: str, parents: str, **files: str) -> None:
        """A commit: its first parent's files with these on top (an empty text deletes one, a `*` at
        the end makes it executable)."""
        above = [sha(parent) for parent in parents.split()]
        kept = dict(self.commits[above[0]][1]) if above else {}
        kept.update(files)
        self.commits[sha(name)] = (above, {path: text for path, text in kept.items() if text})

    def pull(self, number: int, head: str, body: str | None, base: str = "dev", branch: str = "work",
             user: str = "person", commits: int = 1) -> None:
        self.pulls[number] = {
            "number": number, "body": body, "user": {"login": user}, "commits": commits,
            "base": {"ref": base}, "head": {"ref": branch, "sha": sha(head)},
        }

    def ancestors(self, commit: str) -> list[str]:
        """The commit and its ancestors, the nearest first."""
        seen, queue = [], [commit]
        while queue:
            at = queue.pop(0)
            if at not in seen:
                seen.append(at)
                queue += self.commits[at][0]
        return seen

    def api(self, path: str):
        path = unquote(path)
        prefix = f"repos/{REPO}/"
        assert path.startswith(prefix), path
        path = path[len(prefix):]
        if match := re.fullmatch(r"git/trees/([0-9a-f]{40})", path):
            if match[1] not in self.commits:
                raise LookupError(path)
            listed = [{"path": "README.md", "type": "blob", "sha": "x"}]
            if self.commits[match[1]][1]:
                listed.append({"path": ".github", "type": "tree", "sha": f"tree-{match[1]}"})
            return {"tree": listed}
        if match := re.fullmatch(r"git/trees/tree-([0-9a-f]{40})\?recursive=1", path):
            files = self.commits[match[1]][1]
            return {"truncated": self.truncated, "tree": [
                {"path": name, "type": "blob", "mode": "100755" if text.endswith("*") else "100644",
                 "sha": text.rstrip("*")} for name, text in files.items()]}
        if match := re.fullmatch(r"compare/(.+)\.\.\.([0-9a-f]{40})\?per_page=1&page=2", path):
            base, head = self.branches.get(match[1], match[1]), match[2]
            if base not in self.commits or head not in self.commits:
                raise LookupError(path)
            of_base, of_head = self.ancestors(base), self.ancestors(head)
            merge_base = next(commit for commit in of_head if commit in of_base)
            status = {(True, True): "identical", (True, False): "ahead", (False, True): "behind",
                      (False, False): "diverged"}[merge_base == base, merge_base == head]
            return {"status": status, "merge_base_commit": {"sha": merge_base}}
        if match := re.fullmatch(r"pulls/(\d+)", path):
            return self.pulls[int(match[1])]
        if match := re.fullmatch(r"pulls/(\d+)/commits\?per_page=100", path):
            return [{"author": {"login": author}, "committer": {"login": committer},
                     "commit": {"verification": {"verified": verified}}}
                    for author, committer, verified in self.made[match[1]]]
        raise AssertionError(path)


def record(commit: str, findings: int = 0) -> str:
    return f"## Review\n\nReview record: {sha(commit)}, {findings} open findings\n"


class ReviewRecordTest(unittest.TestCase):
    def setUp(self) -> None:
        self.hub = GitHub()
        self.hub.commit("base", "", ci="1", web="1")
        self.hub.commit("dev2", "base", web="2")
        self.hub.commit("r1", "base", ci="2")
        self.hub.branches = {"dev": sha("dev2"), "main": sha("base")}
        checker.github_files.cache_clear()
        patch = mock.patch.object(checker, "api", self.hub.api)
        patch.start()
        self.addCleanup(patch.stop)

    def why(self, head: str, body: str | None, **pull) -> str | None:
        self.hub.pull(1, head, body, **pull)
        return checker.problem(REPO, self.hub.pulls[1])

    def test_a_change_without_a_record_fails(self) -> None:
        for body in (None, "", "Reviewed twice, no finding is open."):
            self.assertEqual(self.why("r1", body), "it changes .github/ (ci) and its description has no review record")

    def test_a_record_of_the_head_passes(self) -> None:
        self.assertIsNone(self.why("r1", record("r1")))
        self.assertIsNone(self.why("r1", record("r1").replace("\n", "\r\n")))
        self.assertIsNone(self.why("r1", f"- Review record: `{sha('r1')}`, 0 open findings."))

    def test_a_pull_request_that_does_not_change_the_directory_needs_none(self) -> None:
        self.hub.commit("other", "base")
        self.assertIsNone(self.why("other", None))
        # dev's own change since the branch left it is not the pull request's.
        self.assertEqual(self.hub.commits[sha("other")][1]["web"], "1")

    def test_a_pull_request_into_another_branch_is_compared_with_dev(self) -> None:
        # Its base can become dev without a new run. The branch it goes into has the same change.
        self.hub.branches["feature"] = sha("r1")
        self.assertIsNotNone(self.why("r1", None, base="feature"))
        self.assertIsNone(self.why("r1", record("r1"), base="feature"))
        self.assertIsNone(self.why("dev2", None, base="feature"))

    def test_open_findings_fail(self) -> None:
        self.assertEqual(self.why("r1", record("r1", 2)),
                         "it changes .github/ (ci) and its review record has 2 open finding(s)")

    def test_the_last_record_counts(self) -> None:
        self.assertIsNone(self.why("r1", record("r1", 3) + record("r1")))
        self.assertIsNotNone(self.why("r1", record("r1") + record("r1", 1)))

    def test_comments_and_code_blocks_hold_no_record(self) -> None:
        line = record("r1")
        for body in (f"<!--\n{line}-->", f"<!--\n{line}", f"```text\n{line}```\n", f"~~~\n{line}",
                     f"the form is {line.splitlines()[-1]}"):
            self.assertIsNotNone(self.why("r1", body), body)
        self.assertIsNone(self.why("r1", f"<!-- a --> \n{line}\n```\nx\n```\n"))
        line = line.splitlines()[-1]
        for body in (f"    {line}", f"\t{line}", f"- a\n\n    ```\n    {line}\n    ```", f"```\n```text\n{line}\n```",
                     f"````\n```\n{line}\n````", f"```\n    ```\n{line}\n```", f"- ```\n  {line}\n  ```",
                     f"```\n~~~\n{line}\n```", f"> {line}"):
            self.assertIsNotNone(self.why("r1", body), body)
        for body in (f"- ```\n  x\n  ```\n\n{line}", f"```x``` and\n{line}", f"~~~ a`b\nx\n~~~~\n{line}", f"  - {line}"):
            self.assertIsNone(self.why("r1", body), body)

    def test_a_short_commit_id_is_no_record(self) -> None:
        self.assertIsNotNone(self.why("r1", f"Review record: {sha('r1')[:10]}, 0 open findings"))

    def test_a_push_of_other_files_keeps_the_record(self) -> None:
        self.hub.commit("r2", "r1")
        self.assertIsNone(self.why("r2", record("r1")))

    def test_a_later_change_of_the_directory_fails(self) -> None:
        self.hub.commit("again", "r1", ci="3")
        self.hub.commit("more", "r1", web="9")
        self.hub.commit("undone", "r1", ci="1", new="1")
        self.assertEqual(self.why("again", record("r1")),
                         f"its change of .github/ is not the one reviewed at {sha('r1')} (ci)")
        self.assertIn("(web)", self.why("more", record("r1")))
        self.assertIn("(ci, new)", self.why("undone", record("r1")))

    def test_a_deletion_and_a_mode_are_changes(self) -> None:
        self.hub.commit("gone", "base", ci="")
        self.hub.commit("none", "base", ci="", web="")
        self.hub.commit("run", "base", ci="1*")
        self.assertIn("(ci)", self.why("gone", None))
        self.assertIn("(ci, web)", self.why("none", None))
        self.assertIn("(ci)", self.why("run", None))
        self.hub.commit("later", "r1", ci="2*")
        self.assertIn("(ci)", self.why("later", record("r1")))

    def test_a_truncated_file_list_is_no_pass(self) -> None:
        self.hub.truncated = True
        with self.assertRaises(RuntimeError):
            self.why("r1", record("r1"))

    def test_a_merge_of_dev_keeps_the_record_unless_it_changes_the_same_file(self) -> None:
        self.hub.commit("merge", "r1 dev2", web="2")
        self.assertIsNone(self.why("merge", record("r1")))
        self.hub.commit("dev3", "dev2", ci="5")
        self.hub.branches["dev"] = sha("dev3")
        self.hub.commit("merge2", "r1 dev3", web="2", ci="2+5")
        self.assertIn("(ci)", self.why("merge2", record("r1")))
        self.assertIsNone(self.why("merge2", record("merge2")))
        # dev took the same file: the branch no longer changes it, and nothing is unreviewed.
        self.hub.commit("r3", "r1", new="1")
        self.hub.commit("dev4", "dev2", ci="2")
        self.hub.branches["dev"] = sha("dev4")
        self.hub.commit("merge3", "r3 dev4", web="2")
        self.assertIsNone(self.why("merge3", record("r3")))

    def test_a_merge_that_drops_a_change_of_dev_fails(self) -> None:
        self.hub.commit("ours", "r1 dev2")
        self.assertIn("(web)", self.why("ours", record("r1")))

    def test_a_commit_of_another_branch_is_no_reviewed_commit(self) -> None:
        self.hub.commit("side", "base", ci="2")
        self.assertEqual(self.why("r1", record("side")),
                         f"the commit of its review record, {sha('side')}, is not in its branch")
        # A later commit that a force push took back out.
        self.hub.commit("r2", "r1")
        self.assertIn("is not in its branch", self.why("r1", record("r2")))
        self.assertEqual(self.why("r1", record("gone")),
                         f"the commit of its review record, {sha('gone')}, is not in the repository")

    def test_dependabots_own_commits_need_no_record(self) -> None:
        bot = {"user": checker.DEPENDABOT}
        own = (checker.DEPENDABOT, checker.GITHUB, True)
        for made in ([own], [own, own]):
            self.hub.made["1"] = made
            self.assertIsNone(self.why("r1", None, commits=len(made), **bot))
        # Unsigned, someone else's, amended by someone who signs, and one of someone else among its own.
        for made in ([(checker.DEPENDABOT, checker.GITHUB, False)], [("person", checker.GITHUB, True)],
                     [(checker.DEPENDABOT, "person", True)], [own, ("person", "person", True)]):
            self.hub.made["1"] = made
            self.assertIsNotNone(self.why("r1", None, commits=len(made), **bot), made)
        # More commits than are listed, and more than are read.
        self.hub.made["1"] = [own]
        self.assertIsNotNone(self.why("r1", None, commits=2, **bot))
        self.hub.made["1"] = [own] * 101
        self.assertIsNotNone(self.why("r1", None, commits=101, **bot))
        # Its name on the commits of someone else's pull request changes nothing.
        self.hub.made["1"] = [own]
        self.assertIsNotNone(self.why("r1", None))

    def test_a_promotion_needs_a_record_only_for_what_dev_does_not_have(self) -> None:
        promotion = {"base": "main", "branch": "promote/2026-12-29"}
        self.hub.commit("dev5", "dev2", web="7")
        self.hub.branches["dev"] = sha("dev5")
        self.assertIsNone(self.why("dev2", None, **promotion))
        self.assertIsNotNone(self.why("dev2", None, base="main"))
        self.assertIsNotNone(self.why("r1", None, branch="promote/2026-12-29"))
        self.hub.commit("fixed", "dev2", web="2b")
        self.assertIn("(web)", self.why("fixed", None, **promotion))
        self.assertIsNone(self.why("fixed", record("fixed"), **promotion))

    def run_main(self, *words: str) -> tuple[int, str]:
        output = io.StringIO()
        argv = ["check_review_record.py", "--repo", REPO, *words]
        with mock.patch.object(sys, "argv", argv), contextlib.redirect_stdout(output):
            return checker.main(), output.getvalue()

    def test_the_failure_says_what_to_write_and_run(self) -> None:
        self.hub.pull(7, "r1", None)
        with mock.patch.dict("os.environ", {"GITHUB_RUN_ID": "42"}):
            status, output = self.run_main("--pr", "7")
        self.assertEqual(status, 1)
        self.assertTrue(output.startswith("::error::#7: it changes .github/ (ci)"), output)
        self.assertIn(checker.FORM, output)
        self.assertIn("gh run rerun 42 --failed", output)
        self.assertEqual(output.count("\n"), 1)

    def test_a_record_that_holds_passes(self) -> None:
        self.hub.pull(7, "r1", record("r1"))
        self.assertEqual(self.run_main("--pr", "7"), (0, "#7: no review record is missing.\n"))


class ApiTest(unittest.TestCase):
    def ask(self, *answers: tuple[int, str, str]):
        """`api` with these answers of `gh` in turn (exit status, output, message), and its waits."""
        runs = [subprocess.CompletedProcess(["gh"], *answer) for answer in answers]
        with (mock.patch.object(checker.subprocess, "run", side_effect=runs) as run,
              mock.patch.object(checker.time, "sleep") as sleep,
              contextlib.redirect_stdout(io.StringIO())):
            try:
                return checker.api("path"), [call.args[0] for call in sleep.call_args_list]
            finally:
                self.assertEqual(run.call_count, len(answers))

    def test_an_error_of_the_service_is_tried_again(self) -> None:
        error = (1, "", "gh: Server Error (HTTP 502)")
        self.assertEqual(self.ask(error, error, (0, '{"a": 1}', "")), ({"a": 1}, [5, 15]))
        with self.assertRaises(subprocess.CalledProcessError):
            self.ask(error, error, error, error)

    def test_what_does_not_exist_is_not_asked_for_again(self) -> None:
        for status in (404, 422):
            with self.assertRaises(LookupError):
                self.ask((1, "", f"gh: No commit found (HTTP {status})"))


if __name__ == "__main__":
    unittest.main()
