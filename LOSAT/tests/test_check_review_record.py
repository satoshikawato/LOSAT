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
        self.authors: dict[str, tuple[str, bool]] = {}

    def commit(self, name: str, parents: str, **files: str) -> None:
        """A commit: its first parent's files with these on top (an empty text deletes one)."""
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
            return {"tree": [{"path": ".github", "type": "tree", "sha": f"tree-{match[1]}"},
                             {"path": "README.md", "type": "blob", "sha": "x"}]}
        if match := re.fullmatch(r"git/trees/tree-([0-9a-f]{40})\?recursive=1", path):
            files = self.commits[match[1]][1]
            return {"truncated": False, "tree": [
                {"path": name, "type": "blob", "mode": "100644", "sha": text} for name, text in files.items()]}
        if match := re.fullmatch(r"compare/(.+)\.\.\.([0-9a-f]{40})\?per_page=1&page=2", path):
            base, head = self.branches.get(match[1], match[1]), match[2]
            if base not in self.commits or head not in self.commits:
                raise LookupError(path)
            of_base, of_head = self.ancestors(base), self.ancestors(head)
            merge_base = next(commit for commit in of_head if commit in of_base)
            status = "identical" if base == head else "ahead" if merge_base == base else "diverged"
            return {"status": status, "merge_base_commit": {"sha": merge_base}}
        if match := re.fullmatch(r"pulls/(\d+)", path):
            return self.pulls[int(match[1])]
        if match := re.fullmatch(r"pulls/(\d+)/commits\?per_page=100", path):
            return [{"author": {"login": login}, "commit": {"verification": {"verified": verified}}}
                    for login, verified in self.authors[match[1]]]
        if match := re.fullmatch(r"pulls\?state=open&head=owner:(.+)&per_page=100", path):
            return [pull for pull in self.pulls.values() if pull["head"]["ref"] == match[1]]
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

    def why(self, head: str, body: str | None, **pull: str) -> str | None:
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

    def test_a_pull_request_into_another_branch_needs_none(self) -> None:
        self.assertIsNone(self.why("r1", None, base="feature"))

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
        self.assertEqual(self.why("r1", record("gone")),
                         f"the commit of its review record, {sha('gone')}, is not in the repository")

    def test_dependabots_own_commits_need_no_record(self) -> None:
        bot = {"user": checker.DEPENDABOT}
        self.hub.authors["1"] = [(checker.DEPENDABOT, True)]
        self.assertIsNone(self.why("r1", None, **bot))
        for authors in ([(checker.DEPENDABOT, False)], [("person", True)]):
            self.hub.authors["1"] = authors
            self.assertIsNotNone(self.why("r1", None, **bot))
        # Its name on the commits of someone else's pull request changes nothing.
        self.hub.authors["1"] = [(checker.DEPENDABOT, True)]
        self.assertIsNotNone(self.why("r1", None))

    def test_a_promotion_needs_a_record_only_for_what_dev_does_not_have(self) -> None:
        promotion = {"base": "main", "branch": "promote/2026-12-29"}
        self.hub.commit("dev5", "dev2", web="7")
        self.hub.branches["dev"] = sha("dev5")
        self.assertIsNone(self.why("dev2", None, **promotion))
        self.assertIsNotNone(self.why("dev2", None, base="main"))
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

    def test_a_branch_stands_for_its_open_pull_requests(self) -> None:
        self.assertEqual(self.run_main("--branch", "work"), (0, "work has no open pull request.\n"))
        self.hub.pull(7, "r1", record("r1"))
        self.assertEqual(self.run_main("--branch", "work"), (0, "#7: no review record is missing.\n"))
        self.hub.pull(8, "r1", None, base="main")
        self.assertEqual(self.run_main("--branch", "work")[0], 1)


if __name__ == "__main__":
    unittest.main()
