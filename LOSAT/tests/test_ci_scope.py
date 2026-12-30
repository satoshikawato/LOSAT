#!/usr/bin/env python3
"""Tests of ci_scope.py, and its lists against the paths that the crate's Rust files name."""
from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import ci_scope  # noqa: E402

REPO = ci_scope.REPO
EVERYTHING = (True, ["lib", "rest"])
NOTHING = (False, [])


class ScopeTests(unittest.TestCase):
    def test_documents_alone_need_no_cargo_job(self):
        for paths in (["docs/release/v0.2.0-changes.md"],
                      ["LOSAT/README.md", "docs/manual/src/installation.md", "packaging/bioconda/README.md"],
                      ["README.md", "changelog.d/x.md", "docs/decisions/LINE_IDS.d/1.md", "docs/assets/logo.svg"],
                      ["web/app/tests/e2e/search.spec.ts", "web/deploy/engine.mjs", "web/AGENTS.md"]):
            self.assertEqual(ci_scope.scope(paths), NOTHING, paths)

    def test_a_file_that_unit_tests_read_needs_them_alone(self):
        for path in (*ci_scope.READ_MARKDOWN, "web/app/src/ui/AppView.vue", "web/packages/losat/src/index.ts"):
            self.assertEqual(ci_scope.scope([path, "docs/README.md"]), (False, ["lib"]), path)
        self.assertEqual(ci_scope.scope(["web/adapter/src/run.rs"]), (True, ["lib"]))
        self.assertEqual(ci_scope.scope(["web/adapter/Cargo.lock"]), (True, []))

    def test_every_other_file_needs_every_job(self):
        for path in ("LOSAT/src/lib.rs", "LOSAT/Cargo.lock", "LOSAT/tests/fasta/x.fa", "LOSAT/tests/ci_scope.py",
                     ".github/workflows/ci.yml", "docs/evidence/a/b.tsv", "packaging/bioconda/meta.yaml.template",
                     "python/src/lib.rs", "scripts/x.py", "tests/test_x.py", "deny.toml", "rust-toolchain.toml",
                     "a_new_top_level_file", "docsx/a.txt"):
            self.assertEqual(ci_scope.scope([path]), EVERYTHING, path)
            self.assertEqual(ci_scope.scope(["README.md", "web/app/src/main.ts", path]), EVERYTHING, path)

    def test_outputs_are_the_matrices_of_the_jobs(self):
        self.assertEqual(ci_scope.outputs(False, [], False),
                         {"cargo": "false", "parts": "[]", "shards": "[]", "workflows": "false"})
        every = ci_scope.outputs(True, ["lib", "rest"], True)
        self.assertEqual((every["cargo"], json.loads(every["parts"]), every["workflows"]), ("true", ["lib", "rest"], "true"))
        self.assertEqual([(row["part"], row["shard"], row["shards"]) for row in json.loads(every["shards"])],
                         [("lib", 1, 2), ("lib", 2, 2), ("rest", 1, 4), ("rest", 2, 4), ("rest", 3, 4), ("rest", 4, 4)])


class MergeCommitTests(unittest.TestCase):
    def git(self, *words: str) -> str:
        return subprocess.check_output(
            ["git", "-c", "user.name=t", "-c", "user.email=t@example.invalid", "-c", "commit.gpgsign=false", *words],
            cwd=self.repo, text=True, stderr=subprocess.DEVNULL).strip()

    def commit(self, **files: str) -> None:
        for name, text in files.items():
            (self.repo / name.replace("__", ".")).write_text(text)
        self.git("add", "-A")
        self.git("commit", "-q", "-m", "c")

    def test_the_paths_are_the_pull_requests_own(self):
        with tempfile.TemporaryDirectory() as directory:
            self.repo = Path(directory)
            self.git("init", "-q", "-b", "dev")
            self.commit(a__rs="a\n" * 50, b__md="b\n")
            self.git("checkout", "-q", "-b", "work")
            self.git("mv", "a.rs", "moved.md")
            self.commit(b__md="b2\n", **{"é__md": "e\n"})
            self.git("checkout", "-q", "dev")
            self.commit(others__rs="merged by another pull request since\n")
            with self.assertRaises(SystemExit):
                ci_scope.merge_commit_paths(self.repo)
            self.git("merge", "-q", "--no-ff", "--no-edit", "work")
            # Not others.rs; the old path of the moved file too; a name that is not ASCII as it is.
            self.assertEqual(sorted(ci_scope.merge_commit_paths(self.repo)), ["a.rs", "b.md", "moved.md", "é.md"])


class RustReadsTests(unittest.TestCase):
    """A path outside LOSAT/ that a Rust file of the crate names selects the part that file is tested in."""

    # A string literal such as "docs/x", "/../docs/x" or "{}/../docs/x" of a directory that ci_scope.py lists.
    LITERAL = re.compile(r'"(?:\{\})?/?(?:\.\./)*((?:docs|web|changelog\.d)/[^"\s{}]*|[^"\s{}/]+\.md)"')

    def test_the_lists_hold_every_named_path(self):
        tracked = subprocess.check_output(["git", "ls-files", "-z"], cwd=REPO, text=True).split("\0")
        listed = [path for path in tracked if path.startswith(("docs/", "web/", "changelog.d/")) or "/" not in path]
        named, missed = set(), []
        for source in tracked:
            if not source.endswith(".rs") or not source.startswith("LOSAT/"):
                continue
            part = "lib" if source.startswith("LOSAT/src/") else "rest"
            for line in (REPO / source).read_text(errors="replace").splitlines():
                if line.lstrip().startswith("//"):
                    continue
                for name in self.LITERAL.findall(line):
                    # The file itself, or the files under a directory (Markdown there is not what a test names).
                    files = [name] if name in listed else [
                        path for path in listed if path.startswith(name.rstrip("/") + "/") and not path.endswith(".md")]
                    if files:
                        named.add((part, name))
                    missed += [f"{source}: {name}: {path} does not select {part}"
                               for path in files if part not in ci_scope.scope([path])[1]]
        self.assertEqual(missed, [])
        # The search finds what is known to be there.
        for known in (("lib", "docs/manual/src/refusals.md"), ("lib", "docs/agents/diagnostics.md"),
                      ("lib", "web/app/src"), ("lib", "web/packages"), ("lib", "web/adapter/src")):
            self.assertIn(known, named)
        self.assertTrue(any(part == "rest" and name.startswith("docs/evidence/") for part, name in named))


class PullRequestLimitTests(unittest.TestCase):
    """Each long job of a pull request waits in one of five slots (the comment above `jobs` in ci.yml)."""

    # Jobs that take no slot: under about two minutes, or only for a run by hand or a push; and `walk`, which
    # runs only in a ready pull request that changes the walk itself (the workflow it calls has its own group).
    SHORT = {"ci.yml": {"scope", "public-api", "semver-checks", "workflow-codeql", "review-record", "rust"},
             "web.yml": {"changes", "deploy-tools", "engine-archive", "site-from-archive", "platform-native",
                         "platforms", "result", "walk"}}
    # The job that gives the slot, and the gate that fails when it does (a skipped job passes a ruleset).
    FIRST = {"ci.yml": ("scope", "rust"), "web.yml": ("changes", "result")}
    # The keys of each matrix: a group without one of them would run the jobs of a run one after the other.
    MATRIX = {"rust-tests": ["part"], "rust-tests-run": ["part", "shard"],
              "app": ["project"], "browser-engine": ["project", "shard"]}
    STEP = """      - id: slot
        run: |
          if [ "$GITHUB_EVENT_NAME" = pull_request ] && [ "$GITHUB_BASE_REF" != main ]; then
            slot=$(( GITHUB_RUN_NUMBER % 5 ))
          else
            slot="run-$GITHUB_RUN_ID"
          fi
          echo "slot=$slot" >> "$GITHUB_OUTPUT"
"""

    def test_each_long_job_waits_in_a_slot(self):
        for name, short in self.SHORT.items():
            text = (REPO / ".github/workflows" / name).read_text()
            parts = re.split(r"^  ([\w-]+):.*\n", text.split("\njobs:\n", 1)[1], flags=re.M)
            jobs = dict(zip(parts[1::2], parts[2::2]))
            self.assertLessEqual(short, set(jobs))
            first, gate = self.FIRST[name]
            self.assertIn("      slot: ${{ steps.slot.outputs.slot }}\n", jobs[first])
            self.assertIn(self.STEP, jobs[first])
            self.assertTrue(re.search(rf"^    needs: \[{first}[],]", jobs[gate], re.M))
            for job, body in jobs.items():
                with self.subTest(workflow=name, job=job):
                    if job in short:
                        self.assertNotIn("\n    concurrency:", "\n" + body)
                        continue
                    keys = "".join(f"-${{{{ matrix.{key} }}}}" for key in self.MATRIX.get(job, []))
                    self.assertIn(f"    concurrency:\n      group: pr-limit-{name[:-4]}-{job}{keys}-"
                                  f"${{{{ needs.{first}.outputs.slot || github.run_id }}}}\n      queue: max\n", body)
                    self.assertEqual(job in self.MATRIX, "\n      matrix:\n" in body)
                    self.assertTrue(re.search(rf"^    needs: \[{first}[],]", body, re.M))


if __name__ == "__main__":
    unittest.main()
