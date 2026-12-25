#!/usr/bin/env python3
"""Which jobs of ci.yml a pull request needs, from the files it changes.

No NCBI counterpart: this selects LOSAT's own CI jobs.

ci.yml built and ran every Rust test for a pull request that changes one Markdown file (#2237: about
90 of its 99 job-minutes). Cargo reads no such file, so its result cannot change. A changed file is
one of these:

- a file that no Rust code, no test and no cargo command reads: Markdown other than READ_MARKDOWN,
  changelog fragments, docs/ other than docs/evidence/ (test data), and web/ other than the
  directories below. It needs none of the jobs selected here;
- a file that only the crate's unit tests read (UNIT_TEST_INPUTS: for example
  `source_scans_tests.rs` reads the texts of LOSAT Web). It needs the part `lib`;
- any other file: every job. A new kind of file is therefore tested in full until it is listed here.

The source checks of the job `rust lint` (Python, no build) run on every pull request, as they read
the documents too. Pushes to dev and main and runs by hand take every job (--all), so a file that a
test reads and that this file does not know is seen on dev, which dev-head.yml tests every four hours.
test_ci_scope.py compares the lists with the paths that the crate's Rust files name.

Usage (the lines are for $GITHUB_OUTPUT):
  ci_scope.py --all
  ci_scope.py --merge-commit     the files of HEAD, a pull request's merge commit, against its first parent
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

# The parts of `cargo test` (ci.yml, job `rust-tests`) and the shards that run each.
SHARDS = {"lib": 2, "rest": 4}

# Markdown that unit tests read: `dispatch/core_tests/cli_manual_refusals.rs`, `xswitch_tests.rs` and
# `xdiag_tests.rs`.
READ_MARKDOWN = frozenset({"docs/manual/src/refusals.md", "docs/agents/diagnostics.md"})
# Read by `source_scans_tests.rs` (NCBI's words in LOSAT's texts).
UNIT_TEST_INPUTS = ("web/app/src/", "web/packages/", "web/adapter/src/")
# `cargo deny` of the job `rust lint` reads the adapter's manifest and lock file.
CARGO_INPUTS = ("web/adapter/",)
NOT_READ = ("changelog.d/", "docs/", "web/")
TEST_DATA = ("docs/evidence/",)


def scope(paths: list[str]) -> tuple[bool, list[str]]:
    """Whether the cargo commands other than the tests are needed, and the parts of `cargo test`."""
    cargo, parts = False, set()
    for path in paths:
        if path in READ_MARKDOWN:
            parts.add("lib")
        elif path.endswith(".md"):
            continue
        elif path.startswith(NOT_READ) and not path.startswith(TEST_DATA):
            if path.startswith(UNIT_TEST_INPUTS):
                parts.add("lib")
            if path.startswith(CARGO_INPUTS):
                cargo = True
        else:
            return True, list(SHARDS)
    return cargo, [part for part in SHARDS if part in parts]


def merge_commit_paths(repo: Path = REPO) -> list[str]:
    """The paths a pull request changes: its merge commit against the first parent, the base branch.

    `github.event.pull_request.base.sha` is not that parent: it stays at an older commit of the base
    branch, so that a diff against it also holds what others merged since (#2227 changed 2 files and
    was seen to change 12). Without rename detection a moved file counts at its old path too.
    """
    def git(*words: str) -> str:
        return subprocess.check_output(["git", "-c", "core.quotePath=false", *words], cwd=repo, text=True)

    parents = git("rev-list", "--parents", "-n", "1", "HEAD").split()[1:]
    if len(parents) != 2:
        raise SystemExit(f"HEAD has {len(parents)} parents: --merge-commit needs a pull request's merge commit")
    return [path for path in git("diff", "--name-only", "--no-renames", "-z", parents[0], "HEAD").split("\0") if path]


def outputs(cargo: bool, parts: list[str], workflows: bool) -> dict[str, str]:
    shards = [{"part": part, "shard": shard, "shards": SHARDS[part]}
              for part in parts for shard in range(1, SHARDS[part] + 1)]
    return {"cargo": json.dumps(cargo), "parts": json.dumps(parts), "shards": json.dumps(shards),
            "workflows": json.dumps(workflows)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--all", action="store_true", help="every job")
    group.add_argument("--merge-commit", action="store_true", help="the jobs for the files HEAD changes")
    args = parser.parse_args()
    if args.all:
        # `workflows` starts the CodeQL scan of a pull request that changes .github/; codeql.yml scans pushes.
        cargo, parts, workflows = True, list(SHARDS), False
    else:
        paths = merge_commit_paths()
        cargo, parts = scope(paths)
        workflows = any(path.startswith(".github/") for path in paths)
    for name, value in outputs(cargo, parts, workflows).items():
        print(f"{name}={value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
