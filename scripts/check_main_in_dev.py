#!/usr/bin/env python3
"""Fail when `main` has held a change for longer than a day that `dev` does not have.

No NCBI counterpart: this checks LOSAT's own branches, not ported behavior.

`dev` is the integration branch and reaches `main` in a weekly promotion. A change may go to `main`
first (CONTRIBUTING.md, "Changes that go to `main` first"); whoever merged it there then merges
`main` into `dev` within a day, so that the next promotion has nothing to resolve. After v0.2.0 that
was not done: 21 pull requests went into `main` in four days, and on 2026-12-26 a merge of `main`
into `dev` conflicted in 77 files, where a merge after each pull request would have conflicted in
none for 9 of the 21 and in 39 at most.

A commit of `main` (first parent: one pull request each) counts as missing when it is not an ancestor
of `dev`. A cherry-pick or a second pull request with the same change does not count as having it: it
leaves the two histories apart, which is what conflicts later. A promotion is not missing: its commit
on `main` has the files of the commit of `dev` that it promoted (the newest one that both have), so
nothing is to be brought back. The same files as any other commit of `dev` prove nothing: a port has
the files of the work branch that it carries over when that branch began at the promoted commit.

Only commit objects are read, so a clone without trees or files (`git fetch --filter=tree:0`) is
enough; a shallow clone is not.

Usage:
  check_main_in_dev.py [--root .] [--main origin/main] [--dev origin/dev] [--max-hours 24]

Exit status: 0 nothing is overdue, 1 something is, 2 the branches could not be read.
"""

from __future__ import annotations

import argparse
import datetime
import os
import re
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

RULE = 'CONTRIBUTING.md, "Changes that go to `main` first"'
MAX_HOURS = 24.0
# The subject that GitHub gives the merge commit of a pull request.
PULL_REQUEST = re.compile(r"Merge pull request #(\d+) from [^/\s]+/(\S+)")
JST = datetime.timezone(datetime.timedelta(hours=9), "JST")


class GitError(Exception):
    """The branches could not be read."""


@dataclass(frozen=True)
class Missing:
    """A commit of `main` that `dev` does not have."""

    sha: str
    merged: int
    subject: str

    def hours(self, now: float) -> float:
        return (now - self.merged) / 3600

    def text(self, now: float) -> str:
        found = PULL_REQUEST.match(self.subject)
        name = f"#{found[1]} (branch {found[2]})" if found else f"{self.sha[:10]} ({self.subject})"
        when = datetime.datetime.fromtimestamp(self.merged, JST).strftime("%Y-%m-%d %H:%M JST")
        return f"{name}, on main since {when} ({self.hours(now):.0f} h)"


def git(root: Path, *args: str) -> str:
    done = subprocess.run(["git", "-C", str(root), *args], capture_output=True)
    if done.returncode != 0:
        raise GitError(f"git {' '.join(args)}: {done.stderr.decode('utf-8', 'replace').strip()}")
    return done.stdout.decode("utf-8", "replace")


def is_promotion(root: Path, sha: str, tree: str, dev: str) -> bool:
    """Whether the commit has the files of the commit of `dev` that it brought to `main`."""
    promoted = git(root, "merge-base", "--all", sha, dev).split()
    return bool(promoted) and tree in git(root, "log", "--no-walk", "--format=%T", *promoted).split()


def missing(root: Path, main: str, dev: str) -> list[Missing]:
    """The commits of `main` that `dev` does not have, oldest first."""
    if git(root, "rev-parse", "--is-shallow-repository").strip() == "true":
        raise GitError("the clone is shallow, so the common history of the branches is not known")
    listed = git(root, "log", "--first-parent", "--reverse", "--format=%H%x00%T%x00%ct%x00%s", main, f"^{dev}")
    # Not splitlines(): it also splits at what a subject may hold: U+2028, a carriage return.
    rows = [line.split("\0", 3) for line in listed.split("\n") if line]
    return [
        Missing(sha, int(merged), subject)
        for sha, tree, merged, subject in rows
        if not is_promotion(root, sha, tree, dev)
    ]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--main", default="origin/main")
    parser.add_argument("--dev", default="origin/dev")
    parser.add_argument("--max-hours", type=float, default=MAX_HOURS)
    args = parser.parse_args(argv)
    now = time.time()
    error = "::error::" if os.environ.get("GITHUB_ACTIONS") == "true" else "error: "
    try:
        rows = missing(args.root, args.main, args.dev)
    except GitError as failure:
        print(f"{error}{failure}")
        return 2
    overdue = [row for row in rows if row.hours(now) > args.max_hours]
    for row in rows:
        if row not in overdue:
            print(f"to merge into dev within {args.max_hours:g} h of its merge: {row.text(now)}")
    for row in overdue:
        print(f"{error}dev does not have {row.text(now)}")
    if overdue:
        print(f"{len(overdue)} change(s) of {args.main} are overdue: merge {args.main} into dev ({RULE}).")
        return 1
    print(f"dev has every change of {args.main} that is older than {args.max_hours:g} h.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
