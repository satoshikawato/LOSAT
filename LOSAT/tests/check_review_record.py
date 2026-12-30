#!/usr/bin/env python3
"""Fail when a pull request that changes .github/ has no record of its review.

No NCBI counterpart: this checks LOSAT's own pull requests.

Of 20 pull requests that changed .github/ and were merged into dev from 2026-12-12 to 12-25
(Dependabot's and merges of main left out), 10 showed no review anywhere, and one was merged before
the findings of its review were fixed (#2135, repaired by #2137). A maintainer who marks such a pull
request ready could not see whether it had been reviewed. So a pull request that changes .github/
needs this line in its description (Owner, 2026-12-26):

  Review record: <full SHA of the reviewed commit>, 0 open findings

The line is written after a review by someone other than the author of the change. The check reads
that the record is there, not how good the review was:
- The last such line counts, outside HTML comments and fenced or indented code blocks. Any number of
  findings but 0 fails. Fences are read line by line, not as Markdown: a record in a fenced block of a
  list whose lines are not aligned may count.
- The commit is the pull request's head or an ancestor of it, and the pull request's change of
  .github/ (merge base with the base branch against the commit, file by file) is the same at both.
  Pushes of other files and merges of the base branch keep the record. A merge that brings a change
  of the base to a file which the pull request changes too does not: nobody reviewed the result. Nor
  does a rebase, which leaves the reviewed commit out of the branch.
  auto-merge-recheck.yml compares in the same way (it checks nothing out, so it has its own copy).
- A pull request into a branch other than main is compared with dev, also when it goes into a third
  branch: when its base becomes dev later (GitHub does that when the third branch is deleted), its
  checks do not run again.

No record is needed for:
- Dependabot's pull requests with only its own commits, as GitHub signed them (version updates of
  actions). Dependabot rewrites the description at each rebase, so a record would not stay. With a
  commit that anyone else made or amended, the pull request needs one.
- a file that a promotion (`promote/<date>` into main) takes from dev as it is there.

The description is read when the check runs. After the line is added, run the failed jobs of the run
again (`gh run rerun <run> --failed`, once the run has ended); the tests are not repeated.

Usage: check_review_record.py --repo OWNER/NAME --pr NUMBER
It reads GitHub through `gh api` (GH_TOKEN). Exit status 0 when no record is missing, 1 otherwise.
"""

from __future__ import annotations

import argparse
import functools
import json
import os
import re
import subprocess
import sys
import time
from urllib.parse import quote

DEPENDABOT = "dependabot[bot]"
GITHUB = "web-flow"  # the committer of the commits that GitHub makes, Dependabot's included
WAITS = (5, 15, 45, None)  # seconds after each failed try of a call
FORM = "Review record: <full SHA of the reviewed commit>, 0 open findings"
RECORD = re.compile(r" {0,3}(?:[-*] )?Review record: `?([0-9a-f]{40})`?, (\d+) open findings?\.?")
COMMENT = re.compile(r"<!--.*?(?:-->|\Z)", re.DOTALL)
# The first line of a fenced code block, also as the first line of a list item.
FENCE = re.compile(r"( {0,3}(?:(?:[-*+]|\d+[.)]) +)*)(?:(`{3,})[^`]*|(~{3,}).*)")

# The files that a branch changes: path to (mode and blob at the merge base, at the commit).
Change = dict[str, tuple[object, object]]


def api(path: str):
    """The answer of a GET call. A commit or a comparison that does not exist raises LookupError."""
    for wait in WAITS:
        run = subprocess.run(["gh", "api", path], capture_output=True, text=True)
        if run.returncode == 0:
            return json.loads(run.stdout)
        print(f"gh api {path}: {run.stderr.strip()}", flush=True)
        if "(HTTP 404)" in run.stderr or "(HTTP 422)" in run.stderr:
            raise LookupError(path)
        if wait is None:
            run.check_returncode()
        time.sleep(wait)


@functools.lru_cache(maxsize=None)
def github_files(repo: str, commit: str) -> dict[str, tuple[str, str]]:
    """Mode and blob of every file under .github/ at a commit."""
    root = api(f"repos/{repo}/git/trees/{commit}")["tree"]
    tree = next((e["sha"] for e in root if e["path"] == ".github" and e["type"] == "tree"), None)
    if tree is None:
        return {}
    listing = api(f"repos/{repo}/git/trees/{tree}?recursive=1")
    if listing["truncated"]:
        raise RuntimeError(f"the file list of .github at {commit} is truncated")
    return {e["path"]: (e["mode"], e["sha"]) for e in listing["tree"] if e["type"] != "tree"}


def compare(repo: str, base: str, head: str) -> dict:
    # The list of changed files, which can be long, is on page 1 only.
    return api(f"repos/{repo}/compare/{quote(base, safe='')}...{head}?per_page=1&page=2")


def own_change(repo: str, base: str, commit: str) -> Change:
    """What the branch of a commit changes under .github/ since it left the base branch."""
    before = github_files(repo, compare(repo, base, commit)["merge_base_commit"]["sha"])
    after = github_files(repo, commit)
    paths = before.keys() | after.keys()
    return {p: (before.get(p), after.get(p)) for p in paths if before.get(p) != after.get(p)}


def change_to_review(repo: str, pull: dict, commit: str) -> Change:
    """What the pull request changes under .github/ at a commit; a promotion, what it changes of dev's files."""
    base = "main" if pull["base"]["ref"] == "main" else "dev"
    own = own_change(repo, base, commit)
    if own and base == "main" and pull["head"]["ref"].startswith("promote/"):
        own = {path: own[path] for path in own.keys() & own_change(repo, "dev", commit).keys()}
    return own


def last_record(description: str) -> tuple[str, int] | None:
    """The commit and the number of open findings of the last record in a description."""
    last, end = None, None  # end: what closes the fenced code block that is open
    for line in COMMENT.sub("", description.replace("\r\n", "\n")).split("\n"):
        if end is not None:
            if end.fullmatch(line):
                end = None
        elif fence := FENCE.fullmatch(line):
            marks = fence[2] or fence[3]
            end = re.compile(rf" {{0,{len(fence[1]) + 3}}}{marks}{marks[0]}*[ \t]*")
        elif record := RECORD.fullmatch(line.rstrip()):
            last = record[1], int(record[2])
    return last


def only_dependabot(repo: str, pull: dict) -> bool:
    """Whether Dependabot opened the pull request and made each of its commits, signed by GitHub."""
    # The API lists at most 250 commits of a pull request; Dependabot's have one or a few.
    if pull["user"]["login"] != DEPENDABOT or pull["commits"] > 100:
        return False
    commits = api(f"repos/{repo}/pulls/{pull['number']}/commits?per_page=100")
    return len(commits) == pull["commits"] and all(
        (commit["author"] or {}).get("login") == DEPENDABOT
        and (commit["committer"] or {}).get("login") == GITHUB
        and commit["commit"]["verification"]["verified"]
        for commit in commits
    )


def problem(repo: str, pull: dict) -> str | None:
    """Why the pull request's review record does not hold, or None."""
    head = pull["head"]["sha"]
    own = change_to_review(repo, pull, head)
    if not own or only_dependabot(repo, pull):
        return None
    changes = f"it changes .github/ ({', '.join(sorted(own))})"
    record = last_record(pull["body"] or "")
    if record is None:
        return f"{changes} and its description has no review record"
    reviewed, findings = record
    if findings:
        return f"{changes} and its review record has {findings} open finding(s)"
    try:
        if compare(repo, reviewed, head)["status"] not in ("ahead", "identical"):
            return f"the commit of its review record, {reviewed}, is not in its branch"
        then = change_to_review(repo, pull, reviewed)
    except LookupError:
        return f"the commit of its review record, {reviewed}, is not in the repository"
    # A file that the branch no longer changes is another change when the branch took its own back, and
    # is not when the base has the same file now.
    files = github_files(repo, head)
    taken_back = {path for path in then.keys() - own.keys() if files.get(path) != then[path][1]}
    since = sorted({path for path in own if own[path] != then.get(path)} | taken_back)
    if since:
        return f"its change of .github/ is not the one reviewed at {reviewed} ({', '.join(since)})"
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repo", required=True, metavar="OWNER/NAME")
    parser.add_argument("--pr", required=True, type=int, metavar="NUMBER")
    args = parser.parse_args()
    why = problem(args.repo, api(f"repos/{args.repo}/pulls/{args.pr}"))
    if why is None:
        print(f"#{args.pr}: no review record is missing.")
        return 0
    run = os.environ.get("GITHUB_RUN_ID", "<run>")
    print(
        f"::error::#{args.pr}: {why}. After a review that leaves no finding open, put this line into the "
        f"description: {FORM}. Then run the failed jobs again: gh run rerun {run} --failed "
        "(CONTRIBUTING.md, Branches and auto-merge)"
    )
    return 1


if __name__ == "__main__":
    sys.exit(main())
