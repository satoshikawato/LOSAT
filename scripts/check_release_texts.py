#!/usr/bin/env python3
"""Fail when `main`'s texts disagree with the newest release, or a release's tag is not annotated.

No NCBI counterpart: this checks LOSAT's own release records, not ported behavior.

After v0.2.0 was published (2026-12-22), `main` said for a day that nothing was tagged, SECURITY.md
called v0.2.0 unreleased, and CHANGELOG.md gave the release another date; and v0.2.0 is a lightweight
tag, which has no tagger, date or message of its own, where v0.1.0 is annotated. RELEASE.md
("Release checklist") lists the texts that carry a version, and who writes each.

The newest release is the published GitHub release, neither draft nor prerelease, with the highest
version `vX.Y.Z`; its date is the day of its publication in Japan, the maintainer's day. Checked on
the branch given by --ref (the files are read from Git, not from the working tree):

- every tag `v*` is annotated, except those of LIGHTWEIGHT;
- docs/release/<tag>.md: the line `Status:` says that the release is published, with its date, its
  tag and its commit on `main` (the tag's commit, or that commit's parent when the tag is on a
  release source, a child of `main`'s commit);
- CHANGELOG.md has the section `## [<tag>] - <date>`;
- every file that gives a package's version gives the one of LOSAT/Cargo.toml, which is the
  release's or, while the next release is prepared, a higher one;
- SECURITY.md, the first section of CHANGELOG.md, README.md, the manual and the packages' READMEs
  name the release's version, or the one being prepared.

Usage:
  check_release_texts.py [--root .] [--ref origin/main] [--repository OWNER/NAME]
                         [--release TAG --date YYYY-MM-DD]
      `gh` reads the newest release (GH_TOKEN in a workflow); --release and --date give it instead
  check_release_texts.py --new-tag TAG [--root .] [--ref origin/main]
      before a new tag is pushed: the local tag is annotated, carries the version of LOSAT/Cargo.toml
      and is on a commit of `main` or on a child of one. A pushed tag `v*` can be neither moved nor
      deleted (the repository's ruleset "release tags")

Exit status: 0 agreement, 1 a disagreement, 2 the release or the repository could not be read.
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Sequence

REPOSITORY = "satoshikawato/LOSAT"
# The one release whose tag is lightweight. It stays: a pushed tag is not moved.
LIGHTWEIGHT = frozenset({"v0.2.0"})
VERSION = r"\d+\.\d+\.\d+"
RELEASE_TAG = re.compile(rf"v({VERSION})")
JST = datetime.timezone(datetime.timedelta(hours=9), "JST")

MANIFEST = "LOSAT/Cargo.toml"
# The other files that give a package's version: the version is the pattern's group.
PACKAGES = (
    ("python/Cargo.toml", rf'^version = "({VERSION})"'),
    ("CITATION.cff", rf"^version: ({VERSION})$"),
    ("web/packages/losat/package.json", rf'^  "version": "({VERSION})"'),
    ("web/app/package.json", rf'^    "losat": "({VERSION})"'),
    ("packaging/bioconda/meta.yaml.template", rf'set version = "({VERSION})"'),
)
# The pages that users read, and how a page names the current release: an archive, the crate, the
# program's own version line, or a link to a file of the release's tag.
PAGES = ("README.md", "docs/manual/src", "python/README.md", "web/packages/losat/README.md")
CURRENT = re.compile(
    rf"LOSAT-({VERSION})-|losat-({VERSION})\.crate|\(LOSAT ({VERSION})\)|`losat ({VERSION})`"
    rf"|satoshikawato/LOSAT/(?:blob|tree)/v({VERSION})/"
)
# The page that must name the release's archives, whatever else changes.
INSTALLATION = "docs/manual/src/installation.md"


class ReadError(Exception):
    """The release or the repository could not be read."""


def run(command: list[str]) -> str:
    try:
        done = subprocess.run(command, capture_output=True, text=True)
    except OSError as failure:
        raise ReadError(f"{command[0]}: {failure}") from failure
    if done.returncode != 0:
        raise ReadError(f"{' '.join(command)}: {done.stderr.strip()}")
    return done.stdout


def key(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


class Repository:
    def __init__(self, root: Path, ref: str) -> None:
        self.root, self.ref = root, ref

    def git(self, *args: str) -> str:
        return run(["git", "-C", str(self.root), *args])

    def file(self, path: str) -> str:
        return self.git("show", f"{self.ref}:{path}")

    def files(self, *paths: str) -> list[str]:
        return self.git("ls-tree", "-r", "--name-only", "-z", self.ref, "--", *paths).split("\0")[:-1]

    def object_type(self, tag: str) -> str:
        return self.git("cat-file", "-t", f"refs/tags/{tag}").strip()

    def on_main(self, commit: str) -> bool:
        return not self.git("rev-list", "--max-count=1", commit, f"^{self.ref}").strip()

    def released_commit(self, tag: str) -> str | None:
        """The commit of `main` that the tag releases: the tag's own, or its only parent."""
        commit, *parents = self.git("rev-list", "--parents", "--max-count=1", f"refs/tags/{tag}").split()
        if self.on_main(commit):
            return commit
        if len(parents) == 1 and self.on_main(parents[0]):
            return parents[0]
        return None


def newest_release(repository: str) -> tuple[str, str]:
    """The tag and the date of the newest published release."""
    listed = json.loads(run(["gh", "api", f"repos/{repository}/releases?per_page=100"]))
    published = [
        (key(found[1]), release["tag_name"], release["published_at"])
        for release in listed
        if not release["draft"] and not release["prerelease"]
        and (found := RELEASE_TAG.fullmatch(release["tag_name"]))
    ]
    if not published:
        raise ReadError(f"{repository} has no published release vX.Y.Z")
    _, tag, at = max(published)
    return tag, datetime.datetime.fromisoformat(at.replace("Z", "+00:00")).astimezone(JST).date().isoformat()


def tag_problems(repo: Repository) -> list[str]:
    return [
        f"tag {tag} is not annotated (git tag -a)"
        for tag in repo.git("tag", "--list", "v*").split()
        if tag not in LIGHTWEIGHT and repo.object_type(tag) != "tag"
    ]


def new_tag_problems(repo: Repository, tag: str) -> list[str]:
    found = RELEASE_TAG.fullmatch(tag)
    if not found:
        return [f"{tag} is not a release's tag vX.Y.Z"]
    problems = []
    if repo.object_type(tag) != "tag":
        problems.append(f"tag {tag} is not annotated (git tag -a)")
    if repo.released_commit(tag) is None:
        problems.append(f"tag {tag} is neither on a commit of {repo.ref} nor on a child of one")
    version = manifest_version(Repository(repo.root, f"refs/tags/{tag}"))
    if version != found[1]:
        problems.append(f"tag {tag} is on a commit whose {MANIFEST} has version {version}")
    return problems


def manifest_version(repo: Repository) -> str:
    found = re.search(rf'^version = "({VERSION})"', repo.file(MANIFEST), re.M)
    if not found:
        raise ReadError(f"{MANIFEST} has no version")
    return found[1]


def record_problems(repo: Repository, tag: str, date: str) -> list[str]:
    path = f"docs/release/{tag}.md"
    if not repo.files(path):
        return [f"{path} is missing"]
    status = next((line for line in repo.file(path).splitlines() if line.startswith("Status:")), None)
    if status is None:
        return [f"{path} has no line `Status:`"]
    problems = []
    if not re.search(rf"\bpublished\b.*\b{date}\b", status):
        problems.append(f"{path}: the status does not say `published ... {date}`")
    if tag not in status:
        problems.append(f"{path}: the status does not name the tag {tag}")
    commit = repo.released_commit(tag)
    if commit is None:
        problems.append(f"tag {tag} is neither on a commit of {repo.ref} nor on a child of one")
    elif commit not in status:
        problems.append(f"{path}: the status does not name the released commit {commit}")
    return problems


def changelog_problems(repo: Repository, tag: str, date: str, allowed: set[str]) -> list[str]:
    sections = re.findall(rf"^## \[v({VERSION})\] - (.+)$", repo.file("CHANGELOG.md"), re.M)
    problems = []
    dates = [when.strip() for version, when in sections if f"v{version}" == tag]
    if dates != [date]:
        problems.append(f"CHANGELOG.md: section [{tag}] has the date {', '.join(dates) or 'none'}, not {date}")
    if sections and sections[0][0] not in allowed:
        problems.append(f"CHANGELOG.md: the first section is v{sections[0][0]}, not {tag}")
    return problems


def security_problems(repo: Repository, tag: str, allowed: set[str]) -> list[str]:
    text = " ".join(repo.file("SECURITY.md").split())
    released = re.findall(rf"\bv({VERSION}) is published", text)
    lines = re.findall(r"currently `v(\d+\.\d+)\.x`", text)
    minors = {version.rpartition(".")[0] for version in allowed}
    problems = []
    if not released or set(released) - allowed:
        problems.append(f"SECURITY.md: `v... is published` names {', '.join(released) or 'no version'}, not {tag}")
    if not lines or set(lines) - minors:
        problems.append(f"SECURITY.md: the supported version is {', '.join(lines) or 'not given'}, not of {tag}")
    return problems


def package_problems(repo: Repository, version: str) -> list[str]:
    problems = []
    for path, pattern in PACKAGES:
        found = re.search(pattern, repo.file(path), re.M)
        if not found or found[1] != version:
            problems.append(f"{path}: version {found[1] if found else 'not found'}, but {MANIFEST} has {version}")
    return problems


def page_problems(repo: Repository, tag: str, allowed: set[str]) -> list[str]:
    problems, archives = [], False
    for path in repo.files(*PAGES):
        if not path.endswith(".md"):
            continue
        for number, line in enumerate(repo.file(path).splitlines(), 1):
            for found in CURRENT.finditer(line):
                version = found[found.lastindex or 0]
                if version not in allowed:
                    problems.append(f"{path}:{number}: `{found[0]}` is not of {tag}")
                elif path == INSTALLATION and found[1]:
                    archives = True
    if not archives:
        problems.append(f"{INSTALLATION} names no archive of {tag}")
    return problems


def text_problems(repo: Repository, tag: str, date: str) -> list[str]:
    released = tag.removeprefix("v")
    version = manifest_version(repo)
    if key(version) < key(released):
        return [f"{MANIFEST} has version {version}, below the release {tag}"]
    allowed = {released, version}
    if version != released:
        print(f"{repo.ref} prepares v{version}: a text may name it or {tag}.")
    return [
        *record_problems(repo, tag, date),
        *changelog_problems(repo, tag, date, allowed),
        *security_problems(repo, tag, allowed),
        *package_problems(repo, version),
        *page_problems(repo, tag, allowed),
    ]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--ref", default="origin/main")
    parser.add_argument("--repository", default=REPOSITORY)
    parser.add_argument("--release", metavar="TAG")
    parser.add_argument("--date", metavar="YYYY-MM-DD")
    parser.add_argument("--new-tag", metavar="TAG")
    args = parser.parse_args(argv)
    if (args.release is None) != (args.date is None):
        parser.error("--release and --date go together")
    repo = Repository(args.root, args.ref)
    error = "::error::" if os.environ.get("GITHUB_ACTIONS") == "true" else "error: "
    try:
        if args.new_tag:
            subject, problems = f"tag {args.new_tag}", new_tag_problems(repo, args.new_tag)
        else:
            tag, date = (args.release, args.date) if args.release else newest_release(args.repository)
            subject = f"{args.ref} and the release {tag} ({date})"
            problems = tag_problems(repo) + text_problems(repo, tag, date)
    except ReadError as failure:
        print(f"{error}{failure}")
        return 2
    for problem in problems:
        print(f"{error}{problem}")
    print(f"{subject}: {len(problems)} problem(s)" if problems else f"{subject}: in agreement")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
