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
- docs/release/<tag>.md: the line `Status:` says `published on GitHub on <date>`, with the release's
  tag and its commit on `main` (the tag's commit, or that commit's parent when the tag is on a
  release source, a child of `main`'s commit);
- CHANGELOG.md has the section `## [<tag>] - <date>`;
- every file that gives a package's version gives the one of LOSAT/Cargo.toml, which is the
  release's or, while the next release is prepared, a higher one;
- SECURITY.md, which is written after the publication, names the release's version;
- the first section of CHANGELOG.md, README.md, the manual and the packages' READMEs name the
  release's version, or the one being prepared.

Usage:
  check_release_texts.py [--root .] [--ref origin/main] [--repository OWNER/NAME]
                         [--release TAG --date YYYY-MM-DD]
      `gh` reads the newest release (GH_TOKEN in a workflow); --release and --date give it instead
  check_release_texts.py --new-tag TAG [--root .] [--ref origin/main]
      before a new tag is pushed: the local tag is annotated and is on the release source of a
      commit of `main` (scripts/release_source.py). The files at the tag, which nobody can correct
      later, agree with it: the packages' versions, the pages, the section of CHANGELOG.md, and the
      record, whose line `Status:` links the record on `main`. `vX.Y.Z-<n>`, a second tag of a
      release, may differ from `vX.Y.Z` in `.github/` only, as the PyPI run asks. A pushed tag `v*`
      can be neither moved nor deleted (the repository's ruleset "release tags")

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
# What `--new-tag` takes: also a further tag of the same version (RELEASE.md, "Publish").
NEW_TAG = re.compile(rf"(v({VERSION}))(-[1-9]\d*)?")
JST = datetime.timezone(datetime.timedelta(hours=9), "JST")

MANIFEST = "LOSAT/Cargo.toml"
# The other files that give a package's version: the version is the pattern's group.
PACKAGES = (
    ("python/Cargo.toml", rf'^version = "({VERSION})"'),
    ("CITATION.cff", rf"^version: ({VERSION})$"),
    ("web/packages/losat/package.json", rf'^  "version": "({VERSION})"'),
    ("web/app/package.json", rf'^    "losat": "({VERSION})"'),
    ("packaging/bioconda/meta.yaml.template", rf'set version = "({VERSION})"'),
    ("LOSAT/Cargo.lock", rf'^name = "losat"\nversion = "({VERSION})"'),
    ("python/Cargo.lock", rf'^name = "losat"\nversion = "({VERSION})"'),
    ("python/Cargo.lock", rf'^name = "pylosat"\nversion = "({VERSION})"'),
    ("web/adapter/Cargo.lock", rf'^name = "losat"\nversion = "({VERSION})"'),
    ("web/package-lock.json", rf'^    "packages/losat": {{\n      "version": "({VERSION})"'),
)
# The pages that users read, and how a page names the current release: an archive, the crate, the
# program's own version line, a link to a file of the release's tag, or that it is published.
PAGES = ("README.md", "LOSAT/README.md", "docs/manual/src", "python/README.md", "web/packages/losat/README.md")
CURRENT = re.compile(
    rf"LOSAT-({VERSION})-|losat-({VERSION})\.crate|\(LOSAT ({VERSION})\)|`losat ({VERSION})`"
    rf"|satoshikawato/LOSAT/(?:blob|tree)/v({VERSION})/|LOSAT v({VERSION}) is published"
)
# Where the status line at a tag sends its reader: that line cannot follow the publication.
RECORDS_ON_MAIN = f"https://github.com/{REPOSITORY}/blob/main/docs/release"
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
    found = NEW_TAG.fullmatch(tag)
    if not found:
        return [f"{tag} is not a release's tag vX.Y.Z or vX.Y.Z-<n>"]
    release, version, further = found.groups()
    problems = []
    if repo.object_type(tag) != "tag":
        problems.append(f"tag {tag} is not annotated (git tag -a)")
    if repo.released_commit(tag) is None:
        problems.append(f"tag {tag} is neither on a commit of {repo.ref} nor on a child of one")
    elif not is_release_source(repo.root, tag):
        problems.append(f"tag {tag} is not on a release source (scripts/release_source.py)")
    tagged = Repository(repo.root, f"refs/tags/{tag}")
    at_tag = manifest_version(tagged)
    if at_tag != version:
        problems.append(f"tag {tag} is on a commit whose {MANIFEST} has version {at_tag}")
    if further:
        # The texts are those of the release's tag, which was checked before its own push.
        tags = (f"refs/tags/{release}", f"refs/tags/{tag}")
        changed = repo.git("diff", "--name-only", *tags, "--", ".", ":(exclude).github")
        if changed:
            problems.append(f"tag {tag} differs from {release} outside .github/: {', '.join(changed.split())}")
        return problems
    problems += package_problems(tagged, at_tag) + page_problems(tagged, release, {version})
    if not changelog_sections(tagged).get(version):
        problems.append(f"CHANGELOG.md has no section [{release}] at the tag")
    path = f"docs/release/{release}.md"
    status = record_status(tagged, path)
    if status is None:
        problems.append(f"{path} is missing at the tag, or has no line `Status:`")
    elif f"{RECORDS_ON_MAIN}/{release}.md" not in status or "not published" in status:
        problems.append(
            f"{path}: at the tag the status is that of the tag for good: it links "
            f"{RECORDS_ON_MAIN}/{release}.md and does not say `not published`"
        )
    return problems


def is_release_source(root: Path, tag: str) -> bool:
    """Whether scripts/release_source.py makes the tag's commit from its parent."""
    script = Path(__file__).resolve().with_name("release_source.py")
    if script.parents[1] != root.resolve():
        raise ReadError(f"{script} reads its own repository, not {root}")
    return subprocess.run([sys.executable, "-I", str(script), "verify", tag]).returncode == 0


def manifest_version(repo: Repository) -> str:
    found = re.search(rf'^version = "({VERSION})"', repo.file(MANIFEST), re.M)
    if not found:
        raise ReadError(f"{MANIFEST} has no version")
    return found[1]


def record_status(repo: Repository, path: str) -> str | None:
    """The line `Status:` of a release record; None when the record or the line is not there."""
    lines = repo.file(path).splitlines() if repo.files(path) else []
    return next((line for line in lines if line.startswith("Status:")), None)


def record_problems(repo: Repository, tag: str, date: str) -> list[str]:
    path = f"docs/release/{tag}.md"
    status = record_status(repo, path)
    if status is None:
        return [f"{path} is missing, or has no line `Status:`"]
    problems = []
    if f"published on GitHub on {date}" not in status or "not published" in status:
        problems.append(f"{path}: the status does not say `published on GitHub on {date}`")
    if tag not in status:
        problems.append(f"{path}: the status does not name the tag {tag}")
    commit = repo.released_commit(tag)
    if commit is None:
        problems.append(f"tag {tag} is neither on a commit of {repo.ref} nor on a child of one")
    elif commit not in status:
        problems.append(f"{path}: the status does not name the released commit {commit}")
    return problems


def changelog_sections(repo: Repository) -> dict[str, list[str]]:
    """The dates of CHANGELOG.md's sections by version, the first section first."""
    sections: dict[str, list[str]] = {}
    for version, when in re.findall(rf"^## \[v({VERSION})\] - (.+)$", repo.file("CHANGELOG.md"), re.M):
        sections.setdefault(version, []).append(when.strip())
    return sections


def changelog_problems(repo: Repository, tag: str, date: str, allowed: set[str]) -> list[str]:
    sections = changelog_sections(repo)
    problems = []
    dates = sections.get(tag.removeprefix("v"), [])
    if dates != [date]:
        problems.append(f"CHANGELOG.md: section [{tag}] has the date {', '.join(dates) or 'none'}, not {date}")
    first = next(iter(sections), None)
    if first and first not in allowed:
        problems.append(f"CHANGELOG.md: the first section is v{first}, not {tag}")
    return problems


def security_problems(repo: Repository, tag: str) -> list[str]:
    text = " ".join(repo.file("SECURITY.md").split())
    released = re.findall(rf"\bv({VERSION}) is published", text)
    lines = re.findall(r"currently `v(\d+\.\d+)\.x`", text)
    version = tag.removeprefix("v")
    problems = []
    if set(released) != {version}:
        problems.append(f"SECURITY.md: `v... is published` names {', '.join(released) or 'no version'}, not {tag}")
    if set(lines) != {version.rpartition(".")[0]}:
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
        *security_problems(repo, tag),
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
