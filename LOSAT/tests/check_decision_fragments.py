#!/usr/bin/env python3
"""Fail when a decision record takes a new entry in its main file, or a fragment is misnamed.

No NCBI counterpart: this checks LOSAT's own decision records in docs/product_decisions/ and
docs/decisions/.

Every pull request that added to a decision record wrote in the same place (the version list of a
Product Decision's header, the top of a table, the end of a section) and took the next version and
exception number by hand, so two open pull requests conflicted there and the second renumbered its
entry and every line that cited it. Files with different names never conflict (changelog.d/README.md).
A pull request now writes what it adds to a record into one file of its own next to the record, named
by the pull request's number, which GitHub gives and which never changes (Owner, 2026-12-05;
docs/product_decisions/README.md, docs/decisions/README.md). The records are each Product Decision
(docs/product_decisions/PD-*.md) and OWNER_DECISIONS.md, LINE_IDS.md and SWITCH_APPROVALS.md in
docs/decisions/; the fragments of `X.md` are `X.d/<number>.md`. The main files keep the entries they
held when the fragments began; an entry in them may still be edited.

Checks:
- a. Every file in a fragment directory (a directory named `*.d` in docs/product_decisions/ or
  docs/decisions/) is named `<positive integer>.md`, and the directory belongs to a record: the
  record's file is next to it.
- b. With `--base <commit> --pr <number>` (a pull request into dev; CI passes the first parent of
  the merge commit it checked out): every fragment that is not at the base is named `<number>.md`,
  or is a file that `--main <commit>` holds with the same content (the pull request merges `main`
  into dev, and the fragment came with a pull request into `main`; CONTRIBUTING.md, "Changes that
  go to `main` first"), and the main files take no new entry. For each Product Decision record at
  the base, the header's
  `- Date:` field (its version list) may not hold more version entries, more exception
  introductions (`exception N,`) or more lines than at the base; check_pd_numbers.py's functions
  read it. Its body, from its first heading (`## ` to `###### `) on, may not hold more such
  headings, more top-level list items (lines that start with `- ` or with a number and `. `; a
  nested item is not counted) or more table body rows than at the base: a new section, list item
  or table row goes into the fragment. The table body rows are the lines that start with `| `, other
  than a header row and its `| ---` line; for OWNER_DECISIONS.md, LINE_IDS.md and
  SWITCH_APPROVALS.md they may not be more than at the base either. A record that is not at the
  base is not compared. A finding names the first line that is not at the base.
- c. A Product Decision fragment `N.md` starts with a block of `- Date: YYYY-MM-DD` and
  `- Entry: <text>` lines (an entry goes on over lines that start with two spaces; the block ends
  at the first empty line). An exception that the block introduces is `exception #N,` (a further
  one of the same pull request `exception #N-2,`), with the fragment's own number, and none is in
  the form of the main files (`exception 42,`).

Without `--base` (a push to dev, a plain local run) only a and c run; on a branch,
`--base "$(git merge-base HEAD origin/dev)" --pr <number>` runs b as CI does (with
`--main origin/main` when the branch merges `main`). The check reads the base and `main` with
`git ls-tree` and `git show` and never fetches.

Usage: check_decision_fragments.py [--root DIR] [--base COMMIT --pr NUMBER [--main COMMIT]]
Exit status 0 when every check passes, 1 otherwise (one `::error` line per finding).
"""

from __future__ import annotations

import argparse
import importlib.util
import re
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


def _load_pd_numbers():
    """check_pd_numbers.py, next to this file: its parser of a record's version list."""
    path = Path(__file__).resolve().with_name("check_pd_numbers.py")
    spec = importlib.util.spec_from_file_location("check_pd_numbers", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


pd_numbers = _load_pd_numbers()

PD_DIR = pd_numbers.PD_DIR
DECISIONS_DIR = Path("docs") / "decisions"
TABLE_RECORDS = ("OWNER_DECISIONS", "LINE_IDS", "SWITCH_APPROVALS")
README = {PD_DIR: PD_DIR / "README.md", DECISIONS_DIR: DECISIONS_DIR / "README.md"}

FRAGMENT_NAME_RE = re.compile(r"[1-9][0-9]*\.md")
DATE_LINE_RE = re.compile(r"- Date: \d{4}-\d{2}-\d{2}")
ENTRY_LINE_RE = re.compile(r"- Entry: \S")
NEW_EXCEPTION_RE = re.compile(r"\bexception #(\d+)(?:-(\d+))?,")
SEPARATOR_RE = re.compile(r"\|\s*:?-{3,}")
HEADING_RE = re.compile(r"#{2,6} ")
ITEM_RE = re.compile(r"(?:- |[0-9]+\. )")


@dataclass(frozen=True)
class Finding:
    path: Path
    line: int | None
    message: str


def is_record(directory: Path, stem: str) -> bool:
    """Whether `stem` names a record kind of `directory` (docs/product_decisions or docs/decisions)."""
    if directory == PD_DIR:
        return stem.startswith("PD-")
    return stem in TABLE_RECORDS


def fragment_dirs(root: Path) -> list[tuple[Path, Path]]:
    """(record directory, fragment directory) for every `*.d` directory of the two record
    directories, relative to the root."""
    found: list[tuple[Path, Path]] = []
    for directory in (PD_DIR, DECISIONS_DIR):
        if not (root / directory).is_dir():
            continue
        for path in sorted((root / directory).iterdir()):
            if path.name.endswith(".d") and path.is_dir():
                found.append((directory, path.relative_to(root)))
    return found


def check_names(root: Path) -> tuple[list[Finding], list[tuple[Path, Path]]]:
    """Check a, and the fragments (record directory, fragment path) that are well named."""
    findings: list[Finding] = []
    fragments: list[tuple[Path, Path]] = []
    for directory, fragment_dir in fragment_dirs(root):
        stem = fragment_dir.name[: -len(".d")]
        record = directory / f"{stem}.md"
        if not is_record(directory, stem) or not (root / record).is_file():
            findings.append(
                Finding(
                    fragment_dir,
                    None,
                    f"no decision record {record} next to this directory; fragments go into the "
                    f"`.d` directory of a record ({README[directory]})",
                )
            )
            continue
        for path in sorted((root / fragment_dir).iterdir()):
            display = path.relative_to(root)
            if path.is_file() and FRAGMENT_NAME_RE.fullmatch(path.name):
                fragments.append((directory, display))
            else:
                findings.append(
                    Finding(
                        display,
                        None,
                        "a fragment directory holds only files named `<pull request number>.md` "
                        f"({README[directory]})",
                    )
                )
    return findings, fragments


def check_pd_fragment(root: Path, display: Path) -> list[Finding]:
    """Check c for one Product Decision fragment."""
    number = display.stem
    lines = (root / display).read_text(encoding="utf-8").splitlines()
    start = 0
    while start < len(lines) and not lines[start].strip():
        start += 1
    end = start
    while end < len(lines) and lines[end].strip():
        end += 1
    form = (
        "a Product Decision fragment starts with `- Date: YYYY-MM-DD` and `- Entry: <text>` lines "
        "(an entry goes on over lines that start with two spaces) and an empty line after them "
        f"({README[PD_DIR]})"
    )
    if start == end:
        return [Finding(display, None, f"the file is empty; {form}")]

    findings: list[Finding] = []
    expect = "date"  # what the next line may be: "date", "entry", or "more" (continuation or date)
    for index in range(start, end):
        line = lines[index]
        line_no = index + 1
        if DATE_LINE_RE.fullmatch(line) and expect != "entry":
            expect = "entry"
        elif ENTRY_LINE_RE.match(line) and expect == "entry":
            expect = "more"
        elif line.startswith("  ") and expect == "more":
            pass
        else:
            findings.append(Finding(display, line_no, form))
            break
    else:
        if expect == "entry":
            findings.append(Finding(display, end, f"a `- Date:` line without its `- Entry:`; {form}"))

    for index in range(start, end):
        line = lines[index]
        for match in NEW_EXCEPTION_RE.finditer(line):
            if match.group(1) != number:
                findings.append(
                    Finding(
                        display,
                        index + 1,
                        f"exception #{match.group(1)} is introduced in the fragment of pull request "
                        f"#{number}; a new exception takes the number of its pull request "
                        f"(`exception #{number},`, `exception #{number}-2,`; {README[PD_DIR]})",
                    )
                )
        for match in pd_numbers.EXCEPTION_RE.finditer(line):
            findings.append(
                Finding(
                    display,
                    index + 1,
                    f"exception {match.group(1)} is introduced in the form of the main files; a new "
                    f"exception is `exception #{number},` (another one of this pull request "
                    f"`exception #{number}-2,`), and an existing one is named without a comma right "
                    f"after its number ({README[PD_DIR]})",
                )
            )
    return findings


class Base:
    """A pull request's base commit, or `main`'s, read with `git ls-tree` and `git show` only."""

    def __init__(self, root: Path, sha: str, option: str = "--base") -> None:
        self.root = root
        self.sha = sha
        self.option = option

    def git(self, *args: str) -> subprocess.CompletedProcess[bytes]:
        return subprocess.run(["git", "-C", str(self.root), *args], capture_output=True, check=False)

    def check(self) -> None:
        if self.git("cat-file", "-e", f"{self.sha}^{{commit}}").returncode != 0:
            raise ValueError(
                f"{self.option} {self.sha}: no such commit in {self.root} (fetch it first: "
                f"git fetch --no-tags --depth=1 origin {self.sha})"
            )

    def files(self) -> set[str]:
        """The paths of the two record directories at the base."""
        listed = self.git(
            "ls-tree", "-r", "-z", "--name-only", self.sha, "--", str(PD_DIR), str(DECISIONS_DIR)
        )
        if listed.returncode != 0:
            raise ValueError(
                f"base {self.sha}: its tree could not be read: "
                f"{listed.stderr.decode('utf-8', 'replace').strip()}"
            )
        return {name for name in listed.stdout.decode("utf-8").split("\0") if name}

    def holds(self, path: Path) -> bool:
        """Whether the commit has the file with the content that it has in the working tree."""
        shown = self.git("show", f"{self.sha}:{path.as_posix()}")
        return shown.returncode == 0 and shown.stdout == (self.root / path).read_bytes()

    def text(self, path: Path) -> str:
        shown = self.git("show", f"{self.sha}:{path.as_posix()}")
        if shown.returncode != 0:
            raise ValueError(
                f"base {self.sha}: {path} could not be read: "
                f"{shown.stderr.decode('utf-8', 'replace').strip()}"
            )
        return shown.stdout.decode("utf-8")


def date_field_counts(text: str) -> tuple[int, int, list[str], int]:
    """Version entries, exception introductions and lines of the `- Date:` field, and its first line."""
    lines = text.splitlines()
    date = pd_numbers.header_field(lines, "Date")
    if date is None:
        return 0, 0, [], 0
    first_line, field = date
    entries, _ = pd_numbers.depth_zero_entries(field, first_line)
    introductions = sum(len(pd_numbers.EXCEPTION_RE.findall(line)) for line in field)
    return len(entries), introductions, field, first_line


def first_difference(lines: list[str], base_lines: list[str]) -> int:
    """The 0-based index of the first of `lines` that differs from `base_lines` at that index."""
    for index, (line, base_line) in enumerate(zip(lines, base_lines)):
        if line != base_line:
            return index
    return min(len(lines), len(base_lines))


def first_new(items: list[tuple[int, str]], base_items: list[tuple[int, str]]) -> int | None:
    """The line of the first of `items` (line, text) that the base does not hold (as often)."""
    left = Counter(text for _, text in base_items)
    for line, text in items:
        if left[text] == 0:
            return line
        left[text] -= 1
    return None


def body_parts(
    text: str,
) -> tuple[list[tuple[int, str]], list[tuple[int, str]], list[tuple[int, str]]]:
    """(1-based line, text) of the headings (`## ` to `###### `), of the top-level list items (lines
    that start with `- ` or with a number and `. `) and of the table body rows (`table_rows`) of a
    record's body: the file from its first heading on."""
    lines = text.splitlines()
    first = next((index for index, line in enumerate(lines) if HEADING_RE.match(line)), len(lines))
    headings: list[tuple[int, str]] = []
    items: list[tuple[int, str]] = []
    for index in range(first, len(lines)):
        line = lines[index]
        if HEADING_RE.match(line):
            headings.append((index + 1, line))
        elif ITEM_RE.match(line):
            items.append((index + 1, line))
    rows = [(first + line, row) for line, row in table_rows("\n".join(lines[first:]))]
    return headings, items, rows


def is_separator(line: str) -> bool:
    return SEPARATOR_RE.match(line) is not None


def table_rows(text: str) -> list[tuple[int, str]]:
    """(1-based line, text) of the table body rows: lines that start with `| `, less the `| ---`
    lines and the header row right above each."""
    lines = text.splitlines()
    rows: list[tuple[int, str]] = []
    for index, line in enumerate(lines):
        if not line.startswith("| ") or is_separator(line):
            continue
        if index + 1 < len(lines) and is_separator(lines[index + 1]):
            continue
        rows.append((index + 1, line))
    return rows


def check_base(
    root: Path, base: Base, number: int, fragments: list[tuple[Path, Path]], main_tip: Base | None
) -> list[Finding]:
    """Check b."""
    findings: list[Finding] = []
    at_base = base.files()
    own = f"{number}.md"
    for directory, display in fragments:
        if display.as_posix() not in at_base and display.name != own:
            if main_tip is not None and main_tip.holds(display):
                continue
            findings.append(
                Finding(
                    display,
                    None,
                    f"this pull request adds the fragment {display.name}; its fragments are named "
                    f"{own} ({README[directory]}); if it is the fragment of a pull request this one "
                    f"is built on, merge that one first; one that comes with a merge of `main` "
                    f"has the content that it has on `main`",
                )
            )

    short = base.sha[:10]
    for path in sorted((root / PD_DIR).glob("PD-*.md")):
        record = path.relative_to(root)
        if record.as_posix() not in at_base:
            continue
        fragment = f"{PD_DIR / (path.stem + '.d')}/{own}"
        text = path.read_text(encoding="utf-8")
        b_text = base.text(record)
        entries, introductions, field, first_line = date_field_counts(text)
        b_entries, b_introductions, b_field, _ = date_field_counts(b_text)
        rises = [
            f"{what} {before} -> {after}"
            for what, before, after in (
                ("version entries", b_entries, entries),
                ("exception introductions", b_introductions, introductions),
                ("lines", len(b_field), len(field)),
            )
            if after > before
        ]
        if rises:
            if entries > b_entries or introductions > b_introductions:
                where = f"the main file takes no new entry: write it into {fragment}"
            else:
                where = (
                    f"a correction of an entry there keeps the field's number of lines, and added "
                    f"text goes into {fragment}"
                )
            findings.append(
                Finding(
                    record,
                    first_line + first_difference(field, b_field),
                    f"the version list (`- Date:`) grew from the base {short}: {', '.join(rises)}; "
                    f"{where} ({README[PD_DIR]})",
                )
            )

        grown = [
            (what, now, before)
            for what, now, before in zip(
                ("headings", "top-level list items", "table rows"), body_parts(text), body_parts(b_text)
            )
            if len(now) > len(before)
        ]
        if grown:
            new_lines = [first_new(now, before) for _, now, before in grown]
            counts = ", ".join(f"{what} {len(before)} -> {len(now)}" for what, now, before in grown)
            findings.append(
                Finding(
                    record,
                    min((line for line in new_lines if line is not None), default=None),
                    f"the body grew from the base {short}: {counts}; the main file takes no new "
                    f"section, top-level list item or table row (a correction keeps their number): "
                    f"new sections, list items and table rows go into {fragment} ({README[PD_DIR]})",
                )
            )

    for name in TABLE_RECORDS:
        record = DECISIONS_DIR / f"{name}.md"
        if not (root / record).is_file() or record.as_posix() not in at_base:
            continue
        rows = table_rows((root / record).read_text(encoding="utf-8"))
        b_rows = table_rows(base.text(record))
        if len(rows) > len(b_rows):
            findings.append(
                Finding(
                    record,
                    first_new(rows, b_rows),
                    f"the table rows grew from the base {short}: {len(b_rows)} -> {len(rows)}; the "
                    f"main file takes no new row: write it into {DECISIONS_DIR / (name + '.d')}/{own} "
                    f"({README[DECISIONS_DIR]})",
                )
            )
    return findings


def check_root(
    root: Path, base: Base | None = None, number: int | None = None, main_tip: Base | None = None
) -> list[Finding]:
    findings, fragments = check_names(root)
    for directory, display in fragments:
        if directory == PD_DIR:
            findings.extend(check_pd_fragment(root, display))
    if base is not None and number is not None:
        findings.extend(check_base(root, base, number, fragments, main_tip))
    return findings


def positive(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"{text}: not a pull request number")
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--base", metavar="COMMIT", help="a pull request's base commit (with --pr)")
    parser.add_argument("--pr", metavar="NUMBER", type=positive, help="the pull request's number")
    parser.add_argument("--main", metavar="COMMIT", help="`main`, whose fragments a merge of it brings")
    args = parser.parse_args(argv)
    if (args.base is None) != (args.pr is None):
        parser.error("--base and --pr go together")
    if args.main is not None and args.base is None:
        parser.error("--main goes with --base and --pr")
    base = main_tip = None
    if args.base is not None:
        base = Base(args.root, args.base)
        try:
            base.check()
            if args.main is not None:
                main_tip = Base(args.root, args.main, "--main")
                main_tip.check()
        except ValueError as error:
            print(f"::error::{error}")
            return 1
    try:
        findings = check_root(args.root, base, args.pr, main_tip)
    except ValueError as error:
        print(f"::error::{error}")
        return 1
    for finding in findings:
        where = f"file={finding.path.as_posix()}"
        if finding.line is not None:
            where += f",line={finding.line}"
        print(f"::error {where}::{finding.message}")
    if findings:
        print(f"{len(findings)} decision fragment finding(s)", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
