#!/usr/bin/env python3
"""The source of a release: a commit of the repository without its development comments.

No NCBI counterpart: release tooling. The repository's Rust files explain the port at length (what
was decided, tried and measured); on 2026-12-26 those comments were nearly half of the 8.5 MiB
crate, and crates.io takes 10 MiB. A release's tag is therefore put on a commit that this script
makes: the child of the released commit, changed in nothing but comments of the Rust files under
SOURCE_DIRS. The commented source is the tag's parent.

What stays:
 - the citations of the source that the code follows: `NCBI reference (598d8ae6): c++/...:10-20`,
   `LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/...:30`, and their short forms: `blast_stat.c:12`, and
   below another citation `:20-31` and `lines 20-31`. The explanation around them goes;
 - why an `unsafe` is sound: from `SAFETY`, `Safety:` or `# Safety` to the end of the comment;
 - copyright and license notices, and any other comment that names a license, whole;
 - the documentation comments of PUBLIC_DOCS.

A removed comment leaves its line behind, empty, and one before code leaves spaces, so every token
of the code keeps its line and column: the binaries built from the two commits are the same, down
to the locations in panic messages.

Usage:
  release_source.py commit [COMMIT]   make the release source of COMMIT (default HEAD) and print
                                      its id. It is only added to the repository's objects: no
                                      branch, tag or file of the checkout changes. The id depends
                                      on COMMIT and on this script alone, so a second run, on any
                                      machine, prints the same one.
  release_source.py verify COMMIT     fail unless COMMIT is the release source of its parent
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# The Rust code of what a release publishes: the crate and the binaries, the Python package, the
# Web package. (The crate's examples are left as they are: their comments are for its users.)
SOURCE_DIRS = ("LOSAT/build.rs", "LOSAT/build/", "LOSAT/src/", "python/src/", "web/adapter/src/")
# Where documentation comments (`///`, `//!`) stay: the crate's public API, the Python bindings, where
# they are more than comments (PyO3 makes them the docstrings of the package), and the Web package's.
PUBLIC_DOCS = ("LOSAT/src/lib.rs", "LOSAT/src/record.rs", "LOSAT/src/api/", "python/src/", "web/adapter/src/")

# What starts a comment, or a literal that may hold the text of one.
START = re.compile(r"""//|/\*|(?<!')\b[bc]?r(?P<hashes>\#*)"|"|'(?:\\.[^'\n]*|[^\\'\n])'""")
STRING_REST = re.compile(r'(?:[^"\\]|\\.)*"', re.S)
BLOCK_EDGE = re.compile(r"/\*|\*/")

LICENSE = re.compile(
    r"licen[cs]e|copyright|\bspdx\b|all rights reserved|without warrant|THIRD_PARTY_NOTICES", re.I
)
SAFETY = re.compile(r"\bSAFETY\b|^\s*Safety:|^\s*#+ Safety\b")

# The label of a citation: NCBI's anywhere in a line, another project's (its name, then a version or
# the tree that holds the copy) at the start of one, before a path.
NCBI_LABEL = r"\bNCBI (?:reference|unit test)s? \("
PROJECT_LABEL = (
    r"^\s*(?=[^:]*\d)[A-Za-z][\w.+-]*(?: [\w.+-]*\d[\w.+-]*)?(?: reference)?(?: \([^()]*\))?:(?=\s+[\w+-]+[./]|$)"
)
# A short note in parentheses after lines, such as the function's name.
NOTE = r"(?:\s\([^()]*\))?"
# The lines of a citation after its first: ranges, or a line before what may follow it in a list.
RANGE = r"\d+-\d+(?![\w%-]|\.\d| %)"
ONE_LINE = r"\d+(?=[,;:)`]|\.(?!\d)|\s\(|\s(?:and|or)\s|\s*$)"
LISTED = rf"(?:{NOTE}(?:,? (?:and|or)|[,;])\s?:?(?:{RANGE}|{ONE_LINE})|,\d+(?![\w%-]|\.\d))*"
LINES = rf":\d+(?:-\d+)?{LISTED}"
# A file in NCBI's trees, or of a kind that LOSAT's own source has none of (`blast_stat.c`). With
# lines (`:12`, ` 12-14`, ` lines 12-14`; after a colon, also on the next line) it is a citation,
# labelled or not.
NCBI_FILE = r"(?:(?:c\+\+|RpsbProc)/[\w.+/-]*[\w+]|[\w.+/-]+\.(?:c|cpp|h|hpp|inl|inc|asn|prt|def|lib|ac))"
CITATION = (
    f"{NCBI_LABEL}|{PROJECT_LABEL}|\\bNCBI lines? \\d|{NCBI_FILE}(?:{LINES}|:$|`?,?{NOTE} (?:lines? \\d|{RANGE}))"
)
# Below a citation: a file of NCBI's whose lines come after it, a Rust file of another project
# with lines, and other lines of the file above, `:20-31`, `lines 20-31` and `120-131` alone.
SAME_FILE = rf"(?<![\w:.{{\[-])(?:{LINES}|lines? \d+(?:-\d+)?{LISTED}|(?=\d{{3,5}}-\d{{3,5}}\b){RANGE}{LISTED})"
STARTS = re.compile(CITATION)
STARTS_BELOW = re.compile(
    rf"{CITATION}|{NCBI_FILE}(?=$|`[^:]*:\d)|(?:[\w.+-]+/)+[\w.+-]+\.rs{LINES}|{SAME_FILE}"
)
# What a citation names: a path of NCBI's trees, or any path (or the path before) with its lines.
CITED = re.compile(
    rf"(?:(?:c\+\+|RpsbProc)/[\w.+/-]*[\w+](?:{LINES})?|[\w.+-]+(?:/[\w.+-]+)*\.\w+{LINES}|{SAME_FILE}){NOTE}"
)
# Lines at the start of the line of text below a citation: a range, or, when that ends in the middle
# of a list (`a.c:12-14,`) or before one (`a.c:`), also a line alone.
WRAPPED = re.compile(rf"\s*(?P<range>{RANGE})?(?(range)|{ONE_LINE}){LISTED}{NOTE}")
OPEN_LIST = re.compile(r"(?:\.\w+:|\d-|[\d)](?:,| and| or))\s*$")


class SourceError(Exception):
    """What makes a release source impossible, or not one."""


@dataclass(frozen=True)
class Comment:
    """One comment of a Rust file: `text[start:end]`."""

    start: int
    end: int
    # `//`, `///`, `//!`, `/*`, `/**` or `/*!`.
    marker: str
    line: int
    column: int
    # Only white space before it on its line.
    alone: bool

    @property
    def is_doc(self) -> bool:
        return len(self.marker) == 3

    @property
    def is_block(self) -> bool:
        return self.marker.startswith("/*")


def comments(text: str) -> list[Comment]:
    """The comments of the Rust source `text`, in order."""
    found = []
    at = line = counted = 0
    while match := START.search(text, at):
        begin = match.start()
        token = match.group()
        if token == "//":
            end = text.find("\n", begin)
            end = len(text) if end < 0 else end
            marker = text[begin : begin + 3]
            if marker not in ("///", "//!") or text.startswith("////", begin):
                marker = "//"
        elif token == "/*":
            depth, end = 1, begin + 2
            while depth:
                edge = BLOCK_EDGE.search(text, end)
                if edge is None:
                    raise SourceError("a block comment does not end")
                depth += 1 if edge.group() == "/*" else -1
                end = edge.end()
            marker = text[begin : begin + 3]
            if marker not in ("/**", "/*!") or text[begin : begin + 4] in ("/***", "/**/"):
                marker = "/*"
        else:
            at = match.end()
            if (hashes := match.group("hashes")) is not None:
                at = text.find('"' + hashes, at)
                if at < 0:
                    raise SourceError("a raw string does not end")
                at += 1 + len(hashes)
            elif token == '"':
                rest = STRING_REST.match(text, at)
                if rest is None:
                    raise SourceError("a string does not end")
                at = rest.end()
            continue
        line += text.count("\n", counted, begin)
        counted = begin
        line_start = text.rfind("\n", 0, begin) + 1
        alone = not text[line_start:begin].strip()
        found.append(Comment(begin, end, marker, line, begin - line_start, alone))
        at = end
    return found


def whole_comments(found: Sequence[Comment]) -> list[list[Comment]]:
    """`found` grouped as they are read: line comments of one marker on lines that follow each other
    are one comment, also below a comment after code when they start in its column."""
    groups: list[list[Comment]] = []
    for comment in found:
        above = groups[-1][-1] if groups else None
        if (
            above is not None
            and not comment.is_block
            and comment.marker == above.marker
            and comment.line == above.line + 1
            and comment.alone
            and (above.alone or comment.column == above.column)
        ):
            groups[-1].append(comment)
        else:
            groups.append([comment])
    return groups


def still_open(text: str, depth: int) -> int:
    """How many parentheses are open after `text`, with `depth` open before it."""
    for edge in re.findall(r"[()]", text):
        depth = depth + 1 if edge == "(" else max(0, depth - 1)
    return depth


def citations(lines: Sequence[str]) -> dict[int, str]:
    """The citations in the lines of a comment, by line, without the text around them. One goes on
    to the next line when that line starts with a path or lines, and is then kept to its end."""
    starts: dict[int, int] = {}
    ends: dict[int, int] = {}
    for at, line in enumerate(lines):
        if at - 1 in starts:
            wrapped = WRAPPED.match(line)
            if wrapped and (wrapped["range"] or OPEN_LIST.search(lines[at - 1])):
                starts[at], ends[at] = 0, wrapped.end()
                continue
            if CITED.match(line.lstrip()):
                starts[at] = ends[at] = 0
                continue
        if citation := (STARTS_BELOW if starts else STARTS).search(line):
            starts[at] = citation.start()
    found = {}
    depth = 0
    for at, start in starts.items():
        text = lines[at][start:]
        cited = [ends.get(at, 0), *(match.end() for match in CITED.finditer(text))]
        # The parentheses that the citation has opened so far, and not closed.
        depth = depth if at in ends else 0
        if any(cited) and at + 1 not in ends:
            end = max(cited)
            depth = still_open(text[:end], depth)
            # They are kept whole when they close on this line.
            closing = end
            while depth > 0 and (edge := re.search(r"[()]", text[closing:])):
                depth += 1 if edge.group() == "(" else -1
                closing += edge.end()
            text = text[: end if depth > 0 else closing]
        else:
            depth = still_open(text, depth)
        if any(cited) or at + 1 in ends or re.match(NCBI_LABEL, text.lstrip()):
            found[at] = " " + text.strip()
    return found


def kept_lines(lines: Sequence[str], public: bool) -> list[str | None]:
    """What stays of a comment with these lines (without their markers): for each line its text, or
    None. `public`: it documents the public API."""
    if public or any(LICENSE.search(line) for line in lines):
        return list(lines)
    safety = next((at for at, line in enumerate(lines) if SAFETY.search(line)), len(lines))
    # A sentence that names SAFETY after its first line starts above it.
    if safety < len(lines) and not re.match(r"\s*(?:#+ )?(?:SAFETY|Safety)\b", lines[safety]):
        while safety and lines[safety - 1].strip():
            safety -= 1
    cited = citations(lines[:safety])
    return [cited.get(at) if at < safety else line for at, line in enumerate(lines)]


def strip(text: str, public_docs: bool) -> str:
    """The Rust source `text` without its development comments. `public_docs`: its documentation
    comments stay."""
    pieces = []
    at = 0

    def remove(comment: Comment) -> None:
        """Leave what a comment without text leaves: nothing at the end of a line, else spaces."""
        nonlocal at
        code = text[at : comment.start]
        blank = re.sub(r"[^\n]", " ", text[comment.start : comment.end])
        if text[comment.end : comment.end + 1] in ("", "\n"):
            code, blank = code.rstrip(" \t"), re.sub(r" +", "", blank)
        pieces.extend((code, blank))
        at = comment.end

    for whole in whole_comments(comments(text)):
        public = public_docs and whole[0].is_doc
        if whole[0].is_block:
            # A block comment stays or goes as a whole.
            lines = text[whole[0].start : whole[0].end].split("\n")
            if all(line is None for line in kept_lines(lines, public)):
                remove(whole[0])
            continue
        lines = [text[comment.start + len(comment.marker) : comment.end] for comment in whole]
        for comment, line in zip(whole, kept_lines(lines, public)):
            if line is None:
                remove(comment)
            else:
                pieces.extend((text[at : comment.start], comment.marker, line))
                at = comment.end
    pieces.append(text[at:])
    return "".join(pieces)


def code_only(text: str) -> list[str]:
    """The lines of the Rust source `text` with spaces for every comment, without the spaces that
    end them."""
    pieces = []
    at = 0
    for comment in comments(text):
        pieces += [text[at : comment.start], re.sub(r"[^\n]", " ", text[comment.start : comment.end])]
        at = comment.end
    pieces.append(text[at:])
    return [line.rstrip() for line in "".join(pieces).split("\n")]


def git(*args: str, stdin: bytes | None = None, env: dict[str, str] | None = None) -> bytes:
    """The standard output of `git args`, run in the repository."""
    done = subprocess.run(
        ["git", "-C", str(ROOT), *args],
        input=stdin,
        capture_output=True,
        env={**os.environ, **(env or {})},
    )
    if done.returncode:
        raise SourceError(f"git {args[0]}: {done.stderr.decode(errors='replace').strip()}")
    return done.stdout


def rust_files(commit: str) -> list[tuple[str, str, bytes]]:
    """The mode, path and content of each Rust file of `commit` under SOURCE_DIRS."""
    entries = []
    for entry in git("ls-tree", "-r", "-z", commit, "--", *SOURCE_DIRS).decode().split("\0"):
        if entry.endswith(".rs"):
            fields, path = entry.split("\t", 1)
            mode, _, blob = fields.split()
            entries.append((mode, path, blob))
    data = git("cat-file", "--batch", stdin="".join(blob + "\n" for _, _, blob in entries).encode())
    files = []
    at = 0
    for mode, path, _ in entries:
        start = data.index(b"\n", at) + 1
        size = int(data[at:start].split()[2])
        files.append((mode, path, data[start : start + size]))
        at = start + size + 1
    return files


def source_of(path: str, content: bytes) -> bytes:
    """The release source of the Rust file `path`, checked to hold the same code."""
    try:
        text = content.decode()
        source = strip(text, path.startswith(PUBLIC_DOCS))
        same = code_only(source) == code_only(text)
    except (SourceError, UnicodeDecodeError) as error:
        raise SourceError(f"{path}: {error}") from None
    if not same:
        raise SourceError(f"{path}: its code would change")
    return source.encode()


def release_source(revision: str) -> str:
    """Make the release source of `revision`; its commit id."""
    parent = git("rev-parse", "--verify", f"{revision}^{{commit}}").decode().strip()
    modes, paths, contents = zip(*rust_files(parent))
    with ProcessPoolExecutor(min(8, os.cpu_count() or 1)) as pool:
        sources = list(pool.map(source_of, paths, contents, chunksize=16))
    with tempfile.TemporaryDirectory() as directory:
        index = {"GIT_INDEX_FILE": os.path.join(directory, "index")}
        changed = []
        for mode, path, content, source in zip(modes, paths, contents, sources):
            if source != content:
                file = os.path.join(directory, str(len(changed)))
                Path(file).write_bytes(source)
                changed.append((mode, path, file))
        blobs = git(
            "hash-object", "-w", "--no-filters", "--stdin-paths",
            stdin="".join(file + "\n" for _, _, file in changed).encode(),
        ).decode().split()
        git("read-tree", parent, env=index)
        git(
            "update-index", "-z", "--index-info", env=index,
            stdin="".join(f"{mode} {blob}\t{path}\0" for (mode, path, _), blob in zip(changed, blobs)).encode(),
        )
        tree = git("write-tree", env=index).decode().strip()
    # Everything else of the commit comes from its parent, so that its id does too.
    name, email, date = git(
        # Not as the user's settings would show it.
        "-c", "log.showSignature=false", "-c", "i18n.logOutputEncoding=UTF-8",
        "show", "-s", "--format=%an%n%ae%n%cd", "--date=raw", parent,
    ).decode().splitlines()
    who = {
        f"GIT_{role}_{field}": value
        for role in ("AUTHOR", "COMMITTER")
        for field, value in (("NAME", name), ("EMAIL", email), ("DATE", date))
    }
    message = (
        f"Release source of {parent[:12]}, without the development comments\n\n"
        "Made by scripts/release_source.py, which removes comments of the Rust files and changes\n"
        "nothing else. The commented source is this commit's parent,\n"
        f"{parent}.\n"
    )
    return git(
        "-c", "i18n.commitEncoding=UTF-8", "commit-tree", tree, "-p", parent, stdin=message.encode(), env=who
    ).decode().strip()


def verify(revision: str) -> str:
    """The parent of `revision`, whose release source it is; SourceError when it is not one."""
    commit, *parents = git("rev-list", "--parents", "-n", "1", revision, "--").decode().split()
    if len(parents) != 1:
        raise SourceError(f"{commit} has {len(parents)} parents; a release source has one")
    expected = release_source(parents[0])
    if commit != expected:
        raise SourceError(f"{commit} is not the release source of its parent {parents[0]}, which is {expected}")
    return parents[0]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Make or check the source commit of a release.")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("commit").add_argument("commit", nargs="?", default="HEAD")
    commands.add_parser("verify").add_argument("commit")
    args = parser.parse_args(argv)
    try:
        if args.command == "commit":
            print(release_source(args.commit))
        else:
            print(f"{args.commit} is the release source of {verify(args.commit)}")
    except SourceError as error:
        print(f"release_source.py: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
