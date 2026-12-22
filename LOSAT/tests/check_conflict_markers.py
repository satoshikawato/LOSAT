#!/usr/bin/env python3
"""Fail when a line of a file Git tracks is a conflict marker.

No NCBI counterpart: this checks the repository's own files, not ported behavior.

Rule: a line, without its line end (LF or CR LF), is a conflict marker when it starts with exactly
seven `<`, `|` or `>` followed by a space or by nothing, or when it is exactly seven `=` and lies in
a conflict: the last `<<<<<<<` or `>>>>>>>` marker line before it is a `<<<<<<<` one, and a
`>>>>>>>` marker line comes after it. These are the lines Git's merge writes (git merge, merge-tree,
rebase, cherry-pick, stash; the `|||||||` line with merge.conflictStyle diff3 or zdiff3). The files
read are those `git ls-files` lists under --root, except symlinks and the files Git's merge writes
no markers into: those whose `merge` attribute is unset or `binary` (the `binary` attribute macro
unsets it), and those with a NUL byte in their first 8000 bytes (Git's test for binary content).

Why: `git merge-tree --write-tree` exits 1 on a conflict and still writes a tree whose files hold
the markers. #2168 passed such a tree to `git commit-tree` without reading that status; its six
unresolved hunks reached main and losat.app's deploy failed (2026-12-22, fixed by #2170).

Usage: python3 -I LOSAT/tests/check_conflict_markers.py --root .
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path
from typing import Sequence

SIZE = 7  # Git's conflict-marker size.
# The lines that start with a marker's seven characters; `marker_kind` decides which are markers.
CANDIDATES = "^(<{7}|[|]{7}|>{7}|={7})"
KINDS = {
    "<": "<<<<<<< conflict start",
    "|": "||||||| common ancestor (diff3, zdiff3)",
    "=": "======= conflict separator",
    ">": ">>>>>>> conflict end",
}
BINARY_TEST_BYTES = 8000  # FIRST_FEW_BYTES of Git's buffer_is_binary.


class GitError(Exception):
    """A git command failed."""


def marker_kind(line: bytes) -> str | None:
    """The marker character of `line` (`<`, `|`, `=` or `>`), or None. `=` still needs a conflict."""
    if line.endswith(b"\r"):
        line = line[:-1]
    head, rest = line[:SIZE], line[SIZE:]
    if head == b"=" * SIZE:
        return "=" if not rest else None
    if head in (b"<" * SIZE, b"|" * SIZE, b">" * SIZE) and rest[:1] in (b"", b" "):
        return head[:1].decode()
    return None


def git(top: Path, args: Sequence[str], stdin: bytes | None = None, ok: Sequence[int] = (0,)) -> bytes:
    """The output of `git -C top <args>`; GitError when its exit status is not in `ok`."""
    done = subprocess.run(["git", "-C", str(top), *args], input=stdin, capture_output=True)
    if done.returncode not in ok:
        message = done.stderr.decode("utf-8", "backslashreplace").strip()
        raise GitError(f"git {' '.join(args[:1])} exited {done.returncode}: {message}")
    return done.stdout


def candidate_lines(root: Path) -> dict[bytes, list[tuple[int, bytes]]]:
    """Per tracked file under `root` (path from the top of the work tree), the lines that start with
    seven marker characters, with their numbers. `git grep` reads the tracked files, not symlinks."""
    out = git(root, ["grep", "-a", "-n", "-z", "--full-name", "--no-color", "--no-column", "-E",
                     "-e", CANDIDATES, "--"], ok=(0, 1))
    found: dict[bytes, list[tuple[int, bytes]]] = {}
    at = 0
    while at < len(out):  # path NUL line-number NUL text LF; only the path may hold a LF
        path_end = out.index(b"\0", at)
        number_end = out.index(b"\0", path_end + 1)
        text_end = out.find(b"\n", number_end + 1)
        text_end = len(out) if text_end < 0 else text_end
        path = out[at:path_end]
        found.setdefault(path, []).append((int(out[path_end + 1:number_end]), out[number_end + 1:text_end]))
        at = text_end + 1
    return found


def merge_writes_no_markers(top: Path, paths: Sequence[bytes]) -> set[bytes]:
    """The paths whose `merge` attribute is unset or `binary`, or that start with binary content."""
    out = git(top, ["check-attr", "-z", "--stdin", "merge"], stdin=b"".join(p + b"\0" for p in paths))
    fields = out.split(b"\0")
    skipped = {fields[i] for i in range(0, len(fields) - 2, 3) if fields[i + 2] in (b"unset", b"binary")}
    for path in paths:
        with open(top / os.fsdecode(path), "rb") as handle:
            if b"\0" in handle.read(BINARY_TEST_BYTES):
                skipped.add(path)
    return skipped


def markers(root: Path) -> list[tuple[str, int, str]]:
    """(path, line number, marker character) of each conflict-marker line, path by path, in order."""
    top = Path(os.fsdecode(git(root, ["rev-parse", "--show-toplevel"]).rstrip(b"\n")))
    found = candidate_lines(root)
    skipped = merge_writes_no_markers(top, sorted(found)) if found else set()
    hits = []
    for path in sorted(found):
        if path in skipped:
            continue
        name = "".join(c if c.isprintable() else repr(c)[1:-1] for c in path.decode("utf-8", "backslashreplace"))
        in_conflict = False
        separators: list[int] = []
        for number, text in sorted(found[path]):
            kind = marker_kind(text)
            if kind == "=":
                if in_conflict:
                    separators.append(number)
                continue
            if kind is None:
                continue
            if kind == ">":
                hits.extend((name, separator, "=") for separator in separators)
                separators = []
            in_conflict = kind == "<" or (in_conflict and kind == "|")
            hits.append((name, number, kind))
    return sorted(hits)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args(argv)
    root = args.root.resolve()
    if not root.is_dir():
        print(f"conflict-marker check error: no directory {args.root}", file=sys.stderr)
        return 2
    try:
        hits = markers(root)
    except (GitError, OSError, ValueError) as error:  # a traceback's exit status, 1, would mean markers
        print(f"conflict-marker check error: {error}", file=sys.stderr)
        return 2
    for name, number, kind in hits:
        print(f"{name}:{number}: {KINDS[kind]}")
    if hits:
        files = len({name for name, _, _ in hits})
        print(f"conflict-marker check: the conflict markers above (lines: {len(hits)}, files: {files}): "
              f"resolve each conflict (keep the text meant, delete the marker lines) and commit; a script "
              f"that runs `git merge-tree --write-tree` reads its exit status first (1 = conflicts: the "
              f"tree it wrote holds these markers)")
        return 1
    print("conflict-marker check: no line of a tracked text file is a conflict marker")
    return 0


if __name__ == "__main__":
    sys.exit(main())
