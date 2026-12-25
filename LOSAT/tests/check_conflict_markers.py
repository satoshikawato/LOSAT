#!/usr/bin/env python3
"""Fail when a line of a file Git tracks is a conflict marker.

No NCBI counterpart: this checks the repository's own files, not ported behavior.

Rule: a line, without its line end (LF or CR LF), is a conflict marker when it starts with exactly
N `<`, `|` or `>` followed by a space or by nothing, or when it is exactly N `=` and lies in a
conflict: the last `<` or `>` marker line before it is a `<` one, and a `>` marker line comes after
it. N is the file's marker size: its `conflict-marker-size` attribute when that is a decimal number
from 1 to 2147483647, as Git 2.48 and later read it, else Git's default, 7. These are the lines
Git's merge writes (git merge, merge-tree, rebase, cherry-pick, stash; the `|` line with
merge.conflictStyle diff3 or zdiff3). The files read are those `git ls-files` lists under --root,
except symlinks, files whose `merge` attribute is unset or `binary` (the `binary` attribute macro
unsets it), and files with a NUL byte in their first 8000 bytes (Git's test for binary content,
which Git's merge applies to each version it merges; here it is applied to the file as it is).
Files with `merge=union` are read.

A file that `git ls-files` lists under --root also fails when Git 2.47 and earlier can take its
`conflict-marker-size` as another size than Git 2.48 does, since the size of its markers then
depends on the Git version that merged it. Those versions read the value with atoi, which takes the
number at its start (`10x` is 10, where Git 2.48 takes 7) and whose result C does not define for a
number outside int's range (with glibc, `4294967306` is 10); a value with such a number fails
whatever follows it.

Why: `git merge-tree --write-tree` exits 1 on a conflict and still writes a tree whose files hold
the markers. #2168 passed such a tree to `git commit-tree` without reading that status; its six
unresolved hunks reached main and losat.app's deploy failed (2026-12-22, fixed by #2170).

Usage: python3 -I LOSAT/tests/check_conflict_markers.py --root .
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Sequence

SIZE = 7  # Git's default conflict-marker size (DEFAULT_CONFLICT_MARKER_SIZE).
INT_MAX = 2**31 - 1
# The number that C's strtol and atoi read: white space, a sign, decimal digits. Git's strtol_i
# takes it only with nothing after it.
SIZE_VALUE = re.compile(rb"[ \t\n\v\f\r]*([+-]?[0-9]+)")
KINDS = {
    "<": "<<<<<<< conflict start",
    "|": "||||||| common ancestor (diff3, zdiff3)",
    "=": "======= conflict separator",
    ">": ">>>>>>> conflict end",
}
BINARY_TEST_BYTES = 8000  # FIRST_FEW_BYTES of Git's buffer_is_binary.


class GitError(Exception):
    """A git command failed."""


def marker_size(value: bytes) -> int:
    """The marker size of a file whose `conflict-marker-size` attribute `git check-attr` prints as
    `value`, as Git's merge reads it since Git 2.48 (merge-ll.c: strtol_i, then 7 for a size at or
    below 0): a decimal number from 1 to 2147483647, else 7 (also for `unspecified`, `set` and
    `unset`). Git before 2.48 read it with atoi, which took `10x` as 10."""
    match = SIZE_VALUE.fullmatch(value)
    number = int(match.group(1)) if match else 0
    return number if 0 < number <= INT_MAX else SIZE


def read_differently(value: bytes) -> bool:
    """Whether Git 2.47 and earlier can take another marker size than `marker_size(value)` from the
    `conflict-marker-size` value `value`. They read it with atoi, which takes the number at the
    start and ignores what follows (`10x` is 10, `7x` is 7), and whose result C does not define
    for a number outside int's range (with glibc, `4294967306` is 10); a size at or below 0 gave 7
    there as well. A value with no number at its start is 0 to atoi."""
    match = SIZE_VALUE.match(value)
    if not match:
        return False
    number = int(match.group(1))
    if not -INT_MAX - 1 <= number <= INT_MAX:
        return True
    return (number if number > 0 else SIZE) != marker_size(value)


def candidates(size: int) -> str:
    """The pattern of the lines that start with `size` marker characters; `marker_kind` decides
    which are markers."""
    return f"^(<{{{size}}}|[|]{{{size}}}|>{{{size}}}|={{{size}}})"


def marker_kind(line: bytes, size: int = SIZE) -> str | None:
    """The marker character of `line` (`<`, `|`, `=` or `>`) at marker size `size`, or None. `=`
    still needs a conflict."""
    if line.endswith(b"\r"):
        line = line[:-1]
    mark = line[:1]
    if not mark or mark not in b"<|=>":
        return None
    rest = line.lstrip(mark)
    if len(line) - len(rest) != size:
        return None
    if mark == b"=":
        return "=" if not rest else None
    return mark.decode() if rest[:1] in (b"", b" ") else None


def git(top: Path, args: Sequence[str], stdin: bytes | None = None, ok: Sequence[int] = (0,)) -> bytes:
    """The output of `git -C top <args>`; GitError when its exit status is not in `ok`."""
    done = subprocess.run(["git", "-C", str(top), *args], input=stdin, capture_output=True)
    if done.returncode not in ok:
        message = done.stderr.decode("utf-8", "backslashreplace").strip()
        raise GitError(f"git {' '.join(args[:1])} exited {done.returncode}: {message}")
    return done.stdout


def candidate_lines(root: Path, size: int) -> dict[bytes, list[tuple[int, bytes]]]:
    """Per tracked file under `root` (path from the top of the work tree), the lines that start with
    `size` marker characters, with their numbers. `git grep` reads the tracked files, not symlinks."""
    out = git(root, ["grep", "-a", "-n", "-z", "--full-name", "--no-color", "--no-column", "-E",
                     "-e", candidates(size), "--"], ok=(0, 1))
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


def file_attributes(root: Path, top: Path) -> tuple[set[bytes], dict[bytes, int], dict[bytes, bytes]]:
    """For the tracked files under `root` (paths from `top`): those whose `merge` attribute is unset
    or `binary`, the marker size of each (`marker_size`), and the `conflict-marker-size` value of
    each file whose value Git versions read differently (`read_differently`). One `git check-attr`
    call reads both attributes of every file that `git ls-files` lists."""
    paths = git(root, ["ls-files", "-z", "--full-name"])
    out = git(top, ["check-attr", "-z", "--stdin", "merge", "conflict-marker-size"], stdin=paths)
    fields = out.split(b"\0")  # path NUL attribute NUL value NUL, per path and attribute
    unmerged: set[bytes] = set()
    sizes: dict[bytes, int] = {}
    unclear: dict[bytes, bytes] = {}
    for at in range(0, len(fields) - 2, 3):
        path, name, value = fields[at:at + 3]
        if name == b"merge":
            if value in (b"unset", b"binary"):
                unmerged.add(path)
        else:
            sizes[path] = marker_size(value)
            if read_differently(value):
                unclear[path] = value
    return unmerged, sizes, unclear


def starts_binary(top: Path, path: bytes) -> bool:
    """Whether the first 8000 bytes of the file hold a NUL byte."""
    with open(top / os.fsdecode(path), "rb") as handle:
        return b"\0" in handle.read(BINARY_TEST_BYTES)


def printable(text: bytes) -> str:
    """`text` for one output line: characters that do not print are escaped."""
    return "".join(c if c.isprintable() else repr(c)[1:-1] for c in text.decode("utf-8", "backslashreplace"))


def scan(root: Path) -> tuple[list[tuple[str, str]], list[tuple[str, int, str, int]]]:
    """(path, value) of each file whose `conflict-marker-size` Git versions read differently, and
    (path, line number, marker character, marker size) of each conflict-marker line, path by path,
    in order."""
    top = Path(os.fsdecode(git(root, ["rev-parse", "--show-toplevel"]).rstrip(b"\n")))
    unmerged, sizes, unclear = file_attributes(root, top)
    found = candidate_lines(root, min([SIZE, *sizes.values()]))
    hits = []
    for path in sorted(found):
        if path in unmerged or starts_binary(top, path):
            continue
        size = sizes.get(path, SIZE)
        name = printable(path)
        in_conflict = False
        separators: list[int] = []
        for number, text in sorted(found[path]):
            kind = marker_kind(text, size)
            if kind == "=":
                if in_conflict:
                    separators.append(number)
                continue
            if kind is None:
                continue
            if kind == ">":
                hits.extend((name, separator, "=", size) for separator in separators)
                separators = []
            in_conflict = kind == "<" or (in_conflict and kind == "|")
            hits.append((name, number, kind, size))
    return sorted((printable(path), printable(value)) for path, value in unclear.items()), sorted(hits)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args(argv)
    root = args.root.resolve()
    if not root.is_dir():
        print(f"conflict-marker check error: no directory {args.root}", file=sys.stderr)
        return 2
    try:
        unclear, hits = scan(root)
    except (GitError, OSError, ValueError) as error:  # a traceback's exit status, 1, would mean markers
        print(f"conflict-marker check error: {error}", file=sys.stderr)
        return 2
    for name, value in unclear:
        print(f"{name}: conflict-marker-size={value} is read differently by Git versions; set it to a "
              f"number from 1 to 2147483647 (or remove it, for 7) in the .gitattributes line that sets it "
              f"for this file")
    for name, number, kind, size in hits:
        print(f"{name}:{number}: {KINDS[kind]}" + ("" if size == SIZE else f" (marker size {size})"))
    if hits:
        files = len({name for name, _, _, _ in hits})
        print(f"conflict-marker check: the conflict markers above (lines: {len(hits)}, files: {files}): "
              f"resolve each conflict (keep the text meant, delete the marker lines) and commit; a script "
              f"that runs `git merge-tree --write-tree` reads its exit status first (1 = conflicts: the "
              f"tree it wrote holds these markers)")
    if unclear or hits:
        return 1
    print("conflict-marker check: no line of a tracked text file is a conflict marker")
    return 0


if __name__ == "__main__":
    sys.exit(main())
