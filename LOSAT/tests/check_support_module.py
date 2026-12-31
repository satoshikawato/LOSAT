#!/usr/bin/env python3
"""A test file starts `losat` through `LOSAT/tests/support`, and gets no new copy of it.

No NCBI counterpart: this checks the layout of LOSAT's own tests.

`LOSAT/tests/support/mod.rs` is the one way to start the `losat` binary in a cleaned environment
(`crate::support::losat()`, `Run`, `temp`, `reach`, `run_local`). Another way is a second command
whose cleaned environment drifts from the first. A file below `LOSAT/tests/` (not `support/`, the
owner, and not `suites/`) fails here when it names `env!("CARGO_BIN_EXE_losat")`, declares
`mod temp_support;`, `mod reach_support;` or `mod run_local_support;` (any visibility), or points a
`#[path]` into one of those directories, unless it did so in the base commit already (the same path,
or the path it was renamed from). Files that do it today are the base's own, so no list is kept: a
new file, a file that goes back to the old way and a new `*_support/` directory with its own `env!`
are errors, and a conversion needs no edit besides the file.

  python3 -I LOSAT/tests/check_support_module.py --root . --base "$(git merge-base HEAD origin/dev)"

Reads the base commit with `git archive` and `git diff` (it has to be in the repository; CI fetches
it, depth 1), never fetches. Standard library only.
"""

from __future__ import annotations

import argparse
import io
import re
import subprocess
import sys
import tarfile
from pathlib import Path

TESTS = "LOSAT/tests"
RUST_FILES = f":(glob){TESTS}/**/*.rs"
OLD_DIRS = "(?:temp|reach|run_local)_support"
OLD_WAY = re.compile(rf'CARGO_BIN_EXE_losat|^\s*(?:pub(?:\([^)]*\))?\s+)?mod\s+{OLD_DIRS}\b|#\[path\s*=\s*"[^"]*\b{OLD_DIRS}/',
                     re.MULTILINE)
ADD_SUPPORT = ('If its suite (LOSAT/tests/suites/<suite>.rs) does not declare the module yet, add '
               '`#[path = "../support/mod.rs"] mod support;` there.')


def old_way(text: str) -> bool:
    """Whether the Rust source starts `losat` itself or takes an older helper module (comment lines do not count)."""
    return bool(OLD_WAY.search("".join(line for line in text.splitlines(keepends=True) if not line.lstrip().startswith("//"))))


def owned(path: str) -> bool:
    """The owner's files: below `support/`; the suite roots only list the files."""
    return path.startswith(f"{TESTS}/support/") or path.startswith(f"{TESTS}/suites/")


def git(root: Path, *args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, check=False)


def base_files(root: Path, base: str) -> set[str]:
    """The files of the base commit that took the old way (the base commit that cannot be read ends the run)."""
    if git(root, "cat-file", "-e", f"{base}^{{commit}}").returncode != 0:
        sys.exit(f"check_support_module: the base commit {base} is not in this repository (fetch it)")
    archive = subprocess.run(["git", "-C", str(root), "archive", "--format=tar", base, "--", RUST_FILES],
                             capture_output=True, check=False)
    if archive.returncode != 0:
        sys.exit(f"check_support_module: git archive {base} failed: {archive.stderr.decode(errors='replace')}")
    found = set()
    with tarfile.open(fileobj=io.BytesIO(archive.stdout)) as tar:
        for member in tar:
            data = tar.extractfile(member) if member.isfile() else None
            if data is not None and old_way(data.read().decode("utf-8", errors="replace")):
                found.add(member.name)
    return found


def renamed_from(root: Path, base: str) -> dict[str, str]:
    """new path -> old path, for the files that git sees as renamed since the base commit (tracked files)."""
    out = git(root, "diff", "--name-status", "-M", "-z", base, "--", RUST_FILES).stdout.decode(errors="replace").split("\0")
    moved, i = {}, 0
    while i < len(out) and out[i]:
        status = out[i]
        if status.startswith(("R", "C")):
            moved[out[i + 2]] = out[i + 1]
            i += 3
        else:
            i += 2
    return moved


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--root", default=".", type=Path)
    parser.add_argument("--base", required=True, help="the commit that the pull request is compared with")
    options = parser.parse_args()
    root = options.root
    if not list((root / TESTS / "suites").glob("*.rs")):
        print(f"check_support_module: no suite root in {root / TESTS / 'suites'}: is --root the repository?", file=sys.stderr)
        return 2
    allowed = base_files(root, options.base)
    moved = renamed_from(root, options.base)
    problems, taken = [], 0
    for file in sorted((root / TESTS).rglob("*.rs")):
        path = file.relative_to(root).as_posix()
        if owned(path) or not old_way(file.read_text(encoding="utf-8", errors="replace")):
            continue
        taken += 1
        if path not in allowed and moved.get(path) not in allowed:
            problems.append(f"{path}: starts `losat` itself (`env!(\"CARGO_BIN_EXE_losat\")`) or takes an older helper module "
                            "(`temp_support`, `reach_support`, `run_local_support`), which it did not in the base commit. Use "
                            f"`crate::support` (`support::losat()`, `support::temp`, `support::reach`, `support::run_local`), "
                            f"{TESTS}/support/mod.rs. {ADD_SUPPORT}")
    for problem in problems:
        print(problem, file=sys.stderr)
    if problems:
        return 1
    print(f"ok: {taken} files below {TESTS}/ keep the old way, all as in the base commit; none is new")
    return 0


if __name__ == "__main__":
    sys.exit(main())
