#!/usr/bin/env python3
"""Tests use the shared modules for what they share, and get no new copy of them.

No NCBI counterpart: this checks the layout of LOSAT's own tests.

Two rules, both against the base commit:

1. `LOSAT/tests/support/mod.rs` is the one way to start the `losat` binary in a cleaned environment
(`crate::support::losat()`, `Run`, `temp`, `reach`, `run_local`). Another way is a second command
whose cleaned environment drifts from the first. A file below `LOSAT/tests/` (not `support/`, the
owner, and not `suites/`) fails here when it names `env!("CARGO_BIN_EXE_losat")`, declares
`mod temp_support;`, `mod reach_support;` or `mod run_local_support;` (any visibility), or points a
`#[path]` into one of those directories, unless it did so in the base commit already (the same path,
or the path it was renamed from). Files that do it today are the base's own, so no list is kept: a
new file, a file that goes back to the old way and a new `*_support/` directory with its own `env!`
are errors, and a conversion needs no edit besides the file.

2. `LOSAT/src/utils/random_tests.rs` (`crate::utils::random_tests::Random`) is the one generator of
pseudorandom numbers of the unit tests. A file of unit tests below `LOSAT/src/` (`*_tests.rs`,
`tests.rs`, `tests_*.rs`, or a file in a directory of such a name) fails here when it holds more
steps of a generator than in the base commit (the same path, or the path it was renamed from). Counted
are the spellings that the repository has had: a xorshift (`x ^= x << 13` or `25`, `x = x ^ (x << 13)`),
a linear congruential step (`.wrapping_mul(M).wrapping_add(number)`, M one of the usual multipliers) and
SplitMix64's (`>> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9)`). A generator that the base commit has may
stay where it is.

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
SOURCE = "LOSAT/src"
SOURCE_FILES = f":(glob){SOURCE}/**/*.rs"
RANDOM = f"{SOURCE}/utils/random_tests.rs"
OLD_DIRS = "(?:temp|reach|run_local)_support"
OLD_WAY = re.compile(rf'CARGO_BIN_EXE_losat|^\s*(?:pub(?:\([^)]*\))?\s+)?mod\s+{OLD_DIRS}\b|#\[path\s*=\s*"[^"]*\b{OLD_DIRS}/',
                     re.MULTILINE)

UNIT_TESTS = re.compile(r"(?:^|/)(?:tests|tests_\w+|\w+_tests)(?:\.rs$|/)")
MULTIPLIER = "(?:6364136223846793005|0x5851f42d4c957f2d|1103515245|0x41c64e6d|1664525|0x19660d|22695477|69069)"
NUMBER_TYPE = "(?:_?[ui](?:32|64))?"
GENERATOR_STEP = re.compile(
    rf"(?<![*\w.])(?P<x>[*\w.]+)\^=\(?(?P=x)<<(?:13|25)\b"
    rf"|(?<![*\w.])(?P<y>[*\w.]+)=(?P=y)\^\((?P=y)<<(?:13|25)\)"
    rf"|wrapping_mul\({MULTIPLIER}{NUMBER_TYPE}\)\.wrapping_add\(\d\w*\)"
    rf"|>>30\)+\.wrapping_mul\(0xbf58476d1ce4e5b9", re.IGNORECASE)
COMMENT = re.compile(r"//[^\n]*|/\*.*?\*/", re.DOTALL)


def generator_steps(text: str) -> int:
    """The steps of generators of pseudorandom numbers in the Rust source (comments do not count)."""
    # A chain of calls over several lines is one expression; a blank stays only between two words.
    code = re.sub(r"(?<!\w)\s+|\s+(?!\w)", "", COMMENT.sub(" ", text))
    # `1_103_515_245` is 1103515245.
    return len(GENERATOR_STEP.findall(re.sub(r"(?<=[\da-fA-F])_(?=[\da-fA-F])", "", code)))


def unit_tests(path: str) -> bool:
    """A file of unit tests, but for the owner of the generators."""
    return path != RANDOM and bool(UNIT_TESTS.search(path.removeprefix(f"{SOURCE}/")))


def old_way(text: str) -> bool:
    """Whether the Rust source starts `losat` itself or takes an older helper module (comment lines do not count)."""
    return bool(OLD_WAY.search("".join(line for line in text.splitlines(keepends=True) if not line.lstrip().startswith("//"))))


def owned(path: str) -> bool:
    """The owner's files: below `support/`; the suite roots only list the files."""
    return path.startswith(f"{TESTS}/support/") or path.startswith(f"{TESTS}/suites/")


def git(root: Path, *args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, check=False)


def base_texts(root: Path, base: str, files: str) -> dict[str, str]:
    """path -> text of the base commit's `files` (a base commit that cannot be read ends the run)."""
    if git(root, "cat-file", "-e", f"{base}^{{commit}}").returncode != 0:
        sys.exit(f"check_support_module: the base commit {base} is not in this repository (fetch it)")
    archive = git(root, "archive", "--format=tar", base, "--", files)
    if archive.returncode != 0:
        sys.exit(f"check_support_module: git archive {base} failed: {archive.stderr.decode(errors='replace')}")
    texts = {}
    with tarfile.open(fileobj=io.BytesIO(archive.stdout)) as tar:
        for member in tar:
            data = tar.extractfile(member) if member.isfile() else None
            if data is not None:
                texts[member.name] = data.read().decode("utf-8", errors="replace")
    return texts


def renamed_from(root: Path, base: str, files: str) -> dict[str, str]:
    """new path -> old path, for the files that git sees as renamed since the base commit (tracked files)."""
    out = git(root, "diff", "--name-status", "-M", "-z", base, "--", files).stdout.decode(errors="replace").split("\0")
    moved, i = {}, 0
    while i < len(out) and out[i]:
        status = out[i]
        if status.startswith(("R", "C")):
            moved[out[i + 2]] = out[i + 1]
            i += 3
        else:
            i += 2
    return moved


def losat_starts(root: Path, base: str, problems: list[str]) -> int:
    """Rule 1: adds a problem for each new file of the old way; the number of files that keep it."""
    allowed = {path for path, text in base_texts(root, base, RUST_FILES).items() if old_way(text)}
    moved = renamed_from(root, base, RUST_FILES)
    taken = 0
    for file in sorted((root / TESTS).rglob("*.rs")):
        path = file.relative_to(root).as_posix()
        if owned(path) or not old_way(file.read_text(encoding="utf-8", errors="replace")):
            continue
        taken += 1
        if path not in allowed and moved.get(path) not in allowed:
            problems.append(f"{path}: starts `losat` itself (`env!(\"CARGO_BIN_EXE_losat\")`) or takes an older helper module "
                            "(`temp_support`, `reach_support`, `run_local_support`), which it did not in the base commit. Use "
                            f"`crate::support` (`support::losat()`, `support::temp`, `support::reach`, `support::run_local`), "
                            f"{TESTS}/support/mod.rs.")
    return taken


def generators(root: Path, base: str, problems: list[str]) -> int:
    """Rule 2: adds a problem for each file with a new generator; the number of files that keep one."""
    steps = {}
    for file in sorted((root / SOURCE).rglob("*.rs")):
        path = file.relative_to(root).as_posix()
        if unit_tests(path) and (count := generator_steps(file.read_text(encoding="utf-8", errors="replace"))):
            steps[path] = count
    if not steps:
        return 0
    before = base_texts(root, base, SOURCE_FILES)
    moved = renamed_from(root, base, SOURCE_FILES)
    for path, count in steps.items():
        if count > generator_steps(before.get(path, before.get(moved.get(path, ""), ""))):
            problems.append(f"{path}: has a generator of pseudorandom numbers that it did not have in the base commit (one "
                            "that came from another file is converted with the move). Use "
                            "`crate::utils::random_tests::Random` (`Random::xorshift(seed)`, `xorshift_star`, `lcg`, "
                            f"`splitmix`; `next`, `below`, `between`, `unit`, `pick`, `picks`), {RANDOM}.")
    return len(steps)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--root", default=".", type=Path)
    parser.add_argument("--base", required=True, help="the commit that the pull request is compared with")
    options = parser.parse_args()
    root = options.root
    if not list((root / TESTS / "suites").glob("*.rs")):
        print(f"check_support_module: no suite root in {root / TESTS / 'suites'}: is --root the repository?", file=sys.stderr)
        return 2
    problems: list[str] = []
    taken = losat_starts(root, options.base, problems)
    left = generators(root, options.base, problems)
    for problem in problems:
        print(problem, file=sys.stderr)
    if problems:
        return 1
    print(f"ok: {taken} files below {TESTS}/ start `losat` the old way and {left} unit test files below {SOURCE}/ have a "
          "generator of their own, all as in the base commit; none is new")
    return 0


if __name__ == "__main__":
    sys.exit(main())
