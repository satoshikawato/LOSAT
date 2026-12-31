#!/usr/bin/env python3
"""A test file of a suite starts `losat` through `LOSAT/tests/support`, and holds no copy of it.

No NCBI counterpart: this checks the layout of LOSAT's own tests.

`LOSAT/tests/support/mod.rs` is the one way to start the `losat` binary in a cleaned environment
(`crate::support::losat()`, `Run`, `temp`, `reach`, `run_local`). A file that is a member of a suite
(`#[path]` module of `LOSAT/tests/suites/<name>.rs`) fails here when it names
`env!("CARGO_BIN_EXE_losat")` itself or declares `mod temp_support;`, `mod reach_support;` or
`mod run_local_support;`: each of those is a second way to build the command, whose cleaned
environment then drifts from the first. The owners stay out of the rule: the files below `support/`
and the `*_support/` directories, and the `run_local_<program>.rs` harnesses.

The files that do it today are rows of `LOSAT/tests/support_module_exceptions.txt`, one path per line,
sorted. The list only shrinks: a row of a file that was converted, deleted or is no suite member is
an error (it is stale), and `check_support_module.py --fix` removes such rows (and sorts the rest);
`--fix` never adds one. Standard library only.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

TESTS = "LOSAT/tests"
LIST = f"{TESTS}/support_module_exceptions.txt"
FIX = "python3 LOSAT/tests/check_support_module.py --fix"
PATH_ATTRIBUTE = re.compile(r'#\[path\s*=\s*"\.\./([^"]+\.rs)"\]')
OWN_COMMAND = re.compile(r"CARGO_BIN_EXE_losat")
OLD_MODULE = re.compile(r"^\s*(?:pub\s+)?mod\s+(?:temp|reach|run_local)_support\b", re.MULTILINE)


def members(root: Path) -> list[str]:
    """The files that a suite declares, relative to the repository root, less the owners."""
    found = set()
    for suite in sorted((root / TESTS / "suites").glob("*.rs")):
        for rel in PATH_ATTRIBUTE.findall(suite.read_text(encoding="utf-8")):
            parts = rel.split("/")
            if parts[0] == "support" or parts[0].endswith("_support") or parts[-1].startswith("run_local_"):
                continue
            found.add(f"{TESTS}/{rel}")
    return sorted(found)


def uses_own_way(root: Path, path: str) -> bool:
    file = root / path
    if not file.is_file():
        return False
    text = "".join(line for line in file.read_text(encoding="utf-8").splitlines(keepends=True)
                   if not line.lstrip().startswith("//"))
    return bool(OWN_COMMAND.search(text) or OLD_MODULE.search(text))


def read_rows(root: Path) -> tuple[list[str], list[str]]:
    """(the comment and blank lines of the list file, its rows in file order)."""
    file = root / LIST
    lines = file.read_text(encoding="utf-8").splitlines() if file.is_file() else []
    rows = [line.strip() for line in lines if line.strip() and not line.lstrip().startswith("#")]
    return [line for line in lines if not line.strip() or line.lstrip().startswith("#")], rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--root", default=".", type=Path)
    parser.add_argument("--fix", action="store_true", help="remove the stale rows of the list and sort it")
    options = parser.parse_args()
    root = options.root
    header, rows = read_rows(root)
    member_set = set(members(root))
    offenders = {path for path in member_set if uses_own_way(root, path)}

    stale = [row for row in rows if row not in offenders]
    kept = sorted(set(rows) - set(stale))
    if options.fix and (stale or kept != rows):
        (root / LIST).write_text("\n".join([*header, *kept]) + "\n", encoding="utf-8")
        print(f"{LIST}: removed {len(stale)} stale row(s), {len(kept)} left")
        stale, rows = [], kept

    problems = []
    for path in sorted(offenders - set(rows)):
        problems.append(f"{path}: starts `losat` itself (`env!(\"CARGO_BIN_EXE_losat\")`) or declares "
                        "`mod temp_support;`/`mod reach_support;`/`mod run_local_support;`. Use the suite's "
                        "`crate::support` (`support::losat()`, `support::temp`, `support::reach`, "
                        f"`support::run_local`); {TESTS}/support/mod.rs is the one way, and {LIST} only shrinks.")
    for row in stale:
        why = ("a file that is no member of a suite" if row not in member_set
               else "a file that no longer starts `losat` itself")
        problems.append(f"{LIST}: stale row {row} ({why}). Remove it with: {FIX}")
    if not stale and rows != sorted(set(rows)):
        problems.append(f"{LIST}: rows must be sorted, one path per line, none twice. Fix it with: {FIX}")
    for problem in problems:
        print(problem, file=sys.stderr)
    if problems:
        return 1
    print(f"ok: {len(member_set)} suite members, {len(rows)} listed exceptions")
    return 0


if __name__ == "__main__":
    sys.exit(main())
