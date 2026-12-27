#!/usr/bin/env python3
"""Fail when a pull request into dev lengthens a function to less than 20 lines below its bound.

No NCBI counterpart: this checks the length of LOSAT's own functions.

LOSAT/tests/function_size_limit.rs holds every function of LOSAT/src at 1,000 lines, or at its cap,
in `cargo test`. Two pull requests that each keep the bounds can pass them together, and nothing
tests them together before they merge: from 2026-12-24 to 12-26 dev was red three times because a
function had one line too many (#2311, #2351, #2378). A pull request into dev therefore keeps
`MARGIN` lines below the bound of each function that it lengthens; a function that it does not
lengthen may stay as long as it is (Owner, 2026-12-26). dev itself keeps the bounds.

The Rust file is the one place that measures functions and holds the bounds and the margin. This
script unpacks LOSAT/src of the base commit, compiles that file alone (a few seconds, without the
crate) and runs its tests, with the one that needs the base. CI passes the first parent of the merge
commit it checked out, which is dev as the pull request meets it. On a branch:

  python3 -I LOSAT/tests/check_function_size.py --root . --base "$(git merge-base HEAD origin/dev)"

It reads the working tree and the base commit, which has to be in the repository, and fetches nothing.

Usage: check_function_size.py [--root DIR] --base COMMIT
Exit status 0 when every test passes, 1 otherwise.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

MODULE = "function_size_limit"
# The tests that read LOSAT/src. A run in which one of them did not pass by name is a failure, so
# that a renamed test does not end the check in silence.
REQUIRED = ("functions_stay_within_their_caps", "lengthened_functions_keep_the_margin")


def unpack_base(root: Path, base: str, into: Path) -> Path:
    """LOSAT/src of the base commit below `into`."""
    archive = into / "base.tar"
    subprocess.run(
        ["git", "-C", str(root), "archive", "--format=tar", "-o", str(archive), base, "LOSAT/src"],
        check=True,
    )
    with tarfile.open(archive) as tar:
        tar.extractall(into, filter="data")
    return into / "LOSAT" / "src"


def build(root: Path, into: Path) -> Path:
    """The tests of function_size_limit.rs as a program of their own."""
    source, program = into / "main.rs", into / MODULE
    module = (root / "LOSAT" / "tests" / f"{MODULE}.rs").as_posix()
    source.write_text(f'#[path = "{module}"]\nmod {MODULE};\n', encoding="utf-8")
    # In LOSAT/, so that rustup takes the repository's toolchain. The file is compiled without its
    # callers in the crate's tests: its `pub(super)` items would be reported as unused.
    subprocess.run(
        [os.environ.get("RUSTC", "rustc"), "--edition", "2021", "--test", "-C", "opt-level=1",
         "--cap-lints", "allow", str(source), "-o", str(program)],
        check=True,
        cwd=root / "LOSAT",
        env={**os.environ, "CARGO_MANIFEST_DIR": str(root / "LOSAT")},
    )
    return program


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--base", required=True, help="the commit that the pull request is compared with")
    args = parser.parse_args()
    root = args.root.resolve()
    with tempfile.TemporaryDirectory(prefix="function-size-") as scratch:
        into = Path(scratch)
        try:
            base = unpack_base(root, args.base, into)
            program = build(root, into)
        except subprocess.CalledProcessError as error:
            print(f"::error::{error.cmd[0]} failed with exit status {error.returncode}", flush=True)
            return 1
        run = subprocess.run(
            [str(program), "--include-ignored"],
            env={**os.environ, "LOSAT_FUNCTION_SIZE_BASE": str(base), "RUST_BACKTRACE": "0"},
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
    print(run.stdout, end="")
    lines = run.stdout.splitlines()
    missing = [name for name in REQUIRED if f"test {MODULE}::{name} ... ok" not in lines]
    if run.returncode == 0 and not missing:
        return 0
    print(f"::error::function size: not passed: {', '.join(missing) or 'see above'}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
