#!/usr/bin/env python3
"""The Rust source roots under `LOSAT/`, for the checkers that walk the sources or name their items.

No NCBI counterpart: this reads LOSAT's own layout, not ported behavior.

`LOSAT/src` is the package `losat` (the programs, their dispatch, the library API, the Web ABI);
once the crate is split (line LIB, PR "split"), `LOSAT/core/src` is the package `losat-core` (crate
`losat_core`: sequences, ids, databases, input, reports, statistics, the shared command-line layer).
`losat` re-exports each core module at its old path, so a module path (`report::archive`) names the
same module in both layouts; only the file's directory and the crate in a symbol differ.

- A checker that walks or globs the Rust sources reads every root that exists (`roots`,
  `rust_files`); one that names one file keeps the literal path (the split's move script rewrites
  literals).
- `split_path` gives the root of a repository path and the path under it (the module's file path).
- `in_tree` gives the path that a tree names a file by: a checker's table names files as this tree
  has them (split: `LOSAT/core/src/seqdb/`), and a tree with one root (a pull request's base from
  before the split, a test's tree of one crate) has the same file under `LOSAT/src` (the split
  moves `LOSAT/src/<p>` to `LOSAT/core/src/<p>`).
- `crate_of` and `symbol_prefix` give the crate that holds a module, for a checker that matches
  symbol paths in a binary or in rustdoc output (`losat_core::stats::spouge::...` after the split,
  `losat::stats::spouge::...` before it): in a tree with one root every module is `losat`'s; in a
  split tree a module is in the crate of the root that holds its file (`LOSAT/core/src` ->
  `losat_core`, `LOSAT/src` -> `losat`). `LOSAT/tests/crate_layers.tsv` is not read here: it is
  the plan of the split for the tree with one root (`check_program_edges.py` reads it there).

Usage: `sys.path.insert(0, <LOSAT/tests>)`, then `import source_roots`.
"""

from __future__ import annotations

from pathlib import Path

# (root from the repository root, its package's directory, its crate's name, its crate_layers.tsv
# value), the programs' crate first.
ROOTS = (
    ("LOSAT/src", "LOSAT", "losat", "losat"),
    ("LOSAT/core/src", "LOSAT/core", "losat_core", "core"),
)
LOSAT_SRC = ROOTS[0][0]
CORE_SRC = ROOTS[1][0]


def roots(root: Path) -> list[str]:
    """The source roots (from the repository root, with `/`) that are directories under `root`,
    `LOSAT/src` first."""
    return [rel for rel, _, _, _ in ROOTS if (root / rel).is_dir()]


def package_dirs(root: Path) -> list[str]:
    """The package directories (`LOSAT`, `LOSAT/core`) of the source roots under `root`."""
    return [package for rel, package, _, _ in ROOTS if (root / rel).is_dir()]


def rust_files(root: Path, pattern: str = "*.rs") -> list[Path]:
    """Every file matching `pattern` under every source root (`Path.rglob`, links to directories
    not followed), sorted."""
    return sorted(path for rel in roots(root) for path in (root / rel).rglob(pattern))


def split_path(path: str) -> tuple[str, str] | None:
    """(source root, path under it) of a repository path (with `/`) under a source root; None for
    any other path. `LOSAT/core/src/x.rs` -> (`LOSAT/core/src`, `x.rs`)."""
    for rel, _, _, _ in ROOTS:
        if path.startswith(rel + "/"):
            return rel, path[len(rel) + 1:]
    return None


def is_split(root: Path) -> bool:
    """Whether the tree at `root` has the core crate's root (`LOSAT/core/src`)."""
    return (root / CORE_SRC).is_dir()


def in_tree(root: Path, path: str) -> str:
    """`path` (from the repository root, with `/`; a directory may end in `/`) as the tree at
    `root` names it: in a tree with one root, a path under `LOSAT/core/src` is the same path under
    `LOSAT/src`; any other path, and every path in a split tree, is unchanged."""
    if not is_split(root) and path.startswith(CORE_SRC + "/"):
        return f"{LOSAT_SRC}/{path[len(CORE_SRC) + 1:]}"
    return path


def module_file(root: Path, module: str) -> str | None:
    """The file (from the repository root) that holds the module or item `module` (`stats::spouge`,
    without `crate::`) in the tree at `root`: the longest leading part of the path that has a
    file `<part>.rs` or `<part>/mod.rs` under a source root (an item, or an inline module, is in
    its module's file); None when no part has one."""
    parts = module.split("::")
    for n in range(len(parts), 0, -1):
        stem = "/".join(parts[:n])
        for rel in roots(root):
            for name in (f"{stem}.rs", f"{stem}/mod.rs"):
                if (root / rel / name).is_file():
                    return f"{rel}/{name}"
    return None


def crate_of(root: Path, module: str) -> str:
    """The crate (`losat` or `losat_core`) that holds the module or item `module` (`stats::spouge`,
    without `crate::`) in the tree at `root`: `losat` in a tree with one root; in a split tree the
    crate of the root that holds its file (`module_file`). ValueError when a split tree has no
    file for it (a checker that names a module that is not there must not pass silently)."""
    if not is_split(root):
        return ROOTS[0][2]
    file = module_file(root, module)
    if file is None:
        raise ValueError(f"{module}: no file holds this module under {', '.join(roots(root))}")
    found = split_path(file)
    assert found is not None
    return next(crate for rel, _, crate, _ in ROOTS if rel == found[0])


def symbol_prefix(root: Path, module: str) -> str:
    """The prefix of the symbols of `module`'s items in the tree at `root`:
    `losat_core::stats::spouge::` (split) or `losat::stats::spouge::`."""
    return f"{crate_of(root, module)}::{module}::"
