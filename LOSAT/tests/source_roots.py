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
- `crate_of` and `symbol_prefix` give the crate that holds a module, for a checker that matches
  symbol paths in a binary or in rustdoc output (`losat_core::stats::spouge::...` after the split,
  `losat::stats::spouge::...` before it): in a tree with one root every module is `losat`'s; in a
  split tree a module is in the crate that `LOSAT/tests/crate_layers.tsv` names for it (its longest
  listed prefix, read by `check_program_edges.load_crate_layers`, the table's one reader).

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
CRATE_LAYERS = "LOSAT/tests/crate_layers.tsv"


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


def crate_of(root: Path, module: str) -> str:
    """The crate (`losat` or `losat_core`) that holds the module or item `module` (`stats::spouge`,
    without `crate::`) in the tree at `root`."""
    if not is_split(root):
        return ROOTS[0][2]
    import check_program_edges as program_edges  # the table's reader (it imports this module)

    rows = program_edges.load_crate_layers(root / CRATE_LAYERS)
    layer = program_edges.CrateLayers(rows, set()).crate(tuple(module.split("::")))
    for _, _, crate, value in ROOTS:
        if value == layer:
            return crate
    raise ValueError(f"{CRATE_LAYERS}: {module}: no crate for the layer {layer!r}")


def symbol_prefix(root: Path, module: str) -> str:
    """The prefix of the symbols of `module`'s items in the tree at `root`:
    `losat_core::stats::spouge::` (split) or `losat::stats::spouge::`."""
    return f"{crate_of(root, module)}::{module}::"
