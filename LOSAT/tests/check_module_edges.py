#!/usr/bin/env python3
"""Keep the references between the top-level modules of `LOSAT/src/` from growing in number.

No NCBI counterpart: this checks LOSAT's own module structure, not ported behavior.

The top-level modules are those `LOSAT/src/lib.rs` declares. The SWEBOK audit of 2026-12-22 found 35
of 39 in one dependency cycle (17 on 2026-11-08), so a change to one can break nearly any other.
`check_program_edges.py` layers the programs under `algorithm/`; this check sets no layering. It
freezes the edges there are, so that the cycle can only come apart.

An edge A -> B is a place in module A (its file, its child modules, its inline modules) that names
module B, A != B:
- a path from `crate::`, `$crate::` (the macro's own module is A) or a `super::` chain that leaves
  A, each leaf of a `use` group and a `pub use` too; a name that lib.rs re-exports
  (`pub use cli::main_entry::main_entry;`) is of the module it comes from, and an item lib.rs itself
  defines is of none;
- `include!`, `include_str!` or `include_bytes!` of a file in B's directory.
The walk of the module tree, the masking of comments and literals and the test-code rule are
check_program_edges.py's. An edge's scope is `code` when it has a site outside test code, else `test`.

`LOSAT/tests/module_edges.tsv` lists the edges (`src<TAB>dst<TAB>scope`). It only shrinks: delete a
row when its edge goes, and never add one (move the item to a module that both sides use already, or
below them). The check reports, one tab-separated line each with the first site and its path:
- UNEXPECTED: an edge that is not listed, or a listed `test` edge that now has code sites; also a
  path that names the crate root itself (`use super::*;` in a top-level module, `use crate as c;`)
  or a name lib.rs does not give, which would hide the module it reaches;
- STALE: a listed edge that is gone, or a listed `code` edge whose sites are all test code now;
- ADDED (with `--base`): a row that the list at the base commit has not, or has as `test` only,
  between two modules that lib.rs declares there (the edges of a new module may be listed).

Not seen: a type or trait of B used without its name (inference, method calls); an item of B named
through a re-export in C (A -> C and C -> B are seen); `#[macro_use]` scope; code brought in by
`include!`; a path built with `concat!`; files outside `LOSAT/src/`, `main.rs` and lib.rs's own code.

Usage: python3 LOSAT/tests/check_module_edges.py --root . [--base <commit>]
       python3 LOSAT/tests/check_module_edges.py --root . --list
       (`--list` prints every edge; `--list | cut -f1-3` gives the list's rows; CI passes the base
       of a pull request into dev and fetches it first)
Exit status: 0 clean, 1 findings, 2 a source file, the list or the base could not be read or is
malformed, or a `mod x;` or a `use` of lib.rs cannot be followed.
"""

from __future__ import annotations

import argparse
import posixpath
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_owner_sites import BaseCommit  # noqa: E402  (a sibling checker: one reader of a base commit)
from check_program_edges import (  # noqa: E402  (a sibling checker: one masking, one module walk)
    SRC_DIR,
    VISIBILITY_IN_RE,
    Edge,
    Site,
    SourceFile,
    parse_listed,
    parse_use_tree,
    parsed,
    print_list,
    read_utf8,
    resolve,
    walk_modules,
)

LIST_PATH = "LOSAT/tests/module_edges.tsv"
LIB_PATH = "/".join(SRC_DIR) + "/lib.rs"
ROOT_NAME = "crate"

# As check_program_edges.REF_RE, and `$crate::` too.
REF_RE = re.compile(r"(?<![A-Za-z0-9_:])(?:crate|super|self\s*::\s*super)\s*::")
ROOT_ALIAS_RE = re.compile(r"(?<![A-Za-z0-9_$:])crate\s+as\s")
INCLUDE_RE = re.compile(r"\binclude(?:_str|_bytes)?\s*!\s*[(\[{]")
STRING_RE = re.compile(r'\s*"([^"\\]*)"')
USE_RE = re.compile(r"\buse\s")
AS_RE = re.compile(r"\s*as\s+(?:r#)?([A-Za-z_][A-Za-z0-9_]*)")
ROOT_ITEM_RE = re.compile(
    r"\b(?:const|static|fn|struct|enum|union|trait|type|macro_rules\s*!)\s+(?:mut\s+)?"
    r"([A-Za-z_][A-Za-z0-9_]*)"
)


@dataclass
class Root:
    """What the names right under `crate::` are."""

    modules: frozenset[str]
    reexports: dict[str, str]  # name -> the module it comes from
    items: frozenset[str]  # defined in lib.rs


@dataclass
class Graph:
    root: Root
    edges: dict[tuple[str, str], Edge]  # (src, dst) -> edge, sorted
    opaque: dict[str, Edge]  # src -> its paths that hide which module they reach


def read_root(lib: SourceFile) -> Root:
    def top(offset: int) -> bool:
        return not lib.inline_chain(offset)

    modules = frozenset(d.name for d in lib.mods + lib.inline_mods if top(d.at))
    reexports: dict[str, str] = {}
    for m in USE_RE.finditer(lib.masked):
        if not top(m.start()):
            continue
        leaves, end = parse_use_tree(lib.masked, m.end())
        renamed = AS_RE.match(lib.masked, end)
        for leaf in leaves:
            path = leaf[1:] if leaf and leaf[0] in ("crate", "self") else leaf
            if not path or path[0] not in modules:
                continue
            if path[-1] == "*" or re.search(r"\sas\s", lib.masked[m.end() : end]):
                raise ValueError(f"{LIB_PATH}:{lib.line(m.start())}: a glob, or a rename in a group, "
                                 "of a module's items, which this check cannot follow: name each item "
                                 "in a `use` of its own")
            reexports[renamed.group(1) if renamed else path[-1]] = path[0]
    items = frozenset(m.group(1) for m in ROOT_ITEM_RE.finditer(lib.masked) if top(m.start()))
    return Root(modules, reexports, items)


def included_module(source: SourceFile, end: int, modules: frozenset[str]) -> tuple[str, ...] | None:
    """The path under `LOSAT/src/` of the file that the `include*!(` ending at `end` names, when
    it is in a top-level module's directory."""
    m = STRING_RE.match(source.text, end)
    if m is None:
        return None
    path = posixpath.normpath(posixpath.join(posixpath.dirname(source.rel), m.group(1)))
    parts = tuple(path.split("/"))
    return parts if parts[0].removesuffix(".rs") in modules else None


def scan(repository: Path) -> Graph:
    src_root = repository.joinpath(*SRC_DIR)
    if not (src_root / "lib.rs").is_file():
        raise ValueError(f"{src_root}: no lib.rs (is --root the repository root?)")
    sources, contexts, _ = walk_modules(src_root)
    root = read_root(parsed(src_root, sources, "lib.rs"))
    edges: dict[tuple[str, str], Edge] = {}
    opaque: dict[str, Edge] = {}
    prefix = "/".join(SRC_DIR) + "/"
    for rel in sorted(contexts):
        ctx = contexts[rel]
        source = parsed(src_root, sources, rel)
        masked = source.masked

        def add(at: int, src: str, dst: str | None, target: tuple[str, ...]) -> None:
            if dst == src:
                return
            edge = (opaque.setdefault(src, Edge(src, ROOT_NAME)) if dst is None
                    else edges.setdefault((src, dst), Edge(src, dst)))
            test = ctx.test or source.in_test(at)
            site = Site(prefix + rel, source.line(at), target, test)
            (edge.test if test else edge.code).append(site)

        def module_at(at: int) -> tuple[str, ...]:
            return ctx.modpath + tuple(decl.name for decl in source.inline_chain(at))

        for m in REF_RE.finditer(masked):
            at = m.start()
            here = module_at(at)
            if not here or VISIBILITY_IN_RE.search(masked, max(0, at - 16), at):
                continue  # lib.rs itself; `pub(in crate::a::b)` names an ancestor
            for leaf in parse_use_tree(masked, at)[0]:
                target = resolve(leaf, here) if leaf else None
                if target is None or (target and target[0] in root.items):
                    continue
                name = target[0] if target else ""
                add(at, here[0], name if name in root.modules else root.reexports.get(name), target)
        for m in ROOT_ALIAS_RE.finditer(masked):
            here = module_at(m.start())
            if here:
                add(m.start(), here[0], None, ())
        for m in INCLUDE_RE.finditer(masked):
            here = module_at(m.start())
            target = included_module(source, m.end(), root.modules) if here else None
            if target is not None:
                add(m.start(), here[0], target[0].removesuffix(".rs"), target)
    return Graph(root, dict(sorted(edges.items())), dict(sorted(opaque.items())))


def largest_cycle(edges: Iterable[tuple[str, str]]) -> list[str]:
    """The modules of the largest set in which each reaches every other (empty: no cycle)."""
    after: dict[str, set[str]] = {}
    for src, dst in edges:
        after.setdefault(src, set()).add(dst)
    reach: dict[str, set[str]] = {}
    for start in after:
        seen: set[str] = set()
        stack = [start]
        while stack:
            for following in after.get(stack.pop(), ()):
                if following not in seen:
                    seen.add(following)
                    stack.append(following)
        reach[start] = seen
    cycles = [sorted(n for n in seen if start in reach.get(n, ())) for start, seen in reach.items()]
    return max(cycles, key=len, default=[])


def added_rows(
    listed: dict[tuple[str, str], str], base: BaseCommit
) -> list[tuple[tuple[str, str], str]] | None:
    """The rows (with their scope) that the list at the base has not, between two modules of the
    base's lib.rs (None: the base has no list)."""
    text = base.show(LIST_PATH)
    lib = base.show(LIB_PATH)
    if text is None or lib is None:
        return None
    before = parse_listed(text, f"{base.sha}:{LIST_PATH}")
    modules = read_root(SourceFile("lib.rs", lib)).modules
    return [(key, scope) for key, scope in listed.items()
            if before.get(key) not in (scope, "code") and modules.issuperset(key)]


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--base", help="the commit whose list the rows are compared with")
    parser.add_argument("--list", action="store_true",
                        help="print every edge with its code and test sites and first site")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    added = None
    try:
        graph = scan(root)
        if args.list:
            print_list(graph.edges)
            return 0
        listed = parse_listed(read_utf8(root / LIST_PATH), LIST_PATH)
        if args.base:
            base = BaseCommit(root, args.base)
            base.check()
            added = added_rows(listed, base)
    except (OSError, ValueError) as error:
        print(f"module-edge ratchet error: {error}", file=sys.stderr)
        return 2
    findings = 0

    def report(kind: str, edge: str, scope: str, site: Site | None, text: str) -> None:
        nonlocal findings
        findings += 1
        where = f"{site.where()}\t{site.reference()}" if site else "-\t-"
        print(f"{kind}\t{edge}\t{scope}\t{where}\t{text}")

    for edge in graph.opaque.values():
        report("UNEXPECTED", f"{edge.src} -> {ROOT_NAME}", edge.scope, edge.first(),
               "names the crate root itself, or a name that lib.rs does not give, which hides the "
               "module it reaches: name the module in the path")
    for key, edge in graph.edges.items():
        if listed.get(key) not in (edge.scope, "code"):
            was = " (listed as test only)" if key in listed else ""
            report("UNEXPECTED", f"{edge.src} -> {edge.dst}", edge.scope + was, edge.first(),
                   f"new reference between top-level modules: take the item from a module that "
                   f"{edge.src} uses already, or move it to one that both use ({LIST_PATH} only "
                   "shrinks)")
    for (src, dst), scope in listed.items():
        now = graph.edges.get((src, dst))
        if now is None:
            report("STALE", f"{src} -> {dst}", scope, None,
                   f"the edge is gone (good): delete its row from {LIST_PATH}")
        elif scope == "code" and now.scope == "test":
            report("STALE", f"{src} -> {dst}", scope, now.first(),
                   f"only test code has the edge now (good): make its row `test` in {LIST_PATH}")
    for (src, dst), scope in added or ():
        report("ADDED", f"{src} -> {dst}", scope, None,
               f"a row that {LIST_PATH} at {args.base} has not: the list only shrinks")
    if args.base and added is None:
        print(f"NOTE\t{LIST_PATH} is not at {args.base}: its rows were compared with nothing")

    code = [key for key, edge in graph.edges.items() if edge.code]
    print(f"module-edge ratchet: {len(graph.root.modules)} modules, {len(graph.edges)} edges "
          f"({len(code)} in code, {len(graph.edges) - len(code)} in test code only), largest cycle "
          f"in code {len(largest_cycle(code))} modules, {findings} findings")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
