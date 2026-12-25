#!/usr/bin/env python3
"""Keep the references between the programs under `LOSAT/src/algorithm/` from growing in number.

No NCBI counterpart: this checks LOSAT's own module structure, not ported behavior.

The programs are the directories right under `LOSAT/src/algorithm/` (blastn, blastp, blastx,
common, psiblast, pssm_search, tblastn and tblastx at 2026-11-07). In the SWEBOK audit of 2026-11-04
(KA3, S9) each of them reached every other through cycles (common -> blastn -> common, tblastx ->
blastx -> tblastx, ...), so a change to any program could break any other. They are layered,
bottom to top,

    common < blastn < tblastx < blastp < tblastn < blastx

and a program uses only the programs below it; `common` uses none. psiblast and pssm_search are
not layered yet (see LAYERS).

An edge A -> B is a reference from a module under `algorithm::A` to one under `algorithm::B`,
A != B. A reference is every `crate::...` path and `super::` (or `self::super::`) chain, resolved
to an absolute module path through the real module tree (from `lib.rs` through `mod x;`,
`#[path = "..."]` and inline `mod x { ... }`, which add a level for `super::`), with `use` groups
expanded (`{a, b::{c, d}}` gives one site per leaf). Comments, string literals and char literals
are blanked first; the `pub(in ...)` visibility is not a reference. A site is test code when it
is inside an item, statement or field under a `cfg` that requires `test` (`all(test, x)`;
`any(test, x)` is code), inside a `#[test]` fn, or in a file reached through a
`#[cfg(test)] mod x;` (transitively) or under an inner `#![cfg(test)]`. An edge's scope is `code`
when it has a site outside test code, else `test`.

`LOSAT/tests/program_edges.tsv` lists the reviewed edges (`src<TAB>dst<TAB>scope`). Rows are added
only by review, for an edge down the layering; remove a row when its edge goes (fewer edges are
welcome). The ratchet reports, one tab-separated line each with the first site and the referenced
path:
- UNEXPECTED: an edge that is not listed, or a listed `test` edge that now has code sites; also a
  path from a program that names the `algorithm` module itself (`use super::*;` in a program's
  root, `use crate::algorithm;`, an alias of it, an item of `algorithm/mod.rs`), which would hide
  the program it reaches (`algorithm::blastx::f()` after such an import);
- STALE: a listed edge that is gone, or a listed `code` edge whose sites are all test code now;
- UPWARD: an edge up the layering, listed or not (it is never also reported as UNEXPECTED).

Not seen, by design or as known limits: `$crate::` paths (macros); a reference that passes through
a module outside the programs (a re-export in `api/`, `blastinput/` or another top-level module,
or in a module under `algorithm/` that is not a program directory); a file brought in by
`include!`; a file outside `LOSAT/src/` that test code brings in by `#[path]` (test sites are not
counted). A `mod x;` under `algorithm` whose file cannot be found, or one with
`#[cfg_attr(..., path = "...")]`, stops the check (exit 2) instead of being skipped.

The crate layer (while `LOSAT/tests/crate_layers.tsv` exists; the split of the crate into
`losat-core` and `losat` removes it and this part, as the compiler then enforces the layer): the
table gives each module the crate it goes into, `core` (the base layer) or `losat` (the programs);
a row covers its module's children unless a child has its own row, `crate` is the root's own items,
and a row may name an item of lib.rs. The whole crate is walked (a `mod x;` anywhere that cannot be
followed stops the check), and a reference is also a bare path that starts with a name bound to a
module: a child module (`reader::f`, `self::reader::f`), a module imported by `use` (with its `as`
name) and the names of a module imported by a glob (`use super::*;`). It reports, besides the
lines above,
- UPWARD-CRATE: a reference from a `core` module to a `losat` module, in code or test code (test
  code of the base crate cannot name a program either), one line per pair of modules (cut to two
  levels, or to a longer row) with its first site;
- CROSS-IMPL: an inherent `impl T` in a `losat` module whose `T` (a struct, enum or union, named by
  a path, a `use` or a glob) is in a `core` module; another crate cannot hold it;
- UNLISTED-CRATE: a top-level module without a row; STALE-CRATE: a row that names no module and
  no item of lib.rs.
It also reports what keeps a crate from holding only its own directory (a package cannot read a
file of another package's directory, so the split's move and `cargo publish` fail), both ways:
DATA, an `include_str!`, `include_bytes!` or `include!` in a module of one crate of a file under
`LOSAT/src/` that a module of the other crate owns (its path a literal relative to the file, or a
`concat!` of `env!("CARGO_MANIFEST_DIR")` and literals; a path cut by a piece that is not a literal,
such as `$file`, reads every file of the directory it reaches); DATA-RUNTIME, the same at run time
through `env!("CARGO_MANIFEST_DIR")` (as itself or first in a `concat!`, maybe in `Path::new(..)`,
then `.join("...")`, `.parent()`, `.unwrap()`), where a directory read reads every file below it
(a scan of `src/` counts from either crate); both one line per pair of modules, as UPWARD-CRATE.
A file's owner is the module of the deepest module directory that holds it (where a module's
`mod x;` files are looked for: `foo/` for `foo.rs`; a `#[path]` file never owns another module's
directory), the root row for a file right in `LOSAT/src/`; a file outside `LOSAT/src/` (fixtures,
docs) is never one. NESTED: a module whose crate is not that of the module that declares it
(`mod x;`, `#[path]` or inline; the crate root declares the top-level modules of both), and a
`#[path]` module whose file lies, outside the declaring file's directory and its module's
directory, in a directory of the other crate. The count line's `total` is what the split needs at
0: UPWARD-CRATE, CROSS-IMPL, DATA, DATA-RUNTIME and NESTED.
Not seen there: `$crate::` paths, the code of `include!`d files, a path through an imported item
(`use a::T;` and `T::f()` count once, at the `use`), type aliases as impl targets, macros by their
textual scope (`ncbi_blast_release!`), and a data path held in a variable (`let root =
Path::new(env!(..)); root.join(..)`) or put together by `format!`.

Usage: python3 LOSAT/tests/check_program_edges.py --root .
       python3 LOSAT/tests/check_program_edges.py --root . --list
       (`--list` prints every edge; `--list | cut -f1-3` regenerates the list's rows)
       python3 LOSAT/tests/check_program_edges.py --root . --list-crate
       (every site of every core -> losat edge, and every CROSS-IMPL, DATA, DATA-RUNTIME and
       NESTED site)
Exit status: 0 clean, 1 findings, 2 a source file, the list or the crate table could not be read
or is malformed, or a `mod x;` under `algorithm` (or, with the crate table, anywhere) cannot be
followed.
"""

from __future__ import annotations

import argparse
import bisect
import os
import posixpath
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

import source_roots  # noqa: E402  (the Rust source roots: LOSAT/src, LOSAT/core/src once split)

# Bottom to top: a program may use only the ones before it, and `common` (the first) uses none.
# psiblast and pssm_search are left out until their cycle with blastp (blastp -> psiblast,
# blastp -> pssm_search and back) is cut; that step inserts them after blastp
# (`blastp < pssm_search < psiblast`). Until then only edges between two programs listed here are
# checked, except that nothing may leave `common`.
LAYERS = ("common", "blastn", "tblastx", "blastp", "tblastn", "blastx")
SRC_DIR = ("LOSAT", "src")
ALGORITHM = "algorithm"
EDGES_HEADER = ("src", "dst", "scope")
SCOPES = ("code", "test")

# Where a comment, string or char literal may start, found left to right (each branch starts with
# a literal, so the regex engine skips the code between them quickly). Prefixes (`b`, `c`, `r#`,
# `br`, `cr`) are read backwards from the quote. A block comment nests; a raw string ends at `"`
# plus as many `#` as it opened with; a char literal needs its closing quote, so a lifetime (`'a`)
# is never one.
CANDIDATE_RE = re.compile(r"/[/*]|\"|'")
CHAR_RE = re.compile(r"'(?:[^'\\\n]|\\(?:x[0-9A-Fa-f]{2}|u\{[0-9A-Fa-f_]+\}|[^\n]))'")
STRING_REST_RE = re.compile(r'[^"\\]*(?:\\.[^"\\]*)*"', re.S)
BLOCK_COMMENT_RE = re.compile(r"/\*|\*/")
BRACKET_RE = re.compile(r"[()\[\]{}]")
LINE_RE = re.compile(r"\n")

ATTR_RE = re.compile(r"#\s*(!?)\s*\[")
PATH_ATTR_RE = re.compile(r'\s*path\s*=\s*"([^"]*)"\s*')
CFG_ATTR_RE = re.compile(r"cfg\((.*)\)")
WORD_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
MOD_RE = re.compile(r"\bmod\s+(?:r#)?([A-Za-z_][A-Za-z0-9_]*)\s*([;{])")
# The word `mod` in the raw text: a file without it declares no module (masking only blanks text, so
# every MOD_RE match in the masked text is one of these). A leading `\b` would be 30 times slower.
MOD_WORD_RE = re.compile(r"mod(?![A-Za-z0-9_])(?<![A-Za-z0-9_]mod)")
VISIBILITY_BEFORE_RE = re.compile(r"\bpub\s*(?:\([^()]*\))?\s*$")
CFG_ATTR_PATH_RE = re.compile(r"cfg_attr\(.*\bpath=")

# What an attribute is attached to, by its first tokens (visibility and qualifiers skipped).
ITEM_RE = re.compile(
    r"(?:pub\s*(?:\([^()]*\))?\s*)?"
    r"(?:(?:default|const|async|unsafe|safe|extern)\s+)*"
    r"(fn|mod|impl|trait|struct|enum|union|extern|use|static|const|type|let|"
    r"if|match|while|for|loop|unsafe)\b"
)
BLOCK_ITEMS = frozenset({"fn", "mod", "impl", "trait", "struct", "enum", "union", "extern"})
FLOW_ITEMS = frozenset({"if", "match", "while", "for", "loop", "unsafe"})
MACRO_CALL_RE = re.compile(
    r"(?:[A-Za-z_][A-Za-z0-9_]*\s*::\s*)*[A-Za-z_][A-Za-z0-9_]*\s*!\s*"
    r"(?:[A-Za-z_][A-Za-z0-9_]*\s*)?([(\[{])"  # `name!(`, `name! {`, `macro_rules! name {`
)
FIELD_RE = re.compile(r"(?:pub\s*(?:\([^()]*\))?\s*)?[A-Za-z_][A-Za-z0-9_]*\s*:(?!:)")
EXTERN_CRATE_RE = re.compile(r"extern\s+crate\b")
ELSE_RE = re.compile(r"\s*else\b\s*")
SCAN_RE = re.compile(r"[;,()\[\]{}]")
ARM_SCAN_RE = re.compile(r"=>|[(\[{]")
# What may stand before an arm's block body: a label `'a:` and `const`.
ARM_BODY_PREFIX_RE = re.compile(r"(?:'[A-Za-z_][A-Za-z0-9_]*\s*:\s*)?(?:const\b\s*)?")
FIELD_SCAN_RE = re.compile(r"->|[;,()\[\]{}<>]")

# A path that starts at the crate root or a parent module (also `self::super::`). `$crate` (macros)
# and `a::crate` are not.
REF_RE = re.compile(r"(?<![A-Za-z0-9_$:])(?:crate|super|self\s*::\s*super)\s*::")
VISIBILITY_IN_RE = re.compile(r"\(\s*in\s+$")
SEGMENT_RE = re.compile(r"(?:r#)?([A-Za-z_][A-Za-z0-9_]*)")
RENAME_RE = re.compile(r"\s*as\s+(?:r#)?([A-Za-z_][A-Za-z0-9_]*)")
SPACE_RE = re.compile(r"\s*")


def blank(text: str) -> str:
    """`text` as spaces, keeping its newlines (so offsets and line numbers stay)."""
    if "\n" not in text:
        return " " * len(text)
    return "\n".join(" " * len(part) for part in text.split("\n"))


def is_word(text: str, i: int) -> bool:
    return i >= 0 and (text[i].isalnum() or text[i] == "_")


def literal_prefix(text: str, quote: int, letters: str) -> int:
    """Start of the literal whose quote is at `quote`: before a `b`/`c` (or `r`, `br`, `cr` when
    `letters` is "r") that is not the end of an identifier."""
    i = quote
    if letters == "r":
        if i > 0 and text[i - 1] == "r":
            i -= 1
            if i > 0 and text[i - 1] in "bc":
                i -= 1
            return quote if is_word(text, i - 1) else i
        return quote
    if i > 0 and text[i - 1] in letters and not is_word(text, i - 2):
        return i - 1
    return quote


def mask(text: str) -> str:
    """`text` with comments (doc and nested block comments too), strings and chars blanked."""
    out = []
    last = pos = 0
    n = len(text)
    while True:
        m = CANDIDATE_RE.search(text, pos)
        if m is None:
            break
        start = m.start()
        c = text[start]
        if c == "/" and text[start + 1] == "/":
            end = text.find("\n", start)
            end = n if end < 0 else end
        elif c == "/":
            depth = 1
            end = n
            for token in BLOCK_COMMENT_RE.finditer(text, start + 2):
                depth += 1 if token.group() == "/*" else -1
                if depth == 0:
                    end = token.end()
                    break
        elif c == '"':
            hashes = start
            while hashes > last and text[hashes - 1] == "#":
                hashes -= 1
            raw = literal_prefix(text, hashes, "r")
            if raw < hashes:  # r"..", r#".."#, br"..", cr".."
                close = '"' + text[hashes:start]
                found = text.find(close, start + 1)
                end = n if found < 0 else found + len(close)
                start = raw
            else:
                rest = STRING_REST_RE.match(text, start + 1)
                end = n if rest is None else rest.end()
                start = literal_prefix(text, start, "bc")
        else:
            char = CHAR_RE.match(text, start)
            if char is None:  # a lifetime or a label
                pos = start + 1
                continue
            end = char.end()
            start = literal_prefix(text, start, "b")
        out.append(text[last:start])
        out.append(blank(text[start:end]))
        last = pos = end
    out.append(text[last:])
    return "".join(out)


def match_brackets(masked: str) -> dict[int, int]:
    """Offset of each `(`, `[` and `{` -> offset of its closer."""
    pairs: dict[int, int] = {}
    stack: list[int] = []
    for m in BRACKET_RE.finditer(masked):
        if m.group() in "([{":
            stack.append(m.start())
        elif stack:
            pairs[stack.pop()] = m.start()
    return pairs


def cfg_requires_test(predicate: str) -> bool:
    """Whether the cfg predicate (the inside of `cfg(...)`, no spaces, string values blanked) can
    hold only when `test` does: `test`, `all(test, x)`, `any(test, all(test, y))`; not
    `any(test, x)`."""

    def term(i: int) -> tuple[bool, int]:
        m = WORD_RE.match(predicate, i)
        if m is None:
            while i < len(predicate) and predicate[i] not in ",)":
                i += 1
            return False, i
        name, i = m.group(), m.end()
        if predicate.startswith("(", i):
            kids = []
            i += 1
            while i < len(predicate) and predicate[i] != ")":
                value, i = term(i)
                kids.append(value)
                if predicate.startswith(",", i):
                    i += 1
            i += 1
            if name == "all":
                return any(kids), i
            if name == "any":
                return bool(kids) and all(kids), i
            return False, i
        if predicate.startswith("=", i):
            while i < len(predicate) and predicate[i] not in ",)":
                i += 1
            return False, i
        return name == "test", i

    return term(0)[0]


@dataclass
class Attr:
    start: int
    end: int  # after the `]`
    inner: bool
    body: str  # masked, without spaces
    raw: str  # the source between the brackets


@dataclass
class ModDecl:
    name: str
    at: int  # offset of `mod`
    inline: bool
    path: str | None  # `#[path = "..."]`
    cfg_attr_path: bool = False  # `#[cfg_attr(..., path = "...")]`, which the walk cannot follow
    open: int = -1  # inline: the braces
    close: int = -1


@dataclass
class SourceFile:
    rel: str  # under LOSAT/src, with `/`
    text: str
    masked: str = ""
    pairs: dict[int, int] = field(default_factory=dict)
    line_starts: list[int] = field(default_factory=list)
    mods: list[ModDecl] = field(default_factory=list)
    inline_mods: list[ModDecl] = field(default_factory=list)
    test_spans: list[tuple[int, int]] = field(default_factory=list)
    whole_file_test: bool = False

    def __post_init__(self) -> None:
        self.masked = mask(self.text)
        self.pairs = match_brackets(self.masked)
        self.line_starts = [0] + [m.end() for m in LINE_RE.finditer(self.text)]
        attrs = self._attributes()
        self._find_mods(attrs)
        self._find_test_spans(attrs)

    def line(self, offset: int) -> int:
        return bisect.bisect_right(self.line_starts, offset)

    def _attributes(self) -> list[Attr]:
        attrs = []
        for m in ATTR_RE.finditer(self.masked):
            open_ = m.end() - 1
            close = self.pairs.get(open_)
            if close is None:
                continue
            body = re.sub(r"\s+", "", self.masked[open_ + 1 : close])
            raw = self.text[open_ + 1 : close]
            attrs.append(Attr(m.start(), close + 1, bool(m.group(1)), body, raw))
        return attrs

    def _find_mods(self, attrs: list[Attr]) -> None:
        by_end = {attr.end: attr for attr in attrs if not attr.inner}
        for m in MOD_RE.finditer(self.masked):
            at = m.start()
            vis = VISIBILITY_BEFORE_RE.search(self.masked, max(0, at - 160), at)
            q = vis.start() if vis else at
            path = None
            cfg_attr_path = False
            while True:  # the outer attributes right before the item, last to first
                j = q
                while j > 0 and self.masked[j - 1].isspace():
                    j -= 1
                attr = by_end.get(j)
                if attr is None:
                    break
                found = PATH_ATTR_RE.fullmatch(attr.raw)
                if found and path is None:
                    path = found.group(1)
                cfg_attr_path = cfg_attr_path or bool(CFG_ATTR_PATH_RE.match(attr.body))
                q = attr.start
            decl = ModDecl(m.group(1), at, m.group(2) == "{", path, cfg_attr_path)
            if decl.inline:
                decl.open = m.end() - 1
                decl.close = self.pairs.get(decl.open, len(self.masked))
                self.inline_mods.append(decl)
            else:
                self.mods.append(decl)

    def _find_test_spans(self, attrs: list[Attr]) -> None:
        index = 0
        while index < len(attrs):
            attr = attrs[index]
            index += 1
            cfg = CFG_ATTR_RE.fullmatch(attr.body)
            is_test = attr.body == "test" and not attr.inner
            if not is_test and not (cfg and cfg_requires_test(cfg.group(1))):
                continue
            if attr.inner:
                enclosing = [(o, c) for o, c in self.pairs.items()
                             if o < attr.start < c and self.masked[o] == "{"]
                if enclosing:
                    self.test_spans.append(max(enclosing))
                else:
                    self.whole_file_test = True
                continue
            item = attr.end
            while True:  # skip the attributes after this one
                item = SPACE_RE.match(self.masked, item).end()
                following = ATTR_RE.match(self.masked, item)
                if following is None or following.group(1):
                    break
                close = self.pairs.get(following.end() - 1)
                if close is None:
                    break
                item = close + 1
            self.test_spans.append((attr.start, self._extent(item)))

    def _scan(self, i: int, stop_at_block: bool, stop_at_comma: bool) -> int:
        """End of a run of tokens from `i`: after the first `;` (or `,`, or `{...}` when asked)
        outside brackets, or at the closer of the enclosing group."""
        masked, pairs = self.masked, self.pairs
        while True:
            m = SCAN_RE.search(masked, i)
            if m is None:
                return len(masked)
            c, p = m.group(), m.start()
            if c in "([{":
                close = pairs.get(p)
                if close is None:
                    return len(masked)
                if c == "{" and stop_at_block:
                    return close + 1
                i = close + 1
            elif c == ";" or (c == "," and stop_at_comma):
                return p + 1
            elif c == ",":
                i = p + 1
            else:
                return p

    def _field_end(self, i: int) -> int:
        """A field `name: Type<A, B>,` ends at a `,` outside `<...>` too."""
        masked, pairs = self.masked, self.pairs
        angle = 0
        while True:
            m = FIELD_SCAN_RE.search(masked, i)
            if m is None:
                return len(masked)
            c, p = m.group(), m.start()
            if c in "([{":
                close = pairs.get(p)
                if close is None:
                    return len(masked)
                i = close + 1
                continue
            i = m.end()
            if c == "<":
                angle += 1
            elif c == ">":
                angle = max(0, angle - 1)
            elif c == ";" or (c == "," and angle == 0):
                return p + 1
            elif c in ")]}":
                return p

    def _extent(self, i: int) -> int:
        """End of the item, statement, field, variant or arm that starts at `i`."""
        masked, pairs = self.masked, self.pairs
        m = ITEM_RE.match(masked, i)
        if m:
            keyword = m.group(1)
            extern_crate = keyword == "extern" and EXTERN_CRATE_RE.match(masked, m.start(1))
            if keyword in BLOCK_ITEMS and not extern_crate:
                return self._scan(m.end(), stop_at_block=True, stop_at_comma=False)
            if keyword in FLOW_ITEMS:
                end = self._scan(m.end(), stop_at_block=True, stop_at_comma=False)
                while keyword == "if":
                    other = ELSE_RE.match(masked, end)
                    if other is None:
                        break
                    end = self._scan(other.end(), stop_at_block=True, stop_at_comma=False)
                return end
            return self._scan(m.end(), stop_at_block=False, stop_at_comma=False)
        m = MACRO_CALL_RE.match(masked, i)
        if m:
            close = pairs.get(m.start(1))
            if close is None:
                return len(masked)
            end = close + 1
            if m.group(1) != "{":
                after = SPACE_RE.match(masked, end).end()
                if masked.startswith(";", after):
                    end = after + 1
            return end
        if masked.startswith("{", i):
            return pairs.get(i, len(masked) - 1) + 1
        if FIELD_RE.match(masked, i):
            return self._field_end(i)
        end = self._scan(i, stop_at_block=False, stop_at_comma=True)
        return self._arm_end(i, end) or end

    def _arm_end(self, i: int, end: int) -> int | None:
        """A match arm `pat => { .. }` (or `=> if ..`, `=> match ..`, a labelled block or loop
        `=> 'a: { .. }`, `=> const { .. }`) needs no `,`: it ends at its body's block, not at the
        next `,` after the arms that follow."""
        masked, pairs = self.masked, self.pairs
        while True:
            m = ARM_SCAN_RE.search(masked, i, end)
            if m is None:
                return None
            if m.group() != "=>":
                close = pairs.get(m.start())
                if close is None:
                    return None
                i = close + 1
                continue
            body = ARM_BODY_PREFIX_RE.match(masked, SPACE_RE.match(masked, m.end()).end()).end()
            if masked.startswith("{", body):
                close = pairs.get(body)
                return None if close is None else close + 1
            flow = ITEM_RE.match(masked, body)
            if flow and flow.group(1) in FLOW_ITEMS:
                return self._extent(body)
            return None

    def in_test(self, offset: int) -> bool:
        return self.whole_file_test or any(a <= offset < b for a, b in self.test_spans)

    def inline_chain(self, offset: int) -> list[ModDecl]:
        """The inline modules around `offset`, outermost first."""
        return [decl for decl in self.inline_mods if decl.open < offset < decl.close]


@dataclass
class Context:
    """Where a file sits in the module tree, and how rustc resolves its `mod x;` (rustc_expand
    module.rs: a `foo.rs` looks for `foo/x.rs`; a `mod.rs`, the crate root and a `#[path]` file for
    `x.rs`)."""

    modpath: tuple[str, ...]
    dir: str
    relative: str | None
    test: bool


@dataclass
class Site:
    rel: str  # under the repository root
    line: int
    target: tuple[str, ...]
    test: bool

    def where(self) -> str:
        return f"{self.rel}:{self.line}"

    def reference(self) -> str:
        return "crate::" + "::".join(self.target)


@dataclass
class Edge:
    src: str
    dst: str
    code: list[Site] = field(default_factory=list)
    test: list[Site] = field(default_factory=list)

    @property
    def scope(self) -> str:
        return "code" if self.code else "test"

    def first(self) -> Site:
        return (self.code or self.test)[0]


def join(directory: str, path: str) -> str:
    return posixpath.normpath(posixpath.join(directory, path) if directory else path)


def mod_directory(ctx: Context, chain: list[ModDecl]) -> tuple[str, str | None]:
    """The directory (and the module file's name, for a non-`mod.rs` file) against which a
    `mod x;` in the inline modules `chain` of a file at `ctx` is looked for."""
    directory, relative = ctx.dir, ctx.relative
    for inline in chain:
        if inline.path is not None:
            directory = join(directory, inline.path)
        else:
            if relative:
                directory = join(directory, relative)
            directory = join(directory, inline.name)
        relative = None
    return directory, relative


def leaves_tree(ctx: Context, chain: list[ModDecl], decl: ModDecl) -> bool:
    """Whether the `#[path]` of `mod <decl>;` names a file outside the walked tree (`../x.rs`
    from `src/`: a support file under `LOSAT/tests/` that a unit test shares with the test
    targets)."""
    if decl.path is None:
        return False
    target = join(mod_directory(ctx, chain)[0], decl.path)
    return target == ".." or target.startswith("../")


def child_file(
    ctx: Context, chain: list[ModDecl], decl: ModDecl, existing: set[str]
) -> tuple[str, Context] | None:
    """The file and context of `mod <decl>;` in the inline modules `chain` of a file at `ctx`."""
    directory, relative = mod_directory(ctx, chain)
    modpath = ctx.modpath + tuple(inline.name for inline in chain) + (decl.name,)
    if decl.path is not None:
        rel = join(directory, decl.path)
        if rel not in existing:
            return None
        return rel, Context(modpath, posixpath.dirname(rel), None, ctx.test)
    base = join(directory, relative) if relative else directory
    flat = join(base, decl.name + ".rs")
    if flat in existing:
        return flat, Context(modpath, base, decl.name, ctx.test)
    nested = join(base, decl.name + "/mod.rs")
    if nested in existing:
        return nested, Context(modpath, posixpath.dirname(nested), None, ctx.test)
    return None


def use_bindings(masked: str, i: int) -> tuple[list[tuple[list[str], str | None]], int]:
    """The paths named by the path or `use` tree at `i` (one per leaf of a group), each with the
    name its `as` gives it (None: none given), and the tree's end (after a trailing `as x`)."""
    i = SPACE_RE.match(masked, i).end()
    if masked.startswith("{", i):
        return use_group(masked, i)
    segments: list[str] = []
    while True:
        i = SPACE_RE.match(masked, i).end()
        m = SEGMENT_RE.match(masked, i)
        if m:
            segments.append(m.group(1))
            i = m.end()
        elif masked.startswith("*", i):
            segments.append("*")
            return [(segments, None)], i + 1
        else:
            break
        j = SPACE_RE.match(masked, i).end()
        if not masked.startswith("::", j):
            break
        k = SPACE_RE.match(masked, j + 2).end()
        if masked.startswith("{", k):
            leaves, end = use_group(masked, k)
            return [(segments + leaf, name) for leaf, name in leaves], end
        i = j + 2
    rename = RENAME_RE.match(masked, i)
    if rename:
        return [(segments, rename.group(1))], rename.end()
    return [(segments, None)], i


def use_group(masked: str, i: int) -> tuple[list[tuple[list[str], str | None]], int]:
    leaves: list[tuple[list[str], str | None]] = []
    i += 1
    while i < len(masked):
        i = SPACE_RE.match(masked, i).end()
        if masked.startswith("}", i):
            return leaves, i + 1
        if masked.startswith(",", i):
            i += 1
            continue
        sub, end = use_bindings(masked, i)
        if end <= i:
            i += 1
            continue
        leaves.extend(leaf for leaf in sub if leaf[0])
        i = end
    return leaves, i


def parse_use_tree(masked: str, i: int) -> tuple[list[list[str]], int]:
    """The paths named by the path or `use` tree at `i` (one per leaf of a group), and its end."""
    leaves, end = use_bindings(masked, i)
    return [segments for segments, _ in leaves], end


def resolve(leaf: list[str], here: tuple[str, ...]) -> tuple[str, ...] | None:
    """The absolute module path of `leaf` (`crate::...` or `super::...`) written in `here`."""
    if leaf[0] == "crate":
        base, rest = (), leaf[1:]
    else:
        if leaf[0] == "self":  # `self::super::...`
            leaf = leaf[1:]
        up = 0
        while up < len(leaf) and leaf[up] == "super":
            up += 1
        if up > len(here):
            return None
        base, rest = here[: len(here) - up], leaf[up:]
    return base + tuple(segment for segment in rest if segment not in ("self", "*"))


def program_of(modpath: tuple[str, ...], programs: frozenset[str]) -> str | None:
    if len(modpath) >= 2 and modpath[0] == ALGORITHM and modpath[1] in programs:
        return modpath[1]
    return None


@dataclass
class Graph:
    edges: dict[tuple[str, str], Edge]  # (src, dst) -> edge, sorted
    # src -> the paths of that program that name the `algorithm` module itself, as an Edge whose
    # dst is `algorithm` (they would hide which program they reach)
    opaque: dict[str, Edge]


def find_edges(root: Path) -> dict[tuple[str, str], Edge]:
    """Every edge between two programs, with its sites in file and line order."""
    return scan(root).edges


def read_utf8(path: Path) -> str:
    """The text of `path`; a file that is not UTF-8 raises ValueError naming it (a bare
    UnicodeDecodeError names no file). The checkers that walk with this module read through it."""
    try:
        return path.read_text(encoding="utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"{path}: not UTF-8 ({error.reason} at byte {error.start})") from error


def walk_modules(
    src_root: Path,
    only_under: tuple[str, ...] | None = None,
    roots: Sequence[str] = ("lib.rs",),
    label: str = "/".join(SRC_DIR),
) -> tuple[dict[str, SourceFile], dict[str, Context], set[str]]:
    """Walk the module trees from the crate roots `roots` (files under `src_root`): every file
    reached (with its module path and whether it is test code), the files parsed on the way, and
    every `.rs` file under `src_root`. Only a file whose text has the word `mod` can declare a
    child, so only those are parsed; `parsed` parses any other file when it is needed. With
    `only_under`, only the modules whose path starts with it are followed. A file reached twice
    keeps its first module path; it is test code only if every way to it is. A `mod x;` that
    cannot be followed raises ValueError, except one in test code whose `#[path]` leaves the tree
    (`leaves_tree`), which is not followed. `label` names `src_root` in messages (from the
    repository root)."""
    existing: set[str] = set()
    for directory, subdirs, files in os.walk(src_root):
        subdirs.sort()
        for name in files:
            if name.endswith(".rs"):
                existing.add(Path(directory, name).relative_to(src_root).as_posix())
    sources: dict[str, SourceFile] = {}
    contexts: dict[str, Context] = {}
    for rel in roots:
        contexts[rel] = Context((), posixpath.dirname(rel), None, False)
    stack = list(reversed(roots))
    while stack:
        rel = stack.pop()
        ctx = contexts[rel]
        source = sources.get(rel)
        if source is None:
            text = read_utf8(src_root.joinpath(rel))
            if not MOD_WORD_RE.search(text):
                continue
            source = sources[rel] = SourceFile(rel, text)
        for decl in source.mods:
            chain = source.inline_chain(decl.at)
            modpath = ctx.modpath + tuple(inline.name for inline in chain) + (decl.name,)
            if only_under is not None and modpath[: len(only_under)] != only_under:
                continue
            where = f"{label}/{rel}:{source.line(decl.at)}"
            if decl.cfg_attr_path:
                raise ValueError(
                    f"{where}: `mod {decl.name};` takes its path from `cfg_attr`, which this check "
                    "cannot follow: write one `#[cfg(...)] #[path = \"...\"] mod x;` per case"
                )
            test = ctx.test or source.whole_file_test or source.in_test(decl.at)
            child = child_file(ctx, chain, decl, existing)
            if child is None:
                # Test code may take a file from outside the tree (nothing there is counted:
                # test sites never are); code may not, so no code escapes the walk that way.
                if test and leaves_tree(ctx, chain, decl):
                    continue
                raise ValueError(f"{where}: no file found for `mod {decl.name};`")
            child_rel, child_ctx = child
            child_ctx.test = test
            seen = contexts.get(child_rel)
            if seen is None:
                contexts[child_rel] = child_ctx
                stack.append(child_rel)
            elif seen.test and not child_ctx.test:
                seen.test = False
                stack.append(child_rel)
    return sources, contexts, existing


def parsed(src_root: Path, sources: dict[str, SourceFile], rel: str) -> SourceFile:
    """`sources[rel]`, parsed from `src_root/rel` and kept there the first time it is asked for."""
    source = sources.get(rel)
    if source is None:
        source = sources[rel] = SourceFile(rel, read_utf8(src_root.joinpath(rel)))
    return source


def scan(root: Path) -> Graph:
    """The edges between programs and the paths that name the `algorithm` module itself."""
    src_root = root.joinpath(*SRC_DIR)
    algorithm_dir = src_root / ALGORITHM
    if not (src_root / "lib.rs").is_file() or not algorithm_dir.is_dir():
        raise ValueError(f"{src_root}: no lib.rs or {ALGORITHM}/ (is --root the repository root?)")
    # The programs are the crate `losat`'s (LOSAT/src): a split tree's other root holds only their
    # data files (help.txt). Code there would be edges this walk does not read.
    for top in source_roots.roots(root):
        if top != "/".join(SRC_DIR) and any((root / top / ALGORITHM).rglob("*.rs")):
            raise ValueError(f"{top}/{ALGORITHM}/ holds Rust files: this check reads the programs "
                             f"under {'/'.join(SRC_DIR)}/{ALGORITHM}/ only")
    programs = frozenset(
        entry.name for entry in algorithm_dir.iterdir()
        if entry.is_dir() and any(entry.rglob("*.rs"))
    )
    sources, contexts, _ = walk_modules(src_root, (ALGORITHM,))

    # The modules right under `algorithm`; any other name after `algorithm::` is an item of
    # algorithm/mod.rs (a re-export would hide the program it comes from).
    children = {ctx.modpath[1] for ctx in contexts.values() if len(ctx.modpath) >= 2}
    for rel, ctx in contexts.items():
        if ctx.modpath == (ALGORITHM,):
            source = parsed(src_root, sources, rel)
            children.update(d.name for d in source.inline_mods if not source.inline_chain(d.at))
    edges: dict[tuple[str, str], Edge] = {}
    opaque: dict[str, Edge] = {}
    prefix = "/".join(SRC_DIR) + "/"
    for rel in sorted(contexts):
        ctx = contexts[rel]
        source = parsed(src_root, sources, rel)
        if len(ctx.modpath) >= 2 and program_of(ctx.modpath, programs) is None:
            continue
        masked = source.masked
        for m in REF_RE.finditer(masked):
            at = m.start()
            if VISIBILITY_IN_RE.search(masked, max(0, at - 16), at):
                continue  # `pub(in crate::a::b)` names an ancestor, never another program
            here = ctx.modpath + tuple(decl.name for decl in source.inline_chain(at))
            src = program_of(here, programs)
            if src is None:
                continue
            leaves, _ = parse_use_tree(masked, at)
            test = None
            for leaf in leaves:
                target = resolve(leaf, here) if leaf else None
                if not target or target[0] != ALGORITHM:
                    continue
                if len(target) == 1 or target[1] not in children:
                    edge = opaque.setdefault(src, Edge(src, ALGORITHM))
                else:
                    dst = program_of(target, programs)
                    if dst is None or dst == src:
                        continue
                    edge = edges.setdefault((src, dst), Edge(src, dst))
                if test is None:
                    test = ctx.test or source.in_test(at)
                site = Site(prefix + rel, source.line(at), target, test)
                (edge.test if test else edge.code).append(site)
    return Graph(dict(sorted(edges.items())), dict(sorted(opaque.items())))


def load_listed(path: Path) -> dict[tuple[str, str], str]:
    """The rows of the edge list: (src, dst) -> scope."""
    rows: list[tuple[int, list[str]]] = []
    for number, line in enumerate(read_utf8(path).splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        rows.append((number, line.split("\t")))
    if not rows or tuple(rows[0][1]) != EDGES_HEADER:
        raise ValueError(f"{path}: the first row must be the header `{'<TAB>'.join(EDGES_HEADER)}`")
    listed: dict[tuple[str, str], str] = {}
    for number, cells in rows[1:]:
        if len(cells) != 3 or not all(cells) or cells[2] not in SCOPES or cells[0] == cells[1]:
            raise ValueError(
                f"{path}:{number}: want `src<TAB>dst<TAB>scope` with src != dst and scope "
                f"{' or '.join(SCOPES)}"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{path}:{number}: {cells[0]} -> {cells[1]} is listed twice")
        listed[key] = cells[2]
    return listed


def is_upward(src: str, dst: str) -> bool:
    if src == LAYERS[0]:
        return True
    return src in LAYERS and dst in LAYERS and LAYERS.index(src) < LAYERS.index(dst)


def evaluate(
    edges: dict[tuple[str, str], Edge], listed: dict[tuple[str, str], str]
) -> tuple[list[Edge], list[tuple[tuple[str, str], str, Edge | None]], list[Edge]]:
    """(unexpected, stale, upward); a stale entry is (listed edge, its scope, edge now or None)."""
    unexpected, stale, upward = [], [], []
    for key, edge in edges.items():
        if is_upward(*key):
            upward.append(edge)
        elif key not in listed or (listed[key] == "test" and edge.scope == "code"):
            unexpected.append(edge)
    for key, scope in listed.items():
        edge = edges.get(key)
        if is_upward(*key) and edge is not None:
            continue  # reported as UPWARD
        if edge is None or (scope == "code" and edge.scope == "test"):
            stale.append((key, scope, edge))
    return unexpected, stale, upward


def print_list(edges: dict[tuple[str, str], Edge]) -> None:
    print("\t".join(EDGES_HEADER + ("code_sites", "test_sites", "first_site", "reference")))
    for edge in edges.values():
        first = edge.first()
        print(f"{edge.src}\t{edge.dst}\t{edge.scope}\t{len(edge.code)}\t{len(edge.test)}\t"
              f"{first.where()}\t{first.reference()}")


# The crate layer: which modules go into the base crate `losat-core` and which stay in `losat`
# (the programs), read from CRATE_LAYERS_NAME. It holds until the split makes the compiler enforce
# it; the split removes this part and the table. In a split tree (LOSAT/core/src) a module's crate
# is the root of its file and the compiler holds the layer: the table is not read there.
CRATE_LAYERS_NAME = "crate_layers.tsv"
CRATE_HEADER = ("module", "crate")
CORE, LOSAT = "core", "losat"
ROOT_ROW = "crate"  # the row of the crate root's own items (lib.rs); it covers no module
MODULE_PATH_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*(?:::[A-Za-z_][A-Za-z0-9_]*)*")
# `self::x` (`self::super::` is a REF_RE path) and a path that starts with a bare name
# (`reader::f`, `use reader::Caller;`); a turbofish (`f::<T>`) and a method call are not paths.
SELF_RE = re.compile(r"(?<![A-Za-z0-9_$:])self\s*::(?!\s*super\b)")
BARE_RE = re.compile(r"(?<![A-Za-z0-9_$:.'])(?:r#)?([A-Za-z_][A-Za-z0-9_]*)\s*::(?!\s*<)")
USE_RE = re.compile(r"(?<![A-Za-z0-9_$:])use\s+")
KEYWORDS = frozenset({"crate", "super", "self", "Self"})
DEF_RE = re.compile(r"(?<![A-Za-z0-9_])(?:struct|enum|union)\s+(?:r#)?([A-Za-z_][A-Za-z0-9_]*)")
IMPL_RE = re.compile(r"(?<![A-Za-z0-9_$])impl(?![A-Za-z0-9_])")
ITEM_QUALIFIER_RE = re.compile(r"(?<![A-Za-z0-9_])(?:unsafe|default)$")
FOR_RE = re.compile(r"for(?![A-Za-z0-9_])")
WHERE_RE = re.compile(r"where(?![A-Za-z0-9_])")
CRATE_HINT = (f"a {CORE} module may not use a {LOSAT} module (LOSAT/tests/{CRATE_LAYERS_NAME}): "
              f"move the item down into {CORE}, or the code that needs it up into {LOSAT}")
# The data reads: `include_str!`, `include_bytes!` and `include!` (a path relative to the file, or
# `concat!` of `env!("CARGO_MANIFEST_DIR")` and literals), and the manifest directory at run time.
DATA, DATA_RUNTIME, NESTED = "DATA", "DATA-RUNTIME", "NESTED"
MANIFEST_DIR = SRC_DIR[0]  # `env!("CARGO_MANIFEST_DIR")`, from the repository root
INCLUDE_RE = re.compile(r"(?<![A-Za-z0-9_$])(?:include_str|include_bytes|include)\s*!\s*[(\[{]")
ENV_WORD_RE = re.compile(r"(?<![A-Za-z0-9_$])env\s*!\s*[(\[{]")
ENV_RE = re.compile(r'env\s*!\s*[(\[{]\s*"CARGO_MANIFEST_DIR"\s*,?\s*[)\]}]')
CONCAT_RE = re.compile(r"concat\s*!\s*[(\[{]")
CONCAT_BEFORE_RE = re.compile(r"(?<![A-Za-z0-9_$])concat\s*!\s*$")
LITERAL_RE = re.compile(r'"((?:[^"\\]|\\.)*)"', re.S)
RAW_LITERAL_RE = re.compile(r'r(#*)"(.*?)"\1', re.S)
ESCAPE_RE = re.compile(r"\\(?:\n\s*|(.))", re.S)
CALL_BEFORE_RE = re.compile(r"(?<![A-Za-z0-9_$])(?:new|from)\s*$")
METHOD_RE = re.compile(r"\s*\.\s*([A-Za-z_][A-Za-z0-9_]*)\s*\(")
PASS_METHODS = frozenset({"unwrap", "expect", "to_path_buf", "as_path", "to_owned"})
MANIFEST = "\0manifest"  # the piece `env!("CARGO_MANIFEST_DIR")` of a path
DATA_HINT = (f"a file of one crate may not read a file in a module directory of the other "
             f"(LOSAT/tests/{CRATE_LAYERS_NAME}; a package holds only its own directory): move the "
             f"file beside its reader, or let its owner expose it as a const")


def load_crate_layers(path: Path) -> dict[tuple[str, ...], str]:
    """The rows of the crate table: module path (`()` for the root row) -> crate."""
    rows: list[tuple[int, list[str]]] = []
    for number, line in enumerate(read_utf8(path).splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        rows.append((number, line.split("\t")))
    if not rows or tuple(rows[0][1]) != CRATE_HEADER:
        raise ValueError(f"{path}: the first row must be the header `{'<TAB>'.join(CRATE_HEADER)}`")
    layers: dict[tuple[str, ...], str] = {}
    for number, cells in rows[1:]:
        if (len(cells) != 2 or cells[1] not in (CORE, LOSAT) or not MODULE_PATH_RE.fullmatch(cells[0])
                or cells[0].startswith(ROOT_ROW + "::")):
            raise ValueError(
                f"{path}:{number}: want `module<TAB>crate` with module `{ROOT_ROW}` or a path "
                f"without `crate::` (`report::archive`) and crate {CORE} or {LOSAT}"
            )
        key = () if cells[0] == ROOT_ROW else tuple(cells[0].split("::"))
        if key in layers:
            raise ValueError(f"{path}:{number}: {cells[0]} is listed twice")
        layers[key] = cells[1]
    if () not in layers:
        raise ValueError(f"{path}: no row for the crate root `{ROOT_ROW}`")
    return layers


@dataclass
class CrateLayers:
    rows: dict[tuple[str, ...], str]
    modules: set[tuple[str, ...]]  # every module of the crate, () the root

    def crate(self, path: tuple[str, ...]) -> str | None:
        """The crate of the module or item `path`: its longest listed prefix; the root row only for
        an item of lib.rs (a top-level module without a row has none)."""
        for n in range(len(path), 0, -1):
            found = self.rows.get(path[:n])
            if found is not None:
                return found
        if path and (path[0],) in self.modules:
            return None
        return self.rows[()]

    def node(self, path: tuple[str, ...]) -> str:
        """The name `path` is reported under: its module cut to two levels (`report::archive`), or
        the longest listed prefix when that is longer (a level-3 row)."""
        module = max(n for n in range(len(path) + 1) if path[:n] in self.modules)
        listed = max((n for n in range(1, len(path) + 1) if path[:n] in self.rows), default=0)
        return "::".join(path[: max(min(module, 2), listed)]) or ROOT_ROW


@dataclass
class DataSite(Site):
    read: str = ""  # the file read (a directory: every file below it), under the repository root

    def reference(self) -> str:
        return self.read


@dataclass
class CrateCheck:
    layers: CrateLayers
    edges: dict[tuple[str, str], Edge]  # (core node, losat node) -> edge, sorted
    cross_impls: list[tuple[str, str, Site]]  # (losat node, core type path, site)
    unlisted: list[tuple[str, str]]  # (top-level module without a row, where it is declared)
    stale: list[str]  # rows that name no module and no item of lib.rs
    # (reader node, owner node of the file read) -> edge of DataSites, sorted: compile time
    data: dict[tuple[str, str], Edge] = field(default_factory=dict)
    data_runtime: dict[tuple[str, str], Edge] = field(default_factory=dict)  # run time
    # (module, the node of the other crate that holds it, site of its `mod`, its file or "-")
    nested: list[tuple[str, str, Site, str]] = field(default_factory=list)

    def findings(self) -> int:
        """What the split needs at 0: every kind but UNLISTED-CRATE and STALE-CRATE."""
        return (len(self.edges) + len(self.cross_impls) + len(self.data) + len(self.data_runtime)
                + len(self.nested))

    def clean(self) -> bool:
        return not (self.findings() or self.unlisted or self.stale)


def impl_type(masked: str, pairs: dict[int, int], at: int) -> list[str] | None:
    """The type path of the inherent impl item `impl<..> a::T<..> {` at `at`; None for a trait
    impl (`impl X for T`), `impl dyn X`, and `impl X` in a type (`-> impl X`, `x: impl X`)."""
    j = at
    while True:  # what stands before: an item boundary, maybe after `unsafe` or `default`
        while j > 0 and masked[j - 1].isspace():
            j -= 1
        qualifier = ITEM_QUALIFIER_RE.search(masked, max(0, j - 7), j)
        if qualifier is None:
            break
        j = qualifier.start()
    if j > 0 and masked[j - 1] not in ";{}]":
        return None
    i = skip_generics(masked, pairs, SPACE_RE.match(masked, at + 4).end())
    leaves, i = use_bindings(masked, i)
    if len(leaves) != 1 or not leaves[0][0] or leaves[0][1] is not None:
        return None
    i = skip_generics(masked, pairs, SPACE_RE.match(masked, i).end())
    i = SPACE_RE.match(masked, i).end()
    if masked.startswith("{", i) or WHERE_RE.match(masked, i):
        return leaves[0][0]
    return None


def skip_generics(masked: str, pairs: dict[int, int], i: int) -> int:
    """After the `<...>` at `i` (an `->` and the brackets inside it skipped); `i` if none."""
    if not masked.startswith("<", i):
        return i
    depth = 0
    while i < len(masked):
        c = masked[i]
        if c in "([{":
            i = pairs.get(i, len(masked) - 1)
        elif c == "-" and masked.startswith("->", i):
            i += 1
        elif c == "<":
            depth += 1
        elif c == ">":
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    return i


def skip_trivia(text: str, i: int, end: int) -> int:
    """After the spaces and comments of `text` at `i` (up to `end`)."""
    while i < end:
        if text[i].isspace():
            i += 1
        elif text.startswith("//", i):
            found = text.find("\n", i, end)
            i = end if found < 0 else found
        elif text.startswith("/*", i):
            depth, after = 0, end
            for token in BLOCK_COMMENT_RE.finditer(text, i, end):
                depth += 1 if token.group() == "/*" else -1
                if depth == 0:
                    after = token.end()
                    break
            i = after
        else:
            break
    return i


def path_pieces(text: str, pairs: dict[int, int], i: int, end: int) -> list[str | None]:
    """The pieces of the comma-separated macro arguments `text[i:end]`: a string literal's value,
    MANIFEST for `env!("CARGO_MANIFEST_DIR")`, the pieces of a nested `concat!`, and None for
    anything else (`$file`, a const), after which nothing is read."""
    pieces: list[str | None] = []
    while (i := skip_trivia(text, i, end)) < end:
        if (m := LITERAL_RE.match(text, i)) is not None:
            pieces.append(ESCAPE_RE.sub(lambda e: e.group(1) or "", m.group(1)))
            i = m.end()
        elif (m := RAW_LITERAL_RE.match(text, i)) is not None:
            pieces.append(m.group(2))
            i = m.end()
        elif (m := ENV_RE.match(text, i)) is not None:
            pieces.append(MANIFEST)
            i = m.end()
        elif (m := CONCAT_RE.match(text, i)) is not None and m.end() - 1 in pairs:
            inner = path_pieces(text, pairs, m.end(), pairs[m.end() - 1])
            pieces.extend(inner)
            if None in inner:
                return pieces
            i = pairs[m.end() - 1] + 1
        else:
            pieces.append(None)
            return pieces
        i = skip_trivia(text, i, end)
        if i < end and text[i] != ",":
            pieces.append(None)
            return pieces
        i += 1
    return pieces


def data_path(pieces: list[str | None], directory: str) -> tuple[str, bool] | None:
    """The path (from the repository root) that `pieces` name for a file in `directory` (from the
    root), and whether it is whole; a path cut by a piece that is not a literal gives the directory
    its known part ends in. None: no literal first, or an absolute or Windows path."""
    if not pieces or pieces[0] is None:
        return None
    manifest = pieces[0] == MANIFEST
    text, whole = "", True
    for piece in pieces[1:] if manifest else pieces:
        if piece is None:
            whole = False
            break
        if piece == MANIFEST:
            return None
        text += piece
    if "\\" in text or not manifest and text.startswith("/"):
        return None
    path = MANIFEST_DIR + text if manifest else posixpath.join(directory, text)  # concat! = text
    if not whole and not path.endswith("/"):
        path = posixpath.dirname(path)
    return posixpath.normpath(path) if path else "", whole


def before(masked: str, i: int) -> int:
    """The offset of the last character before `i` that is not a space (comments are blanked), or
    -1."""
    i -= 1
    while i >= 0 and masked[i].isspace():
        i -= 1
    return i


def manifest_read(source: SourceFile, at: int) -> tuple[str, bool] | None:
    """The path that the `env!("CARGO_MANIFEST_DIR")` at `at` reaches at run time, and whether it
    is whole: as itself or the first piece of a `concat!`, maybe in a `new(..)` or `from(..)`
    call of its own (`Path::new`, `PathBuf::from`), then through `.join("...")`, `.parent()` and
    `.unwrap()`-like steps; any other step ends it, and a `.join` of what is not a literal cuts it
    to the directory known so far."""
    text, masked, pairs = source.text, source.masked, source.pairs
    start, end = at, ENV_RE.match(text, at).end()
    path, whole = MANIFEST_DIR, True
    q = before(masked, start)
    concat = None
    if q >= 0 and masked[q] == "(":
        concat = CONCAT_BEFORE_RE.search(masked, max(0, q - 16), q)
    if concat is not None and q in pairs:
        pieces = path_pieces(text, pairs, q + 1, pairs[q])
        found = data_path(pieces, "") if pieces[:1] == [MANIFEST] else None
        if found is None:
            return None
        (path, whole), start, end = found, concat.start(), pairs[q] + 1
    q = before(masked, start)
    if (q >= 0 and masked[q] == "(" and pairs.get(q) == SPACE_RE.match(masked, end).end()
            and CALL_BEFORE_RE.search(masked, max(0, q - 8), q)):
        end = pairs[q] + 1
    while whole and (m := METHOD_RE.match(masked, end)) is not None and m.end() - 1 in pairs:
        close = pairs[m.end() - 1]
        if m.group(1) == "join":
            pieces = path_pieces(text, pairs, m.end(), close)
            if not pieces or pieces[0] is None:
                whole = False
            elif (found := data_path(pieces, path)) is None:
                return None
            else:
                path, whole = found
        elif m.group(1) == "parent":
            path = posixpath.dirname(path)
        elif m.group(1) not in PASS_METHODS:
            break
        end = close + 1
    return path, whole


def data_reads(source: SourceFile) -> list[tuple[str, int, str, bool]]:
    """The paths the file reads: (DATA or DATA_RUNTIME, offset, path from the repository root,
    whether it is whole). DATA: an `include_str!`, `include_bytes!` or `include!` (its path is
    relative to the file's directory); DATA_RUNTIME: an `env!("CARGO_MANIFEST_DIR")` outside them
    (`manifest_read`)."""
    text, masked, pairs = source.text, source.masked, source.pairs
    if "include" not in text and "CARGO_MANIFEST_DIR" not in text:
        return []
    directory = posixpath.join(*SRC_DIR, posixpath.dirname(source.rel))
    reads: list[tuple[str, int, str, bool]] = []
    spans = []
    for m in INCLUDE_RE.finditer(masked):
        open_ = m.end() - 1
        close = pairs.get(open_)
        if close is None:
            continue
        spans.append((open_, close))
        found = data_path(path_pieces(text, pairs, open_ + 1, close), directory)
        if found is not None:
            reads.append((DATA, m.start(), *found))
    for m in ENV_WORD_RE.finditer(masked):
        if ENV_RE.match(text, m.start()) is None or any(a < m.start() < b for a, b in spans):
            continue
        found = manifest_read(source, m.start())
        if found is not None:
            reads.append((DATA_RUNTIME, m.start(), *found))
    return reads


def children_dir(ctx: Context, chain: list[ModDecl]) -> str:
    """The directory (under LOSAT/src, "" for itself) where the module of the inline modules
    `chain` in a file at `ctx` looks for the files of its `mod x;` children."""
    directory, relative = mod_directory(ctx, chain)
    return join(directory, relative) if relative else directory


def module_dirs(files: list[tuple[str, Context, SourceFile]]) -> dict[str, tuple[str, ...]]:
    """Directory under LOSAT/src ("" for itself) -> the module that owns it: the module whose
    children are looked for there (`children_dir`; a `foo.rs` looks in `foo/`, a `mod.rs` and a
    `#[path]` file in their own directory). A module whose directory is named after it (`foo.rs`,
    `foo/mod.rs`, an inline `mod foo` without `#[path]`) comes before a `#[path]` file there (a test
    file looks in its parent's directory), then the shortest path."""
    owners: dict[str, tuple[bool, int, tuple[str, ...]]] = {}
    for rel, ctx, source in files:
        named = (not ctx.modpath or ctx.relative is not None
                 or rel.endswith(f"{ctx.modpath[-1]}/mod.rs"))
        found = [(children_dir(ctx, []), ctx.modpath, named)]
        for decl in source.inline_mods:
            chain = source.inline_chain(decl.at) + [decl]
            found.append((children_dir(ctx, chain), ctx.modpath + tuple(d.name for d in chain),
                          named and all(d.path is None for d in chain)))
        for directory, modpath, own in found:
            key = (not own, len(modpath), modpath)
            if directory not in owners or key < owners[directory]:
                owners[directory] = key
    return {directory: key[2] for directory, key in owners.items()}


def dir_owner(owners: dict[str, tuple[str, ...]], directory: str) -> tuple[str, ...]:
    """The module of the deepest module directory that holds `directory` (under LOSAT/src)."""
    while directory and directory not in owners:
        directory = posixpath.dirname(directory)
    return owners.get(directory, ())


def scan_data(
    files: list[tuple[str, Context, SourceFile]], layers: CrateLayers,
    owners: dict[str, tuple[str, ...]], src_root: Path,
) -> dict[str, dict[tuple[str, str], Edge]]:
    """DATA and DATA_RUNTIME -> the reads of a file under LOSAT/src whose owner (`dir_owner`) is in
    the other crate, by (reader node, owner node). A directory read (or a path cut to its
    directory) reads every file below it: it counts when a module there is in the other crate."""
    found: dict[str, dict[tuple[str, str], Edge]] = {DATA: {}, DATA_RUNTIME: {}}
    src = "/".join(SRC_DIR)
    for rel, ctx, source in files:
        for kind, at, path, whole in data_reads(source):
            if path != src and not path.startswith(src + "/"):
                continue  # fixtures under LOSAT/tests/, docs/: never in a module's directory
            inner = path[len(src) + 1:]
            here = ctx.modpath + tuple(d.name for d in source.inline_chain(at))
            mine = layers.crate(here)
            if mine is None:
                continue
            directory = (not whole or not inner or inner in owners
                         or src_root.joinpath(inner).is_dir())
            holder = inner if directory else posixpath.dirname(inner)
            owner = dir_owner(owners, holder)
            crates = {layers.crate(owner)}
            if directory:
                below = holder + "/" if holder else ""
                crates.update(layers.crate(module) for name, module in owners.items()
                              if name == holder or name.startswith(below))
            if not crates - {mine, None}:
                continue
            key = (layers.node(here), layers.node(owner))
            edge = found[kind].setdefault(key, Edge(*key))
            test = ctx.test or source.in_test(at)
            (edge.test if test else edge.code).append(
                DataSite(f"{src}/{rel}", source.line(at), owner, test,
                         path + "/" if directory else path)
            )
    return {kind: dict(sorted(edges.items())) for kind, edges in found.items()}


def scan_nested(
    files: list[tuple[str, Context, SourceFile]], layers: CrateLayers,
    owners: dict[str, tuple[str, ...]], existing: set[str],
) -> list[tuple[str, str, Site, str]]:
    """The modules whose crate is not that of the module that declares them (`mod x;`, `#[path]`
    or inline; the crate root declares the top-level modules of both crates), and the `#[path]`
    modules whose file lies outside the declaring file's directory and its module's directory, in
    a directory of the other crate (`dir_owner`): (module, the other node, site, file or "-")."""
    nested = []
    prefix = "/".join(SRC_DIR) + "/"
    for rel, ctx, source in files:
        for decl in sorted(source.mods + source.inline_mods, key=lambda d: d.at):
            chain = source.inline_chain(decl.at)
            parent = ctx.modpath + tuple(d.name for d in chain)
            module = parent + (decl.name,)
            mine = layers.crate(module)
            if mine is None:
                continue
            child = None if decl.inline else child_file(ctx, chain, decl, existing)
            other = None
            if parent and layers.crate(parent) not in (mine, None):
                other = parent
            elif child is not None and decl.path is not None:
                target = posixpath.dirname(child[0])
                home = children_dir(ctx, chain)
                if (target != posixpath.dirname(rel) and target != home
                        and not target.startswith(home + "/" if home else "")):
                    owner = dir_owner(owners, target)
                    if layers.crate(owner) not in (mine, None):
                        other = owner
            if other is not None:
                test = ctx.test or source.whole_file_test or source.in_test(decl.at)
                nested.append(("::".join(module), layers.node(other),
                               Site(prefix + rel, source.line(decl.at), module, test),
                               prefix + child[0] if child else "-"))
    return nested


def scan_crates(root: Path, rows: dict[tuple[str, ...], str]) -> CrateCheck:
    """The references from a `core` module to a `losat` module (code and test code), the inherent
    impls in a `losat` module of a type of a `core` module, the data reads and the modules across
    the two crates (`scan_data`, `scan_nested`), and the table's coverage."""
    src_root = root.joinpath(*SRC_DIR)
    if not (src_root / "lib.rs").is_file():
        raise ValueError(f"{src_root}: no lib.rs (is --root the repository root?)")
    sources, contexts, existing = walk_modules(src_root)
    prefix = "/".join(SRC_DIR) + "/"
    files = [(rel, contexts[rel], parsed(src_root, sources, rel)) for rel in sorted(contexts)]

    # The module tree, and the names a module can start a path with: its child modules, its `use`
    # bindings and the names of the modules it imports by a glob (`use super::*;`).
    modules: set[tuple[str, ...]] = {()}
    declared: dict[tuple[str, ...], str] = {}
    names: dict[tuple[str, ...], dict[str, tuple[str, ...]]] = {}
    globs: dict[tuple[str, ...], list[tuple[str, ...]]] = {}
    defined: set[tuple[tuple[str, ...], str]] = set()  # (module, name) of a struct, enum or union
    for rel, ctx, source in files:
        for m in DEF_RE.finditer(source.masked):
            defined.add((ctx.modpath + tuple(d.name for d in source.inline_chain(m.start())),
                         m.group(1)))
        for decl in source.mods + source.inline_mods:
            parent = ctx.modpath + tuple(d.name for d in source.inline_chain(decl.at))
            modules.add(parent + (decl.name,))
            names.setdefault(parent, {}).setdefault(decl.name, parent + (decl.name,))
            declared.setdefault(parent + (decl.name,), f"{prefix}{rel}:{source.line(decl.at)}")
    layers = CrateLayers(rows, modules)

    def lookup(here: tuple[str, ...], name: str) -> tuple[str, ...] | None:
        found = names.get(here, {}).get(name)
        for glob in globs.get(here, ()):
            if found is None:
                found = names.get(glob, {}).get(name)
        return found

    def target_of(segments: list[str], here: tuple[str, ...]) -> tuple[str, ...] | None:
        if segments[0] in ("crate", "super", "self"):
            return resolve(segments, here)
        head = lookup(here, segments[0])
        if head is None:
            return None
        return head + tuple(segment for segment in segments[1:] if segment not in ("self", "*"))

    for rel, ctx, source in files:
        for m in USE_RE.finditer(source.masked):
            here = ctx.modpath + tuple(d.name for d in source.inline_chain(m.start()))
            for segments, alias in use_bindings(source.masked, m.end())[0]:
                if not segments or segments[0] == "self" and len(segments) == 1:
                    continue
                target = target_of(segments, here)
                if target is None:
                    continue
                if segments[-1] == "*":
                    globs.setdefault(here, []).append(target)
                elif (alias or segments[-1]) != "_":
                    names.setdefault(here, {}).setdefault(alias or segments[-1], target)

    # Only a name bound to a module somewhere can start a bare path that reaches a module.
    module_names = {name for bound in names.values() for name, target in bound.items()
                    if target in modules} - KEYWORDS
    edges: dict[tuple[str, str], Edge] = {}
    cross_impls: list[tuple[str, str, Site]] = []
    for rel, ctx, source in files:
        masked = source.masked
        inner = {ctx.modpath + tuple(d.name for d in source.inline_chain(decl.at)) + (decl.name,)
                 for decl in source.inline_mods}
        crates_here = {layers.crate(module) for module in inner | {ctx.modpath}}
        if CORE not in crates_here:
            starts = []
        else:
            starts = sorted(
                [(m.start(), None) for m in REF_RE.finditer(masked)]
                + [(m.start(), None) for m in SELF_RE.finditer(masked)]
                + [(m.start(), m.group(1)) for m in BARE_RE.finditer(masked)
                   if m.group(1) in module_names]
            )
        done = 0  # the end of the last path read: a bare name inside it is one of its segments
        for at, bare in starts:
            if at < done or VISIBILITY_IN_RE.search(masked, max(0, at - 16), at):
                continue
            here = ctx.modpath + tuple(decl.name for decl in source.inline_chain(at))
            if layers.crate(here) != CORE:
                continue
            if bare is not None:
                head = lookup(here, bare)
                if head is None or head not in modules:
                    continue  # a path of another crate (`std::`), a type or an imported item
            leaves, done = parse_use_tree(masked, at)
            test = ctx.test or source.in_test(at)
            for leaf in leaves:
                target = target_of(leaf, here) if leaf else None
                if not target or layers.crate(target) != LOSAT:
                    continue
                key = (layers.node(here), layers.node(target))
                edge = edges.setdefault(key, Edge(*key))
                (edge.test if test else edge.code).append(
                    Site(prefix + rel, source.line(at), target, test)
                )
        for m in IMPL_RE.finditer(masked) if LOSAT in crates_here else ():
            here = ctx.modpath + tuple(decl.name for decl in source.inline_chain(m.start()))
            if layers.crate(here) != LOSAT:
                continue
            segments = impl_type(masked, source.pairs, m.start())
            if not segments or len(segments) == 1 and (here, segments[0]) in defined:
                continue
            target = target_of(segments, here)
            if target is None and len(segments) == 1:  # a type of a module imported by a glob
                target = next((glob + (segments[0],) for glob in globs.get(here, ())
                               if (glob, segments[0]) in defined), None)
            if target and layers.crate(target[:-1]) == CORE:
                test = ctx.test or source.in_test(m.start())
                cross_impls.append(
                    (layers.node(here), "::".join(target),
                     Site(prefix + rel, source.line(m.start()), target, test))
                )

    unlisted = [("::".join(module), declared.get(module, "-")) for module in sorted(modules)
                if len(module) == 1 and module not in rows]
    lib = next(source for rel, _, source in files if rel == "lib.rs")
    stale = []
    for key in sorted(rows):
        if key and key not in modules and not (
            len(key) == 1 and re.search(
                rf"(?<![A-Za-z0-9_])(?:const|static|fn|struct|enum|union|type|trait|macro_rules\s*!)"
                rf"\s+{re.escape(key[0])}(?![A-Za-z0-9_])", lib.masked)
        ):
            stale.append("::".join(key))
    owners = module_dirs(files)
    data = scan_data(files, layers, owners, src_root)
    return CrateCheck(layers, dict(sorted(edges.items())), cross_impls, unlisted, stale,
                      data[DATA], data[DATA_RUNTIME], scan_nested(files, layers, owners, existing))


def print_crate_list(check: CrateCheck) -> None:
    print("\t".join(("src", "dst", "scope", "site", "site_scope", "reference")))
    for edge in check.edges.values():
        for site in edge.code + edge.test:
            print(f"{edge.src}\t{edge.dst}\t{edge.scope}\t{site.where()}\t"
                  f"{'test' if site.test else 'code'}\t{site.reference()}")
    for node, type_path, site in check.cross_impls:
        print(f"CROSS-IMPL\t{node}\t{type_path}\t{'test' if site.test else 'code'}\t{site.where()}")
    for kind, edges in ((DATA, check.data), (DATA_RUNTIME, check.data_runtime)):
        for edge in edges.values():
            for site in edge.code + edge.test:
                print(f"{kind}\t{edge.src}\t{edge.dst}\t{'test' if site.test else 'code'}\t"
                      f"{site.where()}\t{site.reference()}")
    for module, other, site, file in check.nested:
        print(f"{NESTED}\t{module}\t{other}\t{'test' if site.test else 'code'}\t{site.where()}\t"
              f"{file}")


def report_crates(check: CrateCheck, layers_path: Path) -> None:
    for edge in check.edges.values():
        first = edge.first()
        print(f"UPWARD-CRATE\t{edge.src}\t{edge.dst}\t{edge.scope}\t{first.where()}\t"
              f"{first.reference()}\t{CRATE_HINT}")
    for node, type_path, site in check.cross_impls:
        print(f"CROSS-IMPL\t{node}\t{type_path}\t{'test' if site.test else 'code'}\t{site.where()}\t"
              f"an inherent impl must be in the crate of its type ({CORE}): move the impl into "
              f"{CORE}, or make its functions free functions in {LOSAT}")
    for kind, edges in ((DATA, check.data), (DATA_RUNTIME, check.data_runtime)):
        for edge in edges.values():
            first = edge.first()
            print(f"{kind}\t{edge.src}\t{edge.dst}\t{edge.scope}\t{first.where()}\t"
                  f"{first.reference()}\t{DATA_HINT}")
    for module, other, site, file in check.nested:
        crate = check.layers.crate(site.target)
        print(f"{NESTED}\t{module}\t{other}\t{'test' if site.test else 'code'}\t{site.where()}\t"
              f"{file}\ta {crate} module may not be declared in, or have its file in, a module of "
              f"the other crate: declare it in a {crate} module, or change its row")
    for module, where in check.unlisted:
        print(f"UNLISTED-CRATE\t{module}\t{where}\tno row in {layers_path.name}: add "
              f"`{module}<TAB>{CORE}` or `{module}<TAB>{LOSAT}`")
    for row in check.stale:
        print(f"STALE-CRATE\t{row}\tthe row in {layers_path.name} names no module (and no item of "
              f"lib.rs): remove or fix it")
    code = sum(1 for edge in check.edges.values() if edge.scope == "code")
    print(f"crate-layer check\tmodules={len(check.layers.modules)}\trows={len(check.layers.rows)}\t"
          f"upward={len(check.edges)}\tcode={code}\ttest={len(check.edges) - code}\t"
          f"cross_impl={len(check.cross_impls)}\tunlisted={len(check.unlisted)}\t"
          f"stale={len(check.stale)}\tdata={len(check.data)}\t"
          f"data_runtime={len(check.data_runtime)}\tnested={len(check.nested)}\t"
          f"total={check.findings()}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--edges", type=Path, help="default: <root>/LOSAT/tests/program_edges.tsv")
    parser.add_argument("--list", action="store_true",
                        help="print every edge with its code and test sites and first site")
    parser.add_argument("--crate-layers", type=Path,
                        help=f"default: <root>/LOSAT/tests/{CRATE_LAYERS_NAME}, checked when it exists "
                             "in a tree with one root")
    parser.add_argument("--list-crate", action="store_true",
                        help="print every site of every core -> losat edge, every cross-crate "
                             "inherent impl, data read and nested module")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    edges_path = args.edges or root / "LOSAT" / "tests" / "program_edges.tsv"
    layers_path = args.crate_layers or root / "LOSAT" / "tests" / CRATE_LAYERS_NAME
    crates = None
    split = source_roots.is_split(root)
    try:
        if split and (args.list_crate or args.crate_layers is not None):
            raise ValueError(f"{source_roots.CORE_SRC} exists: the crates are split, each module's "
                             f"crate is the root of its file and {CRATE_LAYERS_NAME} is not read")
        if args.list_crate:
            print_crate_list(scan_crates(root, load_crate_layers(layers_path)))
            return 0
        graph = scan(root)
        edges = graph.edges
        if args.list:
            print_list(edges)
            return 0
        listed = load_listed(edges_path)
        if not split and (args.crate_layers is not None or layers_path.is_file()):
            crates = scan_crates(root, load_crate_layers(layers_path))
    except (OSError, ValueError) as error:
        print(f"program-edge ratchet error: {error}", file=sys.stderr)
        return 2
    unexpected, stale, upward = evaluate(edges, listed)
    unexpected_count = len(unexpected) + len(graph.opaque)
    layering = " < ".join(LAYERS)
    bottom = f"{ALGORITHM}/{LAYERS[0]}"
    for edge in upward:
        first = edge.first()
        if edge.src == LAYERS[0]:
            fix = f"{bottom} uses no program: move the item into {bottom}"
        else:
            fix = (f"goes up the layering {layering}: move the item into {ALGORITHM}/{edge.src}, "
                   f"a program below it or {bottom}")
        print(f"UPWARD\t{edge.src} -> {edge.dst}\t{edge.scope}\t{first.where()}\t"
              f"{first.reference()}\t{fix}; a row in {edges_path.name} does not allow it")
    rule = f"rows are added only by review, for an edge down the layering ({edges_path.name})"
    for edge in graph.opaque.values():
        first = edge.first()
        print(f"UNEXPECTED\t{edge.src} -> {ALGORITHM}\t{edge.scope}\t{first.where()}\t"
              f"{first.reference()}\tnames the {ALGORITHM} module itself (a glob, alias or bare "
              f"import of it, or an item of {ALGORITHM}/mod.rs), which hides the program it "
              "reaches: name the program in the path")
    for edge in unexpected:
        first = edge.first()
        was = " (listed as test only)" if (edge.src, edge.dst) in listed else ""
        print(f"UNEXPECTED\t{edge.src} -> {edge.dst}\t{edge.scope}{was}\t{first.where()}\t"
              f"{first.reference()}\tnew reference between programs: take the item from a program "
              f"below {edge.src} or from {bottom}, or move it there; {rule}")
    for (src, dst), scope, edge in stale:
        if edge is None:
            print(f"STALE\t{src} -> {dst}\t{scope}\t-\t-\tlisted but gone: remove the row from "
                  f"{edges_path.name} (fewer edges are welcome)")
        else:
            first = edge.first()
            print(f"STALE\t{src} -> {dst}\t{scope}\t{first.where()}\t{first.reference()}\t"
                  f"listed as code, now only in test code: change the row's scope to test")
    print(f"program-edge ratchet\tedges={len(edges)}\tlisted={len(listed)}\t"
          f"unexpected={unexpected_count}\tstale={len(stale)}\tupward={len(upward)}")
    if crates is not None:
        report_crates(crates, layers_path)
    clean = not unexpected_count and not stale and not upward
    return 0 if clean and (crates is None or crates.clean()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
