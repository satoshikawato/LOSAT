#!/usr/bin/env python3
"""Keep the sites that go around a concept's one owner from growing in number.

No NCBI counterpart: this checks LOSAT's own source structure, not ported behavior.

For each family below LOSAT has one owner, a file through which the concept should go. A site that
goes around the owner has to be found and fixed again in every program, one pull request at a time:
the pull requests named with each family fixed the same defect program by program. This check
counts the sites outside the owners and outside test code per family, file and key, and freezes
the numbers in `LOSAT/tests/owner_sites.tsv`, so that a new site fails CI unless its row says why.

Families (key: what is counted):

- `ncbi-env`: an environment variable read outside `LOSAT/src/blastinput/ncbi_environment.rs`
  (#1729 and #1730 removed per-site reads of variables NCBI ignores). A site is `env::var`,
  `env::var_os`, `env::vars` or `env::vars_os`, called or passed as a value, with or without
  `std::`/`::std::`, through an alias (`use std::env as e;`), or bare after
  `use std::env::{var_os, ..}` (also `::*` and `var_os as getenv`). Key: the name when the first
  argument is a string literal (`BATCH_SIZE`), `<all>` for `vars`/`vars_os`, else `<expr>`. Not
  sites: names that start `LOSAT_` (LOSAT's own debug and switch variables), `env!` and
  `option_env!` (compile time), and the owners `LOSAT/src/blastinput/ncbi_environment.rs`,
  `LOSAT/src/utils/xdiag.rs` (diagnostic variables) and `LOSAT/src/utils/xswitch.rs` (speed
  switches).
- `os-text`: a file or OS name turned into text outside `LOSAT/src/utils/os_bytes.rs`, the owner
  that keeps a name's bytes as NCBI writes them (#1602, #1609 and #1659 each fixed names that are
  not UTF-8 in several tools). A site is a method call `.display()` or `.to_string_lossy()` with
  no arguments; key: the method. Debug lines are not sites: a site inside a block whose
  controlling `if`, `else if`, `while` or match guard names `verbose` or `debug` (a word or a
  `_`-separated part of a name, any case, not negated by a `!` or `!(` right before its path) or
  `xdiag::`, and a site inside a call, macro call, tuple or array, up to the enclosing block, that
  has a string literal starting `LOSAT_` as an argument
  (`eprintln!("LOSAT_X_DPCAPTURE: {}", p.display())`), and a site anywhere inside the arguments of
  `eprintln!`, `eprint!`, `format!`, `println!` or `print!` whose first argument is a string
  literal that starts with a bracketed tag of upper-case letters, digits and `_` that starts with
  a letter (`eprintln!("[X_REACH] {}", p.display())`; not `"[11] ..."`, an SQLite code).
- `direct-io`: output written, or a closed pipe judged, outside the output owners
  `LOSAT/src/report/ostream.rs` (`ReportStream`, `ends_like_sigpipe`), `LOSAT/src/ncbi_app/files.rs`
  (`open_output_file`), `LOSAT/src/report/run_files.rs` and
  `LOSAT/src/algorithm/psiblast/pssm_save.rs` (the -out_pssm writer that line WQA's D48 adds;
  listed ahead of it). #1508, #1563, #1604, #1620, #1667, #1734, #1786, #1809 and #1812 moved the
  tools onto the owners one group at a time. Keys: `stdout` (`io::stdout` with or without
  `std::`, through an alias of `std::io` or a bare import; `print!` and `println!`, also with
  `std::`), `stderr` (`io::stderr` in the same forms), `file-create` (`File::create`,
  `File::create_new`, `File::options`, `OpenOptions::new`, `fs::write`), `closed-pipe`
  (`ErrorKind::BrokenPipe`, a mention of `ends_like_sigpipe` other than its definition and
  imports). `eprintln!` and `eprint!` are not counted: most of the some 360 outside test code are
  LOSAT's debug lines behind `LOSAT_*` variables or `verbose`, and the user-visible ones cannot be
  told from those here.
- `db-u32`: `as u32` and `as i32` (the keys) in the database readers and writers, as a preventive
  count (#1593, #1616, #1660 and #1781 widened 32-bit lengths reader by reader): the files under
  `LOSAT/src/seqdb/`, `writedb/`, `dbindex/`, `seqmasks_io/`, `blastdbcmd/`, `blastdbcheck/` and
  `blast_formatter/`, and `LOSAT/src/report/query_bioseq.rs`,
  `LOSAT/src/algorithm/common/database.rs`, `LOSAT/src/algorithm/blastn/blast_engine/database.rs`,
  `LOSAT/src/algorithm/tblastn/database.rs`, `LOSAT/src/algorithm/tblastx/database.rs` (and
  `LOSAT/src/common/database.rs` should it appear). No owner. `as usize` is not counted (too many,
  and 32 bits on wasm32 anyway).
- `web-wait`: fixed sleeps and copied settle helpers in `web/app/tests/**/*.ts` (#1598, #1687,
  #1712, #1744, #1762, #1767 and #1815 each added a local wait). Keys: `waitForTimeout` (a call
  `.waitForTimeout(`, spaces and line breaks allowed around the dot; no owner), `settle-helper` (a
  function named `settle`, `settled`, `until` or `waitFor` + an upper-case letter: `function name`,
  `async function name`, or `const`/`let`/`var name =` an `async` or `function` expression or an
  arrow function, also a generic one `<T,>(..) =>`; a value of another kind is not one). Owners of `settle-helper`:
  `web/app/tests/e2e/support/search.ts` (`settled`, for the end-to-end tests) and
  `web/app/tests/unit/support/wait.ts` (`settle` and `until`, for the unit tests).

How sites are found. Rust: every `.rs` under `LOSAT/src`, with comments, string literals and char
literals blanked by check_program_edges.py's masking (keys that are string literals are read from
the original text at the same offsets). Test code is left out as check_program_edges.py reads it:
a site inside an item, statement or field under a `cfg` that requires `test` (`all(test, x)`;
`any(test, x)` is code), inside a `#[test]` fn, in a file reached only through a
`#[cfg(test)] mod x;` (transitively, from the crate roots `lib.rs`, `main.rs` and `bin/`), or under
an inner `#![cfg(test)]`; a file `*_tests.rs` or `tests.rs` that no crate root reaches is test code
too, any other file no root reaches is code. TypeScript: `//` and `/* */` comments, string and
template literals (not their `${...}` parts) and regular expression literals are blanked by a small
masker here; a `/` starts a regular expression after an operator, an opening bracket, `}`, `,`,
`;` or a keyword such as `return`, and divides anywhere else.

Known limits: the matching is textual, so a name the code builds (in a macro), a `use` inside one
item (read as the whole file's), `use std::io::ErrorKind::BrokenPipe;` then a bare `BrokenPipe`, or
another type's `File::create` can be missed or counted. A `settle-helper` that is an object
property (`settle: async () => {}`) or a class method (`async until() {}`) is not counted. `.display()` and `.to_string_lossy()` are
counted on any type, LOSAT's own included. A file brought in by `include!` is read as the file it
is (code unless named `*_tests.rs` or `tests.rs`). The TypeScript masker does not know JSX, and a
`/` right after a closing parenthesis is read as division, so a regular expression that starts
right after the condition of an `if` is not blanked. A `mod x;` whose file cannot be found, or one
with `#[cfg_attr(..., path = "...")]`, stops the check (exit 2).

The list. `LOSAT/tests/owner_sites.tsv` holds a header line and one row per family, file and key,
`family<TAB>file<TAB>key<TAB>count<TAB>frozen<TAB>case`: the file from the repository root, the
count allowed now (above 0), the count of 2026-12-01 (origin/dev 90bc3762c4) and, optional, free
text (a row may end after `frozen`). `frozen` is the number the ratchet started from and only
falls. Its `#` header holds one policy line per family, `#policy<TAB><family><TAB>reasons` or
`shrink-only`. Policy `reasons`: a change may add a site by raising the `count` of its row (or
adding a row with `frozen` 0) and naming its pull request in `case` (with the NCBI reference, or
why the site cannot go through the owner); a reviewer reads `case`. Policy `shrink-only`: no count
may rise above `frozen`, case or not. Until 2026-12-04 18:00 JST (v0.2.0's cut C5) every family is
`reasons`; after it a pull request flips the families that have an owner to `shrink-only`. The
check holds no date: it compares counts and reads the policy lines.

The ratchet prints one tab-separated line per finding, with every site of the row (a new site may
be any of them: the site after the listed count in file order is not necessarily the new one):
- UNEXPECTED (exit 1): a count above `count` (or a family, file and key not listed), or above
  `frozen` with an empty `case` or under `shrink-only`: a new site. The line names the owner to go
  through and what to do instead.
- STALE: a count below `count`. It is printed, with a GitHub `::warning file=...::` annotation on
  the list that names the row and the count to lower it to, and does not fail, so that a change
  elsewhere that removes a site is never red because of this list: that change lowers its row
  when it can. `--strict` fails on STALE too (exit 1).

Usage: python3 LOSAT/tests/check_owner_sites.py --root .
       python3 LOSAT/tests/check_owner_sites.py --root . --strict
       python3 LOSAT/tests/check_owner_sites.py --root . --list
       (`--list` prints the header line and every count as list rows; a row keeps its `case` and
       its `frozen` (lowered to the count when that is lower), a row that is not yet listed gets
       `frozen` 0, and with no list file every `frozen` is the count. Keep the `#` lines at the
       top of the list and put the `--list` output below them:
       { grep '^#' LOSAT/tests/owner_sites.tsv; python3 LOSAT/tests/check_owner_sites.py --root . --list; } > owner_sites.new && mv owner_sites.new LOSAT/tests/owner_sites.tsv
       then name the pull request in the `case` of each new or raised row. `--sites FILE` reads
       another list. A list that exists and is malformed exits 2.)
Exit status: 0 clean (STALE is printed), 1 UNEXPECTED, or STALE with `--strict`, 2 a source file
or a list could not be read or is malformed, or a `mod x;` cannot be followed.
"""

from __future__ import annotations

import argparse
import bisect
import os
import posixpath
import re
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Callable, Iterator, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

from check_program_edges import (  # noqa: E402  (a sibling checker: one masking, one cfg(test) reader)
    Context,
    SourceFile,
    child_file,
    match_brackets,
)

LIST_NAME = "owner_sites.tsv"
LIST_HEADER = ("family", "file", "key", "count", "frozen", "case")
POLICY_MARK = "#policy"
POLICIES = ("reasons", "shrink-only")
RUST_SRC = "LOSAT/src"
WEB_TESTS = "web/app/tests"

# The patterns start with a literal where they can: Python's `re` then skips ahead to it, where a
# leading `\b` or look-behind is tried at every offset (20-40 times slower over 40 MB). What comes
# before a match is checked by `name_starts` and `path_start` instead.
NAME_CHARS = frozenset("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_$")
LINE_RE = re.compile(r"\n")
ELEMENT_SCAN_RE = re.compile(r"[,(\[{]")
MOD_DECL_RE = re.compile(r"mod\s+(?:r#)?[A-Za-z_][A-Za-z0-9_]*\s*;")  # a file that has children
USE_RE = re.compile(r"use\b")
USE_TOKEN_RE = re.compile(r"::|[{},*]|(?:r#)?[A-Za-z_][A-Za-z0-9_]*")
FN_BEFORE_RE = re.compile(r"\bfn\s+$")
STD_BEFORE_RE = re.compile(r"(?:::\s*)?std\s*::\s*$")
SPACE_RE = re.compile(r"\s*")
STRING_LITERAL_RE = re.compile(r'(?:[bc]?r(#*)"(.*)"\1|[bc]?"((?:[^"\\]|\\.)*)")', re.S)
COUNT_RE = re.compile(r"[1-9][0-9]*")
FROZEN_RE = re.compile(r"0|[1-9][0-9]*")


def name_starts(masked: str, at: int) -> bool:
    """Whether a name starts at `at` (not the end of a longer one)."""
    return at == 0 or masked[at - 1] not in NAME_CHARS


def path_start(masked: str, at: int) -> int | None:
    """Where the path whose segment starts at `at` starts: `at` when no `::` comes before it, the
    `std::` or `::std::` before it, or None when it continues another name or path."""
    if not name_starts(masked, at):
        return None
    j = at
    while j > 0 and masked[j - 1].isspace():
        j -= 1
    if masked[max(0, j - 2) : j] != "::":
        return at
    m = STD_BEFORE_RE.search(masked, max(0, at - 32), at)
    if m is None or not name_starts(masked, m.start()) or masked[m.start() - 1 : m.start()] == ":":
        return None
    return m.start()


# ---- Source text as the families read it ---------------------------------------------------------


class Text:
    """A source file: its text, the masked text (same offsets), bracket pairs and test spans."""

    def __init__(
        self, rel: str, text: str, masked: str, pairs: dict[int, int],
        in_test: Callable[[int], bool] = lambda offset: False,
    ) -> None:
        self.rel = rel  # from the repository root
        self.text = text
        self.masked = masked
        self.pairs = pairs  # opener offset -> closer offset
        self.in_test = in_test
        self._line_starts: list[int] | None = None
        self._opens: list[int] | None = None
        self._parent: dict[int, int] = {}
        self._openers: dict[int, int] | None = None
        self._uses: list[tuple[int, int]] | None = None

    @classmethod
    def rust(cls, rel: str, source: SourceFile) -> Text:
        return cls(rel, source.text, source.masked, source.pairs, source.in_test)

    def line(self, offset: int) -> int:
        if self._line_starts is None:
            self._line_starts = [0] + [m.end() for m in LINE_RE.finditer(self.text)]
        return bisect.bisect_right(self._line_starts, offset)

    def enclosing(self, offset: int) -> Iterator[int]:
        """The openers of the bracket groups around `offset`, innermost first."""
        if self._opens is None:
            self._opens = sorted(self.pairs)
            stack: list[int] = []
            for o in self._opens:
                while stack and self.pairs[stack[-1]] < o:
                    stack.pop()
                self._parent[o] = stack[-1] if stack else -1
                stack.append(o)
        k = bisect.bisect_left(self._opens, offset) - 1
        o = self._opens[k] if k >= 0 else -1
        while o >= 0 and self.pairs[o] < offset:
            o = self._parent[o]
        while o >= 0:
            yield o
            o = self._parent[o]

    def opener(self, closer: int) -> int | None:
        if self._openers is None:
            self._openers = {c: o for o, c in self.pairs.items()}
        return self._openers.get(closer)

    def elements(self, open_: int) -> Iterator[tuple[int, int]]:
        """The comma-separated elements of the group at `open_`: (first non-space, end)."""
        close = self.pairs.get(open_, len(self.masked))
        start = i = open_ + 1
        while True:
            m = ELEMENT_SCAN_RE.search(self.masked, i, close)
            end = close if m is None else m.start()
            if m is not None and m.group() != ",":
                i = min(self.pairs.get(end, close), close) + 1
                continue
            first = start
            while first < end and self.text[first].isspace():
                first += 1
            if first < end:
                yield first, end
            if m is None:
                return
            start = i = end + 1

    def uses(self) -> list[tuple[int, int]]:
        """The `use` declarations: (offset of `use`, offset after its `;`)."""
        if self._uses is None:
            self._uses = []
            for m in USE_RE.finditer(self.masked):
                if name_starts(self.masked, m.start()):
                    end = self.masked.find(";", m.end())
                    self._uses.append((m.start(), len(self.masked) if end < 0 else end + 1))
        return self._uses

    def in_use(self, offset: int) -> bool:
        """Whether `offset` is inside a `use` declaration (an import is not a site)."""
        uses = self.uses()
        k = bisect.bisect_right(uses, (offset, len(self.masked) + 1)) - 1
        return k >= 0 and uses[k][0] <= offset < uses[k][1]


# ---- The TypeScript masker -----------------------------------------------------------------------

TS_CANDIDATE_RE = re.compile(r"//|/\*|[\"'`/]")
TS_CANDIDATE_IN_EXPR_RE = re.compile(r"//|/\*|[\"'`/{}]")  # inside `${...}` braces count
TS_STRING_RE = {
    '"': re.compile(r'"(?:[^"\\\n]|\\[\s\S])*"?'),
    "'": re.compile(r"'(?:[^'\\\n]|\\[\s\S])*'?"),
}
TS_TEMPLATE_TEXT_RE = re.compile(r"(?:[^`\\$]|\\[\s\S]|\$(?!\{))*")
TS_REGEX_AFTER = frozenset("(,=:[!&|?{};+-*%<>~^")
TS_REGEX_KEYWORDS = frozenset({
    "return", "typeof", "instanceof", "in", "of", "new", "delete", "void", "throw", "case", "do",
    "else", "yield", "await",
})


def blank(text: str) -> str:
    """`text` as spaces, keeping its newlines (so offsets and line numbers stay)."""
    if "\n" not in text:
        return " " * len(text)
    return "\n".join(" " * len(part) for part in text.split("\n"))


def regex_literal_end(text: str, start: int) -> int | None:
    """The end of the regular expression literal whose `/` is at `start`, if it is one."""
    k = start - 1
    while k >= 0 and text[k].isspace():
        k -= 1
    if k >= 0 and text[k] not in TS_REGEX_AFTER:
        w = k
        while w >= 0 and text[w] in NAME_CHARS:
            w -= 1
        if text[w + 1 : k + 1] not in TS_REGEX_KEYWORDS:
            return None
    j, in_class = start + 1, False
    while j < len(text) and text[j] != "\n":
        c = text[j]
        if c == "\\":
            j += 2
            continue
        if c == "[":
            in_class = True
        elif c == "]":
            in_class = False
        elif c == "/" and not in_class:
            return j + 1
        j += 1
    return None


def mask_ts(text: str) -> str:
    """`text` with comments, string and template literals (not `${...}`) and regexes blanked."""
    spans: list[tuple[int, int]] = []
    braces: list[int] = []  # per open `${`, the depth of the plain braces inside it
    n = len(text)

    def template(blank_from: int, at: int) -> int:
        """Blank a template literal from `blank_from` (its opening backtick, or the text after a
        `${...}`) over its text from `at` to its closing backtick, or up to a `${` (kept)."""
        end = TS_TEMPLATE_TEXT_RE.match(text, at).end()
        if text.startswith("${", end):
            spans.append((blank_from, end))
            braces.append(0)
            return end + 2
        end = min(end + 1, n)
        spans.append((blank_from, end))
        return end

    i = 0
    while i < n:
        m = (TS_CANDIDATE_IN_EXPR_RE if braces else TS_CANDIDATE_RE).search(text, i)
        if m is None:
            break
        start, token = m.start(), m.group()
        if token == "//":
            end = text.find("\n", start)
            i = n if end < 0 else end
            spans.append((start, i))
        elif token == "/*":
            end = text.find("*/", start + 2)
            i = n if end < 0 else end + 2
            spans.append((start, i))
        elif token in TS_STRING_RE:
            i = TS_STRING_RE[token].match(text, start).end()
            spans.append((start, i))
        elif token == "`":
            i = template(start, start + 1)
        elif token == "{":
            braces[-1] += 1
            i = start + 1
        elif token == "}":
            if braces[-1]:
                braces[-1] -= 1
                i = start + 1
            else:  # the end of a `${...}`: the template's text goes on
                braces.pop()
                i = template(start + 1, start + 1)
        else:  # "/"
            end = regex_literal_end(text, start)
            if end is None:
                i = start + 1
            else:
                spans.append((start, end))
                i = end
    out, last = [], 0
    for a, b in spans:
        out.append(text[last:a])
        out.append(blank(text[a:b]))
        last = b
    out.append(text[last:])
    return "".join(out)


# ---- Paths through a module of std: `std::env::var`, `io::stdout`, bare imports ------------------


def use_leaves(tokens: list[str]) -> list[tuple[tuple[str, ...], str | None]]:
    """The paths a `use` tree names, each with its `as` name: `std::env::{self as e, var}` gives
    (std, env, self) as e and (std, env, var)."""
    leaves: list[tuple[tuple[str, ...], str | None]] = []

    def tree(i: int, prefix: tuple[str, ...]) -> int:
        if i < len(tokens) and tokens[i] == "::":
            i += 1
        path = list(prefix)
        while i < len(tokens):
            token = tokens[i]
            if token == "{":
                i += 1
                while i < len(tokens) and tokens[i] != "}":
                    if tokens[i] == ",":
                        i += 1
                        continue
                    j = tree(i, tuple(path))
                    i = j if j > i else i + 1
                return i + 1
            if token == "*":
                leaves.append((tuple(path) + ("*",), None))
                return i + 1
            if token in ("::", ",", "}"):
                return i
            path.append(token.removeprefix("r#"))
            i += 1
            if i < len(tokens) and tokens[i] == "::":
                i += 1
                continue
            alias = None
            if i + 1 < len(tokens) and tokens[i] == "as":
                alias = tokens[i + 1].removeprefix("r#")
                i += 2
            leaves.append((tuple(path), alias))
            return i
        return i

    tree(0, ())
    return leaves


def imports(source: Text, module: tuple[str, ...], functions: tuple[str, ...]
            ) -> tuple[tuple[str, ...], dict[str, str]]:
    """The names that stand for `module` in the file (its last segment and its aliases), and the
    bare names that stand for its `functions` (name -> function)."""
    names = {module[-1]}
    bare: dict[str, str] = {}
    masked = source.masked
    for start, end in source.uses():
        if module[-1] not in masked[start:end]:
            continue
        for path, alias in use_leaves(USE_TOKEN_RE.findall(masked, start + 3, end - 1)):
            if path in (module, module + ("self",)):
                if alias and alias != "_":
                    names.add(alias)
            elif len(path) == len(module) + 1 and path[:-1] == module:
                if path[-1] == "*":
                    bare.update({name: name for name in functions})
                elif path[-1] in functions and alias != "_":
                    bare[alias or path[-1]] = path[-1]
    return tuple(sorted(names)), bare


@lru_cache(maxsize=None)
def qualified_re(names: tuple[str, ...], functions: tuple[str, ...]) -> re.Pattern[str]:
    """`env::var` (or an alias's `e::var`); what comes before is checked by `path_start`."""
    return re.compile(
        rf"(?:{'|'.join(names)})\s*::\s*({'|'.join(functions)})\b(?!\s*!)"
    )


@lru_cache(maxsize=None)
def bare_re(names: tuple[str, ...]) -> re.Pattern[str]:
    return re.compile(rf"({'|'.join(names)})\s*\(")


def path_sites(source: Text, module: tuple[str, ...], functions: tuple[str, ...]
               ) -> list[tuple[int, str, int | None]]:
    """The calls of `module`'s `functions` (module `std::x`) and their uses as values:
    (offset, function, offset of the call's `(` or None)."""
    names, bare = imports(source, module, functions)
    masked = source.masked
    found: list[tuple[int, str, int | None]] = []
    for m in qualified_re(names, functions).finditer(masked):
        at = path_start(masked, m.start())
        if at is None or source.in_use(at):
            continue
        after = SPACE_RE.match(masked, m.end()).end()
        found.append((at, m.group(1), after if masked.startswith("(", after) else None))
    if bare:
        for m in bare_re(tuple(sorted(bare))).finditer(masked):
            at = m.start()
            if (not name_starts(masked, at) or masked[at - 1 : at] in (".", ":")
                    or source.in_use(at) or FN_BEFORE_RE.search(masked, max(0, at - 8), at)):
                continue
            found.append((at, bare[m.group(1)], m.end() - 1))
    return found


def literal_argument(source: Text, open_: int | None) -> str | None:
    """The first argument of the call at `open_` when it is a string literal: its text."""
    if open_ is None:
        return None
    for start, end in source.elements(open_):
        m = STRING_LITERAL_RE.fullmatch(source.text[start:end].rstrip())
        if m is None:
            return None
        value = m.group(2) if m.group(2) is not None else m.group(3)
        return value if value and not re.search(r"\s", value) else None
    return None


# ---- The families ---------------------------------------------------------------------------------

ENV_FUNCTIONS = ("var", "var_os", "vars", "vars_os")
ENV_ALL = frozenset({"vars", "vars_os"})


def ncbi_env_sites(source: Text) -> Iterator[tuple[int, str]]:
    for at, function, open_ in path_sites(source, ("std", "env"), ENV_FUNCTIONS):
        if function in ENV_ALL:
            key = "<all>"
        else:
            key = literal_argument(source, open_) or "<expr>"
        if not key.startswith("LOSAT_"):
            yield at, key


OS_TEXT_RE = re.compile(r"\.\s*(display|to_string_lossy)\s*\(\s*\)")
DEBUG_NAME_RE = re.compile(r"(?<![A-Za-z0-9])(?:verbose|debug)(?![A-Za-z0-9])", re.I)
NEGATED_PAREN_RE = re.compile(r"!\s*\(\s*$")
# `!`, then `name.`, `name().` or `name ( ) .` steps. The space before `(` belongs to the optional
# call and the space before `.` to the step, so no two neighbouring repeats can take the same
# space (CodeQL py/redos #53 on the form that put `\s*` on both sides of the optional call).
NEGATED_RE = re.compile(r"!\s*(?:[A-Za-z_][A-Za-z0-9_]*(?:\s*\(\s*\))?\s*\.\s*)*$")
XDIAG_RE = re.compile(r"\bxdiag\s*::")
CONTROL_RE = re.compile(r"\b(?:if|while)\b")
LOSAT_LITERAL_RE = re.compile(r'(?:[bc]?r#*)?"LOSAT_')
# "[X_REACH] ...": a debug tag. Not "[11] database disk image is malformed" (an SQLite code the
# user reads, seqdb/tax_sqlite.rs), so the tag starts with a letter.
TAG_LITERAL_RE = re.compile(r'(?:[bc]?r#*)?"\[[A-Z][A-Z0-9_]*\]')
TAG_MACROS = frozenset({"eprintln", "eprint", "format", "println", "print"})
MACRO_BEFORE_RE = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*!\s*$")


def control_condition(source: Text, block: int) -> str | None:
    """The condition of the `if`, `else if`, `while` or match guard that controls the block whose
    `{` is at `block`, as masked text; None for any other block."""
    masked = source.masked
    i = block - 1
    while i >= 0:
        c = masked[i]
        if c in ")]":
            opener = source.opener(i)
            if opener is None:
                break
            i = opener - 1
            continue
        if c in ";{}([,":
            break
        i -= 1
    head = masked[i + 1 : block]
    for m in reversed(list(CONTROL_RE.finditer(head))):
        before = head[: m.start()]
        if sum(before.count(c) for c in "([") == sum(before.count(c) for c in ")]"):
            return head[m.end():]
    return None


def names_debug(condition: str) -> bool:
    """`verbose`, `args.verbose`, `debug_enabled()`, `xdiag::on(..)`; not `!args.verbose`."""
    if XDIAG_RE.search(condition):
        return True
    for m in DEBUG_NAME_RE.finditer(condition):
        name = m.start()
        while name > 0 and (condition[name - 1].isalnum() or condition[name - 1] == "_"):
            name -= 1
        if not NEGATED_RE.search(condition, 0, name) and not NEGATED_PAREN_RE.search(condition, 0, name):
            return True
    return False


def tagged_macro(source: Text, open_: int) -> bool:
    """Whether the group at `open_` is the arguments of `eprintln!`, `eprint!`, `format!`,
    `println!` or `print!` (any path before it) whose first argument is a string literal that
    starts with a bracketed tag (`eprintln!("[X_REACH] cannot write {}", ..)`)."""
    m = MACRO_BEFORE_RE.search(source.masked, max(0, open_ - 40), open_)
    if m is None or m.group(1) not in TAG_MACROS or not name_starts(source.masked, m.start()):
        return False
    for start, _ in source.elements(open_):
        return source.masked[start] == " " and TAG_LITERAL_RE.match(source.text, start) is not None
    return False


def debug_reason(source: Text, at: int) -> str | None:
    """Why the site at `at` is a debug line (`condition`, `LOSAT_ literal` or `tag`), or None."""
    in_statement = True
    for open_ in source.enclosing(at):
        if tagged_macro(source, open_):
            return "tag"
        if source.masked[open_] == "{":
            condition = control_condition(source, open_)
            if condition is not None and names_debug(condition):
                return "condition"
            in_statement = False  # a literal counts only in the site's own statement
        elif in_statement:
            for start, _ in source.elements(open_):
                if source.masked[start] == " " and LOSAT_LITERAL_RE.match(source.text, start):
                    return "LOSAT_ literal"
    return None


def os_text_sites(source: Text) -> Iterator[tuple[int, str]]:
    for m in OS_TEXT_RE.finditer(source.masked):
        if debug_reason(source, m.start(1)) is None:
            yield m.start(1), m.group(1)


PRINT_RE = re.compile(r"print(?:ln)?\s*!(?!=)")
FILE_CREATE_RE = re.compile(r"File\s*::\s*(?:create|create_new|options)\b|OpenOptions\s*::\s*new\b")
FS_WRITE_RE = re.compile(r"fs\s*::\s*write\b")
CLOSED_PIPE_RE = re.compile(r"ErrorKind\s*::\s*BrokenPipe\b|ends_like_sigpipe\b")


def direct_io_sites(source: Text) -> Iterator[tuple[int, str]]:
    for at, function, _ in path_sites(source, ("std", "io"), ("stdout", "stderr")):
        yield at, function
    masked = source.masked
    for m in PRINT_RE.finditer(masked):
        at = path_start(masked, m.start())
        if at is not None and masked[at - 1 : at] != ".":
            yield at, "stdout"
    for m in FILE_CREATE_RE.finditer(masked):
        if name_starts(masked, m.start()) and not source.in_use(m.start()):
            yield m.start(), "file-create"
    for m in FS_WRITE_RE.finditer(masked):
        at = path_start(masked, m.start())
        if at is not None and not source.in_use(at):
            yield at, "file-create"
    for m in CLOSED_PIPE_RE.finditer(masked):
        at = m.start()
        if (name_starts(masked, at) and not source.in_use(at)
                and not FN_BEFORE_RE.search(masked, max(0, at - 8), at)):
            yield at, "closed-pipe"


AS_32_RE = re.compile(r"as\s+([ui]32)\b")


def db_u32_sites(source: Text) -> Iterator[tuple[int, str]]:
    for m in AS_32_RE.finditer(source.masked):
        if name_starts(source.masked, m.start()):
            yield m.start(), f"as {m.group(1)}"


WAIT_FOR_TIMEOUT_RE = re.compile(r"\.\s*(waitForTimeout)\s*\(")
HELPER_NAME = r"(settle|settled|until|waitFor[A-Z][A-Za-z0-9_$]*)"
HELPER_FUNCTION_RE = re.compile(rf"function\s*\*?\s*{HELPER_NAME}(?![\w$])")
HELPER_BINDING_RE = re.compile(
    rf"(?:const|let|var)\s+{HELPER_NAME}\s*(?::[^;]*?)?=(?![=>])\s*"
    r"(async\b|function\b|(?:<[^>()]*>\s*)?\(|[A-Za-z_$][\w$]*\s*=>)"
)
ARROW_AFTER_RE = re.compile(r"\s*(?::[^;{=]*)?=>")


def web_wait_sites(source: Text) -> Iterator[tuple[int, str]]:
    masked = source.masked
    for m in WAIT_FOR_TIMEOUT_RE.finditer(masked):
        yield m.start(1), "waitForTimeout"
    for m in HELPER_FUNCTION_RE.finditer(masked):
        if name_starts(masked, m.start()):
            yield m.start(1), "settle-helper"
    for m in HELPER_BINDING_RE.finditer(masked):
        if not name_starts(masked, m.start()):
            continue
        if m.group(2).endswith("("):  # an arrow function, not a value in brackets
            close = source.pairs.get(m.end(2) - 1)
            if close is None or not ARROW_AFTER_RE.match(masked, close + 1):
                continue
        yield m.start(1), "settle-helper"


@dataclass(frozen=True)
class Family:
    name: str
    language: str  # "rs": every .rs under LOSAT/src; "ts": every .ts under web/app/tests
    scope: tuple[str, ...]  # from the repository root; a directory ends in `/`; empty: all
    owners: dict[str, tuple[str, ...]]  # owner file -> the keys it owns (empty: every key)
    keys: tuple[str, ...]  # the keys a row may name (empty: any)
    needles: tuple[str, ...]  # a file whose text has none of these has no site
    find: Callable[[Text], Iterator[tuple[int, str]]]
    owner_text: str  # for the messages
    advice: str  # what to do instead of a new site

    def covers(self, rel: str) -> bool:
        return not self.scope or any(
            rel.startswith(p) if p.endswith("/") else rel == p for p in self.scope
        )


DB_SCOPE = (
    "LOSAT/src/seqdb/", "LOSAT/src/writedb/", "LOSAT/src/dbindex/", "LOSAT/src/seqmasks_io/",
    "LOSAT/src/blastdbcmd/", "LOSAT/src/blastdbcheck/", "LOSAT/src/blast_formatter/",
    "LOSAT/src/report/query_bioseq.rs", "LOSAT/src/algorithm/common/database.rs",
    "LOSAT/src/common/database.rs", "LOSAT/src/algorithm/blastn/blast_engine/database.rs",
    "LOSAT/src/algorithm/tblastn/database.rs", "LOSAT/src/algorithm/tblastx/database.rs",
)

FAMILIES = (
    Family(
        name="ncbi-env",
        language="rs",
        scope=(),
        owners={
            "LOSAT/src/blastinput/ncbi_environment.rs": (),
            "LOSAT/src/utils/xdiag.rs": (),
            "LOSAT/src/utils/xswitch.rs": (),
        },
        keys=(),
        needles=("env",),
        find=ncbi_env_sites,
        owner_text="LOSAT/src/blastinput/ncbi_environment.rs; utils/xdiag.rs for diagnostic and "
                   "utils/xswitch.rs for speed-switch variables",
        advice="read the variable once through LOSAT/src/blastinput/ncbi_environment.rs (add a "
               "reader there) and pass the value",
    ),
    Family(
        name="os-text",
        language="rs",
        scope=(),
        owners={"LOSAT/src/utils/os_bytes.rs": ()},
        keys=("display", "to_string_lossy"),
        needles=("display", "to_string_lossy"),
        find=os_text_sites,
        owner_text="LOSAT/src/utils/os_bytes.rs",
        advice="write the name's bytes with utils::os_bytes (os_str_bytes, ...) as NCBI does",
    ),
    Family(
        name="direct-io",
        language="rs",
        scope=(),
        owners={
            "LOSAT/src/report/ostream.rs": (),
            "LOSAT/src/ncbi_app/files.rs": (),
            "LOSAT/src/report/run_files.rs": (),
            # The -out_pssm writer that line WQA's D48 adds as an owner (not on dev yet).
            "LOSAT/src/algorithm/psiblast/pssm_save.rs": (),
        },
        keys=("stdout", "stderr", "file-create", "closed-pipe"),
        needles=("stdout", "stderr", "print", "File", "OpenOptions", "write", "BrokenPipe",
                 "ends_like_sigpipe"),
        find=direct_io_sites,
        owner_text="LOSAT/src/report/ostream.rs, LOSAT/src/ncbi_app/files.rs, "
                   "LOSAT/src/report/run_files.rs, LOSAT/src/algorithm/psiblast/pssm_save.rs",
        advice="write through ReportStream (report/ostream.rs) or ncbi_app::files "
               "(open_output_file), and judge a closed pipe with report::ostream",
    ),
    Family(
        name="db-u32",
        language="rs",
        scope=DB_SCOPE,
        owners={},
        keys=("as u32", "as i32"),
        needles=("u32", "i32"),
        find=db_u32_sites,
        owner_text="none (the database readers and writers)",
        advice="read a length or position as u64 or with u32::try_from; a cast that copies "
               "NCBI's own Int4 truncation may be listed (case: \"NCBI Int4\" and the NCBI source)",
    ),
    Family(
        name="web-wait",
        language="ts",
        scope=(),
        owners={
            "web/app/tests/e2e/support/search.ts": ("settle-helper",),
            "web/app/tests/unit/support/wait.ts": ("settle-helper",),
        },
        keys=("waitForTimeout", "settle-helper"),
        needles=("waitForTimeout", "settle", "until", "waitFor"),
        find=web_wait_sites,
        owner_text="web/app/tests/e2e/support/search.ts (settled) and "
                   "web/app/tests/unit/support/wait.ts (settle, until); none for waitForTimeout",
        advice="wait for a state, not for time: expect(...).toPass, settled(page, ...) from "
               "e2e/support/search.ts, or settle/until from unit/support/wait.ts",
    ),
)
FAMILY_BY_NAME = {family.name: family for family in FAMILIES}


# ---- The walk: which files are code, each read once -----------------------------------------------


def is_test_file_name(rel: str) -> bool:
    name = rel.rsplit("/", 1)[-1]
    return name.endswith("_tests.rs") or name == "tests.rs"


def files_under(root: Path, top: str, suffix: str) -> list[str]:
    """The files under `root/top` that end in `suffix`, relative to `root/top`, sorted."""
    base = root / top
    found = []
    for directory, subdirs, files in os.walk(base):
        subdirs[:] = sorted(d for d in subdirs if d != "node_modules")
        for name in files:
            if name.endswith(suffix):
                found.append(Path(directory, name).relative_to(base).as_posix())
    return sorted(found)


def module_tree(src_root: Path) -> tuple[dict[str, SourceFile], dict[str, Context], set[str]]:
    """The module trees from the crate roots (`lib.rs`, `main.rs`, `bin/`), as check_program_edges.py
    walks them: the files parsed, every file reached (its context says whether it is test code;
    a file reached twice is test code only if every way to it is) and every `.rs` under
    `src_root`. Only a file with a `mod x;` has children, so only those are parsed here. A `mod x;`
    that cannot be followed raises ValueError."""
    existing = set(files_under(src_root, "", ".rs"))
    sources: dict[str, SourceFile] = {}
    roots = [rel for rel in sorted(existing)
             if rel in ("lib.rs", "main.rs") or re.fullmatch(r"bin/[^/]+\.rs|bin/[^/]+/main\.rs",
                                                              rel)]
    contexts = {rel: Context((), posixpath.dirname(rel), None, False) for rel in roots}
    stack = list(reversed(roots))
    while stack:
        rel = stack.pop()
        ctx = contexts[rel]
        text = (src_root / rel).read_text(encoding="utf-8")
        if not MOD_DECL_RE.search(text):
            continue
        source = sources[rel] = sources.get(rel) or SourceFile(rel, text)
        for decl in source.mods:
            chain = source.inline_chain(decl.at)
            where = f"{RUST_SRC}/{rel}:{source.line(decl.at)}"
            if decl.cfg_attr_path:
                raise ValueError(
                    f"{where}: `mod {decl.name};` takes its path from `cfg_attr`, which this check "
                    "cannot follow: write one `#[cfg(...)] #[path = \"...\"] mod x;` per case"
                )
            child = child_file(ctx, chain, decl, existing)
            if child is None:
                raise ValueError(f"{where}: no file found for `mod {decl.name};`")
            child_rel, child_ctx = child
            child_ctx.test = ctx.test or source.whole_file_test or source.in_test(decl.at)
            seen = contexts.get(child_rel)
            if seen is None:
                contexts[child_rel] = child_ctx
                stack.append(child_rel)
            elif seen.test and not child_ctx.test:
                seen.test = False
                stack.append(child_rel)
    return sources, contexts, existing


def rust_code(root: Path) -> Iterator[tuple[str, str, Callable[[], Text]]]:
    """Every .rs under LOSAT/src that is not test code as a whole: (path from the repository
    root, text, a loader of its parsed Text). A file no crate root reaches is code unless it is
    named `*_tests.rs` or `tests.rs`."""
    src_root = root / RUST_SRC
    if not (src_root / "lib.rs").is_file():
        raise ValueError(f"{src_root}: no lib.rs (is --root the repository root?)")
    sources, contexts, existing = module_tree(src_root)
    for rel in sorted(existing):
        ctx = contexts.get(rel)
        if ctx.test if ctx is not None else is_test_file_name(rel):
            continue
        text = sources[rel].text if rel in sources else (src_root / rel).read_text(encoding="utf-8")

        def load(rel: str = rel, text: str = text) -> Text:
            source = sources.get(rel) or SourceFile(rel, text)
            return Text.rust(f"{RUST_SRC}/{rel}", source)

        yield f"{RUST_SRC}/{rel}", text, load


def web_tests(root: Path) -> Iterator[tuple[str, str, Callable[[], Text]]]:
    for rel in files_under(root, WEB_TESTS, ".ts"):
        path = f"{WEB_TESTS}/{rel}"
        text = (root / path).read_text(encoding="utf-8")

        def load(path: str = path, text: str = text) -> Text:
            masked = mask_ts(text)
            return Text(path, text, masked, match_brackets(masked))

        yield path, text, load


# ---- The count and the list -----------------------------------------------------------------------

Key = tuple[str, str, str]  # (family, file, key)


@dataclass
class Count:
    sites: list[str] = field(default_factory=list)  # `file:line`, in file order

    @property
    def n(self) -> int:
        return len(self.sites)


def count(root: Path, families: Sequence[Family] = FAMILIES) -> dict[Key, Count]:
    """The sites outside the owners and outside test code, per (family, file, key), sorted."""
    counts: dict[Key, Count] = {}
    for language, files in (("rs", rust_code), ("ts", web_tests)):
        mine = [family for family in families if family.language == language]
        if not mine:
            continue
        for rel, text, load in files(root):
            source: Text | None = None
            for family in mine:
                owned = family.owners.get(rel)
                if owned == () or not family.covers(rel):
                    continue
                if not any(needle in text for needle in family.needles):
                    continue
                source = source or load()
                for at, key in sorted(family.find(source)):
                    if (owned and key in owned) or source.in_test(at):
                        continue
                    found = counts.setdefault((family.name, rel, key), Count())
                    found.sites.append(f"{rel}:{source.line(at)}")
    return dict(sorted(counts.items()))


@dataclass
class Row:
    count: int  # allowed now
    frozen: int  # of 2026-12-01; only falls
    case: str  # the pull request that raised the row, and why


@dataclass
class Listed:
    rows: dict[Key, Row]
    policies: dict[str, str]  # family -> policy


def load_listed(path: Path) -> Listed:
    """The rows and the policy lines of the list."""
    rows: dict[Key, Row] = {}
    policies: dict[str, str] = {}
    header_seen = False
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        where = f"{path}:{number}"
        if line.startswith(POLICY_MARK):
            cells = line.split("\t")
            if len(cells) != 3 or cells[0] != POLICY_MARK or cells[2] not in POLICIES:
                raise ValueError(f"{where}: want `{POLICY_MARK}<TAB>family<TAB>"
                                 f"{' or '.join(POLICIES)}`")
            if cells[1] not in FAMILY_BY_NAME:
                raise ValueError(f"{where}: policy for unknown family `{cells[1]}`")
            if cells[1] in policies:
                raise ValueError(f"{where}: a second policy line for {cells[1]}")
            policies[cells[1]] = cells[2]
            continue
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split("\t")
        if not header_seen:
            if tuple(cells) != LIST_HEADER:
                raise ValueError(f"{where}: the first row must be the header "
                                 f"`{'<TAB>'.join(LIST_HEADER)}`")
            header_seen = True
            continue
        if len(cells) == len(LIST_HEADER) - 1:
            cells.append("")  # a row may end after `frozen`
        if (len(cells) != len(LIST_HEADER) or not cells[1].strip()
                or not COUNT_RE.fullmatch(cells[3]) or not FROZEN_RE.fullmatch(cells[4])):
            raise ValueError(f"{where}: want `{'<TAB>'.join(LIST_HEADER)}` with a file, a count "
                             "above 0, a frozen count and an optional free-text case")
        name, rel, key = cells[:3]
        family = FAMILY_BY_NAME.get(name)
        if family is None:
            raise ValueError(f"{where}: unknown family `{name}` (want one of "
                             f"{', '.join(FAMILY_BY_NAME)})")
        if family.keys and key not in family.keys:
            raise ValueError(f"{where}: unknown key `{key}` for {name} (want one of "
                             f"{', '.join(family.keys)})")
        if (name, rel, key) in rows:
            raise ValueError(f"{where}: {name} {rel} {key} is listed twice")
        rows[(name, rel, key)] = Row(int(cells[3]), int(cells[4]), cells[5].strip())
    if not header_seen:
        raise ValueError(f"{path}: no header `{'<TAB>'.join(LIST_HEADER)}`")
    missing = [name for name in FAMILY_BY_NAME if name not in policies]
    if missing:
        raise ValueError(f"{path}: no `{POLICY_MARK}` line for {', '.join(missing)}")
    return Listed(rows, policies)


def print_list(counts: dict[Key, Count], listed: Listed | None) -> None:
    """The rows for the list. A row keeps its `case` and its `frozen` (lowered to the count when
    that is lower); a row that is not listed has `frozen` 0, and so has to name its case. Without
    a list, every `frozen` is the count."""
    print("\t".join(LIST_HEADER))
    for key, found in counts.items():
        if listed is None:
            frozen, case = found.n, ""
        else:
            row = listed.rows.get(key, Row(0, 0, ""))
            frozen, case = min(row.frozen, found.n), row.case
        print("\t".join(key + (str(found.n), str(frozen), case)))


def annotate(path: Path, root: Path, message: str) -> None:
    """A GitHub annotation on the list, so that the change that removes a site sees it."""
    try:
        shown = path.resolve().relative_to(root).as_posix()
    except ValueError:
        shown = path.as_posix()
    text = message.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    print(f"::warning file={shown}::STALE {text}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--sites", type=Path, help=f"default: <root>/LOSAT/tests/{LIST_NAME}")
    parser.add_argument("--list", action="store_true", help="print every count as list rows")
    parser.add_argument("--strict", action="store_true", help="STALE (fewer sites) fails too")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    sites_path = args.sites or root / "LOSAT" / "tests" / LIST_NAME
    try:
        counts = count(root)
        if args.list:
            try:
                listed: Listed | None = load_listed(sites_path)
            except FileNotFoundError:
                listed = None  # no list yet: the first rows
            print_list(counts, listed)
            return 0
        listed = load_listed(sites_path)
    except (OSError, ValueError) as error:
        print(f"owner-site ratchet error: {error}", file=sys.stderr)
        return 2
    name = sites_path.name
    unexpected = stale = 0
    for key, found in counts.items():
        family = FAMILY_BY_NAME[key[0]]
        row = listed.rows.get(key, Row(0, 0, ""))
        instead = (f"go through the owner ({family.owner_text}): {family.advice}" if family.owners
                   else f"no owner: {family.advice}")
        if found.n > row.count:
            why = (f"a new site (above the row): {instead}; or, under policy reasons, raise the "
                   f"row in {name} and name the pull request in column case (with the NCBI "
                   "reference, or why the site cannot go through the owner)")
        elif found.n > row.frozen and listed.policies[key[0]] == "shrink-only":
            why = (f"above the frozen {row.frozen}, and {key[0]} is shrink-only "
                   f"(this family's counts may only fall): {instead}")
        elif found.n > row.frozen and not row.case:
            why = (f"above the frozen {row.frozen} with an empty case: name the pull request in "
                   f"column case of the row in {name} (with the NCBI reference, or why the site "
                   f"cannot go through the owner), or {instead}")
        else:
            continue
        unexpected += 1
        print("UNEXPECTED\t" + "\t".join(key) + f"\tfound={found.n} listed={row.count}\t"
              f"{'; '.join(found.sites)}\t{why}; the new site is one of those listed")
    for key, row in listed.rows.items():
        found = counts.get(key)
        n = found.n if found else 0
        if n < row.count:
            stale += 1
            where = found.sites[0] if found else "-"
            action = f"lower the row to {n}" if n else "remove the row"
            print("STALE\t" + "\t".join(key) + f"\tfound={n} listed={row.count}\t{where}\t"
                  f"fewer sites than listed: {action} in {name} (fewer is welcome); it fails "
                  "only with --strict")
            annotate(sites_path, root, f"{' '.join(key)}: {n} of {row.count} sites left: {action}")
    total = sum(found.n for found in counts.values())
    print(f"owner-site ratchet\trows={len(counts)}\tlisted={len(listed.rows)}\tsites={total}\t"
          f"unexpected={unexpected}\tstale={stale}{' (strict)' if args.strict else ''}")
    return 1 if unexpected or (stale and args.strict) else 0


if __name__ == "__main__":
    raise SystemExit(main())
