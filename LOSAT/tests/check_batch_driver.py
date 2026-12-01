#!/usr/bin/env python3
"""Keep the loops over query batches, and the wraps of a batch's error, from growing in number.

No NCBI counterpart: this checks LOSAT's own source structure, not ported behavior.

NCBI has one loop over the query batches per program application: it prints the prolog, then for
each batch reads it, searches it and prints its reports, then prints the epilog; an exception
anywhere ends the loop at once, so the position in the loop decides what was written, not the kind
of error. NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-304 (`PrintProlog` :253,
the loop :257, `GetNextSeqBatch` :259, `PrintEpilog` :295, `CATCH_ALL` :304; the macro is
c++/src/app/blast/blast_app_util.hpp:167). The other applications have the same shape; blastn adds
the batch-size mixer, c++/src/app/blast/blastn_app.cpp:261-272. LOSAT reads, searches and reports
its query batches in several loops, and each marks the errors that come after the reports of the
earlier batches with `ErrorAfterBatchReports` (`LOSAT/src/blastinput/app.rs`). The one driver that
takes both over is to live in `LOSAT/src/blastinput/batch_run.rs`: nothing else under
`LOSAT/src` may then read the batches, write a program's prolog or wrap a batch's error. This
check freezes the numbers of 2026-12-01, per source file and kind, so that a new loop or a new
wrap fails CI and every step that moves a program onto the driver has to lower its rows; when
every program is on the driver the list is empty.

Kinds counted, per file under `LOSAT/src` (the matching is on code with comments, string
literals and char literals blanked, as in check_program_edges.py, whose masking, `cfg(test)`
reading and module walk this file imports; a `use` item is never a site):

- `wrap`: a construction of `ErrorAfterBatchReports`: a struct literal `ErrorAfterBatchReports {
  ... }` (not the definition, an `impl` header, nor a pattern: a brace body that ends in `..`, or
  that is followed by `=`, `=>`, `|` or a match guard `if`), or a path
  `ErrorAfterBatchReports::name` of any associated function but `title_posts` (a method of an
  existing value); and a mention of a program's helper that makes the wrap (`after_batch_reports`
  of blastn, `batch_failure` of blastp and of tblastn, `search_error_held` of blastx) other than
  its `fn` line. A mention as a type (`downcast_ref::<ErrorAfterBatchReports>()`, a signature) is
  not a construction. A rename (`ErrorAfterBatchReports as Other`, `type Other =
  ErrorAfterBatchReports;`) stops the check (exit 2): the names above are how it counts.
- `reader`: a mention of an entry point that reads the batches, other than its `fn` line:
  `read_query_batches`, `QueryBatches::`, `BatchCount::next_batch`, `read_batches` (blastx's
  `QueryStream::read_batches` and the reader's own), `read_source_batches`, `QueryBatchReader`
  (the type of the reader that blastx and rpstblastn pass to their loop), and a call
  `.batches(n)` of the planner `QueryInput::batches` (an argument that does not start with `&`:
  `batches(&spans)` splits a database's, a search's or one RPS volume's results, and the loops
  over what it returns are counted as loops).
- `prolog`: a mention of a program's prolog writer: `write_pairwise_prologs`,
  `write_first_batch_prologs`, `write_format_prolog`, `write_tabular_prolog`,
  `write_tabular_prolog_warning`, `write_exception_prolog`, `write_mapped_empty_prologs`, other
  than a `fn` line; and `report::write_prolog` under `algorithm/blastx` (blastx's writer; the
  same name in `report/` and `blast_formatter/` formats one prolog and is what the programs call).
- `loop`: a mention of `next_ranged_batch` (other than its `fn` line) or of `run_query_batches`
  (blastx's and rpstblastn's loop and its callers; the `fn` line is one too, it is the loop), and
  every `for .. in` (the pattern may hold braces), `while let .. = ..`, `.for_each`,
  `.try_for_each` and `.collect::<Result<..>>()` (a loop that ends at the first error) whose
  iterated expression names `batches` (`query_batches`, `batches.starts`, `call.batches`,
  `batches.iter()`, ...; for the iterator methods the whole chain before the call). A loop is
  counted by what it iterates, not by whose variable it is: the producers above are `reader`
  sites, and what they produce is named `..batches` in this code. A loop that iterates something
  else under such a name (a database's volumes or chunks, the spans of an RPS search) is reviewed
  and listed with its reason in `LOSAT/tests/batch_driver_exempt.tsv`
  (`file<TAB>iterated expression<TAB>count<TAB>reason`, the expression with its spaces
  collapsed); a loop that is not listed is a `loop` site.

Not counted, by file: the reader's own module (`blastinput/query_batch.rs` and
`blastinput/seq_range.rs`, kinds `reader` and `loop`: the module that defines the reader, which
the driver calls) and `blastinput/batch_run.rs` (the driver, every kind). Test code is left out
too: a site is test code when it is inside an item, statement or field under a `cfg` that
requires `test`, inside a `#[test]` fn, or in a file reached through a `#[cfg(test)] mod x;` (so
every `*_tests.rs` sibling, transitively), as check_program_edges.py reads it; a file `*_tests.rs`
or `tests.rs` that the module tree from `lib.rs` does not reach is test code too.

The matching is simple on purpose and over- or under-counts at the margins (a macro that builds a
name is not seen); the number only has to move when someone adds a loop or a wrap, and fall when
one goes.

`LOSAT/tests/batch_driver_sites.tsv` lists the numbers
(`file<TAB>kind<TAB>count<TAB>frozen<TAB>case`: the file under `LOSAT/src`, the count allowed now
(above 0), the count of 2026-12-01 and, optional, free text). `frozen` is the number the ratchet
started from and only falls. Until the v0.2.0 cut (2026-12-04 18:00 JST) other changes still fix
v0.2.0 defects in their own program: such a change may add a site by raising the `count` of its
row (or adding a row with `frozen` 0) and naming its pull request in `case`. After the cut, move
the code onto the one batch driver instead. The check holds no date: it compares counts, and a
reviewer reads `case`. The ratchet reports, one tab-separated line each, with every site of the
row (a new site may be any of them: site N+1 in file order is not necessarily the new one):
- UNEXPECTED (exit 1): a count above `count` (or a file and kind not listed), or above `frozen`
  with an empty `case`: a new loop or wrap. Raise the row and name the pull request in `case`
  (until the cut above), or move the code onto the driver;
- STALE: a count below `count`, or a listed exemption that is gone. It is printed, with a GitHub
  `::warning file=LOSAT/tests/batch_driver_sites.tsv::` annotation that names the row and the count
  to lower it to, and does not fail, so that a change elsewhere that removes a site is never red
  because of this list: that change lowers its row. `--strict` fails on STALE too (exit 1).

Not seen: a file brought in by `include!`; a `mod x;` whose file cannot be found, or one with
`#[cfg_attr(..., path = "...")]`, stops the check (exit 2) instead of being skipped.

Usage: python3 LOSAT/tests/check_batch_driver.py --root .
       python3 LOSAT/tests/check_batch_driver.py --root . --strict
       python3 LOSAT/tests/check_batch_driver.py --root . --list
       (`--list` prints the header line and every count as list rows; a row keeps its `case` and
       its `frozen` (lowered to the count when that is lower), a row that is not yet listed gets
       `frozen` 0, and with no list file every `frozen` is the count. Keep the `#` lines at the
       top of the list and put the `--list` output below them. `--sites FILE` reads another list.
       A list that exists and is malformed exits 2.)
Exit status: 0 clean (STALE is printed), 1 UNEXPECTED, or STALE with `--strict`, 2 a source file
or a list could not be read or is malformed, a `mod x;` cannot be followed, or
`ErrorAfterBatchReports` is renamed (`as`, or `type X = ..`).
"""

from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

# A sibling checker: one masking, one `cfg(test)` reader, one module walk.
from check_program_edges import (  # noqa: E402
    SourceFile,
    walk_modules,
)

SRC_DIR = ("LOSAT", "src")
LIST_NAME = "batch_driver_sites.tsv"
LIST_HEADER = ("file", "kind", "count", "frozen", "case")
EXEMPT_NAME = "batch_driver_exempt.tsv"
EXEMPT_HEADER = ("file", "iterated", "count", "reason")
KINDS = ("wrap", "reader", "prolog", "loop")
# Under LOSAT/src: the files the driver and the reader's defining module own, with the kinds that
# are not counted in them.
OWN_FILES = {
    "blastinput/batch_run.rs": frozenset(KINDS),
    "blastinput/query_batch.rs": frozenset({"reader", "loop"}),
    "blastinput/seq_range.rs": frozenset({"reader", "loop"}),
}
BLASTX_DIR = "algorithm/blastx/"

WRAP_LITERAL_RE = re.compile(r"\bErrorAfterBatchReports\s*\{")
WRAP_PATH_RE = re.compile(r"\bErrorAfterBatchReports\s*::\s*([A-Za-z_][A-Za-z0-9_]*)")
WRAP_ALIAS_RE = re.compile(r"\bErrorAfterBatchReports\s+as\b")
WRAP_TYPE_ALIAS_RE = re.compile(
    r"\btype\s+\w+\s*=\s*(?:[A-Za-z_]\w*\s*::\s*)*ErrorAfterBatchReports\s*;"
)
WRAP_NOT_CONSTRUCTORS = frozenset({"title_posts"})
HEAD_BEFORE_LITERAL_RE = re.compile(r"\b(?:struct|impl|for)\s+(?:[A-Za-z_][A-Za-z0-9_:]*::)?$")
PATTERN_AFTER_RE = re.compile(r"[\s)]*(?:=>|=(?!=)|\||if\b)")
REST_PATTERN_RE = re.compile(r"\.\.\s*,?\s*$")
WRAP_HELPER_RE = re.compile(r"\b(?:after_batch_reports|batch_failure|search_error_held)\b")

PROLOG_NAMES = (
    "write_pairwise_prologs",
    "write_first_batch_prologs",
    "write_format_prolog",
    "write_tabular_prolog",
    "write_tabular_prolog_warning",
    "write_exception_prolog",
    "write_mapped_empty_prologs",
)
PROLOG_RE = re.compile(r"\b(?:" + "|".join(PROLOG_NAMES) + r")\b")
BLASTX_PROLOG_RE = re.compile(r"\breport\s*::\s*write_prolog\b")
READER_RE = re.compile(
    r"\bread_query_batches\b|\bQueryBatches\s*::|\bBatchCount\s*::\s*next_batch\b"
    r"|\bread_batches\b|\bread_source_batches\b|\bQueryBatchReader\b"
)
PLANNER_RE = re.compile(r"\.\s*batches\s*\(\s*[^&\s)]")
FN_BEFORE_RE = re.compile(r"\bfn\s+$")
USE_RE = re.compile(r"(?<![A-Za-z0-9_])use\s[^;]*;")
LOOP_NAME_RE = re.compile(r"\bnext_ranged_batch\b")
LOOP_FN_RE = re.compile(r"\brun_query_batches\b")  # its `fn` line is the loop: counted
FOR_RE = re.compile(r"\bfor\b")
WHILE_LET_RE = re.compile(r"\bwhile\s+let\b")
FOR_EACH_RE = re.compile(r"\.\s*(?:try_)?for_each\s*\(")
COLLECT_RESULT_RE = re.compile(r"\.\s*collect\s*::\s*<\s*(?:[A-Za-z_]\w*\s*::\s*)*Result\b")
CHAIN_CHARS = frozenset("_.:?!&*<>'")
ARROWS = ("=>", "->")
WORD_RE = re.compile(r"[A-Za-z0-9_]")
LOOP_SOURCE_RE = re.compile(r"\b\w*batches\w*\b")


@dataclass
class Site:
    where: str  # `LOSAT/src/...:line`
    text: str  # what matched
    expr: str = ""  # a loop: the iterated expression, spaces collapsed


@dataclass
class Row:
    count: int  # allowed now
    frozen: int  # of 2026-12-01
    case: str  # the pull request that raised the row


@dataclass
class Count:
    sites: list[Site] = field(default_factory=list)

    @property
    def n(self) -> int:
        return len(self.sites)


def is_test_file_name(rel: str) -> bool:
    name = rel.rsplit("/", 1)[-1]
    return name.endswith("_tests.rs") or name == "tests.rs"


def read_sources(root: Path) -> tuple[dict[str, SourceFile], set[str]]:
    """Every source file under LOSAT/src, and the ones that are test code as a whole."""
    src_root = root.joinpath(*SRC_DIR)
    if not (src_root / "lib.rs").is_file():
        raise ValueError(f"{src_root}: no lib.rs (is --root the repository root?)")
    sources, contexts, existing = walk_modules(src_root)
    test_files = {rel for rel, ctx in contexts.items() if ctx.test}
    for rel in sorted(existing - set(contexts)):  # not in the tree: read it, as code by its name
        sources[rel] = SourceFile(rel, src_root.joinpath(rel).read_text(encoding="utf-8"))
        if is_test_file_name(rel):
            test_files.add(rel)
    return sources, test_files


def brace_body(masked: str, open_: int) -> tuple[str, int] | None:
    """The text between the brace at `open_` and its match, and the index after the match."""
    depth = 0
    for i in range(open_, len(masked)):
        c = masked[i]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return masked[open_ + 1 : i], i + 1
    return None


def use_spans(masked: str) -> list[tuple[int, int]]:
    return [(m.start(), m.end()) for m in USE_RE.finditer(masked)]


def in_spans(spans: list[tuple[int, int]], at: int) -> bool:
    return any(start <= at < end for start, end in spans)


def wrap_matches(masked: str, uses: list[tuple[int, int]]) -> list[tuple[int, str]]:
    found: list[tuple[int, str]] = []
    for m in WRAP_LITERAL_RE.finditer(masked):
        before = masked[max(0, m.start() - 80) : m.start()]
        if HEAD_BEFORE_LITERAL_RE.search(before):
            continue  # the definition, an impl header
        body = brace_body(masked, m.end() - 1)
        if body is None:
            continue
        text, after = body
        if REST_PATTERN_RE.search(text) or PATTERN_AFTER_RE.match(masked, after):
            continue  # a pattern
        found.append((m.start(), "ErrorAfterBatchReports { .. }"))
    for m in WRAP_PATH_RE.finditer(masked):
        if m.group(1) not in WRAP_NOT_CONSTRUCTORS and not in_spans(uses, m.start()):
            found.append((m.start(), f"ErrorAfterBatchReports::{m.group(1)}"))
    found.extend(named_matches(masked, WRAP_HELPER_RE, uses, skip_fn=True))
    return found


def named_matches(
    masked: str, regex: re.Pattern[str], uses: list[tuple[int, int]], skip_fn: bool
) -> list[tuple[int, str]]:
    found = []
    for m in regex.finditer(masked):
        if in_spans(uses, m.start()):
            continue
        if skip_fn and FN_BEFORE_RE.search(masked, max(0, m.start() - 12), m.start()):
            continue
        found.append((m.start(), re.sub(r"\s+", "", m.group())))
    return found


def reader_matches(masked: str, uses: list[tuple[int, int]]) -> list[tuple[int, str]]:
    found = named_matches(masked, READER_RE, uses, skip_fn=True)
    for m in PLANNER_RE.finditer(masked):
        found.append((m.start(), ".batches(n)"))
    return found


def prolog_matches(rel: str, masked: str, uses: list[tuple[int, int]]) -> list[tuple[int, str]]:
    found = named_matches(masked, PROLOG_RE, uses, skip_fn=True)
    if rel.startswith(BLASTX_DIR):
        found.extend(named_matches(masked, BLASTX_PROLOG_RE, uses, skip_fn=False))
    return found


def for_header(source: SourceFile, end: int) -> tuple[int, int] | None:
    """The iterated expression of the `for` whose keyword ends at `end`: its first and last offset,
    or None when this `for` is not a loop (`for<'a>`, an `impl .. for Type`). The pattern may hold
    brackets and braces (`for Batch { input } in batches {`)."""
    masked, pairs = source.masked, source.pairs
    n = len(masked)
    i = end
    while i < n and masked[i].isspace():
        i += 1
    if i >= n or masked[i] == "<":
        return None
    in_at = None
    while i < n:
        c = masked[i]
        if c in "([":
            close = pairs.get(i)
            if close is None:
                return None
            i = close + 1
            continue
        if c == "{":
            close = pairs.get(i)
            if in_at is not None:
                return in_at, i  # the loop's body
            if close is None:
                return None
            i = close + 1  # a struct pattern: `in` follows it
            j = i
            while j < n and masked[j].isspace():
                j += 1
            if not (masked.startswith("in", j) and not WORD_RE.match(masked, j + 2)):
                return None  # an `impl .. for Type { .. }`
            continue
        if c in ";}":
            return None
        if (
            in_at is None
            and masked.startswith("in", i)
            and not (i > 0 and WORD_RE.match(masked, i - 1))
            and not WORD_RE.match(masked, i + 2)
        ):
            in_at = i + 2
            i += 2
            continue
        i += 1
    return None


def while_let_header(source: SourceFile, end: int) -> tuple[int, int] | None:
    """The scrutinee of the `while let` whose keywords end at `end`: its first and last offset."""
    masked, pairs = source.masked, source.pairs
    eq = None
    i = end
    while i < len(masked):
        c = masked[i]
        if c in "([{":
            close = pairs.get(i)
            if close is None:
                return None
            if c == "{" and eq is not None:
                return eq, i  # the loop's body
            i = close + 1
            continue
        if c in ";}":
            return None
        if eq is None and c == "=" and masked[i + 1 : i + 2] not in ("=", ">") \
                and masked[i - 1] not in "<>!=":
            eq = i + 1
        i += 1
    return None


def chain_start(source: SourceFile, at: int) -> int:
    """The start of the method chain that ends before the `.` at `at`: groups in brackets and
    closures are skipped as a whole, and the chain ends at `;`, `,`, `=`, `|` or an open bracket."""
    masked = source.masked
    opens = {close: open_ for open_, close in source.pairs.items()}
    i = at
    while i > 0:
        c = masked[i - 1]
        if c in ")]}":
            open_ = opens.get(i - 1)
            if open_ is None:
                break
            i = open_
        elif c.isalnum() or c.isspace() or (c in CHAIN_CHARS and masked[i - 2 : i] not in ARROWS):
            i -= 1
        else:
            break
    return i


def loop_matches(source: SourceFile, uses: list[tuple[int, int]]) -> list[tuple[int, str, str]]:
    """(offset, text, iterated expression) per loop."""
    masked = source.masked
    found = [(at, text, "") for at, text in named_matches(masked, LOOP_NAME_RE, uses, skip_fn=True)]
    found += [(at, text, "") for at, text in named_matches(masked, LOOP_FN_RE, uses, skip_fn=False)]
    iterated = []  # (offset, text, expression)
    for m in FOR_RE.finditer(masked):
        span = for_header(source, m.end())
        if span is not None:
            expr = collapse(masked[span[0] : span[1]])
            iterated.append((m.start(), "for .. in " + expr[:60], expr))
    for m in WHILE_LET_RE.finditer(masked):
        span = while_let_header(source, m.end())
        if span is not None:
            expr = collapse(masked[span[0] : span[1]])
            iterated.append((m.start(), "while let .. = " + expr[:60], expr))
    for regex, what in ((FOR_EACH_RE, "for_each over "), (COLLECT_RESULT_RE, "collect over ")):
        for m in regex.finditer(masked):
            expr = collapse(masked[chain_start(source, m.start()) : m.start()])
            iterated.append((m.start(), what + expr[-60:], expr))
    return found + [site for site in iterated if LOOP_SOURCE_RE.search(site[2])]


def collapse(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def exempt_rest(
    sites: list[tuple[int, str, str]], exempt: dict[tuple[str, str], tuple[int, str]], rel: str,
    used: dict[tuple[str, str], int],
) -> list[tuple[int, str, str]]:
    """The loops that are not listed in the exemptions (the first `count` of an expression are)."""
    rest = []
    for site in sorted(sites):
        key = (rel, site[2])
        if site[2] and key in exempt and used.get(key, 0) < exempt[key][0]:
            used[key] = used.get(key, 0) + 1
            continue
        rest.append(site)
    return rest


def count(
    root: Path, exempt: dict[tuple[str, str], tuple[int, str]] | None = None
) -> tuple[dict[tuple[str, str], Count], dict[tuple[str, str], int]]:
    """The sites outside test code, per (file under LOSAT/src, kind), and how many loops each
    exemption (file, iterated expression) took."""
    exempt = exempt or {}
    sources, test_files = read_sources(root)
    prefix = "/".join(SRC_DIR) + "/"
    counts: dict[tuple[str, str], Count] = {}
    used: dict[tuple[str, str], int] = {}
    for rel in sorted(sources):
        if rel in test_files:
            continue
        source = sources[rel]
        masked = source.masked
        for alias in (*WRAP_ALIAS_RE.finditer(masked), *WRAP_TYPE_ALIAS_RE.finditer(masked)):
            if not source.in_test(alias.start()):
                raise ValueError(
                    f"{prefix}{rel}:{source.line(alias.start())}: `ErrorAfterBatchReports` is "
                    "renamed (`as ..` or `type X = ..`), which this check cannot count: "
                    "use its name"
                )
        uses = use_spans(masked)
        loops = [site for site in loop_matches(source, uses) if not source.in_test(site[0])]
        if rel in OWN_FILES and "loop" in OWN_FILES[rel]:
            loops = []
        else:
            loops = exempt_rest(loops, exempt, rel, used)
        by_kind = {
            "wrap": [(at, text, "") for at, text in wrap_matches(masked, uses)],
            "reader": [(at, text, "") for at, text in reader_matches(masked, uses)],
            "prolog": [(at, text, "") for at, text in prolog_matches(rel, masked, uses)],
            "loop": loops,
        }
        for kind, matches in by_kind.items():
            if kind in OWN_FILES.get(rel, ()):
                continue
            sites = [
                Site(f"{prefix}{rel}:{source.line(at)}", text, expr)
                for at, text, expr in sorted(matches)
                if not source.in_test(at)
            ]
            if sites:
                counts[(rel, kind)] = Count(sites)
    ordered = dict(sorted(counts.items(), key=lambda item: (item[0][0], KINDS.index(item[0][1]))))
    return ordered, used


def read_rows(path: Path, header: tuple[str, ...]) -> list[tuple[int, list[str]]]:
    rows: list[tuple[int, list[str]]] = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        rows.append((number, line.split("\t")))
    if not rows or tuple(rows[0][1]) != header:
        raise ValueError(f"{path}: the first row must be the header `{'<TAB>'.join(header)}`")
    return rows[1:]


def load_listed(path: Path) -> dict[tuple[str, str], Row]:
    """The rows of the list: (file, kind) -> Row."""
    listed: dict[tuple[str, str], Row] = {}
    for number, cells in read_rows(path, LIST_HEADER):
        if len(cells) == len(LIST_HEADER) - 1:
            cells.append("")  # a row may end after `frozen`
        if (
            len(cells) != len(LIST_HEADER)
            or not cells[0].endswith(".rs")
            or cells[1] not in KINDS
            or not re.fullmatch(r"[1-9][0-9]*", cells[2])
            or not re.fullmatch(r"(?:0|[1-9][0-9]*)", cells[3])
        ):
            raise ValueError(
                f"{path}:{number}: want `file<TAB>kind<TAB>count<TAB>frozen<TAB>case` with the "
                f"file under LOSAT/src, kind {' or '.join(KINDS)}, a count above 0, a frozen "
                "count and a free-text case"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{path}:{number}: {cells[0]} {cells[1]} is listed twice")
        listed[key] = Row(int(cells[2]), int(cells[3]), cells[4].strip())
    return listed


def load_exempt(path: Path) -> dict[tuple[str, str], tuple[int, str]]:
    """The reviewed loops that iterate something that is not a query batch:
    (file, iterated expression) -> (count, reason)."""
    exempt: dict[tuple[str, str], tuple[int, str]] = {}
    for number, cells in read_rows(path, EXEMPT_HEADER):
        if (
            len(cells) != 4
            or not cells[0].endswith(".rs")
            or not cells[1].strip()
            or cells[1] != re.sub(r"\s+", " ", cells[1]).strip()
            or not re.fullmatch(r"[1-9][0-9]*", cells[2])
            or not cells[3].strip()
        ):
            raise ValueError(
                f"{path}:{number}: want `file<TAB>iterated expression<TAB>count<TAB>reason` with "
                "the file under LOSAT/src, the expression with single spaces, a count above 0 "
                "and a reason"
            )
        key = (cells[0], cells[1])
        if key in exempt:
            raise ValueError(f"{path}:{number}: {cells[0]} `{cells[1]}` is listed twice")
        exempt[key] = (int(cells[2]), cells[3])
    return exempt


def print_list(
    counts: dict[tuple[str, str], Count], listed: dict[tuple[str, str], Row] | None
) -> None:
    """The rows for the list. A row keeps its `case` and its `frozen` (lowered to the count when
    that is lower); a row that is not listed has `frozen` 0, and so has to name its case. Without
    a list, every `frozen` is the count."""
    print("\t".join(LIST_HEADER))
    for (rel, kind), found in counts.items():
        if listed is None:
            frozen, case = found.n, ""
        else:
            row = listed.get((rel, kind), Row(0, 0, ""))
            frozen, case = min(row.frozen, found.n), row.case
        print(f"{rel}\t{kind}\t{found.n}\t{frozen}\t{case}")


def annotate(path: Path, root: Path, message: str) -> None:
    """A GitHub annotation on the list, so that the change that removes a site sees it."""
    try:
        shown = path.resolve().relative_to(root).as_posix()
    except ValueError:
        shown = path.as_posix()
    text = message.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    print(f"::warning file={shown}::STALE {text}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--sites", type=Path, help=f"default: <root>/LOSAT/tests/{LIST_NAME}")
    parser.add_argument("--exempt", type=Path, help=f"default: <root>/LOSAT/tests/{EXEMPT_NAME}")
    parser.add_argument("--list", action="store_true", help="print every count as list rows")
    parser.add_argument("--strict", action="store_true", help="STALE (fewer sites) fails too")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    sites_path = args.sites or root / "LOSAT" / "tests" / LIST_NAME
    exempt_path = args.exempt or root / "LOSAT" / "tests" / EXEMPT_NAME
    try:
        exempt = load_exempt(exempt_path)
        counts, used = count(root, exempt)
        if args.list:
            try:
                listed = load_listed(sites_path)
            except FileNotFoundError:
                listed = None  # no list yet: the first rows
            print_list(counts, listed)
            return 0
        listed = load_listed(sites_path)
    except (OSError, ValueError) as error:
        print(f"batch-driver ratchet error: {error}", file=sys.stderr)
        return 2
    unexpected = stale = 0
    rule = (
        "until the v0.2.0 cut (2026-12-04 18:00 JST) a pull request that adds a site may raise "
        f"its row in {sites_path.name} and name itself in column case; after it, move the code "
        "onto the one batch driver (LOSAT/src/blastinput/batch_run.rs, once it exists)"
    )
    for (rel, kind), found in counts.items():
        row = listed.get((rel, kind), Row(0, 0, ""))
        if found.n > row.count:
            why = f"a new {describe(kind)} (above the row): {rule}"
        elif found.n > row.frozen and not row.case:
            why = (f"a site above the frozen {row.frozen} with an empty case: name the pull "
                   f"request in column case ({rule})")
        else:
            continue
        unexpected += 1
        every = "; ".join(f"{site.where} {site.text}" for site in found.sites)
        print(f"UNEXPECTED\t{rel}\t{kind}\tfound={found.n} listed={row.count}\t{every}\t"
              f"{why}; the new site is one of those listed")
    for (rel, kind), row in sorted(listed.items()):
        found = counts.get((rel, kind))
        n = found.n if found else 0
        if n < row.count:
            stale += 1
            where = found.sites[0].where if found else "-"
            action = f"lower the row to {n}" if n else "remove the row"
            print(f"STALE\t{rel}\t{kind}\tfound={n} listed={row.count}\t{where}\t-\t"
                  f"fewer sites than listed: {action} in {sites_path.name} (fewer is welcome)")
            annotate(sites_path, root, f"{rel} {kind}: {n} of {row.count} sites left: {action}")
    for (rel, expr), (frozen, _reason) in sorted(exempt.items()):
        n = used.get((rel, expr), 0)
        if n < frozen:
            stale += 1
            action = f"lower the row to {n}" if n else "remove the row"
            print(f"STALE\t{rel}\texempt\tfound={n} listed={frozen}\t-\t{expr}\t"
                  f"fewer loops than listed: {action} in {exempt_path.name} (fewer is welcome)")
            annotate(exempt_path, root, f"{rel} `{expr}`: {n} of {frozen} loops left: {action}")
    total = sum(found.n for found in counts.values())
    print(f"batch-driver ratchet\trows={len(counts)}\tlisted={len(listed)}\tsites={total}\t"
          f"exempt={sum(used.values())}\tunexpected={unexpected}\tstale={stale}")
    return 0 if not unexpected and not (stale and args.strict) else 1


def describe(kind: str) -> str:
    return {
        "wrap": "construction of ErrorAfterBatchReports",
        "reader": "call of the query-batch reader",
        "prolog": "call of a program's prolog writer",
        "loop": "loop over the query batches",
    }[kind]


if __name__ == "__main__":
    raise SystemExit(main())
