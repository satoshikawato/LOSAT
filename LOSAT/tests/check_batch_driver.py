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
takes both over lives in `LOSAT/src/blastinput/batch_run.rs` once it exists: nothing else under
`LOSAT/src` may then read the batches, write a program's prolog or wrap a batch's error. This
check freezes the numbers of today, per source file and kind, so that a new loop or a new wrap
fails CI and every step that moves a program onto the driver has to lower its rows; when every
program is on the driver the list is empty.

Kinds counted, per file under `LOSAT/src` (the matching is on code with comments, string
literals and char literals blanked, as in check_program_edges.py, whose masking, `cfg(test)`
reading and module walk this file imports; a `use` item is never a site):

- `wrap`: a construction of `ErrorAfterBatchReports`: a struct literal `ErrorAfterBatchReports {
  ... }` (not the definition, an `impl` header, nor a pattern: a brace body that ends in `..`, or
  that is followed by `=`, `=>`, `|` or a match guard `if`), or a path `ErrorAfterBatchReports::name`
  of any associated function but `title_posts` (a method of an existing value); and a mention of
  a program's helper that makes the wrap (`after_batch_reports` of blastn, `batch_failure` of
  blastp and of tblastn, `search_error_held` of blastx) other than its `fn` line. A mention as a
  type (`downcast_ref::<ErrorAfterBatchReports>()`, a signature) is not a construction. A rename
  `ErrorAfterBatchReports as Other` stops the check (exit 2): the names above are how it counts.
- `reader`: a mention of an entry point that reads the batches, other than its `fn` line:
  `read_query_batches`, `QueryBatches::`, `BatchCount::next_batch`, `read_batches` (blastx's
  `QueryStream::read_batches` and the reader's own), `read_source_batches`, `QueryBatchReader`
  (the type of the reader that blastx and rpstblastn pass to their loop), and a call
  `.batches(n)` of the planner `QueryInput::batches` (an argument that does not start with `&`:
  the other `batches(&spans)` split a database's or a search's spans).
- `prolog`: a mention of a program's prolog writer: `write_pairwise_prologs`,
  `write_first_batch_prologs`, `write_format_prolog`, `write_tabular_prolog`,
  `write_tabular_prolog_warning`, `write_exception_prolog`, `write_mapped_empty_prologs`, other
  than a `fn` line; and `report::write_prolog` under `algorithm/blastx` (blastx's writer; the
  same name in `report/` and `blast_formatter/` formats one prolog and is what the programs call).
- `loop`: a mention of `next_ranged_batch` (other than its `fn` line) or of `run_query_batches`
  (blastx's and rpstblastn's loop and its callers; the `fn` line is one too, it is the loop), and
  every `for .. in` (the pattern may hold braces) and `.for_each` / `.try_for_each` whose
  iterated expression names `batches` (`query_batches`, `batches.starts`, `call.batches`,
  `batches.iter()`, ...). A loop is counted by what it iterates, not by whose variable it is: the
  producers above are `reader` sites, and what they produce is named `..batches` in this code. A
  loop that iterates something else under such a name (a database's volumes or chunks, the spans
  of an RPS search) is reviewed and listed with its reason in
  `LOSAT/tests/batch_driver_exempt.tsv` (`file<TAB>iterated expression<TAB>count<TAB>reason`, the
  expression with its spaces collapsed); a loop that is not listed is a `loop` site.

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

`LOSAT/tests/batch_driver_sites.tsv` lists the frozen numbers (`file<TAB>kind<TAB>count<TAB>case`,
the file under `LOSAT/src`, a count above 0). Until the v0.2.0 cut other lines still fix v0.2.0
defects in their own program and may add a site (ESR DECISIONS 9, parent addition 2026-12-01): such
a change raises its row's count (or adds a row) and names in `case`, free text, the pull request
and/or the F1 case (a step of DESIGN_F1) the added count belongs to; `case` is empty for the rows
frozen on 2026-12-01. Nothing is enforced by date: the check compares counts, and the reviewer
reads `case`. After the cut the counts only fall again. The ratchet reports, one tab-separated
line each, with every site of the row (a new site may be any of them: site N+1 in file order is not necessarily the new
one):
- UNEXPECTED (exit 1): a count above the list (or a file and kind not listed): a new loop or wrap.
  Raise the row and name the case, or move the code onto the driver;
- STALE: a count below the list, or a listed exemption that is gone. It is printed and does not
  fail, so that another line's change that removes a site is never red because of this list. Line
  RG-F runs `--strict`, which fails on STALE (exit 1), and lowers the lists in each driver step
  (Owner-delegated 2026-12-01, DECISIONS F44-5).

Not seen: a file brought in by `include!`; a `mod x;` whose file cannot be found, or one with
`#[cfg_attr(..., path = "...")]`, stops the check (exit 2) instead of being skipped.

Usage: python3 LOSAT/tests/check_batch_driver.py --root .
       python3 LOSAT/tests/check_batch_driver.py --root . --strict
       python3 LOSAT/tests/check_batch_driver.py --root . --list
       (`--list` prints the header line and every count as list rows: keep the `#` lines at the
       top of the list and put the `--list` output below them. `--sites FILE` reads another list.)
Exit status: 0 clean (STALE is printed), 1 UNEXPECTED, or STALE with `--strict`, 2 a source file
or a list could not be read or is malformed, a `mod x;` cannot be followed, or
`ErrorAfterBatchReports` is renamed with `as`.
"""

from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

from check_program_edges import (  # noqa: E402  (a sibling checker: one masking, one cfg(test) reader, one module walk)
    SourceFile,
    walk_modules,
)

SRC_DIR = ("LOSAT", "src")
LIST_NAME = "batch_driver_sites.tsv"
LIST_HEADER = ("file", "kind", "count", "case")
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
FOR_EACH_RE = re.compile(r"\.\s*(?:try_)?for_each\s*\(")
WORD_RE = re.compile(r"[A-Za-z0-9_]")
LOOP_SOURCE_RE = re.compile(r"\b\w*batches\w*\b")


@dataclass
class Site:
    where: str  # `LOSAT/src/...:line`
    text: str  # what matched
    expr: str = ""  # a loop: the iterated expression, spaces collapsed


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


def loop_matches(source: SourceFile, uses: list[tuple[int, int]]) -> list[tuple[int, str, str]]:
    """(offset, text, iterated expression) per loop."""
    masked = source.masked
    found = [(at, text, "") for at, text in named_matches(masked, LOOP_NAME_RE, uses, skip_fn=True)]
    found += [(at, text, "") for at, text in named_matches(masked, LOOP_FN_RE, uses, skip_fn=False)]
    for m in FOR_RE.finditer(masked):
        span = for_header(source, m.end())
        if span is None:
            continue
        expr = re.sub(r"\s+", " ", masked[span[0] : span[1]]).strip()
        if LOOP_SOURCE_RE.search(expr):
            found.append((m.start(), "for .. in " + expr[:60], expr))
    for m in FOR_EACH_RE.finditer(masked):
        start = max(0, m.start() - 400)
        for c in ";{}":
            start = max(start, masked.rfind(c, start, m.start()) + 1)
        receiver = re.sub(r"\s+", " ", masked[start : m.start()]).strip()
        if LOOP_SOURCE_RE.search(receiver):
            found.append((m.start(), "for_each over " + receiver[-60:], receiver))
    return found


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
        alias = WRAP_ALIAS_RE.search(masked)
        if alias and not source.in_test(alias.start()):
            raise ValueError(
                f"{prefix}{rel}:{source.line(alias.start())}: `ErrorAfterBatchReports as ..` "
                "renames the type, which this check cannot count: use its name"
            )
        uses = use_spans(masked)
        loops = loop_matches(source, uses)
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


def load_listed(path: Path) -> dict[tuple[str, str], tuple[int, str]]:
    """The rows of the list: (file, kind) -> (count, case)."""
    listed: dict[tuple[str, str], tuple[int, str]] = {}
    for number, cells in read_rows(path, LIST_HEADER):
        if len(cells) == 3:
            cells.append("")  # a row may end after the count
        if (
            len(cells) != 4
            or not cells[0].endswith(".rs")
            or cells[1] not in KINDS
            or not re.fullmatch(r"[1-9][0-9]*", cells[2])
        ):
            raise ValueError(
                f"{path}:{number}: want `file<TAB>kind<TAB>count<TAB>case` with the file under "
                f"LOSAT/src, kind {' or '.join(KINDS)}, a count above 0 and a free-text case"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{path}:{number}: {cells[0]} {cells[1]} is listed twice")
        listed[key] = (int(cells[2]), cells[3].strip())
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
    counts: dict[tuple[str, str], Count], cases: dict[tuple[str, str], tuple[int, str]]
) -> None:
    """The rows for the list; a row keeps the `case` it has in the current list."""
    print("\t".join(LIST_HEADER))
    for (rel, kind), found in counts.items():
        print(f"{rel}\t{kind}\t{found.n}\t{cases.get((rel, kind), (0, ''))[1]}")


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
                cases = load_listed(sites_path)
            except (OSError, ValueError):
                cases = {}  # no list yet, or a broken one: the rows are written without cases
            print_list(counts, cases)
            return 0
        listed = load_listed(sites_path)
    except (OSError, ValueError) as error:
        print(f"batch-driver ratchet error: {error}", file=sys.stderr)
        return 2
    unexpected = stale = 0
    for (rel, kind), found in counts.items():
        frozen = listed.get((rel, kind), (0, ""))[0]
        if found.n > frozen:
            unexpected += 1
            every = "; ".join(f"{site.where} {site.text}" for site in found.sites)
            print(f"UNEXPECTED\t{rel}\t{kind}\tfound={found.n} listed={frozen}\t{every}\t"
                  f"a new {describe(kind)}: raise the row and name the case, or move the code "
                  f"onto the driver (LOSAT/src/blastinput/batch_run.rs) ({sites_path.name}, "
                  f"column case); the new site is one of those listed")
    for (rel, kind), (frozen, _case) in sorted(listed.items()):
        found = counts.get((rel, kind))
        n = found.n if found else 0
        if n < frozen:
            stale += 1
            where = found.sites[0].where if found else "-"
            action = "lower the row" if n else "remove the row"
            print(f"STALE\t{rel}\t{kind}\tfound={n} listed={frozen}\t{where}\t-\t"
                  f"fewer sites than listed: {action} in {sites_path.name} (fewer is welcome)")
    for (rel, expr), (frozen, _reason) in sorted(exempt.items()):
        n = used.get((rel, expr), 0)
        if n < frozen:
            stale += 1
            action = f"lower the row to {n}" if n else "remove the row"
            print(f"STALE\t{rel}\texempt\tfound={n} listed={frozen}\t-\t{expr}\t"
                  f"fewer loops than listed: {action} in {exempt_path.name} (fewer is welcome)")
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
