#!/usr/bin/env python3
"""Keep the loops over query batches, and the wraps of a batch's error, from growing in number.

No NCBI counterpart: this checks LOSAT's own source structure, not ported behavior.

NCBI has one loop over the query batches per program application (blastp_app.cpp `Run`, the same
text in each program's `*_app.cpp`): print the prolog, then for each batch read it, search it and
print its reports, then print the epilog; an exception anywhere ends the loop at once, so the
position in the loop decides what was written, not the kind of error. LOSAT reads, searches and
reports its query batches in several loops, and each marks the errors that come after the reports
of the earlier batches with `ErrorAfterBatchReports` (`LOSAT/src/blastinput/app.rs`). The one
driver that takes both over lives in `LOSAT/src/blastinput/batch_run.rs` once it exists: nothing
else under `LOSAT/src` may then read the batches, write a program's prolog or wrap a batch's
error. This check freezes the numbers of today, per source file and kind, so that a new loop or a
new wrap fails CI and every step that moves a program onto the driver has to lower its row.

Kinds counted, per file under `LOSAT/src` (the matching is on code with comments, string
literals and char literals blanked, as in check_program_edges.py, whose masking and `cfg(test)`
reading this file imports):

- `wrap`: a construction of `ErrorAfterBatchReports`: a struct literal `ErrorAfterBatchReports {
  ... }` (not the definition, an `impl` header, nor a pattern: a brace body that ends in `..` or
  that is followed by `=`, `=>` or `|`), or a path `ErrorAfterBatchReports::name` of any
  associated function but `title_posts` (a method of an existing value). A mention as a type
  (`downcast_ref::<ErrorAfterBatchReports>()`, a signature, an import) is not a construction. This
  count may only fall.
- `reader`: a mention of `read_query_batches`, `QueryBatches::` or `BatchCount::next_batch` (the
  entry points that read the batches), other than the definition `fn read_query_batches`.
- `prolog`: a mention of a program's prolog writer: `write_pairwise_prologs`,
  `write_first_batch_prologs`, `write_format_prolog`, `write_tabular_prolog`,
  `write_tabular_prolog_warning`, `write_exception_prolog`, `write_mapped_empty_prologs`, other
  than a definition `fn name`. (The writers in `report/` that format one prolog, such as
  `write_blastp_pairwise_prolog`, are what the programs call and are not counted.)
- `loop`: a loop over the query batches: `next_ranged_batch`, `batches.starts` (the reader's batch
  table), and a `for .. in` whose iterated expression names `query_batches` or `ranged_batches`.
  A plain `for batch in batches` is not counted: in 40 places `batches` names the result batches
  or the database's, not the reader's; a new loop over the query batches needs the reader (kind
  `reader`) or one of these names to get its batches.

Test code is left out: a site is test code when it is inside an item, statement or field under a
`cfg` that requires `test`, inside a `#[test]` fn, or in a file reached through a
`#[cfg(test)] mod x;` (so every `*_tests.rs` sibling, transitively), as check_program_edges.py
reads it; a file `*_tests.rs` or `tests.rs` that the module tree from `lib.rs` does not reach is
test code too. `LOSAT/src/blastinput/batch_run.rs` is the driver and is not counted.

The matching is simple on purpose and over- or under-counts at the margins (a `use` of a name is a
mention; a macro that builds a name is not seen); the number only has to move when someone adds a
loop or a wrap, and fall when one goes.

`LOSAT/tests/batch_driver_sites.tsv` lists the frozen numbers (`file<TAB>kind<TAB>count`, the file
under `LOSAT/src`, a count above 0). The ratchet reports, one tab-separated line each with the
first site:
- UNEXPECTED: a count above the list (or a file and kind not listed): a new loop or wrap. Take
  the batches from the driver, or lower the number elsewhere in the same change;
- STALE: a count below the list: lower the row, or remove it at 0, in the same change.

Not seen: a file brought in by `include!`; a `mod x;` whose file cannot be found, or one with
`#[cfg_attr(..., path = "...")]`, stops the check (exit 2) instead of being skipped.

Usage: python3 LOSAT/tests/check_batch_driver.py --root .
       python3 LOSAT/tests/check_batch_driver.py --root . --list
       (`--list` prints every count as list rows; `--list > LOSAT/tests/batch_driver_sites.tsv`
       after the header and comment lines regenerates the list)
Exit status: 0 clean, 1 findings, 2 a source file or the list could not be read or is malformed,
or a `mod x;` cannot be followed.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

from check_program_edges import (  # noqa: E402  (a sibling checker: one masking, one cfg(test) reader)
    Context,
    SourceFile,
    child_file,
)

SRC_DIR = ("LOSAT", "src")
LIST_NAME = "batch_driver_sites.tsv"
LIST_HEADER = ("file", "kind", "count")
DRIVER = "blastinput/batch_run.rs"  # under LOSAT/src
KINDS = ("wrap", "reader", "prolog", "loop")

WRAP_LITERAL_RE = re.compile(r"\bErrorAfterBatchReports\s*\{")
WRAP_PATH_RE = re.compile(r"\bErrorAfterBatchReports\s*::\s*([A-Za-z_][A-Za-z0-9_]*)")
WRAP_NOT_CONSTRUCTORS = frozenset({"title_posts"})
HEAD_BEFORE_LITERAL_RE = re.compile(r"\b(?:struct|impl|for)\s+(?:[A-Za-z_][A-Za-z0-9_:]*::)?$")
PATTERN_AFTER_RE = re.compile(r"[\s)]*(?:=>|=(?!=)|\|)")
REST_PATTERN_RE = re.compile(r"\.\.\s*,?\s*$")

PROLOG_NAMES = (
    "write_pairwise_prologs",
    "write_first_batch_prologs",
    "write_format_prolog",
    "write_tabular_prolog",
    "write_tabular_prolog_warning",
    "write_exception_prolog",
    "write_mapped_empty_prologs",
)
READER_RE = re.compile(
    r"\bread_query_batches\b|\bQueryBatches\s*::|\bBatchCount\s*::\s*next_batch\b"
)
PROLOG_RE = re.compile(r"\b(?:" + "|".join(PROLOG_NAMES) + r")\b")
FN_BEFORE_RE = re.compile(r"\bfn\s+$")
LOOP_NAME_RE = re.compile(r"\bnext_ranged_batch\b|\bbatches\s*\.\s*starts\b")
FOR_RE = re.compile(r"\bfor\b")
IN_RE = re.compile(r"\bin\b")
LOOP_SOURCE_RE = re.compile(r"\b(?:query_batches|ranged_batches)\b")


@dataclass
class Site:
    where: str  # `LOSAT/src/...:line`
    text: str  # what matched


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
    existing: set[str] = set()
    for directory, subdirs, files in os.walk(src_root):
        subdirs.sort()
        for name in files:
            if name.endswith(".rs"):
                existing.add(Path(directory, name).relative_to(src_root).as_posix())
    sources: dict[str, SourceFile] = {}

    def load(rel: str) -> SourceFile:
        if rel not in sources:
            sources[rel] = SourceFile(rel, src_root.joinpath(rel).read_text(encoding="utf-8"))
        return sources[rel]

    # The module tree from lib.rs, as check_program_edges.py walks it, here over the whole crate:
    # a file reached twice is test code only if every way to it is.
    contexts = {"lib.rs": Context((), "", None, False)}
    stack = ["lib.rs"]
    while stack:
        rel = stack.pop()
        ctx = contexts[rel]
        source = load(rel)
        for decl in source.mods:
            chain = source.inline_chain(decl.at)
            where = f"{'/'.join(SRC_DIR)}/{rel}:{source.line(decl.at)}"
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
    test_files = {rel for rel, ctx in contexts.items() if ctx.test}
    for rel in sorted(existing - set(contexts)):  # not in the tree: read it, as code by its name
        load(rel)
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


def wrap_matches(masked: str) -> list[tuple[int, str]]:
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
        if m.group(1) not in WRAP_NOT_CONSTRUCTORS:
            found.append((m.start(), f"ErrorAfterBatchReports::{m.group(1)}"))
    return found


def named_matches(masked: str, regex: re.Pattern[str], skip_fn: bool) -> list[tuple[int, str]]:
    found = []
    for m in regex.finditer(masked):
        if skip_fn and FN_BEFORE_RE.search(masked, max(0, m.start() - 12), m.start()):
            continue
        found.append((m.start(), re.sub(r"\s+", "", m.group())))
    return found


def loop_matches(masked: str) -> list[tuple[int, str]]:
    found = named_matches(masked, LOOP_NAME_RE, skip_fn=True)
    for m in FOR_RE.finditer(masked):
        end = m.end()
        stop = len(masked)
        for c in "{;":
            at = masked.find(c, end)
            if at != -1:
                stop = min(stop, at)
        header = masked[end:stop]
        in_ = IN_RE.search(header)
        if in_ is None:
            continue
        source = LOOP_SOURCE_RE.search(header, in_.end())
        if source:
            found.append((m.start(), f"for .. in {source.group()}"))
    return found


def count(root: Path) -> dict[tuple[str, str], Count]:
    """The sites outside test code, per (file under LOSAT/src, kind)."""
    sources, test_files = read_sources(root)
    prefix = "/".join(SRC_DIR) + "/"
    counts: dict[tuple[str, str], Count] = {}
    for rel in sorted(sources):
        if rel in test_files or rel == DRIVER:
            continue
        source = sources[rel]
        masked = source.masked
        by_kind = {
            "wrap": wrap_matches(masked),
            "reader": named_matches(masked, READER_RE, skip_fn=True),
            "prolog": named_matches(masked, PROLOG_RE, skip_fn=True),
            "loop": loop_matches(masked),
        }
        for kind, matches in by_kind.items():
            sites = [
                Site(f"{prefix}{rel}:{source.line(at)}", text)
                for at, text in sorted(matches)
                if not source.in_test(at)
            ]
            if sites:
                counts[(rel, kind)] = Count(sites)
    return dict(sorted(counts.items(), key=lambda item: (item[0][0], KINDS.index(item[0][1]))))


def load_listed(path: Path) -> dict[tuple[str, str], int]:
    """The rows of the list: (file, kind) -> count."""
    rows: list[tuple[int, list[str]]] = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        rows.append((number, line.split("\t")))
    if not rows or tuple(rows[0][1]) != LIST_HEADER:
        raise ValueError(f"{path}: the first row must be the header `{'<TAB>'.join(LIST_HEADER)}`")
    listed: dict[tuple[str, str], int] = {}
    for number, cells in rows[1:]:
        if (
            len(cells) != 3
            or not cells[0].endswith(".rs")
            or cells[1] not in KINDS
            or not re.fullmatch(r"[1-9][0-9]*", cells[2])
        ):
            raise ValueError(
                f"{path}:{number}: want `file<TAB>kind<TAB>count` with the file under LOSAT/src, "
                f"kind {' or '.join(KINDS)} and a count above 0"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{path}:{number}: {cells[0]} {cells[1]} is listed twice")
        listed[key] = int(cells[2])
    return listed


def print_list(counts: dict[tuple[str, str], Count]) -> None:
    print("\t".join(LIST_HEADER))
    for (rel, kind), found in counts.items():
        print(f"{rel}\t{kind}\t{found.n}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--sites", type=Path, help=f"default: <root>/LOSAT/tests/{LIST_NAME}")
    parser.add_argument("--list", action="store_true", help="print every count as list rows")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    sites_path = args.sites or root / "LOSAT" / "tests" / LIST_NAME
    try:
        counts = count(root)
        if args.list:
            print_list(counts)
            return 0
        listed = load_listed(sites_path)
    except (OSError, ValueError) as error:
        print(f"batch-driver ratchet error: {error}", file=sys.stderr)
        return 2
    unexpected = stale = 0
    for (rel, kind), found in counts.items():
        frozen = listed.get((rel, kind), 0)
        if found.n > frozen:
            unexpected += 1
            first = found.sites[frozen]  # the first site beyond the frozen count
            print(f"UNEXPECTED\t{rel}\t{kind}\tfound={found.n} listed={frozen}\t{first.where}\t"
                  f"{first.text}\ta new {describe(kind)}: take the batches from the driver "
                  f"(LOSAT/src/{DRIVER}) or lower another count in the same change; rows only "
                  f"fall ({sites_path.name})")
    for (rel, kind), frozen in sorted(listed.items()):
        found = counts.get((rel, kind))
        n = found.n if found else 0
        if n < frozen:
            stale += 1
            where = found.sites[0].where if found else "-"
            action = "lower the row" if n else "remove the row"
            print(f"STALE\t{rel}\t{kind}\tfound={n} listed={frozen}\t{where}\t-\t"
                  f"fewer sites than listed: {action} in {sites_path.name} (fewer is welcome)")
    total = sum(found.n for found in counts.values())
    print(f"batch-driver ratchet\trows={len(counts)}\tlisted={len(listed)}\tsites={total}\t"
          f"unexpected={unexpected}\tstale={stale}")
    return 0 if not unexpected and not stale else 1


def describe(kind: str) -> str:
    return {
        "wrap": "construction of ErrorAfterBatchReports",
        "reader": "call of the query-batch reader",
        "prolog": "call of a program's prolog writer",
        "loop": "loop over the query batches",
    }[kind]


if __name__ == "__main__":
    raise SystemExit(main())
