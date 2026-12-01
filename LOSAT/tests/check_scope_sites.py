#!/usr/bin/env python3
"""Keep the sites that decide which holder a Seq-id resolves to from growing in number.

No NCBI counterpart: this checks LOSAT's own code structure, not ported behavior.

NCBI answers "which holder does this Seq-id resolve to" and "does a query of the batch take this
subject" with one object, the scope (a priority-ordered list of data sources with one cache of
what each Seq-id resolved to). LOSAT holds the same facts in four places that its callers compose:
`seqid::relation::ScopeIndex` (queries and subjects of an archive), `report::db_subject::ScopeIndex`
and `ScopeWalk` (database loads), and `blastinput::query_batch::QueryScope` (the batch's queries).
From 2026-11-24 to 2026-12-01 about 29 pull requests fixed that one question at about 11 separate
sites, with 3 key indexes. These sites move into one module, `LOSAT/src/scope/` (one `Scope` with
one `resolve()`, line DBID, 2026-12-01); until they have moved, this ratchet makes every new site
visible, and it does not let a site come back once it has gone.

It counts, per file under `LOSAT/src/` outside the module `scope` (`scope.rs` and `scope/`) and
outside test code, the sites of these kinds in the code (comments, string and char literals
blanked):
- `has_key`: every use of the name `has_key` (a call `scope.has_key(keys)`, a path
  `QueryScope::has_key`), not a `fn has_key` definition nor a field's declaration or initializer
  (`has_key: ..`). Text cannot tell the receiver's type, so a `has_key` of any type counts (at
  2026-12-01 the one such method is `QueryScope::has_key`; the LMDB reader's `has_key_starting_with`
  is another name).
- `query_scope_keys`: every use of the name `query_scope_keys` in the same way: a call
  `subject.query_scope_keys()`, a path, and a read of `ParsedSubject`'s cache field of that name
  (`self.query_scope_keys.get_or_init(..)`), which would bypass the method.
- `query_refusal`: every use of the names `refuse_id_of_a_query`, `refuse_display_id_of_a_query`,
  `hidden_by_query`, `taken_by_query` and `stop_lookup_unsure`, definitions included (a `fn`, a
  closure bound to that name, a call, a path): a new definition is a new site as much as a new
  call. A variable or field of such a name counts too.
- `scope_walk`: the paths `ScopeWalk::new`, `HitLoads::of` and `HitLoads::of_noted`, and an import
  that renames `ScopeWalk` or `HitLoads` (`as`), whose new name the check would not see.
- `scope_index`: every identifier that ends in `ScopeIndex` (`ScopeIndex`, a new
  `struct <Name>ScopeIndex`): its imports, types, paths and definitions. Text cannot tell
  `relation::ScopeIndex` (re-exported as `id_scope::ScopeIndex`) from `db_subject`'s own private
  `ScopeIndex`, so both count.
- `query_scope_new`: outside `LOSAT/src/blastinput/query_batch.rs`, the forms that build a
  `QueryScope` by its name: a path into it (`QueryScope::of_shown(..)`, `QueryScope::default()`;
  `QueryScope::has_key` counts here too), a struct literal (`QueryScope { .. }`; a return type
  `-> QueryScope {` is not one), a turbofish (`collect::<QueryScope>()`), an `impl` header that
  names it, and an import that renames it. A value built without naming the type
  (`Default::default()` or `.collect()` into a field or argument whose type is `QueryScope`) is not
  seen.
A kind counts the text, so it may count a site that is not one (another type's `has_key`, a
variable named `taken_by_query`): such a count is stable, and the ratchet needs only that. It must
never miss a site, which is why the kinds read names rather than types.

Test code is not counted:
- a file under `LOSAT/src/` that only tests read: `check_crate_test_files.py` follows the `mod x;`
  and `include!` declarations from the crate roots, and a file reached only from items under
  `#[cfg(test)]` or `#[cfg(all(test, ..))]` is a test file (these are the `*_tests.rs`, `tests.rs`,
  `tests_*.rs` and `*_tests/` files that `exclude` in LOSAT/Cargo.toml leaves out of the package);
  a file named so that the build reads counts;
- in the other files, an item, statement or field under a `cfg` that requires `test`, a `#[test]`
  fn, and a file under an inner `#![cfg(test)]` (the test spans of `check_program_edges.py`).
`LOSAT/tests/` and the other crates of the repository are not read: these items live in
crate-private modules, which they cannot reach. A file under `LOSAT/src/` that no declaration
reaches is counted.

`LOSAT/tests/scope_sites.tsv` lists the reviewed counts (`file<TAB>kind<TAB>count`). The ratchet
reports, one tab-separated line each with the lines of the file's sites of that kind:
- UNEXPECTED: a file and kind that are not listed, or a count above its row. Decide it at one of
  the listed sites or in `LOSAT/src/scope/`; a new row or a higher count is added only with its
  reason in the pull request.
- STALE: a count below its row (a site has gone): lower the row, or remove it at 0. Fewer sites
  are welcome.

Usage: python3 LOSAT/tests/check_scope_sites.py --root .
       python3 LOSAT/tests/check_scope_sites.py --root . --list
       (`--list` prints every counted file and kind with its count and lines;
       `--list | cut -f1-3` regenerates the list's rows)
Exit status: 0 clean, 1 findings, 2 a source file, LOSAT/Cargo.toml or the list could not be read
or the list is malformed.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_crate_test_files as crate_files  # noqa: E402  (which files only tests read)
import check_program_edges as program_edges  # noqa: E402  (masking and the test spans of a file)

CRATE = "LOSAT"
SRC = "src"
SCOPE_MODULE = ("scope.rs", "scope/")  # under LOSAT/src
QUERY_SCOPE_OWNER = "blastinput/query_batch.rs"  # under LOSAT/src
LIST_HEADER = ("file", "kind", "count")

IDENT = r"[A-Za-z_][A-Za-z0-9_]*"
# A file is read only when its text holds one of these names (most files hold none).
CANDIDATE_RE = re.compile(
    r"has_key|query_scope_keys|refuse_|hidden_by_query|taken_by_query|stop_lookup_unsure|"
    r"ScopeWalk|HitLoads|ScopeIndex|QueryScope"
)
# A name with the forms that are not a use of it: `(?P<def>fn name)`, `(?P<field>name:)` (a field's
# declaration or initializer; `name::` is a path).
HAS_KEY_RE = re.compile(
    r"(?P<def>\bfn\s+)?(?<![A-Za-z0-9_])has_key(?![A-Za-z0-9_])(?P<field>\s*:(?!:))?"
)
QUERY_SCOPE_KEYS_RE = re.compile(
    r"(?P<def>\bfn\s+)?(?<![A-Za-z0-9_])query_scope_keys(?![A-Za-z0-9_])(?P<field>\s*:(?!:))?"
)
QUERY_REFUSAL_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:refuse_(?:display_)?id_of_a_query|hidden_by_query|taken_by_query|"
    r"stop_lookup_unsure)(?![A-Za-z0-9_])"
)
SCOPE_WALK_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:ScopeWalk\s*::\s*new|HitLoads\s*::\s*of(?:_noted)?)(?![A-Za-z0-9_])"
    r"|(?<![A-Za-z0-9_])(?:ScopeWalk|HitLoads)\s+as(?![A-Za-z0-9_])"
)
SCOPE_INDEX_RE = re.compile(r"(?<![A-Za-z0-9_])[A-Za-z0-9_]*ScopeIndex(?![A-Za-z0-9_])")
QUERY_SCOPE_RE = re.compile(r"(?<![A-Za-z0-9_])QueryScope(?![A-Za-z0-9_])")
# What follows or precedes `QueryScope` when it builds one (see `query_scope_new_sites`).
QUERY_SCOPE_PATH_AFTER_RE = re.compile(rf"\s*::\s*{IDENT}")
QUERY_SCOPE_LITERAL_AFTER_RE = re.compile(r"\s*\{")
QUERY_SCOPE_RENAME_AFTER_RE = re.compile(r"\s+as(?![A-Za-z0-9_])")
TURBOFISH_BEFORE_RE = re.compile(r"::\s*<\s*$")
PATH_PREFIX_BEFORE_RE = re.compile(rf"(?:{IDENT}\s*::\s*)+$")
RETURN_TYPE_BEFORE_RE = re.compile(rf"->\s*(?:&\s*(?:'{IDENT}\s*)?(?:mut\s+)?)?$")
IMPL_RE = re.compile(r"(?<![A-Za-z0-9_])impl(?![A-Za-z0-9_])")
UNSAFE_AT_END_RE = re.compile(r"(?<![A-Za-z0-9_])unsafe\s*$")
SKIPPED_DIRS = frozenset({".git", ".worktrees", "target", "node_modules"})


def impl_header_names_query_scope(masked: str, at: int) -> bool:
    """Whether `QueryScope` at `at` is in the header of an `impl` item (`impl QueryScope`,
    `impl Default for QueryScope`), not in an `impl Trait` type of a signature: no `{`, `}` or `;`
    lies between them, and only attributes (or `unsafe`) lie between the item before and the
    `impl`."""
    stop = max(masked.rfind("{", 0, at), masked.rfind("}", 0, at), masked.rfind(";", 0, at))
    for m in IMPL_RE.finditer(masked, stop + 1, at):
        before = UNSAFE_AT_END_RE.sub("", masked[stop + 1:m.start()]).strip()
        if not before or before.endswith("]"):
            return True
    return False


def query_scope_new_sites(masked: str) -> list[int]:
    """The offsets of `QueryScope` where it builds one: a path into it, a struct literal (not a
    return type `-> QueryScope {`), a turbofish, an `impl` header, a renaming import."""
    found = []
    for m in QUERY_SCOPE_RE.finditer(masked):
        at, end = m.start(), m.end()
        head = masked[max(0, at - 200):at]
        prefix = PATH_PREFIX_BEFORE_RE.search(head)
        before = head[:prefix.start()] if prefix else head
        if (
            QUERY_SCOPE_PATH_AFTER_RE.match(masked, end)
            or QUERY_SCOPE_RENAME_AFTER_RE.match(masked, end)
            or (QUERY_SCOPE_LITERAL_AFTER_RE.match(masked, end)
                and not RETURN_TYPE_BEFORE_RE.search(before))
            or TURBOFISH_BEFORE_RE.search(before)
            or impl_header_names_query_scope(masked, at)
        ):
            found.append(at)
    return found


@dataclass(frozen=True)
class Kind:
    name: str
    sites: Callable[[str], list[int]]  # offsets in the masked text of a file
    skips: tuple[str, ...] = ()  # files (under LOSAT/src) where the kind is not counted


def uses_of(pattern: re.Pattern[str]) -> Callable[[str], list[int]]:
    """The offsets of the matches of `pattern` that are a use: not a `fn` definition (group `def`),
    not a field's declaration or initializer (group `field`)."""

    def sites(masked: str) -> list[int]:
        return [m.start() for m in pattern.finditer(masked)
                if m.group("def") is None and m.group("field") is None]

    return sites


def every_match(pattern: re.Pattern[str]) -> Callable[[str], list[int]]:
    def sites(masked: str) -> list[int]:
        return [m.start() for m in pattern.finditer(masked)]

    return sites


KINDS = (
    Kind("has_key", uses_of(HAS_KEY_RE)),
    Kind("query_scope_keys", uses_of(QUERY_SCOPE_KEYS_RE)),
    Kind("query_refusal", every_match(QUERY_REFUSAL_RE)),
    Kind("scope_walk", every_match(SCOPE_WALK_RE)),
    Kind("scope_index", every_match(SCOPE_INDEX_RE)),
    Kind("query_scope_new", query_scope_new_sites, skips=(QUERY_SCOPE_OWNER,)),
)
KIND_NAMES = tuple(kind.name for kind in KINDS)


def in_scope_module(rel: str) -> bool:
    """Whether `rel` (under LOSAT/src) is a file of the module `scope`."""
    return rel == SCOPE_MODULE[0] or rel.startswith(SCOPE_MODULE[1])


def source_files(crate: Path) -> set[str]:
    """Every file under LOSAT/src, relative to LOSAT/ (with `/`)."""
    files = set()
    for directory, subdirs, names in os.walk(crate / SRC):
        subdirs[:] = sorted(d for d in subdirs if d not in SKIPPED_DIRS)
        for name in names:
            files.add(Path(directory, name).relative_to(crate).as_posix())
    return files


def test_files(crate: Path, files: set[str]) -> set[str]:
    """The files that only tests read, by the module walk of `check_crate_test_files.py`."""
    manifest = tomllib.loads((crate / "Cargo.toml").read_text(encoding="utf-8"))
    roots = crate_files.crate_roots(manifest, files)
    if not roots:
        raise ValueError(f"{crate}/Cargo.toml: no crate root under {SRC}/")
    reach, _unresolved, _unread = crate_files.walk(crate, files, roots)
    return {path for path, r in reach.items() if not r.build}


def find_sites(root: Path) -> dict[tuple[str, str], list[int]]:
    """(repository-relative file, kind) -> the lines of its sites, for each file and kind with
    one."""
    crate = root / CRATE
    if not (crate / SRC / "lib.rs").is_file():
        raise ValueError(f"{crate / SRC}: no lib.rs (is --root the repository root?)")
    files = source_files(crate)
    tests = test_files(crate, files)
    found: dict[tuple[str, str], list[int]] = {}
    for path in sorted(files):
        rel = path[len(SRC) + 1:]
        if not path.endswith(".rs") or path in tests or in_scope_module(rel):
            continue
        text = (crate / path).read_text(encoding="utf-8")
        if not CANDIDATE_RE.search(text):
            continue
        source = program_edges.SourceFile(rel, text)
        for kind in KINDS:
            if rel in kind.skips:
                continue
            lines = [source.line(at) for at in kind.sites(source.masked) if not source.in_test(at)]
            if lines:
                found[(f"{CRATE}/{path}", kind.name)] = lines
    return found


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
        if (len(cells) != 3 or not cells[0] or cells[1] not in KIND_NAMES
                or not cells[2].isdigit() or int(cells[2]) < 1):
            raise ValueError(
                f"{path}:{number}: want `file<TAB>kind<TAB>count` with kind one of "
                f"{', '.join(KIND_NAMES)} and a count of 1 or more"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{path}:{number}: {cells[0]} {cells[1]} is listed twice")
        listed[key] = int(cells[2])
    return listed


def evaluate(
    found: dict[tuple[str, str], list[int]], listed: dict[tuple[str, str], int]
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """(unexpected, stale): the (file, kind) counted above its row (or not listed), and below it."""
    unexpected = sorted(key for key, lines in found.items() if len(lines) > listed.get(key, 0))
    stale = sorted(key for key, count in listed.items() if len(found.get(key, ())) < count)
    return unexpected, stale


def print_list(found: dict[tuple[str, str], list[int]]) -> None:
    print("\t".join(LIST_HEADER + ("lines",)))
    for (file, kind), lines in sorted(found.items()):
        print(f"{file}\t{kind}\t{len(lines)}\t{','.join(map(str, lines))}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--sites", type=Path, help="default: <root>/LOSAT/tests/scope_sites.tsv")
    parser.add_argument("--list", action="store_true",
                        help="print every counted file and kind with its count and lines")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    list_path = args.sites or root / CRATE / "tests" / "scope_sites.tsv"
    try:
        found = find_sites(root)
        if args.list:
            print_list(found)
            return 0
        listed = load_listed(list_path)
    except (OSError, ValueError, tomllib.TOMLDecodeError) as error:
        print(f"scope-site ratchet error: {error}", file=sys.stderr)
        return 2
    unexpected, stale = evaluate(found, listed)
    for key in unexpected:
        lines = found[key]
        print(f"UNEXPECTED\t{key[0]}\t{key[1]}\t{len(lines)} sites, {listed.get(key, 0)} listed\t"
              f"lines {','.join(map(str, lines))}\tnew site that decides which holder a Seq-id "
              f"resolves to or whether a query takes a subject: decide it at a listed site or in "
              f"LOSAT/src/scope/; a new row or a higher count in {list_path.name} needs its reason "
              f"in the pull request")
    for key in stale:
        lines = found.get(key, [])
        where = f"lines {','.join(map(str, lines))}" if lines else "-"
        fix = f"lower the row to {len(lines)}" if lines else "remove the row"
        print(f"STALE\t{key[0]}\t{key[1]}\t{len(lines)} sites, {listed[key]} listed\t{where}\t"
              f"{fix} in {list_path.name} (fewer sites are welcome)")
    print(f"scope-site ratchet\tsites={sum(map(len, found.values()))}\t"
          f"listed={sum(listed.values())}\trows={len(listed)}\tunexpected={len(unexpected)}\t"
          f"stale={len(stale)}")
    return 0 if not unexpected and not stale else 1


if __name__ == "__main__":
    raise SystemExit(main())
