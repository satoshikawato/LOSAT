#!/usr/bin/env python3
"""Keep the sites that decide which holder a Seq-id resolves to from growing in number.

No NCBI counterpart: this checks LOSAT's own code structure, not ported behavior.

NCBI answers "which holder does this Seq-id resolve to" and "does a query of the batch take this
subject" with one object, the scope (a priority-ordered list of data sources with one cache of
what each Seq-id resolved to). LOSAT holds the same facts in several places that its callers
compose: `seqid::relation::ScopeIndex` (queries and subjects of an archive), `report::db_subject`'s
`ScopeIndex`, `ScopeWalk`, `HitLoads` and `RunLoads` (database loads), and the batch's queries
(`blastinput::query_batch::QueryScope`, whose lookups line RG item XT moves to
`seqid::relation::QueryIndex`). From 2026-11-24 to 2026-12-01 about 29 pull requests fixed that one
question at about 11 separate sites, with 3 key indexes. These sites move into one module,
`LOSAT/src/scope/` (one `Scope` with one `resolve()`, line DBID, 2026-12-01); until they have
moved, this ratchet makes every new site visible, and it does not let a site come back once it
has gone.

It counts, per file under `LOSAT/src/` outside the module `scope` (`scope.rs` and `scope/`) and
outside test code, the sites of these kinds in the code (comments, string and char literals
blanked, as `check_program_edges.py` masks them). A kind is what the site does:
- `lookup`: a call of a method by which an owner of the scope's facts answers a question. The
  owners are the types and traits that `LOSAT/tests/scope_owners.tsv` lists (`owner` rows: the
  batch's queries, the key indexes, the database-load walks, the found and shown queries, ...).
  The counted names are not written down: they are the `fn` items of the owners' blocks found in
  the tree (an `impl <Owner>`, a `trait <Owner>` and an `impl <Owner> for ..` of an owner trait), so
  a method renamed or added in an owner is counted under its new name wherever it is called, and a
  wrapper that an owner adds around a decision is counted at its callers. A call is a method call
  `.name(..)` (`.name::<..>(..)`) or a path through an owner (`Owner::name`, `<T as Owner>::name`;
  not through the owners whose paths `scope_walk`, `subject_keys`, `scope_index` and
  `query_index_new` count). A name counts only where the method can be called from (a private
  method in its module, `pub(super)` in its parent's; trait methods everywhere). An owner's method
  whose name std and other types use everywhere (`load`, `any`, `of`: a `typed` row) counts only as
  a method call on a receiver that holds an owner that defines it. The receiver is the identifier
  before the `.` (`name()` for a call's result); it holds an owner where the tree declares it with
  the owner's type (`name: Owner`, `&Owner`, `&mut Owner`, `dyn Owner`, `impl Owner`, or the owner in
  `Option`, `Box`, `Rc`, `Arc`, `Cow`, `RefCell`, `Cell`, `Mutex` or `RwLock`): a field (of a struct,
  a union or an enum variant) or a function or method that returns one (`fn seen(&self) ->
  FoundFrom` gives `seen()`) anywhere, a parameter or a `let` (`let x: Owner`, `let x =
  Owner::f(..)`, `let x = Owner { .. }`) in its own file (`--names` prints them). Not counted: the
  code inside the owners' blocks (an owner's own code moves with it), the names that other kinds
  count (`loads`, `prefetched`, the keys and the refusals below), and what a `not-a-site` row of
  `scope_owners.tsv` takes out, each with its reason: a name (a getter such as `is_empty`, a
  builder such as `add`, a constructor), a receiver and a name (`taxdb.found`, a value of another
  type) and a file and a type (`algorithm/tblastn/database.rs:CallReads`, another type of an owner's
  name: its blocks define no counted name). Every use of the free lookup functions `scope_finds`
  and `note_generated_find` (a call, a path, an import) counts too, not their definitions. Not
  counted in `seqid/relation.rs`, whose index types answer these lookups.
- `subject_keys`: the keys a lookup asks with. Every use of `query_scope_keys` and `reported_keys`
  in the same way (a read of `ParsedSubject`'s cache field of that name counts: it bypasses the
  method), and a `QueryScopeKeys` or `ReportedKeys` built by a path (`ReportedKeys::of(..)`) or a
  struct literal.
- `query_refusal`: every use of a name of the query-refusal family, definitions included (a `fn`, a
  closure bound to the name, a call, a path; a variable or field of such a name counts too):
  `refuse_*quer{y,ies}*` (`refuse_id_of_a_query`, `refuse_display_ids_of_queries`,
  `refuse_ids_of_queries`, ...), `hidden_by_quer*`, `taken_by_quer*`, `refuse_display_ids` and
  `stop_lookup_unsure`: a new definition is a new site as much as a new call.
- `scope_walk`: a walk over the database's loads. A path to an associated function of `ScopeWalk`,
  `HitLoads` or `RunLoads` other than `default` (`ScopeWalk::new`, `HitLoads::of`, `of_noted`,
  `of_call`, `RunLoads::new`), `Self::new`, `Self::of*` and `Self::after` (the functions that
  start a walk; not its other helpers) in an `impl` of one of them, and a
  method call `.loads(..)` or `.prefetched(..)` with two arguments or more (`RunLoads::loads` and
  `RunLoads::prefetched` go on with the run's walk; the other methods of these names take one
  argument or none). Their struct literals are not counted: their fields are private to
  `report/db_subject.rs`.
- `scope_index`: every identifier that ends in `ScopeIndex` (`ScopeIndex`, a new
  `struct <Name>ScopeIndex`): its imports, types, paths and definitions. Text cannot tell
  `relation::ScopeIndex` (re-exported as `id_scope::ScopeIndex`) from `db_subject`'s own private
  `ScopeIndex`, so both count.
- `query_index_new`: outside `blastinput/query_batch.rs` and `seqid/relation.rs`, which own them,
  the forms that build a `QueryScope` or a `QueryIndex` by its name: a path into it
  (`QueryScope::of_shown(..)`, `QueryIndex::default()`, `<QueryScope>::default()`; a path to a
  method such as `QueryScope::has_key` counts here too), a struct literal (`QueryScope { .. }`; a
  return type `-> QueryScope {` is not one), a turbofish (`collect::<QueryScope>()`), an `impl`
  header that names it, and `Self::name` or `Self { .. }` in such an `impl`; and every use of a
  function that builds a `QueryIndex` from a batch's records or ids, a name `index_of_*`
  (`query_batch::index_of_shown(..)`, `index_of_shown_records`, `index_of_bioseq_ids`), not its
  definition.
A rename counts as the name it renames, in the file that makes it: an import `use ..::X as Y` or a
type alias `type Y = ..::X;` is one site, at `X`, where the kind counts `X` there (the free
lookups, the refusals, `scope_index`, the types of `scope_walk`, `query_index_new` and the owners),
and every later use of `Y` in the file counts as a use of `X`.

A kind counts the text, so it may count a site that is not one (another type's method of an
owner's name, a variable named `taken_by_query`): such a count is stable, and the ratchet needs only
that; a `not-a-site` row takes a reviewed one out. These it does not see (known misses):
- a value built without naming its type (`Default::default()` or `.collect()` into a field or an
  argument of type `QueryScope`, a function that returns one);
- a rename made in another file (`pub use ..::X as Y` there, `Y` used here), a name that a macro
  builds, and the calls of a macro: a macro body counts once, where the macro is defined, however
  often it is called;
- a decision moved into a free function or into a type that is not an owner: its body counts, its
  callers do not (add the type to `scope_owners.tsv`);
- a call of a `typed` name through a path (`SeenFrom::any(&seen)`), or on a receiver whose type is
  not written where it is declared (`let seen = report.seen();`, a closure's parameter without a
  type, a pattern's binding) or is declared in another file (a parameter or a `let` there); a
  `site receiver.name` row of `scope_owners.tsv` counts such a call;
- a call on a receiver that a `not-a-site` row names, whatever the receiver's type: the rows name
  variables, not types (and the receivers that hold an owner are names too: a variable of another
  type named as an owner's field counts, a stable over-count).

Test code is not counted:
- a file under `LOSAT/src/` that only tests read: `check_crate_test_files.py` follows the `mod x;`
  and `include!` declarations from the crate roots, and a file reached only from items under
  `#[cfg(test)]` or `#[cfg(all(test, ..))]` is a test file (these are the `*_tests.rs`, `tests.rs`,
  `tests_*.rs` and `*_tests/` files that `exclude` in LOSAT/Cargo.toml leaves out of the package);
  a file named so that the build reads counts;
- in the other files, an item, statement, field or match arm under a `cfg` that requires `test`,
  a `#[test]` fn, and a file under an inner `#![cfg(test)]` (the test spans of
  `check_program_edges.py`). An owner block in test code defines no counted name.
`LOSAT/tests/` and the other crates of the repository are not read: these items live in
crate-private modules, which they cannot reach. A file under `LOSAT/src/` that no declaration
reaches is counted.

`LOSAT/tests/scope_sites.tsv` lists the reviewed counts, `file<TAB>kind<TAB>count<TAB>case`: `count`
is the number of sites the file may have of that kind (1 or more; remove a row at 0); `case` is `-`,
or what the sites added to the row are for: the frozen fixture row and the pull request or branch,
`<row> #<number>` or `<row> <branch>` (a branch is a name with a `/`; several joined by `; `).
Without `--base` the check compares the tree with the list. With `--base <commit>` (CI: the base
of a pull request into `dev`, `github.event.pull_request.base.sha`; a promotion into `main` is
checked against the list only, each of its changes was compared with its base when it merged into
`dev`) it also compares the list and `scope_owners.tsv` with their copies at that commit (`git
show <commit>:<path>`, read by the names of their header's columns, so that a pull request that
changes a table's format still reads its base), so that a pull request cannot raise its own
reference:
- a row above its count at the base matters only when its kind's total (the sum of the kind's
  rows) is above the base's: a site that moves to another file keeps the total;
- an added `not-a-site` row, or an added `typed` row that is not the base's `not-a-site` row of
  the name, takes sites out of the count: it names its case in its `case` cell (`#<number>` or
  `<branch>`); a removed `owner` or `site` row is refused (a row that matches nothing may stay).
One comment line of the list sets what such a row needs, as data:
- `# growth: open-until-C5`: until v0.2.0's cut C5 the other lines fix v0.2.0's defects
  themselves, so a pull request may add a row or raise one when the row names its case (a case
  other than the base's), and add an owners' row that names its case;
- `# growth: closed`: no row may stand above its count at the base in a kind whose total rose, and
  no owners' row may be added that takes sites out. Who sets it: line DBID, after v0.2.0's C5
  (2026-12-04 18:00 JST); nothing else changes then. While the list at the base says `closed`,
  growth stays closed for the pull request whatever its own list says.
The ratchet reports, one tab-separated line each with the lines of the file's sites of that kind:
- UNEXPECTED: a file and kind that are not listed, or a count above its row (a new site: decide
  it at a listed site or in `LOSAT/src/scope/`; while growth is open, a row raised for it with its
  case passes; a call of another type's method of an owner's name: a `not-a-site receiver.name`
  row takes it out); a row above its count at the base, or an owners' row added or removed, as
  above (growth closed: remove the new site, or ask line DBID).
- STALE: a count below its row (a site has gone): lower the row, or remove it at 0. Fewer sites
  are welcome; when the site only moved behind a name that no owner defines, list that owner.

Usage: python3 LOSAT/tests/check_scope_sites.py --root . [--base <commit>]
       python3 LOSAT/tests/check_scope_sites.py --root . --list
       python3 LOSAT/tests/check_scope_sites.py --root . --names
       (`--list` prints every counted file and kind with its count and lines, `--list | cut -f1-3`
       the `file`, `kind` and `count` of each row; `--names` prints each counted name of the
       owners with where it is defined and can be called, then each receiver that holds an owner
       with where it is declared)
Exit status: 0 clean, 1 findings, 2 a source file, LOSAT/Cargo.toml, a list or the base could not
be read, or a list is malformed.
"""

from __future__ import annotations

import argparse
import bisect
import functools
import os
import re
import subprocess
import sys
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_crate_test_files as crate_files  # noqa: E402  (which files only tests read)
import check_program_edges as program_edges  # noqa: E402  (masking and the test spans of a file)

CRATE = "LOSAT"
SRC = "src"
SCOPE_MODULE = ("scope.rs", "scope/")  # under LOSAT/src
QUERY_SCOPE_OWNER = "blastinput/query_batch.rs"  # under LOSAT/src
INDEX_OWNER = "seqid/relation.rs"  # under LOSAT/src
LIST_PATH = "LOSAT/tests/scope_sites.tsv"
OWNERS_PATH = "LOSAT/tests/scope_owners.tsv"
LIST_HEADER = ("file", "kind", "count", "case")
OWNERS_HEADER = ("entry", "name", "reason", "case")
OWNER, TYPED, NOT_A_SITE, SITE = "owner", "typed", "not-a-site", "site"
NO_CASE = "-"
CASE_SEPARATOR = "; "
# The pull request (`#1830`) or the branch (`feature/rg-x7`: a name with a `/`) of a case.
PULL_RE = r"(?:#[0-9]+|[A-Za-z0-9_][A-Za-z0-9_.-]*/[A-Za-z0-9_./-]*[A-Za-z0-9_])"
# One case of a row of the list: the frozen fixture row and the pull request or branch.
CASE_RE = re.compile(rf"[A-Za-z0-9_][^\s;#]* {PULL_RE}")
# The case of a row of the owners' table: the pull request or branch that adds it.
OWNER_CASE_RE = re.compile(PULL_RE)
GROWTH_RE = re.compile(r"#\s*growth:\s*(\S+)\s*$")
GROWTH_OPEN = "open-until-C5"
GROWTH_CLOSED = "closed"

IDENT = r"[A-Za-z_][A-Za-z0-9_]*"
NOT_IDENT_BEFORE = r"(?<![A-Za-z0-9_])"
NOT_IDENT_AFTER = r"(?![A-Za-z0-9_])"

# The names of each kind (see the module doc); `lookup`'s methods come from the owners' blocks.
FREE_LOOKUPS = ("scope_finds", "note_generated_find")
KEYS_USES = ("query_scope_keys", "reported_keys")
KEYS_TYPES = ("QueryScopeKeys", "ReportedKeys")
REFUSAL_RE = re.compile(
    rf"{NOT_IDENT_BEFORE}(?:refuse_[A-Za-z0-9_]*quer(?:y|ies)[A-Za-z0-9_]*"
    rf"|(?:hidden|taken)_by_quer[A-Za-z0-9_]*|refuse_display_ids|stop_lookup_unsure)"
    rf"{NOT_IDENT_AFTER}"
)
WALK_TYPES = ("ScopeWalk", "HitLoads", "RunLoads")
WALK_CALLS = ("loads", "prefetched")
INDEX_SUFFIX = "ScopeIndex"
QUERY_INDEX_TYPES = ("QueryScope", "QueryIndex")
# The functions that build a `QueryIndex` from a batch's records or ids (line RG item XT).
QUERY_INDEX_BUILDER_RE = re.compile(rf"{NOT_IDENT_BEFORE}index_of_[A-Za-z0-9_]+{NOT_IDENT_AFTER}")
# A file is read only when its text holds one of these names or a counted name of the owners.
STATIC_NAMES = (FREE_LOOKUPS + KEYS_USES + KEYS_TYPES + WALK_TYPES + WALK_CALLS + (INDEX_SUFFIX,)
                + QUERY_INDEX_TYPES + ("index_of_", "refuse_", "_by_quer", "stop_lookup_unsure"))

USE_ITEM_RE = re.compile(rf"{NOT_IDENT_BEFORE}use\s[^;]*;")
RENAME_RE = re.compile(rf"{NOT_IDENT_BEFORE}({IDENT})\s+as\s+({IDENT}){NOT_IDENT_AFTER}")
TYPE_ALIAS_RE = re.compile(
    rf"{NOT_IDENT_BEFORE}type\s+({IDENT})\s*(?:<[^=;]*>)?\s*=\s*(?:{IDENT}\s*::\s*)*({IDENT})"
    rf"\s*(?:<[^;]*>)?\s*;"
)
# What follows or precedes a type name when it builds one.
PATH_AFTER_RE = re.compile(rf"\s*::\s*({IDENT})")
QUALIFIED_AFTER_RE = re.compile(rf"\s*(?:as\s+[^>]*)?>\s*::\s*({IDENT})")  # `<T>::f`, `<T as X>::f`
QUALIFIED_BEFORE_RE = re.compile(rf"<\s*(?:{IDENT}\s*::\s*)*$")
LITERAL_AFTER_RE = re.compile(r"\s*\{")
TURBOFISH_BEFORE_RE = re.compile(r"::\s*<\s*$")
PATH_PREFIX_BEFORE_RE = re.compile(rf"(?:{IDENT}\s*::\s*)+$")
RETURN_TYPE_BEFORE_RE = re.compile(rf"->\s*(?:&\s*(?:'{IDENT}\s*)?(?:mut\s+)?)?$")
DEFINITION_BEFORE_RE = re.compile(rf"{NOT_IDENT_BEFORE}(?:struct|enum|union|trait|impl|for)\s+$")
FN_BEFORE_RE = re.compile(rf"{NOT_IDENT_BEFORE}fn\s+$")
FIELD_AFTER_RE = re.compile(r"\s*:(?!:)")
CALL_AFTER_RE = re.compile(r"\s*\(")
METHOD_BEFORE_RE = re.compile(r"\.\s*$")
SELF_PATH_RE = re.compile(rf"{NOT_IDENT_BEFORE}Self\s*::\s*({IDENT})")
SELF_LITERAL_RE = re.compile(rf"{NOT_IDENT_BEFORE}Self\s*\{{")
IMPL_RE = re.compile(rf"{NOT_IDENT_BEFORE}impl{NOT_IDENT_AFTER}")
UNSAFE_AT_END_RE = re.compile(rf"{NOT_IDENT_BEFORE}unsafe\s*$")
SKIPPED_DIRS = frozenset({".git", ".worktrees", "target", "node_modules"})


@functools.lru_cache(maxsize=8)
def aliases_of(masked: str) -> tuple[tuple[str, str, int, int], ...]:
    """The renames that the file makes: (new name, old name, offset of the old name, offset of
    the new name), from an import `use ..::old as new` and a type alias `type new = ..::old;`
    (and `..::old<..>;`); the kinds keep those of the names they count."""
    found = []
    for item in USE_ITEM_RE.finditer(masked):
        for m in RENAME_RE.finditer(masked, item.start(), item.end()):
            old, new = m.group(1), m.group(2)
            if new != "_":
                found.append((new, old, m.start(1), m.start(2)))
    for m in TYPE_ALIAS_RE.finditer(masked):
        new, old = m.group(1), m.group(2)
        found.append((new, old, m.start(2), m.start(1)))
    return tuple(found)


def rename_targets(masked: str) -> frozenset[int]:
    """The offsets of the new names that renames give (`Y` in `use ..::X as Y`, `type Y = ..`):
    the rename counts once, at the old name."""
    return frozenset(at for _, _, _, at in aliases_of(masked))


@functools.lru_cache(maxsize=8)
def brackets_of(masked: str) -> dict[int, int]:
    return program_edges.match_brackets(masked)


def names_with_aliases(masked: str, names: Sequence[str]) -> tuple[str, ...]:
    """`names` and the names that the file gives them by a rename."""
    return tuple(names) + tuple(new for new, old, _, _ in aliases_of(masked) if old in names)


def name_re(names: Sequence[str]) -> re.Pattern[str]:
    alternatives = "|".join(sorted(map(re.escape, set(names)), key=len, reverse=True))
    return re.compile(rf"{NOT_IDENT_BEFORE}(?:{alternatives}){NOT_IDENT_AFTER}")


IDENT_CHARS = frozenset("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_")


@functools.lru_cache(maxsize=8)
def bare_names_re(names: tuple[str, ...]) -> re.Pattern[str]:
    """`names` (identifiers) without `name_re`'s look-arounds: a pattern that does not start with
    one is searched for its first characters, several times faster."""
    return re.compile("|".join(sorted(map(re.escape, set(names)), key=len, reverse=True)))


def name_starts(text: str, names: tuple[str, ...], first: bool = False) -> list[int]:
    """Where `name_re(names)` matches in `text` (`first`: only the first match): a match of the
    bare names with no identifier character on either side."""
    found = []
    for m in bare_names_re(names).finditer(text):
        at, end = m.span()
        if (at == 0 or text[at - 1] not in IDENT_CHARS) and (
                end == len(text) or text[end] not in IDENT_CHARS):
            found.append(at)
            if first:
                break
    return found


def is_definition_or_field(masked: str, at: int, end: int) -> bool:
    """Whether the name at `at..end` is a `fn` definition or a field's declaration or initializer
    (`name: ..`; `name::` is a path)."""
    return bool(FN_BEFORE_RE.search(masked, max(0, at - 16), at)
                or FIELD_AFTER_RE.match(masked, end))


def uses(masked: str, names: Sequence[str]) -> list[int]:
    """Every use of `names` (and their renames): not a `fn` definition nor a field."""
    targets = rename_targets(masked)
    return [m.start() for m in name_re(names_with_aliases(masked, names)).finditer(masked)
            if not is_definition_or_field(masked, m.start(), m.end()) and m.start() not in targets]


def calls(masked: str, names: Sequence[str], method_only: bool = False) -> list[tuple[int, str]]:
    """Every call `name(..)` of `names` that is not a definition: (offset, the argument text)."""
    found = []
    pairs = brackets_of(masked)
    for m in name_re(names).finditer(masked):
        paren = CALL_AFTER_RE.match(masked, m.end())
        if paren is None or FN_BEFORE_RE.search(masked, max(0, m.start() - 16), m.start()):
            continue
        if method_only and not METHOD_BEFORE_RE.search(masked, max(0, m.start() - 64), m.start()):
            continue
        open_ = paren.end() - 1
        close = pairs.get(open_, len(masked))
        found.append((m.start(), masked[open_ + 1:close]))
    return found


def top_level_comma(args: str) -> bool:
    """Whether `args` (the text inside a call's parentheses) holds a comma outside brackets, that
    is two arguments or more (a closure's `|a, b|` counts too: an over-count is stable)."""
    depth = 0
    for c in args.rstrip().rstrip(","):
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif c == "," and depth == 0:
            return True
    return False


def impl_header_at(masked: str, at: int) -> int | None:
    """The offset of the `impl` whose header holds `at` (`impl QueryScope`, `impl Default for
    QueryScope`), not an `impl Trait` type of a signature: no `{`, `}` or `;` lies between them,
    and only attributes (or `unsafe`) lie between the item before and the `impl`."""
    stop = max(masked.rfind("{", 0, at), masked.rfind("}", 0, at), masked.rfind(";", 0, at))
    for m in IMPL_RE.finditer(masked, stop + 1, at):
        before = UNSAFE_AT_END_RE.sub("", masked[stop + 1:m.start()]).strip()
        if not before or before.endswith("]"):
            return m.start()
    return None


def impl_bodies(masked: str, types: Sequence[str]) -> list[tuple[int, int]]:
    """The bodies (`{`..`}`) of the `impl` items whose header names one of `types`."""
    pairs = brackets_of(masked)
    bodies = []
    for m in name_re(types).finditer(masked):
        if impl_header_at(masked, m.start()) is None:
            continue
        open_ = masked.find("{", m.end())
        if open_ >= 0 and open_ in pairs and (open_, pairs[open_]) not in bodies:
            bodies.append((open_, pairs[open_]))
    return bodies


def self_sites(masked: str, types: Sequence[str], literal: bool,
               names: re.Pattern[str] | None = None) -> list[int]:
    """`Self::name` (`name` matching `names`, any without it) and, with `literal`, `Self { .. }`
    that is not a return type, inside an `impl` of one of `types`."""
    found = []
    for open_, close in impl_bodies(masked, types):
        for m in SELF_PATH_RE.finditer(masked, open_, close):
            if names is None or names.fullmatch(m.group(1)):
                found.append(m.start())
        if literal:
            for m in SELF_LITERAL_RE.finditer(masked, open_, close):
                if not RETURN_TYPE_BEFORE_RE.search(masked, max(0, m.start() - 64), m.start()):
                    found.append(m.start())
    return found


def type_paths(masked: str, types: Sequence[str], not_paths: frozenset[str] = frozenset()
               ) -> list[int]:
    """A path to an associated item of one of `types` (or a rename of it): `T::name` and
    `<T>::name`, `name` not in `not_paths`."""
    found = []
    for m in name_re(names_with_aliases(masked, types)).finditer(masked):
        head = masked[max(0, m.start() - 200):m.start()]
        path = PATH_AFTER_RE.match(masked, m.end())
        qualified = QUALIFIED_BEFORE_RE.search(head) and QUALIFIED_AFTER_RE.match(masked, m.end())
        after = path or qualified
        if after and after.group(1) not in not_paths:
            found.append(m.start())
    return found


def renames(masked: str, types: Sequence[str]) -> list[int]:
    """The renames (`use ..::T as Y`, `type Y = ..::T;`) of one of `types`."""
    return [at for _, old, at, _ in aliases_of(masked) if old in types]


@functools.lru_cache(maxsize=8)
def openers_of(masked: str) -> dict[int, int]:
    return {close: open_ for open_, close in brackets_of(masked).items()}


def claimed_elsewhere(name: str) -> bool:
    """Whether another kind than `lookup` counts the name (an owner's method of that name is not
    a `lookup` name)."""
    return name in WALK_CALLS or name in KEYS_USES or bool(REFUSAL_RE.fullmatch(name))


# The owners (`scope_owners.tsv`) and the names their blocks define.
TRAIT_RE = re.compile(rf"{NOT_IDENT_BEFORE}trait\s+({IDENT})")
FN_ITEM_RE = re.compile(rf"{NOT_IDENT_BEFORE}fn\s+({IDENT})")
VISIBILITY_RE = re.compile(r"pub\s*(?:\(\s*(crate|super|self|in\b[^()]*)\s*\))?")
ITEM_PREFIX_RE = re.compile(r"(?:pub\s*(?:\([^()]*\))?|unsafe)\s*$")
TURBOFISH_CALL_AFTER_RE = re.compile(r"\s*(?:::\s*<[^;{}]*?>\s*)?\(")
RECEIVER_BEFORE_RE = re.compile(rf"({IDENT})\s*\??\s*$")


@dataclass(frozen=True)
class OwnerData:
    """The rows of `scope_owners.tsv`."""
    owners: frozenset[str]  # owner types and traits
    not_names: frozenset[str] = frozenset()  # `not-a-site` names: never counted
    not_calls: frozenset[tuple[str, str]] = frozenset()  # `not-a-site` (receiver, name)
    not_blocks: frozenset[tuple[str, str]] = frozenset()  # `not-a-site` (file, Type): no owner
    sites: frozenset[tuple[str, str]] = frozenset()  # `site` (receiver, name) of a typed name
    typed: frozenset[str] = frozenset()  # `typed` names: counted on an owner's receivers


@dataclass(frozen=True)
class Method:
    """A `fn` of an owner's block."""
    name: str
    owner: str
    file: str  # under LOSAT/src
    line: int
    region: str | None  # the module (path under LOSAT/src) it can be called from; None: anywhere


@dataclass
class Derived:
    """The counted names of the owners, where the owners' blocks lie, and the receivers that
    hold an owner (for the `typed` names)."""
    methods: dict[str, list[Method]] = field(default_factory=dict)
    typed: dict[str, list[Method]] = field(default_factory=dict)  # the `typed` names' fns
    blocks: dict[str, list[tuple[int, int]]] = field(default_factory=dict)  # file -> spans
    # receiver -> owner -> where it is declared (`file:line`): a field, or `name()` for a
    # function that returns an owner, callable anywhere ...
    receivers: dict[str, dict[str, str]] = field(default_factory=dict)
    # ... and, per file, a parameter or a `let` of the file.
    local: dict[str, dict[str, dict[str, str]]] = field(default_factory=dict)

    def names_for(self, rel: str, typed: bool = False) -> tuple[str, ...]:
        """The counted names (`typed`: the `typed` names) that code in `rel` can call."""
        table = self.typed if typed else self.methods
        return tuple(sorted(name for name, defs in table.items()
                            if any(d.region is None or in_module(rel, d.region) for d in defs)))

    def owners_of(self, rel: str, receiver: str) -> set[str]:
        """The owners that `receiver` holds in code of `rel`."""
        return set(self.receivers.get(receiver, ())) | set(
            self.local.get(rel, {}).get(receiver, ()))


def module_of(rel: str) -> str:
    """The module path of a file under LOSAT/src (`a/b.rs`, `a/b/mod.rs` -> `a/b`; a crate root
    -> ``)."""
    path = rel[:-3] if rel.endswith(".rs") else rel
    if path.endswith("/mod"):
        path = path[:-4]
    return "" if path in ("lib", "main") else path


def in_module(rel: str, module: str) -> bool:
    return not module or rel == f"{module}.rs" or rel.startswith(f"{module}/")


def region_of(rel: str, visibility: str | None) -> str | None:
    """The module that a `fn` of this visibility in `rel` can be called from (None: anywhere)."""
    if visibility not in (None, "self", "super"):
        return None
    module = module_of(rel)
    if visibility == "super":
        module = module.rsplit("/", 1)[0] if "/" in module else ""
    return module or None


def skip_angles(text: str, i: int) -> int:
    """The offset after a `<..>` group that starts at `i` (nested `<>` paired; `->` skipped)."""
    depth = 0
    while i < len(text):
        c = text[i]
        if c == "<":
            depth += 1
        elif c == ">" and text[i - 1] != "-":
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    return i


def base_name(text: str) -> str | None:
    """The last identifier of a type's text outside `<..>` (`a::B<'r, C>` -> `B`)."""
    out, i = [], 0
    while i < len(text):
        if text[i] == "<":
            i = skip_angles(text, i)
            continue
        out.append(text[i])
        i += 1
    names = [n for n in re.findall(IDENT, "".join(out)) if n not in ("dyn", "mut", "where")]
    return names[-1] if names else None


def impl_parts(header: str) -> tuple[str | None, str | None]:
    """(trait, self type) of an impl header's text after `impl` (`<T> Tr<T> for X<T> where ..`)."""
    text = header.strip()
    if text.startswith("<"):
        text = text[skip_angles(text, 0):]
    plain, i = [], 0
    while i < len(text):  # the text with `<..>` groups blanked, to find `for` and `where`
        if text[i] == "<":
            j = skip_angles(text, i)
            plain.append(" " * (j - i))
            i = j
            continue
        plain.append(text[i])
        i += 1
    flat = "".join(plain)
    where = re.search(rf"{NOT_IDENT_BEFORE}where{NOT_IDENT_AFTER}", flat)
    if where:
        text, flat = text[:where.start()], flat[:where.start()]
    split = re.search(rf"{NOT_IDENT_BEFORE}for{NOT_IDENT_AFTER}", flat)
    if split is None:
        return None, base_name(text)
    return base_name(text[:split.start()]), base_name(text[split.end():])


def item_start(masked: str, at: int, prefix: re.Pattern[str]) -> bool:
    """Whether the keyword at `at` starts an item: only attributes or `prefix` lie between it and
    the `{`, `}` or `;` before."""
    stop = max(masked.rfind("{", 0, at), masked.rfind("}", 0, at), masked.rfind(";", 0, at))
    before = prefix.sub("", masked[stop + 1:at]).strip()
    return not before or before.endswith("]")


def owner_blocks(masked: str, owners: frozenset[str]) -> list[tuple[str, bool, int, int]]:
    """The blocks of the owners in a file: (owner, of a trait, `{` offset, `}` offset), for an
    `impl <Owner>`, an `impl <OwnerTrait> for ..` and a `trait <OwnerTrait>`."""
    pairs = brackets_of(masked)
    blocks = []
    for m in IMPL_RE.finditer(masked):
        if not item_start(masked, m.start(), UNSAFE_AT_END_RE):
            continue
        open_ = masked.find("{", m.end())
        if open_ < 0 or open_ not in pairs or ";" in masked[m.end():open_]:
            continue
        trait, self_type = impl_parts(masked[m.end():open_])
        if trait is not None and trait in owners:
            blocks.append((trait, True, open_, pairs[open_]))
        elif trait is None and self_type in owners:
            blocks.append((self_type, False, open_, pairs[open_]))
    for m in TRAIT_RE.finditer(masked):
        if m.group(1) not in owners or not item_start(masked, m.start(), ITEM_PREFIX_RE):
            continue
        open_ = masked.find("{", m.end())
        if open_ >= 0 and open_ in pairs and ";" not in masked[m.end():open_]:
            blocks.append((m.group(1), True, open_, pairs[open_]))
    return blocks


def block_fns(masked: str, open_: int, close: int) -> list[tuple[str, int, str | None]]:
    """The `fn` items at the top of a block: (name, offset, visibility: None private, `crate`,
    `super`, `self`, `in`, or `pub`)."""
    pairs = brackets_of(masked)
    nested, i = [], open_ + 1
    while (j := masked.find("{", i, close)) >= 0:
        nested.append((j, pairs.get(j, close)))
        i = pairs.get(j, close) + 1
    fns = []
    for m in FN_ITEM_RE.finditer(masked, open_ + 1, close):
        if any(a < m.start() < b for a, b in nested):
            continue
        stop = max(masked.rfind(c, open_, m.start()) for c in "{};]")
        vis = VISIBILITY_RE.search(masked, stop + 1, m.start())
        visibility = None if vis is None else (vis.group(1) or "pub").split()[0]
        fns.append((m.group(1), m.start(), visibility))
    return fns


# What holds an owner, for the `typed` names: a declaration `name: Type` (a field, a parameter, a
# `let`, a closure's parameter), a `let name = Owner::f(..)` or `Owner { .. }`, and a function
# `fn name(..) -> Type`, where the type is an owner, a reference to one, or one in a wrapper.
# The name of a declaration `name: Type` whose `:` ends before `end` (`holders` finds the `:`
# first: a pattern that starts with a character is searched for that character, several times
# faster than one that starts with a look-behind).
DECLARED_BEFORE_RE = re.compile(rf"(?<![A-Za-z0-9_'.:])({IDENT})\s*\Z")
SINGLE_COLON_RE = re.compile(r":(?<!::)(?!:)")
LET_BUILT_RE = re.compile(rf"let(?<![A-Za-z0-9_]let)\s+(?:mut\s+)?({IDENT})\s*=\s*&?\s*(?:mut\s+)?"
                          rf"(?:{IDENT}\s*::\s*)*({IDENT})\s*(?:<[^;{{}}()]*>\s*)?(?:::|\{{)")
FN_NAME_RE = re.compile(rf"fn(?<![A-Za-z0-9_]fn)\s+({IDENT})\s*")
RETURNS_RE = re.compile(r"\s*->\s*")
LIFETIME_RE = re.compile(rf"'{IDENT}\s*,?\s*")
TYPE_PREFIX_RE = re.compile(rf"^(?:&|\*\s*(?:const|mut){NOT_IDENT_AFTER}|(?:mut|dyn|impl){NOT_IDENT_AFTER}"
                            rf"|\s)+")
# The types that hold one value of their first argument (`Option<&HitLoads>`).
WRAPPERS = frozenset({"Option", "Box", "Rc", "Arc", "Cow", "RefCell", "Cell", "Mutex", "RwLock"})
STRUCT_HEADER_RE = re.compile(rf"{NOT_IDENT_BEFORE}(?:struct|union)\s+{IDENT}")
ENUM_HEADER_RE = re.compile(rf"{NOT_IDENT_BEFORE}enum\s+{IDENT}")
VARIANT_HEADER_RE = re.compile(rf"\s*(?:#\s*\[[^\]]*\]\s*)*{IDENT}\s*")


TYPE_REACH = 240  # the most characters a type's text (`type_text`) spans


def type_text(masked: str, at: int) -> str:
    """The text of a type that starts at `at`, up to the `,`, `;`, `=`, `(`, `{`, `|` or the
    closing bracket that ends it (`<..>` paired)."""
    depth, i, end = 0, at, min(len(masked), at + TYPE_REACH)
    while i < end:
        c = masked[i]
        if c == "<":
            depth += 1
        elif c == ">" and masked[i - 1] != "-":
            if depth == 0:
                break
            depth -= 1
        elif c in ",;=" and depth == 0 or c in "([{|)]}":
            break
        i += 1
    return masked[at:i]


def type_owner(text: str, owners: dict[str, str]) -> str | None:
    """The owner (`owners`: a name or rename -> the owner) that a value of the type `text`
    holds: the type, a reference to it, or a wrapper of it (`Option<&'a a::HitLoads>`)."""
    text = TYPE_PREFIX_RE.sub("", LIFETIME_RE.sub("", text)).strip()
    depth, i = 0, 0
    while i < len(text) and not (text[i] == "+" and depth == 0):
        depth += {"<": 1, ">": -1}.get(text[i], 0)
        i += 1
    text = text[:i].strip()
    angle = text.find("<")
    path = text if angle < 0 else text[:angle]
    names = re.findall(IDENT, path)
    if not names:
        return None
    if names[-1] in owners:
        return owners[names[-1]]
    if names[-1] in WRAPPERS and angle >= 0:
        inner, depth = [], 0
        for c in text[angle + 1:skip_angles(text, angle) - 1]:
            depth += {"<": 1, ">": -1}.get(c, 0)
            if c == "," and depth == 0:
                break
            inner.append(c)
        return type_owner("".join(inner), owners)
    return None


@functools.lru_cache(maxsize=8)
def openers_sorted(masked: str) -> list[int]:
    return sorted(brackets_of(masked))


def enclosing(masked: str, at: int) -> int | None:
    """The offset of the innermost bracket that holds `at`."""
    pairs, openers = brackets_of(masked), openers_sorted(masked)
    i = bisect.bisect_left(openers, at) - 1
    while i >= 0:
        if pairs[openers[i]] > at:
            return openers[i]
        i -= 1
    return None


def header_before(masked: str, open_: int, stops: str = "{};") -> str:
    return masked[max(masked.rfind(c, 0, open_) for c in stops) + 1:open_]


def is_field(masked: str, at: int) -> bool:
    """Whether the declaration at `at` is a field of a `struct`, a `union` or an enum variant."""
    open_ = enclosing(masked, at)
    if open_ is None or masked[open_] != "{":
        return False
    if STRUCT_HEADER_RE.search(header_before(masked, open_)):
        return True
    if VARIANT_HEADER_RE.fullmatch(header_before(masked, open_, "{};,")):
        outer = enclosing(masked, open_)
        return outer is not None and bool(ENUM_HEADER_RE.search(header_before(masked, outer)))
    return False


SELF_PARAM_RE = re.compile(rf"\s*(?:&\s*(?:'{IDENT}\s*)?)?(?:mut\s+)?self{NOT_IDENT_AFTER}")
IMPL_OR_TRAIT_RE = re.compile(rf"{NOT_IDENT_BEFORE}(?:impl|trait){NOT_IDENT_AFTER}")


def in_impl_or_trait(masked: str, at: int) -> bool:
    open_ = enclosing(masked, at)
    return open_ is not None and bool(IMPL_OR_TRAIT_RE.search(header_before(masked, open_)))


def holders(rel: str, source: "program_edges.SourceFile", owners: dict[str, str],
            blocks: list[tuple[str, bool, int, int]], derived: Derived) -> None:
    """Adds to `derived` the receivers of `rel` that hold an owner (module doc)."""
    masked = source.masked
    # Where an owner's name (or `Self`) starts: a type can hold an owner only if one starts within
    # its reach, so the other declarations are passed over without reading their types.
    named = name_starts(masked, tuple(sorted(owners)))
    selves = name_starts(masked, ("Self",)) if blocks else []

    def near(starts: list[int], at: int) -> bool:
        i = bisect.bisect_left(starts, at)
        return i < len(starts) and starts[i] < at + TYPE_REACH

    def add(name: str, owner: str | None, at: int, anywhere: bool) -> None:
        if owner is None or source.in_test(at):
            return
        table = derived.receivers if anywhere else derived.local.setdefault(rel, {})
        table.setdefault(name, {}).setdefault(owner, f"{CRATE}/{SRC}/{rel}:{source.line(at)}")

    for colon in SINGLE_COLON_RE.finditer(masked):
        if not near(named, colon.end()):
            continue
        owner = type_owner(type_text(masked, colon.end()), owners)
        if owner is None:
            continue
        low = max(0, colon.start() - 256)  # an identifier and blanks longer than this: from 0
        m = DECLARED_BEFORE_RE.search(masked, low, colon.start())
        if m is None and low > 0 and re.fullmatch(r"[A-Za-z0-9_]*\s*", masked[low:colon.start()]):
            m = DECLARED_BEFORE_RE.search(masked, 0, colon.start())
        if m is not None:
            add(m.group(1), owner, m.start(), is_field(masked, m.start()))
    for m in LET_BUILT_RE.finditer(masked):
        add(m.group(1), owners.get(m.group(2)), m.start(), False)
    for m in FN_NAME_RE.finditer(masked):
        open_ = m.end()
        if masked.startswith("<", open_):
            open_ = skip_angles(masked, open_)
            open_ += len(masked[open_:]) - len(masked[open_:].lstrip())
        if not masked.startswith("(", open_) or open_ not in source.pairs:
            continue
        arrow = RETURNS_RE.match(masked, source.pairs[open_] + 1)
        if arrow is None:
            continue
        within = [o for o, _, a, b in blocks if a < m.start() < b] if near(
            selves, arrow.end()) else []
        if not (near(named, arrow.end()) or within):
            continue
        returned = type_text(masked, arrow.end())
        returned = re.split(rf"{NOT_IDENT_BEFORE}where{NOT_IDENT_AFTER}", returned)[0]
        owner = type_owner(returned, {**owners, **({"Self": within[-1]} if within else {})})
        if owner is None or not (SELF_PARAM_RE.match(masked, open_ + 1)
                                 or not in_impl_or_trait(masked, m.start())):
            continue  # an associated function is called by its path (`T::new(..)`), not `new()`
        add(f"{m.group(1)}()", owner, m.start(), True)


def derive(sources: dict[str, "program_edges.SourceFile"], data: OwnerData) -> Derived:
    """The counted names of the owners' blocks in `sources` (file under LOSAT/src -> file), the
    blocks of every owner by file, and the receivers that hold an owner; a block or a
    declaration in test code is left out."""
    derived = Derived()
    owners = tuple(sorted(data.owners))
    for rel, source in sorted(sources.items()):
        if not owners or not name_starts(source.masked, owners, first=True):
            continue
        blocks = [b for b in owner_blocks(source.masked, data.owners)
                  if not source.in_test(b[2]) and (rel, b[0]) not in data.not_blocks]
        for owner, of_trait, open_, close in blocks:
            derived.blocks.setdefault(rel, []).append((open_, close + 1))
            for name, at, visibility in block_fns(source.masked, open_, close):
                if claimed_elsewhere(name) or name in data.not_names:
                    continue
                region = None if of_trait else region_of(rel, visibility)
                table = derived.typed if name in data.typed else derived.methods
                table.setdefault(name, []).append(
                    Method(name, owner, rel, source.line(at), region))
        renamed = {new: old for new, old, _, _ in aliases_of(source.masked) if old in data.owners}
        holders(rel, source, {**{o: o for o in data.owners}, **renamed}, blocks, derived)
    return derived


@dataclass(frozen=True)
class Context:
    """What a kind needs besides a file's masked text."""
    rel: str = ""
    data: OwnerData = OwnerData(frozenset())
    derived: Derived = field(default_factory=Derived)

    def in_owner_block(self, at: int) -> bool:
        return any(a <= at < b for a, b in self.derived.blocks.get(self.rel, ()))


def receiver(masked: str, dot: int) -> str:
    """The receiver of a method call whose `.` is at `dot`: the identifier before it, `name()` for
    a call's result, or `` (another expression)."""
    head = masked[max(0, dot - 200):dot].rstrip()
    if head.endswith("?"):
        head = head[:-1].rstrip()
    suffix = ""
    if head.endswith(")"):
        close = max(0, dot - 200) + len(head) - 1
        opening = openers_of(masked).get(close)
        if opening is None:
            return ""
        head, suffix = masked[max(0, opening - 200):opening].rstrip(), "()"
    m = RECEIVER_BEFORE_RE.search(head)
    return f"{m.group(1)}{suffix}" if m else ""


# The owners whose paths other kinds count (`HitLoads::of_noted` is a `scope_walk` site).
PATHS_ELSEWHERE = frozenset(WALK_TYPES + QUERY_INDEX_TYPES + KEYS_TYPES)


@functools.lru_cache(maxsize=64)
def method_call_re(names: tuple[str, ...]) -> re.Pattern[str]:
    """`.name(..)` or `.name::<..>(..)` of `names` (group 1: the name); not `..name` (a range).
    The `.` leads the pattern, the look back for a second `.` follows it: a pattern that starts
    with a character is searched for that character first, several times faster."""
    return re.compile(rf"\.(?<!\.\.)\s*({name_re(names).pattern}){TURBOFISH_CALL_AFTER_RE.pattern}")


# A `typed` call in the unmasked text, to choose the files to mask (`read_sources`): what lies
# between a call's parts may be a comment there (`x. // ..` then `of(`), so the pattern takes one
# where `method_call_re` takes blanks, and only asks for a `(` or a `::` after the name.
RAW_GAP = r"(?:\s|//[^\n]*\n|/\*(?:[^*]|\*(?!/))*\*/)*"
RAW_MARK_RE = re.compile(r"[\"']|/[/*]|\*/")  # where a literal or a comment may start or end
RAW_SCAN_RE = re.compile(r"[()\[\]{}\"']|/[/*]|\*/")
COMMENT_LINE_RE = re.compile(r"[ \t]*//")


@functools.lru_cache(maxsize=8)
def raw_call_re(names: tuple[str, ...]) -> re.Pattern[str]:
    return re.compile(rf"\.(?<!\.\.){RAW_GAP}{name_re(names).pattern}{RAW_GAP}(?:\(|::)")


def raw_word(text: str, end: int, suffix: str) -> str | None:
    """`receiver`'s identifier before `end` read in the unmasked text, with `suffix`; `` for
    none; None when a comment or a literal may lie between it and `end` or hold it (the masked
    text could then give another receiver)."""
    low = max(0, end - 200)
    head = text[low:end].rstrip()
    m = RECEIVER_BEFORE_RE.search(head)
    first = low + (m.start(1) if m else len(head) - 1)
    line = text.rfind("\n", 0, first) + 1
    if RAW_MARK_RE.search(text, max(0, first - 1), end) or "//" in text[line:first]:
        return None
    return f"{m.group(1)}{suffix}" if m else ""


def raw_receiver(text: str, dot: int) -> str | None:
    """`receiver` of the call whose `.` is at `dot`, read in the unmasked text; None when a
    comment or a literal may stand in the way. Where it gives a name, `receiver` on the masked
    text gives the same: the characters it reads are code in both."""
    low = max(0, dot - 200)
    head = text[low:dot].rstrip()
    if head.endswith("?"):
        head = head[:-1].rstrip()
    if not head.endswith(")"):
        return raw_word(text, dot, "")
    close = low + len(head) - 1
    depth, stop = 0, close + 1
    while stop > 0:  # back to the bracket that opens it, a chunk at a time
        start = max(0, stop - 4096)
        for token in reversed(list(RAW_SCAN_RE.finditer(text, start, stop))):
            if len(token.group()) > 1 or token.group() in "\"'":
                return None
            depth += 1 if token.group() in ")]}" else -1
            if depth == 0:
                return raw_word(text, token.start(), "()")
        stop = start
    return ""


def raw_typed_call(text: str, names: tuple[str, ...], receivers: frozenset[str]) -> bool:
    """Whether `text` (unmasked) may call one of the `typed` `names` on one of `receivers`: a
    call whose receiver `raw_receiver` cannot read counts; a `.` after a `//` that starts its
    line, with no quote or comment mark between, does not (if the line is code, the `.` is in
    that comment; else it is in a comment or a string begun above that has not ended)."""
    for m in raw_call_re(names).finditer(text):
        line = text.rfind("\n", 0, m.start()) + 1
        comment = COMMENT_LINE_RE.match(text, line, m.start())
        if comment is not None and not RAW_MARK_RE.search(text, comment.end(), m.start()):
            continue
        receiver_ = raw_receiver(text, m.start())
        if receiver_ is None or receiver_ in receivers:
            return True
    return False


@functools.lru_cache(maxsize=64)
def owner_path_re(owners: tuple[str, ...], names: tuple[str, ...]) -> re.Pattern[str]:
    """A path through an owner to one of `names` (group 1): `Owner::name`, `Owner<T>::name`,
    `<T as Owner>::name` and `<Owner>::name`."""
    return re.compile(rf"{name_re(owners).pattern}\s*(?:<[^<>;{{}}]*>)?\s*>?\s*::\s*"
                      rf"({name_re(names).pattern})")


def lookup_sites(masked: str, ctx: Context = Context()) -> list[int]:
    found = set(uses(masked, FREE_LOOKUPS))
    names = ctx.derived.names_for(ctx.rel)
    if names:
        for m in method_call_re(names).finditer(masked):
            if (receiver(masked, m.start()), m.group(1)) not in ctx.data.not_calls:
                found.add(m.start(1))
        path_owners = tuple(sorted(n for n in names_with_aliases(masked, sorted(ctx.data.owners))
                                   if n not in PATHS_ELSEWHERE and not n.endswith(INDEX_SUFFIX)))
        if path_owners:
            found.update(m.start(1) for m in owner_path_re(path_owners, names).finditer(masked))
    typed = ctx.derived.names_for(ctx.rel, typed=True)
    if typed:
        for m in method_call_re(typed).finditer(masked):
            call = (receiver(masked, m.start()), m.group(1))
            if call in ctx.data.not_calls:
                continue
            held = ctx.derived.owners_of(ctx.rel, call[0])
            if call in ctx.data.sites or any(
                    d.owner in held and (d.region is None or in_module(ctx.rel, d.region))
                    for d in ctx.derived.typed[call[1]]):
                found.add(m.start(1))
    return [at for at in found if not ctx.in_owner_block(at)]


CALL_ENTRY_RE = re.compile(rf"({IDENT}(?:\(\))?)\.({IDENT})")
BLOCK_ENTRY_RE = re.compile(rf"([A-Za-z0-9_/]+\.rs):({IDENT})")


@dataclass(frozen=True)
class OwnerRow:
    entry: str
    name: str
    case: str


def parse_owners(text: str, where: str) -> tuple[OwnerData, list[OwnerRow]]:
    """The rows of `scope_owners.tsv` (`entry<TAB>name<TAB>reason<TAB>case`): `owner Type`,
    `typed name`, `not-a-site name`, `not-a-site receiver.name`, `not-a-site file.rs:Type` and
    `site receiver.name`; `case` is `-` or the pull request or branch that adds the row."""
    owners, typed, not_names, not_calls, not_blocks, sites = set(), set(), set(), set(), set(), set()
    rows = [(n, line.split("\t")) for n, line in enumerate(text.splitlines(), start=1)
            if line.strip() and not line.startswith("#")]
    if not rows or tuple(rows[0][1]) != OWNERS_HEADER:
        raise ValueError(
            f"{where}: the first row must be the header `{'<TAB>'.join(OWNERS_HEADER)}`")
    parsed, seen = [], set()
    for number, cells in rows[1:]:
        entry, name = (cells + ["", ""])[:2]
        ok = (len(cells) == 4 and cells[2].strip()
              and (cells[3] == NO_CASE or OWNER_CASE_RE.fullmatch(cells[3])))
        call, block = CALL_ENTRY_RE.fullmatch(name), BLOCK_ENTRY_RE.fullmatch(name)
        if ok and entry in (OWNER, TYPED) and re.fullmatch(IDENT, name):
            (owners if entry == OWNER else typed).add(name)
        elif ok and entry == NOT_A_SITE and re.fullmatch(IDENT, name):
            not_names.add(name)
        elif ok and entry in (NOT_A_SITE, SITE) and call:
            (not_calls if entry == NOT_A_SITE else sites).add((call.group(1), call.group(2)))
        elif ok and entry == NOT_A_SITE and block:
            not_blocks.add((block.group(1), block.group(2)))
        else:
            raise ValueError(
                f"{where}:{number}: want `{OWNER}<TAB>Type`, `{TYPED}<TAB>name`, "
                f"`{NOT_A_SITE}<TAB>name`, `{NOT_A_SITE}<TAB>receiver.name`, "
                f"`{NOT_A_SITE}<TAB>file.rs:Type` or `{SITE}<TAB>receiver.name`, each with a "
                f"reason and a case (`{NO_CASE}`, or the pull request or branch that adds the "
                f"row: `#<number>` or `<branch>`)")
        if (entry, name) in seen:
            raise ValueError(f"{where}:{number}: {entry} {name} is listed twice")
        seen.add((entry, name))
        parsed.append(OwnerRow(entry, name, cells[3]))
    stray = sorted(f"{r}.{n}" for r, n in sites if n not in typed)
    if stray:
        raise ValueError(f"{where}: `{SITE}` rows of a name that no `{TYPED}` row names: "
                         f"{', '.join(stray)} (a name not listed counts on every receiver)")
    both = sorted(typed & not_names)
    if both:
        raise ValueError(f"{where}: both `{TYPED}` and `{NOT_A_SITE}`: {', '.join(both)}")
    return OwnerData(frozenset(owners), frozenset(not_names), frozenset(not_calls),
                     frozenset(not_blocks), frozenset(sites), frozenset(typed)), parsed


def load_owners(path: Path) -> OwnerData:
    return parse_owners(path.read_text(encoding="utf-8"), str(path))[0]


def literals(masked: str, types: Sequence[str], definitions: bool) -> list[int]:
    """Struct literals `T { .. }` of one of `types` (or a rename): not a return type `-> T {`,
    and, unless `definitions`, not `struct T {` or an `impl .. T {` header."""
    found = []
    for m in name_re(names_with_aliases(masked, types)).finditer(masked):
        if not LITERAL_AFTER_RE.match(masked, m.end()):
            continue
        head = masked[max(0, m.start() - 200):m.start()]
        prefix = PATH_PREFIX_BEFORE_RE.search(head)
        before = head[:prefix.start()] if prefix else head
        if RETURN_TYPE_BEFORE_RE.search(before):
            continue
        if not definitions and (DEFINITION_BEFORE_RE.search(before)
                                or impl_header_at(masked, m.start()) is not None):
            continue
        found.append(m.start())
    return found


def subject_keys_sites(masked: str, ctx: Context | None = None) -> list[int]:
    return (uses(masked, KEYS_USES) + type_paths(masked, KEYS_TYPES)
            + literals(masked, KEYS_TYPES, definitions=False))


def refusal_sites(masked: str, ctx: Context | None = None) -> list[int]:
    targets = rename_targets(masked)
    renamed = [new for new, old, _, _ in aliases_of(masked) if REFUSAL_RE.fullmatch(old)]
    found = [m.start() for m in REFUSAL_RE.finditer(masked)]
    found += [m.start() for m in name_re(renamed).finditer(masked)] if renamed else []
    return [at for at in found if at not in targets]


NOT_A_WALK = frozenset({"default"})
# The functions of `ScopeWalk`, `HitLoads` and `RunLoads` that start a walk, as `Self::name` in
# their own `impl` (their other `Self::` calls are the walk's helpers).
WALK_STARTS_RE = re.compile(r"new|of|of_[A-Za-z0-9_]+|after")


def scope_walk_sites(masked: str, ctx: Context | None = None) -> list[int]:
    found = type_paths(masked, WALK_TYPES, NOT_A_WALK) + renames(masked, WALK_TYPES)
    found += self_sites(masked, WALK_TYPES, literal=False, names=WALK_STARTS_RE)
    found += [at for at, args in calls(masked, WALK_CALLS, method_only=True)
              if top_level_comma(args)]
    return found


def scope_index_sites(masked: str, ctx: Context | None = None) -> list[int]:
    index = re.compile(rf"{NOT_IDENT_BEFORE}[A-Za-z0-9_]*{INDEX_SUFFIX}{NOT_IDENT_AFTER}")
    found = [m.start() for m in index.finditer(masked)]
    renamed = [new for new, old, _, _ in aliases_of(masked) if old.endswith(INDEX_SUFFIX)]
    if renamed:
        targets = rename_targets(masked)
        found += [m.start() for m in name_re(renamed).finditer(masked)
                  if m.start() not in targets]
    return found


def query_index_new_sites(masked: str, ctx: Context | None = None) -> list[int]:
    """The offsets where a `QueryScope` or `QueryIndex` is built by its name (module doc)."""
    names = names_with_aliases(masked, QUERY_INDEX_TYPES)
    found = set(type_paths(masked, QUERY_INDEX_TYPES) + renames(masked, QUERY_INDEX_TYPES)
                + literals(masked, QUERY_INDEX_TYPES, definitions=True)
                + self_sites(masked, QUERY_INDEX_TYPES, literal=True))
    for m in name_re(names).finditer(masked):
        head = masked[max(0, m.start() - 200):m.start()]
        prefix = PATH_PREFIX_BEFORE_RE.search(head)
        before = head[:prefix.start()] if prefix else head
        if TURBOFISH_BEFORE_RE.search(before) or impl_header_at(masked, m.start()) is not None:
            found.add(m.start())
    for m in QUERY_INDEX_BUILDER_RE.finditer(masked):
        if not is_definition_or_field(masked, m.start(), m.end()):
            found.add(m.start())
    return sorted(found)


@dataclass(frozen=True)
class Kind:
    name: str
    sites: Callable[[str, Context], list[int]]  # offsets in the masked text of a file
    skips: tuple[str, ...] = ()  # files (under LOSAT/src) where the kind is not counted


KINDS = (
    Kind("lookup", lookup_sites, skips=(INDEX_OWNER,)),
    Kind("subject_keys", subject_keys_sites),
    Kind("query_refusal", refusal_sites),
    Kind("scope_walk", scope_walk_sites),
    Kind("scope_index", scope_index_sites),
    Kind("query_index_new", query_index_new_sites, skips=(QUERY_SCOPE_OWNER, INDEX_OWNER)),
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


def read_sources(root: Path, data: OwnerData
                 ) -> tuple[dict[str, "program_edges.SourceFile"], Derived]:
    """The counted files (under LOSAT/src; not test files, not the module `scope`) whose text
    holds a name of a kind, an owner or a call of an owner's counted name, or may call a `typed`
    name on a receiver that holds an owner (`raw_typed_call`), masked; and the owners' counted
    names."""
    crate = root / CRATE
    if not (crate / SRC / "lib.rs").is_file():
        raise ValueError(f"{crate / SRC}: no lib.rs (is --root the repository root?)")
    files = source_files(crate)
    tests = test_files(crate, files)
    texts = {}
    for path in sorted(files):
        rel = path[len(SRC) + 1:]
        if not path.endswith(".rs") or path in tests or in_scope_module(rel):
            continue
        try:
            texts[rel] = (crate / path).read_text(encoding="utf-8")
        except UnicodeDecodeError as error:
            raise ValueError(f"{crate / path}: not UTF-8 ({error.reason} at byte {error.start})")
    owners = tuple(sorted(data.owners))
    owner_files = {rel: program_edges.SourceFile(rel, text) for rel, text in texts.items()
                   if owners and name_starts(text, owners, first=True)}
    derived = derive(owner_files, data)
    words = STATIC_NAMES + owners
    calls_of = [rf"\.\s*{name_re(sorted(derived.methods)).pattern}"] if derived.methods else []
    candidate = re.compile("|".join([*map(re.escape, words), *calls_of]))
    # A `typed` name called on a field or a function's result that holds an owner (a parameter
    # or a `let` that holds one is declared in a file that names the owner, one of `owner_files`).
    typed = tuple(sorted(derived.typed))
    held = frozenset(derived.receivers) | frozenset(r for r, _ in data.sites)
    sources = {rel: owner_files.get(rel) or program_edges.SourceFile(rel, text)
               for rel, text in texts.items() if rel in owner_files or candidate.search(text)
               or typed and held and raw_typed_call(text, typed, held)}
    return sources, derived


def find_sites(root: Path, data: OwnerData
               ) -> tuple[dict[tuple[str, str], list[int]], Derived]:
    """(repository-relative file, kind) -> the lines of its sites, for each file and kind with
    one; and the owners' counted names."""
    sources, derived = read_sources(root, data)
    found: dict[tuple[str, str], list[int]] = {}
    for rel, source in sorted(sources.items()):
        ctx = Context(rel, data, derived)
        for kind in KINDS:
            if rel in kind.skips:
                continue
            at = sorted(set(kind.sites(source.masked, ctx)))
            lines = [source.line(a) for a in at if not source.in_test(a)]
            if lines:
                found[(f"{CRATE}/{SRC}/{rel}", kind.name)] = lines
    return found, derived


@dataclass(frozen=True)
class Row:
    count: int
    case: str


def growth_of(text: str, where: str) -> str:
    """The growth line of a list: `open-until-C5` or `closed`."""
    growth = [m.group(1) for line in text.splitlines() if (m := GROWTH_RE.match(line))]
    if len(growth) != 1 or growth[0] not in (GROWTH_OPEN, GROWTH_CLOSED):
        raise ValueError(f"{where}: want one line `# growth: {GROWTH_OPEN}` or "
                         f"`# growth: {GROWTH_CLOSED}`")
    return growth[0]


def table_rows(text: str) -> list[tuple[int, list[str]]]:
    """The rows of a tab-separated table (line number, cells), header first; `#` lines left out."""
    return [(number, line.split("\t")) for number, line in enumerate(text.splitlines(), start=1)
            if line.strip() and not line.startswith("#")]


def parse_listed(text: str, where: str) -> tuple[str, dict[tuple[str, str], Row]]:
    """The growth line (`open-until-C5` or `closed`) and the rows of a list: (file, kind) ->
    row."""
    growth = growth_of(text, where)
    rows = table_rows(text)
    if not rows or tuple(rows[0][1]) != LIST_HEADER:
        raise ValueError(f"{where}: the first row must be the header `{'<TAB>'.join(LIST_HEADER)}`")
    listed: dict[tuple[str, str], Row] = {}
    for number, cells in rows[1:]:
        if (len(cells) != 4 or not cells[0] or cells[1] not in KIND_NAMES
                or not cells[2].isdigit() or int(cells[2]) < 1 or not case_ok(cells[3])):
            raise ValueError(
                f"{where}:{number}: want `file<TAB>kind<TAB>count<TAB>case` with kind one of "
                f"{', '.join(KIND_NAMES)}, a count of 1 or more and a case: `{NO_CASE}`, or the "
                f"frozen fixture row and the pull request or branch, `<row> #<number>` or "
                f"`<row> <branch>` (a branch has a `/`; several joined by `{CASE_SEPARATOR}`)"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{where}:{number}: {cells[0]} {cells[1]} is listed twice")
        listed[key] = Row(int(cells[2]), cells[3])
    return growth, listed


def case_ok(case: str) -> bool:
    return case == NO_CASE or all(CASE_RE.fullmatch(c) for c in case.split(CASE_SEPARATOR))


def columns(text: str, where: str, names: Sequence[str]) -> list[dict[str, str]]:
    """The rows of a table at the base, read by the names of its header's columns (`names` must
    be among them), so that a pull request that changes a table's format still reads its base."""
    rows = table_rows(text)
    header = rows[0][1] if rows else []
    if not set(names) <= set(header):
        raise ValueError(f"{where}: no header with the columns {', '.join(names)}")
    return [dict(zip(header, cells)) for _, cells in rows[1:]]


def git(root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True,
                          encoding="utf-8", check=False)


def shown_at(root: Path, base: str, path: str) -> str | None:
    """The text of `path` at the commit `base` (None: not in that commit)."""
    shown = git(root, "show", f"{base}:{path}")
    if shown.returncode != 0:
        if git(root, "cat-file", "-e", f"{base}:{path}").returncode != 0:
            return None
        raise ValueError(f"base {base}: {path} could not be read: {shown.stderr.strip()}")
    return shown.stdout


@dataclass(frozen=True)
class Base:
    """The list and the owners' table at the pull request's base."""
    growth: str
    listed: dict[tuple[str, str], Row]
    owner_rows: frozenset[tuple[str, str]] | None  # (entry, name); None: no table there


def read_base(root: Path, base: str) -> Base | None:
    """The list and the owners' table at the commit `base` (None: the list is not in that
    commit, as in the pull request that adds it). Read by their columns' names; a row of the
    list whose count is not a number is left out (0 there)."""
    if git(root, "cat-file", "-e", f"{base}^{{commit}}").returncode != 0:
        raise ValueError(f"base {base}: no such commit in {root} (fetch it first)")
    text = shown_at(root, base, LIST_PATH)
    if text is None:
        return None
    where = f"{base}:{LIST_PATH}"
    listed = {(row["file"], row["kind"]): Row(int(row["count"]), row.get("case") or NO_CASE)
              for row in columns(text, where, ("file", "kind", "count"))
              if row["count"].isdigit()}
    owners = shown_at(root, base, OWNERS_PATH)
    owner_rows = None if owners is None else frozenset(
        (row["entry"], row["name"])
        for row in columns(owners, f"{base}:{OWNERS_PATH}", ("entry", "name")))
    return Base(growth_of(text, where), listed, owner_rows)


def totals(listed: dict[tuple[str, str], Row]) -> dict[str, int]:
    out: dict[str, int] = {}
    for (_, kind), row in listed.items():
        out[kind] = out.get(kind, 0) + row.count
    return out


def evaluate(
    found: dict[tuple[str, str], list[int]], listed: dict[tuple[str, str], Row], growth: str,
    base: dict[tuple[str, str], Row] | None,
) -> tuple[list[tuple[str, str]], list[tuple[str, str]], list[tuple[str, str]]]:
    """(unexpected, raised, stale): the (file, kind) counted above its row (or not listed); the
    rows above their count at the base, in a kind whose total rose above the base's (a site
    that only moved to another file keeps the total), that the growth line does not allow
    (without a case of their own while open, any when closed); the rows counted below."""
    unexpected = sorted(key for key, lines in found.items()
                        if len(lines) > (listed[key].count if key in listed else 0))
    raised = []
    if base is not None:
        now, before_all = totals(listed), totals(base)
        for key, row in sorted(listed.items()):
            before = base.get(key)
            if row.count <= (before.count if before else 0) or now[key[1]] <= before_all.get(
                    key[1], 0):
                continue
            if growth == GROWTH_CLOSED or row.case == NO_CASE or (before and row.case == before.case):
                raised.append(key)
    stale = sorted(key for key, row in listed.items() if len(found.get(key, ())) < row.count)
    return unexpected, raised, stale


def narrowed(rows: Sequence[OwnerRow], at_base: frozenset[tuple[str, str]], growth: str
             ) -> list[tuple[str, str, str]]:
    """The rows of the owners' table that take sites out of the count against its rows at the
    base, as (`added` or `removed`, entry, name): an added `not-a-site` row, an added `typed` row
    (not when it replaces the base's `not-a-site` row of the name), each without a case of its
    own while open, any when closed; and a removed `owner` or `site` row (a row that matches
    nothing may stay)."""
    now = {(row.entry, row.name) for row in rows}
    found = []
    for row in rows:
        if (row.entry, row.name) in at_base or not (
                row.entry == NOT_A_SITE
                or row.entry == TYPED and (NOT_A_SITE, row.name) not in at_base):
            continue
        if growth == GROWTH_CLOSED or row.case == NO_CASE:
            found.append(("added", row.entry, row.name))
    found += [("removed", entry, name) for entry, name in sorted(at_base)
              if entry in (OWNER, SITE) and (entry, name) not in now]
    return found


def sites(n: int) -> str:
    return f"{n} site" if n == 1 else f"{n} sites"


def print_list(found: dict[tuple[str, str], list[int]]) -> None:
    print("\t".join(("file", "kind", "count", "lines")))
    for (file, kind), lines in sorted(found.items()):
        print(f"{file}\t{kind}\t{len(lines)}\t{','.join(map(str, lines))}")


def print_names(derived: Derived) -> None:
    """Each counted name of the owners (where it is defined, where it can be called from, on
    which receivers), then each receiver that holds an owner (for the `typed` names)."""
    print("\t".join(("name", "defined", "callable", "receivers")))
    for typed, table in ((False, derived.methods), (True, derived.typed)):
        for name, defs in sorted(table.items()):
            where = " ".join(f"{d.owner}@{CRATE}/{SRC}/{d.file}:{d.line}" for d in defs)
            regions = sorted({d.region or "*" for d in defs})
            print(f"{name}\t{where}\t{','.join(regions)}\t{TYPED if typed else '*'}")
    print("\t".join(("receiver", "holds", "declared", "callable")))
    held = [(name, "*", owners) for name, owners in derived.receivers.items()]
    held += [(name, f"{CRATE}/{SRC}/{rel}", owners) for rel, table in derived.local.items()
             for name, owners in table.items()]
    for name, where, owners in sorted(held):
        for owner, declared in sorted(owners.items()):
            print(f"{name}\t{owner}\t{declared}\t{where}")


CLOSED_FIX = ("growth is closed: remove the new site (decide it at a listed site or in "
              "LOSAT/src/scope/), or ask line DBID")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--sites", type=Path, help=f"default: <root>/{LIST_PATH}")
    parser.add_argument("--owners", type=Path, help=f"default: <root>/{OWNERS_PATH}")
    parser.add_argument("--base", default="",
                        help="the commit whose list and owners' table the pull request's are "
                             "compared with (a pull request's base); empty: compare the tree "
                             "with the list only")
    parser.add_argument("--list", action="store_true",
                        help="print every counted file and kind with its count and lines")
    parser.add_argument("--names", action="store_true",
                        help="print the counted names of the owners and where they are defined, "
                             "and the receivers that hold an owner")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    list_path = args.sites or root / LIST_PATH
    owners_path = args.owners or root / OWNERS_PATH
    try:
        data, owner_rows = parse_owners(owners_path.read_text(encoding="utf-8"), str(owners_path))
        found, derived = find_sites(root, data)
        if args.list or args.names:
            (print_list(found) if args.list else print_names(derived))
            return 0
        growth, listed = parse_listed(list_path.read_text(encoding="utf-8"), str(list_path))
        at_base = read_base(root, args.base) if args.base else None
        if at_base and at_base.growth == GROWTH_CLOSED:
            growth = GROWTH_CLOSED  # a pull request cannot reopen growth for itself
    except (OSError, ValueError, tomllib.TOMLDecodeError) as error:
        print(f"scope-site ratchet error: {error}", file=sys.stderr)
        return 2
    base = at_base.listed if at_base else None
    unexpected, raised, stale = evaluate(found, listed, growth, base)
    changed = (narrowed(owner_rows, at_base.owner_rows, growth)
               if at_base and at_base.owner_rows is not None else [])
    name, owners_name = list_path.name, owners_path.name
    for key in unexpected:
        lines = found[key]
        row = listed.get(key)
        if growth == GROWTH_OPEN:
            how = (f"decide it at a listed site or in LOSAT/src/scope/, or, while growth is open, "
                   f"raise its row in {name} to `{key[0]} {key[1]} {len(lines)} <row> #<number>` "
                   f"(tab-separated) naming the frozen fixture row and the pull request; if a "
                   f"call is another type's method of an owner's name, a `{NOT_A_SITE} "
                   f"receiver.name <reason> #<number>` row in {owners_name} takes it out")
        else:
            how = (f"{CLOSED_FIX} (also when a call is another type's method of an owner's name: "
                   f"a `{NOT_A_SITE}` row in {owners_name})")
        print(f"UNEXPECTED\t{key[0]}\t{key[1]}\t{sites(len(lines))}, "
              f"{row.count if row else 0} listed\tlines {','.join(map(str, lines))}\tnew site "
              f"that decides which holder a Seq-id resolves to or whether a query takes a "
              f"subject: {how}")
    now, before_all = totals(listed), totals(base or {})
    for key in raised:
        row = listed[key]
        before = base.get(key) if base else None
        why = (f"name its case in the row's `case` cell (`<row> #<number>`, the frozen fixture "
               f"row and the pull request; not the base's case)" if growth == GROWTH_OPEN
               else CLOSED_FIX)
        print(f"UNEXPECTED\t{key[0]}\t{key[1]}\trow {row.count} above its "
              f"{before.count if before else 0} at the base {args.base} ({key[1]}: "
              f"{now[key[1]]} listed, {before_all.get(key[1], 0)} at the base)\t-\t{why}")
    for change, entry, entry_name in changed:
        if change == "removed":
            what, why = f"removed, a row at the base {args.base} (the sites it counts would go " \
                "uncounted)", "keep the row (a row that matches nothing may stay), or ask line DBID"
        else:
            what = f"added, not at the base {args.base} (it takes sites out of the count)"
            why = ("name the pull request or branch that adds it in its `case` cell (`#<number>` "
                   "or `<branch>`)" if growth == GROWTH_OPEN else
                   "growth is closed: remove the row (and the site it would take out), or ask "
                   "line DBID")
        print(f"UNEXPECTED\t{OWNERS_PATH}\t{entry}\t{entry_name}: {what}\t-\t{why}")
    for key in stale:
        lines = found.get(key, [])
        row = listed[key]
        where = f"lines {','.join(map(str, lines))}" if lines else "-"
        fix = "remove the row" if not lines else f"lower the row's count to {len(lines)}"
        print(f"STALE\t{key[0]}\t{key[1]}\t{sites(len(lines))}, {row.count} listed\t{where}\t"
              f"{fix} in {name} (fewer sites are welcome; if the site only moved behind a name "
              f"that no owner defines, list that type in {owners_name} instead)")
    print(f"scope-site ratchet\tgrowth={growth}\tbase={args.base or '-'}"
          f"{'' if not args.base or base is not None else ' (no list there)'}\t"
          f"sites={sum(map(len, found.values()))}\t"
          f"listed={sum(row.count for row in listed.values())}\trows={len(listed)}\t"
          f"names={len(derived.methods) + len(derived.typed)}\t"
          f"unexpected={len(unexpected) + len(raised) + len(changed)}\tstale={len(stale)}")
    return 0 if not unexpected and not raised and not changed and not stale else 1


if __name__ == "__main__":
    raise SystemExit(main())
