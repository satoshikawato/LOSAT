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
blanked, as `check_program_edges.py` masks them). A kind is what the site does; it lists the names
that do it today and under the renames of line RG item XT, so that a rename moves a count to the
new name instead of losing it:
- `lookup`: whether the scope (the batch's queries, the queries met so far, an index of Seq-ids)
  finds a subject or a Seq-id. Every use of `has_key`, `display_found`, `surely_finds`, `spells`,
  `scope_finds` and `note_generated_find` (a call, a path, an import), not a `fn` definition nor a field's
  declaration or initializer (`has_key: ..`); a call of `finds` or `finds_keys`; a call of `found`
  whose arguments name keys (an identifier with `keys` in it: `queries.found(subject.reported_keys())`,
  `scope.found(keys)`). Not counted in `seqid/relation.rs`, whose index types answer these
  lookups: their own code is not a site.
- `subject_keys`: the keys a lookup asks with. Every use of `query_scope_keys` and `reported_keys`
  in the same way (a read of `ParsedSubject`'s cache field of that name counts: it bypasses the
  method), and a `QueryScopeKeys` or `ReportedKeys` built by a path (`ReportedKeys::of(..)`) or a
  struct literal.
- `query_refusal`: every use of `refuse_id_of_a_query`, `refuse_display_id_of_a_query`,
  `refuse_display_ids`, `hidden_by_query`, `taken_by_query` and `stop_lookup_unsure`, definitions
  included (a `fn`, a closure bound to that name, a call, a path): a new definition is a new site
  as much as a new call. A variable or field of such a name counts too.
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
type alias `type Y = ..::X;` is one site, at `X`, where the kind counts `X` there (every name of
`lookup`, `query_refusal` and `scope_index`, the types of `scope_walk` and `query_index_new`), and
every later use of `Y` in the file counts as a use of `X` (for every name above).

A kind counts the text, so it may count a site that is not one (another type's `has_key`, a
variable named `taken_by_query`): such a count is stable, and the ratchet needs only that. These
it does not see (known misses):
- a value built without naming its type (`Default::default()` or `.collect()` into a field or an
  argument of type `QueryScope`, a function that returns one);
- a `found` call whose arguments name no keys (`scope.found(k)`): the keys it asks with come from
  `reported_keys()` or `ReportedKeys::of`, which count as `subject_keys` where the keys are made,
  but the lookup itself is not seen;
- a rename made in another file (`pub use ..::X as Y` there, `Y` used here), a name that a macro
  builds, and the calls of a macro: a macro body counts once, where the macro is defined, however
  often it is called;
- a receiver's type: a lookup or walk through a method of another name (a wrapper method that
  calls `has_key` counts once, in its own body, not at its callers).

Test code is not counted:
- a file under `LOSAT/src/` that only tests read: `check_crate_test_files.py` follows the `mod x;`
  and `include!` declarations from the crate roots, and a file reached only from items under
  `#[cfg(test)]` or `#[cfg(all(test, ..))]` is a test file (these are the `*_tests.rs`, `tests.rs`,
  `tests_*.rs` and `*_tests/` files that `exclude` in LOSAT/Cargo.toml leaves out of the package);
  a file named so that the build reads counts;
- in the other files, an item, statement, field or match arm under a `cfg` that requires `test`,
  a `#[test]` fn, and a file under an inner `#![cfg(test)]` (the test spans of
  `check_program_edges.py`).
`LOSAT/tests/` and the other crates of the repository are not read: these items live in
crate-private modules, which they cannot reach. A file under `LOSAT/src/` that no declaration
reaches is counted.

`LOSAT/tests/scope_sites.tsv` lists the reviewed counts, `file<TAB>kind<TAB>count<TAB>base<TAB>case`:
`count` is the number of sites the file may have of that kind; `base` is the count reviewed when
the list was made (0 for a row added later; never above `count`; set to the count when growth
closes, else it only falls); `case` is `-`, or, for a row above its base, what the sites above it
are for: the frozen fixture row and the pull request (`<row> #<number>`). One comment line of the
list sets whether a row may rise above its base, as data (no code changes between the two):
- `# growth: open-until-C5`: until v0.2.0's cut C5 the other lines fix v0.2.0's defects
  themselves, so a pull request may add a row or raise one above its base when the row names its
  case;
- `# growth: closed` (set at C5, 2026-12-04 18:00 JST, with every row's base set to its count): no
  row may stand above its base; the counts may only fall.
The ratchet reports, one tab-separated line each with the lines of the file's sites of that kind:
- UNEXPECTED: a file and kind that are not listed, or a count above its row (a new site: decide
  it at a listed site or in `LOSAT/src/scope/`; while growth is open, a row raised for it with its
  case passes); or a row above its base without a case (growth open) or at all (growth closed).
- STALE: a count below its row (a site has gone): lower the row (and its base, if it is then
  above it), or remove it at 0. Fewer sites are welcome.

Usage: python3 LOSAT/tests/check_scope_sites.py --root .
       python3 LOSAT/tests/check_scope_sites.py --root . --list
       (`--list` prints every counted file and kind with its count and lines;
       `--list | cut -f1-3` gives the `file`, `kind` and `count` of each row)
Exit status: 0 clean, 1 findings, 2 a source file, LOSAT/Cargo.toml or the list could not be read
or the list is malformed.
"""

from __future__ import annotations

import argparse
import functools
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
INDEX_OWNER = "seqid/relation.rs"  # under LOSAT/src
LIST_HEADER = ("file", "kind", "count", "base", "case")
NO_CASE = "-"
GROWTH_RE = re.compile(r"#\s*growth:\s*(\S+)\s*$")
GROWTH_OPEN = "open-until-C5"
GROWTH_CLOSED = "closed"

IDENT = r"[A-Za-z_][A-Za-z0-9_]*"
NOT_IDENT_BEFORE = r"(?<![A-Za-z0-9_])"
NOT_IDENT_AFTER = r"(?![A-Za-z0-9_])"

# The names of each kind (see the module doc).
LOOKUP_USES = ("has_key", "display_found", "surely_finds", "spells", "scope_finds",
               "note_generated_find")
LOOKUP_CALLS = ("finds", "finds_keys")
LOOKUP_KEYED_CALLS = ("found",)
KEYS_USES = ("query_scope_keys", "reported_keys")
KEYS_TYPES = ("QueryScopeKeys", "ReportedKeys")
REFUSALS = ("refuse_id_of_a_query", "refuse_display_id_of_a_query", "refuse_display_ids",
            "hidden_by_query", "taken_by_query", "stop_lookup_unsure")
WALK_TYPES = ("ScopeWalk", "HitLoads", "RunLoads")
WALK_CALLS = ("loads", "prefetched")
INDEX_SUFFIX = "ScopeIndex"
QUERY_INDEX_TYPES = ("QueryScope", "QueryIndex")
# The functions that build a `QueryIndex` from a batch's records or ids (line RG item XT).
QUERY_INDEX_BUILDER_RE = re.compile(rf"{NOT_IDENT_BEFORE}index_of_[A-Za-z0-9_]+{NOT_IDENT_AFTER}")
# A file is read only when its text holds one of these names (most files hold none).
CANDIDATE_RE = re.compile(
    "|".join(LOOKUP_USES + LOOKUP_CALLS + LOOKUP_KEYED_CALLS + KEYS_USES + KEYS_TYPES + REFUSALS
             + WALK_TYPES + WALK_CALLS + (INDEX_SUFFIX,) + QUERY_INDEX_TYPES + ("index_of_",))
)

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
KEYS_IN_ARGS_RE = re.compile(rf"{NOT_IDENT_BEFORE}[A-Za-z0-9_]*keys{NOT_IDENT_AFTER}")
IMPL_RE = re.compile(rf"{NOT_IDENT_BEFORE}impl{NOT_IDENT_AFTER}")
UNSAFE_AT_END_RE = re.compile(rf"{NOT_IDENT_BEFORE}unsafe\s*$")
SKIPPED_DIRS = frozenset({".git", ".worktrees", "target", "node_modules"})
ALIASED = frozenset(LOOKUP_USES + KEYS_TYPES + REFUSALS + WALK_TYPES + QUERY_INDEX_TYPES)


@functools.lru_cache(maxsize=8)
def aliases_of(masked: str) -> tuple[tuple[str, str, int, int], ...]:
    """The renames that the file makes of a counted name: (new name, old name, offset of the old
    name, offset of the new name), from an import `use ..::old as new` and a type alias
    `type new = ..::old;` (and `..::old<..>;`)."""
    found = []
    for item in USE_ITEM_RE.finditer(masked):
        for m in RENAME_RE.finditer(masked, item.start(), item.end()):
            old, new = m.group(1), m.group(2)
            if (old in ALIASED or old.endswith(INDEX_SUFFIX)) and new != "_":
                found.append((new, old, m.start(1), m.start(2)))
    for m in TYPE_ALIAS_RE.finditer(masked):
        new, old = m.group(1), m.group(2)
        if old in ALIASED or old.endswith(INDEX_SUFFIX):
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


def lookup_sites(masked: str) -> list[int]:
    found = uses(masked, LOOKUP_USES)
    found += [at for at, _ in calls(masked, LOOKUP_CALLS)]
    found += [at for at, args in calls(masked, LOOKUP_KEYED_CALLS) if KEYS_IN_ARGS_RE.search(args)]
    return found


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


def subject_keys_sites(masked: str) -> list[int]:
    return (uses(masked, KEYS_USES) + type_paths(masked, KEYS_TYPES)
            + literals(masked, KEYS_TYPES, definitions=False))


def refusal_sites(masked: str) -> list[int]:
    targets = rename_targets(masked)
    return [m.start() for m in name_re(names_with_aliases(masked, REFUSALS)).finditer(masked)
            if m.start() not in targets]


NOT_A_WALK = frozenset({"default"})
# The functions of `ScopeWalk`, `HitLoads` and `RunLoads` that start a walk, as `Self::name` in
# their own `impl` (their other `Self::` calls are the walk's helpers).
WALK_STARTS_RE = re.compile(r"new|of|of_[A-Za-z0-9_]+|after")


def scope_walk_sites(masked: str) -> list[int]:
    found = type_paths(masked, WALK_TYPES, NOT_A_WALK) + renames(masked, WALK_TYPES)
    found += self_sites(masked, WALK_TYPES, literal=False, names=WALK_STARTS_RE)
    found += [at for at, args in calls(masked, WALK_CALLS, method_only=True)
              if top_level_comma(args)]
    return found


def scope_index_sites(masked: str) -> list[int]:
    index = re.compile(rf"{NOT_IDENT_BEFORE}[A-Za-z0-9_]*{INDEX_SUFFIX}{NOT_IDENT_AFTER}")
    found = [m.start() for m in index.finditer(masked)]
    renamed = [new for new, old, _, _ in aliases_of(masked) if old.endswith(INDEX_SUFFIX)]
    if renamed:
        targets = rename_targets(masked)
        found += [m.start() for m in name_re(renamed).finditer(masked)
                  if m.start() not in targets]
    return found


def query_index_new_sites(masked: str) -> list[int]:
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
    sites: Callable[[str], list[int]]  # offsets in the masked text of a file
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
        try:
            text = (crate / path).read_text(encoding="utf-8")
        except UnicodeDecodeError as error:
            raise ValueError(f"{crate / path}: not UTF-8 ({error.reason} at byte {error.start})")
        if not CANDIDATE_RE.search(text):
            continue
        source = program_edges.SourceFile(rel, text)
        for kind in KINDS:
            if rel in kind.skips:
                continue
            at = sorted(set(kind.sites(source.masked)))
            lines = [source.line(a) for a in at if not source.in_test(a)]
            if lines:
                found[(f"{CRATE}/{path}", kind.name)] = lines
    return found


@dataclass(frozen=True)
class Row:
    count: int
    base: int
    case: str


def load_listed(path: Path) -> tuple[str, dict[tuple[str, str], Row]]:
    """The growth line (`open-until-C5` or `closed`) and the rows of the list: (file, kind) ->
    row."""
    rows: list[tuple[int, list[str]]] = []
    growth: list[str] = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if line.startswith("#"):
            m = GROWTH_RE.match(line)
            if m:
                growth.append(m.group(1))
            continue
        if line.strip():
            rows.append((number, line.split("\t")))
    if len(growth) != 1 or growth[0] not in (GROWTH_OPEN, GROWTH_CLOSED):
        raise ValueError(f"{path}: want one line `# growth: {GROWTH_OPEN}` or "
                         f"`# growth: {GROWTH_CLOSED}`")
    if not rows or tuple(rows[0][1]) != LIST_HEADER:
        raise ValueError(f"{path}: the first row must be the header `{'<TAB>'.join(LIST_HEADER)}`")
    listed: dict[tuple[str, str], Row] = {}
    for number, cells in rows[1:]:
        if (len(cells) != 5 or not cells[0] or cells[1] not in KIND_NAMES
                or not cells[2].isdigit() or int(cells[2]) < 1 or not cells[3].isdigit()
                or int(cells[3]) > int(cells[2]) or not cells[4].strip()):
            raise ValueError(
                f"{path}:{number}: want `file<TAB>kind<TAB>count<TAB>base<TAB>case` with kind one "
                f"of {', '.join(KIND_NAMES)}, a count of 1 or more, a base of 0 up to the count "
                f"and a case (`{NO_CASE}` for none)"
            )
        key = (cells[0], cells[1])
        if key in listed:
            raise ValueError(f"{path}:{number}: {cells[0]} {cells[1]} is listed twice")
        listed[key] = Row(int(cells[2]), int(cells[3]), cells[4].strip())
    return growth[0], listed


def evaluate(
    found: dict[tuple[str, str], list[int]], listed: dict[tuple[str, str], Row], growth: str
) -> tuple[list[tuple[str, str]], list[tuple[str, str]], list[tuple[str, str]]]:
    """(unexpected, grown, stale): the (file, kind) counted above its row (or not listed); the
    rows above their base that the growth line does not allow (no case while open, any when
    closed); the rows counted below."""
    unexpected = sorted(key for key, lines in found.items()
                        if len(lines) > (listed[key].count if key in listed else 0))
    grown = sorted(key for key, row in listed.items() if row.count > row.base
                   and (growth == GROWTH_CLOSED or row.case == NO_CASE))
    stale = sorted(key for key, row in listed.items() if len(found.get(key, ())) < row.count)
    return unexpected, grown, stale


def sites(n: int) -> str:
    return f"{n} site" if n == 1 else f"{n} sites"


def print_list(found: dict[tuple[str, str], list[int]]) -> None:
    print("\t".join(("file", "kind", "count", "lines")))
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
        growth, listed = load_listed(list_path)
    except (OSError, ValueError, tomllib.TOMLDecodeError) as error:
        print(f"scope-site ratchet error: {error}", file=sys.stderr)
        return 2
    unexpected, grown, stale = evaluate(found, listed, growth)
    name = list_path.name
    for key in unexpected:
        lines = found[key]
        row = listed.get(key)
        if growth == GROWTH_OPEN:
            base = row.base if row else 0
            how = (f"or, while growth is open, raise its row in {name} to `{key[0]} {key[1]} "
                   f"{len(lines)} {base} <case>` (tab-separated) naming the fixture row and the "
                   f"pull request, with the reason in the pull request")
        else:
            how = f"growth is closed in {name}: the count may only fall"
        print(f"UNEXPECTED\t{key[0]}\t{key[1]}\t{sites(len(lines))}, "
              f"{row.count if row else 0} listed\tlines {','.join(map(str, lines))}\tnew site "
              f"that decides which holder a Seq-id resolves to or whether a query takes a "
              f"subject: decide it at a listed site or in LOSAT/src/scope/, {how}")
    for key in grown:
        row = listed[key]
        why = ("no case names why (set its case to the fixture row and the pull request)"
               if growth == GROWTH_OPEN else
               f"growth is closed in {name}: lower the count to {row.base} or below")
        print(f"UNEXPECTED\t{key[0]}\t{key[1]}\trow {row.count} above its base {row.base}\t-\t"
              f"{why}")
    for key in stale:
        lines = found.get(key, [])
        row = listed[key]
        where = f"lines {','.join(map(str, lines))}" if lines else "-"
        if not lines:
            fix = "remove the row"
        elif row.base > len(lines):
            fix = f"lower the row's count and base to {len(lines)}"
        else:
            fix = f"lower the row's count to {len(lines)}"
        print(f"STALE\t{key[0]}\t{key[1]}\t{sites(len(lines))}, {row.count} listed\t{where}\t"
              f"{fix} in {name} (fewer sites are welcome)")
    print(f"scope-site ratchet\tgrowth={growth}\tsites={sum(map(len, found.values()))}\t"
          f"listed={sum(row.count for row in listed.values())}\trows={len(listed)}\t"
          f"unexpected={len(unexpected) + len(grown)}\tstale={len(stale)}")
    return 0 if not unexpected and not grown and not stale else 1


if __name__ == "__main__":
    raise SystemExit(main())
