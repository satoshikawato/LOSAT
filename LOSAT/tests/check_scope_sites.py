#!/usr/bin/env python3
"""The sites that decide which holder a Seq-id resolves to: the finder of family `scope`.

No NCBI counterpart: this reads LOSAT's own code structure, not ported behavior.

NCBI answers "which holder does this Seq-id resolve to" and "does a query of the batch take this
subject" with one object, the scope (a priority-ordered list of data sources with one cache of
what each Seq-id resolved to). LOSAT holds the same facts in several places that its callers
compose: `seqid::relation::ScopeIndex` (queries and subjects of an archive), `report::db_subject`'s
`ScopeIndex`, `ScopeWalk`, `HitLoads` and `RunLoads` (database loads), and the batch's queries
(`blastinput::query_batch::QueryScope`, whose lookups line RG item XT moves to
`seqid::relation::QueryIndex`). From 2026-11-24 to 2026-12-01 about 29 pull requests fixed that one
question at about 11 separate sites, with 3 key indexes. These sites move into one module,
`LOSAT/src/scope/` (one `Scope` with one `resolve()`, line DBID, 2026-12-01). Until they have
moved, `check_owner_sites.py` counts them as its family `scope`, per file and kind, in
`LOSAT/tests/owner_sites.tsv` like every other family (its docstring has the list's rules: the
policy lines, `frozen`, the cases and the comparison with a pull request's base); this file finds
them, and `LOSAT/tests/scope_owners.tsv`, the family's own data, names the owners.

The family counts, per file under `LOSAT/src/` outside the module `scope` (`scope.rs` and
`scope/`, the family's owners) and outside test code, the sites of these kinds (the family's
keys) in the code (comments, string and char literals blanked, as `check_program_edges.py` masks
them). A kind is what the site does:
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
  the owner's type (`name: Owner`, `&Owner`, `&mut Owner`, `dyn Owner`, `impl Owner`, or the owner
  in `Option`, `Box`, `Rc`, `Arc`, `Cow`, `RefCell`, `Cell`, `Mutex` or `RwLock`): a field (of a
  struct, a union or an enum variant) or a function or method that returns one (`fn seen(&self) ->
  FoundFrom` gives `seen()`) anywhere, a parameter or a `let` (`let x: Owner`, `let x =
  Owner::f(..)`, `let x = Owner { .. }`) in its own file (`--names` prints them). Not counted: the
  code inside the owners' blocks (an owner's own code moves with it), the names that other kinds
  count (`loads`, `prefetched`, the keys and the refusals below), and what a `not-a-site` row of
  `scope_owners.tsv` takes out, each with its reason: one owner's method (`QueryIndex::finish`, a
  getter, a builder, a constructor; the same name in another owner still counts), a receiver and
  a name (`taxdb.found`, a value of another type) and a file and a type
  (`algorithm/tblastn/database.rs:CallReads`, another type of an owner's name: its blocks define no
  counted name). Every use of the free lookup functions `scope_finds`, `loaded_find` and
  `note_generated_find` (a call, a path, an import) counts too, not their definitions. Not
  counted in `seqid/relation.rs`, whose index types answer these lookups (an owner of the key
  `lookup`).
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
- `query_index_new`: outside `blastinput/query_batch.rs` and `seqid/relation.rs`, which own them
  (owners of this key), the forms that build a `QueryScope` or a `QueryIndex` by its name: a path
  into it (`QueryScope::of_shown(..)`, `QueryIndex::default()`, `<QueryScope>::default()`; a path to
  a method such as `QueryScope::has_key` counts here too), a struct literal (`QueryScope { .. }`; a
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
- a call of a `typed` name through an accessor of a wrapper (`x.borrow_mut().load(s)`,
  `x.lock().unwrap().held(..)`, `x.as_ref().unwrap().of(a, b)`, `x.clone().any()`) or on a
  parenthesized receiver (`(x).any()`): the receiver is the accessor's result, which no
  declaration names (none in the tree of 2026-12-01; a `site` row counts one);
- a method call whose `.` is followed by a comment that holds another comment
  (`x. /* a /* b */ c */ decide()`): a file that names no owner is chosen by its raw text, which
  does not pair nested comments;
- a method called by its raw identifier (`x.r#decide()`; `r#` is needed only for a keyword, and
  no `fn r#..` is in LOSAT/src on 2026-12-01);
- a call on a receiver that a `not-a-site` row names, whatever the receiver's type: the rows name
  variables, not types.
And it counts (known over-count): a `typed` name called on a variable of another type that has the
name of a receiver that holds an owner (`let mut seen = v.into_iter(); seen.any(|x| ..)` counts
because an owner's field is named `seen`): rename the variable, or take the call out with a
`not-a-site seen.any` row while the family's policy allows an added row (not once it is
shrink-only).

Test code is not counted, as `check_owner_sites.py` reads it for every family (its docstring): a
file reached only through `#[cfg(test)] mod x;`, a `*_tests.rs` or `tests.rs` that no crate root
reaches, and in the other files an item, statement, field or match arm under a `cfg` that requires
`test`, a `#[test]` fn and a file under an inner `#![cfg(test)]`. An owner block in test code
defines no counted name. `LOSAT/tests/` and the other crates of the repository are not read: these
items live in crate-private modules, which they cannot reach.

Files are named by their path under `LOSAT/src` (`seqid/relation.rs`, as `scope_owners.tsv`'s
`not-a-site file.rs:Type` rows name them), and a file under another Rust source root
(`LOSAT/core/src` once the crate is split: `source_roots.py`) by its path from the repository root
(`LOSAT/core/src/seqid/relation.rs`), so that the crate roots of the two crates stay two files. A
`fn` private to a module of the core crate can be called from that module of the core crate only.

`scope_owners.tsv` is the family's data, so `check_owner_sites.py --base <commit>` compares it with
its copy at that commit as it compares the list (`compare`): an added `not-a-site`, `owner` or
`typed` row takes sites out of the count (a `typed` row leaves its name counted only on the
receivers that hold an owner), so it names its pull request or branch in its `case` cell while the
family's policy is `reasons` and is refused once it is `shrink-only`; a removed `owner` or `site`
row is refused (a row that matches nothing may stay). A `not-a-site file.rs:Type` row at the base
whose file was renamed since then is read under the file's new path (`name_here`), as the list's
rows of a renamed file are.

Usage: python3 LOSAT/tests/check_scope_sites.py --root . [--names]
       (prints each counted name of the owners with where it is defined and can be called, then
       each receiver that holds an owner with where it is declared; the counts are
       `check_owner_sites.py --root . --list`'s `scope` rows)
Exit status: 0, or 2 when a source file or `scope_owners.tsv` could not be read or is malformed.
"""

from __future__ import annotations

import argparse
import bisect
import functools
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterator, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_program_edges as program_edges  # noqa: E402  (masking and the test spans of a file)
import source_roots  # noqa: E402  (the Rust source roots: LOSAT/src, LOSAT/core/src once split)

CRATE = "LOSAT"
SRC = "src"
SRC_PREFIX = f"{CRATE}/{SRC}/"
OWNERS_PATH = "LOSAT/tests/scope_owners.tsv"
OWNERS_HEADER = ("entry", "name", "reason", "case")
OWNER, TYPED, NOT_A_SITE, SITE = "owner", "typed", "not-a-site", "site"
NO_CASE = "-"
# The pull request (`#1830`) or the branch (`feature/rg-x7`) of a case: of a row of the owners'
# table here, and of a row of `owner_sites.tsv` (`check_owner_sites.py` reads it). A branch starts
# with a prefix that this repository's pull request branches use (every one of the 1000 pull
# requests from 2026-11-05 to 2026-12-01), then `/`, so that free text such as `N/A`, `I/O` or
# `and/or` is not read as a branch.
BRANCH_PREFIXES = ("chore", "ci", "dependabot", "deps", "docs", "feat", "feature", "fix", "perf",
                   "promote", "refactor", "sync", "test", "tests", "wip", "wqa", "ww")
PULL_RE = (rf"(?:#[0-9]+|(?:{'|'.join(BRANCH_PREFIXES)})/[A-Za-z0-9_]"
           r"(?:[A-Za-z0-9_./-]*[A-Za-z0-9_])?)")
OWNER_CASE_RE = re.compile(PULL_RE)
BRANCHES = ", ".join(f"`{prefix}/`" for prefix in BRANCH_PREFIXES)  # for the messages
SHRINK_ONLY = "shrink-only"  # `check_owner_sites.py`'s policy that takes no added row

IDENT = r"[A-Za-z_][A-Za-z0-9_]*"
NOT_IDENT_BEFORE = r"(?<![A-Za-z0-9_])"
NOT_IDENT_AFTER = r"(?![A-Za-z0-9_])"

# The names of each kind (see the module doc); `lookup`'s methods come from the owners' blocks.
FREE_LOOKUPS = ("scope_finds", "loaded_find", "note_generated_find")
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


def iter_names(masked: str, names: Sequence[str]) -> Iterator[re.Match[str]]:
    return name_re(names).finditer(masked)


def iter_types(masked: str, types: Sequence[str]) -> Iterator[re.Match[str]]:
    return name_re(names_with_aliases(masked, types)).finditer(masked)


def head_before(masked: str, at: int) -> str:
    return masked[max(0, at - 200):at]


def before_path(masked: str, at: int) -> str:
    head = head_before(masked, at)
    prefix = PATH_PREFIX_BEFORE_RE.search(head)
    return head[:prefix.start()] if prefix else head


def item_boundary(masked: str, at: int) -> int:
    return max(masked.rfind("{", 0, at), masked.rfind("}", 0, at), masked.rfind(";", 0, at))


def calls(masked: str, names: Sequence[str], method_only: bool = False) -> list[tuple[int, str]]:
    """Every call `name(..)` of `names` that is not a definition: (offset, the argument text)."""
    found = []
    pairs = brackets_of(masked)
    for m in iter_names(masked, names):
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
    stop = item_boundary(masked, at)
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
    for m in iter_types(masked, types):
        head = head_before(masked, m.start())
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
    not_methods: frozenset[tuple[str, str]] = frozenset()  # `not-a-site` (Owner, name): not counted
    not_calls: frozenset[tuple[str, str]] = frozenset()  # `not-a-site` (receiver, name)
    not_blocks: frozenset[tuple[str, str]] = frozenset()  # `not-a-site` (file, Type): no owner
    sites: frozenset[tuple[str, str]] = frozenset()  # `site` (receiver, name) of a typed name
    typed: frozenset[str] = frozenset()  # `typed` names: counted on an owner's receivers


@dataclass(frozen=True)
class Method:
    """A `fn` of an owner's block."""
    name: str
    owner: str
    file: str  # under LOSAT/src, or from the repository root under another root (`under_src`)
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
    -> ``), or of a file under another source root, as a path from the repository root
    (`LOSAT/core/src/a/b.rs` -> `LOSAT/core/src/a/b`; its crate root -> `LOSAT/core/src`)."""
    path = rel[:-3] if rel.endswith(".rs") else rel
    if path.endswith("/mod"):
        path = path[:-4]
    split = source_roots.split_path(rel)
    if split is not None and split[1] in ("lib.rs", "main.rs"):
        return split[0]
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
    stop = item_boundary(masked, at)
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
TYPE_PREFIX_RE = re.compile(rf"^(?:&|\*\s*(?:const|mut){NOT_IDENT_AFTER}"
                            rf"|(?:mut|dyn|impl){NOT_IDENT_AFTER}|\s)+")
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
        table.setdefault(name, {}).setdefault(owner, f"{repo_path(rel)}:{source.line(at)}")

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
                if claimed_elsewhere(name) or (owner, name) in data.not_methods:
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
    return (m.group(1) + suffix) if m else ""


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
METHOD_ENTRY_RE = re.compile(rf"({IDENT})::({IDENT})")
BLOCK_ENTRY_RE = re.compile(rf"([A-Za-z0-9_/]+\.rs):({IDENT})")


@dataclass(frozen=True)
class OwnerRow:
    entry: str
    name: str
    case: str


def parse_owners(text: str, where: str) -> tuple[OwnerData, list[OwnerRow]]:
    """The rows of `scope_owners.tsv` (`entry<TAB>name<TAB>reason<TAB>case`): `owner Type`,
    `typed name`, `not-a-site Owner::name`, `not-a-site receiver.name`, `not-a-site file.rs:Type`
    and `site receiver.name`; `case` is `-` or the pull request or branch that adds the row."""
    owners: set[str] = set()
    typed: set[str] = set()
    not_methods: set[tuple[str, str]] = set()
    not_calls: set[tuple[str, str]] = set()
    not_blocks: set[tuple[str, str]] = set()
    sites: set[tuple[str, str]] = set()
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
        method = METHOD_ENTRY_RE.fullmatch(name)
        if ok and entry in (OWNER, TYPED) and re.fullmatch(IDENT, name):
            (owners if entry == OWNER else typed).add(name)
        elif ok and entry == NOT_A_SITE and method:
            not_methods.add((method.group(1), method.group(2)))
        elif ok and entry in (NOT_A_SITE, SITE) and call:
            (not_calls if entry == NOT_A_SITE else sites).add((call.group(1), call.group(2)))
        elif ok and entry == NOT_A_SITE and block:
            not_blocks.add((block.group(1), block.group(2)))
        else:
            raise ValueError(
                f"{where}:{number}: want `{OWNER}<TAB>Type`, `{TYPED}<TAB>name`, "
                f"`{NOT_A_SITE}<TAB>Owner::name`, `{NOT_A_SITE}<TAB>receiver.name`, "
                f"`{NOT_A_SITE}<TAB>file.rs:Type` or `{SITE}<TAB>receiver.name`, each with a "
                f"reason and a case (`{NO_CASE}`, or the pull request or branch that adds the "
                f"row: `#<number>` or `<prefix>/<name>`, a prefix of {BRANCHES})")
        if (entry, name) in seen:
            raise ValueError(f"{where}:{number}: {entry} {name} is listed twice")
        seen.add((entry, name))
        parsed.append(OwnerRow(entry, name, cells[3]))
    unowned = sorted(f"{o}::{n}" for o, n in not_methods if o not in owners)
    if unowned:
        raise ValueError(f"{where}: `{NOT_A_SITE}` rows of a type that no `{OWNER}` row names: "
                         f"{', '.join(unowned)}")
    stray = sorted(f"{r}.{n}" for r, n in sites if n not in typed)
    if stray:
        raise ValueError(f"{where}: `{SITE}` rows of a name that no `{TYPED}` row names: "
                         f"{', '.join(stray)} (a name not listed counts on every receiver)")
    return OwnerData(frozenset(owners), frozenset(not_methods), frozenset(not_calls),
                     frozenset(not_blocks), frozenset(sites), frozenset(typed)), parsed


def load_owners(path: Path) -> OwnerData:
    return parse_owners(program_edges.read_utf8(path), str(path))[0]


def literals(masked: str, types: Sequence[str], definitions: bool) -> list[int]:
    """Struct literals `T { .. }` of one of `types` (or a rename): not a return type `-> T {`,
    and, unless `definitions`, not `struct T {` or an `impl .. T {` header."""
    found = []
    for m in iter_types(masked, types):
        if not LITERAL_AFTER_RE.match(masked, m.end()):
            continue
        before = before_path(masked, m.start())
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
    for m in iter_names(masked, names):
        before = before_path(masked, m.start())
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


KINDS = (
    Kind("lookup", lookup_sites),
    Kind("subject_keys", subject_keys_sites),
    Kind("query_refusal", refusal_sites),
    Kind("scope_walk", scope_walk_sites),
    Kind("scope_index", scope_index_sites),
    Kind("query_index_new", query_index_new_sites),
)
KIND_NAMES = tuple(kind.name for kind in KINDS)


# ---- The family's hooks in check_owner_sites.py --------------------------------------------------
# `check_owner_sites.py` walks the tree, leaves out test code and the owners (the module `scope`;
# `seqid/relation.rs` for `lookup` and `query_index_new`, `blastinput/query_batch.rs` for
# `query_index_new`) and counts; `bind` reads the owners' blocks once before its per-file loop,
# and `compare` compares `scope_owners.tsv` with its copy at a pull request's base.

# A source file as check_owner_sites.py gives it: `rel` from the repository root, `masked`,
# `pairs`, `in_test(offset)` and `line(offset)` (its `Text`).
Source = object
# A pull request's base as check_owner_sites.py gives it (its `BaseCommit`): `sha`,
# `table(path, names)`, the rows of a table at the base by its columns' names (None: not there),
# and `path_here(path)`, a path at the base as this tree names its file (a renamed file's new one).
Base = object
Code = tuple[str, str, Callable[[], Source]]  # (file from the repository root, text, loader)


def under_src(rel: str) -> str:
    """A path from the repository root as this module names the file (the module docstring)."""
    return rel[len(SRC_PREFIX):] if rel.startswith(SRC_PREFIX) else rel


def repo_path(rel: str) -> str:
    """The path from the repository root of a file as this module names it (`under_src`)."""
    return rel if source_roots.split_path(rel) is not None else SRC_PREFIX + rel


def bind(root: Path, code: Sequence[Code]
         ) -> tuple[Callable[[Source], Iterator[tuple[int, str, str]]], Callable[[str, str], bool]]:
    """The family's finder and file filter for this tree: `code` is every file the family reads
    (code, not an owner of every kind). The owners' blocks and the receivers that hold an owner
    are read once, from the files that name an owner; a file is then read when its text holds a
    name of a kind, an owner or a call of an owner's counted name, or may call a `typed` name on a
    receiver that holds an owner (`raw_typed_call`)."""
    data = load_owners(root / OWNERS_PATH)
    owners = tuple(sorted(data.owners))
    owner_files = {under_src(rel): load() for rel, text, load in code
                   if owners and name_starts(text, owners, first=True)}
    derived = derive(owner_files, data)
    words = STATIC_NAMES + owners
    # The gap after the `.` may hold a comment (`x. /* c */ decide()`), as in `raw_call_re`.
    calls_of = ([rf"\.{RAW_GAP}{name_re(sorted(derived.methods)).pattern}"]
                if derived.methods else [])
    candidate = re.compile("|".join([*map(re.escape, words), *calls_of]))
    # A `typed` name called on a field or a function's result that holds an owner (a parameter
    # or a `let` that holds one is declared in a file that names the owner, one of `owner_files`).
    typed = tuple(sorted(derived.typed))
    held = frozenset(derived.receivers) | frozenset(r for r, _ in data.sites)

    def reads(rel: str, text: str) -> bool:
        return (under_src(rel) in owner_files or candidate.search(text) is not None
                or bool(typed and held and raw_typed_call(text, typed, held)))

    def find(source: Source) -> Iterator[tuple[int, str, str]]:
        ctx = Context(under_src(source.rel), data, derived)  # type: ignore[attr-defined]
        for kind in KINDS:
            for at in sorted(set(kind.sites(source.masked, ctx))):  # type: ignore[attr-defined]
                yield at, kind.name, ""

    return find, reads


def narrowed(rows: Sequence[OwnerRow], at_base: frozenset[tuple[str, str]], policy: str
             ) -> list[tuple[str, str, str]]:
    """The rows of the owners' table that take sites out of the count against its rows at the
    base, as (`added` or `removed`, entry, name): an added `not-a-site`, `owner` (an owner's
    blocks are not counted) or `typed` row (its name then counts only on the receivers that hold
    an owner, even where the base's `not-a-site Owner::name` row leaves another owner's name
    counted on every receiver), each without a case of its own under `reasons`, any under
    `shrink-only`; and a removed `owner` or `site` row (a row that matches nothing may stay)."""
    now = {(row.entry, row.name) for row in rows}
    found = []
    for row in rows:
        if (row.entry, row.name) in at_base or row.entry not in (NOT_A_SITE, OWNER, TYPED):
            continue
        if policy == SHRINK_ONLY or row.case == NO_CASE:
            found.append(("added", row.entry, row.name))
    found += [("removed", entry, name) for entry, name in sorted(at_base)
              if entry in (OWNER, SITE) and (entry, name) not in now]
    return found


def name_here(entry: str, name: str, base: Base) -> tuple[str, str]:
    """A row of the owners' table at the base as this tree names it: a `not-a-site file.rs:Type`
    row of a file renamed since the base names the file's new path (its old path then names no
    base row: the row went with the file)."""
    block = BLOCK_ENTRY_RE.fullmatch(name)
    if entry != NOT_A_SITE or block is None:
        return entry, name
    here = base.path_here(repo_path(block.group(1)))  # type: ignore[attr-defined]
    return entry, f"{under_src(here)}:{block.group(2)}"


def compare(root: Path, base: Base, policy: str) -> tuple[list[str], list[str]]:
    """`scope_owners.tsv` against its copy at a pull request's base (read by its columns'
    names), as (findings that fail the check, notes): `narrowed`'s rows under the family's
    `policy`."""
    owners_path = root / OWNERS_PATH
    _, rows = parse_owners(program_edges.read_utf8(owners_path), str(owners_path))
    sha = base.sha  # type: ignore[attr-defined]
    table = base.table(OWNERS_PATH, ("entry", "name"))  # type: ignore[attr-defined]
    if table is None:
        return [], [f"{OWNERS_PATH} is not at the base {sha} (this pull request adds it): its "
                    "rows are not compared with the base"]
    at_base = frozenset(name_here(row.get("entry", ""), row.get("name", ""), base)
                        for row in table)
    findings = []
    for change, entry, name in narrowed(rows, at_base, policy):
        if change == "removed":
            what = (f"removed, a row at the base {sha} (the sites it counts would go "
                    "uncounted): keep the row (a row that matches nothing may stay), or ask "
                    "line DBID")
        elif policy == SHRINK_ONLY:
            what = (f"added, not at the base {sha} (it takes sites out of the count), and scope "
                    "is shrink-only: remove the row (and the site it would take out), or ask line "
                    "DBID")
        else:
            what = (f"added, not at the base {sha} (it takes sites out of the count): name the "
                    "pull request or branch that adds it in its `case` cell (`#<number>` or "
                    f"`<prefix>/<name>`, a prefix of {BRANCHES})")
        findings.append(f"{OWNERS_PATH}\t{entry} {name}\t{what}")
    return findings, []


def print_names(derived: Derived) -> None:
    """Each counted name of the owners (where it is defined, where it can be called from, on
    which receivers), then each receiver that holds an owner (for the `typed` names)."""
    print("\t".join(("name", "defined", "callable", "receivers")))
    for typed, table in ((False, derived.methods), (True, derived.typed)):
        for name, defs in sorted(table.items()):
            where = " ".join(f"{d.owner}@{repo_path(d.file)}:{d.line}" for d in defs)
            regions = sorted({d.region or "*" for d in defs})
            print(f"{name}\t{where}\t{','.join(regions)}\t{TYPED if typed else '*'}")
    print("\t".join(("receiver", "holds", "declared", "callable")))
    held = [(name, "*", owners) for name, owners in derived.receivers.items()]
    held += [(name, repo_path(rel), owners) for rel, table in derived.local.items()
             for name, owners in table.items()]
    for name, where, owners in sorted(held):
        for owner, declared in sorted(owners.items()):
            print(f"{name}\t{owner}\t{declared}\t{where}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--owners", type=Path, help=f"default: <root>/{OWNERS_PATH}")
    parser.add_argument("--names", action="store_true",
                        help="print the counted names of the owners and where they are defined, "
                             "and the receivers that hold an owner (the default)")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Prints the owners' counted names and the receivers that hold an owner, as `bind` derives
    them from the code files that `check_owner_sites.py` reads for the family."""
    args = parse_args(argv)
    root = args.root.resolve()
    owners_path = args.owners or root / OWNERS_PATH
    try:
        import check_owner_sites as owner_sites  # the walk: which files are code
        data = load_owners(owners_path)
        family = owner_sites.FAMILY_BY_NAME["scope"]
        owners = tuple(sorted(data.owners))
        files = {under_src(rel): load() for rel, text, load in owner_sites.rust_code(root)
                 if family.owned(rel) != () and owners and name_starts(text, owners, first=True)}
        print_names(derive(files, data))
    except (OSError, ValueError) as error:
        print(f"scope-site finder error: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
