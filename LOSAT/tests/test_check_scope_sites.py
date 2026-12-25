#!/usr/bin/env python3
"""Tests for the finder of family scope (`check_scope_sites.py`): its kinds, the owners' table,
`narrowed` and the names it prints. `test_check_owner_sites.py` tests the family's count, rows
and `--base` with the other families (its classes Scope and Base).

No NCBI counterpart: the checker reads LOSAT's own code structure.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).with_name("check_scope_sites.py")
SPEC = importlib.util.spec_from_file_location("scope_sites_ratchet", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
ratchet = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = ratchet
SPEC.loader.exec_module(ratchet)

HAS_KEY = "fn f(scope: &Scope, keys: &[u64]) -> bool {\n    scope.has_key(keys)\n}\n"
# The owner of `has_key` in the ratchet's trees (`owner.rs`, under LOSAT/src).
OWNER_RS = ("pub(crate) struct Scope;\nimpl Scope {\n"
            "    pub(crate) fn has_key(&self, k: &[u64]) -> bool { !k.is_empty() }\n}\n")
OWNERS_TSV = "entry\tname\treason\tcase\nowner\tScope\tthe test's owner\t-\n"

# The owners of the kind tests, in `owners.rs` (a module of the crate root) and `x/inner.rs`.
OWNERS_FILES = {
    "owners.rs": (
        "pub(crate) struct QueryScope;\n"
        "impl QueryScope {\n"
        "    pub(crate) fn has_key(&self, k: &[u64]) -> bool { self.found(k) }\n"
        "    pub(crate) fn found(&self, k: &[u64]) -> bool { !k.is_empty() }\n"
        "    pub fn display_found(&self, k: &[u64]) -> bool { self.found(k) }\n"
        "    pub(crate) fn spells(&self, t: &[u8]) -> bool { !t.is_empty() }\n"
        "    pub(crate) fn len(&self) -> usize { 0 }\n"
        "    pub(crate) fn load(&self) -> u32 { 0 }\n"
        "    fn own(&self) -> bool { true }\n"
        "}\n"
        "pub(crate) trait FindsQueries {\n"
        "    fn finds(&self, s: &S) -> bool;\n"
        "    fn surely_finds(&self, s: &S) -> bool { self.finds(s) }\n"
        "}\n"
        "impl FindsQueries for Batch {\n"
        "    fn finds(&self, s: &S) -> bool { self.hides(s) }\n"
        "    fn finds_in(&self, s: &S) -> bool { self.finds(s) }\n"
        "}\n"
        "#[cfg(test)]\nimpl QueryScope {\n    pub(crate) fn of_test(&self) -> bool { true }\n}\n"
        "fn outside(q: &QueryScope, k: &[u64]) -> bool { q.found(k) }\n"
    ),
    # A wrapper that moves a decision behind a new name in an owner's impl.
    "x/inner.rs": (
        "impl QueryScope {\n"
        "    pub(super) fn hides(&self, s: &S) -> bool { self.found(&s.keys) }\n"
        "}\n"
        "impl FoundShown {\n    pub(crate) fn conflicted(&self) -> bool { true }\n}\n"
    ),
    # The receivers that hold an owner, for its `typed` name `load`: a field, a method and a free
    # function that return one (callable anywhere); not an associated function without `self`.
    "holders.rs": (
        "pub(crate) struct Report<'a> {\n    pub(crate) seen: Option<&'a QueryScope>,\n"
        "    pub(crate) other: Vec<QueryScope>,\n}\n"
        "impl Report<'_> {\n    pub(crate) fn scope(&self) -> &QueryScope { self.seen.unwrap() }\n"
        "    pub(crate) fn fresh() -> QueryScope { QueryScope }\n}\n"
        "pub(crate) fn scope_of(r: &Report) -> &QueryScope { r.scope() }\n"
    ),
}
DATA = ratchet.OwnerData(
    owners=frozenset({"QueryScope", "FindsQueries", "FoundShown"}),
    not_methods=frozenset({("QueryScope", "len")}),
    not_calls=frozenset({("taxdb", "found")}),
    not_blocks=frozenset({("x/inner.rs", "FoundShown")}),
    typed=frozenset({"load"}),
)


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


@contextlib.contextmanager
def tmp_root():
    with tempfile.TemporaryDirectory() as tmp:
        yield Path(tmp)


def write_owners(root: Path, text: str = OWNERS_TSV) -> None:
    write(root, "LOSAT/tests/scope_owners.tsv", text)


def tree(root: Path, files: dict[str, str]) -> None:
    """A crate LOSAT/ with `files` (paths under LOSAT/src) and the owner of `has_key`."""
    write(root, "LOSAT/src/owner.rs", OWNER_RS)
    write_owners(root)
    for rel, text in files.items():
        write(root, f"LOSAT/src/{rel}", text)


def sample_tree(root: Path) -> None:
    tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})


def run(root: Path, *options: str) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = ratchet.main(["--root", str(root), *options])
    return code, out.getvalue()


def derived(data: "ratchet.OwnerData" = DATA,
            more: dict[str, str] | None = None) -> "ratchet.Derived":
    """What `derive` finds in OWNERS_FILES and `more` (file under LOSAT/src -> text)."""
    files = {**OWNERS_FILES, **(more or {})}
    return ratchet.derive({rel: ratchet.program_edges.SourceFile(rel, text)
                           for rel, text in files.items()}, data)


def count(kind: str, code: str, rel: str = "a.rs", data: "ratchet.OwnerData" = DATA) -> int:
    """The sites of `kind` in `code`, a file `rel` under LOSAT/src of a crate with the owners
    of OWNERS_FILES (the receivers that `code` declares included; a file of OWNERS_FILES keeps
    its blocks)."""
    masked = ratchet.program_edges.mask(code)
    (found,) = [k for k in ratchet.KINDS if k.name == kind]
    more = {} if rel in OWNERS_FILES else {rel: code}
    return len(set(found.sites(masked, ratchet.Context(rel, data, derived(data, more)))))


class KindTests(unittest.TestCase):
    def assertCounts(self, kind: str, cases: list[tuple[str, int]]) -> None:
        for code, n in cases:
            self.assertEqual(count(kind, code), n, code)

    def test_lookup_counts_the_calls_of_the_owners_methods(self) -> None:
        self.assertCounts("lookup", [
            ("scope.has_key(&keys.own)", 1),
            ("a.has_key(x) || b\n    .has_key(y)", 2),
            ("queries.display_found(&ids)", 1),
            ("index.surely_finds(id)", 1),
            ("if queries.spells(&id) {}", 1),
            ("if queries.finds(&subject) {}", 1),
            ("batch.finds_in(&subject)", 1),
            ("queries.found(subject.reported_keys())", 1),
            ("scope.found(k)", 1),
            ("scope?.found(k)", 1),
            ("q.found::<u8>(k)", 1),
            ("f(q).found(k)", 1),
            # A path through an owner whose paths no other kind counts.
            ("keys.iter().any(FindsQueries::finds)", 1),
            ("<Batch as FindsQueries>::surely_finds(&b, s)", 1),
            # `QueryScope::has_key` is a `query_index_new` site.
            ("keys.iter().any(QueryScope::has_key)", 0),
            ("let hit = scope_finds(&q, s);", 1),
            ("relation::note_generated_find(&mut seen, id);", 1),
            ("let find = crate::seqid::relation::loaded_find(&ids, || set.ids(), id);", 1),
            ("use crate::seqid::relation::{scope_finds, spells};", 1),
            # A name that no owner defines, a definition, a field, a longer name, a range.
            ("queries.finds_keys(k)", 0),
            ("pub(crate) fn has_key(&self, k: &[u64]) -> bool {}", 0),
            ("fn finds(&self, s: &S) -> bool {}", 0),
            ("Flags { has_key: true }", 0),
            ("db.has_key_starting_with(&d, p)", 0),
            ("let r = a..found(k);", 0),
            ("// scope.has_key(k)\nlet s = \"has_key(\";", 0),
            # A method of an owner's block in test code defines no counted name.
            ("scope.of_test()", 0),
        ])

    def test_names_are_derived_from_the_owners_impls_and_traits(self) -> None:
        names = derived()
        self.assertEqual(sorted(names.methods), [
            "display_found", "finds", "finds_in", "found", "has_key", "hides", "own", "spells",
            "surely_finds",
        ])
        # A `typed` name is kept apart: it counts only on the receivers that hold its owner.
        self.assertEqual([(m.owner, m.region) for m in names.typed["load"]],
                         [("QueryScope", None)])
        (hides,) = names.methods["hides"]
        self.assertEqual((hides.owner, hides.file, hides.line, hides.region),
                         ("QueryScope", "x/inner.rs", 2, "x"))
        self.assertEqual({m.region for m in names.methods["finds"]}, {None})
        self.assertEqual([m.region for m in names.methods["own"]], ["owners"])
        # The owner blocks of a file, not its other items.
        self.assertEqual(len(names.blocks["owners.rs"]), 3)
        self.assertEqual(len(names.blocks["x/inner.rs"]), 1)
        # A trait implemented by a new type in a new file adds its names.
        more = ratchet.derive({"y.rs": ratchet.program_edges.SourceFile(
            "y.rs", "impl FindsQueries for Shown {\n    fn hides_ordinal(&self) -> bool {}\n}\n")},
            DATA)
        self.assertEqual(sorted(more.methods), ["hides_ordinal"])

    def test_a_wrapper_in_an_owners_impl_counts_at_its_callers(self) -> None:
        # blastp's `queries.hides(..)`: the decision moved behind a new name of an owner.
        wrapped = "if queries.hides(&subject) { return; }"
        self.assertEqual(count("lookup", wrapped, "x/caller.rs"), 1)
        self.assertEqual(count("lookup", wrapped, "x.rs"), 1)
        # `pub(super)`: callable in `x` only.
        self.assertEqual(count("lookup", "queries.hides(&subject)", "a.rs"), 0)

    def test_a_private_method_counts_only_in_its_module(self) -> None:
        self.assertEqual(count("lookup", "q.own()", "owners.rs"), 1)
        self.assertEqual(count("lookup", "q.own()", "owners/deeper.rs"), 1)
        self.assertEqual(count("lookup", "q.own()", "a.rs"), 0)

    def test_the_code_inside_the_owners_blocks_is_not_counted(self) -> None:
        # `self.found(..)` in the owners' blocks; `q.found(k)` in a free fn of the same file counts.
        self.assertEqual(count("lookup", OWNERS_FILES["owners.rs"], "owners.rs"), 1)
        self.assertEqual(count("lookup", OWNERS_FILES["x/inner.rs"], "x/inner.rs"), 0)

    def test_not_a_site_rows_take_out_names_receivers_and_types(self) -> None:
        self.assertCounts("lookup", [
            # A `not-a-site` method of an owner.
            ("q.len()", 0),
            # A `not-a-site` receiver and name: another type's method of an owner's name.
            ("taxdb.found(db)", 0),
            ("taxdb.has_key(k)", 1),
            # A `not-a-site` file and type: another type of an owner's name defines no name.
            ("shown.conflicted()", 0),
        ])
        without = ratchet.OwnerData(DATA.owners, DATA.not_methods, DATA.not_calls, frozenset(),
                                    DATA.sites, DATA.typed)
        self.assertEqual(count("lookup", "shown.conflicted()", data=without), 1)

    def test_the_owners_list_is_read_and_checked(self) -> None:
        with tmp_root() as tmp:
            path = tmp / "scope_owners.tsv"
            path.write_text(
                "# comment\nentry\tname\treason\tcase\nowner\tQueryScope\tr\t-\n"
                "not-a-site\tQueryScope::len\tr\t#1830\n"
                "not-a-site\ttaxdb.found\tr\tfeature/rg-x7\n"
                "not-a-site\tx/inner.rs:FoundShown\tr\t-\ntyped\tload\tr\t-\n"
                "site\tloads.load\tr\t-\nnot-a-site\trows().found\tr\t-\n",
                encoding="utf-8")
            data = ratchet.load_owners(path)
            self.assertEqual(data.owners, {"QueryScope"})
            self.assertEqual(data.not_methods, {("QueryScope", "len")})
            self.assertEqual(data.typed, {"load"})
            self.assertEqual(data.not_calls, {("taxdb", "found"), ("rows()", "found")})
            self.assertEqual(data.not_blocks, {("x/inner.rs", "FoundShown")})
            self.assertEqual(data.sites, {("loads", "load")})
            _, rows = ratchet.parse_owners(path.read_text(encoding="utf-8"), str(path))
            self.assertEqual([(r.entry, r.name, r.case) for r in rows[1:3]],
                             [("not-a-site", "QueryScope::len", "#1830"),
                              ("not-a-site", "taxdb.found", "feature/rg-x7")])
            for bad in ("owner\tQueryScope\t-\n", "owner\tQueryScope\t \t-\n",
                        "owner\tQueryScope\tr\n", "owner\ta.b\tr\t-\n", "site\tlen\tr\t-\n",
                        "remove\tlen\tr\t-\n", "typed\tq.load\tr\t-\n",
                        # A case that is not a pull request or a branch.
                        "owner\tQueryScope\tr\tfix\n", "owner\tQueryScope\tr\t#18a\n",
                        "owner\tQueryScope\tr\tN/A\n", "owner\tQueryScope\tr\tI/O\n",
                        "owner\tQueryScope\tr\tand/or\n",
                        # A `site` row of a name that no `typed` row names.
                        "site\tq.found\tr\t-\n",
                        # A `not-a-site` name without its owner, or of a type no `owner` row
                        # names.
                        "owner\tQueryScope\tr\t-\nnot-a-site\tlen\tr\t-\n",
                        "owner\tQueryScope\tr\t-\nnot-a-site\tOther::len\tr\t-\n",
                        # A row twice.
                        "owner\tQueryScope\tr\t-\nowner\tQueryScope\tr\t#1\n"):
                path.write_text("entry\tname\treason\tcase\n" + bad, encoding="utf-8")
                with self.assertRaises(ValueError, msg=bad):
                    ratchet.load_owners(path)
            for header in ("owner\tQueryScope\tr\t-\n", "entry\tname\treason\n"):
                path.write_text(header + "owner\tQueryScope\tr\t-\n", encoding="utf-8")
                with self.assertRaises(ValueError, msg=header):
                    ratchet.load_owners(path)

    def test_a_typed_name_counts_on_the_receivers_that_hold_its_owner(self) -> None:
        # Review 3's B1: `report.database_seen.any()`, `titles.seen().any()`,
        # `queries.held(..)`: an owner's method of a std name counts on its owner's receivers.
        self.assertCounts("lookup", [
            # A field and a method or free function that return an owner (anywhere).
            ("if report.seen.load() > 0 {}", 1),
            ("let n = titles.scope().load();", 1),
            ("scope_of(&r).load()", 1),
            # A parameter and a `let` of the same file.
            ("fn f(q: &QueryScope) -> u32 { q.load() }", 1),
            ("fn f(q: Option<Box<QueryScope>>) -> u32 { q.load() }", 1),
            # An owner that does not define the name.
            ("fn f(q: &mut dyn FindsQueries, p: impl FindsQueries) { q.load(); p.load(); }", 0),
            ("fn f() -> u32 { let q = QueryScope::of_shown(&x); q.load() }", 1),
            ("fn f() -> u32 { let q = owners::QueryScope { }; q.load() }", 1),
            ("fn f() -> u32 { let q: &QueryScope = &x; q.load() }", 1),
            # Other receivers: another type, a slice or a `Vec` of owners, a function without
            # `self` (called by its path: `T::fresh()` is any type's), a call through a path.
            ("cache.load(x)", 0),
            ("fn f(q: &[QueryScope]) { q.load() }", 0),
            ("report.other.load()", 0),
            ("Report::fresh().load()", 0),
            ("QueryScope::load(&q)", 0),
        ])
        # A parameter of another file is not this file's receiver.
        self.assertEqual(count("lookup", "fn g(o: &Other) -> u32 { q.load() }", "b.rs"), 0)
        names = derived(more={"a.rs": "fn f(q: &QueryScope) {}\n"})
        self.assertEqual(names.owners_of("a.rs", "q"), {"QueryScope"})
        self.assertEqual(names.owners_of("b.rs", "q"), set())
        self.assertEqual(names.owners_of("b.rs", "seen"), {"QueryScope"})
        self.assertEqual(names.owners_of("b.rs", "scope()"), {"QueryScope"})
        self.assertEqual(names.owners_of("b.rs", "scope_of()"), {"QueryScope"})
        self.assertEqual(names.owners_of("b.rs", "fresh()"), set())
        self.assertEqual(names.owners_of("b.rs", "other"), set())
        # A `not-a-site` receiver and name; a `site` row counts a receiver that is not derived.
        rows = ratchet.OwnerData(DATA.owners, DATA.not_methods,
                                 DATA.not_calls | {("seen", "load")}, DATA.not_blocks,
                                 frozenset({("cache", "load")}), DATA.typed)
        self.assertEqual(count("lookup", "report.seen.load()", data=rows), 0)
        self.assertEqual(count("lookup", "cache.load(x)", data=rows), 1)
        # Inside an owner's block the call is the owner's own code.
        own = "impl QueryScope {\n    fn g(&self, q: &QueryScope) -> u32 { q.load() }\n}\n"
        self.assertEqual(count("lookup", own), 0)

    def test_subject_keys_counts_uses_paths_and_literals(self) -> None:
        self.assertCounts("subject_keys", [
            ("let keys = subject.query_scope_keys();", 1),
            ("self.query_scope_keys.get_or_init(|| x)", 1),
            ("let keys = subject.reported_keys();", 1),
            ("ReportedKeys::of(&ids)", 1),
            ("QueryScopeKeys { own, weak }", 1),
            ("pub fn query_scope_keys(&self) -> &K {}", 0),
            ("query_scope_keys: OnceLock::new(),", 0),
            ("pub struct ReportedKeys {\n    own: u32,\n}", 0),
            ("impl ReportedKeys {}", 0),
            ("fn f() -> ReportedKeys { x }", 0),
            ("/// `query_scope_keys()`", 0),
        ])

    def test_query_refusal_counts_definitions_and_calls(self) -> None:
        self.assertCounts("query_refusal", [
            ("pub(crate) fn refuse_id_of_a_query(s: &S) {}", 1),
            ("shared::refuse_display_id_of_a_query(s, o)?;", 1),
            ("refuse_display_ids(&queries, &subject)?;", 1),
            ("let taken_by_query = |s| f(s);\nif taken_by_query(s) {}", 2),
            ("p.hidden_by_query(|| scope)", 1),
            ("match stop_lookup_unsure(a) {}", 1),
            ("refuse_id_of_a_query_batch(s)", 1),
            ("refuse_subject(s); hidden_by(s)", 0),
            ("// refuse_id_of_a_query", 0),
        ])

    def test_scope_walk_counts_the_walk_starts(self) -> None:
        self.assertCounts("scope_walk", [
            ("let w = ScopeWalk::new(LoadsBefore::none(), x);", 1),
            ("HitLoads::of(b, r)\nHitLoads :: of_noted(b, r)", 2),
            ("HitLoads::of_call(b, r, c)", 1),
            ("let run = RunLoads::new(&db);", 1),
            ("let w = <ScopeWalk>::new(a, b);", 1),
            ("impl RunLoads {\n    fn reset(&mut self) { *self = Self::new(d); }\n}", 1),
            ("impl HitLoads {\n    fn f() -> Self { Self::of_noted(b, r) }\n}", 1),
            ("impl HitLoads {\n    fn f() -> u32 { Self::helper(b) }\n}", 0),
            ("fn f() { Self::new(a) }", 0),
            ("run.loads(&hit, &queries)", 1),
            ("run\n    .prefetched(oid, |s| f(s))", 1),
            ("hit.loads()", 0),
            ("cache.prefetched(oid)", 0),
            ("ScopeWalk::default()", 0),
            ("/// [`HitLoads::of`]", 0),
        ])

    def test_a_rename_is_a_site_and_its_uses_count(self) -> None:
        self.assertCounts("scope_walk", [
            ("use crate::report::db_subject::ScopeWalk as W;", 1),
            ("use crate::report::db_subject::ScopeWalk as W;\nfn f() { W::new(a, b); }", 2),
            ("type W = crate::report::db_subject::ScopeWalk;\nfn f() { W::new(a, b); }", 2),
            ("type Walk<'a> = db_subject::HitLoads<'a>;\nlet w = Walk::of(b, r);", 2),
            ("use crate::report::db_subject::ScopeWalk as _;", 0),
        ])
        self.assertCounts("lookup", [
            ("use crate::seqid::relation::scope_finds as held;\nif held(&q, id) {}", 2),
        ])
        self.assertCounts("query_index_new", [
            ("type Queries = query_batch::QueryScope;\nlet q = Queries::default();", 2),
            ("use crate::seqid::relation::QueryIndex as Index;\nIndex { keys }", 2),
        ])
        self.assertCounts("scope_index", [
            ("use crate::seqid::id_scope::ScopeIndex as Ids;\nlet i = Ids::default();", 2),
        ])

    def test_scope_index_counts_every_name_that_ends_in_it(self) -> None:
        self.assertCounts("scope_index", [
            ("use crate::seqid::id_scope::{f, ScopeIndex};", 1),
            ("let mut i = ScopeIndex::default();", 1),
            ("struct ArchiveScopeIndex { own: u32 }", 1),
            ("struct ScopeIndexes;", 0),
        ])

    def test_query_index_new_counts_the_forms_that_build_one(self) -> None:
        built = [
            "QueryScope::of_shown(ids)",
            "QueryIndex::default()",
            "<QueryScope>::default()",
            "crate::blastinput::query_batch::QueryScope::default()",
            "f(&crate::blastinput::query_batch::QueryScope::default)",
            "QueryScope { keys }",
            "ids.collect::<QueryIndex>()",
            "impl Default for QueryScope {}",
            "#[derive(Debug)]\nunsafe impl Send for QueryScope {}",
            "use crate::blastinput::query_batch::QueryScope as Batch;",
            "let q = query_batch::index_of_shown(&records);",
            "index_of_bioseq_ids(ids)",
        ]
        for code in built:
            self.assertEqual(count("query_index_new", code), 1, code)
        # Only the `impl` header rule sees these (no path, literal or turbofish).
        self.assertEqual(
            count("query_index_new", "impl<T> From<T> for QueryScope where T: X {}"), 1)
        self.assertEqual(count("query_index_new", "impl Extend<u64> for Wrapper<QueryIndex> {}"), 1)
        self.assertEqual(
            count("query_index_new",
                  "impl Wrapper<QueryIndex> {\n    fn f() -> Self { Self::of(x); Self { k } }\n}"),
            3,
        )
        not_built = [
            "fn f(scope: &QueryScope) -> bool {}",
            "fn f() -> crate::blastinput::query_batch::QueryScope {}",
            "fn f() -> QueryIndex { x }",
            "fn f<'s>(of: impl Fn(usize) -> &'s QueryScope) {}",
            "fn f<'s>(of: impl Fn(usize) -> &'s crate::blastinput::query_batch::QueryScope,) {}",
            "use crate::blastinput::query_batch::{QueryScope, QueryScopes};",
            "QueryScopes::new(); BatchQueryScope::default()",
            "pub(crate) fn index_of_shown(records: &[R]) -> QueryIndex {}",
            "/// `QueryScope::of_shown`",
        ]
        for code in not_built:
            self.assertEqual(count("query_index_new", code), 0, code)

    def test_a_macro_body_counts_once(self) -> None:
        code = (
            "macro_rules! taken { ($s:expr, $k:expr) => { $s.has_key($k) } }\n"
            "fn f() { taken!(a, k); taken!(b, k); }\n"
        )
        self.assertEqual(count("lookup", code), 1)

    def test_the_receiver_is_read_in_the_unmasked_text_or_left_open(self) -> None:
        # `read_sources` masks a file that names no owner when it may call a `typed` name on a
        # receiver that holds one; it reads the receiver before masking, as `receiver` reads it
        # after, and gives up (None: the file is masked) where a comment or a literal is in the
        # way.
        cases = [
            ("report.seen.load()", "seen"),
            ("titles.scope().load()", "scope()"),
            ("scope_of(&r, (1, [2]))?.load()", "scope_of()"),
            ("x = (1 + 2).load()", ""),
            ("cache\n    .load()", "cache"),
            ('scope_of("a)").load()', None),
            ("scope_of('(').load()", None),
            ("seen /* why */ .load()", None),
            ("seen // why\n    .load()", None),
            ("seen(/* ) */).load()", None),
        ]
        for code, want in cases:
            dot = code.rindex(".load")
            self.assertEqual(ratchet.raw_receiver(code, dot), want, code)
            if want is not None:
                self.assertEqual(ratchet.receiver(ratchet.program_edges.mask(code), dot), want,
                                 code)
        held = frozenset({"seen", "scope()"})
        for code, want in [
            ("r.seen.load()", True),
            ("r.seen\n    // a comment\n    .load()", True),
            ("r.seen. /* a comment */ load::<u8>()", True),
            ("r.other.load()", False),
            ("r.seen.loaded()", False),
            ("r.seen.load", False),
            ('call("x").load()', True),  # the receiver cannot be read
            # In a `//` comment: its line starts with one and no mark follows.
            ("fn f() {}\n    // r.seen.load()", False),
            # A block comment that ends on the line: the call after it is code.
            ("/* a\n // b */ r.seen.load()", True),
        ]:
            self.assertEqual(ratchet.raw_typed_call(code, ("load",), held), want, code)


class NamesTests(unittest.TestCase):
    def test_names_prints_each_counted_name_and_its_owner(self) -> None:
        has_key_line = "has_key\tScope@LOSAT/src/owner.rs:3\t*\t*"
        scope_line = "scope\tScope\tLOSAT/src/a.rs:1\tLOSAT/src/a.rs"
        with tmp_root() as root:
            sample_tree(root)
            code, out = run(root, "--names")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines(), [
                "name\tdefined\tcallable\treceivers",
                has_key_line,
                "receiver\tholds\tdeclared\tcallable",
                scope_line,
            ])
            # A `typed` name: counted on the receivers only; a field's receiver anywhere.
            write_owners(root, OWNERS_TSV + "typed\tload\tr\t-\n")
            write(root, "LOSAT/src/owner.rs",
                  OWNER_RS + "impl Scope {\n    pub fn load(&self) {}\n}\n"
                  "pub struct Run {\n    pub seen: Scope,\n}\n")
            code, out = run(root, "--names")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines(), [
                "name\tdefined\tcallable\treceivers",
                has_key_line,
                "load\tScope@LOSAT/src/owner.rs:6\t*\ttyped",
                "receiver\tholds\tdeclared\tcallable",
                scope_line,
                "seen\tScope\tLOSAT/src/owner.rs:9\t*",
            ])

    def test_a_malformed_owners_table_or_tree_exits_2(self) -> None:
        with tmp_root() as root:
            sample_tree(root)
            self.assertEqual(run(root), run(root, "--names"))
            write_owners(root, OWNERS_TSV + "site\tq.has_key\tr\t-\n")
            code, out = run(root)
            self.assertEqual(code, 2, out)
            self.assertIn("scope_owners.tsv: `site` rows of a name that no `typed` row names", out)
            write_owners(root)
            (root / "LOSAT/src/a.rs").write_bytes(b"fn f() { s.has_key(k) }\n// \xff\n")
            code, out = run(root)
            self.assertEqual(code, 2, out)
            self.assertIn("LOSAT/src/a.rs: not UTF-8 (invalid start byte at byte 27)", out)
        with tmp_root() as root:
            write_owners(root)
            code, out = run(root)
            self.assertEqual(code, 2, out)
            self.assertIn("no lib.rs", out)


class FileNameTests(unittest.TestCase):
    def test_a_file_of_the_core_crate_keeps_its_root(self) -> None:
        # LOSAT/src files are named under LOSAT/src, a core file from the repository root: the two
        # crate roots stay two files, and a private `fn` of a core module reaches only that
        # module of the core crate.
        self.assertEqual(ratchet.under_src("LOSAT/src/seqid/relation.rs"), "seqid/relation.rs")
        core = "LOSAT/core/src/seqid/relation.rs"
        self.assertEqual(ratchet.under_src(core), core)
        self.assertEqual(ratchet.repo_path(core), core)
        self.assertEqual(ratchet.repo_path("seqid/relation.rs"), "LOSAT/src/seqid/relation.rs")
        for rel, module in (("lib.rs", ""), ("a/b/mod.rs", "a/b"), ("LOSAT/core/src/lib.rs", "LOSAT/core/src"),
                            ("LOSAT/core/src/a/b.rs", "LOSAT/core/src/a/b"),
                            ("LOSAT/core/src/a/b/mod.rs", "LOSAT/core/src/a/b")):
            with self.subTest(rel=rel):
                self.assertEqual(ratchet.module_of(rel), module)
        self.assertEqual(ratchet.region_of(core, None), "LOSAT/core/src/seqid/relation")
        self.assertEqual(ratchet.region_of(core, "super"), "LOSAT/core/src/seqid")
        self.assertEqual(ratchet.region_of("LOSAT/core/src/seqid.rs", "super"), "LOSAT/core/src")
        self.assertEqual(ratchet.region_of("seqid.rs", "super"), None)
        self.assertTrue(ratchet.in_module(core, "LOSAT/core/src/seqid"))
        self.assertFalse(ratchet.in_module("seqid/relation.rs", "LOSAT/core/src/seqid"))
        self.assertFalse(ratchet.in_module(core, "seqid"))


class NarrowedTests(unittest.TestCase):
    def test_the_rows_that_take_sites_out_of_the_count(self) -> None:
        # What `check_owner_sites.py --base` reports for the owners' table (its Base class runs
        # it): an added `owner`, `not-a-site` or `typed` row, a removed `owner` or `site` row.
        row = ratchet.OwnerRow
        at_base = frozenset({("owner", "Scope"), ("site", "r.load"), ("not-a-site", "Scope::len"),
                             ("typed", "gone")})
        rows = [row("owner", "Scope", "-"), row("owner", "Other", "#1"),
                row("not-a-site", "q.found", "-"), row("not-a-site", "Scope::len", "-"),
                # Even beside a base `not-a-site Owner::len`, `typed len` narrows other owners.
                row("typed", "len", "-"),
                row("typed", "load", "-")]
        self.assertEqual(ratchet.narrowed(rows, at_base, "reasons"), [
            ("added", "not-a-site", "q.found"), ("added", "typed", "len"),
            ("added", "typed", "load"), ("removed", "site", "r.load")])
        self.assertEqual(ratchet.narrowed(rows, at_base, "shrink-only"), [
            ("added", "owner", "Other"), ("added", "not-a-site", "q.found"),
            ("added", "typed", "len"), ("added", "typed", "load"),
            ("removed", "site", "r.load")])


if __name__ == "__main__":
    unittest.main()
