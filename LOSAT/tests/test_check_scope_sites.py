#!/usr/bin/env python3
"""Tests for the scope-site ratchet (`check_scope_sites.py`).

No NCBI counterpart: the checker reads LOSAT's own code structure.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import subprocess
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

CARGO = '[package]\nname = "losat"\nversion = "0.0.0"\nedition = "2021"\n'
HAS_KEY = "fn f(scope: &Scope, keys: &[u64]) -> bool {\n    scope.has_key(keys)\n}\n"
# The owner of `has_key` in the ratchet's trees (`owner.rs`, under LOSAT/src).
OWNER_RS = ("pub(crate) struct Scope;\nimpl Scope {\n"
            "    pub(crate) fn has_key(&self, k: &[u64]) -> bool { !k.is_empty() }\n}\n")
OWNERS_TSV = "entry\tname\treason\nowner\tScope\tthe test's owner\n"
OPEN, CLOSED = "open-until-C5", "closed"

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
}
DATA = ratchet.OwnerData(
    owners=frozenset({"QueryScope", "FindsQueries", "FoundShown"}),
    not_names=frozenset({"len", "load"}),
    not_calls=frozenset({("taxdb", "found")}),
    not_blocks=frozenset({("x/inner.rs", "FoundShown")}),
    sites=frozenset({("loads", "load")}),
)


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def tree(root: Path, files: dict[str, str]) -> None:
    """A crate LOSAT/ with `files` (paths under LOSAT/src), the owner of `has_key` and a
    Cargo.toml."""
    write(root, "LOSAT/Cargo.toml", CARGO)
    write(root, "LOSAT/src/owner.rs", OWNER_RS)
    write(root, "LOSAT/tests/scope_owners.tsv", OWNERS_TSV)
    for rel, text in files.items():
        write(root, f"LOSAT/src/{rel}", text)


def list_text(rows: list[str], growth: str = OPEN) -> str:
    return (f"# comment\n# growth: {growth}\nfile\tkind\tcount\tcase\n"
            + "".join(f"{row}\n" for row in rows))


def run(root: Path, rows: list[str] | None = None, *options: str,
        growth: str = OPEN) -> tuple[int, str]:
    """Runs the check; `rows` (`file kind count case`, tab-separated) replace the list."""
    if rows is not None:
        write(root, "LOSAT/tests/scope_sites.tsv", list_text(rows, growth))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = ratchet.main(["--root", str(root), *options])
    return code, out.getvalue()


def derived(data: "ratchet.OwnerData" = DATA) -> "ratchet.Derived":
    return ratchet.derive({rel: ratchet.program_edges.SourceFile(rel, text)
                           for rel, text in OWNERS_FILES.items()}, data)


def count(kind: str, code: str, rel: str = "a.rs", data: "ratchet.OwnerData" = DATA) -> int:
    """The sites of `kind` in `code`, a file `rel` under LOSAT/src of a crate with the owners
    of OWNERS_FILES."""
    masked = ratchet.program_edges.mask(code)
    (found,) = [k for k in ratchet.KINDS if k.name == kind]
    return len(set(found.sites(masked, ratchet.Context(rel, data, derived(data)))))


def git(root: Path, *args: str) -> str:
    done = subprocess.run(["git", "-C", str(root), "-c", "user.name=t", "-c", "user.email=t@t",
                           "-c", "commit.gpgsign=false", *args],
                          capture_output=True, text=True, check=True)
    return done.stdout.strip()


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
            "display_found", "finds", "finds_in", "found", "has_key", "hides", "load", "own",
            "spells", "surely_finds",
        ])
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
            # A `not-a-site` name; a `site` row keeps an owner's call of it by its receiver.
            ("q.len()", 0),
            ("cache.load(x)", 0),
            ("loads.load(x)", 1),
            # A `not-a-site` receiver and name: another type's method of an owner's name.
            ("taxdb.found(db)", 0),
            ("taxdb.has_key(k)", 1),
            # A `not-a-site` file and type: another type of an owner's name defines no name.
            ("shown.conflicted()", 0),
        ])
        without = ratchet.OwnerData(DATA.owners, DATA.not_names, DATA.not_calls, frozenset(),
                                    DATA.sites)
        self.assertEqual(count("lookup", "shown.conflicted()", data=without), 1)

    def test_the_owners_list_is_read_and_checked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "scope_owners.tsv"
            path.write_text(
                "# comment\nentry\tname\treason\nowner\tQueryScope\tr\nnot-a-site\tlen\tr\n"
                "not-a-site\ttaxdb.found\tr\nnot-a-site\tx/inner.rs:FoundShown\tr\n"
                "not-a-site\tload\tr\nsite\tloads.load\tr\nnot-a-site\trows().found\tr\n",
                encoding="utf-8")
            data = ratchet.load_owners(path)
            self.assertEqual(data.owners, {"QueryScope"})
            self.assertEqual(data.not_names, {"len", "load"})
            self.assertEqual(data.not_calls, {("taxdb", "found"), ("rows()", "found")})
            self.assertEqual(data.not_blocks, {("x/inner.rs", "FoundShown")})
            self.assertEqual(data.sites, {("loads", "load")})
            for bad in ("owner\tQueryScope\n", "owner\tQueryScope\t \n", "owner\ta.b\tr\n",
                        "site\tlen\tr\n", "remove\tlen\tr\n",
                        # A `site` row of a name that no `not-a-site` row names.
                        "site\tq.found\tr\n"):
                path.write_text("entry\tname\treason\n" + bad, encoding="utf-8")
                with self.assertRaises(ValueError, msg=bad):
                    ratchet.load_owners(path)
            path.write_text("owner\tQueryScope\tr\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                ratchet.load_owners(path)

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


class RatchetTests(unittest.TestCase):
    def test_listed_counts_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            for growth in (OPEN, CLOSED):
                code, out = run(root, ["LOSAT/src/a.rs\tlookup\t1\t-"], growth=growth)
                self.assertEqual(code, 0, out)
                self.assertIn(f"growth={growth}\tbase=-\tsites=1\tlisted=1\trows=1\tnames=1\t"
                              f"unexpected=0\tstale=0", out)

    def test_names_prints_each_counted_name_and_its_owner(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            code, out = run(root, None, "--names")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines(), ["name\tdefined\tcallable",
                                                "has_key\tScope@LOSAT/src/owner.rs:3\t*"])

    def test_a_new_file_or_a_higher_count_is_unexpected_and_names_the_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\nmod b;\n", "a.rs": HAS_KEY, "b.rs": HAS_KEY})
            code, out = run(root, ["LOSAT/src/a.rs\tlookup\t1\t-"])
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/b.rs\tlookup\t1 site, 0 listed\tlines 2\t", out)
            self.assertIn("`LOSAT/src/b.rs lookup 1 <row> #<number>` (tab-separated)", out)
            self.assertNotIn("LOSAT/src/a.rs", out)
            write(root, "LOSAT/src/a.rs", HAS_KEY + "fn g(s: &Scope) -> bool { s.has_key(&[]) }\n")
            rows = ["LOSAT/src/a.rs\tlookup\t1\t-", "LOSAT/src/b.rs\tlookup\t1\t-"]
            code, out = run(root, rows)
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\tlookup\t2 sites, 1 listed\tlines 2,4\t", out)
            self.assertIn("`LOSAT/src/a.rs lookup 2 <row> #<number>`", out)
            code, out = run(root, rows, growth=CLOSED)
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\tlookup\t2 sites, 1 listed\t", out)
            self.assertIn("growth is closed: remove the new site", out)
            self.assertNotIn("<row> #<number>", out)

    def test_a_count_below_its_row_is_stale(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            rows = ["LOSAT/src/a.rs\tlookup\t3\tdb.x #1", "LOSAT/src/a.rs\tscope_walk\t1\t-",
                    "LOSAT/src/a.rs\tsubject_keys\t2\t-"]
            code, out = run(root, rows)
            self.assertEqual(code, 1)
            self.assertIn("STALE\tLOSAT/src/a.rs\tlookup\t1 site, 3 listed\tlines 2\t"
                          "lower the row's count to 1 in scope_sites.tsv", out)
            self.assertIn("STALE\tLOSAT/src/a.rs\tscope_walk\t0 sites, 1 listed\t-\tremove the row",
                          out)
            self.assertIn(
                "STALE\tLOSAT/src/a.rs\tsubject_keys\t0 sites, 2 listed\t-\tremove the row", out)
            self.assertIn("list that type in scope_owners.tsv", out)

    def test_a_malformed_case_stops_the_check(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            for case in ("db.hr2.x7.n #1830", "db.hr2.x7.n feature/rg-x7",
                         "db.a #1; db.b feature/x"):
                code, out = run(root, [f"LOSAT/src/a.rs\tlookup\t1\t{case}"])
                self.assertEqual(code, 0, case + out)
            for case in ("", "db.hr2.x7.n", "#1830", "db.x #18a", "db.a #1;db.b #2", "db.a #1; ",
                         "db.a  #1", "- #1"):
                code, out = run(root, [f"LOSAT/src/a.rs\tlookup\t1\t{case}"])
                self.assertEqual(code, 2, case)
                self.assertIn("scope-site ratchet error", out)


class BaseTests(unittest.TestCase):
    """`--base <commit>`: the rows against the list at the pull request's base."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        tree(self.root, {"lib.rs": "mod a;\nmod b;\n", "a.rs": HAS_KEY, "b.rs": "fn g() {}\n"})
        git(self.root, "init", "-q")
        git(self.root, "add", "-A")
        git(self.root, "commit", "-qm", "no list")
        self.no_list = git(self.root, "rev-parse", "HEAD")
        write(self.root, "LOSAT/tests/scope_sites.tsv",
              list_text(["LOSAT/src/a.rs\tlookup\t1\tdb.old #1"]))
        git(self.root, "add", "-A")
        git(self.root, "commit", "-qm", "list")
        self.base = git(self.root, "rev-parse", "HEAD")
        # The pull request: a second site in a.rs, a new file b.rs with one.
        write(self.root, "LOSAT/src/a.rs", HAS_KEY + HAS_KEY.replace("f(", "g("))
        write(self.root, "LOSAT/src/b.rs", HAS_KEY)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_while_open_a_raised_or_new_row_passes_with_its_case(self) -> None:
        rows = ["LOSAT/src/a.rs\tlookup\t2\tdb.hr2.x7.n #1830",
                "LOSAT/src/b.rs\tlookup\t1\tdb.hr2.x7.p feature/rg-x7"]
        code, out = run(self.root, rows, "--base", self.base)
        self.assertEqual(code, 0, out)
        self.assertIn(f"base={self.base}\tsites=3\tlisted=3\trows=2\tnames=1\tunexpected=0", out)

    def test_while_open_a_raised_or_new_row_without_its_case_is_unexpected(self) -> None:
        rows = ["LOSAT/src/a.rs\tlookup\t2\tdb.old #1", "LOSAT/src/b.rs\tlookup\t1\t-"]
        code, out = run(self.root, rows, "--base", self.base)
        self.assertEqual(code, 1)
        self.assertIn(f"UNEXPECTED\tLOSAT/src/a.rs\tlookup\trow 2 above its 1 at the base "
                      f"{self.base}\t-\tname its case", out)
        self.assertIn(f"UNEXPECTED\tLOSAT/src/b.rs\tlookup\trow 1 above its 0 at the base "
                      f"{self.base}\t", out)
        self.assertIn("unexpected=2\tstale=0", out)

    def test_once_closed_any_rise_is_unexpected(self) -> None:
        rows = ["LOSAT/src/a.rs\tlookup\t2\tdb.hr2.x7.n #1830",
                "LOSAT/src/b.rs\tlookup\t1\tdb.hr2.x7.p #1831"]
        code, out = run(self.root, rows, "--base", self.base, growth=CLOSED)
        self.assertEqual(code, 1)
        self.assertIn(f"UNEXPECTED\tLOSAT/src/a.rs\tlookup\trow 2 above its 1 at the base "
                      f"{self.base}\t-\tgrowth is closed: remove the new site", out)
        self.assertIn("or ask line DBID", out)
        self.assertNotIn("lower", out)
        self.assertIn("unexpected=2\tstale=0", out)
        # The same rows at the base pass.
        git(self.root, "add", "-A")
        git(self.root, "commit", "-qm", "rows")
        code, out = run(self.root, None, "--base", git(self.root, "rev-parse", "HEAD"))
        self.assertEqual(code, 0, out)

    def test_a_pull_request_cannot_reopen_growth_for_itself(self) -> None:
        write(self.root, "LOSAT/tests/scope_sites.tsv",
              list_text(["LOSAT/src/a.rs\tlookup\t1\tdb.old #1"], CLOSED))
        git(self.root, "add", "LOSAT/tests/scope_sites.tsv")
        git(self.root, "commit", "-qm", "closed")
        closed = git(self.root, "rev-parse", "HEAD")
        rows = ["LOSAT/src/a.rs\tlookup\t2\tdb.hr2.x7.n #1830",
                "LOSAT/src/b.rs\tlookup\t1\tdb.hr2.x7.p #1831"]
        code, out = run(self.root, rows, "--base", closed, growth=OPEN)
        self.assertEqual(code, 1)
        self.assertIn("growth=closed\t", out)
        self.assertIn("growth is closed: remove the new site", out)
        # Flipping to closed is checked as closed at once.
        code, out = run(self.root, rows, "--base", self.base, growth=CLOSED)
        self.assertEqual(code, 1)

    def test_without_a_base_only_the_tree_is_compared_with_the_list(self) -> None:
        rows = ["LOSAT/src/a.rs\tlookup\t2\t-", "LOSAT/src/b.rs\tlookup\t1\t-"]
        for growth in (OPEN, CLOSED):
            code, out = run(self.root, rows, growth=growth)
            self.assertEqual(code, 0, out)
            self.assertIn("base=-\t", out)

    def test_a_base_without_the_list_checks_no_growth(self) -> None:
        rows = ["LOSAT/src/a.rs\tlookup\t2\t-", "LOSAT/src/b.rs\tlookup\t1\t-"]
        code, out = run(self.root, rows, "--base", self.no_list)
        self.assertEqual(code, 0, out)
        self.assertIn(f"base={self.no_list} (no list there)\t", out)

    def test_a_base_that_cannot_be_read_stops_the_check(self) -> None:
        rows = ["LOSAT/src/a.rs\tlookup\t2\t-", "LOSAT/src/b.rs\tlookup\t1\t-"]
        code, out = run(self.root, rows, "--base", "0" * 40)
        self.assertEqual(code, 2)
        self.assertIn("no such commit", out)
        # A malformed list at the base.
        write(self.root, "LOSAT/tests/scope_sites.tsv", "file\tkind\tcount\tcase\n")
        git(self.root, "add", "-A")
        git(self.root, "commit", "-qm", "bad list")
        bad = git(self.root, "rev-parse", "HEAD")
        code, out = run(self.root, rows, "--base", bad)
        self.assertEqual(code, 2)
        self.assertIn(f"{bad}:LOSAT/tests/scope_sites.tsv", out)


class TreeTests(unittest.TestCase):
    def test_test_code_is_not_counted(self) -> None:
        lib = (
            "mod a;\nmod named_tests;\n"
            "#[cfg(test)]\n#[path = \"a_tests.rs\"]\nmod a_tests;\n"
            "#[cfg(all(test, feature = \"x\"))]\nmod b_tests;\n"
        )
        a = (
            HAS_KEY
            + "#[cfg(test)]\nfn helper(s: &Scope) -> bool { s.has_key(&[]) }\n"
            + "#[test]\nfn t() { assert!(s.has_key(&[])); }\n"
            + "#[cfg(test)]\nimpl Scope {\n    fn of(s: &Scope) -> bool { s.has_key(&[]) }\n}\n"
            + "#[cfg(any(test, feature = \"x\"))]\n"
            + "fn either(s: &Scope) -> bool { s.has_key(&[]) }\n"
            # A `#[cfg(test)]` match arm with a block body hides only itself.
            + "fn arm(x: u32, s: &Scope) -> bool {\n"
            + "    match x {\n        #[cfg(test)]\n        0 => { s.has_key(&[]) }\n"
            + "        _ => { s.has_key(&[1]) }\n    }\n}\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {
                "lib.rs": lib,
                "a.rs": a,
                "a_tests.rs": HAS_KEY,
                "b_tests.rs": "mod deeper;\n" + HAS_KEY,
                "b_tests/deeper.rs": HAS_KEY,
                # Named like a test file but read by the build: counted.
                "named_tests.rs": HAS_KEY,
            })
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0)
            self.assertEqual(out.splitlines(), [
                "file\tkind\tcount\tlines",
                "LOSAT/src/a.rs\tlookup\t3\t2,13,18",
                "LOSAT/src/named_tests.rs\tlookup\t1\t2",
            ])

    def test_the_scope_module_and_the_owners_are_not_counted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {
                "lib.rs": "mod scope;\nmod blastinput;\nmod seqid;\n",
                "scope/mod.rs": "mod find;\n" + HAS_KEY + "fn w() { ScopeWalk::new(a, b); }\n",
                "scope/find.rs": HAS_KEY + "fn q() -> QueryScope { QueryScope::default() }\n",
                "blastinput/mod.rs": "mod query_batch;\n",
                # query_batch.rs builds query scopes: only its other kinds count.
                "blastinput/query_batch.rs": HAS_KEY + "fn q() { QueryScope::default(); }\n",
                "seqid/mod.rs": "mod relation;\n",
                # relation.rs owns the index types: its lookups and builds are not sites.
                "seqid/relation.rs": HAS_KEY + "fn q() { QueryIndex::default(); }\n"
                                     + "fn r(s: &S) { s.reported_keys(); }\n",
            })
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0)
            self.assertEqual(out.splitlines(), [
                "file\tkind\tcount\tlines",
                "LOSAT/src/blastinput/query_batch.rs\tlookup\t1\t2",
                "LOSAT/src/seqid/relation.rs\tsubject_keys\t1\t5",
            ])
            self.assertFalse(ratchet.in_scope_module("scopes/a.rs"))
            self.assertTrue(ratchet.in_scope_module("scope.rs"))

    def test_a_malformed_list_stops_the_check(self) -> None:
        bad = [
            ["LOSAT/src/a.rs\tlookup\t1"],
            ["LOSAT/src/a.rs\tlookup\t1\t1\t-"],
            ["LOSAT/src/a.rs\thas_key\t1\t-"],
            ["LOSAT/src/a.rs\tlookup\t0\t-"],
            ["LOSAT/src/a.rs\tlookup\tone\t-"],
            ["LOSAT/src/a.rs\tlookup\t1\t-", "LOSAT/src/a.rs\tlookup\t1\t-"],
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            for rows in bad:
                code, out = run(root, rows)
                self.assertEqual(code, 2, rows)
                self.assertIn("scope-site ratchet error", out)
            row = "LOSAT/src/a.rs\tlookup\t1\t-\n"
            for text in (
                row,  # no header, no growth line
                "file\tkind\tcount\tcase\n" + row,  # no growth line
                "# growth: open\nfile\tkind\tcount\tcase\n" + row,
                "# growth: closed\n# growth: closed\nfile\tkind\tcount\tcase\n" + row,
                "# growth: closed\nfile\tkind\tcount\tbase\tcase\n" + row,
            ):
                write(root, "LOSAT/tests/scope_sites.tsv", text)
                code, out = run(root)
                self.assertEqual(code, 2, text)
                self.assertIn("scope-site ratchet error", out)
            # A malformed owners list.
            write(root, "LOSAT/tests/scope_owners.tsv", OWNERS_TSV + "site\tq.has_key\tr\n")
            code, out = run(root, [row.strip()])
            self.assertEqual(code, 2)
            self.assertIn("scope_owners.tsv: `site` rows of a name that no `not-a-site` row names",
                          out)

    def test_a_file_that_is_not_utf8_stops_the_check_and_is_named(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n"})
            (root / "LOSAT/src/a.rs").write_bytes(b"fn f() { s.has_key(k) }\n// \xff\n")
            code, out = run(root, [])
            self.assertEqual(code, 2)
            self.assertIn("a.rs: not UTF-8", out)

    def test_a_tree_without_the_crate_stops_the_check(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(run(Path(tmp), [])[0], 2)


if __name__ == "__main__":
    unittest.main()
