#!/usr/bin/env python3
"""Tests for the scope-site ratchet (`check_scope_sites.py`).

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

CARGO = '[package]\nname = "losat"\nversion = "0.0.0"\nedition = "2021"\n'
HAS_KEY = "fn f(scope: &Scope, keys: &[u64]) -> bool {\n    scope.has_key(keys)\n}\n"
OPEN, CLOSED = "open-until-C5", "closed"


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def tree(root: Path, files: dict[str, str]) -> None:
    """A crate LOSAT/ with `files` (paths under LOSAT/src) and a Cargo.toml."""
    write(root, "LOSAT/Cargo.toml", CARGO)
    for rel, text in files.items():
        write(root, f"LOSAT/src/{rel}", text)


def run(root: Path, rows: list[str] | None = None, *options: str,
        growth: str = OPEN) -> tuple[int, str]:
    """Runs the check; `rows` (`file kind count base case`, tab-separated) replace the list."""
    if rows is not None:
        write(root, "LOSAT/tests/scope_sites.tsv",
              f"# comment\n# growth: {growth}\nfile\tkind\tcount\tbase\tcase\n"
              + "".join(f"{row}\n" for row in rows))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = ratchet.main(["--root", str(root), *options])
    return code, out.getvalue()


def count(kind: str, code: str) -> int:
    masked = ratchet.program_edges.mask(code)
    (found,) = [k for k in ratchet.KINDS if k.name == kind]
    return len(set(found.sites(masked)))


class KindTests(unittest.TestCase):
    def assertCounts(self, kind: str, cases: list[tuple[str, int]]) -> None:
        for code, n in cases:
            self.assertEqual(count(kind, code), n, code)

    def test_lookup_counts_every_name_that_asks_the_scope(self) -> None:
        self.assertCounts("lookup", [
            ("scope.has_key(&keys.own)", 1),
            ("a.has_key(x) || b\n    .has_key(y)", 2),
            ("keys.iter().any(QueryScope::has_key)", 1),
            ("queries.display_found(&ids)", 1),
            ("index.surely_finds(id)", 1),
            ("if queries.spells(&id) {}", 1),
            ("let hit = scope_finds(&q, s);", 1),
            ("relation::note_generated_find(&mut seen, id);", 1),
            ("use crate::seqid::relation::{scope_finds, spells};", 2),
            ("if queries.finds(&subject) {}", 1),
            ("queries.finds_keys(k)", 1),
            ("queries.found(subject.reported_keys())", 1),
            ("scope.found(&keys)", 1),
            ("scope.found(&own_keys, weak)", 1),
            # `found` without keys in its arguments is another lookup (a known miss).
            ("taxdb.found(db)", 0),
            ("scope.found(k)", 0),
            ("pub(crate) fn has_key(&self, k: &[u64]) -> bool {}", 0),
            ("fn finds(&self, s: &S) -> bool {}", 0),
            ("Flags { has_key: true }", 0),
            ("db.has_key_starting_with(&d, p)", 0),
            ("// scope.has_key(k)\nlet s = \"has_key(\";", 0),
        ])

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
            ("refuse_id_of_a_query_batch(s)", 0),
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
            ("use crate::seqid::relation::spells as spelled;\nif spelled(&q, id) {}", 2),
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
        self.assertEqual(count("query_index_new", "impl<T> From<T> for QueryScope where T: X {}"), 1)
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
                code, out = run(root, ["LOSAT/src/a.rs\tlookup\t1\t1\t-"], growth=growth)
                self.assertEqual(code, 0, out)
                self.assertIn(f"growth={growth}\tsites=1\tlisted=1\trows=1\tunexpected=0\tstale=0",
                              out)

    def test_a_new_file_or_a_higher_count_is_unexpected_and_names_the_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\nmod b;\n", "a.rs": HAS_KEY, "b.rs": HAS_KEY})
            code, out = run(root, ["LOSAT/src/a.rs\tlookup\t1\t1\t-"])
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/b.rs\tlookup\t1 site, 0 listed\tlines 2\t", out)
            self.assertIn("`LOSAT/src/b.rs lookup 1 0 <case>` (tab-separated)", out)
            self.assertNotIn("LOSAT/src/a.rs", out)
            write(root, "LOSAT/src/a.rs", HAS_KEY + "fn g(s: &Scope) -> bool { s.has_key(&[]) }\n")
            rows = ["LOSAT/src/a.rs\tlookup\t1\t1\t-", "LOSAT/src/b.rs\tlookup\t1\t1\t-"]
            code, out = run(root, rows)
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\tlookup\t2 sites, 1 listed\tlines 2,4\t", out)
            self.assertIn("`LOSAT/src/a.rs lookup 2 1 <case>`", out)
            code, out = run(root, rows, growth=CLOSED)
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\tlookup\t2 sites, 1 listed\t", out)
            self.assertIn("growth is closed in scope_sites.tsv: the count may only fall", out)

    def test_while_growth_is_open_a_raised_row_passes_with_its_case(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\nmod b;\n", "a.rs": HAS_KEY + HAS_KEY.replace("f(", "g("),
                        "b.rs": HAS_KEY})
            raised = ["LOSAT/src/a.rs\tlookup\t2\t1\tdb.hr2.x7.n #1830",
                      "LOSAT/src/b.rs\tlookup\t1\t0\tdb.hr2.x7.p #1831"]
            code, out = run(root, raised)
            self.assertEqual(code, 0, out)
            self.assertIn("unexpected=0\tstale=0", out)
            no_case = ["LOSAT/src/a.rs\tlookup\t2\t1\t-", "LOSAT/src/b.rs\tlookup\t1\t0\t-"]
            code, out = run(root, no_case)
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\tlookup\trow 2 above its base 1\t-\t"
                          "no case names why", out)
            self.assertIn("UNEXPECTED\tLOSAT/src/b.rs\tlookup\trow 1 above its base 0\t", out)

    def test_once_growth_is_closed_any_row_above_its_base_is_unexpected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\nmod b;\n", "a.rs": HAS_KEY + HAS_KEY.replace("f(", "g("),
                        "b.rs": HAS_KEY})
            raised = ["LOSAT/src/a.rs\tlookup\t2\t1\tdb.hr2.x7.n #1830",
                      "LOSAT/src/b.rs\tlookup\t1\t0\tdb.hr2.x7.p #1831"]
            code, out = run(root, raised, growth=CLOSED)
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\tlookup\trow 2 above its base 1\t-\t"
                          "growth is closed in scope_sites.tsv: lower the count to 1", out)
            self.assertIn("UNEXPECTED\tLOSAT/src/b.rs\tlookup\trow 1 above its base 0\t", out)
            self.assertIn("unexpected=2\tstale=0", out)
            frozen = ["LOSAT/src/a.rs\tlookup\t2\t2\tdb.hr2.x7.n #1830",
                      "LOSAT/src/b.rs\tlookup\t1\t1\t-"]
            self.assertEqual(run(root, frozen, growth=CLOSED)[0], 0)

    def test_a_count_below_its_row_is_stale(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            rows = ["LOSAT/src/a.rs\tlookup\t3\t1\tdb.x #1", "LOSAT/src/a.rs\tscope_walk\t1\t1\t-",
                    "LOSAT/src/a.rs\tsubject_keys\t2\t2\t-"]
            code, out = run(root, rows)
            self.assertEqual(code, 1)
            self.assertIn("STALE\tLOSAT/src/a.rs\tlookup\t1 site, 3 listed\tlines 2\t"
                          "lower the row's count to 1 in scope_sites.tsv", out)
            self.assertIn("STALE\tLOSAT/src/a.rs\tscope_walk\t0 sites, 1 listed\t-\tremove the row",
                          out)
            self.assertIn("STALE\tLOSAT/src/a.rs\tsubject_keys\t0 sites, 2 listed\t-\tremove the row",
                          out)
            write(root, "LOSAT/src/a.rs", HAS_KEY + HAS_KEY.replace("f(", "g("))
            code, out = run(root, ["LOSAT/src/a.rs\tlookup\t3\t3\t-"])
            self.assertIn("lower the row's count and base to 2", out)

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
            ["LOSAT/src/a.rs\tlookup\t1\t1"],
            ["LOSAT/src/a.rs\tlookup\t1\t1\t"],
            ["LOSAT/src/a.rs\thas_key\t1\t1\t-"],
            ["LOSAT/src/a.rs\tlookup\t0\t0\t-"],
            ["LOSAT/src/a.rs\tlookup\tone\t1\t-"],
            ["LOSAT/src/a.rs\tlookup\t1\t2\t-"],
            ["LOSAT/src/a.rs\tlookup\t1\t1\t-", "LOSAT/src/a.rs\tlookup\t1\t1\t-"],
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            for rows in bad:
                code, out = run(root, rows)
                self.assertEqual(code, 2, rows)
                self.assertIn("scope-site ratchet error", out)
            row = "LOSAT/src/a.rs\tlookup\t1\t1\t-\n"
            for text in (
                row,  # no header, no growth line
                "file\tkind\tcount\tbase\tcase\n" + row,  # no growth line
                "# growth: open\nfile\tkind\tcount\tbase\tcase\n" + row,
                "# growth: closed\n# growth: closed\nfile\tkind\tcount\tbase\tcase\n" + row,
                "# growth: closed\nfile\tkind\tcount\n" + row,
            ):
                write(root, "LOSAT/tests/scope_sites.tsv", text)
                code, out = run(root)
                self.assertEqual(code, 2, text)
                self.assertIn("scope-site ratchet error", out)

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
