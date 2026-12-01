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


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def tree(root: Path, files: dict[str, str]) -> None:
    """A crate LOSAT/ with `files` (paths under LOSAT/src) and a Cargo.toml."""
    write(root, "LOSAT/Cargo.toml", CARGO)
    for rel, text in files.items():
        write(root, f"LOSAT/src/{rel}", text)


def run(root: Path, rows: list[str] | None = None, *options: str) -> tuple[int, str]:
    if rows is not None:
        write(root, "LOSAT/tests/scope_sites.tsv",
              "# comment\nfile\tkind\tcount\n" + "".join(f"{row}\n" for row in rows))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = ratchet.main(["--root", str(root), *options])
    return code, out.getvalue()


def count(kind: str, code: str) -> int:
    masked = ratchet.program_edges.mask(code)
    (found,) = [k for k in ratchet.KINDS if k.name == kind]
    return len(found.sites(masked))


class KindTests(unittest.TestCase):
    def test_has_key_counts_calls_and_paths(self) -> None:
        self.assertEqual(count("has_key", "scope.has_key(&keys.own)"), 1)
        self.assertEqual(count("has_key", "a.has_key(x) || b\n    .has_key(y)"), 2)
        self.assertEqual(count("has_key", "keys.iter().any(QueryScope::has_key)"), 1)
        self.assertEqual(count("has_key", "pub(crate) fn has_key(&self, k: &[u64]) -> bool {}"), 0)
        self.assertEqual(count("has_key", "Flags { has_key: true }"), 0)
        self.assertEqual(count("has_key", "db.has_key_starting_with(&d, p)"), 0)
        self.assertEqual(count("has_key", "// scope.has_key(k)\nlet s = \"has_key(\";"), 0)

    def test_query_scope_keys_counts_calls_and_reads_of_the_field(self) -> None:
        self.assertEqual(count("query_scope_keys", "let keys = subject.query_scope_keys();"), 1)
        self.assertEqual(count("query_scope_keys", "self.query_scope_keys.get_or_init(|| x)"), 1)
        self.assertEqual(count("query_scope_keys", "pub fn query_scope_keys(&self) -> &K {}"), 0)
        self.assertEqual(count("query_scope_keys", "query_scope_keys: OnceLock::new(),"), 0)
        self.assertEqual(count("query_scope_keys", "/// `query_scope_keys()`"), 0)

    def test_query_refusal_counts_definitions_and_calls(self) -> None:
        self.assertEqual(count("query_refusal", "pub(crate) fn refuse_id_of_a_query(s: &S) {}"), 1)
        self.assertEqual(count("query_refusal", "shared::refuse_display_id_of_a_query(s, o)?;"), 1)
        self.assertEqual(
            count("query_refusal", "let taken_by_query = |s| f(s);\nif taken_by_query(s) {}"), 2
        )
        self.assertEqual(count("query_refusal", "p.hidden_by_query(|| scope)"), 1)
        self.assertEqual(count("query_refusal", "match stop_lookup_unsure(a) {}"), 1)
        self.assertEqual(count("query_refusal", "refuse_id_of_a_query_batch(s)"), 0)
        self.assertEqual(count("query_refusal", "// refuse_id_of_a_query"), 0)

    def test_scope_walk_counts_the_constructors_and_renames(self) -> None:
        self.assertEqual(count("scope_walk", "let w = ScopeWalk::new(LoadsBefore::none(), x);"), 1)
        self.assertEqual(count("scope_walk", "HitLoads::of(b, r)\nHitLoads :: of_noted(b, r)"), 2)
        self.assertEqual(count("scope_walk", "use crate::report::db_subject::ScopeWalk as W;"), 1)
        self.assertEqual(count("scope_walk", "ScopeWalk::bulk(x); HitLoads::other(y)"), 0)
        self.assertEqual(count("scope_walk", "/// [`HitLoads::of`]"), 0)

    def test_scope_index_counts_every_name_that_ends_in_it(self) -> None:
        self.assertEqual(count("scope_index", "use crate::seqid::id_scope::{f, ScopeIndex};"), 1)
        self.assertEqual(count("scope_index", "let mut i = ScopeIndex::default();"), 1)
        self.assertEqual(count("scope_index", "struct ArchiveScopeIndex { own: u32 }"), 1)
        self.assertEqual(count("scope_index", "struct ScopeIndexes;"), 0)

    def test_query_scope_new_counts_the_forms_that_build_one(self) -> None:
        built = [
            "QueryScope::of_shown(ids)",
            "crate::blastinput::query_batch::QueryScope::default()",
            "f(&crate::blastinput::query_batch::QueryScope::default)",
            "QueryScope { keys }",
            "ids.collect::<QueryScope>()",
            "impl Default for QueryScope {}",
            "#[derive(Debug)]\nunsafe impl Send for QueryScope {}",
            "use crate::blastinput::query_batch::QueryScope as Batch;",
        ]
        for code in built:
            self.assertEqual(count("query_scope_new", code), 1, code)
        not_built = [
            "fn f(scope: &QueryScope) -> bool {}",
            "fn f() -> crate::blastinput::query_batch::QueryScope {}",
            "fn f<'s>(of: impl Fn(usize) -> &'s QueryScope) {}",
            "fn f<'s>(of: impl Fn(usize) -> &'s crate::blastinput::query_batch::QueryScope,) {}",
            "use crate::blastinput::query_batch::{QueryScope, QueryScopes};",
            "QueryScopes::new(); BatchQueryScope::default()",
            "/// `QueryScope::of_shown`",
        ]
        for code in not_built:
            self.assertEqual(count("query_scope_new", code), 0, code)


class RatchetTests(unittest.TestCase):
    def test_listed_counts_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            code, out = run(root, ["LOSAT/src/a.rs\thas_key\t1"])
            self.assertEqual(code, 0, out)
            self.assertIn("unexpected=0\tstale=0", out)

    def test_a_new_file_or_a_higher_count_is_unexpected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\nmod b;\n", "a.rs": HAS_KEY, "b.rs": HAS_KEY})
            code, out = run(root, ["LOSAT/src/a.rs\thas_key\t1"])
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/b.rs\thas_key\t1 sites, 0 listed\tlines 2\t", out)
            self.assertNotIn("LOSAT/src/a.rs", out)
            write(root, "LOSAT/src/a.rs", HAS_KEY + "fn g(s: &Scope) -> bool { s.has_key(&[]) }\n")
            code, out = run(root, ["LOSAT/src/a.rs\thas_key\t1", "LOSAT/src/b.rs\thas_key\t1"])
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tLOSAT/src/a.rs\thas_key\t2 sites, 1 listed\tlines 2,4\t",
                          out)

    def test_a_count_below_its_row_is_stale(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            code, out = run(root, ["LOSAT/src/a.rs\thas_key\t2", "LOSAT/src/a.rs\tscope_walk\t1"])
            self.assertEqual(code, 1)
            self.assertIn(
                "STALE\tLOSAT/src/a.rs\thas_key\t1 sites, 2 listed\tlines 2\tlower the row to 1",
                out,
            )
            self.assertIn(
                "STALE\tLOSAT/src/a.rs\tscope_walk\t0 sites, 1 listed\t-\tremove the row", out
            )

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
                "LOSAT/src/a.rs\thas_key\t2\t2,13",
                "LOSAT/src/named_tests.rs\thas_key\t1\t2",
            ])

    def test_the_scope_module_is_not_counted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {
                "lib.rs": "mod scope;\nmod blastinput;\n",
                "scope/mod.rs": "mod find;\n" + HAS_KEY + "fn w() { ScopeWalk::new(a, b); }\n",
                "scope/find.rs": HAS_KEY + "fn q() -> QueryScope { QueryScope::default() }\n",
                "blastinput/mod.rs": "mod query_batch;\n",
                # query_batch.rs builds query scopes: only its other kinds count.
                "blastinput/query_batch.rs": HAS_KEY + "fn q() { QueryScope::default(); }\n",
            })
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0)
            self.assertEqual(out.splitlines(), [
                "file\tkind\tcount\tlines",
                "LOSAT/src/blastinput/query_batch.rs\thas_key\t1\t2",
            ])
            self.assertFalse(ratchet.in_scope_module("scopes/a.rs"))
            self.assertTrue(ratchet.in_scope_module("scope.rs"))

    def test_a_malformed_list_stops_the_check(self) -> None:
        bad = [
            ["LOSAT/src/a.rs\thas_key"],
            ["LOSAT/src/a.rs\thas_keys\t1"],
            ["LOSAT/src/a.rs\thas_key\t0"],
            ["LOSAT/src/a.rs\thas_key\tone"],
            ["LOSAT/src/a.rs\thas_key\t1", "LOSAT/src/a.rs\thas_key\t1"],
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree(root, {"lib.rs": "mod a;\n", "a.rs": HAS_KEY})
            for rows in bad:
                code, out = run(root, rows)
                self.assertEqual(code, 2, rows)
                self.assertIn("scope-site ratchet error", out)
            write(root, "LOSAT/tests/scope_sites.tsv", "LOSAT/src/a.rs\thas_key\t1\n")
            self.assertEqual(run(root)[0], 2)

    def test_a_tree_without_the_crate_stops_the_check(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(run(Path(tmp), [])[0], 2)


if __name__ == "__main__":
    unittest.main()
