#!/usr/bin/env python3
"""Tests for the module-edge ratchet (`check_module_edges.py`).

No NCBI counterpart: the checker reads LOSAT's own module structure.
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


CHECKER_PATH = Path(__file__).with_name("check_module_edges.py")
SPEC = importlib.util.spec_from_file_location("module_edges_ratchet", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
ratchet = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = ratchet
SPEC.loader.exec_module(ratchet)

LIB = "mod a;\nmod b;\nmod c;\nmod d;\n"


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


class TreeTestCase(unittest.TestCase):
    """A crate with the top-level modules a, b, c and d; `tree` replaces or adds files of src/."""

    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.tree({"lib.rs": LIB, "a.rs": "", "b.rs": "", "c.rs": "", "d.rs": ""})

    def tree(self, files: dict[str, str]) -> None:
        for rel, text in files.items():
            write(self.root, f"LOSAT/src/{rel}", text)

    def rows(self, *rows: str) -> None:
        write(self.root, "LOSAT/tests/module_edges.tsv",
              "# comment\nsrc\tdst\tscope\n" + "".join(row.replace(" ", "\t") + "\n" for row in rows))

    def edges(self) -> dict[str, tuple[int, int]]:
        """`src dst` -> (code sites, test sites), with the paths that hide their module as `src crate`."""
        graph = ratchet.scan(self.root)
        return {f"{edge.src} {edge.dst}": (len(edge.code), len(edge.test))
                for edge in [*graph.edges.values(), *graph.opaque.values()]}

    def run_check(self, *extra: str) -> tuple[int, list[str]]:
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            code = ratchet.main(["--root", str(self.root), *extra])
        return code, out.getvalue().splitlines()

    def findings(self, *extra: str) -> list[str]:
        """The kind and the edge of each finding (`STALE a -> b`)."""
        code, lines = self.run_check(*extra)
        found = [" ".join(line.split("\t")[:2]) for line in lines if line.count("\t") >= 4]
        self.assertEqual(code, 1 if found else 0, lines)
        return found

    def commit(self) -> str:
        def git(*args: str) -> str:
            return subprocess.run(
                ["git", "-C", str(self.root), "-c", "user.name=t", "-c", "user.email=t@example.com",
                 "-c", "commit.gpgsign=false", *args],
                check=True, capture_output=True, text=True).stdout.strip()

        git("init", "-q")
        git("add", "-A")
        git("commit", "-q", "-m", "base")
        return git("rev-parse", "HEAD")


class EdgeTests(TreeTestCase):
    def test_each_way_to_name_a_module(self) -> None:
        for text in (
            "use crate::b::f;",
            "use crate::{b::{f, g as h}, a::own};",
            "pub use crate::b::f;",
            "use super::b::f;",
            "use self::super::b::f;",
            "mod inner { use super::super::b::f; }",
            "fn x() -> crate::b::T { todo!() }",
            "fn x(v:crate::b::T) {}",
            "macro_rules! m { () => { $crate::b::f() }; }",
            "fn x() { crate::b::m!(); }",
            'const T: &str = include_str!("b/help.txt");',
            'const T: &str = include_str!(r"b/help.txt");',
            'const T: &[u8] = include_bytes!("b/help.bin");',
            'include!("b.rs");',
        ):
            with self.subTest(text):
                self.tree({"a.rs": text})
                self.assertEqual(list(self.edges()), ["a b"])

    def test_what_is_not_a_reference(self) -> None:
        self.tree({"a.rs": (
            "//! crate::b::f\n"
            "/* crate::b::f */\n"
            'const S: &str = "crate::b::f";\n'
            'const T: &str = include_str!("../tests/b/help.txt");\n'
            "use crate::a::own;\n"
            "mod inner { use super::own; pub(in crate::a) fn f() {} pub(in super::super) fn g() {} }\n"
            "use other::crate_b::b;\nuse my_crate::b::f;\nuse x::crate::b::f;\n"
        ), "a/child.rs": 'const T: &str = include_str!("b/help.txt");\n'})
        self.assertEqual(self.edges(), {})

    def test_a_child_file_belongs_to_its_top_level_module(self) -> None:
        self.tree({
            "a.rs": '#[cfg(test)]\n#[path = "a_tests.rs"]\nmod tests;\nmod child;\n',
            "a_tests.rs": "use super::super::c::f;\n",
            "a/child.rs": "use super::super::b::f;\n#[cfg(test)]\nfn t() { crate::b::f(); crate::d::f(); }\n",
            "b.rs": "mod child;\n",
            "b/child.rs": 'const T: &str = include_str!("../d/help.txt");\n',
        })
        self.assertEqual(self.edges(), {"a b": (1, 1), "a c": (0, 1), "a d": (0, 1), "b d": (1, 0)})

    def test_a_module_of_test_builds_only_is_open_to_every_test(self) -> None:
        user = "#[cfg(test)]\nmod tests { use crate::help::run; }\n"
        self.tree({"lib.rs": LIB + "#[cfg(test)]\nmod help;\n", "help.rs": "", "a.rs": user})
        self.assertEqual(self.edges(), {})
        self.tree({"a.rs": user + "use crate::help::run;\n"})
        self.assertEqual(self.edges(), {"a help": (1, 0)})
        self.tree({"lib.rs": LIB + "mod help;\n", "a.rs": user})
        self.assertEqual(self.edges(), {"a help": (0, 1)})

    def test_a_module_in_no_build_of_the_product_may_name_any(self) -> None:
        self.tree({"help.rs": "use super::*;\nuse crate::b::f;\nmod child;\n",
                   "help/child.rs": "use crate::c::f;\n"})
        product = {"help crate": (1, 0), "help b": (1, 0), "help c": (1, 0)}
        for cfg, edges in (
            ("#[cfg(test)]\n", {}),
            ("#[cfg(losat_fuzz)]\n", {}),
            ("#[cfg(any(test, unix))]\n", product),
            ("#[cfg(test)]\nmod help;\n#[cfg(not(test))]\n", product),
        ):
            with self.subTest(cfg):
                self.tree({"lib.rs": LIB + cfg + "mod help;\n"})
                self.assertEqual(self.edges(), edges)

    def test_a_file_shared_with_the_product_still_counts(self) -> None:
        self.tree({"lib.rs": LIB + "#[cfg(losat_fuzz)]\nmod help;\n", "a.rs": "mod part;\n",
                   "a/part.rs": "use crate::b::f;\n", "help.rs": '#[path = "a/part.rs"]\nmod part;\n'})
        self.assertEqual(list(self.edges().values()), [(1, 0)])

    def test_names_that_lib_rs_gives(self) -> None:
        self.tree({
            "lib.rs": LIB + (
                "pub use b::f;\npub use self::c::inner::g as renamed;\npub use c::{part::{self}};\n"
                "const VERSION: &str = \"\";\npub const fn cf() { crate::b::f() }\nfn plain() {}\n"
                "macro_rules! release { () => {}; }\npub use std::path::PathBuf;\nextern crate alloc;\n"
                "mod inline { use crate::d::f; pub fn hidden() {} mod nested {} }\n"
            ),
            "a.rs": ("use crate::{f, renamed, VERSION, PathBuf};\nuse crate::alloc::vec;\n"
                     "fn x() { crate::release!(); crate::cf(); crate::plain(); }\n"),
            "b.rs": "use crate::inline::hidden;\nuse crate::part::x;\n",
        })
        self.assertEqual(self.edges(), {
            "a b": (1, 0), "a c": (1, 0), "b c": (1, 0), "b inline": (1, 0), "inline d": (1, 0)})
        for name in ("hidden", "nested"):  # names of an inline module, not of the root
            self.tree({"b.rs": f"use crate::{name};\n"})
            self.assertIn("b crate", self.edges())

    def test_a_name_that_lib_rs_takes_through_its_own_import(self) -> None:
        self.tree({
            "lib.rs": LIB + "pub use inner::g;\nuse b::inner;\nuse c as cc;\npub(crate) use cc::T;\nuse x::x;\n",
            "a.rs": "use crate::g;\nuse crate::T;\nuse crate::x;\n",
        })
        self.assertEqual(self.edges(), {"a b": (1, 0), "a c": (1, 0)})

    def test_a_module_goes_before_an_item_of_its_name(self) -> None:
        self.tree({"lib.rs": LIB + "pub fn b() {}\n", "a.rs": "use crate::b::f;\n"})
        self.assertEqual(self.edges(), {"a b": (1, 0)})

    def test_largest_cycle(self) -> None:
        self.assertEqual(ratchet.largest_cycle([("a", "b"), ("b", "c")]), [])
        self.assertEqual(
            ratchet.largest_cycle([("a", "b"), ("b", "a"), ("b", "c"), ("c", "d"), ("d", "e"), ("e", "c")]),
            ["c", "d", "e"],
        )


class ListTests(TreeTestCase):
    def test_a_listed_edge_passes_and_the_last_line_counts(self) -> None:
        self.tree({"a.rs": "use crate::b::f;", "b.rs": "use crate::a::f;\n#[cfg(test)]\nuse crate::c::f;"})
        self.rows("a b code", "b a code", "b c test")
        code, lines = self.run_check()
        self.assertEqual((code, lines), (0, [
            "module-edge ratchet: 4 modules, 3 edges (2 in code, 1 in test code only), largest cycle "
            "in code 2 modules, 0 findings"]))

    def test_unexpected(self) -> None:
        self.tree({"a.rs": "use crate::b::f;\nuse crate::c::f;\n", "b.rs": "#[cfg(test)]\nuse crate::c::f;\n"})
        self.rows("a b test")
        self.assertEqual(self.findings(), ["UNEXPECTED a -> b", "UNEXPECTED a -> c", "UNEXPECTED b -> c"])

    def test_stale(self) -> None:
        self.tree({"a.rs": "#[cfg(test)]\nuse crate::b::f;\n"})
        self.rows("a b code", "a c code", "gone b code")
        self.assertEqual(self.findings(), ["STALE a -> b", "STALE a -> c", "STALE gone -> b"])

    def test_a_path_that_hides_its_module_is_unexpected(self) -> None:
        self.rows()
        for text in ("use super::*;", "use crate::*;", "use crate::{self as root};", "use crate as root;",
                     "extern crate self as root;",
                     "mod inner { use super::super::*; }", "fn x() { crate::unknown!(); }"):
            with self.subTest(text):
                self.tree({"a.rs": text})
                self.assertEqual(self.findings(), ["UNEXPECTED a -> crate"])

    def test_list_gives_the_rows(self) -> None:
        self.tree({"a.rs": "use crate::b::f;\n#[cfg(test)]\nuse crate::c::f;\n"})
        code, lines = self.run_check("--list")
        self.assertEqual(code, 0)
        self.assertEqual(["\t".join(line.split("\t")[:3]) for line in lines],
                         ["src\tdst\tscope", "a\tb\tcode", "a\tc\ttest"])

    def test_what_cannot_be_read_exits_2(self) -> None:
        self.rows()
        for files in ({"lib.rs": LIB + "pub use b::*;\n"}, {"lib.rs": LIB + "pub use b::{f as g};\n"},
                      {"lib.rs": LIB + "extern crate self as me;\n"}, {"lib.rs": LIB + "mod missing;\n"}):
            with self.subTest(files):
                self.tree(files)
                self.assertEqual(self.run_check()[0], 2)
        self.tree({"lib.rs": LIB})
        self.rows("a b both")
        self.assertEqual(self.run_check()[0], 2)


class BaseTests(TreeTestCase):
    def test_a_row_can_only_go(self) -> None:
        self.tree({"a.rs": "use crate::b::f;\nuse crate::c::f;\n#[cfg(test)]\nuse crate::d::f;\n"})
        self.rows("a b code", "a c code", "a d test")
        base = self.commit()
        self.tree({"a.rs": "use crate::b::f;\n#[cfg(test)]\nuse crate::c::f;\n"})
        self.rows("a b code", "a c test")
        self.assertEqual(self.findings("--base", base), [])
        self.tree({"a.rs": "use crate::b::f;\nuse crate::d::f;\n", "b.rs": "use crate::a::f;\n"})
        self.rows("a b code", "a d code", "b a code")
        self.assertEqual(self.findings(), [])
        self.assertEqual(self.findings("--base", base), ["ADDED a -> d", "ADDED b -> a"])

    def test_the_edges_of_a_new_module_may_be_listed(self) -> None:
        self.rows()
        base = self.commit()
        self.tree({"lib.rs": LIB + "mod new;\n", "new.rs": "use crate::a::f;\n", "b.rs": "use crate::new::f;\n"})
        self.rows("b new code", "new a code")
        self.assertEqual(self.findings("--base", base), [])

    def take_over(self, *rows: str) -> list[str]:
        """The findings after `b` (b -> c, b -> d in tests, c -> b in tests, d -> b) went, with these
        edges in the code and the list."""
        self.tree({"b.rs": "use crate::c::f;\n#[cfg(test)]\nuse crate::d::f;\n",
                   "c.rs": "#[cfg(test)]\nuse crate::b::f;\n", "d.rs": "use crate::b::f;\n"})
        self.rows("b c code", "b d test", "c b test", "d b code")
        base = self.commit()
        texts = dict.fromkeys("acd", "")
        for src, dst, scope in map(str.split, rows):
            texts[src] += ("#[cfg(test)]\n" if scope == "test" else "") + f"use crate::{dst}::f;\n"
        self.tree({"lib.rs": LIB.replace("mod b;\n", "")} | {f"{m}.rs": text for m, text in texts.items()})
        self.rows(*rows)
        self.assertEqual(self.findings(), [])
        return self.findings("--base", base)

    def test_a_module_takes_over_the_edges_of_one_that_goes(self) -> None:
        self.assertEqual(self.take_over("a c code", "a d test", "c a test", "d a code"), [])

    def test_a_take_over_brings_no_other_edge(self) -> None:
        self.assertEqual(self.take_over("a c code", "a d test", "d a code", "c d code"), ["ADDED c -> d"])

    def test_a_take_over_does_not_turn_a_test_edge_into_code(self) -> None:
        self.assertEqual(self.take_over("a c code", "a d code", "d a code"), ["ADDED a -> d"])

    def test_a_take_over_does_not_turn_a_users_test_edge_into_code(self) -> None:
        self.assertEqual(self.take_over("a c code", "c a code", "d a code"), ["ADDED c -> a"])

    def test_one_module_takes_over(self) -> None:
        self.assertEqual(self.take_over("a c code", "a d test", "d a code", "d c code"), ["ADDED d -> c"])

    def test_a_base_without_the_list_is_noted_and_a_missing_base_exits_2(self) -> None:
        base = self.commit()
        self.rows()
        code, lines = self.run_check("--base", base)
        self.assertEqual((code, lines[0].split("\t")[0]), (0, "NOTE"))
        self.assertEqual(self.run_check("--base", "0" * 40)[0], 2)


if __name__ == "__main__":
    unittest.main()
