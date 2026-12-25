#!/usr/bin/env python3
"""Tests for the program-edge ratchet (`check_program_edges.py`).

No NCBI counterpart: the checker reads LOSAT's own module structure.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).with_name("check_program_edges.py")
SPEC = importlib.util.spec_from_file_location("program_edges_ratchet", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
ratchet = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = ratchet
SPEC.loader.exec_module(ratchet)

PROGRAMS = ("blastn", "blastp", "blastx", "common", "psiblast", "tblastn", "tblastx")

# The fixtures' one source root. Paths under it are written from this name: the crate split's move
# script rewrites a literal `LOSAT/src/<moved file>` in tracked text to `LOSAT/core/src/...`, and a
# fixture of one crate must keep its files under LOSAT/src.
SRC = "LOSAT/src"


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def make_tree(root: Path, files: dict[str, str]) -> None:
    """A crate with `algorithm::<program>` for every program; `files` (under LOSAT/src/algorithm/)
    replace or add files."""
    write(root, "LOSAT/src/lib.rs", "pub mod algorithm;\npub mod utils;\n")
    write(root, "LOSAT/src/utils.rs", "pub fn h() {}\n")
    write(root, "LOSAT/src/algorithm/mod.rs", "".join(f"pub mod {p};\n" for p in PROGRAMS))
    for program in PROGRAMS:
        write(root, f"LOSAT/src/algorithm/{program}/mod.rs", "pub fn f() {}\n")
    for rel, text in files.items():
        write(root, f"LOSAT/src/algorithm/{rel}", text)


def edges(root: Path) -> dict[tuple[str, str], tuple[str, int, int]]:
    """(src, dst) -> (scope, code sites, test sites)."""
    found = ratchet.find_edges(root)
    return {key: (edge.scope, len(edge.code), len(edge.test)) for key, edge in found.items()}


def run(root: Path, rows: list[str] | None, *extra: str) -> tuple[int, str]:
    if rows is not None:
        write(root, "LOSAT/tests/program_edges.tsv",
              "# comment\nsrc\tdst\tscope\n" + "".join(f"{row}\n" for row in rows))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = ratchet.main(["--root", str(root), *extra])
    return code, out.getvalue()


class MaskingTests(unittest.TestCase):
    def test_masking_keeps_offsets_and_newlines(self) -> None:
        text = 'let a = "x\ny"; // c\n/* a /* b */ c */ let b = \'"\';\n'
        masked = ratchet.mask(text)
        self.assertEqual(len(masked), len(text))
        self.assertEqual(masked.count("\n"), text.count("\n"))
        self.assertNotIn("x", masked)
        self.assertIn("let b", masked)
        self.assertNotIn('"', masked)

    def test_mentions_in_comments_doc_comments_and_strings_are_not_references(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"blastn/mod.rs": (
                "//! Uses crate::algorithm::blastp::a (inner doc comment).\n"
                "/// See crate::algorithm::blastp::b.\n"
                "// crate::algorithm::blastp::c\n"
                "/* outer /* nested crate::algorithm::blastp::d */ crate::algorithm::blastp::e */\n"
                "/** crate::algorithm::blastp::f */\n"
                'const S: &str = "crate::algorithm::blastp::g \\" crate::algorithm::blastp::h";\n'
                # Read as a plain string, the mention would sit between two strings, in code.
                'const R: &str = r#"a " crate::algorithm::blastp::i " b"#;\n'
                'const B: &[u8] = br"crate::algorithm::blastp::j";\n'
                'const BS: &[u8] = b"crate::algorithm::blastp::k";\n'
                'const CS: &core::ffi::CStr = c"crate::algorithm::blastp::l";\n'
                "const Q: char = '\"';\n"
                "fn keep<'a>(x: &'a str) -> &'a str { x }\n"
                "pub fn real() { crate::algorithm::common::m(); }\n"
            )})
            self.assertEqual(edges(root), {("blastn", "common"): ("code", 1, 0)})

    def test_dollar_crate_is_not_a_reference(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"blastn/mod.rs": (
                "macro_rules! m { () => { $crate::algorithm::blastp::f() }; }\n"
                "macro_rules! n { () => { $crate :: algorithm::blastp::f() }; }\n"
            )})
            self.assertEqual(edges(root), {})


class ResolutionTests(unittest.TestCase):
    def test_a_use_group_gives_one_edge_per_program(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"tblastx/mod.rs": (
                "use crate::algorithm::{\n"
                "    blastn::{a, b::c},\n"
                "    common::{self, d as e},\n"
                "    tblastx::own,\n"
                "};\n"
                "use crate::algorithm::blastn::*;\n"
                "use crate::utils::h;\n"
            )})
            self.assertEqual(
                edges(root),
                {("tblastx", "blastn"): ("code", 3, 0), ("tblastx", "common"): ("code", 2, 0)},
            )

    def test_super_chains_from_an_inline_test_module(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"blastp/mod.rs": (
                "use super::super::utils::h;\n"  # the crate root's utils: no edge
                "use super::common::g;\n"
                "mod inner {\n"
                "    pub use super::super::blastn::f;\n"
                "}\n"
                "#[cfg(test)]\n"
                "mod tests {\n"
                "    use super::super::tblastx::f;\n"
                "    use super::inner::f as same_program;\n"
                "}\n"
            )})
            self.assertEqual(
                edges(root),
                {
                    ("blastp", "blastn"): ("code", 1, 0),
                    ("blastp", "common"): ("code", 1, 0),
                    ("blastp", "tblastx"): ("test", 0, 1),
                },
            )

    def test_self_super_is_a_super_chain(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"blastn/mod.rs": (
                "mod inner {\n"
                "    pub use self::super::super::common::f;\n"
                "}\n"
            )})
            self.assertEqual(edges(root), {("blastn", "common"): ("code", 1, 0)})

    def test_super_chains_from_a_path_child(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastx/mod.rs": "pub mod search;\npub mod query;\n",
                "blastx/query.rs": "pub fn q() {}\n",
                # algorithm::blastx::search::flow, though the file sits next to search.rs
                "blastx/search.rs": '#[path = "x_flow.rs"]\nmod flow;\n',
                "blastx/x_flow.rs": (
                    "use super::super::query::q;\n"
                    "use super::super::super::tblastx::f;\n"
                    "use super::super::super::super::utils::h;\n"
                ),
            })
            self.assertEqual(edges(root), {("blastx", "tblastx"): ("code", 1, 0)})


class AlgorithmModuleTests(unittest.TestCase):
    """A path that names `algorithm` itself would hide the program it reaches."""

    FORMS = {
        "glob": "use super::*;\npub fn g() { blastx::f(); }\n",
        "bare import": "use crate::algorithm;\npub fn g() { algorithm::blastx::f(); }\n",
        "alias": "use crate::algorithm as a;\npub fn g() { a::blastx::f(); }\n",
    }

    def test_each_form_is_unexpected(self) -> None:
        for form, text in self.FORMS.items():
            with self.subTest(form), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                make_tree(root, {"common/mod.rs": text})
                self.assertEqual(edges(root), {})
                code, out = run(root, [])
                self.assertEqual(code, 1, out)
                self.assertIn(
                    "UNEXPECTED\tcommon -> algorithm\tcode\tLOSAT/src/algorithm/common/mod.rs:1\t"
                    "crate::algorithm\tnames the algorithm module itself",
                    out,
                )
                self.assertIn("edges=0\tlisted=0\tunexpected=1\tstale=0\tupward=0", out)

    def test_an_item_of_algorithm_mod_rs_is_unexpected_and_a_child_module_is_not(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "mod.rs": "".join(f"pub mod {p};\n" for p in PROGRAMS)
                + "pub mod shared;\npub use blastx::f as g;\n",
                "shared.rs": "pub fn s() {}\n",
                "blastn/mod.rs": (
                    "pub fn h() { crate::algorithm::g(); }\n"
                    "pub fn i() { crate::algorithm::shared::s(); }\n"
                    "#[cfg(test)]\nmod tests {\n    use super::*;\n}\n"
                ),
            })
            graph = ratchet.scan(root)
            self.assertEqual(graph.edges, {})
            self.assertEqual(list(graph.opaque), ["blastn"])
            self.assertEqual(
                [site.reference() for site in graph.opaque["blastn"].code], ["crate::algorithm::g"]
            )


class TestCodeTests(unittest.TestCase):
    def test_a_file_declared_by_cfg_test_mod_counts_as_test(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastn/mod.rs": "#[cfg(test)]\nmod t;\nmod inner;\n",
                "blastn/t.rs": "use crate::algorithm::common::x;\nmod deeper;\n",
                "blastn/t/deeper.rs": "use crate::algorithm::blastp::y;\n",
                "blastn/inner.rs": "#![cfg(test)]\nuse crate::algorithm::tblastx::z;\n",
            })
            self.assertEqual(
                edges(root),
                {
                    ("blastn", "blastp"): ("test", 0, 1),
                    ("blastn", "common"): ("test", 0, 1),
                    ("blastn", "tblastx"): ("test", 0, 1),
                },
            )

    def test_cfg_predicates_tests_statements_and_fields(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"tblastn/mod.rs": (
                '#[cfg(any(test, target_arch = "wasm32"))]\n'
                "use crate::algorithm::common::a;\n"
                "#[cfg(not(test))]\n"
                "use crate::algorithm::tblastx::b;\n"
                '#[cfg(all(test, feature = "parallel"))]\n'
                "use crate::algorithm::blastp::c;\n"
                "#[test]\n"
                "#[ignore]\n"
                "fn t() { crate::algorithm::blastn::d(); }\n"
                "struct S {\n"
                "    #[cfg(test)]\n"
                "    probe: std::collections::HashMap<u32, crate::algorithm::blastx::E>,\n"
                "    kept: u32,\n"
                "}\n"
                "fn g() {\n"
                "    #[cfg(test)]\n"
                "    let _ = crate::algorithm::psiblast::h();\n"
                "    #[cfg(test)]\n"
                "    if true { crate::algorithm::psiblast::i(); }\n"
                "    crate::algorithm::psiblast::j();\n"
                "}\n"
            )})
            self.assertEqual(
                edges(root),
                {
                    ("tblastn", "blastn"): ("test", 0, 1),
                    ("tblastn", "blastp"): ("test", 0, 1),
                    ("tblastn", "blastx"): ("test", 0, 1),
                    ("tblastn", "common"): ("code", 1, 0),
                    ("tblastn", "psiblast"): ("code", 1, 2),
                    ("tblastn", "tblastx"): ("code", 1, 0),
                },
            )

    def test_a_cfg_test_match_arm_ends_at_its_body(self) -> None:
        text = (
            "fn f(x: u32, s: &S, k: u32) -> bool {\n"
            "    match x {\n"
            "        #[cfg(test)]\n"
            "        0 => { s.probe(k) }\n"
            "        1 => { s.kept(k) }\n"
            "        #[cfg(test)]\n"
            "        2 => if k > 0 { s.probe(k) } else { s.probe(0) }\n"
            "        3 => match k { 0 => s.kept(k), _ => false }\n"
            "        #[cfg(test)]\n"
            "        4 => s.probe(k),\n"
            "        5 => s.kept(k),\n"
            "        #[cfg(test)]\n"
            "        6 => 'a: loop { s.probe(k); break 'a false }\n"
            "        7 => s.kept(k),\n"
            "        #[cfg(test)]\n"
            "        8 => 'b: { s.probe(k) }\n"
            "        9 => s.kept(k),\n"
            "        #[cfg(test)]\n"
            "        10 => const { true }\n"
            "        _ => s.kept(k),\n"
            "    }\n"
            "}\n"
        )
        source = ratchet.SourceFile("x.rs", text)
        probes = [i for i in range(len(text)) if text.startswith("probe", i)]
        kept = [i for i in range(len(text)) if text.startswith("kept", i)]
        self.assertEqual([source.in_test(i) for i in probes], [True] * 6)
        self.assertEqual([source.in_test(i) for i in kept], [False] * 6)

    def test_which_cfg_predicates_require_test(self) -> None:
        requires = ratchet.cfg_requires_test
        self.assertTrue(requires("test"))
        self.assertTrue(requires("all(test,unix)"))
        self.assertTrue(requires("all(feature=,any(test,all(test,unix)))"))
        self.assertTrue(requires("any(test,all(test,unix))"))
        self.assertFalse(requires("any(test,target_arch=)"))
        self.assertFalse(requires("not(test)"))
        self.assertFalse(requires("all()"))
        self.assertFalse(requires("unix"))


class WalkTests(unittest.TestCase):
    def test_crate_roots_and_the_files_parsed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp)
            write(src, "lib.rs", "mod a;\n")
            write(src, "a.rs", "pub fn f() {}\n")
            write(src, "bin/tool.rs", "mod x;\n")  # a crate root: its modules sit beside it
            write(src, "bin/x.rs", "#[cfg(test)]\nmod /* c */ t;\n")
            write(src, "bin/x/t.rs", "")
            sources, contexts, existing = ratchet.walk_modules(src, roots=("bin/tool.rs", "lib.rs"))
            self.assertEqual(
                {rel: (ctx.modpath, ctx.test) for rel, ctx in contexts.items()},
                {
                    "bin/tool.rs": ((), False),
                    "bin/x.rs": (("x",), False),
                    "bin/x/t.rs": (("x", "t"), True),
                    "lib.rs": ((), False),
                    "a.rs": (("a",), False),
                },
            )
            self.assertEqual(existing, set(contexts))
            # only the files with the word `mod` are parsed; `parsed` reads the others once
            self.assertEqual(sorted(sources), ["bin/tool.rs", "bin/x.rs", "lib.rs"])
            first = ratchet.parsed(src, sources, "a.rs")
            self.assertIs(ratchet.parsed(src, sources, "a.rs"), first)
            self.assertIs(sources["a.rs"], first)
            self.assertEqual(set(ratchet.walk_modules(src)[1]), {"lib.rs", "a.rs"})


    def test_a_file_reached_again_as_code_is_not_parsed_without_mod(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp)
            write(src, "lib.rs", "#[cfg(test)]\nmod a;\nmod b;\n")
            write(src, "a.rs", '#[path = "c.rs"]\nmod c;\n')
            write(src, "b.rs", '#[path = "c.rs"]\nmod c;\n')
            write(src, "c.rs", "fn f() {}\n")
            sources, contexts, _ = ratchet.walk_modules(src)
            self.assertIs(contexts["c.rs"].test, False)
            self.assertNotIn("c.rs", sources)

    def test_a_test_module_may_take_a_file_from_outside_the_tree_and_code_may_not(self) -> None:
        # A unit test shares a support file under LOSAT/tests/ with the test targets (#[path]
        # leaving src/): the walk does not follow it. Code that leaves the tree, or a missing file
        # inside it, still stops the walk.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src = root / "src"
            write(root, "tests/support/mod.rs", "mod never_read;\n")
            write(src, "lib.rs", "#[cfg(test)]\nmod a_tests;\n")
            write(src, "a_tests.rs", '#[path = "../tests/support/mod.rs"]\nmod support;\n')
            _, contexts, existing = ratchet.walk_modules(src)
            self.assertEqual(set(contexts), {"lib.rs", "a_tests.rs"})
            self.assertEqual(existing, {"lib.rs", "a_tests.rs"})
            write(src, "a_tests.rs", '#[path = "../tests/gone.rs"]\nmod support;\n')
            self.assertEqual(set(ratchet.walk_modules(src)[1]), {"lib.rs", "a_tests.rs"})
            for lib, missing in (
                ('#[path = "../tests/support/mod.rs"]\nmod support;\n', "support"),
                ('#[cfg(test)]\n#[path = "gone.rs"]\nmod inside;\n', "inside"),
            ):
                write(src, "lib.rs", lib)
                with self.subTest(missing), self.assertRaises(ValueError) as caught:
                    ratchet.walk_modules(src)
                self.assertIn(f"no file found for `mod {missing};`", str(caught.exception))

    def test_a_file_that_is_not_utf8_is_named(self) -> None:
        # A bare UnicodeDecodeError names no file: the walk, `parsed` and the list name it.
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp)
            write(src, "lib.rs", "mod a;\n")
            (src / "a.rs").write_bytes(b"fn f() {} // \xff\n")
            (src / "b.rs").write_bytes(b"\xfe\n")
            (src / "list.tsv").write_bytes(b"src\tdst\tscope\n\xff\n")
            for read, name, at in ((lambda: ratchet.walk_modules(src), "a.rs", 13),
                                   (lambda: ratchet.parsed(src, {}, "b.rs"), "b.rs", 0),
                                   (lambda: ratchet.load_listed(src / "list.tsv"), "list.tsv", 14)):
                with self.subTest(name), self.assertRaises(ValueError) as caught:
                    read()
                self.assertEqual(str(caught.exception),
                                 f"{src / name}: not UTF-8 (invalid start byte at byte {at})")

    def test_every_masked_mod_declaration_has_the_word_in_the_raw_text(self) -> None:
        # The walk skips a file whose raw text has no MOD_WORD_RE match, which is sound only while
        # masking never makes `mod` + space + name out of text that has no word `mod`: a blanked
        # span neither ends in an identifier letter nor starts with one right after `mod`.
        befores = ["", " ", "\n", "x", "_", "1", "/* c */", "// c\n", '"s"', 'r"s"', 'r#"s"#', "b'x'",
                   'c"s"', "r#", "\u00a0", "\u2003", "\ufeff", "\u0301", "'a ", "#"]
        afters = [" x;", "  x {", " r#x;", "/* c */ x;", "\nx;", '"s" x;', 'r"s" x;', "r x;",
                   "\u00a0x;", "\u0301 x;", " x /* c */ ;", " // c\n x;"]
        words = ["mod", "modr", "rmod", "mo", "MOD"]
        for before in befores:
            for word in words:
                for after in afters:
                    text = before + word + after
                    raw = {m.start() for m in ratchet.MOD_WORD_RE.finditer(text)}
                    for m in ratchet.MOD_RE.finditer(ratchet.mask(text)):
                        self.assertIn(m.start(), raw, repr(text))


class OutcomeTests(unittest.TestCase):
    def tree(self, root: Path) -> None:
        """blastp -> blastn (code), tblastx -> common (test only)."""
        make_tree(root, {
            "blastp/mod.rs": "pub use crate::algorithm::blastn::f;\n",
            "tblastx/mod.rs": (
                "#[cfg(test)]\nmod tests {\n    use crate::algorithm::common::f;\n}\n"
            ),
        })

    def test_listed_edges_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, ["blastp\tblastn\tcode", "tblastx\tcommon\ttest"])
            self.assertEqual(code, 0, out)
            self.assertEqual(
                out.strip(),
                "program-edge ratchet\tedges=2\tlisted=2\tunexpected=0\tstale=0\tupward=0",
            )

    def test_a_new_edge_is_unexpected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, ["blastp\tblastn\tcode"])
            self.assertEqual(code, 1)
            self.assertIn(
                "UNEXPECTED\ttblastx -> common\ttest\tLOSAT/src/algorithm/tblastx/mod.rs:3\t"
                "crate::algorithm::common::f\t",
                out,
            )
            self.assertIn("unexpected=1\tstale=0\tupward=0", out)

    def test_a_listed_test_edge_that_gains_code_is_unexpected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, ["blastp\tblastn\ttest", "tblastx\tcommon\ttest"])
            self.assertEqual(code, 1)
            self.assertIn("UNEXPECTED\tblastp -> blastn\tcode (listed as test only)\t", out)
            self.assertIn("unexpected=1\tstale=0", out)

    def test_a_gone_edge_or_a_narrower_scope_is_stale(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            rows = ["blastp\tblastn\tcode", "tblastx\tcommon\tcode", "tblastn\tblastp\tcode"]
            code, out = run(root, rows)
            self.assertEqual(code, 1)
            self.assertIn("STALE\ttblastn -> blastp\tcode\t-\t-\tlisted but gone", out)
            self.assertIn(
                "STALE\ttblastx -> common\tcode\tLOSAT/src/algorithm/tblastx/mod.rs:3\t", out
            )
            self.assertIn("unexpected=0\tstale=2\tupward=0", out)

    def test_an_upward_edge_fails_even_when_listed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastn/mod.rs": "use crate::algorithm::tblastx::f;\n",
                "common/mod.rs": "use crate::algorithm::psiblast::f;\n",
                "blastp/mod.rs": "use crate::algorithm::psiblast::f;\n",
                "psiblast/mod.rs": "use crate::algorithm::blastp::f;\n",
            })
            listed = ["blastn\ttblastx\tcode", "blastp\tpsiblast\tcode", "psiblast\tblastp\tcode"]
            code, out = run(root, listed)
            self.assertEqual(code, 1)
            self.assertIn(
                "UPWARD\tblastn -> tblastx\tcode\tLOSAT/src/algorithm/blastn/mod.rs:1\t", out
            )
            # Nothing leaves common, even to a program outside LAYERS (reported once, as UPWARD).
            self.assertIn("UPWARD\tcommon -> psiblast\tcode\t", out)
            self.assertNotIn("UNEXPECTED", out)
            self.assertIn("edges=4\tlisted=3\tunexpected=0\tstale=0\tupward=2", out)

    def test_list_prints_every_edge_and_exits_0(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0)
            self.assertEqual(
                out.splitlines(),
                [
                    "src\tdst\tscope\tcode_sites\ttest_sites\tfirst_site\treference",
                    "blastp\tblastn\tcode\t1\t0\tLOSAT/src/algorithm/blastp/mod.rs:1\t"
                    "crate::algorithm::blastn::f",
                    "tblastx\tcommon\ttest\t0\t1\tLOSAT/src/algorithm/tblastx/mod.rs:3\t"
                    "crate::algorithm::common::f",
                ],
            )

    def test_a_malformed_list_or_tree_exits_2(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            for rows in (
                ["blastp\tblastn\tcode\textra"],
                ["blastp\tblastn\tsometimes"],
                ["blastp\tblastp\tcode"],
                ["blastp\tblastn\tcode", "blastp\tblastn\ttest"],
            ):
                self.assertEqual(run(root, rows)[0], 2, rows)
            write(root, "LOSAT/tests/program_edges.tsv", "blastp\tblastn\tcode\n")
            code, out = run(root, None)
            self.assertEqual(code, 2)
            self.assertIn("header", out)
            (root / "LOSAT/src/lib.rs").unlink()
            self.assertEqual(run(root, ["blastp\tblastn\tcode"])[0], 2)

    def test_a_module_under_algorithm_that_cannot_be_followed_exits_2(self) -> None:
        cases = {
            "no file found for `mod missing;`": {"blastn/mod.rs": "mod missing;\n"},
            "takes its path from `cfg_attr`": {
                "blastn/mod.rs": '#[cfg_attr(unix, path = "imp_unix.rs")]\nmod imp;\n',
                "blastn/imp.rs": "",
                "blastn/imp_unix.rs": "use crate::algorithm::blastp::f;\n",
            },
        }
        for message, files in cases.items():
            with self.subTest(message), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                make_tree(root, files)
                code, out = run(root, [])
                self.assertEqual(code, 2, out)
                self.assertIn("LOSAT/src/algorithm/blastn/mod.rs:", out)
                self.assertIn(message, out)

    def test_a_source_that_is_not_utf8_exits_2_and_is_named(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            (root / "LOSAT/src/algorithm/blastn/mod.rs").write_bytes(b"pub fn f() {} // \xff\n")
            code, out = run(root, [])
            self.assertEqual(code, 2, out)
            self.assertIn("LOSAT/src/algorithm/blastn/mod.rs: not UTF-8 (invalid start byte", out)

    def test_an_unresolved_module_outside_algorithm_is_not_read(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/src/lib.rs", "pub mod algorithm;\nmod elsewhere;\n")
            self.assertEqual(run(root, [])[0], 0)


def layers(root: Path, rows: list[str]) -> None:
    write(root, "LOSAT/tests/crate_layers.tsv",
          "# comment\nmodule\tcrate\n" + "".join(f"{row}\n" for row in rows))


def crate_lines(out: str, kind: str = "UPWARD-CRATE") -> list[tuple[str, ...]]:
    """The findings of one kind, without the hint column."""
    return [tuple(line.split("\t")[1:-1]) for line in out.splitlines()
            if line.startswith(kind + "\t")]


class CrateLayerTests(unittest.TestCase):
    BASE = ["crate\tlosat", "algorithm\tlosat", "utils\tcore"]

    def test_without_the_table_the_crate_layer_is_not_checked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"common/mod.rs": "pub fn f() {}\n"})
            write(root, "LOSAT/src/utils.rs", "pub fn h() { crate::algorithm::blastn::f(); }\n")
            code, out = run(root, [])
            self.assertEqual(code, 0)
            self.assertNotIn("crate-layer", out)

    def test_a_split_tree_does_not_read_the_table(self) -> None:
        # Once LOSAT/core/src exists a module's crate is the root of its file and the compiler
        # holds the layer: the table is not read (a reference it would forbid passes), and the
        # options that name it stop the check.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/core/src/lib.rs", "pub mod report;\n")
            write(root, "LOSAT/core/src/report.rs", "pub fn g() {}\n")
            write(root, f"{SRC}/utils.rs", "pub fn h() { crate::algorithm::blastn::f(); }\n")
            layers(root, self.BASE)
            code, out = run(root, [])
            self.assertEqual(code, 0, out)
            self.assertNotIn("crate-layer", out)
            table = str(root / "LOSAT/tests/crate_layers.tsv")
            for extra in (("--list-crate",), ("--crate-layers", table)):
                with self.subTest(extra=extra):
                    code, out = run(root, [], *extra)
                    self.assertEqual(code, 2, out)
                    self.assertIn("LOSAT/core/src exists: the crates are split", out)

    def test_programs_under_the_other_root_stop_the_check(self) -> None:
        # The other root holds only the programs' data files; code there would be edges that the
        # walk of LOSAT/src does not read.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/core/src/lib.rs", "")
            write(root, "LOSAT/core/src/algorithm/blastn/help.txt", "x\n")
            self.assertEqual(run(root, [])[0], 0)
            write(root, "LOSAT/core/src/algorithm/blastn/x.rs", "")
            code, out = run(root, [])
            self.assertEqual(code, 2, out)
            self.assertIn("LOSAT/core/src/algorithm/ holds Rust files", out)

    def test_code_and_test_references_from_core_to_losat(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"blastn/mod.rs": "use crate::report::g;\npub fn f() {}\n"})
            write(root, "LOSAT/src/lib.rs", "pub mod algorithm;\npub mod utils;\npub mod report;\n")
            write(root, f"{SRC}/report/mod.rs",
                  "pub mod archive;\nuse crate::{algorithm::blastn::f, utils::h};\n"
                  "pub fn g() {}\n#[cfg(test)]\nmod tests {\n"
                  "    fn t() { crate::algorithm::blastp::f(); crate::utils::h(); }\n}\n")
            write(root, "LOSAT/src/report/archive.rs",
                  "pub fn g() { super::super::algorithm::blastx::f(); }\n")
            layers(root, self.BASE + ["report\tcore"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out), [
                ("report", "algorithm::blastn", "code", f"{SRC}/report/mod.rs:2",
                 "crate::algorithm::blastn::f"),
                ("report::archive", "algorithm::blastx", "code", "LOSAT/src/report/archive.rs:1",
                 "crate::algorithm::blastx::f"),
                ("report::tests", "algorithm::blastp", "test", f"{SRC}/report/mod.rs:6",
                 "crate::algorithm::blastp::f"),
            ])
            self.assertIn("crate-layer check\tmodules=13\trows=4\tupward=3\tcode=2\ttest=1\t"
                          "cross_impl=0\tunlisted=0\tstale=0", out)
            # the program layer's lines come first and are those of a run without the table
            self.assertTrue(out.startswith("program-edge ratchet\tedges=0"))

    def test_bare_child_self_glob_and_alias_paths(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/src/lib.rs", "pub mod algorithm;\npub mod utils;\npub mod cli;\n")
            write(root, f"{SRC}/cli.rs",
                  "pub mod main_entry;\npub mod reader;\npub fn a() { main_entry::run(); }\n"
                  "pub fn b() { self::main_entry::run(); }\nuse main_entry::{run as r};\n")
            write(root, "LOSAT/src/cli/main_entry.rs", "pub fn run() {}\n")
            write(root, f"{SRC}/cli/reader.rs", "use super::*;\npub fn c() { main_entry::run(); }\n")
            write(root, "LOSAT/src/utils.rs",
                  "use crate::cli as c;\npub fn d() { c::main_entry::run(); }\n"
                  "pub fn e() { std::mem::drop(1); Vec::<u8>::new(); c::reader::c(); }\n")
            layers(root, self.BASE + ["cli\tcore", "cli::main_entry\tlosat"])
            code, out = run(root, [], "--list-crate")
            self.assertEqual(code, 0)
            self.assertEqual([tuple(line.split("\t")) for line in out.splitlines()], [
                ("src", "dst", "scope", "site", "site_scope", "reference"),
                ("cli", "cli::main_entry", "code", f"{SRC}/cli.rs:3", "code",
                 "crate::cli::main_entry::run"),
                ("cli", "cli::main_entry", "code", f"{SRC}/cli.rs:4", "code",
                 "crate::cli::main_entry::run"),
                ("cli", "cli::main_entry", "code", f"{SRC}/cli.rs:5", "code",
                 "crate::cli::main_entry::run"),
                ("cli::reader", "cli::main_entry", "code", f"{SRC}/cli/reader.rs:2", "code",
                 "crate::cli::main_entry::run"),
                ("utils", "cli::main_entry", "code", "LOSAT/src/utils.rs:2", "code",
                 "crate::cli::main_entry::run"),
                # a losat module declared in a core file
                ("NESTED", "cli::main_entry", "cli", "code", "LOSAT/src/cli.rs:1",
                 "LOSAT/src/cli/main_entry.rs"),
            ])

    def test_a_level_3_row_and_items_of_lib_rs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"common/mod.rs": "pub mod database;\npub fn f() {}\n",
                             "common/database.rs": "use super::f;\nuse crate::NCBI_VERSION;\n"
                                                   "pub fn g() { crate::main_entry(); }\n"})
            write(root, "LOSAT/src/lib.rs",
                  "pub mod algorithm;\npub mod utils;\npub(crate) const NCBI_VERSION: &str = \"x\";\n"
                  "pub use utils::h as main_entry;\n")
            layers(root, self.BASE + ["NCBI_VERSION\tcore", "algorithm::common::database\tcore"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out), [
                ("algorithm::common::database", "algorithm::common", "code",
                 "LOSAT/src/algorithm/common/database.rs:1", "crate::algorithm::common::f"),
                ("algorithm::common::database", "crate", "code",
                 "LOSAT/src/algorithm/common/database.rs:3", "crate::main_entry"),
            ])

    def test_a_core_module_naming_a_re_exported_core_module_by_its_losat_path(self) -> None:
        # `algorithm/common/mod.rs` keeps the old path of `blastinput::database` (core) by
        # `pub(crate) use` for its losat users. The resolver does not follow the re-export: a core
        # module that names the old path uses the losat module `algorithm::common`, and names the
        # new path instead.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"common/mod.rs": "pub(crate) use crate::blastinput::database;\n"
                                              "pub fn f() { database::open(); }\n"})
            write(root, "LOSAT/src/lib.rs",
                  "pub mod algorithm;\npub mod utils;\npub mod blastinput;\npub mod report;\n")
            write(root, f"{SRC}/blastinput/mod.rs", "pub(crate) mod database;\n")
            write(root, f"{SRC}/blastinput/database.rs", "pub(crate) fn open() {}\n")
            write(root, "LOSAT/src/report.rs",
                  "pub fn g() { crate::algorithm::common::database::open(); }\n"
                  "pub fn h() { crate::blastinput::database::open(); }\n"
                  "use crate::algorithm::common::database as d;\npub fn k() { d::open(); }\n")
            layers(root, self.BASE + ["blastinput\tcore", "report\tcore"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out), [
                ("report", "algorithm::common", "code", "LOSAT/src/report.rs:1",
                 "crate::algorithm::common::database::open"),
            ])
            # every site: the path, and the alias at its `use` (`d::open()` counts there)
            code, out = run(root, [], "--list-crate")
            self.assertEqual(code, 0)
            self.assertEqual([tuple(line.split("\t")) for line in out.splitlines()], [
                ("src", "dst", "scope", "site", "site_scope", "reference"),
                ("report", "algorithm::common", "code", "LOSAT/src/report.rs:1", "code",
                 "crate::algorithm::common::database::open"),
                ("report", "algorithm::common", "code", "LOSAT/src/report.rs:3", "code",
                 "crate::algorithm::common::database"),
            ])

    def test_an_inherent_impl_of_a_core_type_in_losat(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/src/lib.rs", "pub mod algorithm;\npub mod utils;\npub mod report;\npub mod api;\n")
            write(root, "LOSAT/src/report.rs", "pub struct Outputs;\npub struct Other<'a>(&'a u8);\n")
            write(root, "LOSAT/src/api.rs",
                  "use crate::report::Outputs;\nimpl Outputs { fn x() {} }\n"
                  "impl std::fmt::Debug for crate::report::Other<'_> {}\n"
                  "pub fn f() -> impl Iterator<Item = u8> { None.into_iter() }\n"
                  "impl<'a> crate::report::Other<'a> where 'a: 'a {}\nstruct Own;\nimpl Own {}\n"
                  "mod inner {\n    use super::*;\n    #[cfg(test)]\n    impl Outputs {}\n}\n")
            layers(root, self.BASE + ["report\tcore", "api\tlosat"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out, "CROSS-IMPL"), [
                ("api", "report::Outputs", "code", "LOSAT/src/api.rs:2"),
                ("api", "report::Other", "code", "LOSAT/src/api.rs:5"),
                ("api::inner", "report::Outputs", "test", "LOSAT/src/api.rs:11"),
            ])
            self.assertEqual(crate_lines(out), [])

    def test_compile_time_reads_of_a_file_of_the_other_crate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastn/mod.rs": 'pub const K: &str = include_str!("../../utils/table.txt");\n',
                "blastx/mod.rs": "macro_rules! text {\n"
                                 "    ($x:literal) => {\n"
                                 '        include_str!(concat!("../../cli/", $x)) };\n'
                                 "    ($x:expr) => { include_str!($x) };\n}\n",
            })
            write(root, "LOSAT/src/lib.rs", "pub mod algorithm;\npub mod utils;\npub mod cli;\n")
            write(root, "LOSAT/src/cli.rs",
                  'pub(crate) const H: &str = include_str!("algorithm/blastn/help.txt");\n'
                  'const OWN: &str = include_str!("cli/own.txt");\n'
                  'const FIXTURE: &str = include_str!("../tests/fixtures/x.tsv");\n'
                  "const D: &str = include_str!(concat!(env!(\"CARGO_MANIFEST_DIR\"),\n"
                  '    "/src/algorithm/blastp/help.txt"));\n'
                  "const DOC: &str =\n"
                  '    include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/x.md"));\n'
                  '// include_str!("algorithm/blastx/help.txt") in a comment\n'
                  "#[cfg(test)]\nmod tests {\n    const T: &[u8] = std::include_bytes!(\n"
                  '        // the text\n        "algorithm/tblastn/help.txt"\n    );\n}\n')
            layers(root, self.BASE + ["cli\tcore"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out, "DATA"), [
                ("algorithm::blastn", "utils", "code", "LOSAT/src/algorithm/blastn/mod.rs:1",
                 "LOSAT/src/utils/table.txt"),
                # a path cut by a piece that is not a literal reads every file of its directory
                ("algorithm::blastx", "cli", "code", "LOSAT/src/algorithm/blastx/mod.rs:3",
                 "LOSAT/src/cli/"),
                ("cli", "algorithm::blastn", "code", "LOSAT/src/cli.rs:1",
                 "LOSAT/src/algorithm/blastn/help.txt"),
                ("cli", "algorithm::blastp", "code", "LOSAT/src/cli.rs:4",
                 "LOSAT/src/algorithm/blastp/help.txt"),
                ("cli::tests", "algorithm::tblastn", "test", "LOSAT/src/cli.rs:11",
                 "LOSAT/src/algorithm/tblastn/help.txt"),
            ])
            self.assertEqual(crate_lines(out), [])

    def test_run_time_reads_through_the_manifest_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = 'std::path::Path::new(env!("CARGO_MANIFEST_DIR"))'
            make_tree(root, {"common/mod.rs": "pub fn s() -> &'static str {\n"
                                              '    concat!(env!("CARGO_MANIFEST_DIR"), "/src")\n}\n'})
            write(root, "LOSAT/src/utils.rs",
                  "#[cfg(test)]\nmod tests {\n"
                  f'    fn a() {{ {manifest}.join("src").join("algorithm/blastn/help.txt"); }}\n'
                  f'    fn b() {{ {manifest}.join("src"); }}\n'
                  '    fn c() { PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/src/utils")); }\n'
                  f'    fn d() {{ {manifest}.parent().unwrap().join("LOSAT/src/algorithm/blastx"); }}\n'
                  f'    fn e() {{ {manifest}.join("tests/fixtures"); }}\n'
                  f'    fn f(name: &str) {{ {manifest}.join("src/utils").join(name); }}\n'
                  f'    fn g() {{ let root = {manifest}; root.join("src/algorithm/blastx"); }}\n'
                  "}\n")
            layers(root, self.BASE)
            code, out = run(root, [], "--list-crate")
            self.assertEqual(code, 0)
            self.assertEqual([tuple(line.split("\t")) for line in out.splitlines()
                              if line.startswith("DATA-RUNTIME\t")], [
                # a losat module reading the whole tree misses the core files after the split
                ("DATA-RUNTIME", "algorithm::common", "crate", "code",
                 "LOSAT/src/algorithm/common/mod.rs:2", "LOSAT/src/"),
                ("DATA-RUNTIME", "utils::tests", "algorithm::blastn", "test",
                 "LOSAT/src/utils.rs:3", "LOSAT/src/algorithm/blastn/help.txt"),
                ("DATA-RUNTIME", "utils::tests", "algorithm::blastx", "test",
                 "LOSAT/src/utils.rs:6", "LOSAT/src/algorithm/blastx/"),
                ("DATA-RUNTIME", "utils::tests", "crate", "test", "LOSAT/src/utils.rs:4",
                 "LOSAT/src/"),
            ])
            self.assertFalse([line for line in out.splitlines() if line.startswith("DATA\t")])

    def test_modules_declared_across_the_crates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"blastn/mod.rs": '#[path = "../../report/blastn_part.rs"]\nmod part;\n'
                                              '#[path = "../shared.rs"]\nmod shared;\n',
                             "shared.rs": "", "blastn/adapter_tests.rs": ""})
            write(root, "LOSAT/src/lib.rs",
                  "pub mod algorithm;\npub mod utils;\npub mod report;\npub mod adapter;\n")
            write(root, "LOSAT/src/report/mod.rs",
                  "pub mod log_inputs;\npub mod archive;\n#[cfg(test)]\n"
                  '#[path = "own_tests.rs"]\n'
                  "mod tests;\nmod inline_losat {\n    mod deeper {}\n}\n")
            for name in ("log_inputs", "archive", "own_tests", "blastn_part"):
                write(root, f"LOSAT/src/report/{name}.rs", "")
            # a `#[path]` file in another module's directory never owns it, though its path sorts
            # first (`adapter::tests` < `algorithm::blastn`)
            write(root, "LOSAT/src/adapter.rs",
                  '#[cfg(test)]\n#[path = "algorithm/blastn/adapter_tests.rs"]\nmod tests;\n')
            layers(root, self.BASE + ["report\tcore", "report::log_inputs\tlosat",
                                      "report::inline_losat\tlosat", "adapter\tcore"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out, "NESTED"), [
                ("adapter::tests", "algorithm::blastn", "test", "LOSAT/src/adapter.rs:3",
                 "LOSAT/src/algorithm/blastn/adapter_tests.rs"),
                ("algorithm::blastn::part", "report", "code", "LOSAT/src/algorithm/blastn/mod.rs:2",
                 "LOSAT/src/report/blastn_part.rs"),
                ("report::log_inputs", "report", "code", "LOSAT/src/report/mod.rs:1",
                 "LOSAT/src/report/log_inputs.rs"),
                ("report::inline_losat", "report", "code", "LOSAT/src/report/mod.rs:6", "-"),
            ])
            code, out = run(root, [], "--list-crate")
            self.assertEqual(code, 0)
            self.assertIn("NESTED\treport::log_inputs\treport\tcode\tLOSAT/src/report/mod.rs:1\t"
                          "LOSAT/src/report/log_inputs.rs", out.splitlines())

    def test_the_new_kinds_count_in_the_total_and_the_exit_status(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/src/utils.rs",
                  'pub const T: &str = include_str!("utils/table.txt");\n')
            layers(root, self.BASE)
            code, out = run(root, [])
            self.assertEqual(code, 0)
            self.assertIn("crate-layer check\tmodules=10\trows=3\tupward=0\tcode=0\ttest=0\t"
                          "cross_impl=0\tunlisted=0\tstale=0\tdata=0\tdata_runtime=0\tnested=0\t"
                          "total=0", out.splitlines())
            for name, text in {
                "data": 'pub const T: &str = include_str!("algorithm/blastn/help.txt");\n',
                "data_runtime": "#[test]\n"
                                'fn t() { concat!(env!("CARGO_MANIFEST_DIR"), "/src/algorithm"); }\n',
            }.items():
                with self.subTest(name):
                    write(root, "LOSAT/src/utils.rs", text)
                    code, out = run(root, [])
                    self.assertEqual(code, 1)
                    self.assertIn(f"\t{name}=1\t", out)
                    self.assertTrue(out.rstrip().endswith("\ttotal=1"), out)
            write(root, "LOSAT/src/utils.rs", "pub mod inner;\n")
            write(root, "LOSAT/src/utils/inner.rs", "")
            layers(root, self.BASE + ["utils::inner\tlosat"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertIn("\tnested=1\ttotal=1", out)

    def test_unlisted_and_stale_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            write(root, "LOSAT/src/lib.rs",
                  "pub mod algorithm;\npub mod utils;\nmacro_rules! release { () => {} }\n")
            layers(root, ["crate\tlosat", "algorithm\tlosat", "gone\tcore", "release\tcore",
                          "NOT_DEFINED\tcore", "algorithm::gone\tcore"])
            code, out = run(root, [])
            self.assertEqual(code, 1)
            self.assertEqual(crate_lines(out, "UNLISTED-CRATE"), [("utils", "LOSAT/src/lib.rs:2")])
            self.assertEqual([line.split("\t")[1] for line in out.splitlines()
                              if line.startswith("STALE-CRATE")],
                             ["NOT_DEFINED", "algorithm::gone", "gone"])

    def test_a_malformed_table_exits_2(self) -> None:
        cases = {
            "no header": "crate\tlosat\n",
            "bad crate": "module\tcrate\ncrate\tlosat\nutils\tbase\n",
            "crate:: prefix": "module\tcrate\ncrate\tlosat\ncrate::utils\tcore\n",
            "twice": "module\tcrate\ncrate\tlosat\nutils\tcore\nutils\tlosat\n",
            "no root row": "module\tcrate\nutils\tcore\n",
        }
        for name, text in cases.items():
            with self.subTest(name), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                make_tree(root, {})
                write(root, "LOSAT/tests/crate_layers.tsv", text)
                self.assertEqual(run(root, [])[0], 2)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {})
            code, out = run(root, [], "--crate-layers", str(root / "missing.tsv"))
            self.assertEqual(code, 2)

    def test_the_repository_has_its_table(self) -> None:
        # The crate layer is checked only where the table exists: keep it from going silently.
        table = CHECKER_PATH.with_name(ratchet.CRATE_LAYERS_NAME)
        rows = ratchet.load_crate_layers(table)
        self.assertEqual(rows[()], ratchet.LOSAT)
        self.assertIn(("algorithm",), rows)


if __name__ == "__main__":
    unittest.main()
