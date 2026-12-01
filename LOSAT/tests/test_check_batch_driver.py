#!/usr/bin/env python3
"""Tests for the batch-driver ratchet (`check_batch_driver.py`).

No NCBI counterpart: the checker reads LOSAT's own source structure.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).with_name("check_batch_driver.py")
SPEC = importlib.util.spec_from_file_location("batch_driver_ratchet", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
ratchet = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = ratchet
SPEC.loader.exec_module(ratchet)

LIB = "pub mod algorithm;\npub mod blastinput;\n"


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def make_tree(root: Path, files: dict[str, str], lib: str = LIB) -> None:
    """A crate under LOSAT/src with algorithm/mod.rs and blastinput/mod.rs; `files` (under
    LOSAT/src) replace or add files."""
    write(root, "LOSAT/src/lib.rs", lib)
    write(root, "LOSAT/src/algorithm/mod.rs", "pub mod blastn;\n")
    write(root, "LOSAT/src/algorithm/blastn/mod.rs", "")
    write(root, "LOSAT/src/blastinput/mod.rs", "")
    for rel, text in files.items():
        write(root, f"LOSAT/src/{rel}", text)


def counts(root: Path) -> dict[tuple[str, str], int]:
    return {key: found.n for key, found in ratchet.count(root).items()}


def run(root: Path, rows: list[str] | None, *extra: str) -> tuple[int, str]:
    if rows is not None:
        write(root, "LOSAT/tests/batch_driver_sites.tsv",
              "# comment\nfile\tkind\tcount\n" + "".join(f"{row}\n" for row in rows))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = ratchet.main(["--root", str(root), *extra])
    return code, out.getvalue()


BLASTN = "algorithm/blastn/mod.rs"


class CountTests(unittest.TestCase):
    def check(self, text: str, want: dict[str, int], rel: str = BLASTN) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {rel: text})
            got = {kind: n for (file, kind), n in counts(root).items() if file == rel}
            self.assertEqual(got, want, text)

    def test_constructions_of_the_wrap(self) -> None:
        self.check(
            "fn f() {\n"
            "    ErrorAfterBatchReports::new(e);\n"
            "    crate::blastinput::app::ErrorAfterBatchReports::of_batch(1, e);\n"
            "    ErrorAfterBatchReports::after_reads(e, None);\n"
            "    ErrorAfterBatchReports::held(e);\n"
            "    anyhow::Error::new(ErrorAfterBatchReports { error: e, query: None });\n"
            "    let r = ErrorAfterBatchReports { error: e, ..Default::default() };\n"
            "}\n",
            {"wrap": 6},
        )

    def test_types_patterns_methods_and_the_definition_are_not_constructions(self) -> None:
        self.check(
            "pub(crate) struct ErrorAfterBatchReports { pub error: E }\n"
            "impl ErrorAfterBatchReports { }\n"
            "impl std::error::Error for ErrorAfterBatchReports {}\n"
            "fn f(e: anyhow::Error) -> Option<ErrorAfterBatchReports> {\n"
            "    if e.is::<ErrorAfterBatchReports>() {}\n"
            "    match e.downcast::<ErrorAfterBatchReports>() { Ok(x) => x.title_posts(), _ => 0 };\n"
            "    ErrorAfterBatchReports::title_posts(&x);\n"
            "    let Ok(ErrorAfterBatchReports { error, .. }) = r else { return };\n"
            "    let ErrorAfterBatchReports { error, query } = x;\n"
            "    matches!(r, Err(ErrorAfterBatchReports { query: Some(_), .. }));\n"
            "    match r { ErrorAfterBatchReports { error, query } => 1 }\n"
            "}\n",
            {},
        )

    def test_comments_and_strings_are_not_sites(self) -> None:
        self.check(
            "//! ErrorAfterBatchReports::new, read_query_batches, write_pairwise_prologs\n"
            "/// next_ranged_batch and `for b in query_batches`\n"
            "// QueryBatches::scope_refusal\n"
            "/* BatchCount::next_batch */\n"
            'const A: &str = "ErrorAfterBatchReports::new read_query_batches";\n',
            {},
        )

    def test_reader_and_prolog_calls_but_not_definitions(self) -> None:
        self.check(
            "pub(crate) fn read_query_batches() {}\n"
            "fn write_pairwise_prologs() {}\n"
            "fn f() {\n"
            "    let b = query_batch::read_query_batches(a);\n"
            "    let q = QueryBatches::new(a);\n"
            "    let n = BatchCount::next_batch(a);\n"
            "    write_pairwise_prologs(w);\n"
            "    write_first_batch_prologs(w);\n"
            "    write_format_prolog(w);\n"
            "    write_tabular_prolog(w);\n"
            "    write_tabular_prolog_warning(w);\n"
            "    write_exception_prolog(w);\n"
            "    write_mapped_empty_prologs(w);\n"
            "    write_blastp_pairwise_prolog(w);\n"
            "}\n",
            {"reader": 3, "prolog": 7},
        )

    def test_loops_over_the_query_batches(self) -> None:
        self.check(
            "fn f() {\n"
            "    for (range, input) in ranged_batches.iter() {}\n"
            "    for batch in &query_batches {}\n"
            "    for (i, s) in batches.starts.iter().enumerate() {}\n"
            "    let x = reader.next_ranged_batch();\n"
            "    for batch in batches {}\n"
            "    for r in result_batches {}\n"
            "    for r in 0..n { let query_batches = 1; }\n"
            "    let v = ranged_batches.len();\n"
            "}\n",
            {"loop": 4},
        )

    def test_test_code_is_left_out(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                BLASTN: (
                    "#[cfg(test)]\nmod loops_tests;\nmod helper;\n"
                    "fn code() { ErrorAfterBatchReports::new(e); }\n"
                    "#[cfg(test)]\nmod inline { fn t() { ErrorAfterBatchReports::new(e); } }\n"
                    "#[test]\nfn one() { ErrorAfterBatchReports::new(e); }\n"
                    "#[cfg(test)]\nfn two() { read_query_batches(a); }\n"
                    "#[cfg(not(test))]\nfn three() { read_query_batches(a); }\n"
                ),
                "algorithm/blastn/loops_tests.rs": "fn t() { ErrorAfterBatchReports::new(e); }\n",
                "algorithm/blastn/helper.rs": "fn h() { ErrorAfterBatchReports::new(e); }\n",
            })
            self.assertEqual(counts(root), {
                (BLASTN, "wrap"): 1,
                (BLASTN, "reader"): 1,
                ("algorithm/blastn/helper.rs", "wrap"): 1,
            })

    def test_a_tests_file_the_tree_does_not_reach_is_test_code(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "algorithm/blastn/orphan_tests.rs": "fn t() { read_query_batches(a); }\n",
                "algorithm/blastn/orphan.rs": "fn t() { read_query_batches(a); }\n",
            })
            self.assertEqual(counts(root), {("algorithm/blastn/orphan.rs", "reader"): 1})

    def test_the_driver_file_is_not_counted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastinput/mod.rs": "pub mod batch_run;\n",
                "blastinput/batch_run.rs":
                    "fn run() { read_query_batches(a); write_pairwise_prologs(w); }\n",
            })
            self.assertEqual(counts(root), {})


class RatchetTests(unittest.TestCase):
    def tree(self, root: Path) -> None:
        make_tree(root, {BLASTN: (
            "fn f() {\n"
            "    ErrorAfterBatchReports::new(a);\n"
            "    ErrorAfterBatchReports::new(b);\n"
            "    read_query_batches(c);\n"
            "}\n")})

    def test_listed_counts_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 0, out)
            self.assertIn("unexpected=0\tstale=0", out)

    def test_a_count_above_the_list_is_unexpected_with_the_first_new_site(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 1, out)
            line = next(l for l in out.splitlines() if l.startswith("UNEXPECTED"))
            cells = line.split("\t")
            self.assertEqual(cells[1:4], [BLASTN, "wrap", "found=2 listed=1"])
            self.assertEqual(cells[4], f"LOSAT/src/{BLASTN}:3")
            self.assertIn("unexpected=1\tstale=0", out)

    def test_an_unlisted_file_or_kind_is_unexpected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t2"])
            self.assertEqual(code, 1, out)
            self.assertIn(f"UNEXPECTED\t{BLASTN}\treader\tfound=1 listed=0", out)

    def test_a_count_below_the_list_or_a_gone_row_is_stale(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t3", f"{BLASTN}\treader\t1",
                                   "algorithm/blastn/gone.rs\tloop\t1"])
            self.assertEqual(code, 1, out)
            self.assertIn(f"STALE\t{BLASTN}\twrap\tfound=2 listed=3", out)
            self.assertIn("STALE\talgorithm/blastn/gone.rs\tloop\tfound=0 listed=1\t-", out)
            self.assertIn("unexpected=0\tstale=2", out)

    def test_list_prints_every_count_as_rows_and_exits_0(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines(), [
                "file\tkind\tcount", f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"])

    def test_a_malformed_list_or_tree_exits_2(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            for rows in (
                [f"{BLASTN}\twrap\t2\textra"],
                [f"{BLASTN}\tsometimes\t2"],
                [f"{BLASTN}\twrap\t0"],
                [f"{BLASTN}\twrap\ttwo"],
                ["algorithm/blastn/mod\twrap\t2"],
                [f"{BLASTN}\twrap\t2", f"{BLASTN}\twrap\t1"],
            ):
                self.assertEqual(run(root, rows)[0], 2, rows)
            write(root, "LOSAT/tests/batch_driver_sites.tsv", f"{BLASTN}\twrap\t2\n")
            code, out = run(root, None)
            self.assertEqual(code, 2)
            self.assertIn("header", out)
            (root / "LOSAT/src/lib.rs").unlink()
            self.assertEqual(run(root, [])[0], 2)

    def test_a_module_that_cannot_be_followed_exits_2(self) -> None:
        cases = {
            "no file found for `mod missing;`": {BLASTN: "mod missing;\n"},
            "takes its path from `cfg_attr`": {
                BLASTN: '#[cfg_attr(unix, path = "imp_unix.rs")]\nmod imp;\n',
                "algorithm/blastn/imp.rs": "",
                "algorithm/blastn/imp_unix.rs": "",
            },
        }
        for message, files in cases.items():
            with self.subTest(message), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                make_tree(root, files)
                code, out = run(root, [])
                self.assertEqual(code, 2, out)
                self.assertIn(f"LOSAT/src/{BLASTN}:", out)
                self.assertIn(message, out)


if __name__ == "__main__":
    unittest.main()
