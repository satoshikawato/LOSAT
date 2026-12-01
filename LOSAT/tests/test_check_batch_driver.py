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


def counts(root: Path, exempt: dict | None = None) -> dict[tuple[str, str], int]:
    return {key: found.n for key, found in ratchet.count(root, exempt)[0].items()}


def full(row: str) -> str:
    """`file kind count` is a row whose `frozen` is its count; longer rows are taken as given."""
    cells = row.split("\t")
    return "\t".join([*cells, cells[2]] if len(cells) == 3 else cells)


def run(root: Path, rows: list[str] | None, *extra: str, exempt: list[str] | None = None
        ) -> tuple[int, str]:
    if rows is not None:
        write(root, "LOSAT/tests/batch_driver_sites.tsv",
              "# comment\nfile\tkind\tcount\tfrozen\tcase\n"
              + "".join(f"{full(row)}\n" for row in rows))
    write(root, "LOSAT/tests/batch_driver_exempt.tsv",
          "# comment\nfile\titerated\tcount\treason\n"
          + "".join(f"{row}\n" for row in exempt or []))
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
            "    match e.downcast::<ErrorAfterBatchReports>() {\n"
            "        Ok(x) => x.title_posts(), _ => 0 };\n"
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
            "    for r in items {}\n"
            "}\n",
            {"loop": 6},
        )

    def test_loops_are_counted_by_what_they_iterate_not_by_the_variable(self) -> None:
        self.check(
            "fn f() {\n"
            "    for (index, batch) in batches.into_iter().enumerate() {}\n"
            "    for batch in &phi.call.batches {}\n"
            "    for batch in &batches[a..b] {}\n"
            "    for batch in prepare_batches(batches, o).into_iter() {}\n"
            "    for chunk in other {}\n"
            "}\n",
            {"loop": 4},
        )

    def test_field_accesses_of_the_batch_table_are_not_loops(self) -> None:
        self.check(
            "fn f() {\n"
            "    let a = batches.starts[3];\n"
            "    batches.starts.truncate(2);\n"
            "    batches.starts.clear();\n"
            "    if batches.starts.is_empty() {}\n"
            "    for (i, s) in batches.starts.iter().enumerate() {}\n"
            "}\n",
            {"loop": 1},
        )

    def test_loops_with_a_brace_pattern_and_iterator_loops(self) -> None:
        self.check(
            "fn f() {\n"
            "    for Batch { input, searched } in query_batches {}\n"
            "    for (Batch { input }, n) in query_batches.iter().zip(x) {}\n"
            "    query_batches.iter().try_for_each(|b| g(b))?;\n"
            "    ranged_batches.par_iter().for_each(|b| g(b));\n"
            "    other.iter().for_each(|b| g(b));\n"
            "    let u = Foo { a: 1 };\n"
            "}\n"
            "impl<T> Trait for Batches<T> {\n"
            "    fn g(&self) { for x in 0..n {} }\n"
            "}\n"
            "fn h<F: for<'a> Fn(&'a batches)>(f: F) {}\n",
            {"loop": 4},
        )

    def test_while_let_collect_and_a_for_each_after_a_block_closure_are_loops(self) -> None:
        self.check(
            "fn f() {\n"
            "    while let Some(batch) = query_batches.pop_front() { g(batch)?; }\n"
            "    while let Some(b) = reader.next_ranged_batch() {}\n"
            "    while let Some(x) = queue.pop() {}\n"
            "    while i < batches.len() {}\n"
            "    let r: Vec<_> = query_batches.iter().map(|b| search(b)).collect::<Result<_>>()?;\n"
            "    let v = query_batches.iter().map(|b| s(b)).collect::<anyhow::Result<Vec<_>>>();\n"
            "    let w: Vec<_> = query_batches.iter().map(|b| search(b)).collect::<Vec<_>>();\n"
            "    let u = other.iter().map(|b| search(b)).collect::<Result<Vec<_>, E>>()?;\n"
            "    query_batches.iter().map(|b| { g(b) }).for_each(|x| h(x));\n"
            "    items.iter().map(|b| { g(b) }).for_each(|x| h(x));\n"
            "    items.iter().for_each(|x| { let batches = 1; });\n"
            "}\n",
            {"loop": 5},
        )

    def test_a_chain_ends_at_the_statement_not_at_a_block_closure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {BLASTN: (
                "fn f() {\n"
                "    let done = 1;\n"
                "    run(|| { x(); }, query_batches.len());\n"
                "    items.iter().map(|b| { g(b) }).for_each(|x| h(x));\n"
                "    let e = match r { A => query_batches.iter().for_each(|b| h(b)), B => () };\n"
                "}\n")})
            sites = ratchet.count(root)[0][(BLASTN, "loop")].sites
            self.assertEqual([site.where.rsplit(":", 1)[1] for site in sites], ["5"])
            self.assertEqual(sites[0].text, "for_each over query_batches.iter()")

    def test_a_rename_of_the_wrap_type_is_found_anywhere_outside_test_code(self) -> None:
        for text in (
            "#[cfg(test)]\nmod t { use crate::x::ErrorAfterBatchReports as T; }\n"
            "use crate::x::ErrorAfterBatchReports as Late;\nfn f() { Late::new(e); }\n",
            "type Late = ErrorAfterBatchReports;\nfn f() { Late::new(e); Late { error: e }; }\n",
            "type Late = crate::blastinput::app::ErrorAfterBatchReports;\n",
            "type Late = ErrorAfterBatchReports;\n#[cfg(test)]\nmod t { type T = X; }\n",
        ):
            with self.subTest(text), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                make_tree(root, {BLASTN: text})
                code, out = run(root, [])
                self.assertEqual(code, 2, out)
                self.assertIn("is renamed", out)
        with tempfile.TemporaryDirectory() as tmp:  # in test code, and not a rename
            root = Path(tmp)
            make_tree(root, {BLASTN: (
                "#[cfg(test)]\nmod t { use crate::x::ErrorAfterBatchReports as T; }\n"
                "#[cfg(test)]\ntype U = ErrorAfterBatchReports;\n"
                "type R = Result<ErrorAfterBatchReports, E>;\n")})
            self.assertEqual(run(root, [])[0], 0)

    def test_run_query_batches_next_ranged_batch_and_the_planner(self) -> None:
        self.check(
            "fn run_query_batches() {}\n"
            "fn next_ranged_batch() {}\n"
            "fn f() {\n"
            "    run_query_batches(a);\n"
            "    search.run_query_batches(a);\n"
            "    next_ranged_batch(a);\n"
            "    let b = query_input.batches(batch_size);\n"
            "    let c = QueryInput::whole(r)\n"
            "        .batches(n);\n"
            "    let d = traced.batches(&spans);\n"
            "    let e = engine.batches(&[count]);\n"
            "}\n",
            {"loop": 4, "reader": 2},
        )

    def test_reader_names_of_blastx_and_use_items_are_not_sites(self) -> None:
        self.check(
            "use crate::a::{read_batches, QueryBatchReader, write_pairwise_prologs};\n"
            "use crate::b::read_source_batches;\n"
            "pub(crate) use self::c::{\n    BatchCount::next_batch,\n    after_batch_reports,\n};\n"
            "pub(crate) fn read_batches() {}\n"
            "fn f(read: &mut QueryBatchReader<'_>) {\n"
            "    stream.read_batches(a);\n"
            "    read_source_batches(a);\n"
            "}\n",
            {"reader": 3},
        )

    def test_helpers_that_make_the_wrap_are_counted_at_their_callers(self) -> None:
        self.check(
            "fn after_batch_reports(e: E) -> E { ErrorAfterBatchReports::new(e) }\n"
            "fn batch_failure(e: E) -> E { e }\n"
            "fn search_error_held(e: E) -> E { e }\n"
            "fn f() {\n"
            "    return Err(after_batch_reports(e));\n"
            "    batch_failure(e);\n"
            "    split_steps::batch_failure(args, 0, e);\n"
            "    map_err(&after_batch_reports);\n"
            "    super::native::search_error_held(e);\n"
            "}\n",
            {"wrap": 6},
        )

    def test_a_match_guard_is_a_pattern_not_a_construction(self) -> None:
        self.check(
            "fn f(r: R) {\n"
            "    match r {\n"
            "        Ok(ErrorAfterBatchReports { error, query }) if query.is_some() => 1,\n"
            "        Err(ErrorAfterBatchReports { error, query })\n"
            "            if error.is_empty() => 2,\n"
            "        _ => 3,\n"
            "    }\n"
            "}\n",
            {},
        )

    def test_the_blastx_prolog_writer_is_counted_only_under_blastx(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "algorithm/mod.rs": "pub mod blastn;\npub mod blastx;\n",
                "algorithm/blastx/mod.rs": "",
                "algorithm/blastx/native.rs": "fn f() { report::write_prolog(w); }\n",
                BLASTN: "fn f() { report::write_prolog(w); }\n",
            })
            write(root, "LOSAT/src/algorithm/blastx/mod.rs", "mod native;\n")
            self.assertEqual(counts(root), {("algorithm/blastx/native.rs", "prolog"): 1})

    def test_the_readers_own_module_is_not_counted_for_reader_and_loop(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastinput/mod.rs": "pub mod query_batch;\npub mod seq_range;\n",
                "blastinput/query_batch.rs":
                    "fn a() { read_batches(x); next_ranged_batch(y); "
                    "write_pairwise_prologs(w); }\n",
                "blastinput/seq_range.rs": "fn a() { for b in batches {} x.batches(n); }\n",
            })
            self.assertEqual(counts(root), {("blastinput/query_batch.rs", "prolog"): 1})

    def test_an_exempted_loop_is_not_counted_up_to_its_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {BLASTN: (
                "fn f() {\n    for b in &mut batches {}\n    for b in &mut  batches {}\n"
                "    for b in &mut batches {}\n    for b in batches {}\n}\n")})
            exempt = {(BLASTN, "&mut batches"): (2, "simd lanes")}
            self.assertEqual(counts(root, exempt), {(BLASTN, "loop"): 2})

    def test_a_test_loop_does_not_take_the_exemption_of_a_production_loop(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {BLASTN: (
                "#[cfg(test)]\nmod t { fn a() { for b in &mut batches {} } }\n"
                "fn f() { for b in &mut batches {} }\n"
                "fn g() { for b in &mut batches {} }\n")})
            exempt = {(BLASTN, "&mut batches"): (1, "simd lanes")}
            got, used = ratchet.count(root, exempt)
            self.assertEqual({key: found.n for key, found in got.items()}, {(BLASTN, "loop"): 1})
            self.assertEqual(used, {(BLASTN, "&mut batches"): 1})
            self.assertEqual(got[(BLASTN, "loop")].sites[0].where.rsplit(":", 1)[1], "4")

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

    def test_a_count_above_the_row_is_unexpected_and_names_every_site(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 1, out)
            line = next(l for l in out.splitlines() if l.startswith("UNEXPECTED"))
            cells = line.split("\t")
            self.assertEqual(cells[1:4], [BLASTN, "wrap", "found=2 listed=1"])
            self.assertIn(f"LOSAT/src/{BLASTN}:2 ", cells[4])  # every site: the new one is one
            self.assertIn(f"LOSAT/src/{BLASTN}:3 ", cells[4])
            self.assertIn("unexpected=1\tstale=0", out)
            self.assertIn("above the row", line)

    def test_the_message_names_the_cut_and_the_driver_once_it_exists(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"])
            line = next(l for l in out.splitlines() if l.startswith("UNEXPECTED"))
            self.assertIn("until the v0.2.0 cut (2026-12-04 18:00 JST)", line)
            self.assertIn("name itself in column case", line)
            self.assertIn("after it, move the code onto the one batch driver", line)
            self.assertIn("batch_run.rs, once it exists", line)

    def test_a_raised_row_passes_with_a_case_and_fails_without(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t2\t1\t#1900 a v0.2.0 fix",
                                   f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 0, out)
            code, out = run(root, [f"{BLASTN}\twrap\t2\t1\t", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 1, out)  # raised above `frozen`, no case
            self.assertIn(f"UNEXPECTED\t{BLASTN}\twrap\tfound=2 listed=2", out)
            self.assertIn("above the frozen 1 with an empty case", out)
            code, out = run(root, [f"{BLASTN}\twrap\t2\t1", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 1, out)  # a row of four cells has an empty case
            code, out = run(root, [f"{BLASTN}\twrap\t1\t1\t#1900", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 1, out)  # a case does not raise the row
            self.assertIn("above the row", out)

    def test_a_row_that_is_not_listed_has_frozen_0_and_needs_a_case(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1\t0\t#1901"])
            self.assertEqual(code, 0, out)
            code, out = run(root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1\t0\t"])
            self.assertEqual(code, 1, out)
            code, out = run(root, [f"{BLASTN}\twrap\t2"])
            self.assertEqual(code, 1, out)
            self.assertIn(f"UNEXPECTED\t{BLASTN}\treader\tfound=1 listed=0", out)

    def test_a_case_may_stay_on_a_row_that_fell_back_to_frozen(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, [f"{BLASTN}\twrap\t2\t2\t#1900", f"{BLASTN}\treader\t1"])
            self.assertEqual(code, 0, out)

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
            self.assertEqual(code, 0, out)  # STALE alone does not fail
            self.assertEqual(run(root, None, "--strict")[0], 1)
            self.assertIn(
                "::warning file=LOSAT/tests/batch_driver_sites.tsv::STALE "
                f"{BLASTN} wrap: 2 of 3 sites left: lower the row to 2", out)
            self.assertIn("::warning file=LOSAT/tests/batch_driver_sites.tsv::STALE "
                          "algorithm/blastn/gone.rs loop: 0 of 1 sites left: remove the row", out)
            self.assertIn(f"STALE\t{BLASTN}\twrap\tfound=2 listed=3", out)
            self.assertIn("STALE\talgorithm/blastn/gone.rs\tloop\tfound=0 listed=1\t-", out)
            self.assertIn("unexpected=0\tstale=2", out)

    def test_stale_is_printed_without_failing_and_fails_with_strict(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            rows = [f"{BLASTN}\twrap\t3", f"{BLASTN}\treader\t1"]
            code, out = run(root, rows)
            self.assertEqual(code, 0, out)
            self.assertIn(f"STALE\t{BLASTN}\twrap", out)
            self.assertNotIn("UNEXPECTED", out)
            code, out = run(root, rows, "--strict")
            self.assertEqual(code, 1, out)
            self.assertIn("unexpected=0\tstale=1", out)
            code, out = run(root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"], "--strict")
            self.assertEqual(code, 0, out)

    def test_unexpected_fails_without_strict_too(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            self.assertEqual(run(root, [f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"])[0], 1)

    def test_the_sites_option_reads_another_list(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            other = root / "other.tsv"
            other.write_text(
                f"file\tkind\tcount\tfrozen\tcase\n{BLASTN}\twrap\t2\t2\n"
                f"{BLASTN}\treader\t1\t1\n", encoding="utf-8")
            code, out = run(root, [f"{BLASTN}\twrap\t1"], "--sites", str(other))
            self.assertEqual(code, 0, out)
            self.assertIn("unexpected=0\tstale=0", out)

    def test_a_listed_exemption_that_is_gone_is_stale_and_a_malformed_one_exits_2(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            rows = [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"]
            code, out = run(root, rows, exempt=[f"{BLASTN}\t&mut batches\t1\tsimd lanes"])
            self.assertEqual(code, 0, out)
            self.assertIn(f"STALE\t{BLASTN}\texempt\tfound=0 listed=1", out)
            self.assertIn("::warning file=LOSAT/tests/batch_driver_exempt.tsv::STALE "
                          f"{BLASTN} `&mut batches`: 0 of 1 loops left: remove the row", out)
            self.assertEqual(run(root, rows, "--strict",
                                 exempt=[f"{BLASTN}\t&mut batches\t1\tsimd lanes"])[0], 1)
            for bad in (
                [f"{BLASTN}\t&mut batches\t1\t"],  # no reason
                [f"{BLASTN}\t&mut  batches\t1\tsimd"],  # spaces not collapsed
                [f"{BLASTN}\t&mut batches\t0\tsimd"],
                [f"{BLASTN}\tb\t1\tr", f"{BLASTN}\tb\t2\tr"],
            ):
                self.assertEqual(run(root, rows, exempt=bad)[0], 2, bad)

    def test_a_rename_of_the_wrap_type_exits_2(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {BLASTN: (
                "use crate::blastinput::app::ErrorAfterBatchReports as Late;\n"
                "fn f() { Late::new(e); }\n")})
            code, out = run(root, [])
            self.assertEqual(code, 2, out)
            self.assertIn("is renamed", out)
            self.assertIn(f"LOSAT/src/{BLASTN}:1", out)

    def test_list_without_a_list_file_freezes_every_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines(), [
                "file\tkind\tcount\tfrozen\tcase", f"{BLASTN}\twrap\t2\t2\t",
                f"{BLASTN}\treader\t1\t1\t"])

    def test_list_keeps_the_case_and_frozen_and_gives_a_new_row_frozen_0(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            write(root, "LOSAT/tests/batch_driver_sites.tsv",
                  f"file\tkind\tcount\tfrozen\tcase\n{BLASTN}\twrap\t1\t1\t#1900\n")
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines()[1:], [
                f"{BLASTN}\twrap\t2\t1\t#1900", f"{BLASTN}\treader\t1\t0\t"])
            # the listed rows after `--list` fail the check until the new row names its case
            self.assertEqual(run(root, [f"{BLASTN}\twrap\t2\t1\t#1900",
                                        f"{BLASTN}\treader\t1\t0"])[0], 1)

    def test_list_lowers_frozen_to_a_count_that_fell(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            write(root, "LOSAT/tests/batch_driver_sites.tsv",
                  f"file\tkind\tcount\tfrozen\tcase\n{BLASTN}\twrap\t5\t4\t#1900\n")
            code, out = run(root, None, "--list")
            self.assertEqual(code, 0, out)
            self.assertEqual(out.splitlines()[1], f"{BLASTN}\twrap\t2\t2\t#1900")

    def test_list_with_a_malformed_list_exits_2_and_only_a_missing_list_is_empty(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            write(root, "LOSAT/tests/batch_driver_sites.tsv", f"{BLASTN}\twrap\t2\n")
            code, out = run(root, None, "--list")
            self.assertEqual(code, 2, out)
            self.assertIn("header", out)
            write(root, "LOSAT/tests/batch_driver_sites.tsv",
                  f"file\tkind\tcount\tfrozen\tcase\n{BLASTN}\twrap\ttwo\n")
            self.assertEqual(run(root, None, "--list")[0], 2)

    def test_a_malformed_list_or_tree_exits_2(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.tree(root)
            for rows in (
                [f"{BLASTN}\twrap\t2\t1\tcase\textra"],
                [f"{BLASTN}\twrap\t2\tcase"],  # `frozen` is not a number
                [f"{BLASTN}\twrap\t2\t-1"],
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
            write(root, "LOSAT/tests/batch_driver_sites.tsv",
                  f"file\tkind\tcount\tcase\n{BLASTN}\twrap\t2\n")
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
