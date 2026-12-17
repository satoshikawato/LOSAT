#!/usr/bin/env python3
"""Tests for multi_format_diff.py (no LOSAT binary is run)."""
from __future__ import annotations

import collections
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))

import losat_wording  # noqa: E402
import multi_format_diff as diff  # noqa: E402


def result(rc: int, *streams: bytes, stderr: bytes = b"") -> diff.Result:
    return diff.Result(rc, list(streams), stderr)


class ListsTests(unittest.TestCase):
    def test_eleven_needs_a_row_and_seventeen_is_blastn_only(self):
        self.assertNotIn(("0", "6", "7", "11"), diff.lists_of("blastp", {"0"}))
        self.assertIn(("0", "6", "7", "11"), diff.lists_of("blastp", {"0", "11"}))
        self.assertNotIn(("0", "17"), diff.lists_of("tblastx", {"0"}))
        self.assertIn(("0", "17"), diff.lists_of("blastn", {"0"}))

    def test_a_format_with_columns_counts_by_its_number(self):
        self.assertIn(("0", "6", "7"), diff.lists_of("blastp", {"6 qseqid sseqid"}))


class ClassTests(unittest.TestCase):
    def classes(self, alone, multi, formats=("0", "6")):
        return [diff.classify(format, number, formats, alone, multi) for number, format in enumerate(formats)]

    def test_equal_and_differ(self):
        alone = {"0": result(0, b"a"), "6": result(0, b"b")}
        self.assertEqual(self.classes(alone, result(0, b"a", b"b")), ["EQUAL", "EQUAL"])
        self.assertEqual(self.classes(alone, result(0, b"a", b"x")), ["EQUAL", "BYTES-DIFFER"])

    def test_a_failing_call_is_an_over_refusal_only_when_every_format_passes_alone(self):
        alone = {"0": result(0, b"a"), "6": result(0, b"b")}
        self.assertEqual(self.classes(alone, result(1, b"", b"")), ["OVER-REFUSAL", "OVER-REFUSAL"])
        alone = {"0": result(0, b"a"), "6": result(1, b"")}
        self.assertEqual(self.classes(alone, result(1, b"", b"")), ["COLLATERAL", "BOTH-REFUSE"])

    def test_a_call_that_writes_where_a_format_refuses_alone_stops(self):
        alone = {"0": result(0, b"a"), "6": result(1, b"")}
        self.assertEqual(self.classes(alone, result(0, b"a", b"b")), ["EQUAL", "MULTI-ONLY-WRITE"])

    def test_sam_ignores_the_cl_tag(self):
        head = b"@HD\tVN:1.0\n@PG\tID:0\tVN:" + losat_wording.LOSAT_VERSION + b"\tCL:"
        tail = b"\tPN:blastn\n"
        self.assertTrue(diff.same_stream("17", head + b"a b" + tail, head + b"a b c" + tail))
        self.assertFalse(diff.same_stream("6", b"a", b"b"))


class ErrorTextTests(unittest.TestCase):
    """Q1: a call that fails gives the alone error of its first format (in list order) that fails alone."""

    # outfmt 5 and 0 both refuse alone, each with its own error; 6 passes alone.
    ALONE = {"5": result(1, b"", stderr=b"error of 5"), "0": result(1, b"", stderr=b"error of 0"),
             "6": result(0, b"b")}

    def classes(self, formats, stderr, kept=None):
        multi = result(1, *([b""] * len(formats)), stderr=stderr)
        return [diff.classify(format, number, formats, self.ALONE, multi, kept)
                for number, format in enumerate(formats)]

    def test_the_first_refused_formats_error_is_both_refuse(self):
        self.assertEqual(self.classes(("5", "0"), b"error of 5"), ["BOTH-REFUSE", "BOTH-REFUSE"])
        self.assertEqual(self.classes(("6", "0", "5"), b"error of 0"), ["COLLATERAL", "BOTH-REFUSE", "BOTH-REFUSE"])

    def test_another_error_is_error_text_on_the_first_refused_format(self):
        self.assertEqual(self.classes(("5", "0"), b"error of 0"), ["ERROR-TEXT", "BOTH-REFUSE"])
        self.assertEqual(self.classes(("6", "0", "5"), b"a third text"), ["COLLATERAL", "ERROR-TEXT", "BOTH-REFUSE"])
        self.assertIn("ERROR-TEXT", diff.STOP_CLASSES)

    def test_a_kept_call_keeps_only_the_error_it_names(self):
        self.assertEqual(self.classes(("5", "0"), b"error of 0", kept="0"), ["ERROR-TEXT-KEPT", "BOTH-REFUSE"])
        self.assertEqual(self.classes(("5", "0"), b"a third text", kept="0"), ["ERROR-TEXT", "BOTH-REFUSE"])
        self.assertNotIn("ERROR-TEXT-KEPT", diff.STOP_CLASSES)

    def rows(self, stem, formats=("5", "0"), stderr=b"error of 0"):
        case = diff.Case(stem, "tblastn", [], {}, [formats], "scope")
        multi = result(1, *([b""] * len(formats)), stderr=stderr)
        return diff.table_rows(case, self.ALONE, {formats: multi})

    def test_kept_by_cell_and_list_so_a_new_cell_of_that_kind_fails(self):
        kept = self.rows("scope.repeat.tblastn.find.batches")
        self.assertEqual([row[3] for row in kept], ["ERROR-TEXT-KEPT", "BOTH-REFUSE"])
        self.assertEqual(diff.exit_status(kept), 0)
        for other in (self.rows("scope.repeat.tblastn.nofind.batches"),
                      self.rows("scope.repeat.blastx.find.batches"),
                      self.rows("scope.repeat.tblastn.find.batches", formats=("5", "0", "6"))):
            self.assertEqual(other[0][3], "ERROR-TEXT")
            self.assertEqual(diff.exit_status(kept + other), 1)

    def test_a_kept_call_that_gives_the_first_error_now_must_leave_the_list(self):
        fixed = self.rows("scope.repeat.tblastn.find.batches", stderr=b"error of 5")
        self.assertEqual([row[3] for row in fixed], ["BOTH-REFUSE", "BOTH-REFUSE"])
        self.assertEqual(diff.kept_gone(fixed), [("scope.repeat.tblastn.find.batches", "[5,0]")])
        self.assertEqual(diff.exit_status(fixed), 1)
        self.assertIn("kept error texts gone", diff.summary(fixed, collections.Counter(), 1))
        # A kept call that did not run (--only, --programs) is not gone.
        self.assertEqual(diff.kept_gone(self.rows("scope.repeat.blastx.find.batches", stderr=b"error of 5")), [])

    def test_the_summary_counts_the_calls_by_their_error(self):
        rows = (self.rows("scope.repeat.tblastn.find.batches") + self.rows("a", stderr=b"error of 5")
                + self.rows("b", formats=("6", "5")) + self.rows("c"))
        line = next(line for line in diff.summary(rows, collections.Counter(), 4).splitlines()
                    if line.startswith("error text"))
        self.assertIn("calls with a format refused alone 4, that error 1, ERROR-TEXT 2, ERROR-TEXT-KEPT 1", line)

    def test_each_kept_entry_names_a_list_of_a_scope_cell(self):
        with tempfile.TemporaryDirectory() as work:
            cases = {case.stem: case for case in diff.scope_cases({}, Path(work), set(diff.PROGRAMS))}
        for (stem, formats), kept in diff.KEPT_ERROR_TEXT.items():
            self.assertIn(stem, cases)
            self.assertIn(formats, [diff.list_text(one) for one in cases[stem].lists])
            self.assertIn(kept, formats.strip("[]").split(","))


class NotRunTests(unittest.TestCase):
    """A `cwd=` row is not run: the library reads no run directory, and the driver runs every call in LOSAT/."""

    ROW = {"row_id": "db.x76.bp.cwd.f0", "program": "blastp", "kind": "ncbi", "db": "tests/db_search/of1/qid",
           "query": "tests/db_search/of1/qid_q1.fa", "extra_args": "cwd=tests/db_search/of1 -evalue 1", "outfmt": "0",
           "files": ""}

    def test_a_cwd_row_is_not_run_and_counted(self):
        self.assertEqual(diff.not_run(self.ROW), diff.NOT_RUN_PROCESS)
        rps = {**self.ROW, "row_id": "db.x76.rps.f0", "program": "rpsblast", "extra_args": ""}
        with mock.patch.object(diff.fixtures, "read_manifest", return_value=({}, [self.ROW, rps])):
            cases, skipped = diff.manifest_cases({}, set(diff.PROGRAMS))
        self.assertEqual(cases, [])
        self.assertEqual(skipped, {f"blastp ({diff.NOT_RUN_PROCESS})": 1,
                                   f"rpsblast ({diff.NOT_RUN_PROGRAM})": 1})
        self.assertIn(f"blastp ({diff.NOT_RUN_PROCESS}): 1", diff.summary([], skipped, 0))

    def test_no_cwd_row_of_the_manifest_is_run(self):
        rows = [row for row in diff.fixtures.read_manifest()[1]
                if any(diff.fixtures.is_cwd_token(token) for token in diff.fixtures.extra_tokens(row))]
        self.assertTrue(rows)
        for row in rows:
            self.assertIn(diff.not_run(row), (diff.NOT_RUN_PROGRAM, diff.NOT_RUN_PROCESS), row["row_id"])


if __name__ == "__main__":
    unittest.main()
