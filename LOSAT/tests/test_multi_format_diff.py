#!/usr/bin/env python3
"""Tests for multi_format_diff.py (no LOSAT binary is run)."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import losat_wording  # noqa: E402
import multi_format_diff as diff  # noqa: E402


def result(rc: int, *streams: bytes) -> diff.Result:
    return diff.Result(rc, list(streams), b"")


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


if __name__ == "__main__":
    unittest.main()
