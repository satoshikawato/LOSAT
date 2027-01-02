#!/usr/bin/env python3
"""Tests for multi_format_diff.py (no LOSAT binary is run)."""
from __future__ import annotations

import collections
import gzip
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))

import losat_wording  # noqa: E402
import multi_format_diff as diff  # noqa: E402
import multi_format_matrix as matrix  # noqa: E402


def result(rc: int, *streams: bytes, stderr: bytes = b"") -> diff.Result:
    return diff.Result(rc, list(streams), stderr)


W = diff.WebFormat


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

    # The list of kept calls is empty since PR #2285; its entries before it test the mechanism.
    KEPT = {("scope.repeat.tblastn.find.batches", "[5,0]"): "0", ("scope.repeat.tblastn.find.onebatch", "[5,0]"): "0",
            ("scope.repeat.blastx.find.onebatch", "[5,0]"): "0"}

    def setUp(self):
        patch = mock.patch.dict(diff.KEPT_ERROR_TEXT, self.KEPT)
        patch.start()
        self.addCleanup(patch.stop)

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

    def test_the_posts_of_a_first_format_that_writes_alone_come_before_the_error(self):
        # Rows db.hlb.bp.o3.b1 and db.hlb.ps.o3 (PRE_FETCH_SEQS_LIMIT=1), [15,7,...]: 15 alone writes and posts, 7 fails.
        alone = {**self.ALONE, "15": result(0, b"c", stderr=b"post of 15\n")}
        for stderr, first in ((b"post of 15\nerror of 0", "BOTH-REFUSE"), (b"error of 0", "ERROR-TEXT"),
                              (b"another post\nerror of 0", "ERROR-TEXT"), (b"post of 15\nerror of 5", "ERROR-TEXT")):
            multi = result(1, b"", b"", b"", stderr=stderr)
            self.assertEqual(diff.classify("0", 1, ("15", "0", "5"), alone, multi), first, stderr)
        # The posts of a later format, or of a first format that fails alone, are not the call's.
        multi = result(1, b"", b"", stderr=b"post of 15\nerror of 0")
        self.assertEqual(diff.classify("0", 0, ("0", "15"), alone, multi), "ERROR-TEXT")

    def test_a_later_formats_own_warnings_before_its_error_go_nowhere(self):
        # Rows db.x7.s7.sort.*.b2s3 (-sorthits 3), [0,5]: 0 writes without a post; 5 alone warns of -sorthits, then fails.
        warning = b"Warning: [blastp] The parameter -sorthits is ignored for output formats > 4.\n"
        alone = {"0": result(0, b"a"), "15": result(0, b"c", stderr=b"post of 15\n"),
                 "5": result(1, b"", stderr=warning + b"line 1 of the error\nline 2\n")}
        error = b"line 1 of the error\nline 2\n"
        for formats, stderr, last in ((("0", "5"), error, "BOTH-REFUSE"), (("0", "5"), warning + error, "BOTH-REFUSE"),
                                      (("15", "5"), b"post of 15\n" + error, "BOTH-REFUSE"),
                                      (("15", "5"), error, "ERROR-TEXT"), (("0", "5"), b"line 2\n", "ERROR-TEXT"),
                                      (("0", "5"), b"", "ERROR-TEXT"), (("0", "5"), error[1:], "ERROR-TEXT")):
            multi = result(1, b"", b"", stderr=stderr)
            self.assertEqual(diff.classify("5", 1, formats, alone, multi), last, (formats, stderr))
        # The call's first format posts its own: without them the call lost its diagnostics.
        self.assertEqual(diff.classify("5", 0, ("5", "0"), alone, result(1, b"", b"", stderr=error)), "ERROR-TEXT")

    def test_the_posts_of_a_call_with_num_descriptions_are_those_of_its_first_format_above_4(self):
        # Row db.hlb.ps.phi.sp.nd_yx.0.d1a3 (-num_descriptions 1), [0,6] and [0,6,7]: 0 writes, 6 and 7 fail.
        ignored, few = b"Warning: [psiblast] ignored\n", b"Warning: [psiblast] few\n"
        error = b"the error\n"
        alone = {"0": result(0, b"a", stderr=few), "6": result(1, b"", stderr=ignored + few + error),
                 "7": result(1, b"", stderr=ignored + few + error), "5": result(0, b"b", stderr=ignored + few)}
        argv = ["-num_descriptions", "1"]
        for formats, stderr, words, expected in (
                (("0", "6"), ignored + few + error, argv, "BOTH-REFUSE"),
                (("0", "6", "7"), ignored + few + error, argv, "BOTH-REFUSE"),
                (("0", "5", "6"), ignored + few + error, argv, "BOTH-REFUSE"),
                (("0", "6"), ignored + few + error, ["-num_alignments", "1"], "BOTH-REFUSE"),
                (("0", "6"), few + error, argv, "ERROR-TEXT"), (("0", "6"), ignored + few + error, [], "ERROR-TEXT"),
                (("0", "6"), few + error, [], "BOTH-REFUSE")):
            multi = result(1, *([b""] * len(formats)), stderr=stderr)
            got = diff.classify("6", formats.index("6"), formats, alone, multi, None, words)
            self.assertEqual(got, expected, (formats, stderr, words))
        # The first format above 4 fails alone too: its warnings come before the error of the format before it.
        alone["0"] = result(1, b"", stderr=few + b"error of 0\n")
        multi = result(1, b"", b"", stderr=ignored + few + b"error of 0\n")
        self.assertEqual(diff.classify("0", 0, ("0", "6"), alone, multi, None, argv), "BOTH-REFUSE")
        # An error post of that first format is the call's too: a call that loses it is a wrong text.
        post = b"Error: (803.7) post\n"
        alone = {"0": result(1, b"", stderr=b"error of 0\n"), "6": result(1, b"", stderr=post + b"error of 6\n")}
        for stderr, expected in ((post + b"error of 0\n", "BOTH-REFUSE"), (b"error of 0\n", "ERROR-TEXT")):
            multi = result(1, b"", b"", stderr=stderr)
            self.assertEqual(diff.classify("0", 0, ("0", "6"), alone, multi, None, argv), expected, stderr)
        # Both formats post the same line: the call posts it once.
        alone["0"] = result(1, b"", stderr=post + b"error of 0\n")
        for stderr, expected in ((post + b"error of 0\n", "BOTH-REFUSE"), (b"error of 0\n", "ERROR-TEXT")):
            multi = result(1, b"", b"", stderr=stderr)
            self.assertEqual(diff.classify("0", 0, ("0", "6"), alone, multi, None, argv), expected, stderr)
        # A post of the refused format alone, which the call lost, is a wrong text.
        alone["6"] = result(1, b"", stderr=b"error of 6\n")
        multi = result(1, b"", b"", stderr=b"error of 0\n")
        self.assertEqual(diff.classify("0", 0, ("0", "6"), alone, multi, None, argv), "ERROR-TEXT")
        # The last line is the run's own error, also where it has the form of a post.
        self.assertEqual(diff.posts_before_error(result(1, b"", stderr=post)), b"")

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


class WebCallTests(unittest.TestCase):
    """LOSAT Web's calls (`--calls`): web_calls' JSON lines, each call once, its classes and lead ruling G2."""

    CASE = diff.Case("db.x7.bp.c", "blastp", ["-subject", "s.fa", "-query", "q.fa", "-parse_deflines"], {}, [],
                     owns=["6", "0"])

    @staticmethod
    def line(key, *calls, error=None):
        """A JSON line of web_calls: each call's formats (outfmt, fails[, handler])."""
        entry = {"key": key}
        if error is None:
            entry["calls"] = [[{"outfmt": one[0], "number": int(one[0].split()[0]), "stream": 0,
                                "fails": "call" if one[1] else "alone", **({"handler": one[2]} if one[2:] else {})}
                               for one in call] for call in calls]
        else:
            entry["error"] = error
        return diff.json.dumps(entry)

    def test_the_argv_lines_key_each_own_format_and_the_calls_read_back(self):
        lines = diff.web_argv_lines([self.CASE]).splitlines()
        self.assertEqual(lines[0].split("\t"), ["db.x7.bp.c | 6", "blastp", *self.CASE.argv, "-num_threads", "1",
                                               "-outfmt", "6"])
        self.assertEqual(lines[1].split("\t")[0], "db.x7.bp.c | 0")
        calls = diff.read_calls(self.line("db.x7.bp.c | 6 qseqid sseqid", [("6 qseqid sseqid", True), ("6", False)])
                                + "\n" + self.line("db.x7.bp.c | 20", error="bad"))
        self.assertEqual(calls, {("db.x7.bp.c", "6 qseqid sseqid"): [(diff.WebFormat("6 qseqid sseqid", True),
                                                                       diff.WebFormat("6", False))],
                                 ("db.x7.bp.c", "20"): "bad"})
        # The formatting handler's warnings that LOSAT Web adds for a later format (web_calls' `handler`).
        calls = diff.read_calls(self.line("db.x7.bp.c | 0", [("0", True), ("6", False, "Warning: [blastp] h\n")]))
        self.assertEqual(calls[("db.x7.bp.c", "0")][0][1], ("6", False, b"Warning: [blastp] h\n"))

    def test_each_call_runs_once_and_the_own_format_alone_not_at_all(self):
        calls = diff.read_calls("\n".join([
            self.line("db.x7.bp.c | 6", [("6", True), ("7", False), ("11", False), ("0", False)]),
            self.line("db.x7.bp.c | 0", [("5", True)], [("0", False)])]))
        skipped = collections.Counter()
        runs = diff.web_calls(self.CASE, calls, skipped)
        self.assertEqual([text for _, _, text in runs], ["[6*,7,11,0]", "[0]/own=0"])
        self.assertEqual(skipped, {})
        calls[("db.x7.bp.c", "0")] = "the adapter refuses it"
        diff.web_calls(self.CASE, calls, skipped)
        self.assertEqual(skipped, {f"blastp own format ({diff.NOT_RUN_WEB['argv']})": 1})
        with self.assertRaises(SystemExit):
            diff.web_calls(diff.Case("other", "blastp", [], {}, [], owns=["6"]), calls, skipped)

    def test_g2_cells_and_calls_are_not_run_and_counted(self):
        skipped = collections.Counter()
        masker = diff.Case("m", "blastn", ["-window_masker_db", "w"], {}, [], owns=["6"])
        self.assertEqual(diff.web_calls(masker, {}, skipped), [])
        psi = diff.Case("p", "psiblast", ["-out_pssm", "x"], {}, [], owns=["6"])
        calls = {("p", "6"): [(diff.WebFormat("6", True), diff.WebFormat("7", False)),
                              (diff.WebFormat("11", False),)]}
        self.assertEqual([text for _, _, text in diff.web_calls(psi, calls, skipped)], ["[6*,7]"])
        self.assertEqual(skipped, {f"blastn cell ({diff.NOT_RUN_WEB['masker']})": 1,
                                   f"psiblast call ({diff.NOT_RUN_WEB['pssm']})": 1})
        self.assertEqual(diff.NOT_RUN_IMPORT, diff.not_run(
            {**NotRunTests.ROW, "extra_args": "-import_search_strategy s.asn"}))

    CALL = (diff.WebFormat("6", True), diff.WebFormat("7", False), diff.WebFormat("11", False),
            diff.WebFormat("0", False))

    def classes(self, alone, multi, call=CALL):
        return [diff.classify_web(position, call, alone, multi) for position in range(len(call))]

    @staticmethod
    def web(rc, streams, refused=None, error=b"", diagnostics=b""):
        return diff.WebResult(rc, list(streams), list(refused or [None] * len(streams)), error,
                              diagnostics=diagnostics)

    def test_classes_of_a_call(self):
        alone = {"6": result(0, b"a"), "7": result(0, b"b"), "11": result(0, b"c"), "0": result(0, b"d")}
        self.assertEqual(self.classes(alone, self.web(0, [b"a", b"b", b"c", b"x"])),
                         ["EQUAL", "EQUAL", "EQUAL", "BYTES-DIFFER"])
        # A format that passes alone and is refused in the call, or a call that fails while every format passes.
        self.assertEqual(self.classes(alone, self.web(0, [b"a", b"b", b"", b"d"], [None, None, b"e", None]))[2],
                         "OVER-REFUSAL")
        rows = diff.web_rows(self.CASE, "[6*,7,11,0]", self.CALL, alone, self.web(1, [b""] * 4))
        self.assertEqual({row[3] for row in rows}, {"OVER-REFUSAL"})
        # An over-refusal stops LOSAT Web's calls (the completion test), not the lists of one call error; the archive
        # under -parse_deflines too (one mode, no G1 exemption).
        self.assertEqual(len(diff.stop_rows(rows, web=True)), 4)
        self.assertEqual(diff.exit_status(rows), 0)

    def test_refusals_of_a_call(self):
        alone = {"6": result(1, b"", stderr=b"warning\nerror of 6\n"), "7": result(0, b"b"),
                 "11": result(0, b"c"), "0": result(1, b"", stderr=b"error of 0\n")}
        # The own format refuses: the call fails with its alone error (and posts its run alone's standard error); the
        # others are collateral or refuse too.
        self.assertEqual(self.classes(alone, self.web(1, [b""] * 4, error=b"error of 6",
                                                      diagnostics=b"warning\nerror of 6\n")),
                         ["BOTH-REFUSE", "COLLATERAL", "COLLATERAL", "BOTH-REFUSE"])
        self.assertEqual(self.classes(alone, self.web(1, [b""] * 4, error=b"error of 0"))[0], "ERROR-TEXT")
        # A format failing alone refuses alone in the call, with its alone error.
        alone["6"] = result(0, b"a")
        self.assertEqual(self.classes(alone, self.web(0, [b"a", b"b", b"c", b""], [None, None, None, b"error of 0"])),
                         ["EQUAL", "EQUAL", "EQUAL", "BOTH-REFUSE"])
        self.assertEqual(self.classes(alone, self.web(0, [b"a", b"b", b"c", b""], [None, None, None, b"other"]))[3],
                         "ERROR-TEXT")
        self.assertEqual(self.classes(alone, self.web(0, [b"a", b"b", b"c", b"d"]))[3], "MULTI-ONLY-WRITE")

    def test_one_mode_the_archive_failing_alone_under_parse_deflines_is_a_stop_row(self):
        # dev has PR #2072's adapter and the example its archive path (RecordFiles::unasked_archive; its
        # archive_records_refusal is gone since line RG-XT unit U11 writes a ranged record): the archive 11 is
        # judged as every format, with no note and no count apart (the pre-#2072 mode of lead ruling G1 is gone,
        # X7-2h-GATE-1MODE).
        alone = {"6": result(0, b"a"), "7": result(0, b"b"), "11": result(1, b"", stderr=b"range\n"), "0": result(0, b"d")}
        rows = diff.web_rows(self.CASE, "[6*,7,11,0]", self.CALL, alone, self.web(0, [b"a", b"b", b"c", b"d"]))
        self.assertEqual(rows[2][3], "MULTI-ONLY-WRITE")
        self.assertEqual(rows[2][10], "")
        self.assertEqual(diff.stop_rows(rows, web=True), [rows[2]])
        self.assertEqual(diff.exit_status(rows, web=True), 1)
        self.assertNotIn("after-2072", diff.summary(rows, collections.Counter(), 1, web=True))
        self.assertFalse(hasattr(diff, "after_2072"))

    def test_a_refused_format_is_marked_in_the_table(self):
        alone = {"6": result(0, b"a"), "7": result(0, b"b"), "11": result(0, b"c"), "0": result(1, b"", stderr=b"e\n")}
        rows = diff.web_rows(self.CASE, "[6*,7,11,0]", self.CALL, alone,
                             self.web(0, [b"a", b"b", b"c", b""], [None, None, None, b"e"]))
        self.assertEqual(rows[3][6:], ["0r", "0", "0", "y", "e"])
        # A written format: stderr_same says whether its posts are its run alone's (none on either side here).
        self.assertEqual(rows[0][6:], ["0", "1", "1", "y", ""])


class PostsTests(unittest.TestCase):
    """What LOSAT Web's call posts for each format it writes against that format's run alone (X7-2h-GATE-STDERR): the
    first format's are the call's diagnostics, a later format's what LOSAT Web adds for it after them (its formatting
    handler's warnings and its receiver), each line kept once as LOSAT Web keeps it."""

    POST = b"Error: (803.7) [blastp] Bad char [0x81] in string at line 1\n"
    HANDLER = b"Warning: [blastp] The parameter -line_length is not applicable for output formats > 4 .\n"

    @staticmethod
    def web(diagnostics, posts, streams, refused=None, rc=0, reruns=None, copied=None):
        """A call whose receivers `posts` note `copied`; not given: the whole receivers up to the first format that
        the search served, as of a search that writes no format on a line apart."""
        multi = diff.WebResult(rc, list(streams), list(refused or [None] * len(streams)), b"e" if rc else diagnostics,
                               diagnostics=diagnostics, posts=list(posts), reruns=dict(reruns or {}))
        served = diff.first_served(multi)
        multi.copied = list(multi.posts[:None if served is None else served + 1] if copied is None else copied)
        return multi

    @staticmethod
    def classes(call, alone, multi):
        return [diff.classify_web(position, call, alone, multi) for position in range(len(call))]

    def test_lines_and_what_losat_web_adds_after_the_held_text(self):
        self.assertEqual(diff.post_lines(b"a\nb"), [b"a\n", b"b"])
        self.assertEqual(diff.post_lines(b"\n\na\n"), [b"\n", b"\n", b"a\n"])
        self.assertEqual(diff.post_lines(b""), [])
        # Only the line feed ends a line (`split_inclusive`), not a carriage return or a form feed.
        self.assertEqual(diff.post_lines(b"x\r\x0cy\n"), [b"x\r\x0cy\n"])
        # A line is added where its copies so far outnumber those held; a later text counts against the most held.
        self.assertEqual(diff.added([b"s\nq\nq\n"], b"s\nq\n"), b"q\n")
        self.assertEqual(diff.added([b"h\n", b"h\nq\n"], b""), b"h\nh\nq\n")
        # A line of a format's own that equals one of every format's run is one more copy of it.
        self.assertEqual(diff.added([b"", b"s\n"], b"s\n", diff.collections.Counter([b"s\n"])), b"s\n")
        self.assertEqual(diff.added([b"x\r\n"], b"x\n"), b"x\r\n")

    def test_the_first_format_posts_the_calls_diagnostics(self):
        call = (W("5", True), W("6", False))
        alone = {"5": result(0, b"a", stderr=b"s\n"), "6": result(0, b"b", stderr=b"s\nq\n")}
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"", b"q\n"], [b"a", b"b"])), ["EQUAL", "EQUAL"])
        for diagnostics in (b"", b"s\nq\n", b"s\ns\n", b"s"):
            multi = self.web(diagnostics, [b"", b"q\n"], [b"a", b"b"])
            self.assertEqual(self.classes(call, alone, multi)[0], "POSTS-DIFFER", diagnostics)
        # What the first format's receiver adds to the diagnostics is its post too (the later search of a split call).
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"r\n", b"q\n"], [b"a", b"b"]))[0],
                         "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"s\n", b"q\n"], [b"a", b"b"]))[0], "EQUAL")

    def test_an_archive_that_its_run_alone_ended_posts_what_that_run_posted(self):
        # Review of #2426, L2: what the run posts beside its reports (a warning of its own reads), in its order.
        call = (W("6", True), W("11", False))
        alone = {"6": result(0, b"a", stderr=b"s\n"), "11": result(0, b"c", stderr=b"s\nw\np\ns\n")}

        def web(receiver, reruns):
            return self.web(b"s\n", [b"", receiver], [b"a", b"c"], reruns=reruns)

        self.assertEqual(self.classes(call, alone, web(b"p\ns\n", None)), ["EQUAL", "POSTS-DIFFER"])
        multi = web(b"", {1: (b"s\nw\np\ns\n", b"p\ns\n")})
        self.assertEqual(self.classes(call, alone, multi), ["EQUAL", "EQUAL"])
        # The shared search's receiver is not the archive's then; it still tells that search's own lines.
        self.assertEqual(diff.later_added(1, call, web(b"x\n", multi.reruns)), b"w\np\ns\n")
        # The run's own lines count on top of the search's also where it does not repeat those, as `Diagnostics::alone`.
        self.assertEqual(diff.later_added(1, call, web(b"", {1: (b"s\np\n", b"s\np\n")})), b"s\np\n")
        self.assertEqual(diff.later_added(1, call, web(b"", {1: (b"s\n", b"")})), b"")
        handled = (call[0], W("11", False, self.HANDLER))
        self.assertEqual(diff.later_added(1, handled, web(b"", {1: (self.HANDLER + b"s\n", b"")})), self.HANDLER)

    def test_a_later_format_posts_its_receiver(self):
        # RV-V1 findings 1 and 2: the archive's posts, or a later format's queries' warnings, that reach no receiver.
        call = (W("6", True), W("7", False), W("11", False), W("0", False))
        alone = {"6": result(0, b"a", stderr=b"s\n"), "7": result(0, b"b", stderr=b"s\n"),
                 "11": result(0, b"c", stderr=b"s\n" + self.POST), "0": result(0, b"d", stderr=b"s\n")}
        streams = [b"a", b"b", b"c", b"d"]
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"", b"", self.POST, b""], streams)),
                         ["EQUAL"] * 4)
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b""] * 4, streams)),
                         ["EQUAL", "EQUAL", "POSTS-DIFFER", "EQUAL"])
        # A post in another format's receiver, one that the format's run alone does not make.
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"", self.POST, self.POST, b""], streams)),
                         ["EQUAL", "POSTS-DIFFER", "EQUAL", "EQUAL"])
        # A line that the first format's reports wrote to the diagnostics, of which its receiver holds a copy, adds
        # nothing in a later format's receiver (BLASTX gives a later format's whole standard error of its reports);
        # one that the run of every format writes is a copy more there.
        for copied, later in ((b"s\n", "EQUAL"), (b"", "POSTS-DIFFER")):
            multi = self.web(b"s\n", [copied, b"s\n", b"s\n" + self.POST, b"s\n"], streams)
            self.assertEqual(self.classes(call, alone, multi), ["EQUAL"] + [later] * 3)
        # The archive's post that ends with a line of every format's run (the title's, which ends the post of
        # -export_search_strategy's file too; line WQA's walk F2, 2026-12-24).
        alone["11"] = result(0, b"c", stderr=b"s\n" + self.POST + b"s\n")
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"", b"", self.POST + b"s\n", b""], streams)),
                         ["EQUAL"] * 4)
        alone["11"] = result(0, b"c", stderr=b"s\n" + self.POST)
        # A line that the run alone writes twice is posted twice.
        alone["7"] = result(0, b"b", stderr=b"s\nq\nq\n")
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"", b"q\n", self.POST, b""], streams))[1],
                         "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b"", b"q\nq\n", self.POST, b""], streams))[1],
                         "EQUAL")

    def test_the_formatting_handlers_warnings_of_a_later_format(self):
        call = (W("0", True), W("6", False, self.HANDLER), W("7", False, self.HANDLER))
        alone = {"0": result(0, b"a", stderr=b"s\n"), "6": result(0, b"b", stderr=self.HANDLER + b"s\n"),
                 "7": result(0, b"c", stderr=self.HANDLER + b"s\n")}
        streams = [b"a", b"b", b"c"]
        self.assertEqual(self.classes(call, alone, self.web(b"s\n", [b""] * 3, streams)), ["EQUAL"] * 3)
        bare = (W("0", True), W("6", False), W("7", False))
        self.assertEqual(self.classes(bare, alone, self.web(b"s\n", [b""] * 3, streams)),
                         ["EQUAL", "POSTS-DIFFER", "POSTS-DIFFER"])
        # A handler's warning that the diagnostics hold (the first format's own) is not added again.
        first = (W("6", True, self.HANDLER), W("7", False, self.HANDLER))
        self.assertEqual(self.classes(first, alone, self.web(self.HANDLER + b"s\n", [b""] * 2, [b"b", b"c"])),
                         ["EQUAL"] * 2)

    def test_a_format_refused_in_a_call_that_completes_posts_what_its_run_alone_posts_before_its_error(self):
        # LOSAT Web adds a refused later format's handler warnings and receiver, then its refusal (search_all).
        call = (W("6", True), W("0", False, self.HANDLER))
        alone = {"6": result(0, b"a", stderr=b"s\n"),
                 "0": result(1, b"", stderr=self.HANDLER + b"s\nq\nerror of 0\n")}

        def refused(receiver, refusal=b"error of 0", streams=(b"a", b"")):
            return self.web(b"s\n", [b"", receiver], streams, refused=[None, refusal])

        self.assertEqual(self.classes(call, alone, refused(b"q\n")), ["EQUAL", "BOTH-REFUSE"])
        # Its queries' warning before the refusal lost, or a line that its run alone does not post.
        self.assertEqual(self.classes(call, alone, refused(b""))[1], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, refused(b"q\nr\n"))[1], "POSTS-DIFFER")
        # Its formatting handler's warnings: without them from web_calls, LOSAT Web would not add them.
        self.assertEqual(self.classes((W("6", True), W("0", False)), alone, refused(b"q\n"))[1], "POSTS-DIFFER")
        # Another refusal is ERROR-TEXT whatever the posts; bytes that differ stay BYTES-DIFFER.
        self.assertEqual(self.classes(call, alone, refused(b"", refusal=b"other"))[1], "ERROR-TEXT")
        self.assertEqual(self.classes(call, alone, refused(b"q\n", streams=(b"x", b"")))[0], "BYTES-DIFFER")
        self.assertEqual(diff.before_error(b"s\nq\nerror of 0\n\n", b"error of 0\n"), b"s\nq\n")
        self.assertEqual(diff.before_error(b"error of 0\n", b"error of 0"), b"")

    def test_a_first_format_refused_in_a_call_that_completes_posts_the_start_of_the_diagnostics(self):
        # A call of the other hit list size (`[6,7]/own=5`) whose first format is refused alone: the diagnostics go on
        # with the other formats' lines after its refusal.
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nerror of 6\n"), "7": result(0, b"b", stderr=b"s\nq\n")}

        def multi(diagnostics):
            return self.web(diagnostics, [b"", b""], [b"", b"b"], refused=[b"error of 6", None])

        self.assertEqual(self.classes(call, alone, multi(b"s\nq\n")), ["BOTH-REFUSE", "EQUAL"])
        self.assertEqual(self.classes(call, alone, multi(b"t\nq\n"))[0], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, multi(b""))[0], "POSTS-DIFFER")

    def test_the_rest_of_the_diagnostics_after_a_refused_first_format_goes_with_the_first_written_format(self):
        # Review RV_U7 R2-1: the search writes the diagnostics on after the refused first format's lines, for the
        # formats after it (stream 3 shows them all). The first written format takes that rest: the lines that its run
        # alone posts beyond the refused format's, against the rest with what LOSAT Web adds for it.
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nerror of 6\n"), "7": result(0, b"b", stderr=b"s\nq\n")}

        def multi(diagnostics, posts=(b"", b"")):
            return self.web(diagnostics, list(posts), [b"", b"b"], refused=[b"error of 6", None])

        self.assertEqual(self.classes(call, alone, multi(b"s\nq\n")), ["BOTH-REFUSE", "EQUAL"])
        # The reviewer's probe: a line that no run alone posts, after or before the written format's.
        for diagnostics in (b"s\nq\nX\n", b"s\nX\nq\n"):
            self.assertEqual(self.classes(call, alone, multi(diagnostics)), ["BOTH-REFUSE", "POSTS-DIFFER"],
                             diagnostics)
        # The written format's line lost, written twice, or in its receiver instead (LOSAT Web adds it after the
        # diagnostics: the same posts).
        self.assertEqual(self.classes(call, alone, multi(b"s\n"))[1], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, multi(b"s\nq\nq\n"))[1], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, multi(b"s\n", posts=(b"", b"q\n"))), ["BOTH-REFUSE", "EQUAL"])
        # A start that is not the refused format's: the start goes to the refused format's row, the rest stays the
        # written format's, and the line s that both runs alone post is on stream 3 for neither (by owner, review RV_U7
        # R3-N1: the written format's lines beyond the diagnostics are compared as a later format's).
        self.assertEqual(self.classes(call, alone, multi(b"t\nq\n")), ["POSTS-DIFFER", "POSTS-DIFFER"])
        self.assertEqual(diff.compared_posts(0, call, alone, multi(b"t\nq\n")), (b"s\n", b"t\n"))
        self.assertEqual(diff.compared_posts(1, call, alone, multi(b"t\nq\n")), (b"q\ns\n", b"q\n"))
        rows = diff.web_rows(diff.Case("c", "blastp", [], {}, [], owns=["5"]), "[6,7]/own=5", call, alone,
                             multi(b"s\nq\nX\n"))
        self.assertEqual([row[9] for row in rows], ["y", "n"])
        self.assertEqual(diff.compared_posts(1, call, alone, multi(b"s\nq\nX\n")), (b"q\n", b"q\nX\n"))
        # The written format's handler's warnings, which LOSAT Web adds after the diagnostics (compared there, as a
        # later format's); without them from web_calls, LOSAT Web would not add them.
        alone["7"] = result(0, b"b", stderr=self.HANDLER + b"s\nq\n")
        handled = (W("6", False), W("7", False, self.HANDLER))
        self.assertEqual(self.classes(handled, alone, multi(b"s\nq\n")), ["BOTH-REFUSE", "EQUAL"])
        self.assertEqual(self.classes(handled, alone, multi(b"s\nq\nX\n"))[1], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, multi(b"s\nq\n"))[1], "POSTS-DIFFER")
        # Several formats refused first ([6,7,0], 7 refused after the second query's warning): the first written one
        # takes the rest, the refused later one is compared as before.
        alone = {"6": result(1, b"", stderr=b"s\nq1\nerror of 6\n"), "7": result(1, b"", stderr=b"s\nq1\nq2\ne7\n"),
                 "0": result(0, b"d", stderr=b"s\nq1\nq2\nq3\n")}
        three = (W("6", False), W("7", False), W("0", False))

        def refused(diagnostics):
            return self.web(diagnostics, [b""] * 3, [b"", b"", b"d"], refused=[b"error of 6", b"e7", None])

        self.assertEqual(self.classes(three, alone, refused(b"s\nq1\nq2\nq3\n")),
                         ["BOTH-REFUSE", "BOTH-REFUSE", "EQUAL"])
        self.assertEqual(self.classes(three, alone, refused(b"s\nq1\nX\nq2\nq3\n"))[2], "POSTS-DIFFER")

    def test_a_call_that_writes_no_format_accounts_for_each_line_of_the_rest(self):
        # Every format refused alone in a call that completes (the other search under -parse_deflines): no format
        # takes the rest of the diagnostics, so each of its lines must be one that a later format's run alone posts
        # beyond the first's (on the first format's row).
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nq1\nerror of 6\n"), "7": result(1, b"", stderr=b"s\nq1\nq2\ne7\n")}

        def multi(diagnostics):
            return self.web(diagnostics, [b"", b""], [b"", b""], refused=[b"error of 6", b"e7"])

        self.assertEqual(self.classes(call, alone, multi(b"s\nq1\nq2\n")), ["BOTH-REFUSE", "BOTH-REFUSE"])
        for diagnostics in (b"s\nq1\nq2\nX\n", b"s\nq1\nq2\nq2\n", b"s\nq1\nq1\nq2\n"):
            self.assertEqual(self.classes(call, alone, multi(diagnostics)), ["POSTS-DIFFER", "BOTH-REFUSE"],
                             diagnostics)
        self.assertEqual(diff.compared_posts(0, call, alone, multi(b"s\nq1\nq2\nX\n")), (b"s\nq1\n", b"s\nq1\nX\n"))
        # A call of one format, refused: nothing may follow its posts.
        one = (W("6", False),)
        single = self.web(b"s\nq1\nq2\n", [b""], [b""], refused=[b"error of 6"])
        self.assertEqual(self.classes(one, alone, single), ["POSTS-DIFFER"])

    def test_a_refused_first_format_and_the_written_one_are_compared_by_owner_not_by_place(self):
        # Review RV_U7 R3-N1: LOSAT Web writes a receiver's lines after the diagnostics (search_all), wherever the run
        # alone writes them among the search's lines; compared by place, such calls gave false rows (the reviewer's
        # probes).
        call = (W("6", False), W("7", False))

        def multi(diagnostics, posts):
            return self.web(diagnostics, list(posts), [b"", b"b"], refused=[b"error of 6", None])

        # The written format's receiver line r1, which its run alone writes between the search's lines q1 and q2.
        alone = {"6": result(1, b"", stderr=b"s\nerror of 6\n"), "7": result(0, b"b", stderr=b"s\nq1\nr1\nq2\n")}
        self.assertEqual(self.classes(call, alone, multi(b"s\nq1\nq2\n", (b"", b"r1\n"))), ["BOTH-REFUSE", "EQUAL"])
        # The same texts where the call writes its first format (the ordinary path): EQUAL, as before.
        ordinary = (W("6", True), W("7", False))
        written = {"6": result(0, b"a", stderr=b"s\nq1\nq2\n"), "7": alone["7"]}
        self.assertEqual(self.classes(ordinary, written, self.web(b"s\nq1\nq2\n", [b"", b"r1\n"], [b"a", b"b"])),
                         ["EQUAL", "EQUAL"])
        # The rest out of its order, the receiver's line lost, or a line too many, still differ.
        for diagnostics, posts in ((b"s\nq2\nq1\n", (b"", b"r1\n")), (b"s\nq1\nq2\n", (b"", b"")),
                                   (b"s\nq1\nq2\n", (b"", b"r1\nr2\n"))):
            self.assertEqual(self.classes(call, alone, multi(diagnostics, posts))[1], "POSTS-DIFFER",
                             (diagnostics, posts))
        # The refused first format's receiver line r0, which LOSAT Web writes after the diagnostics too: the start of
        # the diagnostics that is that format's is its one other line (diagnostics_split).
        alone = {"6": result(1, b"", stderr=b"s\nr0\nerror of 6\n"), "7": result(0, b"b", stderr=b"s\nr0\nq2\n")}
        self.assertEqual(self.classes(call, alone, multi(b"s\nq2\n", (b"r0\n", b"r0\n"))), ["BOTH-REFUSE", "EQUAL"])
        self.assertEqual(diff.diagnostics_split(call, b"s\nr0\n", multi(b"s\nq2\n", (b"r0\n", b"r0\n"))),
                         (b"s\n", b"q2\n"))
        # Where only the refused format's receiver holds r0, the written format's receiver lacks a line that its run
        # alone posts: a library row of the per-format reading (stream 3 shows r0 once, for the first format).
        self.assertEqual(self.classes(call, alone, multi(b"s\nq2\n", (b"r0\n", b""))), ["BOTH-REFUSE", "POSTS-DIFFER"])
        # The refused format's receiver line lost: its row.
        self.assertEqual(self.classes(call, alone, multi(b"s\nq2\n", (b"", b"r0\n"))), ["POSTS-DIFFER", "EQUAL"])

    def test_a_call_that_writes_no_format_checks_the_rest_in_each_later_formats_order(self):
        # Review RV_U7 R3-N2: where the call writes no format, each later format's lines that the diagnostics hold after
        # the refused first format's start come in the rest in their order (other later formats' lines may come between
        # them); each line of the rest is accounted for on the first format's row, as before.
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nq1\nerror of 6\n"),
                 "7": result(1, b"", stderr=b"s\nq1\nq2\nq3\ne7\n")}

        def multi(diagnostics, count=2):
            return self.web(diagnostics, [b""] * count, [b""] * count, refused=[b"error of 6", b"e7", b"e0"][:count])

        self.assertEqual(self.classes(call, alone, multi(b"s\nq1\nq2\nq3\n")), ["BOTH-REFUSE", "BOTH-REFUSE"])
        # The reviewer's probe: q3 before q2.
        self.assertEqual(self.classes(call, alone, multi(b"s\nq1\nq3\nq2\n")), ["BOTH-REFUSE", "POSTS-DIFFER"])
        self.assertEqual(diff.compared_posts(1, call, alone, multi(b"s\nq1\nq3\nq2\n")), (b"q2\nq3\n", b"q2\n"))
        # Two later formats, each in its own order: 7 stops after q2, 0 goes on to q3.
        three = (W("6", False), W("7", False), W("0", False))
        alone["7"] = result(1, b"", stderr=b"s\nq1\nq2\ne7\n")
        alone["0"] = result(1, b"", stderr=b"s\nq1\nq2\nq3\ne0\n")
        self.assertEqual(self.classes(three, alone, multi(b"s\nq1\nq2\nq3\n", 3)), ["BOTH-REFUSE"] * 3)
        self.assertEqual(self.classes(three, alone, multi(b"s\nq1\nq3\nq2\n", 3)),
                         ["BOTH-REFUSE", "BOTH-REFUSE", "POSTS-DIFFER"])
        # A line that both later formats post and the rest lacks: their rows.
        self.assertEqual(self.classes(three, alone, multi(b"s\nq1\nq3\n", 3)),
                         ["BOTH-REFUSE", "POSTS-DIFFER", "POSTS-DIFFER"])
        self.assertEqual(diff.in_order(b"a\nb\n", b"a\nx\nb\n"), b"a\nb\n")
        self.assertEqual(diff.in_order(b"a\nb\n", b"b\na\n"), b"a\n")
        self.assertEqual(diff.in_order(b"a\na\n", b"a\n"), b"a\n")

    def test_a_failed_call_of_the_other_search_whose_own_format_fails_alone_is_not_compared(self):
        # Review RV_U7 R3-1: where the own format fails alone too (an error that both searches hit, or the own format's
        # own), LOSAT Web's run ends with the own search's error and shows nothing of the other search's call.
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nerror of 6\n"), "7": result(1, b"", stderr=b"s\nerror E\n")}

        def failed(diagnostics, error, own_fails, refused=None):
            return diff.WebResult(1, [b""] * 2, list(refused or [None] * 2), error, diagnostics=diagnostics,
                                  own_fails=own_fails)

        # The reviewer's probe "failed other, 6 refused": ERROR-TEXT on 6 where the own format passes alone.
        self.assertEqual(self.classes(call, alone, failed(b"s\nerror E\n", b"error E", False, [b"error of 6", None])),
                         ["ERROR-TEXT", "BOTH-REFUSE"])
        self.assertEqual(self.classes(call, alone, failed(b"s\nerror E\n", b"error E", True, [b"error of 6", None])),
                         ["BOTH-REFUSE", "BOTH-REFUSE"])
        # Round 2's probe: another error after a line that no run alone posts; not compared, and the note says why.
        other = failed(b"X\nerror OTHER\n", b"error OTHER", True)
        self.assertEqual(self.classes(call, alone, other), ["BOTH-REFUSE", "BOTH-REFUSE"])
        rows = diff.web_rows(diff.Case("c", "blastp", [], {}, [], owns=["5"]), "[6,7]/own=5", call, alone, other)
        self.assertEqual([row[10] for row in rows], [diff.OWN_FAILS_NOTE + "error OTHER"] * 2)
        self.assertEqual(diff.stop_rows(rows, web=True), [])
        self.assertIsNone(diff.compared_posts(1, call, alone, other))
        # A format that passes alone stays an over-refusal: the call fails while that format passes alone.
        alone["6"] = result(0, b"a", stderr=b"s\n")
        self.assertEqual(self.classes(call, alone, other)[0], "OVER-REFUSAL")
        # The mark is the other search's: a failed call of the own search is judged as before.
        own = (W("6", True), W("7", False))
        alone["6"] = result(1, b"", stderr=b"s\nerror of 6\n")
        self.assertFalse(diff.own_needed(own, other))
        self.assertTrue(diff.own_needed(call, other))
        self.assertEqual(self.classes(own, alone, failed(b"s\nerror OTHER\n", b"error OTHER", True))[0], "ERROR-TEXT")

    def test_the_runners_run_the_own_format_alone_for_a_failed_call_of_the_other_search(self):
        # The driver and the matrix run the own format alone once, where a call of the other search fails, and judge
        # the call by it.
        with tempfile.TemporaryDirectory() as work:
            log = Path(work) / "log"
            fake = Path(work) / "fake_example"
            fake.write_text(f"#!{sys.executable} -I\n" + textwrap.dedent("""\
                import os
                import sys
                words = sys.argv[1:]
                with open(os.environ["LOG"], "a") as log:
                    log.write(" ".join(words[words.index("-num_threads") + 2:words.index("-out")]
                                       if "-out" in words else words[words.index("-num_threads") + 2:]) + "\\n")
                if "-outfmt_own" in words:
                    with open(words[words.index("-out") + 1] + ".error", "w") as error:
                        error.write("error E\\n")
                    sys.stderr.write("s\\nerror E\\n")
                    sys.exit(1)
                outfmt = words[words.index("-outfmt") + 1]
                if outfmt == "5" and os.environ["OWN"] == "passes":
                    sys.stdout.write("r")
                    sys.exit(0)
                sys.stderr.write(f"s\\nerror of {outfmt}\\n")
                sys.exit(1)
                """))
            fake.chmod(0o755)
            classes, notes = {}, {}
            for own in ("fails", "passes"):
                case = diff.Case("c", "blastp", ["-db", "d"], {"LOG": str(log), "OWN": own}, [], owns=["5"],
                                 calls=[("5", (W("6", False), W("7", False)), "[6,7]/own=5")])
                rows, _ = diff.run_web_case(fake, case, Path(work) / f"case_{own}")
                classes[own], notes[own] = [row[3] for row in rows], [row[10] for row in rows]
            matrix_rows, counts = matrix.run_variant(fake, case, Path(work) / "variant", None)
            runs = log.read_text().splitlines()
        self.assertEqual(classes, {"fails": ["BOTH-REFUSE"] * 2, "passes": ["ERROR-TEXT"] * 2})
        self.assertEqual(notes["fails"], [diff.OWN_FAILS_NOTE + "error E"] * 2)
        self.assertEqual(notes["passes"], ["error E"] * 2)
        self.assertEqual([row[3] for row in matrix_rows], ["ERROR-TEXT"] * 2)
        self.assertEqual(counts.runs, 4)
        self.assertEqual(runs.count("-outfmt 5"), 3)
        self.assertEqual(runs[:4], ["-outfmt 6", "-outfmt 7", "-outfmt_alone 6 -outfmt_alone 7 -outfmt_own 5",
                                    "-outfmt 5"])

    def test_a_call_of_the_other_search_that_times_out_is_not_judged_by_the_own_format(self):
        # Review RV_U7 R4-1: a timeout is a hang, not an error that ends the call. Where the own search comes after the
        # other (an own format of 0 to 4, search_groups), LOSAT Web would hang in this call; where it comes first, the
        # call is the library's. Either way the timeout stays ERROR-TEXT, a stop row, whether or not the own format
        # fails alone (the reviewer's probe r4 #1: BOTH-REFUSE with the note and no stop row where it fails alone).
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nerror R\n"), "7": result(1, b"", stderr=b"s\nerror R\n")}
        case = diff.Case("c", "blastp", [], {}, [], owns=["5"])
        for own_fails in (True, False):
            hung = diff.WebResult(-1, [b""] * 2, [None] * 2, b"timeout", timeout=True, own_fails=own_fails)
            rows = diff.web_rows(case, "[6,7]/own=5", call, alone, hung)
            self.assertEqual([(row[3], row[9], row[10]) for row in rows], [("ERROR-TEXT", "n", "timeout; timeout")] * 2,
                             own_fails)
            self.assertEqual(diff.stop_rows(rows, web=True), rows)
            self.assertFalse(diff.own_needed(call, hung))
            self.assertFalse(diff.ended_by_own(call, hung))
        # The runners: the own format's run alone decides nothing for a call that timed out, so neither runs it.
        with tempfile.TemporaryDirectory() as work:
            log = Path(work) / "log"
            fake = Path(work) / "fake_example"
            fake.write_text(f"#!{sys.executable} -I\n" + textwrap.dedent("""\
                import os
                import sys
                words = sys.argv[1:]
                with open(os.environ["LOG"], "a") as log:
                    log.write(" ".join(words[words.index("-num_threads") + 2:]) + "\\n")
                sys.stderr.write("s\\nerror R\\n")
                sys.exit(1)
                """))
            fake.chmod(0o755)
            real = diff.subprocess.run

            def run(command, **options):
                if "-outfmt_own" in command:
                    raise diff.subprocess.TimeoutExpired(command, diff.TIMEOUT)
                return real(command, **options)

            case = diff.Case("c", "blastp", ["-db", "d"], {"LOG": str(log)}, [], owns=["5"],
                             calls=[("5", call, "[6,7]/own=5")])
            with mock.patch.object(diff.subprocess, "run", run):
                rows, _ = diff.run_web_case(fake, case, Path(work) / "case")
                matrix_rows, counts = matrix.run_variant(fake, case, Path(work) / "variant", None)
            runs = log.read_text().splitlines()
        self.assertEqual([(row[3], row[10]) for row in rows], [("ERROR-TEXT", "timeout; timeout")] * 2)
        self.assertEqual([row[3] for row in matrix_rows], ["ERROR-TEXT"] * 2)
        self.assertEqual(counts.runs, 3)
        self.assertEqual(runs, ["-outfmt 6", "-outfmt 7"] * 2)

    def test_a_call_that_fails_with_its_own_formats_error_posts_its_run_alone(self):
        # LOSAT Web: stream 3 up to the run's error, then the error (search_all); the example: its diagnostics, then
        # the error.
        call = (W("6", True), W("7", False), W("0", False))
        alone = {"6": result(1, b"", stderr=b"s\nw\nerror of 6\n"), "7": result(0, b"b", stderr=b"s\n"),
                 "0": result(1, b"", stderr=b"error of 0\n")}

        def failed(diagnostics, error=b"error of 6"):
            return diff.WebResult(1, [b""] * 3, [None, None, b"error of 0"], error, diagnostics=diagnostics,
                                  posts=[b"", b"x\n", b"y\n"])

        self.assertEqual(self.classes(call, alone, failed(b"s\nw\nerror of 6\n")),
                         ["BOTH-REFUSE", "COLLATERAL", "BOTH-REFUSE"])
        # A warning before the error lost, another format's line before it, or the error written twice.
        for diagnostics in (b"s\nerror of 6\n", b"s\nw\nx\nerror of 6\n", b"s\nw\nerror of 6\nerror of 6\n"):
            self.assertEqual(self.classes(call, alone, failed(diagnostics)), ["POSTS-DIFFER", "COLLATERAL",
                                                                             "BOTH-REFUSE"], diagnostics)
        # Another error is ERROR-TEXT, as before.
        self.assertEqual(self.classes(call, alone, failed(b"s\nw\nerror of 0\n", b"error of 0"))[0], "ERROR-TEXT")
        rows = diff.web_rows(diff.Case("c", "blastp", [], {}, [], owns=["6"]), "[6*,7,0]", call, alone,
                             failed(b"s\nerror of 6\n"))
        self.assertEqual([row[9] for row in rows], ["n", "-", "y"])

    def test_an_error_of_line_feeds_only_is_compared_with_them(self):
        # Line RG-XT U7SELF (2026-12-23): after NCBI's object manager failed the diagnostic stream, the error is its
        # line feed alone (`cli::catch_all_text`; the psiblast and tblastn -in_pssm cells d3.om). Without its line feeds
        # it was empty and matched no run alone: ERROR-TEXT where the call's standard error is the run alone's.
        dump = b"Error: (1204.6) [tblastn] Failed to parse location of \nError: (1204.3) [tblastn] Seq-align ::= {\n}\n"
        self.assertTrue(diff.same_error(dump + b"\n", b"\n"))
        self.assertTrue(diff.same_error(b"\n", b"\n"))
        self.assertTrue(diff.same_error(b"p\n\n\n", b"\n\n"))
        self.assertFalse(diff.same_error(dump, b"\n"))
        self.assertFalse(diff.same_error(b"p\nerror E\n", b"\n"))
        self.assertFalse(diff.same_error(b"s\n", b""))
        self.assertEqual(diff.before_error(dump + b"\n", b"\n"), dump)
        call = (W("6", True), W("7", False), W("0", False))
        alone = {outfmt: result(1, b"", stderr=dump + b"\n") for outfmt in ("6", "7", "0")}

        def failed(diagnostics, error=b"\n"):
            return diff.WebResult(1, [b""] * 3, [None] * 3, error, diagnostics=diagnostics, posts=[b""] * 3)

        self.assertEqual(self.classes(call, alone, failed(dump + b"\n")), ["BOTH-REFUSE"] * 3)
        # Its posts are compared as every failed call's: a post lost is POSTS-DIFFER, another error ERROR-TEXT.
        self.assertEqual(self.classes(call, alone, failed(b"\n"))[0], "POSTS-DIFFER")
        scaled = b"LOSAT engine error: PSSM has a scaling factor of 2. PSI-BLAST does not accept scaled PSSMs\n"
        self.assertEqual(self.classes(call, alone, failed(dump + scaled, scaled))[0], "ERROR-TEXT")
        # A format refused so in a call that completes: its posts before the error against what the call posts for it.
        refusing = (W("5", True), W("6", False))
        alone = {"5": result(0, b"a", stderr=b"s\n"), "6": result(1, b"", stderr=b"s\nw\n\n")}
        completed = diff.WebResult(0, [b"a", b""], [None, b"\n"], b"s\n", diagnostics=b"s\n", posts=[b"", b"w\n"])
        self.assertEqual(self.classes(refusing, alone, completed), ["EQUAL", "BOTH-REFUSE"])
        completed.posts = [b"", b""]
        self.assertEqual(self.classes(refusing, alone, completed), ["EQUAL", "POSTS-DIFFER"])

    def test_a_failed_call_of_the_other_search_posts_as_search_all_writes_it(self):
        # Review RV_U7 R2-2: the other search's error (a call without a FailsCall format) does not end LOSAT Web's
        # run where the own format passes alone (own_fails false, the default here; R3-1); search_all writes that
        # search's warnings, its later formats' handler warnings and its error, which stands for each of its formats.
        call = (W("6", False), W("7", False))
        alone = {"6": result(1, b"", stderr=b"s\nerror E\n"), "7": result(1, b"", stderr=b"s\nerror E\n")}

        def failed(diagnostics, error=b"error E", refused=None, posts=(b"", b"")):
            return diff.WebResult(1, [b""] * 2, list(refused or [None] * 2), error, diagnostics=diagnostics,
                                  posts=list(posts))

        self.assertEqual(self.classes(call, alone, failed(b"s\nerror E\n")), ["BOTH-REFUSE", "BOTH-REFUSE"])
        # The reviewer's probe: another error, after a line that no run alone posts.
        probe = failed(b"X\nerror OTHER\n", b"error OTHER")
        self.assertEqual(self.classes(call, alone, probe), ["ERROR-TEXT", "ERROR-TEXT"])
        rows = diff.web_rows(diff.Case("c", "blastp", [], {}, [], owns=["5"]), "[6,7]/own=5", call, alone, probe)
        self.assertEqual([(row[9], row[10]) for row in rows], [("n", "error OTHER")] * 2)
        self.assertEqual(diff.stop_rows(rows, web=True), rows)
        # Its error with a line that no run alone posts, or without the line that they post.
        self.assertEqual(self.classes(call, alone, failed(b"X\nerror E\n")), ["POSTS-DIFFER", "POSTS-DIFFER"])
        self.assertEqual(self.classes(call, alone, failed(b"s\nX\nerror E\n"))[0], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, failed(b"error E\n")), ["POSTS-DIFFER", "POSTS-DIFFER"])
        # A later format's handler warnings: search_all adds them before the error; without them from web_calls, LOSAT
        # Web would not add them.
        alone["7"] = result(1, b"", stderr=self.HANDLER + b"s\nerror E\n")
        handled = (W("6", False), W("7", False, self.HANDLER))
        self.assertEqual(self.classes(handled, alone, failed(b"s\nerror E\n")), ["BOTH-REFUSE", "BOTH-REFUSE"])
        self.assertEqual(self.classes(call, alone, failed(b"s\nerror E\n"))[1], "POSTS-DIFFER")
        # A failed search's receivers are not shown: a later format's warning that only its receiver holds is lost.
        alone["7"] = result(1, b"", stderr=b"s\nq\nerror E\n")
        self.assertEqual(self.classes(call, alone, failed(b"s\nerror E\n", posts=(b"", b"q\n")))[1], "POSTS-DIFFER")
        self.assertEqual(self.classes(call, alone, failed(b"s\nq\nerror E\n", posts=(b"", b"q\n"))),
                         ["POSTS-DIFFER", "BOTH-REFUSE"])
        # The search's error stands for a format refused in it: its refusal is not shown, so its error is the call's.
        alone["7"] = result(1, b"", stderr=b"s\nerror E\n")
        refused = failed(b"s\nerror E\n", refused=[b"error of 6", None])
        self.assertEqual(self.classes(call, alone, refused), ["BOTH-REFUSE", "BOTH-REFUSE"])
        alone["6"] = result(1, b"", stderr=b"s\nerror of 6\n")
        self.assertEqual(self.classes(call, alone, refused), ["ERROR-TEXT", "BOTH-REFUSE"])
        self.assertEqual(diff.shown_error(0, call, refused), b"error E")
        # A format that passes alone is an over-refusal there, as before; the own search's failed call is unchanged.
        alone["6"] = result(0, b"a", stderr=b"s\n")
        self.assertEqual(self.classes(call, alone, failed(b"s\nerror E\n"))[0], "OVER-REFUSAL")

    def test_rows_stop_and_where_the_posts_differ(self):
        case = diff.Case("db.x7.bp.c", "blastp", [], {}, [], owns=["6"])
        call = (W("6", True), W("11", False))
        alone = {"6": result(0, b"a", stderr=b"s\n"), "11": result(0, b"c", stderr=b"s\np\n")}
        multi = self.web(b"s\n", [b"", b""], [b"a", b"c"])
        rows = diff.web_rows(case, "[6*,11]", call, alone, multi)
        self.assertEqual([(row[3], row[9]) for row in rows], [("EQUAL", "y"), ("POSTS-DIFFER", "n")])
        self.assertEqual(diff.stop_rows(rows, web=True), [rows[1]])
        self.assertEqual(diff.stop_rows(rows), [])
        self.assertEqual(diff.exit_status(rows, web=True), 1)
        self.assertIn("POSTS-DIFFER 1", diff.summary(rows, collections.Counter(), 1, web=True))
        self.assertEqual(diff.web_posts(1, call, alone["11"], multi), (b"p\n", b""))
        done = matrix.finished(rows[1], "web", alone["11"], b"c", None, diff.web_posts(1, call, alone["11"], multi))
        self.assertEqual(done[13], "posts at 0: b'p\\n' | b''")
        self.assertNotIn("POSTS-DIFFER", matrix.GOOD_CLASSES)

    def test_a_call_of_the_example_reads_the_diagnostics_and_the_receivers(self):
        with tempfile.TemporaryDirectory() as work:
            fake = Path(work) / "fake_example"
            fake.write_text(f"#!{sys.executable} -I\n" + textwrap.dedent("""\
                import sys
                words = sys.argv[1:]
                out = words[words.index("-out") + 1]
                count = sum(word in ("-outfmt", "-outfmt_alone") for word in words)
                for number in range(1, count + 1):
                    with open(f"{out}.{number}", "wb") as report:
                        report.write(b"report %d" % number)
                for name in ("posts", "copied"):
                    with open(f"{out}.2.{name}", "wb") as posts:
                        posts.write(b"q\\n")
                for name, text in ((".rerun", b"s\\nq\\n"), (".rerun_posts", b"q\\n")):
                    with open(f"{out}.2{name}", "wb") as posts:
                        posts.write(text)
                sys.stderr.write("s\\n")
                """))
            fake.chmod(0o755)
            folder = Path(work) / "call"
            folder.mkdir()
            (folder / f"{diff.OUT_NAME}.1.posts").write_bytes(b"stale\n")
            (folder / f"{diff.OUT_NAME}.1.copied").write_bytes(b"stale\n")
            (folder / f"{diff.OUT_NAME}.1.rerun").write_bytes(b"stale\n")
            case = diff.Case("c", "blastp", ["-db", "d"], {}, [], owns=["6"])
            got = diff.run_web_call(fake, case, "6", (W("6", True), W("0", False)), folder)
        self.assertEqual((got.rc, got.streams, got.refused), (0, [b"report 1", b"report 2"], [None, None]))
        self.assertEqual((got.diagnostics, got.posts), (b"s\n", [b"", b"q\n"]))
        self.assertEqual((got.reruns, got.copied), ({1: (b"s\nq\n", b"q\n")}, [b"", b"q\n"]))

    def test_a_first_format_that_ended_in_its_run_alone_gives_the_call_that_runs_posts(self):
        # The diagnostics are the first format's run alone's, whose reports' lines its receiver notes; each later
        # format that the search served has its whole standard error without its handler's lines.
        call = (W("6", True), W("0", False), W("7", False, self.HANDLER))
        alone = {"6": result(0, b"a", stderr=b"s\nq\n"), "0": result(0, b"b", stderr=b"s\nq\nr\n"),
                 "7": result(0, b"c", stderr=self.HANDLER + b"s\nt\n")}
        reruns = {0: (b"s\nq\n", b"q\n"), 1: (b"s\nq\nr\n", b"q\nr\n"), 2: (b"s\nt\n", b"t\n")}

        def web(reruns):
            return self.web(b"s\nq\n", [b"q\n", b"q\nr\n", b"t\n"], [b"a", b"b", b"c"], reruns=reruns,
                            copied=[b"q\n", b"", b""])

        multi = web(reruns)
        self.assertEqual(diff.shared_lines(call, multi), {b"s\n": 1})
        self.assertEqual(diff.later_added(1, call, multi), b"r\n")
        self.assertEqual(sorted(diff.post_lines(diff.later_added(2, call, multi))), [b"Warning: " + self.HANDLER[9:],
                                                                                    b"t\n"])
        self.assertEqual(self.classes(call[:2], alone, multi), ["EQUAL", "EQUAL"])
        # A later format whose run alone wrote a line twice that the search wrote once.
        twice = {**reruns, 1: (b"s\nq\nr\ns\n", b"q\nr\n")}
        self.assertEqual(self.classes(call[:2], alone, web(twice)), ["EQUAL", "POSTS-DIFFER"])

    def test_the_rest_of_the_diagnostics_goes_with_the_first_format_that_the_search_served(self):
        # Format 0 refused, format 1 ended by its run alone, format 2 served: the diagnostics hold format 2's line.
        call = (W("6", False), W("7", False), W("0", False))
        alone = {"6": result(1, b"", stderr=b"s\nerror\n"), "7": result(0, b"b", stderr=b"s\nq\n"),
                 "0": result(0, b"c", stderr=b"s\nr\n")}
        multi = self.web(b"s\nr\n", [b"", b"", b"r\n"], [b"", b"b", b"c"], refused=[b"error\n", None, None],
                         reruns={1: (b"s\nq\n", b"q\n")})
        self.assertEqual(diff.first_served(multi), 2)
        self.assertEqual(self.classes(call, alone, multi), ["BOTH-REFUSE", "EQUAL", "EQUAL"])

    def test_a_line_of_a_receiver_alone_that_equals_one_of_every_formats_run_is_not_a_copy(self):
        # Format 0 wrote the line `s` to its receiver alone, then was refused; format 1 took the diagnostics over: the
        # diagnostics' `s` is every format's, and a run alone of format 0 writes it twice.
        call = (W("11", False), W("6", False))
        alone = {"11": result(1, b"", stderr=b"s\ns\nerror\n"), "6": result(0, b"b", stderr=b"s\nr\n")}

        def web(copied):
            return self.web(b"s\nr\n", [b"s\n", b"r\n"], [b"", b"b"], refused=[b"error\n", None], copied=copied)

        self.assertEqual(diff.shared_lines(call, web([b"", b"r\n"])), {b"s\n": 1})
        self.assertEqual(self.classes(call, alone, web([b"", b"r\n"])), ["BOTH-REFUSE", "EQUAL"])
        self.assertEqual(diff.shared_lines(call, web([b"s\n", b"r\n"])), {})


class AdapterRuleTests(unittest.TestCase):
    """`multi_format_diff.added` and `format_posts` follow LOSAT Web's `Diagnostics` and `search_all`
    (web/adapter/src/run.rs): the gate's copy of the adapter's rule is pinned to the adapter's code, so a change there
    fails here until the copy follows it (the gate's rows would else be false or hide real ones without an error)."""

    ADAPTER = Path(__file__).resolve().parents[2] / "web" / "adapter" / "src" / "run.rs"
    # The code lines (stripped, without comments) of `Diagnostics::after`, `hold`, `warnings`, `shared`, `alone`,
    # `unwritten` and `added`.
    AFTER = ["fn after(first: &'t [u8]) -> Self {", "let mut texts = Diagnostics {",
             "lines: LineCounts::new(),", "errors: Vec::new(),", "};", "texts.hold(first);", "texts",
             "}"]
    HOLD = ["fn hold(&mut self, text: &'t [u8]) {", "for line in text.split_inclusive(|&byte| byte == b'\\n') {",
            "*self.lines.entry(line).or_default() += 1;", "}", "}"]
    WARNINGS = ["fn warnings(&mut self, text: &'t [u8], sink: &mut CallerSink<'_>) {",
                "for line in self.added(&LineCounts::new(), [text, &[]]) {", "sink.add(line);", "}", "}"]
    SHARED = ["fn shared<'c>(", "warnings: &'t [u8],", "handler: &'c [u8],",
              "copied: impl IntoIterator<Item = &'c [u8]>,", ") -> LineCounts<'t> {",
              "let mut shared = LineCounts::new();",
              "let one_formats = std::iter::once(handler).chain(copied);",
              "for line in common_lines(warnings, one_formats) {", "*shared.entry(line).or_default() += 1;", "}",
              "shared", "}"]
    # The library's `common_lines`, which `shared` counts (the driver's `shared_lines` subtracts the same lines).
    LIBRARY = Path(__file__).resolve().parents[1] / "src" / "api" / "local_blast.rs"
    COMMON_LINES = ["pub fn common_lines<'w, 'c>(", "written: &'w [u8],", "copies: impl IntoIterator<Item = &'c [u8]>,",
                    ") -> Vec<&'w [u8]> {",
                    "let mut own: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();",
                    "for line in (copies.into_iter()).flat_map(|copy| copy.split_inclusive(|&byte| byte == b'\\n')) {",
                    "*own.entry(line).or_default() += 1;", "}",
                    "(written.split_inclusive(|&byte| byte == b'\\n'))",
                    ".filter(|line| match own.get_mut(line).filter(|count| **count > 0) {", "Some(count) => {",
                    "*count -= 1;", "false", "}", "None => true,", "})", ".collect()", "}"]
    ALONE = ["fn alone(", "&mut self,", "shared: &LineCounts<'t>,", "handler: &[u8],", "alone: &'t AlonePosts,",
             "sink: &mut CallerSink<'_>,", ") {", "let unwritten = Self::unwritten(shared, handler, alone);",
             "self.format(&unwritten, [&alone.whole, &[]], sink);", "}"]
    UNWRITTEN = ["fn unwritten(shared: &LineCounts<'t>, handler: &[u8], alone: &AlonePosts) -> LineCounts<'t> {",
                 "let own = Diagnostics::shared(&alone.whole, handler, [alone.own.as_slice()]);", "shared",
                 ".iter()", ".map(|(&line, &count)| {", "(", "line,",
                 "count.saturating_sub(own.get(line).copied().unwrap_or(0)),", ")", "})", ".collect()", "}"]
    ADDED = ["fn added(&mut self, shared: &LineCounts<'t>, texts: [&'t [u8]; 2]) -> Vec<&'t [u8]> {",
             "let mut copies = LineCounts::new();", "let mut added = Vec::new();", "let lines = texts", ".into_iter()",
             ".flat_map(|text| text.split_inclusive(|&byte| byte == b'\\n'));", "for line in lines {",
             "let copy = copies", ".entry(line)", ".or_insert_with(|| shared.get(line).copied().unwrap_or(0));",
             "*copy += 1;", "if *copy > self.lines.get(line).copied().unwrap_or(0) {", "added.push(line);", "}", "}",
             "for (line, copies) in copies {", "let held = self.lines.entry(line).or_default();",
             "*held = (*held).max(copies);", "}", "added", "}"]
    # The lines of `search_all` that `format_posts`, `compared_posts` and `failed_posts` follow, in their order: the
    # handler's warnings of each format; only the own search's error (or a fault) ends the run; a failed run's stream 3
    # (the own search's warnings); the held text; the other search's warnings; a failed search's handler warnings after
    # its first format and its error; then the lines of every format's run, and format by format the handler's warnings
    # after the first with the receiver, and the refusal.
    SEARCH_ALL = [".map(|format| handler_warnings(program, &command, format.number))",
                  "let ends = matches!(&result, Err(failed) if position == own || failed.fault);",
                  "if position == own && !streamed {", "let _ = diagnostics.write_all(&warnings);",
                  "let mut texts = Diagnostics::after(&outcomes[own].1);", "if position != own {",
                  "texts.warnings(warnings, diagnostics);", "Err(failed) => {",
                  "for handler in &handlers[position][1..] {", "texts.warnings(handler, diagnostics);",
                  "let place = texts.error(failed, diagnostics);",
                  "let copied = done.later.iter().flat_map(LaterPosts::copies);",
                  "let shared = Diagnostics::shared(warnings, &handlers[position][0], copied);",
                  "let handler = match index {", "0 => &[][..],", "_ => &handlers[position][index],",
                  "match &posts.alone {", "texts.alone(&shared, &handlers[position][index], alone, diagnostics);",
                  "texts.warnings(handler, diagnostics);",
                  "None => texts.format(&shared, [handler, &posts.own], diagnostics),",
                  "let place = texts.error(refused, diagnostics);"]

    @staticmethod
    def code_of(text: str, head: str) -> list[str]:
        """The code lines of the Rust function whose line starts with `head` (stripped, without `//` comments and
        empty lines), to its closing brace."""
        lines: list[str] = []
        depth, opened = 0, False
        for line in text[text.index(head):].splitlines():
            code = line.split("//")[0].strip()
            if not code:
                continue
            lines.append(code)
            depth += code.count("{") - code.count("}")
            opened |= "{" in code
            if opened and depth == 0:
                break
        return lines

    def test_the_rule_is_the_adapters(self):
        text = self.ADAPTER.read_text()
        for head, pinned in (("    fn after(", self.AFTER), ("    fn hold(", self.HOLD),
                             ("    fn warnings(", self.WARNINGS), ("    fn shared<", self.SHARED),
                             ("    fn alone(", self.ALONE), ("    fn unwritten(", self.UNWRITTEN),
                             ("    fn added(", self.ADDED)):
            self.assertEqual(self.code_of(text, head), pinned,
                             f"{head.strip()} of {self.ADAPTER} changed: make multi_format_diff.added "
                             "follow it, then this pin")
        self.assertEqual(self.code_of(self.LIBRARY.read_text(), "pub fn common_lines<"), self.COMMON_LINES,
                         f"common_lines of {self.LIBRARY} changed: make multi_format_diff.shared_lines follow it, "
                         "then this pin")
        body = iter(self.code_of(text, "fn search_all("))
        for line in self.SEARCH_ALL:
            self.assertIn(line, body, f"search_all of {self.ADAPTER} changed: make multi_format_diff.format_posts, "
                          "compared_posts and failed_posts follow it, then this pin")


class NotRunTests(unittest.TestCase):
    """A `cwd=` row is not run: the library reads no run directory, and the driver runs every call in LOSAT/."""

    ROW = {"row_id": "db.x76.bp.cwd.f0", "program": "blastp", "kind": "ncbi", "db": "tests/db_search/of1/qid",
           "query": "tests/db_search/of1/qid_q1.fa", "extra_args": "cwd=tests/db_search/of1 -evalue 1", "outfmt": "0",
           "files": ""}

    def test_a_cwd_row_is_not_run_and_counted(self):
        self.assertEqual(diff.not_run(self.ROW), diff.NOT_RUN_PROCESS)
        with mock.patch.object(diff.fixtures, "read_manifest", return_value=({}, [self.ROW])):
            cases, skipped = diff.manifest_cases({}, set(diff.PROGRAMS))
        self.assertEqual(cases, [])
        self.assertEqual(skipped, {f"blastp ({diff.NOT_RUN_PROCESS})": 1})
        self.assertIn(f"blastp ({diff.NOT_RUN_PROCESS}): 1", diff.summary([], skipped, 0))

    def test_a_program_that_the_mode_leaves_out_is_counted(self):
        # LOSAT Web's modes search with every program of the library but deltablast, rpsblast and
        # rpstblastn: their rows are counted. A program that `--programs` leaves out is not.
        rows = [{**self.ROW, "row_id": f"db.x76.{program}.f0", "program": program, "extra_args": "", "covers": ""}
                for program in ("rpsblast", "rpstblastn", "deltablast", "blastp", "blastx")]
        with mock.patch.object(diff.fixtures, "read_manifest", return_value=({}, rows)):
            cases, skipped = diff.manifest_cases({}, {"blastp"}, known=diff.WEB_PROGRAMS)
            _, library = diff.manifest_cases({}, {"blastp"})
        self.assertEqual([case.program for case in cases], ["blastp"])
        self.assertEqual(skipped, {f"{program} ({diff.NOT_RUN_WEB['program']})": 1
                                   for program in ("deltablast", "rpsblast", "rpstblastn")})
        self.assertEqual(library, {})
        self.assertIn("rpsblast (LOSAT Web does not search with the program): 1", diff.summary([], skipped, 0))

    def test_the_rps_cells_mix_the_two_identity_counts(self):
        for program in ("rpsblast", "rpstblastn"):
            cases, _ = diff.manifest_cases({}, {program}, None)
            self.assertTrue(cases)
            for case in cases:
                missing = [one for one in diff.RPS_COUNT_LISTS if one not in case.lists]
                self.assertEqual(missing, [], case.stem)

    def test_the_library_searches_with_every_program_of_the_manifest(self):
        self.assertEqual(set(diff.PROGRAMS), set(diff.fixtures.PROGRAMS))

    def test_the_deltablast_cells_mix_the_archive_with_the_organism_report(self):
        cases, _ = diff.manifest_cases({}, {"deltablast"}, None)
        self.assertTrue(any("-show_domain_hits" in case.argv for case in cases))
        for case in cases:
            missing = [one for one in diff.ARCHIVE_APART_LISTS if one not in case.lists]
            self.assertEqual(missing, [], case.stem)

    def test_the_split_record_cells_run_the_record_set_lists(self):
        # Line DBID hlb 2c, review rv2c3 N1: the db.hlb cells run the lists whose throw answers give two record sets,
        # with a table in a later set. Of each shape of split records (O2 and O3) at least one cell is run without
        # prefetch; the others, and those of PHI-BLAST's reports and -subject records, may search with it.
        cases, _ = diff.manifest_cases({}, set(diff.PROGRAMS))
        hlb = [case for case in cases if case.stem.startswith("db.hlb.")]
        split = {"blastp": ("multidb/xpP", "multidb/s95pP"), "psiblast": ("multidb/xpP", "multidb/s95pP"),
                 "tblastn": ("multidb/xnN", "multidb/s140nN")}
        self.assertEqual({case.program for case in hlb}, set(split))
        for program, shapes in split.items():
            for shape in shapes:
                self.assertTrue(any(case.program == program and shape in " ".join(case.argv)
                                    and case.env.get("PRE_FETCH_SEQS_LIMIT") == "1" for case in hlb), (program, shape))
        for case in hlb:
            for one in (*diff.RECORD_SET_LISTS, *diff.NO_PREFETCH_FIRST_LISTS):
                self.assertIn(one, case.lists, case.stem)
        self.assertTrue(all(one not in case.lists for case in cases if not case.stem.startswith("db.hlb.")
                            for one in diff.RECORD_SET_LISTS[2:]))

    def test_the_split_record_cells_of_the_programs_without_hlb_rows(self):
        # Line DBID hlb-mix5-scope: blastn, tblastx and blastx have no cell of the family hlb, so a scope case gives
        # them the split records: outfmt 8 and 11 first with the prefetch, outfmt 5 beside a table without it.
        with tempfile.TemporaryDirectory() as work:
            cases = {case.stem: case for case in diff.scope_cases({}, Path(work), set(diff.PROGRAMS))}
            one = diff.scope_cases({}, Path(work), {"blastx"})
            query = Path(cases["scope.split.blastx.q21.onebatch"].argv[3]).read_text()
        stems = {f"scope.split.{program}.{order}.{name}" for program in ("blastn", "tblastx", "blastx")
                 for order in ("q12", "q21") for name in ("onebatch", "batches", "noprefetch")}
        self.assertEqual({stem for stem in cases if stem.startswith("scope.split.")}, stems)
        self.assertEqual({case.program for case in one}, {"blastx"})
        self.assertEqual([line for line in query.splitlines() if line.startswith(">")], [">nq2", ">nq1"])
        for stem in stems:
            case, name = cases[stem], stem.rsplit(".", 1)[1]
            self.assertEqual(case.env.get("PRE_FETCH_SEQS_LIMIT"), "1" if name == "noprefetch" else None, stem)
            self.assertEqual(case.env.get("BATCH_SIZE"), None if name == "onebatch" else "1", stem)
            for lists, there in ((diff.NO_PREFETCH_FIRST_LISTS, name != "noprefetch"),
                                 (diff.RUN_SCOPE_LISTS, name != "onebatch")):
                self.assertEqual([formats in case.lists for formats in lists], [there] * len(lists), stem)
            for database in case.argv[1].split():
                self.assertTrue(list((diff.ENGINE / database).parent.glob(Path(database).name + ".[np]in")), database)

    def test_no_cwd_row_of_the_manifest_is_run(self):
        rows = [row for row in diff.fixtures.read_manifest()[1]
                if any(diff.fixtures.is_cwd_token(token) for token in diff.fixtures.extra_tokens(row))]
        self.assertTrue(rows)
        for row in rows:
            self.assertEqual(diff.not_run(row), diff.NOT_RUN_PROCESS, row["row_id"])


class FileFormatTests(unittest.TestCase):
    """outfmt 13 and 14 compare as LOSAT Web writes them: the master and side files, under any name."""

    def test_the_master_and_side_files_named_by_out(self):
        with tempfile.TemporaryDirectory() as work:
            alone, call = Path(work) / "a", Path(work) / "c"
            for folder, master in ((alone, alone / diff.OUT_NAME), (call, call / f"{diff.OUT_NAME}.1")):
                folder.mkdir()
                master.write_bytes(f'<xi:include href="{diff.OUT_NAME}_1.xml"/>'.encode())
                (folder / f"{diff.OUT_NAME}_1.xml").write_bytes(b"<report/>")
            stream = diff.files_stream(alone / diff.OUT_NAME, alone / diff.OUT_NAME)
            self.assertEqual(stream, diff.files_stream(call / f"{diff.OUT_NAME}.1", call / diff.OUT_NAME))
            self.assertIn(b"_1.xml\0<report/>", stream)
            (call / f"{diff.OUT_NAME}_2.xml").write_bytes(b"<more/>")
            self.assertNotEqual(stream, diff.files_stream(call / f"{diff.OUT_NAME}.1", call / diff.OUT_NAME))

    def test_families(self):
        self.assertIsNone(diff.families_of("all"))
        self.assertEqual(diff.families_of("x7"), diff.FAMILIES)
        self.assertEqual(diff.families_of("tchar,id"), ("tchar", "id"))

    def test_the_families_without_the_option(self):
        # The driver's own lists and LOSAT Web's calls take the item's families, as before the matrix; the completion
        # matrix every family (the gate's recipe).
        self.assertEqual(diff.families_for(None, False), diff.FAMILIES)
        self.assertIsNone(diff.families_for(None, True))
        self.assertIsNone(diff.families_for("all", False))
        self.assertEqual(diff.families_for("x7", True), diff.FAMILIES)
        self.assertEqual(diff.families_for("tchar", True), ("tchar",))
        with tempfile.TemporaryDirectory() as work:
            out = Path(work) / "argvs.tsv"
            argv = ["multi_format_diff.py", "--dump-web-argvs", str(out), "--limit", "3"]
            with mock.patch.object(sys, "argv", argv), mock.patch.dict(os.environ, {"TMPDIR": work}):
                self.assertEqual(diff.main(), 0)
            stems = {line.split(diff.WEB_KEY)[0] for line in out.read_text().splitlines()}
        self.assertTrue(stems)
        self.assertTrue(all(diff.fixtures.row_family(stem) in diff.FAMILIES for stem in stems), stems)


class MatrixTests(unittest.TestCase):
    """The completion matrix (multi_format_matrix.py): its axes, skips and rows."""

    def test_formats_of_the_sources(self):
        owns = matrix.web_owns("blastp")
        self.assertEqual(len(owns), 18 + 8)
        self.assertNotIn("17", owns)
        self.assertIn("17", matrix.web_owns("blastn"))
        self.assertIn("6 qseqid sseqid stitle salltitles", owns)
        formats = matrix.lib_formats("blastp")
        self.assertNotIn("13", formats)
        self.assertIn(matrix.TABLE_NO_ID, formats)
        full = matrix.lib_lists("blastp", "full")
        self.assertIn(("0", "8"), full)
        self.assertIn(("8", "0"), full)
        self.assertNotIn(("0", "17"), full)
        self.assertEqual(len([one for one in full if len(one) == 2]), 18 * 17)  # [5,6] and [0,5] are pairs too
        self.assertIn(("8", matrix.TABLE_NO_ID, "0"), matrix.lib_lists("blastp", "core"))
        self.assertEqual(matrix.lib_lists("blastp", "none"), [])

    def test_records(self):
        records = matrix.fasta_records(b">a one\nAC\nGT\n>b\nTT\n")
        self.assertEqual(records, [(b"a one", b"ACGT"), (b"b", b"TT")])
        self.assertEqual(matrix.fasta_records(matrix.fasta_bytes(records)), records)
        self.assertEqual(matrix.translated(b"ATGTAAGGG"), b"MXG")
        self.assertEqual(matrix.translated(matrix.back_translated(b"MKW")), b"MKW")
        self.assertEqual(matrix.with_value(["-query", "q", "-x"], "-query", "r"), ["-query", "r", "-x"])
        self.assertEqual(matrix.without(["-db", "d", "-query", "q"], "-db"), ["-query", "q"])
        self.assertEqual(matrix.toggled(["-a"], "-parse_deflines"), ["-a", "-parse_deflines"])

    def places(self, letters):
        with tempfile.TemporaryDirectory() as work:
            query = Path(work) / "q.fa"
            query.write_bytes(letters)
            tools = matrix.Tools(Path("none"), Path(work) / "data", {})
            made = matrix.Matrix()
            case = diff.Case("db.x7.c", "blastp", ["-db", "d", "-query", str(query)], {"A": "1"}, [])
            matrix.add_places(made, tools, case, {"A": "1"}, ["6"])
            files = {variant.place: matrix.fasta_records(Path(matrix.option(variant.argv, "-query")).read_bytes())
                     for variant in made.variants}
        return made, files

    def test_places_of_one_query(self):
        made, files = self.places(b">q1\nMKV\n")
        self.assertEqual([variant.place for variant in made.variants], ["base", "pre", "post", "pre.b1", "post.b1"])
        self.assertEqual([variant.lib for variant in made.variants], ["full"] + ["core"] * 4)
        self.assertEqual(files["pre"], [(matrix.COPY_DEFLINE, b"MKV"), (b"q1", b"MKV")])
        self.assertEqual(made.variants[3].env, {"BATCH_SIZE": "1"})
        self.assertEqual(made.skipped, {"b1: the cell has one query": 1, "rev: the cell has one query": 1,
                                        "rev.b1: the cell has one query": 1})

    def test_places_of_two_queries(self):
        made, files = self.places(b">q1\nMKV\n>q2\nWWW\n")
        self.assertEqual([variant.place for variant in made.variants], ["base", "b1", "rev", "rev.b1"])
        self.assertEqual(files["rev"], [(b"q2", b"WWW"), (b"q1", b"MKV")])

    def test_one_argv_runs_once_with_the_most_library_calls(self):
        made = matrix.Matrix()
        made.add(matrix.Variant("a@base@fix", "a", "base", "fix", "blastp", ["x"], {}, "core", ["6"]))
        made.add(matrix.Variant("b@base@fix", "b", "base", "fix", "blastp", ["x"], {}, "full", ["0"]))
        self.assertEqual(len(made.variants), 1)
        self.assertEqual((made.variants[0].lib, made.variants[0].owns), ("full", ["6", "0"]))
        self.assertEqual(sum(made.skipped.values()), 1)

    def test_rows_carry_src_and_where_bytes_differ(self):
        row = ["s", "[0,6]", "6", "BYTES-DIFFER", "blastp", "0", "0", "3", "3", "-", ""]
        done = matrix.finished(row, "lib", result(0, b"abc"), b"abd", None)
        self.assertEqual(done[11:], ["lib", "", "at 2: b'abc' | b'abd'"])
        self.assertEqual(len(done), len(matrix.COLUMNS))
        row = ["s", "[5,0]", "5", "ERROR-TEXT", "blastp", "1", "1", "0", "0", "n", "w"]
        done = matrix.finished(row, "lib", result(1, b"", stderr=b"warning\nerror of 5\n"), b"", b"w\nerror of 0\n")
        self.assertEqual(done[11:], ["lib", "warning", "call: error of 0 | alone: error of 5"])

    def test_ordinary_records(self):
        for program in matrix.SIDES:
            records = matrix.ordinary_records(program)
            self.assertEqual(len(records["subjects"]), 2 * matrix.ORDINARY_GENES)
            self.assertIn(b"\x01", records["subjects-ctrla"][0][0])
            self.assertIn(b"\x01", records["queries-ctrla"][0][0])
            batch, _ = matrix.ORDINARY_BATCH[program]
            self.assertGreater(sum(len(letters) for _, letters in records["multi"]), batch)
            self.assertEqual(records["multi"][0], records["queries"][0])
            self.assertEqual(records["multi-dupq"][-1][0].split()[0], records["multi"][0][0].split()[0])
            self.assertIn(b"\xe9", records["subjects-latin1"][0][0])

    def test_the_pssm_inputs_outlive_the_prepare(self):
        # Line RG-XT U7SELF (2026-12-23): --matrix-prepare inflated the pssm-gz PSSMs into a temporary directory that
        # its process removed at exit, so --matrix ran the 807 -in_pssm variants of the self-test gate without their
        # files (every run "File is not accessible", every row BOTH-REFUSE). The prepare keeps them in the data, and
        # the run stops where an input file that the prepare named is gone.
        with tempfile.TemporaryDirectory() as work:
            data = Path(work).resolve() / "data"
            done = subprocess.run([sys.executable, "-I", diff.__file__, "--matrix-prepare", str(data),
                                   "--library-example", str(Path(work) / "none"), "--families", "xml",
                                   "--programs", "tblastn", "--only", "db.xml.tbn.ts1", "--axes", "none"],
                                  capture_output=True, cwd=diff.ENGINE, env={**os.environ, "TMPDIR": work},
                                  timeout=600)
            self.assertEqual(done.returncode, 0, done.stderr[-2000:])
            variants = matrix.read_variants(data)
            pssms = [matrix.option(variant.argv, "-in_pssm") for variant in variants]
            self.assertTrue(pssms)
            for path in pssms:
                self.assertTrue(path and Path(path).is_file(), path)
                self.assertEqual(Path(path).parent, data / "pssm")
            self.assertEqual(matrix.missing_inputs(variants), [])
            Path(pssms[0]).unlink()
            self.assertEqual(matrix.missing_inputs(variants), [pssms[0]])
            with self.assertRaises(SystemExit):
                matrix.run(Path("none"), data, Path(work) / "calls.jsonl", None, None, None, 1, {}, Path(work))
            # The manifest's own inputs are relative to LOSAT/, and some are missing on purpose: not the run's to stop.
            missing = matrix.Variant("m@base@fix", "m", "base", "fix", "tblastn",
                                     ["-db", "d", "-in_pssm", "tests/fixtures/pssm/ps7_missing.asn"], {})
            self.assertEqual(matrix.missing_inputs([missing]), [])

    def test_a_pssm_of_an_earlier_prepare_in_the_kept_directory_is_written_again(self):
        # Review RV_U7 R6-N1 (2026-12-23): in the kept directory a second prepare into the same data found a PSSM of
        # the same name and kept it, so its variants searched an earlier fixture's bytes, not the manifest row's.
        xinclude = matrix.fixtures.xinclude
        saved = list(xinclude._PSSM_INPUTS)
        try:
            with tempfile.TemporaryDirectory() as work:
                kept = Path(work) / "pssm"
                xinclude.keep_pssm_inputs(kept)
                source = "tests/fixtures/pssm/d3a_c09_ctrl.asn.gz"
                target = kept / "d3a_c09_ctrl.asn"
                target.write_bytes(b"an earlier prepare's PSSM")
                self.assertEqual(xinclude.query_argv("pssm-gz:" + source, diff.ENGINE), ["-in_pssm", str(target)])
                self.assertEqual(target.read_bytes(), gzip.decompress((diff.ENGINE / source).read_bytes()))
        finally:
            xinclude._PSSM_INPUTS[:] = saved

    def test_a_database_or_taxonomy_directory_of_the_data_that_is_gone_stops_the_run(self):
        # Review RV_U7 R6-N2 (2026-12-23): the prepare also names by their absolute paths the databases that it makes
        # (DIR/db/<name>/db, a -db list may name several) and the BLASTDB directories (DIR/tax_*). One that is gone
        # gives each variant on it BOTH-REFUSE although nothing was searched.
        with tempfile.TemporaryDirectory() as work:
            root = Path(work).resolve()
            (root / "db").mkdir()
            (root / "tax").mkdir()
            for name in ("a.pin", "b.pin"):
                (root / "db" / name).write_bytes(b"")
            a, b, tax = str(root / "db" / "a"), str(root / "db" / "b"), str(root / "tax")

            def variant(argv: list[str], env: dict[str, str]) -> matrix.Variant:
                return matrix.Variant("v@base@fix", "v", "base", "fix", "blastp", argv, env)

            variants = [variant(["-db", f"{a} {b}", "-query", "tests/q.fa"], {"BLASTDB": tax}),
                        # the manifest's own inputs, relative and missing on purpose, are not the run's to stop
                        variant(["-db", "tests/db_search/gone"], {"BLASTDB": "tests/seqdb/taxdb/gone"}),
                        # nor are the absolute paths of other options: the manifest's, or outputs
                        variant(["-db", a, "-gilist", str(root / "none.txt"), "-out_pssm", str(root / "o.pssm")], {})]
            self.assertEqual(matrix.missing_inputs(variants), [])
            (root / "db" / "b.pin").unlink()
            (root / "tax").rmdir()
            self.assertEqual(matrix.missing_inputs(variants), [b, tax])


if __name__ == "__main__":
    unittest.main()
