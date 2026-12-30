#!/usr/bin/env python3
"""Tests for `scripts/line_ids.py`, which lists the line and stage IDs that the repository cites.

No NCBI counterpart: maintainer bookkeeping.
"""

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "line_ids.py"
SPEC = importlib.util.spec_from_file_location("line_ids", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
line_ids = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = line_ids
SPEC.loader.exec_module(line_ids)


class LineMentionTest(unittest.TestCase):
    def test_line_and_stage(self) -> None:
        self.assertEqual(line_ids.ids_in("(line WQA, D10, 2026-11-19)"), {"WQA D10"})
        self.assertEqual(line_ids.ids_in("line DBID item N1b"), {"DBID N1b"})
        self.assertEqual(line_ids.ids_in("plan v4 line W"), {"v4-W"})

    def test_possessive_names_the_stage(self) -> None:
        # Before the possessive was read, each of these gave the line alone ("WQA", "CLI").
        self.assertEqual(line_ids.ids_in("(line WQA's D10, 2026-11-19)"), {"WQA D10"})
        self.assertEqual(line_ids.ids_in("Line WQA's D33 R2 (H2):"), {"WQA D33"})
        self.assertEqual(line_ids.ids_in("line CLI's C2: CORPUS B03"), {"CLI C2"})
        self.assertEqual(line_ids.ids_in("line PS's PS12c"), {"PS12c"})  # as "line PS, PS12c"

    def test_possessive_with_one_word_before_the_stage(self) -> None:
        self.assertEqual(line_ids.ids_in("(line WQA's sweep, D7, 2026-11-20)"), {"WQA D7"})
        self.assertEqual(line_ids.ids_in("line WQA's sweep D3)"), {"WQA D3"})
        self.assertEqual(line_ids.ids_in("line NP's item O4b."), {"NP O4b"})

    def test_possessive_probe_or_question_is_not_a_stage(self) -> None:
        # A probe or a question of a line has no row (no state); before the word was narrowed to
        # "item" and "sweep", these gave "BDC J120", "BDC M784" and "NP Q5".
        self.assertEqual(line_ids.ids_in("(line BDC's probe J120, and K13 on"), {"BDC"})
        self.assertEqual(line_ids.ids_in("(line BDC's probe M784: `120-161` is"), {"BDC"})
        self.assertEqual(line_ids.ids_in("whose Q7 is line NP's question Q5 of"), {"NP"})

    def test_possessive_without_a_stage_is_the_line(self) -> None:
        self.assertEqual(line_ids.ids_in("line DBID's lookup that throws"), {"DBID"})
        self.assertEqual(line_ids.ids_in("line WQA's sweep 2, S2-2,"), {"WQA"})  # a numbered sweep is no stage
        self.assertEqual(line_ids.ids_in("line WQA's random walk, D3"), {"WQA"})  # two words: prose
        self.assertEqual(line_ids.ids_in("line NCBI's filtered header read"), set())  # not a line


class FilesTest(unittest.TestCase):
    def test_its_example_lines_are_not_citations(self) -> None:
        # files() leaves this file out, as it leaves out the script itself: its example lines would
        # count as citing lines in `list --all`. The other files of both folders stay in.
        self.assertEqual(line_ids.TESTS, Path(__file__).resolve())
        listed = set(line_ids.files(True))
        self.assertEqual({line_ids.TESTS, line_ids.SELF} & listed, set())
        folders = {path.parent for path in listed}
        self.assertIn(line_ids.TESTS.parent, folders)
        self.assertIn(line_ids.SELF.parent, folders)


if __name__ == "__main__":
    unittest.main()
