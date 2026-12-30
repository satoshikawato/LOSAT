#!/usr/bin/env python3
"""Tests for the decision fragment check (`check_decision_fragments.py`).

No NCBI counterpart: the checker reads LOSAT's own decision records.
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


CHECKER_PATH = Path(__file__).with_name("check_decision_fragments.py")
SPEC = importlib.util.spec_from_file_location("decision_fragments", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
fragments = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = fragments
SPEC.loader.exec_module(fragments)


# A record in the form of PD-LOSAT-NCBI-DEFECTS: a version list with an exception introduced, the
# exception's section, and a list of rule 3.
PD = """# Product Decision: example

New entries go into `PD-EXAMPLE.d/<pull request number>.md`.

- Decision ID: `PD-EXAMPLE`
- Version: 1.2
- Date: 2026-10-02 (1.0); 1.1 the same day (approved exception 1, the first one);
  1.2 2026-10-03 (exception 1 also for blastx)
- Status: Accepted

## Approved exception 1 (version 1.1)

exception 1, the body may repeat this form.

## Kept as NCBI writes it (rule 3)

- BLASTN: the first item
  (version 1.0)
- BLASTP: the second item
"""

# A record in the form of PD-LOSAT-CLI-NONSEARCH-DIFFERENCES and PD-LOSAT-DATABASE-SEARCH: its
# exceptions are a numbered list, and a body table lists what it rejects.
PD_NUMBERED = """# Product Decision: numbered

- Decision ID: `PD-NUMBERED`
- Version: 1.1
- Date: 2026-10-02 (1.0, approved exception 1, the first one); 1.1 2026-10-03 (approved
  exception 2, the second one)
- Status: Accepted

## Approved exceptions

1. **The first one** (version 1.0). What NCBI does, what LOSAT does.
   It goes on over a second line.
2. **The second one** (version 1.1). What NCBI does.

## Rejected inputs

| Rejected | Why |
| --- | --- |
| A header form | a reason |
"""

TABLE = """# Registry

| ID | Meaning |
| --- | --- |
| `A` | the first |
| `B` | the second |
"""

FRAGMENT = """- Date: 2026-12-06
- Entry: approved exception #{n}, a third one (the Owner, 2026-12-06); exception 1: its reader;
  exception #{n}-2, a fourth one
- Date: 2026-12-07
- Entry: exception #{n} also for tblastn

## Approved exception #{n} (a third one)

exception 7, the body is not read.
"""

TABLE_FRAGMENT = """| ID | Meaning |
| --- | --- |
| `C` | the third |
"""


def git(root: Path, *args: str) -> str:
    done = subprocess.run(["git", "-C", str(root), "-c", "user.name=t", "-c", "user.email=t@t",
                           "-c", "commit.gpgsign=false", *args],
                          capture_output=True, text=True, check=True)
    return done.stdout.strip()


def run(root: Path, *args: str) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = fragments.main(["--root", str(root), *args])
    return code, out.getvalue()


class Tree:
    """A repository root with the record directories."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.write("docs/product_decisions/PD-EXAMPLE.md", PD)
        for name in fragments.TABLE_RECORDS:
            self.write(f"docs/decisions/{name}.md", TABLE)

    def write(self, rel: str, text: str) -> Path:
        path = self.root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    def edit(self, rel: str, old: str, new: str) -> None:
        path = self.root / rel
        text = path.read_text(encoding="utf-8")
        assert old in text, old
        path.write_text(text.replace(old, new), encoding="utf-8")

    def commit(self) -> str:
        if not (self.root / ".git").exists():
            git(self.root, "init", "-q")
        git(self.root, "add", "-A")
        git(self.root, "commit", "-qm", "base", "--allow-empty")
        return git(self.root, "rev-parse", "HEAD")


class FragmentTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tree = Tree(Path(self.tmp.name))

    def check(self, *args: str) -> tuple[int, str]:
        return run(self.tree.root, *args)

    # a: names

    def test_well_named_fragments_pass(self) -> None:
        self.tree.write("docs/product_decisions/PD-EXAMPLE.d/1960.md", FRAGMENT.format(n=1960))
        self.tree.write("docs/decisions/OWNER_DECISIONS.d/1960.md", TABLE_FRAGMENT)
        self.tree.write("docs/decisions/LINE_IDS.d/1961.md", TABLE_FRAGMENT)
        self.tree.write("docs/decisions/SWITCH_APPROVALS.d/7.md", TABLE_FRAGMENT)
        code, text = self.check()
        self.assertEqual(code, 0, text)

    def test_a_fragment_not_named_by_a_number_fails(self) -> None:
        for name in ("foo.md", "0.md", "01.md", "1960.txt", "1960"):
            with self.subTest(name=name):
                path = self.tree.write(f"docs/decisions/LINE_IDS.d/{name}", TABLE_FRAGMENT)
                code, text = self.check()
                self.assertEqual(code, 1, text)
                self.assertIn(f"file=docs/decisions/LINE_IDS.d/{name}::", text)
                self.assertIn("only files named `<pull request number>.md`", text)
                path.unlink()

    def test_a_directory_in_a_fragment_directory_fails(self) -> None:
        self.tree.write("docs/decisions/OWNER_DECISIONS.d/1960/row.md", TABLE_FRAGMENT)
        code, text = self.check()
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/decisions/OWNER_DECISIONS.d/1960::", text)

    def test_a_fragment_directory_without_its_record_fails(self) -> None:
        cases = ("docs/product_decisions/PD-NONE.d", "docs/decisions/NOTES.d",
                 "docs/product_decisions/OWNER_DECISIONS.d")
        for directory in cases:
            with self.subTest(directory=directory):
                path = self.tree.write(f"{directory}/1960.md", TABLE_FRAGMENT)
                code, text = self.check()
                self.assertEqual(code, 1, text)
                self.assertIn(f"file={directory}::no decision record", text)
                path.unlink()
                path.parent.rmdir()
        # NOTES.md next to NOTES.d is not a record either.
        self.tree.write("docs/decisions/NOTES.md", TABLE)
        self.tree.write("docs/decisions/NOTES.d/1960.md", TABLE_FRAGMENT)
        code, text = self.check()
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/decisions/NOTES.d::no decision record", text)

    # c: Product Decision fragments

    def test_a_pd_fragment_starts_with_its_date_and_entry(self) -> None:
        bad = {
            "## Approved exception #1960 (a third one)\n": 1,
            "\n\n- Entry: approved exception #1960, a third one\n": 3,
            "- Date: 2026-12-06\n\n- Entry: a third one\n": 1,
            "- Date: 2026-12-06\n- Entry: a third one\n- Date: 2026-12-07\n": 3,
            "- Date: 6 December 2026\n- Entry: a third one\n": 1,
            "- Date: 2026-12-06\n- Entry:\n": 2,
            "- Date: 2026-12-06\n- Entry: a third one\n## Approved exception #1960\n": 3,
            "- Date: 2026-12-06\n  (the Owner)\n- Entry: a third one\n": 2,
            "- Date: 2026-12-06\n- Entry: one\n- Entry: two\n": 3,
            "": None,
        }
        for content, line in bad.items():
            with self.subTest(content=content):
                self.tree.write("docs/product_decisions/PD-EXAMPLE.d/1960.md", content)
                code, text = self.check()
                self.assertEqual(code, 1, text)
                where = "file=docs/product_decisions/PD-EXAMPLE.d/1960.md"
                self.assertIn(where + (f",line={line}::" if line else "::"), text)
                self.assertIn("starts with `- Date: YYYY-MM-DD` and `- Entry: <text>` lines", text)
        self.tree.write("docs/product_decisions/PD-EXAMPLE.d/1960.md", "\n" + FRAGMENT.format(n=1960))
        code, text = self.check()
        self.assertEqual(code, 0, text)

    def test_an_exception_takes_the_number_of_its_pull_request(self) -> None:
        self.tree.write("docs/product_decisions/PD-EXAMPLE.d/1961.md", FRAGMENT.format(n=1960))
        code, text = self.check()
        self.assertEqual(code, 1, text)
        self.assertIn("PD-EXAMPLE.d/1961.md,line=2::exception #1960 is introduced", text)
        self.assertIn("PD-EXAMPLE.d/1961.md,line=3::exception #1960 is introduced", text)
        self.assertIn("`exception #1961,`", text)
        # A reference (no comma right after the number) is not an introduction.
        self.assertNotIn("line=5", text)

    def test_an_exception_in_the_main_files_form_fails(self) -> None:
        fragment = FRAGMENT.format(n=1960).replace("approved exception #1960,", "approved exception 2,")
        self.tree.write("docs/product_decisions/PD-EXAMPLE.d/1960.md", fragment)
        code, text = self.check()
        self.assertEqual(code, 1, text)
        self.assertIn("PD-EXAMPLE.d/1960.md,line=2::exception 2 is introduced in the form of the main files", text)
        self.assertEqual(text.count("::error"), 1, text)

    def test_registry_fragments_are_not_read_as_pd_fragments(self) -> None:
        self.tree.write("docs/decisions/OWNER_DECISIONS.d/1960.md", "| exception 3, a row |\n")
        code, text = self.check()
        self.assertEqual(code, 0, text)

    def test_the_parser_is_check_pd_numbers(self) -> None:
        self.assertEqual(Path(fragments.pd_numbers.__file__).name, "check_pd_numbers.py")
        entries, introductions, field, first_line = fragments.date_field_counts(PD)
        self.assertEqual((entries, introductions, len(field), first_line), (2, 1, 2, 7))

    # b: against a base

    def test_a_pull_request_with_its_own_fragments_passes(self) -> None:
        self.tree.write("docs/decisions/LINE_IDS.d/1950.md", TABLE_FRAGMENT)  # another pull request's
        base = self.tree.commit()
        self.tree.write("docs/product_decisions/PD-EXAMPLE.d/1960.md", FRAGMENT.format(n=1960))
        self.tree.write("docs/decisions/OWNER_DECISIONS.d/1960.md", TABLE_FRAGMENT)
        # A later pull request edits an earlier one's fragment, and an entry of a main file.
        self.tree.write("docs/decisions/LINE_IDS.d/1950.md", TABLE_FRAGMENT.replace("third", "3rd"))
        self.tree.edit("docs/decisions/LINE_IDS.md", "| `B` | the second |", "| `B` | the 2nd |")
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", "the first one", "the 1st one")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 0, text)

    def test_a_fragment_named_for_another_pull_request_fails(self) -> None:
        base = self.tree.commit()
        self.tree.write("docs/decisions/SWITCH_APPROVALS.d/1959.md", TABLE_FRAGMENT)
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/decisions/SWITCH_APPROVALS.d/1959.md::this pull request adds the "
                      "fragment 1959.md; its fragments are named 1960.md (docs/decisions/README.md); "
                      "if it is the fragment of a pull request this one is built on, merge that one "
                      "first", text)
        code, text = self.check()  # without a base the name is not compared
        self.assertEqual(code, 0, text)

    def test_a_fragment_that_a_merge_of_main_brings_passes(self) -> None:
        base = self.tree.commit()
        name = "docs/decisions/OWNER_DECISIONS.d/1959.md"
        self.tree.write(name, TABLE)
        main_tip = self.tree.commit()
        code, text = self.check("--base", base, "--pr", "1960", "--main", main_tip)
        self.assertEqual(code, 0, text)
        # Without --main, with other content than on `main`, or not on `main` at all.
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.tree.edit(name, "the first", "the first, changed")
        code, text = self.check("--base", base, "--pr", "1960", "--main", main_tip)
        self.assertEqual(code, 1, text)
        self.assertIn("this pull request adds the fragment 1959.md", text)
        code, text = self.check("--base", base, "--pr", "1960", "--main", base)
        self.assertEqual(code, 1, text)
        code, text = self.check("--base", base, "--pr", "1960", "--main", "0" * 40)
        self.assertEqual(code, 1, text)
        self.assertIn("::error::--main " + "0" * 40 + ": no such commit", text)

    def test_a_new_version_entry_in_a_main_file_fails(self) -> None:
        base = self.tree.commit()
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md",
                       "  1.2 2026-10-03 (exception 1 also for blastx)\n",
                       "  1.2 2026-10-03 (exception 1 also for blastx); 1.3 2026-12-06 (approved\n"
                       "  exception 2, a second one)\n")
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", "- Version: 1.2", "- Version: 1.3")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/product_decisions/PD-EXAMPLE.md,line=8::the version list (`- Date:`) "
                      f"grew from the base {base[:10]}: version entries 2 -> 3, exception introductions "
                      "1 -> 2, lines 2 -> 3; the main file takes no new entry: write it into "
                      "docs/product_decisions/PD-EXAMPLE.d/1960.md (docs/product_decisions/README.md)", text)

    def test_each_measure_of_the_version_list_counts(self) -> None:
        new_entry = ("the main file takes no new entry: write it into "
                     "docs/product_decisions/PD-EXAMPLE.d/1960.md")
        correction = ("a correction of an entry there keeps the field's number of lines, and added text "
                      "goes into docs/product_decisions/PD-EXAMPLE.d/1960.md")
        changes = {
            "an entry": ("(exception 1 also for blastx)", "(exception 1 also for blastx); 1.3 2026-12-06 (x)",
                         "version entries 2 -> 3", new_entry),
            "an exception": ("(exception 1 also for blastx)", "(exception 2, also for blastx)",
                             "exception introductions 1 -> 2", new_entry),
            "a line": ("(exception 1 also for blastx)", "(exception 1 also\n  for blastx)", "lines 2 -> 3",
                       correction),
        }
        for what, (old, new, said, where) in changes.items():
            with self.subTest(what=what):
                base = self.tree.commit()
                self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", old, new)
                code, text = self.check("--base", base, "--pr", "1960")
                self.assertEqual(code, 1, text)
                self.assertIn(f"grew from the base {base[:10]}: {said}; {where} (", text)
                self.assertEqual(text.count("::error"), 1, text)
                self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", new, old)

    def test_a_version_list_finding_names_the_first_line_that_differs(self) -> None:
        base = self.tree.commit()
        # The lines of the file move (the pointer line is gone); the field's own first line stays.
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md",
                       "New entries go into `PD-EXAMPLE.d/<pull request number>.md`.\n\n", "")
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md",
                       "  1.2 2026-10-03 (exception 1 also for blastx)\n",
                       "  1.2 2026-10-03 (exception 1 also for blastx); 1.3 2026-12-06\n  (blastp)\n")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/product_decisions/PD-EXAMPLE.md,line=6::the version list", text)
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", "; 1.3 2026-12-06\n  (blastp)\n", "; 1.3\n")
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", "- Status:",
                       "  2026-12-06 (blastp)\n- Status:")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/product_decisions/PD-EXAMPLE.md,line=6::the version list", text)
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", "; 1.3\n  2026-12-06 (blastp)\n",
                       "\n  1.3 2026-12-06 (blastp)\n")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("file=docs/product_decisions/PD-EXAMPLE.md,line=7::the version list", text)

    def test_a_new_section_or_list_item_in_a_main_file_fails(self) -> None:
        said = ("; the main file takes no new section, top-level list item or table row (a correction "
                "keeps their number): new sections, list items and table rows go into "
                "docs/product_decisions/PD-EXAMPLE.d/1960.md (docs/product_decisions/README.md)")
        changes = {
            "an exception section": (
                "exception 1, the body may repeat this form.\n",
                "exception 1, the body may repeat this form.\n\n## Approved exception 2 (version 1.3)\n\n"
                "what NCBI does\n",
                "line=15::the body grew from the base {base}: headings 2 -> 3"),
            "a fourth-level heading": (
                "exception 1, the body may repeat this form.\n",
                "exception 1, the body may repeat this form.\n\n#### A detail\n",
                "line=15::the body grew from the base {base}: headings 2 -> 3"),
            "a rule 3 item": (
                "- BLASTP: the second item\n",
                "- BLASTP: the second item\n- TBLASTN: a third item\n",
                "line=20::the body grew from the base {base}: top-level list items 2 -> 3"),
            "both, the item first": (
                "- BLASTN: the first item\n",
                "- BLASTN: the first item\n- BLASTX: a new item\n\n### A subsection\n\n",
                "line=18::the body grew from the base {base}: headings 2 -> 3, top-level list items 2 -> 3"),
        }
        for what, (old, new, where) in changes.items():
            with self.subTest(what=what):
                base = self.tree.commit()
                self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", old, new)
                code, text = self.check("--base", base, "--pr", "1960")
                self.assertEqual(code, 1, text)
                shown = where.format(base=base[:10])
                self.assertIn(f"file=docs/product_decisions/PD-EXAMPLE.md,{shown}{said}", text)
                self.assertEqual(text.count("::error"), 1, text)
                self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", new, old)

    def test_an_edit_of_an_existing_section_or_item_passes(self) -> None:
        base = self.tree.commit()
        record = "docs/product_decisions/PD-EXAMPLE.md"
        self.tree.edit(record, "- BLASTN: the first item\n  (version 1.0)\n",
                       "- BLASTN: the first item, corrected\n  (version 1.0; it goes on\n  over more lines)\n"
                       "  - a nested item\n")
        self.tree.edit(record, "## Approved exception 1 (version 1.1)",
                       "## Approved exception 1 (versions 1.1, 1.2)")
        self.tree.edit(record, "exception 1, the body may repeat this form.\n",
                       "exception 1, the body may repeat this form.\nA new paragraph of the section.\n")
        # The header's fields come before the body.
        self.tree.edit(record, "- Status: Accepted\n", "- Status: Accepted\n- Superseded by: none\n")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 0, text)

    def test_a_new_numbered_item_or_body_table_row_in_a_main_file_fails(self) -> None:
        record = "docs/product_decisions/PD-NUMBERED.md"
        self.tree.write(record, PD_NUMBERED)
        said = ("; the main file takes no new section, top-level list item or table row (a correction "
                "keeps their number): new sections, list items and table rows go into "
                "docs/product_decisions/PD-NUMBERED.d/1960.md (docs/product_decisions/README.md)")
        changes = {
            # The new exception's entry is in the fragment, as the README asks; its text is appended
            # to the numbered list of the main file, where the others are.
            "a numbered exception": (
                "2. **The second one** (version 1.1). What NCBI does.\n",
                "2. **The second one** (version 1.1). What NCBI does.\n"
                "3. **A third one** (#1960). What NCBI does.\n",
                "line=14::the body grew from the base {base}: top-level list items 2 -> 3"),
            "a body table row": (
                "| A header form | a reason |\n",
                "| A header form | a reason |\n| Another header form (#1960) | a reason |\n",
                "line=20::the body grew from the base {base}: table rows 1 -> 2"),
        }
        for what, (old, new, where) in changes.items():
            with self.subTest(what=what):
                base = self.tree.commit()
                self.tree.write("docs/product_decisions/PD-NUMBERED.d/1960.md",
                                "- Date: 2026-12-06\n- Entry: approved exception #1960, a third one\n")
                self.tree.edit(record, old, new)
                code, text = self.check("--base", base, "--pr", "1960")
                self.assertEqual(code, 1, text)
                shown = where.format(base=base[:10])
                self.assertIn(f"file={record},{shown}{said}", text)
                self.assertEqual(text.count("::error"), 1, text)
                self.tree.edit(record, new, old)

    def test_an_edit_of_a_numbered_item_or_body_table_row_passes(self) -> None:
        record = "docs/product_decisions/PD-NUMBERED.md"
        self.tree.write(record, PD_NUMBERED)
        base = self.tree.commit()
        self.tree.edit(record, "1. **The first one** (version 1.0). What NCBI does, what LOSAT does.\n"
                       "   It goes on over a second line.\n",
                       "1. **The first one** (version 1.0). What NCBI does, what LOSAT does, corrected.\n"
                       "   It goes on over a second line\n   and a third one.\n"
                       "   - **BLASTX**: a nested item\n")
        self.tree.edit(record, "2. **The second one** (version 1.1). What NCBI does.\n",
                       "2. **The second one** (version 1.1).\n   What NCBI does.\n")
        self.tree.edit(record, "| A header form | a reason |", "| A header form | a better reason |")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 0, text)

    def test_a_second_copy_of_an_item_is_a_new_item(self) -> None:
        base = self.tree.commit()
        self.tree.edit("docs/product_decisions/PD-EXAMPLE.md", "- BLASTP: the second item\n",
                       "- BLASTP: the second item\n- BLASTP: the second item\n")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("PD-EXAMPLE.md,line=20::the body grew", text)

    def test_a_new_table_row_in_a_main_file_fails(self) -> None:
        for name in fragments.TABLE_RECORDS:
            with self.subTest(name=name):
                base = self.tree.commit()
                self.tree.edit(f"docs/decisions/{name}.md", "| --- | --- |\n",
                               "| --- | --- |\n| `C` | the third |\n")
                code, text = self.check("--base", base, "--pr", "1960")
                self.assertEqual(code, 1, text)
                self.assertIn(f"file=docs/decisions/{name}.md,line=5::the table rows grew from the base "
                              f"{base[:10]}: 2 -> 3; the main file takes no new row: write it into "
                              f"docs/decisions/{name}.d/1960.md (docs/decisions/README.md)", text)
                self.tree.edit(f"docs/decisions/{name}.md", "| `C` | the third |\n", "")

    def test_a_new_table_counts_its_rows_not_its_header(self) -> None:
        base = self.tree.commit()
        self.tree.edit("docs/decisions/OWNER_DECISIONS.md", "| `B` | the second |\n",
                       "\n## More\n\n| ID | Meaning |\n| --- | --- |\n| `B` | the second |\n")
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 0, text)

    def test_a_record_not_at_the_base_is_not_compared(self) -> None:
        base = self.tree.commit()
        self.tree.write("docs/product_decisions/PD-NEW.md", PD.replace("PD-EXAMPLE", "PD-NEW"))
        code, text = self.check("--base", base, "--pr", "1960")
        self.assertEqual(code, 0, text)

    def test_a_base_that_is_not_there_fails(self) -> None:
        self.tree.commit()
        code, text = self.check("--base", "0" * 40, "--pr", "1960")
        self.assertEqual(code, 1, text)
        self.assertIn("::error::--base " + "0" * 40 + ": no such commit", text)

    def test_base_and_pr_go_together(self) -> None:
        for args in (("--base", "HEAD"), ("--pr", "1960"), ("--main", "HEAD"), ("--base", "HEAD", "--pr", "0")):
            with self.subTest(args=args):
                with self.assertRaises(SystemExit) as raised, contextlib.redirect_stderr(io.StringIO()):
                    run(self.tree.root, *args)
                self.assertEqual(raised.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
