"""Tests of scripts/check_manual_links.py (the user manual's source check)."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "check_manual_links.py"
spec = importlib.util.spec_from_file_location("check_manual_links", SCRIPT)
check_manual_links = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check_manual_links)


def book(pages: dict[str, str]) -> Path:
    root = Path(tempfile.mkdtemp()) / "src"
    for name, text in pages.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return root


class CheckManualLinks(unittest.TestCase):
    def test_a_clean_book_passes(self):
        src = book(
            {
                "SUMMARY.md": "# Summary\n\n- [Intro](intro.md)\n- [blastn](programs/blastn.md)\n",
                "intro.md": "# Intro\n\nSee [the tasks](programs/blastn.md#tasks-and-defaults).\n",
                "programs/blastn.md": "# blastn\n\n## Tasks and defaults\n\nBack to [intro](../intro.md).\n",
            }
        )
        self.assertEqual(check_manual_links.check(src), [])

    def test_missing_page_unlisted_page_and_bad_fragment(self):
        src = book(
            {
                "SUMMARY.md": "- [Intro](intro.md)\n- [Gone](gone.md)\n",
                "intro.md": "# Intro\n\n[x](extra.md#nowhere) [y](missing.md)\n",
                "extra.md": "# Extra\n",
            }
        )
        problems = "\n".join(check_manual_links.check(src))
        self.assertIn("lists gone.md, which does not exist", problems)
        self.assertIn("extra.md: not listed in SUMMARY.md", problems)
        self.assertIn("extra.md#nowhere names no heading", problems)
        self.assertIn("missing.md does not exist", problems)

    def test_forbidden_words_outside_code_only(self):
        src = book(
            {
                "SUMMARY.md": "- [Intro](intro.md)\n",
                "intro.md": (
                    "# Intro\n\nThe output is verified (not really).\n\n"
                    "Run `gh attestation verify FILE`.\n\n```bash\ngh attestation verify FILE\n```\n"
                    "[link](https://example.org/verify)\n"
                ),
            }
        )
        problems = check_manual_links.check(src)
        self.assertEqual(len(problems), 1, problems)
        self.assertIn("intro.md:3: says 'verified'", problems[0])

    def test_heading_ids_follow_mdbook(self):
        self.assertEqual(check_manual_links.heading_id("Coming from `NCBI` BLAST+ 2.17.0"), "coming-from-ncbi-blast-2170")
        self.assertEqual(check_manual_links.heading_id("What LOSAT refuses"), "what-losat-refuses")

    def test_repo_markdown_checks_links_srcset_and_forbidden_words(self):
        root = Path(tempfile.mkdtemp())
        (root / "docs" / "img").mkdir(parents=True)
        (root / "docs" / "img" / "fig1.png").write_bytes(b"png")
        (root / "docs" / "img" / "fig1_dark.png").write_bytes(b"png")
        (root / "docs" / "guide.md").write_text("# Guide\n\n## Install\n\nReady.\n", encoding="utf-8")
        readme = root / "README.md"
        readme.write_text(
            "# LOSAT\n\n"
            "<picture>\n"
            '<source media="(prefers-color-scheme: dark)" srcset="docs/img/fig1_dark.png">\n'
            '<img src="docs/img/fig1.png" alt="Figure 1">\n'
            "</picture>\n\n"
            "[Install guide](docs/guide.md#install)\n"
            "[Broken](docs/guide.md#missing)\n"
            "[MissingImg](docs/img/missing.png)\n"
            "All runs are verified here.\n",
            encoding="utf-8",
        )
        problems = "\n".join(check_manual_links.check_repo_markdown(readme, repo_root=root))
        self.assertIn("README.md:9: docs/guide.md#missing names no heading", problems)
        self.assertIn("README.md:10: docs/img/missing.png does not exist", problems)
        self.assertIn("README.md:11: says 'verified'", problems)

    def test_package_readme_forbids_relative_links_and_forbidden_words(self):
        root = Path(tempfile.mkdtemp())
        pkg = root / "python" / "README.md"
        pkg.parent.mkdir(parents=True)
        pkg.write_text(
            "# pylosat\n\n## Install\n\n"
            "[Self](#install)\n"
            "[Docs](https://satoshikawato.github.io/LOSAT/)\n"
            "[BadRel](../docs/manual/src/installation.md)\n"
            "[BadFile](bench.png)\n"
            "Verified output.\n",
            encoding="utf-8",
        )
        problems = check_manual_links.check_package_readme(pkg, display_name="python/README.md")
        joined = "\n".join(problems)
        self.assertEqual(len(problems), 3, problems)
        self.assertIn("../docs/manual/src/installation.md", joined)
        self.assertIn("bench.png", joined)
        self.assertIn("says 'Verified'", joined)


    def test_manual_checks_html_img_and_srcset(self):
        src = book(
            {
                "SUMMARY.md": "- [Intro](intro.md)\n",
                "intro.md": (
                    "# Intro\n\n"
                    '<source media="(prefers-color-scheme: dark)" srcset="images/fig_dark.png">\n'
                    '<img src="images/fig.png" alt="ok">\n'
                    '<img src="images/missing.png" alt="bad">\n'
                ),
            }
        )
        (src / "images").mkdir()
        (src / "images" / "fig.png").write_bytes(b"a")
        (src / "images" / "fig_dark.png").write_bytes(b"b")
        problems = check_manual_links.check(src)
        self.assertEqual(len(problems), 1, problems)
        self.assertIn("intro.md:5: images/missing.png does not exist", problems[0])

    def test_check_figure_sync(self):
        root = Path(tempfile.mkdtemp())
        figs = root / "benchmarks" / "v0.2.0" / "figures"
        imgs = root / "docs" / "manual" / "src" / "images"
        figs.mkdir(parents=True)
        imgs.mkdir(parents=True)
        (figs / "fig1.png").write_bytes(b"same-bytes")
        (imgs / "fig1.png").write_bytes(b"same-bytes")
        self.assertEqual(check_manual_links.check_figure_sync(root), [])

        (imgs / "fig1.png").write_bytes(b"stale-bytes")
        (figs / "fig2.png").write_bytes(b"only-in-bench")
        (imgs / "fig9.png").write_bytes(b"orphan")
        problems = "\n".join(check_manual_links.check_figure_sync(root))
        self.assertIn("fig1.png: differs", problems)
        self.assertIn("fig2.png: missing copy", problems)
        self.assertIn("fig9.png: stale figure", problems)

    def test_summary_rejects_duplicate_page(self):
        src = book(
            {
                "SUMMARY.md": "- [Intro](intro.md)\n- [Intro again](intro.md)\n",
                "intro.md": "# Intro\n",
            }
        )
        problems = "\n".join(check_manual_links.check(src))
        self.assertIn("SUMMARY.md:2: lists intro.md more than once", problems)

    def test_table_row_pipe_inside_code_span(self):
        src = book(
            {
                "SUMMARY.md": "- [Intro](intro.md)\n",
                "intro.md": (
                    "# Intro\n\n"
                    "| Option | Values |\n"
                    "|---|---|\n"
                    "| `-strand` | `both|plus` |\n"
                    "| `-strand` | `both\\|plus` |\n"
                    "| ``a`|`b`` | `x` \\| `y` |\n"
                    "| \\`not|code\\` | `open | x |\n"
                    "| `x ``y|z` |\n"
                    "\n"
                    "Prose `a|b` is not a table row.\n"
                    "| `a|b` starts a paragraph line, not a table.\n\n"
                    "```text\n| A | B |\n|---|---|\n| `a|b` | in a fence |\n```\n"
                ),
            }
        )
        problems = check_manual_links.check(src)
        self.assertEqual(len(problems), 3, problems)
        self.assertIn("intro.md:5: `both|plus` has a '|' that ends the table cell", problems[0])
        self.assertIn("intro.md:7: ``a`|`b`` has a '|'", problems[1])
        self.assertIn("intro.md:9: `x ``y|z` has a '|'", problems[2])

    def test_tables_are_found_as_gfm_finds_them(self):
        rows = check_manual_links.table_rows
        # No leading pipe: header, delimiter and body rows.
        self.assertEqual(rows("A | B\n--|--\n`a|b` | end\n\nafter\n"), {1, 2, 3})
        # A block quote, and a table inside a list item.
        self.assertEqual(rows("> | A | B |\n> |---|---|\n> | `a|b` | end |\n"), {1, 2, 3})
        self.assertEqual(rows("- item\n\n  | A | B |\n  |---|---|\n  | `a|b` | end |\n"), {3, 4, 5})
        # A paragraph line that starts with a pipe, and an indented code block.
        self.assertEqual(rows("Some text\n| `a|b` is fine here\n"), set())
        self.assertEqual(rows("Text.\n\n    | A | B |\n    |---|---|\n    | `a|b` | x |\n"), set())
        # Delimiter cells must match the header; a setext underline is not a delimiter row.
        self.assertEqual(rows("| A | B |\n|---|\n| x | y |\n"), set())
        self.assertEqual(rows("Title\n---\n"), set())
        # A body ends at a blank line, a heading or a change of quote depth.
        self.assertEqual(rows("| A |\n|---|\n| x |\n## Next\n| y |\n"), {1, 2, 3})
        self.assertEqual(rows("| A |\n|---|\n> | x |\n"), {1, 2})
        # Header and delimiter row in different block-quote depths are not a table.
        self.assertEqual(rows("| A |\n> |---|\n> | x |\n"), set())
        # Only a real heading ends a body: `#1` is a row.
        self.assertEqual(rows("| A | B |\n|---|---|\n#1 | x\n| `a|b` | y |\n"), {1, 2, 3, 4})
        # A list item, a thematic break or an HTML block ends a body; inline HTML does not.
        for end in ("- item `a|b`", "1. item `a|b`", "* x | `a|b`", "***", "---", "<div>", "<!-- note -->"):
            self.assertEqual(rows(f"| A | B |\n|---|---|\n| x | y |\n{end}\n| `a|b` | z |\n"), {1, 2, 3}, end)
        self.assertEqual(rows("| A | B |\n|---|---|\n<b>x</b> `a|b` | y\n"), {1, 2, 3})
        # A header on the list marker's line.
        self.assertEqual(rows("- | A | B |\n  |---|---|\n  | `a|b` | x |\n"), {1, 2, 3})
        # A setext underline under a header with a pipe; `:---` stays a delimiter row.
        self.assertEqual(rows("| A |\n---\n| `a|b` |\n"), set())
        self.assertEqual(rows("| A |\n:---\n| `a|b` |\n"), {1, 2, 3})
        # Indented code inside a list item (6 spaces, content column 2), and after a list ended.
        self.assertEqual(rows("- item\n\n      | A | B |\n      |---|---|\n      | `a|b` | x |\n"), set())
        self.assertEqual(rows("- item\n\nPara.\n\n    | A | B |\n    |---|---|\n    | `a|b` | x |\n"), set())
        # A table in a list item is measured from the item's content column (4 for "10. ").
        self.assertEqual(rows("10. item\n\n    | A | B |\n    |---|---|\n    | `a|b` | x |\n"), {3, 4, 5})
        # A heading is not a table header.
        self.assertEqual(rows("# A | B\n|---|---|\n| `a|b` | x |\n"), set())
        # Header and delimiter row must be adjacent (a fence between them breaks the table).
        self.assertEqual(rows("| A | B |\n```\nx\n```\n|---|---|\n| `a|b` | x |\n"), set())
        # Nested lists: a table is measured from the innermost list item still open.
        table4 = "    | A | B |\n    |---|---|\n    | `a|b` | x |\n"
        self.assertEqual(rows("- a\n  - b\n    - c\n\n" + table4), {5, 6, 7})
        self.assertEqual(rows("10. item\n    - x\n\n" + table4), {4, 5, 6})
        # A heading closes a list without a blank line: the table after it is indented code.
        self.assertEqual(rows("- item\n# H\n\n" + table4), set())
        # Delimiter and body rows of a table in a list item are indented to its content column.
        self.assertEqual(rows("- | A | B |\n|---|---|\n| `a|b` | x |\n"), set())
        self.assertEqual(rows("- | A | B |\n  |---|---|\n| `a|b` | x |\n"), {1, 2})
        self.assertEqual(rows("- item\n\n  | A | B |\n  |---|---|\n| `a|b` | x |\n"), {3, 4})
        self.assertEqual(rows("* x | y\n--|--\n`a|b` | z\n"), set())
        # Five or more spaces after a marker make indented code; the content column is then
        # the marker's end plus one (`-    item` has content column 5).
        self.assertEqual(rows("-     | A | B |\n      |---|---|\n      | `a|b` | x |\n"), set())
        self.assertEqual(
            rows("-    item\n\n       | A | B |\n       |---|---|\n       | `a|b` | x |\n"), {3, 4, 5}
        )
        # A list item indented 4 after a table still ends its body.
        self.assertEqual(rows("| A | B |\n|---|---|\n| x | y |\n    - item `a|b`\n"), {1, 2, 3})
        # A thematic break of `-` is not a list item.
        self.assertEqual(rows("- - -\n| A |\n|---|\n| `a|b` |\n"), {2, 3, 4})
        # An HTML block holds no table: types 1 to 5 to their closing text, 6 and 7 to a blank line.
        table = "| A | B |\n|---|---|\n| `a|b` | x |\n"
        self.assertEqual(rows("<div>\n" + table + "</div>\n"), set())
        self.assertEqual(rows("<!--\n" + table + "-->\n"), set())
        self.assertEqual(rows("<span>\n" + table), set())
        self.assertEqual(rows("<!--\nx\n-->\n" + table), {4, 5, 6})
        self.assertEqual(rows("<!-- note -->\n" + table), {2, 3, 4})
        # Type 7 cannot interrupt a paragraph, but it can start a list item's content.
        self.assertEqual(rows("Text\n<span>\n" + table), {3, 4, 5})
        self.assertEqual(rows("Text\n- <span>\n  | A | B |\n  |---|---|\n  | `a|b` | x |\n"), set())
        # An HTML block ends with its container; a list ends at a line that is not lazy text.
        self.assertEqual(rows("> <div>\n" + table), {2, 3, 4})
        self.assertEqual(rows("- <div>\n" + table), {2, 3, 4})
        self.assertEqual(rows("- x\n\n  <div>\n  | A |\n  |---|\n"), set())
        self.assertEqual(rows("- x\n\n  | A |\n  |---|\n  | y |\n| B |\n|---|\n| `a|b` |\n"), {3, 4, 5, 6, 7, 8})
        self.assertEqual(rows("- item\n| A |\n|---|\n| `a|b` |\n"), set())
        self.assertEqual(rows("- item\n> | A |\n> |---|\n> | `a|b` |\n"), {2, 3, 4})
        # Type 7 starts a block where a line leaves the paragraph's container.
        self.assertEqual(rows("Text\n> <span>\n> | A | B |\n> |---|---|\n> | `a|b` | x |\n"), set())
        self.assertEqual(rows("> Text\n<span>\n" + table), set())
        self.assertEqual(rows("Text\n> more\n<span>\n" + table), set())
        self.assertEqual(rows("- item\n<span>\n" + table), set())
        self.assertEqual(rows("- a\n  text\n  <span>\n  | A | B |\n  |---|---|\n  | `a|b` | x |\n"), {4, 5, 6})
        self.assertEqual(rows("- <span>\n  more\n" + table), {3, 4, 5})
        # A table, an HTML block, a heading, indented code or an empty list item leaves no
        # paragraph open; a lazy or indented line keeps it.
        self.assertEqual(rows("- item\n  | A |\n  |---|\n| B |\n|---|\n| `a|b` |\n"), {2, 3, 4, 5, 6})
        self.assertEqual(rows("Text\n<!--\nx\n-->\n<span>\n" + table), set())
        self.assertEqual(rows("Text\n# H\n<span>\n" + table), set())
        self.assertEqual(rows("Text\n-     code\n  <span>\n  | A | B |\n  |---|---|\n  | `a|b` | x |\n"), set())
        self.assertEqual(rows("- a\n-\n  <span>\n  | A | B |\n  |---|---|\n  | `a|b` | x |\n"), set())
        self.assertEqual(rows("Text\n      more\n<span>\n" + table), {4, 5, 6})
        self.assertEqual(rows("> Text\nlazy\n<span>\n" + table), set())
        # A blank line or a fence ends a paragraph.
        self.assertEqual(rows("Text\n\n<span>\n" + table), set())
        self.assertEqual(rows("Text\n```\nx\n```\n<span>\n" + table), set())
        # A type-7 line after a table keeps the body going: mdBook keeps it as a row, GitHub
        # ends the table, and checking it is the safe side.
        self.assertEqual(rows("| A | B |\n|---|---|\n| x | y |\n<span>\n| `a|b` | z |\n"), {1, 2, 3, 4, 5})

    def test_table_row_pipe_check_in_repo_and_package_readmes(self):
        root = Path(tempfile.mkdtemp())
        readme = root / "README.md"
        readme.write_text("# LOSAT\n\n| Form | Note |\n|---|---|\n| `a|b` | x |\n", encoding="utf-8")
        self.assertIn("README.md:5: `a|b`", "\n".join(check_manual_links.check_repo_markdown(readme, repo_root=root)))
        self.assertIn("pkg:5: `a|b`", "\n".join(check_manual_links.check_package_readme(readme, display_name="pkg")))

    def test_code_spans_follow_commonmark(self):
        spans = check_manual_links._code_spans
        self.assertEqual(spans("`a` and ``b`c``"), ["`a`", "``b`c``"])
        self.assertEqual(spans("\\`a` `b`"), ["` `"])
        self.assertEqual(spans("``a` b"), [])
        # A closing run has exactly the opening run's length.
        self.assertEqual(spans("`x ``y`"), ["`x ``y`"])
        self.assertEqual(spans("`a``b`"), ["`a``b`"])

if __name__ == "__main__":
    unittest.main()
