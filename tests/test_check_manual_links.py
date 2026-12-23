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
        table = "| A | B |\n|---|---|\n| `a|b` | x |\n"
        rows_after = "| A | B |\n|---|---|\n| x | y |\n{}\n| `a|b` | z |\n"
        # No leading pipe: header, delimiter and body rows.
        self.assertEqual(rows("A | B\n--|--\n`a|b` | end\n\nafter\n"), {1, 2, 3})
        # A block quote, and a table inside a list item.
        self.assertEqual(rows("> | A | B |\n> |---|---|\n> | `a|b` | end |\n"), {1, 2, 3})
        self.assertEqual(rows("- item\n\n  | A | B |\n  |---|---|\n  | `a|b` | end |\n"), {3, 4, 5})
        # A paragraph line that starts with a pipe; a table after a paragraph line.
        self.assertEqual(rows("Some text\n| `a|b` is fine here\n"), set())
        self.assertEqual(rows("Text\n" + table), {2, 3, 4})
        # Delimiter cells must match the header; a setext underline is not a delimiter row.
        self.assertEqual(rows("| A | B |\n|---|\n| x | y |\n"), set())
        self.assertEqual(rows("| A |\n|---|---|\n| `a|b` | x |\n"), set())
        self.assertEqual(rows("Title\n---\n"), set())
        self.assertEqual(rows("| A |\n---\n| `a|b` |\n"), set())
        self.assertEqual(rows("| A |\n:---\n| `a|b` |\n"), {1, 2, 3})
        # GitHub needs no `|` at all; a delimiter row after a blank line has no header.
        self.assertEqual(rows("A\n:---\nx `a|b`\n"), {1, 2, 3})
        self.assertEqual(rows("Text\n\n|---|\n| `a|b` |\n"), set())
        self.assertEqual(rows("| A | B | C |\n|---| |---|\n| `a|b` | x |\n"), set())
        # Spaces, tabs and colons in a delimiter row, the last space included.
        self.assertEqual(rows("- A\n\t---: \n\tx `a|b`\n"), {1, 2, 3})
        self.assertEqual(rows("| A | B |\n| :---: | :---: | \n| `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("| A | B |\n|\t---\t|\t---\t|\t\n| `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("A\n :---\t\nx `a|b`\n"), {1, 2, 3})
        # mdBook takes spaces and colons anywhere in a delimiter row that has a `|`.
        for delimiter in ("- ---|---", "|--- ---|---|", "|-:-|:: --|", ": ---|--- :", "|---|:"):
            self.assertEqual(rows(f"| A | B |\n{delimiter}\n| `a|b` | x |\n"), {1, 2, 3}, delimiter)
        for line in ("- - -", ":- -:", "::--"):
            self.assertEqual(rows(f"A\n{line}\nx `a|b`\n"), set(), line)
        # A heading or a thematic break is not a header.
        self.assertEqual(rows("# A | B\n|---|---|\n| `a|b` | x |\n"), set())
        self.assertEqual(rows("***\n|---|\n| `a|b` |\n"), set())
        # Header and delimiter row: adjacent (a fence between them breaks the table), the
        # delimiter row at the header's block-quote depth or deeper.
        self.assertEqual(rows("| A | B |\n```\nx\n```\n|---|---|\n| `a|b` | x |\n"), set())
        self.assertEqual(rows("> | A |\n|---|\n| x |\n"), set())
        # GitHub: a header that continues a quoted paragraph without its `>`. With no quote
        # above it the same lines are no table: the safe side.
        self.assertEqual(rows("> Text\n| A | B |\n> |---|---|\n> | `a|b` | x |\n"), {2, 3, 4})
        self.assertEqual(rows("| A |\n> |---|\n> | x |\n| y |\n"), {1, 2, 3})
        self.assertEqual(rows("> > Text\n| A | B |\n> > |---|---|\n> > | `a|b` | x |\n"), {2, 3, 4})
        # GitHub: a space or tab before the leading `|` of such a header is a cell of its own.
        for header in (" | A |", "    | A |", "\t| A |", " | A"):
            self.assertEqual(rows(f"> Text\n{header}\n> |---|---|\n> | `a|b` | x |\n"), {2, 3, 4}, header)
        self.assertEqual(rows("- a\n | A |\n  |---|---|\n  | `a|b` | x |\n"), {2, 3, 4})
        self.assertEqual(rows("> Text\n A\n> |---|---|\n> | `a|b` | x |\n"), set())
        self.assertEqual(rows("> Text\n | A |\n> |---|---|---|\n> | `a|b` | x | y |\n"), set())
        # The last line of a table, its delimiter row too, can be the header of the next table.
        self.assertEqual(rows("| A | B |\n> |---|---|\n> | C | D |\n> - | -\n> | `a|b` | x |\n"), {1, 2, 3, 4, 5})
        self.assertEqual(rows("> > T\nA | B\n> |---|---|\n> > |---|---|\n> > | `a|b` | x |\n"), {2, 3, 4, 5})
        # A fence closes only at a line of its own character, at least as long (a longer run
        # closes it too), with nothing after it but spaces or a tab.
        fences = ("~~~\n```\n~~~\n", "````\n```\n````\n", "```\n```python\n```\n", "~~~~\n~~~\n~~~~\n")
        for fence in fences + ("```\nx\n````\n", "```\nx\n```   \n", "```\nx\n```\t\n"):
            self.assertEqual(rows(fence + table), {4, 5, 6}, fence)
        # A run of backticks whose line holds another backtick is text, not a fence (a run of
        # tildes may hold one).
        self.assertEqual(rows("``` x`y\n``` x`y\n\n" + table), {4, 5, 6})
        self.assertEqual(rows("```foo``` is inline code.\n```bar``` too.\n\n" + table), {4, 5, 6})
        self.assertEqual(rows("``` x`y\n\n" + table + "\n```\n"), {3, 4, 5})
        self.assertEqual(rows("~~~ x`y\n" + table + "~~~\n"), set())
        # A closing fence line is not a header.
        self.assertEqual(rows("```\nx\n```\n|---|\n| `a|b` |\n"), set())
        # A fence closes only at a line indented less than the opening line's indent + 4 (a
        # tab counts to the next multiple of 4); a line indented further is code.
        self.assertEqual(rows("```\n    ```\n```\n" + table), {4, 5, 6})
        self.assertEqual(rows("```\n\t```\n```\n" + table), {4, 5, 6})
        self.assertEqual(rows("```\nx\n    ```\nmore\n```\n\n" + table), {7, 8, 9})
        for closing in ("     ```", "\t```"):
            self.assertEqual(rows(f"- a\n\n  ```\n  x\n{closing}\n\n" + table), {7, 8, 9}, closing)
        # A fence that opens after list markers; inside a fence such a line is code.
        self.assertEqual(rows("- ```\n  x\n  ```\n\n" + table), {5, 6, 7})
        self.assertEqual(rows("1. ```\n   x\n   ```\n\n" + table), {5, 6, 7})
        self.assertEqual(rows("- 1. ~~~\n     x\n     ~~~\n\n" + table), {5, 6, 7})
        self.assertEqual(rows("- ```\n  x\n      ```\n  ```\n\n" + table), {6, 7, 8})
        self.assertEqual(rows("```\n- ```\n```\n" + table), {4, 5, 6})
        # ... and that ends with its list item: at a line with text indented less than it.
        self.assertEqual(rows("- ```\n  x\n\n" + table), {4, 5, 6})
        self.assertEqual(rows("- ```\n | A | B |\n |---|---|\n | `a|b` | x |\n"), {2, 3, 4})
        self.assertEqual(rows("- ```\n  x\n- ```\n  y\n\n  ```\n" + table), {7, 8, 9})
        self.assertEqual(rows("- ```\n\n\t| A |\n  |---|\n  | `a|b` |\n  ```\n"), set())
        # A fence with no list marker on its line does not end at such a line.
        self.assertEqual(rows("  ```\n" + table + "  ```\n"), set())
        self.assertEqual(rows("- ```x``` is code.\n\n" + table), {3, 4, 5})
        # A header after list markers, nested ones included; `- - -` is a thematic break.
        self.assertEqual(rows("- | A | B |\n  |---|---|\n  | `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("- 1. | A | B |\n     |---|---|\n     | `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("- - -\n| A |\n|---|\n| `a|b` |\n"), {2, 3, 4})
        # A body ends at a blank line, a fence, a change of quote depth, or a block start at an
        # indent of 3 or less; `#1` is not a heading and inline HTML starts no block.
        self.assertEqual(rows("| A |\n|---|\n| x |\n## Next\n| y |\n"), {1, 2, 3})
        self.assertEqual(rows("| A |\n|---|\n> | x |\n"), {1, 2})
        self.assertEqual(rows("| A |\n|---|\n| x |\n```\ny\n```\n| `a|b` |\n"), {1, 2, 3})
        self.assertEqual(rows("| A | B |\n|---|---|\n#1 | x\n| `a|b` | y |\n"), {1, 2, 3, 4})
        ends = ("- item `a|b`", "   1. item `a|b`", "* x | `a|b`", "-", "***", "---", "<div>", "<!-- note -->", "<?>")
        for end in ends + ("<pre>", "<script>", "<style>", "<textarea>", "<!X", "<![CDATA["):
            self.assertEqual(rows(rows_after.format(end)), {1, 2, 3}, end)
        self.assertEqual(rows("| A | B |\n|---|---|\n<b>x</b> `a|b` | y\n"), {1, 2, 3})
        # GitHub's lists of HTML block starts: no `search`, and `<!` needs an upper-case letter.
        # `<divx>` starts no type-6 block, and `source` is left out of the type-6 list on
        # purpose: mdBook keeps either line as a row (and breaks the next), GitHub ends the table.
        for kept in ("<search> x", "<!doctype html>", "<!x x", "<divx>", "<source> x"):
            self.assertEqual(rows(rows_after.format(kept)), {1, 2, 3, 4, 5}, kept)
        # Block starts count at an indent of 3 or less.
        self.assertEqual(rows("| A | B |\n|---|---|\n| x | y |\n    <div> `a|b` | z\n"), {1, 2, 3, 4})
        # Tabs count as indentation, after a quote marker and before a list marker too.
        self.assertEqual(rows("- item\n\n\t| A | B |\n\t|---|---|\n\t| `a|b` | x |\n"), {3, 4, 5})
        self.assertEqual(rows("- | A | B |\n\t|---|---|\n\t| `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("-\t| A | B |\n\t|---|---|\n\t| `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows(">\t| A | B |\n>\t|---|---|\n>\t| `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("- a\n\t- | A | B |\n\t  |---|---|\n\t  | `a|b` | x |\n"), {2, 3, 4})
        # GitHub keeps a marker that cannot start a list item as header text.
        self.assertEqual(rows("Text\n2. | A |\n|---|---|\n| `a|b` | x |\n"), {2, 3, 4})
        self.assertEqual(rows("Text\n    - | A |\n|---|---|\n| `a|b` | x |\n"), {2, 3, 4})
        # Either reading of the line (with or without its markers) makes the header, so the
        # text GitHub keeps may also look like a heading, a thematic break or nothing.
        for header in ("\t- # A | B", "2. # A | B", "    - # A | B"):
            self.assertEqual(rows(f"Text\n{header}\n|---|---|\n| `a|b` | x |\n"), {2, 3, 4}, header)
        for header in ("\t- ***", "2. ***", "2."):
            self.assertEqual(rows(f"Text\n{header}\n|---|\n| `a|b` |\n"), {2, 3, 4}, header)
        # The safe side: where GFM's container rules refuse a table or end it, the finder
        # keeps checking. Indented code, a list item's content column, lazy lines, HTML blocks:
        self.assertEqual(rows("Text.\n\n    | A | B |\n    |---|---|\n    | `a|b` | x |\n"), {3, 4, 5})
        self.assertEqual(rows("- item\n\n      | A | B |\n      |---|---|\n      | `a|b` | x |\n"), {3, 4, 5})
        self.assertEqual(rows("- | A | B |\n|---|---|\n| `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("- item\n| A |\n|---|\n| `a|b` |\n"), {2, 3, 4})
        self.assertEqual(rows("<div>\n" + table + "</div>\n"), {2, 3, 4})
        self.assertEqual(rows("<!--\n" + table + "-->\n"), {2, 3, 4, 5})
        self.assertEqual(rows("<span>\n" + table), {2, 3, 4})
        # ... and a line after a table that a renderer reads as code or a block nested deeper
        # than an indent of 3 stays a row.
        for nested in ("    - item `a|b`", "\t- item `a|b`"):
            self.assertEqual(rows(f"| A | B |\n|---|---|\n| x | y |\n{nested}\n"), {1, 2, 3, 4}, nested)
        # A type-7 line after a table stays a row: mdBook keeps it as one (and breaks the next
        # row), GitHub ends the table there.
        self.assertEqual(rows("| A | B |\n|---|---|\n| x | y |\n<span>\n| `a|b` | z |\n"), {1, 2, 3, 4, 5})
        # Tables that mdBook or GitHub makes in these places are all found: nested lists, a
        # marker that is not a list item, a lone tag before a table, `<search>`, `<?>`.
        self.assertEqual(rows("- a\n  - b\n    - c\n\n    | A | B |\n    |---|---|\n    | `a|b` | x |\n"), {5, 6, 7})
        self.assertEqual(rows("Text\n2. x\n" + table), {3, 4, 5})
        self.assertEqual(rows("    steps:\n      - uses: x\n" + table), {3, 4, 5})
        self.assertEqual(rows("- item\n<span>\n# H\n" + table), {4, 5, 6})
        self.assertEqual(rows("Text\n<search> x\n" + table), {3, 4, 5})
        self.assertEqual(rows("<search> A | B\n---|---\n`a|b` | x\n"), {1, 2, 3})
        self.assertEqual(rows("<?>\n" + table), {2, 3, 4})
        self.assertEqual(rows("- item\n\n  > x\n\n    | A | B |\n    |---|---|\n    | `a|b` | x |\n"), {5, 6, 7})
        # A block quote in a list item, at an indent of 4 or more or after the list marker.
        quoted = "    > | A | B |\n    > |---|---|\n    > | `a|b` | x |\n"
        self.assertEqual(rows("- a\n\n" + quoted), {3, 4, 5})
        self.assertEqual(rows("- a\n  - b\n\n" + quoted), {4, 5, 6})
        self.assertEqual(rows("- a\n\n\t> | A | B |\n\t> |---|---|\n\t> | `a|b` | x |\n"), {3, 4, 5})
        self.assertEqual(rows("- > | A | B |\n  > |---|---|\n  > | `a|b` | x |\n"), {1, 2, 3})
        self.assertEqual(rows("- 1. > | A | B |\n     > |---|---|\n     > | `a|b` | x |\n"), {1, 2, 3})
        # ... and a header where GitHub keeps the indented `>` as text: both readings count.
        self.assertEqual(rows("Text\n    > | A | B |\n|---|---|---|\n| `a|b` | x | y |\n"), {2, 3, 4})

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
