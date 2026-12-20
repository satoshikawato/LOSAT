"""Tests of scripts/changelog_fragments.py (pending CHANGELOG entries and a release's list of changes)."""

import contextlib
import importlib.util
import io
import re
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "changelog_fragments.py"
spec = importlib.util.spec_from_file_location("changelog_fragments", SCRIPT)
cf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cf)

CHANGELOG = """# Changelog

Intro.

## [Unreleased]

## [v0.2.0] - 2026-12-20

Summary of v0.2.0.

## [v0.1.0] - Initial Release Candidate

- First.
"""


def quiet(function, *args):
    with contextlib.redirect_stdout(io.StringIO()) as out:
        status = function(*args)
    return status, out.getvalue()


class Repo:
    """A repository root in a temporary folder: CHANGELOG.md, changelog.d/ and the files links name."""

    def __init__(self, fragments: dict[str, str], changelog: str = CHANGELOG):
        self.folder = tempfile.TemporaryDirectory()
        self.root = Path(self.folder.name)
        (self.root / "CHANGELOG.md").write_text(changelog, encoding="utf-8")
        (self.root / "changelog.d").mkdir()
        (self.root / "changelog.d" / "README.md").write_text("# Pending CHANGELOG entries\n", encoding="utf-8")
        (self.root / "docs" / "agents").mkdir(parents=True)
        (self.root / "docs" / "agents" / "diagnostics.md").write_text("# Diagnostics\n", encoding="utf-8")
        for name, text in fragments.items():
            (self.root / "changelog.d" / name).write_text(text, encoding="utf-8")

    def read(self, path: str) -> str:
        return (self.root / path).read_text(encoding="utf-8")

    def close(self):
        self.folder.cleanup()


class Relink(unittest.TestCase):
    def test_root_relative_targets_are_rewritten_for_the_folder(self):
        text = (
            "- See [diagnostics](docs/agents/diagnostics.md#switches), ![plot](docs/plots/a.svg),\n"
            "  [the record](docs/release/v0.2.0.md), [the folder](LOSAT/tests/) and [this](./README.md).\n"
        )
        new, count = cf.relink(text, "docs/release")
        self.assertEqual(
            new,
            "- See [diagnostics](../agents/diagnostics.md#switches), ![plot](../plots/a.svg),\n"
            "  [the record](v0.2.0.md), [the folder](../../LOSAT/tests/) and [this](../../README.md).\n",
        )
        self.assertEqual(count, 5)

    def test_urls_headings_absolute_paths_and_code_spans_stay(self):
        text = (
            "- [NCBI](https://www.ncbi.nlm.nih.gov/), [mail](mailto:a@b.c), [here](#fixes), [abs](/docs/x.md),\n"
            "  `[code](docs/x.md)`, ``a ` [b](docs/y.md) ``, then [real](docs/z.md).\n"
        )
        new, count = cf.relink(text, "docs/release")
        self.assertEqual(new, text.replace("](docs/z.md)", "](../z.md)"))
        self.assertEqual(count, 1)

    def test_an_unclosed_backtick_does_not_hide_the_next_entry(self):
        text = "- a `b without its end\n- c [x](docs/y.md)\n\n### Heading `x\n- d [z](docs/w.md)\n"
        new, count = cf.relink(text, "docs/release")
        self.assertEqual(new, text.replace("](docs/y.md)", "](../y.md)").replace("](docs/w.md)", "](../w.md)"))
        self.assertEqual(count, 2)

    def test_a_code_span_over_two_lines_of_one_entry(self):
        text = "- a `b\n  [c](docs/d.md)` and [e](docs/f.md)\n"
        new, _ = cf.relink(text, "docs/release")
        self.assertEqual(new, "- a `b\n  [c](docs/d.md)` and [e](../f.md)\n")

    def test_fenced_code_blocks_stay(self):
        text = (
            "- Before [a](docs/a.md):\n"
            "  ```text\n  [b](docs/b.md)\n\n  [c](docs/c.md)\n  ```\n"
            "  then [d](docs/d.md).\n"
            "- ~~~~\n  [e](docs/e.md)\n  ~~~\n  [f](docs/f.md)\n  ~~~~\n"
            "- An unclosed fence ends with its entry:\n  ```\n  [g](docs/g.md)\n- [h](docs/h.md)\n"
            "- Not a fence: ```[i](docs/i.md)``` and [j](docs/j.md).\n"
        )
        new, count = cf.relink(text, "docs/release")
        expected = text
        for name in "adhj":
            expected = expected.replace(f"](docs/{name}.md)", f"](../{name}.md)")
        self.assertEqual(new, expected)
        self.assertEqual(count, 4)


class Changelog(unittest.TestCase):
    def test_a_new_release_gets_a_section_with_the_link_line_below_unreleased(self):
        new = cf.with_link_line(CHANGELOG, "v0.3.0", "2027-01-31")
        self.assertEqual(
            new,
            CHANGELOG.replace(
                "## [Unreleased]\n\n",
                "## [Unreleased]\n\n## [v0.3.0] - 2027-01-31\n\n"
                "The list of changes in v0.3.0 is in [`docs/release/v0.3.0-changes.md`](docs/release/v0.3.0-changes.md).\n\n",
            ),
        )

    def test_a_section_the_release_has_gets_the_line_at_its_end_once(self):
        new = cf.with_link_line(CHANGELOG, "v0.2.0", "unused")
        self.assertEqual(
            new,
            CHANGELOG.replace(
                "Summary of v0.2.0.\n\n",
                "Summary of v0.2.0.\n\n"
                "The list of changes in v0.2.0 is in [`docs/release/v0.2.0-changes.md`](docs/release/v0.2.0-changes.md).\n\n",
            ),
        )
        self.assertEqual(cf.with_link_line(new, "v0.2.0", "unused"), new)

    def test_the_last_section_gets_the_line(self):
        new = cf.with_link_line(CHANGELOG, "v0.1.0", "unused")
        self.assertTrue(new.endswith("- First.\n\nThe list of changes in v0.1.0 is in [`docs/release/v0.1.0-changes.md`](docs/release/v0.1.0-changes.md).\n"))

    def test_text_under_unreleased_or_no_unreleased_heading_is_refused(self):
        with self.assertRaises(ValueError):
            cf.with_link_line(CHANGELOG.replace("## [Unreleased]\n", "## [Unreleased]\n\n- An entry.\n"), "v0.3.0", "2027-01-31")
        with self.assertRaises(ValueError):
            cf.with_link_line(CHANGELOG.replace("## [Unreleased]\n", ""), "v0.3.0", "2027-01-31")


class ChangesFile(unittest.TestCase):
    def test_new_file_and_a_second_collect(self):
        first = cf.with_changes(None, "v0.3.0", "- B.\n- A.\n")
        self.assertEqual(
            first,
            "# Changes in LOSAT v0.3.0\n\n"
            "This page lists the changes in LOSAT v0.3.0. The release's summary is in [CHANGELOG.md](../../CHANGELOG.md).\n\n"
            "- B.\n- A.\n",
        )
        self.assertEqual(cf.with_changes(first, "v0.3.0", "- C.\n"), first.replace("- B.\n", "- C.\n\n- B.\n"))

    def test_a_file_without_the_header_is_refused(self):
        with self.assertRaises(ValueError):
            cf.with_changes("# Something else\n\n- A.\n", "v0.3.0", "- B.\n")


class Collect(unittest.TestCase):
    def setUp(self):
        self.repo = Repo({
            "feat-a.md": "- A, see [diagnostics](docs/agents/diagnostics.md).\n",
            "fix-b.md": "- B first line\n  continued.\n\n- B second entry.\n",
        })

    def tearDown(self):
        self.repo.close()

    def test_entries_go_to_the_release_list_and_changelog_gets_only_the_link_line(self):
        status, _ = quiet(cf.collect, self.repo.root, "v0.3.0", "2027-01-31", False)
        self.assertEqual(status, 0)
        self.assertEqual(
            self.repo.read("docs/release/v0.3.0-changes.md"),
            cf.changes_header("v0.3.0") + "\n"
            "- A, see [diagnostics](../agents/diagnostics.md).\n- B first line\n  continued.\n- B second entry.\n",
        )
        self.assertEqual(self.repo.read("CHANGELOG.md"), cf.with_link_line(CHANGELOG, "v0.3.0", "2027-01-31"))
        self.assertNotIn("- A,", self.repo.read("CHANGELOG.md"))
        self.assertEqual([p.name for p in (self.repo.root / "changelog.d").iterdir()], ["README.md"])

    def test_dry_run_changes_nothing(self):
        status, out = quiet(cf.collect, self.repo.root, "v0.3.0", "2027-01-31", True)
        self.assertEqual(status, 0)
        self.assertIn("would move changelog.d/feat-a.md", out)
        self.assertEqual(self.repo.read("CHANGELOG.md"), CHANGELOG)
        self.assertFalse((self.repo.root / "docs" / "release").exists())
        self.assertEqual(len(cf.fragments(self.repo.root)), 2)

    def test_a_bad_version_or_fragment_stops_before_writing(self):
        status, _ = quiet(cf.collect, self.repo.root, "0.3", "2027-01-31", False)
        self.assertEqual(status, 1)
        (self.repo.root / "changelog.d" / "bad.md").write_text("## A heading\n", encoding="utf-8")
        status, _ = quiet(cf.collect, self.repo.root, "v0.3.0", "2027-01-31", False)
        self.assertEqual(status, 1)
        self.assertEqual(self.repo.read("CHANGELOG.md"), CHANGELOG)
        self.assertFalse((self.repo.root / "docs" / "release").exists())


class Check(unittest.TestCase):
    def test_form_and_links(self):
        repo = Repo({
            "good.md": "- See [diagnostics](docs/agents/diagnostics.md#a) and [NCBI](https://www.ncbi.nlm.nih.gov/).\n",
            "heading.md": "# Heading\n- Entry.\n",
            "missing.md": "- See [x](docs/agents/missing.md).\n",
            "from-here.md": "- See [x](../docs/agents/diagnostics.md).\n",
            "in-code.md": "- Writes `[x](nowhere.md)` as text.\n",
        })
        try:
            self.assertEqual(cf.problems(repo.root, repo.root / "changelog.d" / "good.md"), [])
            self.assertEqual(cf.problems(repo.root, repo.root / "changelog.d" / "in-code.md"), [])
            self.assertEqual(len(cf.problems(repo.root, repo.root / "changelog.d" / "heading.md")), 1)
            self.assertIn("docs/agents/missing.md", cf.problems(repo.root, repo.root / "changelog.d" / "missing.md")[0])
            self.assertEqual(len(cf.problems(repo.root, repo.root / "changelog.d" / "from-here.md")), 1)
            status, out = quiet(cf.check, repo.root)
            self.assertEqual(status, 1)
            self.assertIn("5 changelog fragments, 3 problems", out)
        finally:
            repo.close()

    def problems_of(self, text):
        repo = Repo({"a.md": text})
        try:
            return cf.problems(repo.root, repo.root / "changelog.d" / "a.md")
        finally:
            repo.close()

    def test_link_forms_that_collect_does_not_rewrite_are_refused(self):
        cases = {
            "- See [d][x].\n\n  [x]: docs/agents/diagnostics.md\n": "line 3: reference definition '[x]: docs/agents/diagnostics.md'",
            "- See [d][x].\n  [x]: docs/agents/missing.md\n": "line 2: reference definition '[x]: docs/agents/missing.md'",
            "- [x]: https://www.ncbi.nlm.nih.gov/\n": "line 1: reference definition '[x]: https://www.ncbi.nlm.nih.gov/'",
            '- See [d][x].\n\n  [x]: docs/agents/diagnostics.md "Diagnostics"\n': "line 3: reference definition '[x]: docs/agents/diagnostics.md \"Diagnostics\"'",
            "- See [d][x].\n\n  [x]:\n  docs/agents/diagnostics.md\n": "line 3: reference definition '[x]: docs/agents/diagnostics.md'",
            "- See [d][x].\n\n  [x]: <docs/a b.md>\n": "line 3: reference definition '[x]: <docs/a b.md>'",
            '- See [d][x].\n\n  [x]: <docs/a b.md> "T"\n': "line 3: reference definition '[x]: <docs/a b.md> \"T\"'",
            '- See [d][x].\n\n  [x]: docs/a.md\n  "T"\n': "line 3: reference definition '[x]: docs/a.md \"T\"'",
            "- See [d][x].\n\n  [x]:docs/a.md\n": "line 3: reference definition '[x]:docs/a.md'",
            '- See [d][x].\n\n  [x]: docs/a.md "a \\"b\\" c"\n': 'line 3: reference definition \'[x]: docs/a.md "a \\"b\\" c"\'',
            "- See [d][x].\n\n  [x]: docs/a.md 'it\\'s'\n": "line 3: reference definition '[x]: docs/a.md 'it\\'s''",
            '- See [d][x].\n\n  [x]: docs/a.md (a \\(b\\))\n': "line 3: reference definition '[x]: docs/a.md (a \\(b\\))'",
            '- See [d][x].\n\n  [x]: <docs/a\\>b.md>\n': "line 3: reference definition '[x]: <docs/a\\>b.md>'",
            '- See [d][x].\n\n  [a\\]b]: docs/a.md\n': "line 3: reference definition '[a\\]b]: docs/a.md'",
            '- A <a href="docs/agents/diagnostics.md">link</a>.\n': 'line 1: HTML href="docs/agents/diagnostics.md"',
            "- A plot\n  <img alt='p' SRC='docs/plot.svg'>.\n": 'line 2: HTML src="docs/plot.svg"',
            "- <a\n  href=docs/x.md>x</a>\n": 'line 2: HTML href="docs/x.md"',
            '- <picture><source srcset="https://e.org/a.svg 1x, docs/b.svg 2x"></picture>\n': 'line 1: HTML srcset="docs/b.svg"',
        }
        for text, problem in cases.items():
            with self.subTest(text=text):
                found = self.problems_of(text)
                self.assertEqual(len(found), 1, found)
                self.assertTrue(found[0].startswith(problem + ": "), found)
                self.assertIn("write [text](target)", found[0])

    def test_the_same_forms_in_code_and_absolute_targets_are_accepted(self):
        for text in (
            "- Writes `[x]: docs/agents/missing.md` and `<a href=\"docs/gone.md\">` as text.\n",
            "- Lists them (`<xi:include href=\"...\">` lines).\n",
            "- [blastn]: fixed the X.\n  [Note]: this is prose, not a definition.\n",
            '- [blastn]: fixed "-task megablast" output.\n',
            "- [blastn]: fixes (#1234) the X.\n",
            '- See [d](docs/agents/diagnostics.md).\n\n  [x]: docs/a.md "T" more\n',
            "- A fence:\n  ```html\n  <img src=\"docs/plot.svg\">\n\n  [x]: docs/agents/missing.md\n  [y](docs/agents/missing.md)\n  ```\n",
            "- A fence on the entry line:\n- ~~~\n  <a href=\"docs/gone.md\">x</a>\n  ~~~\n",
            '- <a href="https://www.ncbi.nlm.nih.gov/">NCBI</a>, <a href="#fixes">here</a>, <a href="mailto:a@b.c">mail</a>,\n'
            '  <img src="/docs/plot.svg">, <source srcset="https://e.org/a.svg 1x, https://e.org/b.svg 2x">,\n'
            '  a data-src="docs/x.svg" in <span data-src="docs/x.svg">a tag</span> and src="docs/x.svg" outside one.\n',
        ):
            with self.subTest(text=text):
                self.assertEqual(self.problems_of(text), [])


class ThisRepository(unittest.TestCase):
    def test_each_list_of_changes_has_the_header_its_link_line_and_links_that_resolve(self):
        changelog = (REPO / "CHANGELOG.md").read_text(encoding="utf-8")
        lists = sorted((REPO / cf.RELEASE_DIR).glob("*-changes.md"))
        self.assertIn(REPO / cf.changes_path("v0.2.0"), lists)
        for path in lists:
            version = path.name[: -len("-changes.md")]
            text = path.read_text(encoding="utf-8")
            self.assertTrue(text.startswith(cf.changes_header(version) + "\n"), path.name)
            self.assertEqual(cf.with_link_line(changelog, version, "unused"), changelog, path.name)
            section = re.search(rf"^## \[{re.escape(version)}\].*?(?=^## |\Z)", changelog, re.M | re.S).group(0)
            self.assertEqual(section.rstrip("\n").splitlines()[-1], cf.link_line(version), path.name)
            missing = [
                target for _, _, target in cf.link_targets(text)
                if cf.is_relative(target) and not (path.parent / target.partition("#")[0]).exists()
            ]
            self.assertEqual(missing, [], path.name)


if __name__ == "__main__":
    unittest.main()
