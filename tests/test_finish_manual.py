"""Tests of scripts/finish_manual.py on a small built book."""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

from finish_manual import EMPTY_TAG, finish  # noqa: E402

SITE = "https://example.org/BOOK/"
FIRST = "What the first page tells a reader who looks for it, with an A & B < C and enough words."
SECOND = "What the second page tells a reader who looks for it, in a sentence of its own, long enough."


class FinishManual(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.src, self.book = Path(folder.name, "src"), Path(folder.name, "book")
        (self.src / "programs").mkdir(parents=True)
        (self.book / "programs").mkdir(parents=True)
        (self.src / "SUMMARY.md").write_text("# Summary\n\n[Start](start.md)\n\n- [Two](programs/two.md)\n")
        self.describe("start.md", FIRST)
        self.describe("programs/two.md", SECOND)
        for name in ("index.html", "start.html", "programs/two.html"):
            (self.book / name).write_text(f"<head>\n        {EMPTY_TAG}\n</head>")

    def describe(self, page, text):
        (self.src / page).write_text(f"<!-- description: {text} -->\n\n# Title\n")

    def finish(self):
        return finish(self.src, self.book, SITE)

    def built(self, name):
        return (self.book / name).read_text()

    def test_every_page_gets_its_description_and_its_address(self):
        self.assertEqual(self.finish(), [])
        second = self.built("programs/two.html")
        self.assertIn(f'<meta name="description" content="{SECOND}">', second)
        self.assertIn(f'<link rel="canonical" href="{SITE}programs/two.html">', second)
        self.assertNotIn(EMPTY_TAG, second)

    def test_both_copies_of_the_first_page_name_the_site(self):
        self.finish()
        for name in ("index.html", "start.html"):
            self.assertIn(f'<link rel="canonical" href="{SITE}">', self.built(name))
            self.assertIn("A &amp; B &lt; C", self.built(name))

    def test_the_sitemap_lists_every_page_once(self):
        self.finish()
        sitemap = self.built("sitemap.xml")
        self.assertEqual(sitemap.count("<loc>"), 2)
        for address in (SITE, f"{SITE}programs/two.html"):
            self.assertIn(f"<loc>{address}</loc>", sitemap)

    def refused(self, message):
        before = {path: path.read_text() for path in self.book.rglob("*.html")}
        problems = self.finish()
        self.assertEqual(len(problems), 1, problems)
        self.assertIn(message, problems[0])
        self.assertEqual({path: path.read_text() for path in self.book.rglob("*.html")}, before)
        self.assertFalse((self.book / "sitemap.xml").exists())

    def test_a_page_without_a_description_is_refused(self):
        (self.src / "programs/two.md").write_text("# Title\n")
        self.refused("programs/two.md: the first line is not")

    def test_a_short_or_a_repeated_description_is_refused(self):
        self.describe("programs/two.md", "Too short.")
        self.refused("10 characters")
        self.describe("programs/two.md", FIRST)
        self.refused("is that of start.md too")

    def test_a_link_with_a_title_is_a_page_too(self):
        (self.src / "SUMMARY.md").write_text('[Start](start.md)\n\n- [Two](programs/two.md "tip")\n')
        self.assertEqual(self.finish(), [])
        self.assertIn(SECOND, self.built("programs/two.html"))

    def test_a_page_that_the_list_misses_is_refused(self):
        (self.src / "SUMMARY.md").write_text("[Start](start.md)\n\n- [Two](<programs/two.md>)\n")
        (self.book / "404.html").write_text(EMPTY_TAG)
        self.refused("programs/two.html: SUMMARY.md lists its page in a form")

    def test_a_page_that_mdbook_did_not_write_so_is_refused(self):
        (self.book / "programs/two.html").write_text("<head></head>")
        self.refused("programs/two.html: not a page as mdbook build writes it")


if __name__ == "__main__":
    unittest.main()
