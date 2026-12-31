#!/usr/bin/env python3
"""Finishes the site that `mdbook build` wrote, for search engines.

mdBook has one description for a whole book. This script gives each page that SUMMARY.md lists its own:
- `<meta name="description">`: the text of the first line of the page's source, `<!-- description: ... -->`.
- `<link rel="canonical">`: the page's address. The first page is the site's address too (mdBook writes it twice, as
  index.html and under its own name), and both copies name the site's address.
It writes sitemap.xml with the address of every page.

Usage: finish_manual.py SRC_DIR BOOK_DIR --site-url https://HOST/PATH/
Exit status 1 with one line per problem, and nothing written.
"""

from __future__ import annotations

import argparse
import html
import re
import sys
from pathlib import Path
from urllib.parse import quote

# As in check_manual_links.py, a link may have a title: [Page](page.md "title").
SUMMARY_LINK = re.compile(r"\]\(([^)\s]+\.md)(?:\s+\"[^\"]*\")?\)")
DESCRIPTION = re.compile(r"\A<!-- description: (\S.*\S) -->\n")
EMPTY_TAG = '<meta name="description" content="">'
# What mdBook writes beside the pages; no search result shows these.
NO_PAGES = ("404.html", "print.html")
# A search result shows about 160 characters; a shorter text than 70 says too little.
SHORTEST, LONGEST = 70, 160


def finish(src: Path, book: Path, site_url: str) -> list[str]:
    """Changes the pages of `book` in place and writes its sitemap.xml; returns the problems, and changes nothing if there are any."""
    pages = SUMMARY_LINK.findall((src / "SUMMARY.md").read_text(encoding="utf-8"))
    if not pages:
        return ["SUMMARY.md lists no page"]
    problems: list[str] = []
    of_text: dict[str, str] = {}
    written: dict[Path, str] = {}
    addresses: list[str] = []
    for number, page in enumerate(pages):
        name = page[: -len(".md")] + ".html"
        address = site_url if number == 0 else site_url + quote(name)
        addresses.append(address)
        found = DESCRIPTION.match((src / page).read_text(encoding="utf-8"))
        if found is None:
            problems.append(f"{page}: the first line is not <!-- description: ... -->, the text that search results show for the page")
            continue
        text = found[1]
        if not SHORTEST <= len(text) <= LONGEST:
            problems.append(f"{page}: the description has {len(text)} characters, not {SHORTEST} to {LONGEST}")
        if text in of_text:
            problems.append(f"{page}: the description is that of {of_text[text]} too")
        of_text.setdefault(text, page)
        tags = f'<meta name="description" content="{html.escape(text)}">\n        <link rel="canonical" href="{html.escape(address)}">'
        for file in (name, "index.html") if number == 0 else (name,):
            path = book / file
            built = path.read_text(encoding="utf-8") if path.is_file() else ""
            if built.count(EMPTY_TAG) != 1:
                problems.append(f"{file}: not a page as mdbook build writes it, with {EMPTY_TAG} once")
                continue
            written[path] = built.replace(EMPTY_TAG, tags)
    for path in sorted(book.rglob("*.html")):
        name = path.relative_to(book).as_posix()
        if path not in written and name not in NO_PAGES and not problems and EMPTY_TAG in path.read_text(encoding="utf-8"):
            problems.append(f"{name}: SUMMARY.md lists its page in a form that this script does not read; write [Title](page.md)")
    if problems:
        return problems
    for path, text in written.items():
        path.write_text(text, encoding="utf-8")
    entries = "".join(f"  <url><loc>{html.escape(address)}</loc></url>\n" for address in addresses)
    (book / "sitemap.xml").write_text(
        f'<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n{entries}</urlset>\n',
        encoding="utf-8",
    )
    return []


def main() -> int:
    parser = argparse.ArgumentParser(description="Gives the pages of the built manual their descriptions, and writes sitemap.xml.")
    parser.add_argument("src", type=Path)
    parser.add_argument("book", type=Path)
    parser.add_argument("--site-url", required=True)
    args = parser.parse_args()
    if not re.fullmatch(r"https://\S+/", args.site_url):
        parser.error("--site-url wants https://HOST/PATH/ with its last slash")
    problems = finish(args.src, args.book, args.site_url)
    for problem in problems:
        print(problem, file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
