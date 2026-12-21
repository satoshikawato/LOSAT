#!/usr/bin/env python3
"""Checks LOSAT user documentation sources before publishing.

Manual sources (SRC_DIR, built by mdBook):
- Every page that SUMMARY.md lists exists, and every page in the tree is listed.
- Every relative link, image, and <source srcset> points at a file in the tree, and a
  `#fragment` names a heading of that page (mdBook heading ids).
- Text outside code says none of "verification", "verify", "verified", "certified",
  "certification": the Owner's rule for text users read (2026-11-04).
- A row of a table (a header line and a delimiter row, then rows up to a blank line or the
  start of another block; in a list item or a block quote too; `table_rows` lists its
  rules and limits) has no unescaped `|` inside a code span: GFM ends the cell there even
  inside backticks, so write `\\|` (mdBook shows `|`).

Repository Markdown files (--repo-readme PATH):
- Relative links, <img>, <source srcset>, and <a> targets stay inside --repo-root and
  exist (with valid `#fragment` heading anchors on `.md` targets).
- Text outside code contains none of the forbidden words above.
- The table `|` check above (GitHub renders tables the same way).

Package READMEs (--package-readme PATH, for crates.io / PyPI / npm):
- Same forbidden-word check outside code, and the same table `|` check.
- Only https:// URLs or same-page `#fragment` heading anchors are allowed; relative file
  paths fail because package registries do not serve files outside the README.

Usage: check_manual_links.py SRC_DIR [--repo-root DIR] [--repo-readme PATH]... [--package-readme PATH]... [--check-figure-sync]
Exit status 1 with one line per problem.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
import unicodedata
from pathlib import Path

LINK = re.compile(r"!?\[(?:[^\]\[]|\[[^\]]*\])*\]\(([^)\s]+)(?:\s+\"[^\"]*\")?\)")
HTML_SRC = re.compile(r"""<img\s[^>]*src=["']([^"']+)["']""", re.IGNORECASE)
HTML_SRCSET = re.compile(r"""<source\s[^>]*srcset=["']([^"']+)["']""", re.IGNORECASE)
HTML_HREF = re.compile(r"""<a\s[^>]*href=["']([^"']+)["']""", re.IGNORECASE)
HEADING = re.compile(r"^(#{1,6})\s+(.*?)\s*#*\s*$")
LIST_MARKER = r"(?:[-*+]|[0-9]{1,9}[.)])"
FENCE = re.compile(r"^\s*(`{3,}|~{3,})")
OPENING_FENCE = re.compile(rf"^\s*(?:{LIST_MARKER}[ \t]+)*(`{{3,}}|~{{3,}})")
INLINE_CODE = re.compile(r"`+[^`]*`+")
QUOTE_MARKERS = re.compile(r"^(?:[ ]{0,3}>[ ]?)*")
QUOTE_MARKERS_IN_LISTS = re.compile(rf"^(?:[ \t]*(?:{LIST_MARKER}[ \t]+)*>[ ]?)*")
LIST_ITEM = re.compile(rf"^([ \t]*)({LIST_MARKER})([ \t]+|$)")
HEADING_LINE = re.compile(r"^[ ]{0,3}#{1,6}(?:[ \t]|$)")
THEMATIC_BREAK = re.compile(r"^[ ]{0,3}([-*_])(?:[ \t]*\1){2,}[ \t]*$")
SETEXT_UNDERLINE = re.compile(r"^[ ]{0,3}-+[ \t]*$")
HTML_BLOCK_START = re.compile(
    r"^[ ]{0,3}(?:<(?:script|pre|style|textarea)(?:[\s>]|$)|<!--|<\?|(?-i:<![A-Z])|<!\[CDATA\["
    r"|</?(?:address|article|aside|base|basefont|blockquote|body|caption|center|col|colgroup|dd|details"
    r"|dialog|dir|div|dl|dt|fieldset|figcaption|figure|footer|form|frame|frameset|h[1-6]|head|header|hr"
    r"|html|iframe|legend|li|link|main|menu|menuitem|nav|noframes|ol|optgroup|option|p|param"
    r"|section|summary|table|tbody|td|tfoot|th|thead|title|tr|track|ul)(?:[\s/>]|/?>|$))",
    re.IGNORECASE,
)
# With a `|`: a `-` in each cell, and spaces and `:` anywhere, as mdBook takes it (GitHub's rows
# are among these); a last cell with no `|` after it may be `:` alone. With no `|`: GitHub's row
# of one cell.
DELIMITER_ROW = re.compile(
    r"^(?=.*\|)(?:[ \t]*\|)?[ \t:]*-[ \t:-]*(?:\|[ \t:]*-[ \t:-]*)*(?:\|[ \t:]*)?$|^[ \t]*:?-+:?[ \t]*$"
)
INDENTED_PIPE = re.compile(r"^[ \t]+\|")
UNESCAPED_PIPE = re.compile(r"(?<!\\)\|")
ATTR_URL = re.compile(r"""(?:src|srcset|href)=["'][^"']*["']""", re.IGNORECASE)
FORBIDDEN = re.compile(r"\b(verif(?:y|ied|ies|ication|ying)|certif(?:ied|ication|y))\b", re.IGNORECASE)


def heading_id(text: str) -> str:
    """mdBook's `normalize_id`: keep letters, digits, `_` and `-`, spaces become `-`, lower case."""
    text = re.sub(r"<[^>]+>", "", text)
    text = INLINE_CODE.sub(lambda m: m.group(0).strip("`"), text)
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)
    out = []
    for ch in text.strip():
        if ch.isalnum() or ch in "_-":
            out.append(ch.lower())
        elif ch.isspace():
            out.append("-")
    return unicodedata.normalize("NFC", "".join(out))


def prose_lines(text: str):
    """(line number, line) of the lines outside fenced code blocks. A fence may open after list
    markers on its line; it then also ends with that list item, at a line with text
    indented less than the opening run. A run of backticks does not open a fence where
    the rest of its line holds a backtick (CommonMark: that line is text). A fence
    closes at a line of its own character, at least as long as the opening run, with
    nothing after it, indented less than the opening line's indent + 4 (a line indented
    further is code; tabs count to the next multiple of 4)."""
    fence = None
    opened_at = 0
    item_column = 0
    for number, line in enumerate(text.splitlines(), 1):
        if fence and line.strip() and len(line[: -len(line.lstrip())].expandtabs(4)) < item_column:
            fence = None
        match = (OPENING_FENCE if fence is None else FENCE).match(line)
        indent = len(line[: match.start(1)].expandtabs(4)) if match else 0
        if fence is None:
            if match and not (match.group(1)[0] == "`" and "`" in line[match.end() :]):
                fence, opened_at = match.group(1), indent
                item_column = indent if line[: match.start(1)].strip() else 0
                continue
            yield number, line
        elif (
            match
            and match.group(1)[0] == fence[0]
            and len(match.group(1)) >= len(fence)
            and not line[match.end() :].strip()
            and indent < opened_at + 4
        ):
            fence = None


def anchors(path: Path) -> set[str]:
    ids: dict[str, int] = {}
    found = set()
    for _, line in prose_lines(path.read_text(encoding="utf-8")):
        match = HEADING.match(line)
        if not match:
            continue
        base = heading_id(match.group(2))
        count = ids.get(base, 0)
        ids[base] = count + 1
        found.add(base if count == 0 else f"{base}-{count}")
    return found


def _extract_srcset_urls(prose: str) -> list[str]:
    urls: list[str] = []
    for raw in HTML_SRCSET.findall(prose):
        for candidate in raw.split(","):
            part = candidate.strip().split()
            if part:
                urls.append(part[0])
    return urls


def _extract_targets(prose: str) -> list[str]:
    return (
        LINK.findall(prose)
        + HTML_SRC.findall(prose)
        + _extract_srcset_urls(prose)
        + HTML_HREF.findall(prose)
    )


def _check_forbidden(label: str, number: int, prose: str, problems: list[str]) -> None:
    cleaned = ATTR_URL.sub("", re.sub(r"\]\([^)]*\)", "]", prose))
    for word in FORBIDDEN.findall(cleaned):
        problems.append(f"{label}:{number}: says '{word}' (use 'check', 'Supported' or 'Not yet supported')")


def _code_spans(line: str) -> list[str]:
    """Code spans of one line, as CommonMark finds them: a run of n backticks opens a span
    that the next run of exactly n backticks closes; a backslash outside a span escapes the
    next character; a run with no closing run is literal text."""
    spans: list[str] = []
    i = 0
    while i < len(line):
        if line[i] == "\\":
            i += 2
            continue
        if line[i] != "`":
            i += 1
            continue
        run = len(line[i:]) - len(line[i:].lstrip("`"))
        close = re.compile(rf"(?<!`)`{{{run}}}(?!`)")
        found = close.search(line, i + run)
        if found is None:
            i += run
            continue
        spans.append(line[i : found.end()])
        i = found.end()
    return spans


def _cell_count(row: str) -> int:
    """Cells of a table row as GFM splits it: at every unescaped `|`, code spans included."""
    row = row.strip()
    if row.startswith("|"):
        row = row[1:]
    if row.endswith("|") and not row.endswith("\\|"):
        row = row[:-1]
    return len(UNESCAPED_PIPE.split(row))


def _header_cells(header: str) -> set[int]:
    """The cell counts a header line can have: its cells, and one more if a space or tab stands
    before its leading `|`. In a line that continues a paragraph of a list item or block quote
    without its indent or `>`, GitHub reads that space as an empty first cell."""
    cells = _cell_count(header)
    return {cells, cells + 1} if INDENTED_PIPE.match(header) else {cells}


def _after_list_markers(body: str) -> str:
    """The text of a line after its list markers (none, one, or nested ones on one line)."""
    while match := LIST_ITEM.match(body):
        body = body[match.end() :]
    return body


def _starts_block(text: str) -> bool:
    """A line that starts a heading, thematic break, list item or HTML block (CommonMark
    types 1 to 6) at an indent of 3 or less: any of these ends a table body."""
    item = LIST_ITEM.match(text)
    return bool(
        HEADING_LINE.match(text)
        or THEMATIC_BREAK.match(text)
        or (item and len(item.group(1).expandtabs(4)) <= 3)
        or HTML_BLOCK_START.match(text)
    )


def table_rows(text: str) -> set[int]:
    """Line numbers of the rows of GFM tables (header and body rows), outside fenced code.

    A table starts where a line is followed by a delimiter row with the same number of
    cells, at the same block-quote depth or deeper (GitHub takes a line that continues a
    quoted paragraph without its `>` as the header). The body is at the delimiter row's
    depth. The header may follow list markers on its line. It is read with and without
    them (GitHub keeps a marker that cannot start a list item as header text), and
    either reading makes a header if it is not empty, is not a heading or thematic
    break, and has the delimiter row's number of cells (`_header_cells`). A delimiter of
    `-` only with no `|` is a setext underline. Tabs count as indentation. The body runs to
    a blank line, a fence, a change of block-quote depth, or a line that starts a heading,
    thematic break, list item or HTML block of types 1 to 6 at an indent of 3 or less, as
    GitHub reads them: `<search>` and `<!` with a lower-case letter start no block there.
    GitHub's type-6 list also has `source`; it is left out on purpose, the safe side:
    mdBook keeps a `<source>` line as a row and breaks the row after it. The last line of a
    table can also be the header of the next one.

    Where GFM's container rules would refuse a table or end it, the finder keeps checking:
    it does not follow list item content columns, lazy continuation lines, indented code
    or HTML blocks. So a table-shaped block that a renderer shows as indented code, raw
    HTML or paragraph text is checked too, and so is a line after a table that a renderer
    reads as indented code, a type-7 HTML block or a block nested deeper than an indent of
    3.

    Block-quote markers are read in two ways, and a row that either way finds counts: at an
    indent of 3 or less, and at any indent or after list markers. The second finds a block
    quote in a list item; the first finds a header where GitHub keeps an indented `>` as text
    (`Text` / `    > | A | B |` / a delimiter row of 3 cells).

    Known cases that it does not follow, so rows there are missed:
    - Fence lines that prose_lines reads otherwise than GFM, so that it hides lines GFM
      shows: one inside an HTML block, one in indented code, one after a list marker that
      starts no list item (`2.` after a paragraph line), an unclosed one on a later line of
      a list item, which GFM closes with the item, and a closing line that GFM keeps as code
      because the opening fence was indented 1 to 3 past its container's column (it is
      indented 4 or more past that column, but less than the opening's indent + 4; GFM's
      real closing line then opens a fence for prose_lines).
    - One that only GitHub breaks: a header with an indented `>` kept as text inside a quote
      in a list item."""
    lines = list(prose_lines(text))
    return _table_rows(lines, QUOTE_MARKERS) | _table_rows(lines, QUOTE_MARKERS_IN_LISTS)


def _table_rows(lines: list[tuple[int, str]], quote_markers: re.Pattern[str]) -> set[int]:
    """The rows that `table_rows` finds in these lines with one reading of quote markers."""
    found: set[int] = set()
    k = 0
    while k < len(lines):
        number, line = lines[k]
        quote = quote_markers.match(line).group(0)
        depth = quote.count(">")
        raw = line[len(quote) :]
        if k + 1 < len(lines) and lines[k + 1][0] == number + 1:
            next_line = lines[k + 1][1]
            next_quote = quote_markers.match(next_line).group(0)
            delimiter = next_line[len(next_quote) :]
            if (
                next_quote.count(">") >= depth
                and DELIMITER_ROW.match(delimiter)
                and not ("|" not in delimiter and SETEXT_UNDERLINE.match(delimiter))
                and any(
                    header.strip()
                    and not (HEADING_LINE.match(header) or THEMATIC_BREAK.match(header))
                    and _cell_count(delimiter) in _header_cells(header)
                    for header in (raw, _after_list_markers(raw))
                )
            ):
                found.update((number, lines[k + 1][0]))
                last = lines[k + 1][0]
                depth = next_quote.count(">")
                k += 2
                while k < len(lines) and lines[k][0] == last + 1:
                    row_number, row = lines[k]
                    row_quote = quote_markers.match(row).group(0)
                    row_body = row[len(row_quote) :]
                    if row_quote.count(">") != depth or not row_body.strip() or _starts_block(row_body):
                        break
                    found.add(row_number)
                    last = row_number
                    k += 1
                # Read the last line again: it can be the header of a deeper table. The table
                # took two lines or more, so the scan still moves on.
                k -= 1
                continue
        k += 1
    return found


def _check_table_pipes(label: str, number: int, line: str, rows: set[int], problems: list[str]) -> None:
    if number not in rows:
        return
    for span in _code_spans(line):
        if UNESCAPED_PIPE.search(span):
            problems.append(f"{label}:{number}: {span} has a '|' that ends the table cell (write \\|)")


def _resolve_anchor_check(
    label: str,
    number: int,
    target: str,
    dest: Path,
    anchor_cache: dict[Path, set[str]],
    problems: list[str],
) -> None:
    _, _, fragment = target.partition("#")
    if fragment and dest.suffix == ".md":
        if dest not in anchor_cache:
            anchor_cache[dest] = anchors(dest)
        if fragment not in anchor_cache[dest]:
            problems.append(f"{label}:{number}: {target} names no heading of {dest.name}")


def check(src: Path) -> list[str]:
    problems: list[str] = []
    pages = {p.relative_to(src).as_posix() for p in src.rglob("*.md")}
    summary = src / "SUMMARY.md"
    if not summary.is_file():
        return [f"{summary}: missing"]
    listed = set()
    for number, line in prose_lines(summary.read_text(encoding="utf-8")):
        for target in LINK.findall(line):
            if target in listed:
                problems.append(f"SUMMARY.md:{number}: lists {target} more than once")
                continue
            listed.add(target)
            if target not in pages:
                problems.append(f"SUMMARY.md:{number}: lists {target}, which does not exist")
    for page in sorted(pages - listed - {"SUMMARY.md"}):
        problems.append(f"{page}: not listed in SUMMARY.md")

    anchor_cache: dict[Path, set[str]] = {}
    src_resolved = src.resolve()
    for page in sorted(pages - {"SUMMARY.md"}):
        path = src / page
        text = path.read_text(encoding="utf-8")
        rows = table_rows(text)
        for number, line in prose_lines(text):
            _check_table_pipes(page, number, line, rows, problems)
            prose = INLINE_CODE.sub("", line)
            _check_forbidden(page, number, prose, problems)
            for target in _extract_targets(prose):
                if re.match(r"^[a-z][a-z0-9+.-]*:", target, re.IGNORECASE):
                    continue
                file_part, _, _ = target.partition("#")
                dest = (path.parent / file_part).resolve() if file_part else path.resolve()
                try:
                    dest.relative_to(src_resolved)
                except ValueError:
                    problems.append(f"{page}:{number}: {target} leaves the manual (use a full https:// link)")
                    continue
                if not dest.exists():
                    problems.append(f"{page}:{number}: {target} does not exist")
                    continue
                _resolve_anchor_check(page, number, target, dest, anchor_cache, problems)
    return problems


def check_repo_markdown(path: Path, repo_root: Path | None = None) -> list[str]:
    problems: list[str] = []
    if not path.is_file():
        return [f"{path}: missing"]
    root_resolved = (repo_root or path.parent).resolve()
    path_resolved = path.resolve()
    try:
        label = path_resolved.relative_to(root_resolved).as_posix()
    except ValueError:
        label = str(path)

    anchor_cache: dict[Path, set[str]] = {}
    text = path_resolved.read_text(encoding="utf-8")
    rows = table_rows(text)
    for number, line in prose_lines(text):
        _check_table_pipes(label, number, line, rows, problems)
        prose = INLINE_CODE.sub("", line)
        _check_forbidden(label, number, prose, problems)
        for target in _extract_targets(prose):
            if re.match(r"^[a-z][a-z0-9+.-]*:", target, re.IGNORECASE):
                continue
            file_part, _, _ = target.partition("#")
            dest = (path_resolved.parent / file_part).resolve() if file_part else path_resolved
            try:
                dest.relative_to(root_resolved)
            except ValueError:
                problems.append(f"{label}:{number}: {target} leaves the repository root (use a full https:// link)")
                continue
            if not dest.exists():
                problems.append(f"{label}:{number}: {target} does not exist")
                continue
            _resolve_anchor_check(label, number, target, dest, anchor_cache, problems)
    return problems


def check_package_readme(path: Path, display_name: str | None = None) -> list[str]:
    problems: list[str] = []
    if not path.is_file():
        return [f"{path}: missing"]
    label = display_name or str(path)
    anchor_cache: dict[Path, set[str]] = {}
    path_resolved = path.resolve()
    text = path_resolved.read_text(encoding="utf-8")
    rows = table_rows(text)
    for number, line in prose_lines(text):
        _check_table_pipes(label, number, line, rows, problems)
        prose = INLINE_CODE.sub("", line)
        _check_forbidden(label, number, prose, problems)
        for target in _extract_targets(prose):
            if target.startswith("#"):
                _resolve_anchor_check(label, number, target, path_resolved, anchor_cache, problems)
                continue
            if not re.match(r"^https?://", target, re.IGNORECASE):
                problems.append(
                    f"{label}:{number}: relative or non-HTTP target '{target}' in package README (must use full https:// URL)"
                )
    return problems


def check_figure_sync(repo_root: Path) -> list[str]:
    """Check that every benchmark PNG matches its copy in docs/manual/src/images byte for byte."""
    problems: list[str] = []
    bench_figs_dir = repo_root / "benchmarks" / "v0.2.0" / "figures"
    manual_imgs_dir = repo_root / "docs" / "manual" / "src" / "images"
    if not bench_figs_dir.is_dir():
        return [f"{bench_figs_dir}: missing benchmark figures directory"]
    if not manual_imgs_dir.is_dir():
        return [f"{manual_imgs_dir}: missing manual images directory"]

    bench_pngs = {p.name: p for p in sorted(bench_figs_dir.glob("fig*.png"))}
    manual_pngs = {p.name: p for p in sorted(manual_imgs_dir.glob("fig*.png"))}
    if not bench_pngs:
        problems.append(f"{bench_figs_dir}: no fig*.png files found")
        return problems

    for name, src_path in bench_pngs.items():
        dst_path = manual_pngs.get(name)
        if dst_path is None:
            problems.append(f"docs/manual/src/images/{name}: missing copy of benchmarks/v0.2.0/figures/{name}")
            continue
        if hashlib.sha256(src_path.read_bytes()).digest() != hashlib.sha256(dst_path.read_bytes()).digest():
            problems.append(
                f"docs/manual/src/images/{name}: differs from benchmarks/v0.2.0/figures/{name} "
                "(run render_figures.py to synchronize)"
            )
    for name in sorted(set(manual_pngs) - set(bench_pngs)):
        problems.append(f"docs/manual/src/images/{name}: stale figure without matching file in benchmarks/v0.2.0/figures")
    return problems


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Checks LOSAT user manual, repository README/docs, and package READMEs.",
    )
    parser.add_argument("src_dir", nargs="?", type=Path, help="Manual source directory (docs/manual/src)")
    parser.add_argument("--repo-root", type=Path, default=None, help="Repository root for --repo-readme checks")
    parser.add_argument("--repo-readme", action="append", default=[], type=Path, help="Repo-scoped Markdown file to check")
    parser.add_argument("--package-readme", action="append", default=[], type=Path, help="Package README (no relative links)")
    parser.add_argument("--check-figure-sync", action="store_true", help="Check benchmarks/v0.2.0/figures matches docs/manual/src/images")
    return parser


def main(argv: list[str]) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv[1:])
    if args.src_dir is None and not args.repo_readme and not args.package_readme:
        parser.print_usage(sys.stderr)
        return 2

    problems: list[str] = []
    if args.src_dir is not None:
        problems.extend(check(args.src_dir))
    repo_root = args.repo_root or Path.cwd()
    for readme in args.repo_readme:
        problems.extend(check_repo_markdown(readme, repo_root=repo_root))
    for pkg in args.package_readme:
        problems.extend(check_package_readme(pkg))
    if args.check_figure_sync:
        problems.extend(check_figure_sync(repo_root))

    for problem in problems:
        print(problem)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
