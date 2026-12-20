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
FENCE = re.compile(r"^\s*(```|~~~)")
INLINE_CODE = re.compile(r"`+[^`]*`+")
QUOTE_MARKERS = re.compile(r"^(?:[ ]{0,3}>[ ]?)*")
LIST_ITEM = re.compile(r"^([ ]*)([-*+]|[0-9]{1,9}[.)])([ \t]+|$)")
HEADING_LINE = re.compile(r"^[ ]{0,3}#{1,6}(?:[ \t]|$)")
THEMATIC_BREAK = re.compile(r"^[ ]{0,3}([-*_])(?:[ \t]*\1){2,}[ \t]*$")
SETEXT_UNDERLINE = re.compile(r"^[ ]{0,3}-+[ \t]*$")
HTML_TYPE_6 = re.compile(
    r"^[ ]{0,3}</?(?:address|article|aside|base|basefont|blockquote|body|caption|center|col|colgroup|dd|details"
    r"|dialog|dir|div|dl|dt|fieldset|figcaption|figure|footer|form|frame|frameset|h[1-6]|head|header|hr"
    r"|html|iframe|legend|li|link|main|menu|menuitem|nav|noframes|ol|optgroup|option|p|param|search"
    r"|section|summary|table|tbody|td|tfoot|th|thead|title|tr|track|ul)(?:[\s/>]|/?>|$)",
    re.IGNORECASE,
)
HTML_TYPE_7 = re.compile(
    r"^[ ]{0,3}(?:<[A-Za-z][A-Za-z0-9-]*(?:\s+[A-Za-z_:][\w.:-]*(?:\s*=\s*(?:[^\s\"'=<>`]+|'[^']*'|\"[^\"]*\"))?)*"
    r"\s*/?>|</[A-Za-z][A-Za-z0-9-]*\s*>)[ \t]*$"
)
# CommonMark HTML block types 1 to 5: the line that opens one and the text that closes it.
HTML_TYPES_1_TO_5 = (
    (re.compile(r"^[ ]{0,3}<(?:script|pre|style|textarea)(?:[\s>]|$)", re.IGNORECASE),
     re.compile(r"</(?:script|pre|style|textarea)>", re.IGNORECASE)),
    (re.compile(r"^[ ]{0,3}<!--"), re.compile(r"-->")),
    (re.compile(r"^[ ]{0,3}<\?"), re.compile(r"\?>")),
    (re.compile(r"^[ ]{0,3}<![A-Za-z]"), re.compile(r">")),
    (re.compile(r"^[ ]{0,3}<!\[CDATA\["), re.compile(r"\]\]>")),
)
BLANK_LINE_ENDS = re.compile(r"^[ \t]*$")
DELIMITER_ROW = re.compile(r"^[ ]*\|?[ \t]*:?-+:?[ \t]*(?:\|[ \t]*:?-+:?[ \t]*)*\|?[ \t]*$")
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
    """(line number, line) of the lines outside fenced code blocks."""
    in_fence = False
    for number, line in enumerate(text.splitlines(), 1):
        if FENCE.match(line):
            in_fence = not in_fence
            continue
        if not in_fence:
            yield number, line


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


def _list_item(body: str) -> tuple[int, str] | None:
    """(content column, text after the marker) of a list item line, else None. With 5 or
    more spaces after the marker the text keeps 4 or more of them (indented code)."""
    match = LIST_ITEM.match(body)
    if not match or THEMATIC_BREAK.match(body):
        return None
    marker_end = match.end(2)
    spaces = len(match.group(3).expandtabs(4))
    if 1 <= spaces <= 4:
        return marker_end + spaces, body[match.end():]
    return marker_end + 1, body[marker_end + 1 :]


def _html_block(text: str, in_paragraph: bool) -> re.Pattern[str] | None:
    """The pattern that closes the HTML block this line opens (BLANK_LINE_ENDS for types 6
    and 7), or None. Type 7 cannot interrupt a paragraph."""
    for opens, closes in HTML_TYPES_1_TO_5:
        if opens.match(text):
            return closes
    if HTML_TYPE_6.match(text) or (not in_paragraph and HTML_TYPE_7.match(text)):
        return BLANK_LINE_ENDS
    return None


def _starts_block(text: str) -> bool:
    """A line that starts a heading, thematic break, list item or HTML block of CommonMark
    types 1 to 6: any of these ends a table body."""
    return bool(
        HEADING_LINE.match(text)
        or THEMATIC_BREAK.match(text)
        or LIST_ITEM.match(text)
        or HTML_TYPE_6.match(text)
        or any(opens.match(text) for opens, _ in HTML_TYPES_1_TO_5)
    )


def _indent(text: str) -> int:
    return len(text) - len(text.lstrip(" "))


def table_rows(text: str) -> set[int]:
    """Line numbers of the rows of GFM tables (header and body rows), outside fenced code
    and HTML blocks.

    A table starts where a line is followed by a delimiter row with the same number of
    cells, one of the two holding a `|`, both at the same block-quote depth; a delimiter of
    `-` only with no `|` is a setext underline, and a heading is not a header. Open list
    items are kept as a stack of content columns; a line indented less than the innermost
    one closes it unless the line continues a paragraph lazily. In a list item (the header
    may sit on the marker's line) the delimiter and body rows are indented at least to its
    content column; a header indented 4 or more spaces past that column (past the margin
    outside a list) is indented code. The body runs to a blank line, a fence, a change of
    block-quote depth, a line indented less than the item's content column, or a line that
    starts a heading, thematic break, list item or HTML block of types 1 to 6 (a type-7
    line stays a row: mdBook keeps it as one, GitHub ends the table there). An HTML
    block holds no table: types 1 to 5 run to their closing text, 6 and 7 to a blank line,
    and each ends with its container; type 7 cannot interrupt a paragraph."""
    lines = list(prose_lines(text))
    found: set[int] = set()
    columns: list[int] = []
    html_end: re.Pattern[str] | None = None
    html_container = (0, 0)
    paragraph: int | None = None  # block-quote depth of the open paragraph
    previous = None
    k = 0
    while k < len(lines):
        number, line = lines[k]
        if previous is not None and number != previous + 1:
            paragraph = None
        previous = number
        quote = QUOTE_MARKERS.match(line).group(0)
        depth = quote.count(">")
        body = line[len(quote) :]
        indent = _indent(body)
        if html_end is not None:
            if depth >= html_container[0] and (not body.strip() or indent >= html_container[1]):
                if html_end.search(body):
                    html_end = None
                k += 1
                continue
            html_end = None
        if not body.strip():
            paragraph = None
            k += 1
            continue
        item = _list_item(body)
        if item is not None:
            while columns and columns[-1] > indent:
                columns.pop()
            columns.append(item[0])
            header = item[1]
            relative = _indent(header)
            interrupts = False
        else:
            outside = bool(columns) and indent < columns[-1]
            opener = body.lstrip(" ")
            if outside and (
                paragraph is None or depth > paragraph or _starts_block(opener) or HTML_TYPE_7.match(opener)
            ):
                while columns and columns[-1] > indent:
                    columns.pop()
            header = body
            relative = indent - (columns[-1] if columns else 0)
            interrupts = paragraph == depth and not outside
        base = columns[-1] if columns else 0
        lead = header.lstrip(" ")
        if relative < 4:
            closes = _html_block(lead, interrupts)
            if closes is not None:
                html_end = None if closes is not BLANK_LINE_ENDS and closes.search(lead, 2) else closes
                html_container = (depth, base)
                paragraph = None
                k += 1
                continue
        if k + 1 < len(lines) and lines[k + 1][0] == number + 1 and relative < 4:
            next_line = lines[k + 1][1]
            next_quote = QUOTE_MARKERS.match(next_line).group(0)
            delimiter = next_line[len(next_quote) :]
            if (
                next_quote.count(">") == depth
                and _indent(delimiter) >= base
                and DELIMITER_ROW.match(delimiter)
                and not ("|" not in delimiter and SETEXT_UNDERLINE.match(delimiter))
                and (UNESCAPED_PIPE.search(header) or "|" in delimiter)
                and not _starts_block(lead)
                and _cell_count(header) == _cell_count(delimiter)
            ):
                found.update((number, lines[k + 1][0]))
                last = lines[k + 1][0]
                k += 2
                while k < len(lines) and lines[k][0] == last + 1:
                    row_number, row = lines[k]
                    row_quote = QUOTE_MARKERS.match(row).group(0)
                    row_body = row[len(row_quote) :]
                    if (
                        row_quote.count(">") != depth
                        or not row_body.strip()
                        or _indent(row_body) < base
                        or _starts_block(row_body.lstrip(" "))
                    ):
                        break
                    found.add(row_number)
                    last = row_number
                    k += 1
                paragraph = None
                previous = last
                continue
        if relative >= 4:
            paragraph = paragraph if item is None else None
        elif not lead or HEADING_LINE.match(lead) or THEMATIC_BREAK.match(lead):
            paragraph = None
        elif paragraph is None or item is not None or depth > paragraph:
            paragraph = depth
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
