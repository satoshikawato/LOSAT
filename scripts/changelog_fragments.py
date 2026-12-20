#!/usr/bin/env python3
"""Pending CHANGELOG entries, one file per pull request (changelog.d/README.md).

Every pull request that used to add a line under `## [Unreleased]` in CHANGELOG.md inserted it at
the same place, so any two open pull requests conflicted there. Each one now adds its own file
`changelog.d/<branch, "/" as "-">.md` instead. A release moves the files into its list of changes,
`docs/release/<version>-changes.md`; its section of CHANGELOG.md holds the release's summary and a
line that links that list (the entries of v0.2.0 alone were 1.2 MB, too long to read in
CHANGELOG.md).

Usage:
  changelog_fragments.py check            every fragment is well formed, the relative target of
                                          each inline link or image `[text](target)` names a
                                          file of the repository, and no fragment holds a link
                                          form that collect does not rewrite: a reference
                                          definition `[label]: target`, or an HTML href, src or
                                          srcset whose target is relative (not `scheme:`, `#...`
                                          or `/...`); links in code spans and fenced code
                                          blocks are text and not looked at (CI)
  changelog_fragments.py collect VERSION [--date YYYY-MM-DD] [--dry-run]
                                          move every fragment, newest first, into
                                          docs/release/VERSION-changes.md, give the section
                                          `## [VERSION]` of CHANGELOG.md the line that links it
                                          (a new section below `## [Unreleased]` when there is
                                          none), and delete the files
"""
from __future__ import annotations

import argparse
import datetime
import posixpath
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HEADING = "## [Unreleased]"
# Where a release's list of changes lives, relative to the repository root.
RELEASE_DIR = "docs/release"
VERSION = re.compile(r"v\d+\.\d+\.\d+(?:-[0-9A-Za-z.]+)?")
# The target of a Markdown link or image, `[text](target)`.
LINK_TARGET = re.compile(r"\]\(([^)\s]+)")
# A code span: a run of backticks up to the next run of the same length.
CODE_SPAN = re.compile(r"(?<!`)(`+)(?!`)[\s\S]*?(?<!`)\1(?!`)")
# Where a code span cannot reach across: a new entry, a heading or a blank line.
BLOCK_START = re.compile(r"\n(?=- |#|\n)")
# A line that opens a fenced code block: after its indentation and a list marker, three or more
# backticks (the rest of the line holds no backtick) or tildes.
FENCE_OPEN = re.compile(r"[ \t]*(?:(?:[-*+]|\d{1,9}[.)])[ \t]+)?(`{3,}(?=[^`]*$)|~{3,})")
# Link forms that collect does not rewrite: a reference definition `[label]: target` at the start
# of a line (after its indentation and a list marker), read as CommonMark reads one: the target on
# the same or the next line (`<...>`, which may hold spaces, or one run without spaces), then
# nothing but an optional closed title ("...", '...' or (...)) on the same or the next line, with
# backslash escapes in the label, the target and the title, so that prose such as
# `[blastn]: fixed the X.` or `[blastn]: fixes (#1234) the X.` is not one (a line of the form
# `[label]: target` that continues a paragraph, which CommonMark reads as text, is refused too: the
# safe side); and in an HTML tag an href, src or srcset.
REFERENCE_DEFINITION = re.compile(
    r"^[ \t]*(?:(?:[-*+]|\d{1,9}[.)])[ \t]+)?"
    r"(\[(?:[^\]\n\\]|\\.)+\]:[ \t]*(?:\n[ \t]*)?(?:<(?:[^<>\n\\]|\\.)*>|[^\s<]\S*)"
    r"(?:[ \t]*\n?[ \t]*(?:\"(?:[^\"\\]|\\.)*\"|'(?:[^'\\]|\\.)*'|\((?:[^()\\]|\\.)*\)))?)[ \t]*$",
    re.M,
)
HTML_TAG = re.compile(r"<[A-Za-z][^<>]*>")
HTML_LINK_ATTRIBUTE = re.compile(r"""(?<![\w-])(href|src|srcset)\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+))""", re.I)
URL_SCHEME = re.compile(r"[A-Za-z][A-Za-z0-9+.-]*:")
INLINE = "collect rewrites only inline links: write [text](target) (an image: ![text](target))"


def changes_path(version: str) -> str:
    """The release's list of changes, relative to the repository root."""
    return f"{RELEASE_DIR}/{version}-changes.md"


def changes_header(version: str) -> str:
    """The first lines of the release's list of changes (a blank line and the entries follow)."""
    back = posixpath.relpath("CHANGELOG.md", RELEASE_DIR)
    return (
        f"# Changes in LOSAT {version}\n\n"
        f"This page lists the changes in LOSAT {version}. The release's summary is in [CHANGELOG.md]({back}).\n"
    )


def link_line(version: str) -> str:
    """The line of the release's section in CHANGELOG.md that links its list of changes."""
    path = changes_path(version)
    return f"The list of changes in {version} is in [`{path}`]({path})."


def blanked(text: str) -> str:
    """`text` with every character but a newline written as a space."""
    return re.sub(r"[^\n]", " ", text)


def without_spans(text: str) -> str:
    """`text` with its code spans blanked; a span does not reach past a new entry, a heading or a
    blank line."""
    blocks = []
    for block in BLOCK_START.split(text):
        out = []
        at = 0
        for span in CODE_SPAN.finditer(block):
            out += [block[at:span.start()], blanked(span.group(0))]
            at = span.end()
        out.append(block[at:])
        blocks.append("".join(out))
    return "\n".join(blocks)  # the "\n" each split took


def without_code(text: str) -> str:
    """`text` with its code blanked, so that links are looked for outside code at the offsets and
    lines they have in `text`: fenced code blocks (from the opening fence to a closing fence of
    the same character, at least as long, or to the next line that is not indented, which ends
    the entry), then code spans in the text between them."""
    out = []
    prose = []
    close = None  # the closing fence of the open fenced code block
    for line in re.findall(r"[^\n]*\n|[^\n]+\Z", text):
        body = line.rstrip("\r\n")
        if close is not None:
            if body.strip() and body[0] not in " \t":
                close = None  # a new entry or heading: not part of the block
            else:
                out.append(blanked(line))
                if close.fullmatch(body):
                    close = None
                continue
        opened = FENCE_OPEN.match(body)
        if opened:
            out.append(without_spans("".join(prose)))
            prose = []
            fence = opened.group(1)
            close = re.compile(rf"[ \t]*{re.escape(fence[0])}{{{len(fence)},}}[ \t]*")
            out.append(blanked(line))
            continue
        prose.append(line)
    out.append(without_spans("".join(prose)))
    return "".join(out)


def link_targets(text: str) -> list[tuple[int, int, str]]:
    """(start, end, target) of every inline link and image target in `text` outside code."""
    return [(m.start(1), m.end(1), m.group(1)) for m in LINK_TARGET.finditer(without_code(text))]


def unrewritten_links(text: str) -> list[str]:
    """The link forms outside code in `text` that collect does not rewrite: every reference
    definition `[label]: target` (besides its target, the one file that collect writes puts the
    labels of all fragments together and drops blank lines), and every HTML href, src or srcset
    whose target is relative."""
    plain = without_code(text)

    def line(at: int) -> int:
        return plain.count("\n", 0, at) + 1

    found = [
        f"line {line(m.start(1))}: reference definition '{' '.join(text[m.start(1):m.end(1)].split())}': {INLINE}"
        for m in REFERENCE_DEFINITION.finditer(plain)
    ]
    for tag in HTML_TAG.finditer(plain):
        for attribute in HTML_LINK_ATTRIBUTE.finditer(tag.group(0)):
            name = attribute.group(1).lower()
            value = next(v for v in attribute.group(2, 3, 4) if v is not None)
            # srcset: comma-separated candidates, each a target and an optional descriptor
            targets = [c.split()[0] for c in value.split(",") if c.split()] if name == "srcset" else [value.strip()]
            found += [
                f"line {line(tag.start() + attribute.start())}: HTML {name}=\"{target}\": {INLINE}"
                for target in targets if is_relative(target)
            ]
    return found


def is_relative(target: str) -> bool:
    """A path in the repository: not a heading of the same page, an absolute path or a URL."""
    return not (target.startswith(("#", "/")) or URL_SCHEME.match(target))


def relink(text: str, to_dir: str) -> tuple[str, int]:
    """`text` with each relative link target, written from the repository root (as in CHANGELOG.md
    and changelog.d/), rewritten for a file in `to_dir`. Returns the new text and the number of
    targets rewritten."""
    out = []
    at = 0
    count = 0
    for start, end, target in link_targets(text):
        if not is_relative(target):
            continue
        path, mark, anchor = target.partition("#")
        new = posixpath.relpath(posixpath.normpath(path), to_dir) + ("/" if path.endswith("/") else "")
        out += [text[at:start], new + mark + anchor]
        at = end
        count += 1
    out.append(text[at:])
    return "".join(out), count


def fragments(root: Path) -> list[Path]:
    return sorted(p for p in (root / "changelog.d").glob("*.md") if p.name != "README.md")


def problems(root: Path, path: Path) -> list[str]:
    """A fragment is one or more entries: a line starting with "- ", continued by lines that start
    with two spaces; blank lines between entries are allowed; nothing else (no heading). A relative
    inline link names a file of the repository, written from the repository root; no other link
    form (unrewritten_links). Code is not looked at."""
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        return ["not UTF-8"]
    found = []
    entries = 0
    for number, line in enumerate(text.splitlines(), 1):
        if line.startswith("- "):
            entries += 1
        elif line.startswith("  ") and entries and line.strip():
            continue
        elif not line.strip():
            continue
        else:
            found.append(f"line {number}: not an entry ('- ...') or its continuation ('  ...')")
    if entries == 0:
        found.append("no entry ('- ...')")
    for _, _, target in link_targets(text):
        name = posixpath.normpath(target.partition("#")[0])
        if is_relative(target) and (name == ".." or name.startswith("../") or not (root / name).exists()):
            found.append(f"link '{target}': no such file in the repository (write links from the repository root)")
    return found + unrewritten_links(text)


def added_at(root: Path, path: Path) -> int:
    """Commit time of the commit that added the file (0 when it is not committed: it goes first)."""
    out = subprocess.run(
        ["git", "log", "--diff-filter=A", "--format=%ct", "-1", "--", str(path.relative_to(root))],
        cwd=root, capture_output=True, text=True, check=False,
    ).stdout.strip()
    return int(out) if out else 0


def with_changes(old: str | None, version: str, entries: str) -> str:
    """The release's list of changes with `entries` (lines ending in a newline) right below the
    header: a new file (`old` is None), or the file an earlier collect of the release wrote."""
    header = changes_header(version)
    if old is None:
        return header + "\n" + entries
    if not old.startswith(header + "\n"):
        raise ValueError(f"{changes_path(version)}: does not start with the header that collect writes")
    rest = old[len(header) + 1:].lstrip("\n")
    return header + "\n" + entries + ("\n" + rest if rest else "")


def with_link_line(text: str, version: str, date: str) -> str:
    """CHANGELOG.md whose `## [version]` section ends with the line that links the release's list
    of changes: the line added at the end of the section the release has, or a new section
    `## [version] - date` holding only the line, right below `## [Unreleased]`. The release's
    summary is written by hand above the line."""
    line = link_line(version)
    at = text.find(f"\n## [{version}]")
    if at >= 0:
        start = at + 1
        end = text.find("\n## ", start)
        end = len(text) if end < 0 else end + 1
        section = text[start:end]
        if line in section.splitlines():
            return text
        return text[:start] + section.rstrip("\n") + "\n\n" + line + "\n" + ("\n" if end < len(text) else "") + text[end:]
    at = text.find(HEADING + "\n")
    if at < 0:
        raise ValueError(f"CHANGELOG.md: no '{HEADING}' heading")
    head = at + len(HEADING) + 1
    rest = text[head:].lstrip("\n")
    if rest and not rest.startswith("## "):
        raise ValueError(f"CHANGELOG.md: text under '{HEADING}'; move its entries into changelog.d/ first")
    return text[:head] + "\n" + f"## [{version}] - {date}\n\n{line}\n" + ("\n" + rest if rest else "")


def check(root: Path) -> int:
    bad = 0
    files = fragments(root)
    for path in files:
        for problem in problems(root, path):
            print(f"{path.relative_to(root)}: {problem}")
            bad += 1
    print(f"{len(files)} changelog fragments, {bad} problems")
    return 1 if bad else 0


def collect(root: Path, version: str, date: str, dry_run: bool) -> int:
    if not VERSION.fullmatch(version):
        print(f"{version}: not a version such as v0.3.0")
        return 1
    if check(root):
        return 1
    files = fragments(root)
    if not files:
        print("nothing to collect")
        return 0
    # newest first; uncommitted files first
    stamps = {path: added_at(root, path) for path in files}
    files.sort(key=lambda p: (-stamps[p] if stamps[p] else -(1 << 62), p.name))
    lines = [line for path in files for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    entries, links = relink("\n".join(lines) + "\n", RELEASE_DIR)
    changes = root / changes_path(version)
    changelog = root / "CHANGELOG.md"
    try:
        new_changes = with_changes(changes.read_text(encoding="utf-8") if changes.exists() else None, version, entries)
        new_changelog = with_link_line(changelog.read_text(encoding="utf-8"), version, date)
    except ValueError as error:
        print(error)
        return 1
    for path in files:
        print(f"{'would move' if dry_run else 'moved'} {path.relative_to(root)}")
    if dry_run:
        return 0
    changes.parent.mkdir(parents=True, exist_ok=True)
    changes.write_text(new_changes, encoding="utf-8")
    changelog.write_text(new_changelog, encoding="utf-8")
    for path in files:
        path.unlink()
    print(
        f"{len(files)} fragments, {len(lines)} lines ({links} relative links rewritten) -> {changes_path(version)}; "
        f"the [{version}] section of CHANGELOG.md links it: write the release's summary above that line and commit"
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)
    sub.add_parser("check")
    c = sub.add_parser("collect")
    c.add_argument("version", help="the release, for example v0.3.0")
    c.add_argument("--date", default=datetime.date.today().isoformat(), help="the date of a new release section (default: today)")
    c.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    return check(ROOT) if args.mode == "check" else collect(ROOT, args.version, args.date, args.dry_run)


if __name__ == "__main__":
    sys.exit(main())
