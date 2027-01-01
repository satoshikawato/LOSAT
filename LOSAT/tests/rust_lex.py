#!/usr/bin/env python3
"""Reads Rust comments, strings and character literals for the source checkers that import it
(check_foreign_quotes.py has its own reader because it also reads C and JavaScript).

No NCBI counterpart: the checkers read LOSAT's own source files. `spans` finds every comment,
string and character literal; `blanked` turns chosen kinds into spaces (newlines kept, so offsets
and line numbers stay). A checker keeps only the short function that says what it blanks.

Kinds: `line` (`//`, doc comments too), `block` (`/* */`, nested), `str` (`"x"`, `b"x"`, `c"x"`,
`r#"x"#`, `br"x"`, `cr"x"`) and `char` (`'x'`, `b'x'`). A lifetime or a label is none of them.
"""

from __future__ import annotations

import re
from typing import Iterable, Iterator


class LexError(ValueError):
    pass


# Where a comment, string or char literal may start, found left to right: every branch starts with
# a literal character, so the regex engine skips the code between them quickly. A prefix (`b`, `c`,
# `r`, `br`, `cr`) is read backwards from the quote, see `prefix`.
CANDIDATE_RE = re.compile(r"""/[/*]|"|'""")
CHAR_RE = re.compile(r"'(?:[^'\\\n]|\\(?:x[0-9A-Fa-f]{2}|u\{[0-9A-Fa-f_]+\}|[^\n]))'")
STRING_REST_RE = re.compile(r'[^"\\]*(?:\\.[^"\\]*)*"', re.S)
BLOCK_EDGE_RE = re.compile(r"/\*|\*/")
# A prefix that ends a longer word is no prefix.
RAW_PREFIX_RE = re.compile(r"(?<!\w)(?:br|cr|r)\Z")
STRING_PREFIX_RE = re.compile(r"(?<!\w)[bc]\Z")
CHAR_PREFIX_RE = re.compile(r"(?<!\w)b\Z")


def prefix(text: str, quote: int, pattern: re.Pattern[str]) -> int:
    """Start of the literal whose quote is at `quote`: before the prefix `pattern` finds, else `quote`."""
    if text[quote - 1] not in "bcr":  # the last letter of every prefix; skips the search for most quotes
        return quote
    m = pattern.search(text, max(0, quote - 2), quote)
    return m.start() if m else quote


def spans(text: str, strict: bool = False) -> Iterator[tuple[str, int, int]]:
    """(kind, start, end) of each comment, string and character literal in order. One that is
    not closed runs to the end of `text`, or is a `LexError` when `strict`."""
    pos, n = 0, len(text)
    while m := CANDIDATE_RE.search(text, pos):
        start = quote = m.start()
        char, end, what = text[start], None, "string"
        pos = quote + 1
        if char == "/" and text[pos] == "/":
            kind, end = "line", text.find("\n", start)
            end = n if end < 0 else end
        elif char == "/":
            kind, what, depth = "block", "block comment", 1
            for edge in BLOCK_EDGE_RE.finditer(text, start + 2):
                depth += 1 if edge.group() == "/*" else -1
                if depth == 0:
                    end = edge.end()
                    break
        elif char == '"':
            kind, hashes = "str", quote
            while hashes and text[hashes - 1] == "#":
                hashes -= 1
            start = prefix(text, hashes, RAW_PREFIX_RE)
            if start < hashes:  # r"..", r#".."#, br"..", cr".."
                what, close = "raw string", '"' + text[hashes:quote]
                found = text.find(close, quote + 1)
                end = found + len(close) if found >= 0 else None
            else:
                start = prefix(text, quote, STRING_PREFIX_RE)
                rest = STRING_REST_RE.match(text, quote + 1)
                end = rest and rest.end()
        elif literal := CHAR_RE.match(text, start):
            kind, end, start = "char", literal.end(), prefix(text, start, CHAR_PREFIX_RE)
        elif strict and (text.startswith("\\", start + 1) or prefix(text, start, CHAR_PREFIX_RE) < start):
            raise LexError(f"bad character literal at offset {start}")
        else:  # a lifetime or a label
            continue
        if end is None:
            if strict:
                raise LexError(f"unterminated {what} at offset {start}")
            end = n
        yield kind, start, end
        pos = end


def inside(text: str, start: int, end: int) -> tuple[int, int]:
    """The part of the string or character literal `text[start:end]` between its quotes."""
    low = min(i for i in (text.find('"', start, end), text.find("'", start, end)) if i >= 0) + 1
    closer = text[low - 1] + "#" * text.count("#", start, low - 1)
    high = end - len(closer)
    return (low, high) if high >= low and text.startswith(closer, high) else (low, end)


def blank(text: str) -> str:
    """`text` as spaces, keeping its newlines."""
    return " " * len(text) if "\n" not in text else "\n".join(" " * len(line) for line in text.split("\n"))


def blanked(text: str, whole: Iterable[str], inner: Iterable[str] = ()) -> str:
    """`text` with each span whose kind is in `whole` blanked, and of those in `inner` only what is
    between the quotes."""
    out, last = [], 0
    for kind, start, end in spans(text):
        if kind in whole:
            low, high = start, end
        elif kind in inner:
            low, high = inside(text, start, end)
        else:
            continue
        out += (text[last:low], blank(text[low:high]))
        last = high
    out.append(text[last:])
    return "".join(out)
