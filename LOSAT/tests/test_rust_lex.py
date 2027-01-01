#!/usr/bin/env python3
"""Tests for the Rust comment, string and character reader of the source checkers (`rust_lex.py`).

No NCBI counterpart: the checkers read LOSAT's own source files.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rust_lex  # noqa: E402


def found(text: str, strict: bool = False) -> list[tuple[str, str]]:
    return [(kind, text[start:end]) for kind, start, end in rust_lex.spans(text, strict)]


class SpanTests(unittest.TestCase):
    def test_comments(self) -> None:
        self.assertEqual(found("a // x\nb /// y\n"), [("line", "// x"), ("line", "/// y")])

    def test_a_block_comment_nests(self) -> None:
        self.assertEqual(found("/* a /* b */ { */ x"), [("block", "/* a /* b */ { */")])

    def test_strings_and_their_prefixes(self) -> None:
        text = 'a "x\\"y" b"x" c"x" r"x" r#"a"b"# br##"a"#b"## cr#"//"# z'
        self.assertEqual([t for _, t in found(text)], [
            '"x\\"y"', 'b"x"', 'c"x"', 'r"x"', 'r#"a"b"#', 'br##"a"#b"##', 'cr#"//"#'])

    def test_a_letter_that_ends_a_longer_word_is_no_prefix(self) -> None:
        self.assertEqual(found('xr"a" xb"b" ar#"c"#'), [("str", '"a"'), ("str", '"b"'), ("str", '"c"'), ])

    def test_chars_and_lifetimes(self) -> None:
        text = "<'a, 'static> 'x' '\\'' '\\u{1F600}' b'\\\\' b'\"' '\"' &'a [&'b u8]"
        self.assertEqual([t for _, t in found(text)], [
            "'x'", "'\\''", "'\\u{1F600}'", "b'\\\\'", "b'\"'", "'\"'"])

    def test_a_b_that_ends_a_word_is_no_byte_prefix(self) -> None:
        self.assertEqual(found("ab'x' b'x'"), [("char", "'x'"), ("char", "b'x'")])

    def test_the_slash_of_a_block_comment_opening_is_not_its_close(self) -> None:
        self.assertEqual(found("/*/ x */ y"), [("block", "/*/ x */")])

    def test_hex_escapes_are_chars(self) -> None:
        self.assertEqual(found("'\\x41' b'\\xFF'"), [("char", "'\\x41'"), ("char", "b'\\xFF'")])

    def test_the_inside_of_an_unclosed_string_is_all_after_the_quote(self) -> None:
        text = '"abc'
        (_, start, end), = rust_lex.spans(text)
        self.assertEqual(text[slice(*rust_lex.inside(text, start, end))], "abc")

    def test_the_text_after_a_literal_is_read_on(self) -> None:
        self.assertEqual(found("'\"' // c"), [("char", "'\"'"), ("line", "// c")])
        self.assertEqual(found('"//" // c'), [("str", '"//"'), ("line", "// c")])

    def test_an_unclosed_literal_runs_to_the_end_unless_strict(self) -> None:
        for text in ('a "abc', "a /* abc", 'a r#"abc"'):
            self.assertEqual(found(text)[0][1], text[2:])
            with self.assertRaises(rust_lex.LexError):
                found(text, strict=True)
        self.assertEqual(found("a 'b 'c"), [])

    def test_a_broken_character_is_an_error_when_strict(self) -> None:
        for text in ("'\\x4 ", "b'a"):
            with self.assertRaises(rust_lex.LexError):
                found(text, strict=True)


class BlankTests(unittest.TestCase):
    TEXT = 'let s = "a\nb"; // c\nlet r = br#"x"#; /* d\n */ let c = \'q\'; let l: &\'a u8;\n'

    def test_inside_keeps_the_quotes_and_the_prefix(self) -> None:
        text = 'b"ab" r##"a"#b"## \'x\' "'
        got = [rust_lex.inside(text, s, e) for k, s, e in rust_lex.spans(text) if k != "line"]
        self.assertEqual([text[lo:hi] for lo, hi in got], ["ab", 'a"#b', "x", ""])

    def test_blanked_keeps_length_and_line_breaks(self) -> None:
        for whole, inner in ((("line", "block", "str", "char"), ()), (("line", "block"), ("str", "char")), ((), ("str",))):
            got = rust_lex.blanked(self.TEXT, whole, inner)
            self.assertEqual(len(got), len(self.TEXT))
            self.assertEqual(got.count("\n"), self.TEXT.count("\n"))

    def test_blanked_whole(self) -> None:
        got = rust_lex.blanked(self.TEXT, ("line", "block", "str", "char"))
        want = ("let s = " + " " * 2 + "\n" + " " * 2 + "; " + " " * 4 + "\n"
                + "let r = " + " " * 7 + "; " + " " * 4 + "\n" + " " * 3 + " let c = " + " " * 3 + "; let l: &'a u8;\n")
        self.assertEqual(got, want)

    def test_blanked_inner(self) -> None:
        got = rust_lex.blanked(self.TEXT, ("line", "block"), ("str", "char"))
        want = ('let s = "' + " " + '\n' + ' ";' + " " + " " * 4 + "\n"
                + 'let r = br#" "#; ' + " " * 4 + "\n" + " " * 3 + " let c = ' '; let l: &'a u8;\n")
        self.assertEqual(got, want)


if __name__ == "__main__":
    unittest.main()
