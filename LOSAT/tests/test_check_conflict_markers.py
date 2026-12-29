#!/usr/bin/env python3
"""Tests for the conflict-marker check (`check_conflict_markers.py`).

No NCBI counterpart: the checker reads the repository's own files. Each repository test makes a Git
repository in a temporary directory, with Git's configuration of the machine left out: no system or
global config file is read, and HOME and XDG_CONFIG_HOME point into the temporary directory, so
that no git/attributes or git/ignore of the machine is read either.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


CHECKER_PATH = Path(__file__).with_name("check_conflict_markers.py")
SPEC = importlib.util.spec_from_file_location("conflict_markers", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
checker = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = checker
SPEC.loader.exec_module(checker)

# Built here so that no line of this file is a marker.
START, BASE, SEP, END = "<" * 7, "|" * 7, "=" * 7, ">" * 7
CONFLICT = f"a\n{START} ours\nx\n{BASE} base\ny\n{SEP}\nz\n{END} theirs\n"
CONFLICT_HITS = [(2, "<"), (4, "|"), (6, "="), (8, ">")]

ISOLATED = {
    "GIT_CONFIG_GLOBAL": os.devnull,
    "GIT_CONFIG_NOSYSTEM": "1",
    "GIT_AUTHOR_NAME": "t",
    "GIT_AUTHOR_EMAIL": "t@t",
    "GIT_COMMITTER_NAME": "t",
    "GIT_COMMITTER_EMAIL": "t@t",
    "GIT_EDITOR": "true",
}
INHERITED = ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_OBJECT_DIRECTORY",
             "GIT_ALTERNATE_OBJECT_DIRECTORIES", "GIT_NAMESPACE", "GIT_PREFIX")


class LineRuleTests(unittest.TestCase):
    def test_each_marker_with_and_without_a_label(self) -> None:
        for marker in (START, BASE, END):
            for line in (marker, f"{marker} label", f"{marker} ", f"{marker}\r", f"{marker} a b\r"):
                with self.subTest(line=line):
                    self.assertEqual(checker.marker_kind(line.encode()), marker[0])
        for line in (SEP, f"{SEP}\r"):
            with self.subTest(line=line):
                self.assertEqual(checker.marker_kind(line.encode()), "=")

    def test_lines_that_are_not_markers(self) -> None:
        for marker in (START, BASE, SEP, END):
            for line in (marker[:6], marker + marker[0], f"{marker[:6]} x", f"{marker}x", f" {marker} x",
                         f"\t{marker}", f"{marker}\tx", f"{marker}\r\r", f"{marker}\n"):
                with self.subTest(line=line):
                    self.assertIsNone(checker.marker_kind(line.encode()))
        for line in (f"{SEP} ", f"{SEP} x", f"{SEP}\r "):
            with self.subTest(line=line):
                self.assertIsNone(checker.marker_kind(line.encode()))

    def test_markers_at_another_size(self) -> None:
        for size in (1, 3, 10):
            for mark in "<|>":
                for line in (mark * size, f"{mark * size} label", f"{mark * size}\r"):
                    with self.subTest(size=size, line=line):
                        self.assertEqual(checker.marker_kind(line.encode(), size), mark)
                for line in (mark * (size + 1), f"{mark * (size - 1)} x", f"{mark * size}x"):
                    with self.subTest(size=size, line=line):
                        self.assertIsNone(checker.marker_kind(line.encode(), size))
            self.assertEqual(checker.marker_kind(b"=" * size, size), "=")
            self.assertIsNone(checker.marker_kind(b"=" * (size + 1), size))
        for marker in (START, BASE, SEP, END):  # seven characters are no marker at size 10
            with self.subTest(marker=marker):
                self.assertIsNone(checker.marker_kind(f"{marker} x".encode(), 10))
                self.assertIsNone(checker.marker_kind(marker.encode(), 10))

    def test_marker_size_values(self) -> None:
        # As `git check-attr` prints the attribute; Git 2.48 and later read it with strtol_i and
        # take 7 for a value that is not a whole decimal number fitting a C int, or is 0 or less.
        # (Git before 2.48 read it with atoi: `3a` was 3 and `4294967306` was 10 there.)
        cases = {b"10": 10, b"3": 3, b"1": 1, b"+10": 10, b"010": 10, b"2147483647": 2147483647,
                 b"unspecified": 7, b"set": 7, b"unset": 7, b"": 7, b"abc": 7, b"0": 7, b"-3": 7,
                 b"-0": 7, b"3a": 7, b"0x10": 7, b"1_0": 7, b"10 ": 7, "\u0661\u0660".encode(): 7,
                 b"2147483648": 7, b"4294967306": 7, b"99999999999999999999": 7}
        for value, size in cases.items():
            with self.subTest(value=value):
                self.assertEqual(checker.marker_size(value), size)

    def test_values_that_git_versions_read_differently(self) -> None:
        # Git 2.47 and earlier: atoi, the number at the start; C does not define its result for a
        # number outside int's range (with glibc, `4294967306` is 10). Git 2.48 and later:
        # `marker_size`.
        differ = (b"10x", b"3a", b"+10x", b"1_0", b"10 ", b"4294967306", b"2147483648", b"-2147483649",
                  b"-4294967286", b"99999999999999999999", b"4294967306x", b"\v10x")
        agree = (b"10", b"3", b"1", b"+10", b"010", b" 10", b"\v10", b"2147483647", b"-2147483648",
                 b"unspecified", b"set", b"unset", b"", b"abc", b"x10", b"+", b"0", b"-3", b"-0",
                 b"7x", b"07x", b"0x10", b"-3a", b"0_0", "\u0661\u0660".encode())
        for value in differ:
            with self.subTest(value=value):
                self.assertTrue(checker.read_differently(value))
        for value in agree:
            with self.subTest(value=value):
                self.assertFalse(checker.read_differently(value))


class RepositoryTests(unittest.TestCase):
    def setUp(self) -> None:
        environment = mock.patch.dict(os.environ, ISOLATED)
        environment.start()
        self.addCleanup(environment.stop)
        for name in INHERITED:
            os.environ.pop(name, None)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(os.path.realpath(tmp.name))
        # Git looks for no repository above the temporary directory, and for no git/attributes or
        # git/ignore (core.attributesFile and core.excludesFile) of the machine.
        os.environ["GIT_CEILING_DIRECTORIES"] = str(self.tmp)
        os.environ["HOME"] = str(self.tmp / "home")
        os.environ["XDG_CONFIG_HOME"] = str(self.tmp / "home" / ".config")
        self.new_repository("repo")

    def new_repository(self, name: str) -> None:
        self.root = self.tmp / name
        self.root.mkdir()
        self.git("init", "-q", "-b", "main")

    def git(self, *args: str, ok: tuple[int, ...] = (0,)) -> str:
        done = subprocess.run(["git", "-C", str(self.root), *args], capture_output=True, text=True)
        self.assertIn(done.returncode, ok, f"git {' '.join(args)}: {done.stdout}{done.stderr}")
        return done.stdout

    def write(self, name: str, data: str | bytes) -> None:
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data.encode() if isinstance(data, str) else data)

    def commit(self, message: str = "commit") -> None:
        self.git("add", "-A")
        self.git("commit", "-q", "--allow-empty", "-m", message)

    def run_checker(self, root: Path | None = None) -> tuple[int, str]:
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            code = checker.main(["--root", str(self.root if root is None else root)])
        return code, out.getvalue()

    def hits(self, root: Path | None = None) -> list[tuple[str, int, str]]:
        """(path, line number, marker character) of each marker line; the marker size left out."""
        return [hit[:3] for hit in checker.scan(self.root if root is None else root)[1]]

    # Text written by hand.

    def test_each_marker_kind_is_named_with_its_file_and_line(self) -> None:
        self.write("f.txt", CONFLICT)
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 1, text)
        lines = text.splitlines()
        self.assertEqual(lines[:4], [f"f.txt:{number}: {checker.KINDS[kind]}" for number, kind in CONFLICT_HITS])
        self.assertEqual(len(lines), 5, text)
        self.assertIn("resolve each conflict", lines[4])
        self.assertIn("`git merge-tree --write-tree` reads its exit status", lines[4])
        self.assertIn("1 = conflicts", lines[4])

    def test_markers_without_labels(self) -> None:
        self.write("f.txt", f"{START}\nx\n{BASE}\ny\n{SEP}\nz\n{END}\n")
        self.commit()
        self.assertEqual(self.hits(), [("f.txt", 1, "<"), ("f.txt", 3, "|"), ("f.txt", 5, "="), ("f.txt", 7, ">")])

    def test_a_lone_start_ancestor_or_end_marker_fails(self) -> None:
        for marker in (START, BASE, END):
            with self.subTest(marker=marker):
                self.write("f.txt", f"text\n{marker} label\nmore\n")
                self.commit()
                code, text = self.run_checker()
                self.assertEqual(code, 1, text)
                self.assertEqual(self.hits(), [("f.txt", 2, marker[0])])

    def test_a_markdown_underline_passes(self) -> None:
        self.write("README.md", f"Title\n{SEP}\n\nText.\n\nPart\n{'-' * 7}\n")
        self.write("notes.rst", f"{SEP}\nTitle\n{SEP}\n")
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)

    def test_a_separator_outside_a_conflict_is_not_named(self) -> None:
        # Before any conflict, after a closed one, and after a start that no end closes.
        self.write("f.md", f"Top\n{SEP}\n{START} a\nx\n{SEP}\ny\n{END} b\nHeading\n{SEP}\n{START} c\n{SEP}\n")
        self.commit()
        self.assertEqual(self.hits(), [("f.md", 3, "<"), ("f.md", 5, "="), ("f.md", 7, ">"), ("f.md", 10, "<")])

    def test_a_separator_after_a_second_start_is_named(self) -> None:
        self.write("f.txt", f"{START} a\n{SEP}\n{START} b\n{SEP}\n{END} c\n")
        self.commit()
        self.assertEqual(self.hits(), [("f.txt", n, k) for n, k in ((1, "<"), (2, "="), (3, "<"), (4, "="), (5, ">"))])

    def test_lines_like_markers_pass(self) -> None:
        lines = []
        for marker in (START, BASE, SEP, END):
            lines += [marker[:6] + " x", marker + marker[0] + " x", marker + "x", "  " + marker + " x", marker + "\tx"]
        self.write("f.txt", "\n".join(lines) + "\n")
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)

    def test_crlf_lines(self) -> None:
        self.write("crlf.txt", CONFLICT.replace("\n", "\r\n"))
        self.write("title.md", f"Title\r\n{SEP}\r\n")
        self.commit()
        self.assertEqual(self.hits(), [("crlf.txt", number, kind) for number, kind in CONFLICT_HITS])

    def test_files_without_a_final_newline(self) -> None:
        self.write("end.txt", f"a\n{END} theirs")
        self.write("bare.txt", START)
        self.write("title.md", f"Title\n{SEP}")
        self.write("clean.txt", "no newline")
        self.commit()
        self.assertEqual(self.hits(), [("bare.txt", 1, "<"), ("end.txt", 2, ">")])

    def test_binary_content_is_not_read(self) -> None:
        # Git's test for binary content: a NUL byte in the first 8000 bytes.
        self.write("nul_first.bin", b"\0" + CONFLICT.encode())
        self.write("nul_at_7999.dat", b"x" * 7999 + b"\0\n" + CONFLICT.encode())
        self.write("nul_at_8000.dat", b"x" * 8000 + b"\0\n" + CONFLICT.encode())
        self.commit()
        self.assertEqual(self.hits(), [("nul_at_8000.dat", number + 1, kind) for number, kind in CONFLICT_HITS])

    def test_files_that_git_merges_as_binary_are_not_read(self) -> None:
        # Git's merge writes markers into a `-diff` file; not into one whose `merge` is unset or binary.
        self.write(".gitattributes", "binary.txt binary\nunset.txt -merge\nvalue.txt merge=binary\nnodiff.txt -diff\n")
        for name in ("binary.txt", "unset.txt", "value.txt", "nodiff.txt"):
            self.write(name, CONFLICT)
        self.commit()
        self.assertEqual(self.hits(), [("nodiff.txt", number, kind) for number, kind in CONFLICT_HITS])

    def test_an_untracked_file_is_not_read(self) -> None:
        self.write("tracked.txt", "text\n")
        self.commit()
        self.write("untracked.txt", CONFLICT)
        self.write(".gitignore", "ignored.txt\n")
        self.write("ignored.txt", CONFLICT)
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)

    def test_a_symlink_is_not_followed(self) -> None:
        self.write("outside.txt", CONFLICT)
        try:
            os.symlink("outside.txt", self.root / "link")
        except OSError as error:  # pragma: no cover - a file system without symlinks
            self.skipTest(f"no symlink: {error}")
        self.git("add", "link")
        self.git("commit", "-q", "-m", "link")
        self.assertEqual(self.git("ls-files", "-s", "link").split()[0], "120000")
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)

    def test_only_files_under_the_root_are_read_and_named_from_the_top(self) -> None:
        self.write("top.txt", CONFLICT)
        self.write("sub/inner.txt", CONFLICT)
        self.commit()
        self.assertEqual(self.hits(self.root / "sub"),
                         [("sub/inner.txt", number, kind) for number, kind in CONFLICT_HITS])

    def test_a_size_that_git_versions_read_differently_fails(self) -> None:
        # The files hold no marker; ignored.txt's value is not read, since Git tracks no such file.
        self.write(".gitattributes", "*.txt conflict-marker-size=10\nwrap.txt conflict-marker-size=4294967306\n"
                   "x.txt conflict-marker-size=10x\nseven.txt conflict-marker-size=7x\n"
                   "abc.txt conflict-marker-size=abc\nignored.txt conflict-marker-size=3a\n"
                   "sub/*.txt conflict-marker-size=3a\nvt.txt conflict-marker-size=\v10x\n")
        for name in ("plain.txt", "wrap.txt", "x.txt", "seven.txt", "abc.txt", "sub/deep.txt", "vt.txt"):
            self.write(name, "text\n")
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 1, text)
        advice = ("is read differently by Git versions; set it to a number from 1 to 2147483647 (or remove "
                  "it, for 7) in the .gitattributes line that sets it for this file")
        # vt.txt's value starts with a vertical tab (attr.c splits values on space, tab, CR and LF only).
        self.assertEqual(text.splitlines(), [f"sub/deep.txt: conflict-marker-size=3a {advice}",
                                             f"vt.txt: conflict-marker-size=\\x0b10x {advice}",
                                             f"wrap.txt: conflict-marker-size=4294967306 {advice}",
                                             f"x.txt: conflict-marker-size=10x {advice}"])
        self.assertEqual(checker.scan(self.root / "sub"), ([("sub/deep.txt", "3a")], []))
        self.write(".gitattributes", "*.txt conflict-marker-size=10\nseven.txt conflict-marker-size=7x\n")
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)

    def test_a_path_with_a_newline_is_named_on_one_line(self) -> None:
        self.write("odd\nname.txt", f"{START} a\n")
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 1, text)
        self.assertEqual(text.splitlines()[0], f"odd\\nname.txt:1: {checker.KINDS['<']}")

    # Markers that Git writes.

    def diverge(self) -> None:
        """Branches main and side change the second line of f.txt from their base, each its own way."""
        self.write("f.txt", "one\ntwo\nthree\n")
        self.commit("base")
        self.git("checkout", "-q", "-b", "side")
        self.write("f.txt", "one\nside\nthree\n")
        self.commit("side")
        self.git("checkout", "-q", "main")
        self.write("f.txt", "one\nmain\nthree\n")
        self.commit("main")

    def assert_committed_conflict(self, with_base: bool = False) -> None:
        """Commit the files as Git left them and expect the markers of one conflict in f.txt."""
        self.commit("conflict")
        expected = [(2, "<"), (4, "|"), (6, "="), (8, ">")] if with_base else [(2, "<"), (4, "="), (6, ">")]
        self.assertEqual(self.hits(), [("f.txt", number, kind) for number, kind in expected])
        code, text = self.run_checker()
        self.assertEqual(code, 1, text)

    def test_git_merge(self) -> None:
        self.diverge()
        self.git("merge", "-q", "side", ok=(1,))
        self.assert_committed_conflict()

    def merge_with_style(self, style: str) -> None:
        self.diverge()
        self.git("-c", f"merge.conflictStyle={style}", "merge", "-q", "side", ok=(1,))
        self.assertIn(f"\n{BASE} ", (self.root / "f.txt").read_text())
        self.assert_committed_conflict(with_base=True)

    def test_git_merge_diff3(self) -> None:
        self.merge_with_style("diff3")

    def test_git_merge_zdiff3(self) -> None:
        self.merge_with_style("zdiff3")

    def test_git_merge_tree_write_tree(self) -> None:
        self.diverge()
        out = self.git("merge-tree", "--write-tree", "main", "side", ok=(1,))  # 1: conflicts
        commit = self.git("commit-tree", out.splitlines()[0], "-p", "main", "-p", "side", "-m", "merge").strip()
        self.git("checkout", "-q", "--detach", commit)
        self.assertEqual(self.hits(), [("f.txt", 2, "<"), ("f.txt", 4, "="), ("f.txt", 6, ">")])
        code, text = self.run_checker()
        self.assertEqual(code, 1, text)

    def test_git_merge_with_a_larger_marker_size(self) -> None:
        # The attribute set in the base commit; seven.txt holds seven-character lines at size 10.
        self.write(".gitattributes", "f.txt conflict-marker-size=10\nseven.txt conflict-marker-size=10\n")
        self.write("seven.txt", CONFLICT)
        self.diverge()
        self.git("merge", "-q", "side", ok=(1,))
        self.assertEqual((self.root / "f.txt").read_text().splitlines()[1], "<" * 10 + " HEAD")
        self.assert_committed_conflict()
        self.assertEqual(self.run_checker()[1].splitlines()[:3],
                         [f"f.txt:{number}: {checker.KINDS[kind]} (marker size 10)"
                          for number, kind in ((2, "<"), (4, "="), (6, ">"))])

    def test_git_merge_with_a_smaller_marker_size(self) -> None:
        # plain.txt keeps Git's default size, 7: its three-character lines are no markers.
        self.write(".gitattributes", "f.txt conflict-marker-size=3\n")
        self.write("plain.txt", "<<< a\nx\n===\ny\n>>> b\n")
        self.diverge()
        self.git("merge", "-q", "side", ok=(1,))
        self.assertEqual((self.root / "f.txt").read_text().splitlines()[1:6:2], ["<<< HEAD", "===", ">>> side"])
        self.assert_committed_conflict()
        self.assertEqual(self.run_checker()[1].splitlines()[0], f"f.txt:2: {checker.KINDS['<']} (marker size 3)")

    def test_git_merge_with_an_invalid_marker_size(self) -> None:
        # Values that every Git version reads as no size: it writes markers of seven characters.
        for value in ("abc", "0", "-3"):
            with self.subTest(value=value):
                self.new_repository(f"repo-{value}")
                self.write(".gitattributes", f"f.txt conflict-marker-size={value}\n")
                self.diverge()
                self.git("merge", "-q", "side", ok=(1,))
                self.assertEqual((self.root / "f.txt").read_text().splitlines()[1], f"{START} HEAD")
                self.assert_committed_conflict()

    def test_git_merge_with_a_size_that_git_versions_read_differently(self) -> None:
        # Git 2.47 and earlier write markers of ten characters here, Git 2.48 and later of seven;
        # the check fails on the value either way.
        for value in ("10x", "4294967306"):
            with self.subTest(value=value):
                self.new_repository(f"repo-{value}")
                self.write(".gitattributes", f"f.txt conflict-marker-size={value}\n")
                self.diverge()
                self.git("merge", "-q", "side", ok=(1,))
                self.assertIn((self.root / "f.txt").read_text().splitlines()[1], ("<" * 10 + " HEAD", f"{START} HEAD"))
                self.commit("conflict")
                code, text = self.run_checker()
                self.assertEqual(code, 1, text)
                self.assertEqual(text.splitlines()[0], f"f.txt: conflict-marker-size={value} is read differently "
                                 f"by Git versions; set it to a number from 1 to 2147483647 (or remove it, for "
                                 f"7) in the .gitattributes line that sets it for this file")

    def test_git_cherry_pick(self) -> None:
        self.diverge()
        self.git("cherry-pick", "side", ok=(1,))
        self.assert_committed_conflict()

    def test_git_rebase(self) -> None:
        self.diverge()
        self.git("checkout", "-q", "side")
        self.git("rebase", "-q", "main", ok=(1,))
        self.assert_committed_conflict()

    def test_git_stash_pop(self) -> None:
        self.diverge()
        self.write("f.txt", "one\nstashed\nthree\n")
        self.git("stash", "-q")
        self.write("f.txt", "one\nupstream\nthree\n")
        self.commit("upstream")
        self.git("stash", "pop", "-q", ok=(1,))
        self.assert_committed_conflict()

    # Exit status.

    def test_a_clean_repository_passes(self) -> None:
        self.write("f.txt", "text\n")
        self.commit()
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)
        self.assertIn("no line of a tracked text file is a conflict marker", text)

    def test_an_empty_repository_passes(self) -> None:
        code, text = self.run_checker()
        self.assertEqual(code, 0, text)

    def test_a_directory_outside_git_is_an_error(self) -> None:
        plain = self.tmp / "plain"
        plain.mkdir()
        (plain / "f.txt").write_text(CONFLICT)
        code, text = self.run_checker(plain)
        self.assertEqual(code, 2, text)
        self.assertIn("conflict-marker check error: git rev-parse", text)

    def test_no_git_is_an_error(self) -> None:
        self.write("f.txt", CONFLICT)
        self.commit()
        os.environ["PATH"] = str(self.tmp / "no-bin")
        code, text = self.run_checker()
        self.assertEqual(code, 2, text)
        self.assertIn("conflict-marker check error:", text)

    def test_a_missing_root_is_an_error(self) -> None:
        code, text = self.run_checker(self.tmp / "missing")
        self.assertEqual(code, 2, text)

    def test_an_unknown_argument_is_a_usage_error(self) -> None:
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as raised:
            checker.main(["--root", str(self.root), "--unknown"])
        self.assertEqual(raised.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
