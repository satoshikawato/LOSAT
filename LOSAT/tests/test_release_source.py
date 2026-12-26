#!/usr/bin/env python3
"""Tests of scripts/release_source.py: which comments a release's source keeps, that its code keeps
every line and column, and that its commit can be made again and checked; and of
.github/scripts/release_tag_source.sh, which checks a release's tag with it before an upload."""

from __future__ import annotations

import contextlib
import io
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import release_source  # noqa: E402


def source(text: str) -> str:
    """`text` without the indentation of the test that holds it."""
    return textwrap.dedent(text).removeprefix("\n")


class Strip(unittest.TestCase):
    def check(self, before: str, after: str, public_docs: bool = False, again: bool = True) -> None:
        """`before` without its comments is `after`, and (`again`) so is `after`."""
        before, after = source(before), source(after)
        stripped = release_source.strip(before, public_docs)
        self.assertEqual(stripped, after)
        self.assertEqual(release_source.code_only(stripped), release_source.code_only(before))
        if again:
            self.assertEqual(release_source.strip(stripped, public_docs), stripped)

    def test_a_removed_comment_leaves_an_empty_line(self) -> None:
        self.check(
            """
            //! What the module does.
            // Tried on 2026-11-02: 3 % slower.
            /// Adds.
            fn add(a: i32) -> i32 {
                // One more.
                a + 1 // not two
            }
            """,
            """



            fn add(a: i32) -> i32 {

                a + 1
            }
            """,
        )

    def test_code_after_a_comment_keeps_its_column(self) -> None:
        before = "f(/* é, limit */ 3, /* a\n  b */ g()); /* end */\n"
        after = "f(               3,     \n       g());\n"
        self.assertEqual(release_source.strip(before, False), after)
        self.assertEqual(before.index("3"), after.index("3"))
        self.assertEqual(before.split("\n")[1].index("g"), after.split("\n")[1].index("g"))

    def test_nested_block_comments(self) -> None:
        self.check("a /* b /* c */ // d */ e\n", "a" + " " * 22 + "e\n")

    def test_literals_are_not_comments(self) -> None:
        for literal in (
            '"https://x /* y"',
            r'"a \" // b"',
            r'"ends in a backslash \\"',
            '"two lines   \n  // of text   \n"',
            'r"C:\\"',
            'r#"a " // b"#',
            'br##"a "# /* b"##',
            'c"// c"',
            "'\"'",
            r"'\''",
            r"'\\'",
            r"b'\"'",
            r"'\u{2f}'",
            "'/'",
        ):
            with self.subTest(literal):
                self.assertEqual(
                    release_source.strip(f"let x = {literal}; // {literal[:3]}\n", False),
                    f"let x = {literal};\n",
                )

    def test_lifetimes_and_raw_names_do_not_start_a_literal(self) -> None:
        self.check(
            "fn f<'a, 'b>(r#type: &'a str) -> &'a str { 'l: loop {} } // it's \"so\n",
            "fn f<'a, 'b>(r#type: &'a str) -> &'a str { 'l: loop {} }\n",
        )
        self.check("m!('r\"a\\\" // b\"); // c\n", "m!('r\"a\\\" // b\");\n")

    def test_a_citation_stays_without_its_explanation(self) -> None:
        self.check(
            """
            /// The cutoff.
            ///
            /// NCBI reference (598d8ae6): c++/src/a/blast_stat.c:4090-4130 (the 22-bit
            /// trigger is positive), as blast_stat.c:12 says.
            fn a() {}
            // NCBI reference (598d8ae6): c++/src/a/blast_parameters.c:457-463;
            // core/blast_kappa.c:2372-2384,2390: the x-drop reaches both
            // stages.
            fn b() {}
            // NCBI reference (598d8ae6): c++/src/a/blast_engine.c:772-775 and
            // :1429-1432 (s_Translate) once each.
            // NCBI unit test (598d8ae6): c++/src/a/unit_test.cpp, the third.
            // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/a.cpp:7 (F)
            fn c() {}
            """,
            """


            /// NCBI reference (598d8ae6): c++/src/a/blast_stat.c:4090-4130
            /// blast_stat.c:12
            fn a() {}
            // NCBI reference (598d8ae6): c++/src/a/blast_parameters.c:457-463;
            // core/blast_kappa.c:2372-2384,2390

            fn b() {}
            // NCBI reference (598d8ae6): c++/src/a/blast_engine.c:772-775 and
            // :1429-1432 (s_Translate)
            // NCBI unit test (598d8ae6): c++/src/a/unit_test.cpp
            // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/a.cpp:7 (F)
            fn c() {}
            """,
        )

    def test_a_citation_inside_a_sentence(self) -> None:
        self.check(
            """
            // The reporter throws (NCBI reference (598d8ae6): c++/src/r.cpp:405-427). So does this.
            // See strip.rs:12, which is no citation, at 10:30.
            x();
            """,
            """
            // NCBI reference (598d8ae6): c++/src/r.cpp:405-427

            x();
            """,
        )

    def test_lines_of_ncbis_trees_are_a_citation_without_a_label(self) -> None:
        self.check(
            """
            // The first `SetupDiag` sets up the log (`x_Setup`,
            // c++/src/corelib/ncbiapp.cpp:870-878), which leaves `AppMain` when
            // it throws, and BLAST+'s programs return
            // from `main`, e.g. c++/src/app/blast/tblastx_app.cpp:230).
            x();
            """,
            """

            // c++/src/corelib/ncbiapp.cpp:870-878

            // c++/src/app/blast/tblastx_app.cpp:230
            x();
            """,
        )

    def test_the_lines_of_a_citation_go_on_below_it(self) -> None:
        self.check(
            """
            // NCBI reference (598d8ae6): c++/src/a/blast_engine.c:478-483,804-855,
            // 1318-1331,1368-1369,1429
            a();
            // NCBI reference (598d8ae6): c++/src/a/blast_args.cpp:2874-2886 (the types) and
            // 2960-2977 (the formats, with
            // the list's size).
            b();
            // Read as in blast_gapalign.c:426-429 (the same at
            // 783-786 in `Blast_SemiGappedAlign`, 1032-1035 and 1387), once.
            c();
            // The number (alnmerger.cpp:757 or
            // 780) is not used; line_of.c:1428-
            // 1432, reads it. See defline.cpp:
            // 60,
            // 125; more.
            d();
            // As in alnvec.cpp:
            // 31-46, or tabular.cpp:605 or 671, (the same at
            // 60-66).
            e(); // column.cpp:12 or 34.
            """,
            """
            // NCBI reference (598d8ae6): c++/src/a/blast_engine.c:478-483,804-855,
            // 1318-1331,1368-1369,1429
            a();
            // NCBI reference (598d8ae6): c++/src/a/blast_args.cpp:2874-2886 (the types) and
            // 2960-2977

            b();
            // blast_gapalign.c:426-429 (the same at
            // 783-786 in `Blast_SemiGappedAlign`, 1032-1035 and 1387)
            c();
            // alnmerger.cpp:757 or
            // 780) is not used; line_of.c:1428-
            // 1432, reads it. See defline.cpp:
            // 60,
            // 125
            d();
            // alnvec.cpp:
            // 31-46, or tabular.cpp:605 or 671, (the same at
            // 60-66)
            e(); // column.cpp:12 or 34
            """,
        )

    def test_a_number_below_a_citation_is_not_its_line(self) -> None:
        self.check(
            """
            // NCBI reference (598d8ae6): c++/src/a/dust.hpp:75-84
            // 4 marks a base, in
            // 172-174 % of the 6 kb.
            a();
            // NCBI reference (598d8ae6): c++/src/a/filter.c:1147-1154: the default
            // 12, 2.2 and 2.5.
            b();
            """,
            """
            // NCBI reference (598d8ae6): c++/src/a/dust.hpp:75-84


            a();
            // NCBI reference (598d8ae6): c++/src/a/filter.c:1147-1154

            b();
            """,
        )

    def test_the_short_forms_of_a_citation(self) -> None:
        self.check(
            """
            // The list is sorted as in `Blast_HSPListSortByScore` (blast_hits.c:1374-1391), of
            // which core/blast_hits.h:20, too, says so.
            a();
            // NCBI reference (598d8ae6): c++/src/a/na_ungapped.c:970-971
            // (`s_BlastNaExtendDirect`), :641-642 (`s_BlastnDiag`) and :809, once.
            //
            // The scan (lines 40-48) and the sort, at 1001-1014, are its.
            b();
            // Without a citation: lines 40-48, 1001-1014 and :12.
            c();
            // NCBI reference (598d8ae6): src/objects/Table_.cpp (datatool's
            // `GetLoc()`), with alnmap.cpp:732,753 for it, show.cpp:3050, 3060 and 3089 (the
            // column).
            e();
            // NCBI reference (598d8ae6): c++/src/a/na_ungapped.c:16-18, with a scanner of blast_nascan.c
            // (`s_Choose`, :2602), and `Seq_gap.cpp`'s own `Canonicalize` (:51-70).
            f();
            """,
            """
            // blast_hits.c:1374-1391
            // core/blast_hits.h:20
            a();
            // NCBI reference (598d8ae6): c++/src/a/na_ungapped.c:970-971
            // :641-642 (`s_BlastnDiag`) and :809

            // lines 40-48) and the sort, at 1001-1014
            b();

            c();
            // NCBI reference (598d8ae6): src/objects/Table_.cpp (datatool's
            // alnmap.cpp:732,753 for it, show.cpp:3050, 3060 and 3089

            e();
            // NCBI reference (598d8ae6): c++/src/a/na_ungapped.c:16-18
            // :2602), and `Seq_gap.cpp`'s own `Canonicalize` (:51-70)
            f();
            """,
            # The file that the last line of b's comment belongs to is no longer in one comment with it.
            again=False,
        )

    def test_each_form_of_a_citation_alone(self) -> None:
        # One in a comment: nothing else in it would keep the line.
        for line, kept in (
            ("The sum (NCBI lines 607-625) is theirs.", "NCBI lines 607-625"),
            ("The sum, `link.c` 224-273, is theirs.", "link.c` 224-273"),
            ("The sum of `redo.c` (its loop) lines 12-14 goes on.", "redo.c` (its loop) lines 12-14"),
            ("The names of `blastp_app.cpp:216, 257`: once.", "blastp_app.cpp:216, 257"),
            ("The mask is masksubj.inl:43-60, sorted.", "masksubj.inl:43-60"),
            ("The table is that of gc.prt:340, too.", "gc.prt:340"),
            ("The type is in seqtable.asn:12, once.", "seqtable.asn:12"),
            ("The libraries of blast.lib:5, all.", "blast.lib:5"),
            ("As RpsbProc/HOWTO.md:12 says, once.", "RpsbProc/HOWTO.md:12"),
            ("The ends at a.c:12,34 are the start.", "a.c:12,34"),
            ("The sum (NCBI line 576) is theirs.", "NCBI line 576"),
            ("It names a.cpp, line 83, once.", "a.cpp, line 83"),
        ):
            with self.subTest(line):
                self.check(f"// {line}\nx();\n", f"// {kept}\nx();\n")

    def test_a_file_below_a_citation_keeps_the_lines_after_it(self) -> None:
        # Without its name they would read as lines of the file above.
        self.check(
            """
            // NCBI reference (598d8ae6): c++/src/a/seq_gap.hpp:16-18 has it.
            // The order is `Seq_gap.cpp`'s own `Canonicalize` (:51-70), once.
            a();
            // NCBI reference (598d8ae6): c++/src/a/na_ungapped.c:16-18 has it.
            // The scanner is that of blast_nascan.c
            // :2602-2610, once.
            b();
            """,
            """
            // NCBI reference (598d8ae6): c++/src/a/seq_gap.hpp:16-18
            // Seq_gap.cpp`'s own `Canonicalize` (:51-70)
            a();
            // NCBI reference (598d8ae6): c++/src/a/na_ungapped.c:16-18
            // blast_nascan.c
            // :2602-2610
            b();
            """,
        )

    def test_a_citation_whose_path_is_on_the_next_line(self) -> None:
        self.check(
            """
            // The version line, NCBI reference (598d8ae6):
            // c++/src/app/clean.py:152-153, wrapped.
            x();
            """,
            """
            // NCBI reference (598d8ae6):
            // c++/src/app/clean.py:152-153
            x();
            """,
        )

    def test_other_projects_citations(self) -> None:
        self.check(
            """
            // LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:5673-5747 (mdb_ovpage_free)
            a();
            // Boost (NCBI 598d8ae6 copy): c++/src/algo/boost_erf.c:143: the error function.
            b();
            // ruzstd 0.9.1 reference: src/decoding/block.rs:10-20 (`read`: the
            // three bytes), then src/common/mod.rs:21 for the size.
            c();
            // Note 2: the caller has read a.rs:12.
            d();
            // The caller: nothing.
            e();
            """,
            """
            // LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:5673-5747 (mdb_ovpage_free)
            a();
            // Boost (NCBI 598d8ae6 copy): c++/src/algo/boost_erf.c:143
            b();
            // ruzstd 0.9.1 reference: src/decoding/block.rs:10-20
            // src/common/mod.rs:21
            c();

            d();

            e();
            """,
        )

    def test_why_an_unsafe_is_sound_stays_to_the_end_of_the_comment(self) -> None:
        self.check(
            """
            // Faster by 2 %.
            // SAFETY: `i < n`.
            //
            // The caller checks it.
            unsafe { a(i) } // SAFETY: `n` is
                            // the length.

            // Safety: the same.
            unsafe { a(i) }

            // The sentinel at the end, on which
            // the SAFETY of the walk rests, is there.
            unsafe { a(i) }
            /// Reads.
            ///
            /// # Safety
            ///
            /// `p` is valid.
            unsafe fn r(p: *const u8) {}
            """,
            """

            // SAFETY: `i < n`.
            //
            // The caller checks it.
            unsafe { a(i) } // SAFETY: `n` is
                            // the length.

            // Safety: the same.
            unsafe { a(i) }

            // The sentinel at the end, on which
            // the SAFETY of the walk rests, is there.
            unsafe { a(i) }


            /// # Safety
            ///
            /// `p` is valid.
            unsafe fn r(p: *const u8) {}
            """,
        )

    def test_a_license_notice_stays_whole(self) -> None:
        notice = """
            // Derived from LMDB 0.9.24 (mdb.c), which carries this notice:
            //
            // Copyright 2011-2019 Howard Chu, Symas Corp.
            //
            // THE SOFTWARE IS PROVIDED "AS IS".

            /* The tables are of Arm Optimized Routines (MIT,
               THIRD_PARTY_NOTICES section 4). */
            const A: u8 = 1; // MIT License
            // SPDX-ID: MIT
            const B: u8 = 1; // All Rights Reserved.
            const C: u8 = 1; // Without warranty.
            """
        self.check(notice, notice)

    def test_public_documentation_stays(self) -> None:
        text = """
            //! The API.
            // Not for users.
            /// Runs.
            ///
            /** Also this. */
            pub fn run() {}
            //// A rule.
            """
        self.check(
            text,
            """
            //! The API.

            /// Runs.
            ///
            /** Also this. */
            pub fn run() {}

            """,
            public_docs=True,
        )
        self.check(text, "\n" * 6 + "pub fn run() {}\n\n")

    def test_a_file_whose_code_would_change_is_an_error(self) -> None:
        with mock.patch.object(release_source, "strip", return_value="fn b() {}\n"):
            with self.assertRaisesRegex(release_source.SourceError, "a.rs: its code would change"):
                release_source.source_of("a.rs", b"fn a() {}\n")

    def test_what_does_not_end_is_an_error(self) -> None:
        for text in ("a /* b /* c */", 'let a = "b;', 'r#"a"'):
            with self.subTest(text), self.assertRaises(release_source.SourceError):
                release_source.strip(text, False)


class Repository(unittest.TestCase):
    """A repository of FILES, for the tests below."""

    FILES: dict[str, str] = {}

    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        # Nothing of the machine's own Git settings.
        settings = {
            "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_NOSYSTEM": "1",
            **{f"GIT_{role}_NAME": "Å. Tester" for role in ("AUTHOR", "COMMITTER")},
            **{f"GIT_{role}_EMAIL": "t@example.org" for role in ("AUTHOR", "COMMITTER")},
        }
        for patch in (mock.patch.dict(os.environ, settings), mock.patch.object(release_source, "ROOT", self.root)):
            patch.start()
            self.addCleanup(patch.stop)
        for path, text in self.FILES.items():
            file = self.root / path
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(text, encoding="utf-8")
        self.git("init", "--quiet")
        self.git("add", ".")
        self.git("commit", "--quiet", "-m", "one")
        self.head = self.git("rev-parse", "HEAD")

    def git(self, *args: str) -> str:
        return subprocess.run(
            ["git", "-C", str(self.root), *args], check=True, capture_output=True, text=True
        ).stdout.strip()


class Commit(Repository):
    """The commits."""

    FILES = {
        "LOSAT/src/a.rs": "// Why.\nfn a() {}\n",
        "LOSAT/src/api/b.rs": "/// Public.\npub fn b() {} // so\n",
        "LOSAT/src/plain.rs": "fn plain() {}\n",
        "LOSAT/src/lib.rs": "//! Public.\nmod a; // so\n",
        "LOSAT/src/record.rs": "/// Public.\nmod b; // so\n",
        "LOSAT/build.rs": "/// Why.\nfn main() {}\n",
        "LOSAT/build/c.rs": "/// Why.\nfn c() {}\r\n",
        "web/adapter/src/lib.rs": "/// Public.\nmod d; // so\n",
        "LOSAT/examples/e.rs": "// For users.\nfn main() {}\n",
        "LOSAT/tests/t.rs": "// A test.\n",
        "python/src/lib.rs": "/// The docstring.\n// Why.\nfn p() {}\n",
        "README.md": "// Text.\n",
    }

    def run_main(self, *args: str) -> tuple[int, str, str]:
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = release_source.main(args)
        return code, out.getvalue().strip(), err.getvalue()

    def test_the_commit_changes_only_comments_of_the_released_rust_files(self) -> None:
        (self.root / "LOSAT/build.rs").chmod(0o755)
        self.git("commit", "--quiet", "-a", "-m", "two")
        self.head = self.git("rev-parse", "HEAD")
        code, commit, _ = self.run_main("commit")
        self.assertEqual(code, 0)
        self.assertEqual(self.git("rev-parse", f"{commit}^"), self.head)
        self.assertEqual(
            self.git("diff", "--name-only", self.head, commit).split(),
            [
                "LOSAT/build.rs",
                "LOSAT/build/c.rs",
                "LOSAT/src/a.rs",
                "LOSAT/src/api/b.rs",
                "LOSAT/src/lib.rs",
                "LOSAT/src/record.rs",
                "python/src/lib.rs",
                "web/adapter/src/lib.rs",
            ],
        )
        self.assertNotIn("mode", self.git("diff", "--summary", self.head, commit))
        self.assertEqual(self.git("show", f"{commit}:LOSAT/src/a.rs"), "fn a() {}")
        self.assertEqual(self.git("show", f"{commit}:LOSAT/src/api/b.rs"), "/// Public.\npub fn b() {}")
        self.assertEqual(self.git("show", f"{commit}:python/src/lib.rs"), "/// The docstring.\n\nfn p() {}")
        self.assertEqual(self.git("show", f"{commit}:LOSAT/build.rs"), "fn main() {}")
        for path in ("LOSAT/src/lib.rs", "LOSAT/src/record.rs", "web/adapter/src/lib.rs"):
            self.assertIn("Public.\nmod", self.git("show", f"{commit}:{path}"))
        self.assertIn(self.head, self.git("show", "-s", "--format=%B", commit))
        # The checkout is as it was.
        self.assertEqual(self.git("rev-parse", "HEAD"), self.head)
        self.assertEqual(self.git("status", "--porcelain"), "")

    def test_a_second_run_makes_the_same_commit(self) -> None:
        _, commit, _ = self.run_main("commit", self.head)
        with mock.patch.dict(os.environ, {"GIT_COMMITTER_NAME": "Other", "TZ": "Asia/Tokyo"}):
            self.assertEqual(self.run_main("commit", "HEAD")[1], commit)
            self.assertEqual(self.run_main("verify", commit)[0], 0)

    def test_the_users_git_settings_do_not_matter(self) -> None:
        # A signed commit, whose signature `git show` checks when the settings say so.
        verifier = self.root / ".git/verifier"
        verifier.write_text("#!/bin/sh\necho 'gpg: no key' >&2\nexit 1\n")
        verifier.chmod(0o755)
        header, message = self.git("cat-file", "commit", "HEAD").split("\n\n", 1)
        signature = "gpgsig -----BEGIN PGP SIGNATURE-----\n \n AAAA\n -----END PGP SIGNATURE-----"
        file = self.root / ".git/signed"
        file.write_text(f"{header}\n{signature}\n\n{message}\n", encoding="utf-8")
        signed = self.git("hash-object", "-w", "-t", "commit", str(file))
        _, commit, _ = self.run_main("commit", signed)
        for name, value in (
            ("log.showSignature", "true"),
            ("i18n.logOutputEncoding", "ISO-8859-1"),
            ("i18n.commitEncoding", "ISO-8859-1"),
            ("core.autocrlf", "input"),
        ):
            settings = {
                "GIT_CONFIG_COUNT": "2",
                "GIT_CONFIG_KEY_0": "gpg.program",
                "GIT_CONFIG_VALUE_0": str(verifier),
                "GIT_CONFIG_KEY_1": name,
                "GIT_CONFIG_VALUE_1": value,
            }
            with self.subTest(name), mock.patch.dict(os.environ, settings):
                self.assertEqual(self.run_main("commit", signed)[1], commit)

    def test_verify_refuses_any_other_commit(self) -> None:
        code, _, error = self.run_main("verify", "HEAD")
        self.assertEqual(code, 1)
        self.assertIn("0 parents", error)
        commit = release_source.release_source("HEAD")
        self.git("checkout", "--quiet", "-b", "other")
        self.git("commit", "--quiet", "--allow-empty", "-m", "other")
        merge = self.git("commit-tree", f"{commit}^{{tree}}", "-p", self.head, "-p", "HEAD", "-m", "merge")
        self.assertIn("2 parents", self.run_main("verify", merge)[2])
        (self.root / "LOSAT/src/a.rs").write_text("fn a() { b() }\n")
        self.git("commit", "--quiet", "-a", "-m", "two")
        code, _, error = self.run_main("verify", "HEAD")
        self.assertEqual(code, 1)
        self.assertIn("is not the release source of its parent", error)

    def test_a_file_that_cannot_be_read_is_named(self) -> None:
        (self.root / "LOSAT/src/a.rs").write_text("/* no end\n")
        self.git("commit", "--quiet", "-a", "-m", "two")
        code, _, error = self.run_main("commit")
        self.assertEqual(code, 1)
        self.assertIn("LOSAT/src/a.rs: a block comment does not end", error)

    def test_an_unknown_commit(self) -> None:
        code, _, error = self.run_main("commit", "no-such-branch")
        self.assertEqual(code, 1)
        self.assertIn("git rev-parse", error)


class TagCheck(Repository):
    """release_tag_source.sh, in a clone as shallow as a workflow's checkout."""

    FILES = {
        "LOSAT/src/a.rs": "// Why.\nfn a() {}\n",
        ".github/w.yml": "a: 1\n",
        **{
            path: (ROOT / path).read_text(encoding="utf-8")
            for path in ("scripts/release_source.py", ".github/scripts/release_tag_source.sh")
        },
    }

    def check_tag(self, commit: str, uploads: str) -> tuple[int, str]:
        with tempfile.TemporaryDirectory() as directory:
            self.git("branch", "--force", "run", commit)
            clone = ["git", "clone", "--quiet", "--depth=1", "--branch=run", f"file://{self.root}", directory]
            subprocess.run(clone, check=True, capture_output=True)
            done = subprocess.run(
                ["bash", "../.github/scripts/release_tag_source.sh", "1.2.3", uploads],
                cwd=Path(directory) / "LOSAT",
                capture_output=True,
                text=True,
            )
            return done.returncode, done.stdout

    def test_a_run_on_the_tag_of_a_release_source_passes(self) -> None:
        commit = release_source.release_source("HEAD")
        self.git("tag", "-a", "v1.2.3", "-m", "one", commit)
        code, output = self.check_tag(commit, "true")
        self.assertEqual((code, output), (0, f"The source of this run is the tag v1.2.3 ({commit}).\n"))
        # The commented commit is another source.
        code, output = self.check_tag("HEAD", "true")
        self.assertEqual(code, 1)
        self.assertIn("is not the source of the tag v1.2.3", output)
        # A second tag, after a fix under .github/ only.
        (self.root / ".github/w.yml").write_text("a: 2\n")
        self.git("commit", "--quiet", "-a", "-m", "two")
        self.assertEqual(self.check_tag(release_source.release_source("HEAD"), "true")[0], 0)

    def test_a_tag_on_any_other_commit_is_refused(self) -> None:
        self.assertIn("::error::there is no tag v1.2.3", self.check_tag("HEAD", "true")[1])
        self.git("tag", "-a", "v1.2.3", "-m", "one")
        code, output = self.check_tag("HEAD", "true")
        self.assertEqual(code, 1)
        self.assertIn("::error::the tag v1.2.3 is not on a release source", output)
        code, output = self.check_tag("HEAD", "false")
        self.assertEqual(code, 0)
        self.assertIn("::notice::rehearsal: the tag v1.2.3 is not on a release source", output)


if __name__ == "__main__":
    unittest.main()
