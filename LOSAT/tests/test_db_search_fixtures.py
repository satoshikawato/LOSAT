#!/usr/bin/env python3
"""Tests for db_search_fixtures.py's limits on the runs it starts, its expectation of a run that fails a write and
its reader's rule on comment lines (no LOSAT binary is run).

No NCBI counterpart: the harness's process settings, not ported behavior."""
from __future__ import annotations

import argparse
import os
import resource
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest import mock

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))

import db_search_fixtures  # noqa: E402


def soft_core_zero() -> None:
    """The shell's default: soft RLIMIT_CORE 0, under which a piped `core_pattern` still gets the core."""
    _, hard = resource.getrlimit(resource.RLIMIT_CORE)
    resource.setrlimit(resource.RLIMIT_CORE, (0, hard))


@unittest.skipUnless(sys.platform.startswith("linux"), "the device rows and the core limit's rule are Linux's")
class NoCoreDumpTests(unittest.TestCase):
    def test_a_run_of_check_has_the_core_limit_of_one_byte(self):
        # The first row on the full device, as db.device.rps.q40outfull.6 (line PS item PS-RPSFULL): `check`
        # starts LOSAT, here a stand-in that writes its soft core limit beside itself.
        row = next(row for row in db_search_fixtures.read_manifest()[1]
                   if db_search_fixtures.device_mode(row) == "out-full")
        with tempfile.TemporaryDirectory(prefix="db_search_core_") as directory:
            losat = Path(directory) / "losat"
            losat.write_text(f"#!{sys.executable} -I\n" + textwrap.dedent("""\
                import resource
                from pathlib import Path
                Path(__file__).with_name("limit").write_text(str(resource.getrlimit(resource.RLIMIT_CORE)[0]))
                """))
            losat.chmod(0o755)
            subprocess.run([sys.executable, "-I", str(TESTS / "db_search_fixtures.py"), "check", "--losat",
                            str(losat), "--only", row["row_id"]], capture_output=True, timeout=300,
                           preexec_fn=soft_core_zero)
            self.assertEqual((Path(directory) / "limit").read_text(), "1")

    def test_an_abort_under_the_limit_dumps_no_core(self):
        # The child process sets the limit as `main` does and aborts: the wait status has no core.
        script = textwrap.dedent("""\
            import os, sys
            sys.path.insert(0, sys.argv[1])
            import db_search_fixtures
            db_search_fixtures.no_core_dumps()
            pid = os.fork()
            if pid == 0:
                os.abort()
            _, status = os.waitpid(pid, 0)
            print(os.WIFSIGNALED(status), os.WTERMSIG(status), os.WCOREDUMP(status))
            """)
        run = subprocess.run([sys.executable, "-I", "-c", script, str(TESTS)], capture_output=True, text=True,
                             timeout=60, preexec_fn=soft_core_zero)
        self.assertEqual(run.stdout, "True 6 False\n", run.stderr)


class ValgrindLimitTests(unittest.TestCase):
    """`freeze --valgrind` gives each run under the valgrind command the limit `VALGRIND_TIMEOUT`: memcheck's run of
    db.x4b.tmask.hard.cbs0.6 took about 599 s on a loaded host, at `TIMEOUT` (line RL4, 2026-12-17). The runs of
    rows that stay native keep `TIMEOUT`."""

    @staticmethod
    def branch(row: dict[str, str]) -> str:
        """The run that `ncbi_row_run` starts for `row`: an RPS database, files, PSSM files, a device, a search."""
        d = db_search_fixtures
        if d.rps_cell(row["db"]) is not None:
            return "rps"
        if d.xinclude.wants_files(row):
            return "files"
        if d.xinclude.wants_pssm(row):
            return "pssm"
        mode = d.device_mode(row)
        return mode.split("=")[0] if mode else "search"

    def test_each_run_under_the_valgrind_command_has_the_valgrind_limit(self):
        d = db_search_fixtures
        # One row of each kind of run, frozen under valgrind or natively, from the committed manifest.
        picked = {}
        for row in d.read_manifest()[1]:
            if row["kind"] == "ncbi" and not d.near_row_id(row) and d.copies_cell(row) is None \
                    and not d.thread_counts(row["row_id"]):
                picked.setdefault((d.under_valgrind(row), self.branch(row)), dict(row))
        self.assertLessEqual({"search", "pssm", "rps", "fsize", "out-full"},
                             {branch for valgrind, branch in picked if valgrind})
        runs = []

        def run(command, **kw):
            runs.append((command[0], kw.get("timeout")))
            return subprocess.CompletedProcess(command, 0, b"", b"")

        args = argparse.Namespace(ncbi_bin="/ncbi/bin", program="", only="",
                                  valgrind="valgrind -q --log-file=/dev/null")
        with tempfile.TemporaryDirectory(prefix="db_search_valgrind_") as name, \
                mock.patch.object(d, "read_manifest", return_value=({}, list(picked.values()))), \
                mock.patch.object(d, "FROZEN", Path(name)), mock.patch.object(d, "write_freeze"), \
                mock.patch.object(d, "write_manifest"), mock.patch.object(d.subprocess, "run", run):
            d.freeze(args)
        under = [timeout for program, timeout in runs if program == "valgrind"]
        native = [timeout for program, timeout in runs if program != "valgrind"]
        self.assertEqual(len(under), sum(1 for valgrind, _ in picked if valgrind))
        self.assertEqual(len(native), sum(1 for valgrind, _ in picked if not valgrind))
        self.assertEqual(set(under), {d.VALGRIND_TIMEOUT})
        self.assertEqual(set(native), {d.TIMEOUT})
        self.assertGreaterEqual(d.VALGRIND_TIMEOUT, 4 * 599)


class LosatEndTests(unittest.TestCase):
    """The end of LOSAT's run of a row whose NCBI run ends with exit status 0 after a failed write (`losat_end`):
    ` | losat-write-failure` and ` | losat-file-write-failure` (an `-out_pssm` file that cannot be opened)."""

    ROW = {"row_id": "db.ps.asn.nodir.7", "kind": "ncbi",
           "covers": "PS3; a file that cannot be opened | losat-file-write-failure"}
    POST = b"Error: (802.5) [psiblast] CObjectOStream: error at byte 4093: stack is empty: write fault\n"

    def test_a_pssm_file_that_cannot_be_written_ends_with_the_write_failure(self):
        end = db_search_fixtures.losat_end
        self.assertTrue(db_search_fixtures.losat_file_write_failure(self.ROW))
        self.assertEqual(end(self.ROW, 0, b"report", self.POST),
                         (6, b"report", self.POST + b"BLAST failed to write output\n", None))
        # The flag is a part after the first ` | `, as `losat-write-failure`.
        self.assertFalse(db_search_fixtures.losat_file_write_failure({"covers": "losat-file-write-failure"}))
        # NCBI's run ending other than 0 is a problem of the row.
        rc, _, err, problem = end(self.ROW, 255, b"report", self.POST)
        self.assertEqual((rc, err), (255, self.POST))
        self.assertEqual(problem, "losat-file-write-failure, but NCBI's exit status is 255, not 0")

    def test_the_report_write_failure_and_unflagged_rows_keep_their_ends(self):
        end = db_search_fixtures.losat_end
        device = {"covers": "T6a | device: fsize=10 | losat-write-failure"}
        self.assertEqual(end(device, 0, b"out", b"err"), (6, b"out", b"errBLAST failed to write output\n", None))
        muted = {"covers": "f33 | losat-write-failure"}
        self.assertEqual(end(muted, 0, b"out", b"err"), (6, b"out", b"err\n", None))
        self.assertEqual(end({"covers": "PS3"}, 0, b"out", b"err"), (0, b"out", b"err", None))


class ManifestCommentTests(unittest.TestCase):
    """`read_manifest` refuses a comment line after a file's header line: `write_manifest` writes every comment line
    before the header, so a freeze would move it (tblastx.x76.tsv, 2026-12-09 to 2026-12-17)."""

    def manifest(self, directory: Path, lines: list[str]) -> None:
        header = "\t".join(db_search_fixtures.COLUMNS)
        row = "\t".join(["db.cm.t.6", "blastp", "ncbi"] + [""] * (len(db_search_fixtures.COLUMNS) - 3))
        for program in db_search_fixtures.PROGRAMS:
            (directory / f"{program}.tsv").write_text(f"{header}\n")
        text = {"#": "# Rows db.cm.*: a comment", "H": header, "R": row}
        (directory / "blastp.tsv").write_text("\n".join(text[line] for line in lines) + "\n")

    def test_a_comment_line_after_the_header_is_refused_with_its_place(self):
        with tempfile.TemporaryDirectory(prefix="db_search_manifest_") as name:
            directory = Path(name)
            with mock.patch.object(db_search_fixtures, "MANIFEST", directory):
                self.manifest(directory, ["#", "H", "R"])
                comments, rows = db_search_fixtures.read_manifest()
                self.assertEqual((comments["blastp.tsv"], [row["row_id"] for row in rows]),
                                 (["# Rows db.cm.*: a comment"], ["db.cm.t.6"]))
                for lines, number in ((["#", "H", "#", "R"], 3), (["H", "R", "#"], 3), (["H", "#"], 2)):
                    self.manifest(directory, lines)
                    with self.assertRaises(SystemExit) as caught:
                        db_search_fixtures.read_manifest()
                    self.assertEqual(str(caught.exception),
                                     f"blastp.tsv:{number}: a comment line after the header line (comment lines go "
                                     "before the header, where write_manifest writes them)")

    def test_the_committed_files_keep_their_comment_lines_before_the_header(self):
        comments, rows = db_search_fixtures.read_manifest()
        self.assertTrue(rows)
        self.assertTrue(any(comments.values()))


if __name__ == "__main__":
    unittest.main()
