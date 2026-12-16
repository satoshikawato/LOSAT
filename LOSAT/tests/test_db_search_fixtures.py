#!/usr/bin/env python3
"""Tests for db_search_fixtures.py's limits on the runs it starts and its expectation of a run that fails a write
(no LOSAT binary is run).

No NCBI counterpart: the harness's process settings, not ported behavior."""
from __future__ import annotations

import os
import resource
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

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


if __name__ == "__main__":
    unittest.main()
