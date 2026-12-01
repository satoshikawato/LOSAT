#!/usr/bin/env python3
"""Tests for db_search_fixtures.py's limits on the runs it starts and its judgment of a library run (no LOSAT
binary is run).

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


class LibraryRefusalTests(unittest.TestCase):
    """An `ncbi` row with a `library-expect: ` text (line WQA, D48: an `-out_pssm` file that cannot be written)."""

    ROW = {"row_id": "db.ps.asn.nodir.7", "kind": "ncbi",
           "covers": "PS3; a file that cannot be opened | library-expect: a -out_pssm file that cannot be written"}

    @staticmethod
    def run_of(rc: int, stdout: bytes, stderr: bytes) -> subprocess.CompletedProcess:
        return subprocess.CompletedProcess([], rc, stdout, stderr)

    def test_the_text_is_an_ncbi_row_s_alone(self):
        self.assertEqual(db_search_fixtures.library_expect(self.ROW), "a -out_pssm file that cannot be written")
        self.assertIsNone(db_search_fixtures.library_expect({**self.ROW, "covers": "PS3"}))
        self.assertIsNone(db_search_fixtures.library_expect({**self.ROW, "kind": "losat-rejection"}))

    def test_the_library_s_refusal_after_ncbi_s_standard_output_is_the_row_s(self):
        refusal = b"LOSAT error: a -out_pssm file that cannot be written (p.asn: No such file or directory)\n"
        check = db_search_fixtures.library_refusal
        self.assertEqual(check(self.ROW, self.run_of(1, b"report", refusal), b"report", []), ("rejection", ""))
        # NCBI's end (status 0 with its post), other bytes before it, another message or a file left are not.
        status, detail = check(self.ROW, self.run_of(0, b"report", b"Error: (802.5)\n"), b"report", [])
        self.assertEqual(status, "differs")
        self.assertIn("exit 0, expected a failure", detail)
        self.assertIn("stderr lacks", detail)
        self.assertIn("stdout", check(self.ROW, self.run_of(1, b"repor", refusal), b"report", [])[1])
        self.assertIn("wrote ['p.asn']", check(self.ROW, self.run_of(1, b"report", refusal), b"report",
                                               ["p.asn"])[1])


if __name__ == "__main__":
    unittest.main()
