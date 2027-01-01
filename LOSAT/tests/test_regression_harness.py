#!/usr/bin/env python3
"""Tests for regression_harness.py (the shared `freeze` and `check` of the frozen-output fixture sets). NCBI and
LOSAT are one stand-in shell script: no NCBI or LOSAT binary runs."""
from __future__ import annotations

import contextlib
import io
import os
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import regression_harness as harness  # noqa: E402

# One script for both programs (LOSAT when STAND_IN_LOSAT is set: its first argument is the program). It logs
# one line per run to $LOG (not `-version`), prints the case's variable and its first two arguments, warns in
# its program's wording, and BREAK (a case's `env`) makes LOSAT's run differ: another status, a last line more, no output,
# or another warning; NOWARN silences the warning, EXITCODE sets NCBI's status. `-version` prints two lines
# and the usage report variable.
STAND_IN = """#!/bin/sh
if [ "$1" = -version ]; then echo "prog: 1.0 $BLAST_USAGE_REPORT"; echo " Package: p"; exit 0; fi
word=BLAST; code=${EXITCODE:-3}
echo "$(basename $0) usage=$BLAST_USAGE_REPORT other=$OTHER foo=$LOSAT_FOO $*" >> "$LOG"
if [ -n "$STAND_IN_LOSAT" ]; then shift; word=LOSAT; fi
out="out:$CASE_VAR:$1 $2"; warning="$word query/options error: bad"
if [ -n "$STAND_IN_LOSAT" ]; then
  case "$BREAK" in status) code=4;; last) out="$out
more";; none) out="";; warning) warning="other";; esac
fi
[ -n "$out" ] && echo "$out"
[ -z "$NOWARN" ] && echo "$warning" >&2
exit $code
"""


def script(directory: Path, name: str) -> Path:
    path = directory / name
    path.write_text(STAND_IN)
    path.chmod(0o755)
    return path


@unittest.skipUnless(os.name == "posix", "the stand-in is a shell script")
class HarnessTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.log = self.dir / "log"
        self.prepared = 0
        self.prog = script(self.dir, "prog")
        home = self.dir / "home"
        home.mkdir()
        # the caller: the usage report on, a LOSAT_ variable set, no variable or ~/.ncbirc that freeze refuses
        env = {k: v for k, v in os.environ.items() if k not in harness.REPORT_ENV}
        patch = unittest.mock.patch.dict(os.environ, env | {"HOME": str(home), "BLAST_USAGE_REPORT": "true",
                                                           "LOSAT_FOO": "1", "LOG": str(self.log)}, clear=True)
        patch.start()
        self.addCleanup(patch.stop)

    def prepare(self) -> None:
        self.prepared += 1

    def fixture_set(self, cases, **kwargs) -> harness.FixtureSet:
        return harness.FixtureSet(title="TEST outputs", script="test_fixtures.py", fixtures=self.dir / "fixtures",
                                  cases=cases, program=kwargs.pop("program", "prog"), prepare=self.prepare, **kwargs)

    def freeze(self, fs, oracle=None, only=None) -> list[str]:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(harness.freeze(fs, oracle or self.prog, only), 0)
        return out.getvalue().splitlines()

    def check(self, fs, **kwargs) -> tuple[int, list[str]]:
        out = io.StringIO()
        with unittest.mock.patch.dict(os.environ, {"STAND_IN_LOSAT": "1"}), contextlib.redirect_stdout(out):
            code = harness.check(fs, self.prog, kwargs.pop("jobs", 2), **kwargs)
        return code, out.getvalue().splitlines()

    def runs(self) -> list[str]:
        return self.log.read_text().splitlines() if self.log.exists() else []

    def cases(self):
        return [("a", "-x 1", "", "CASE_VAR=v", ""),
                ("b", "-x 2", "-num_threads 2", "BLAST_USAGE_REPORT=0 CASE_VAR=w", ""),
                ("c", "-x 3", "", "CASE_VAR=v", "CASE_VAR=v OTHER=o"),  # NCBI's configuration differs
                ("d.merged", "-x 4", "", "", ""),
                ("e", "-x 5", "", "", ""),
                ("x_status", "-x 6", "", "BREAK=status", ""), ("x_last", "-x 7", "", "BREAK=last", ""),
                ("x_none", "-x 8", "", "BREAK=none", ""), ("x_warning", "-x 9", "", "BREAK=warning", ""),
                ("x_frozen", "-x 10", "", "", "")]

    def test_freeze_then_check(self):
        fs = self.fixture_set(self.cases(), oracle_argv={"e": "-x 5 -nearest"})
        lines = self.freeze(fs)
        self.assertEqual(lines[0], "a\texit 3\t1 lines\t" + str(len("BLAST query/options error: bad\n")) + " stderr bytes")
        self.assertEqual(self.prepared, 1)
        fixtures = fs.fixtures
        self.assertEqual((fixtures / "a.out").read_bytes(), b"out:v:-x 1\n")
        self.assertEqual((fixtures / "d.merged.out").read_bytes(), b"out::-x 4\nBLAST query/options error: bad\n")
        self.assertFalse((fixtures / "d.merged.err").exists())
        manifest = fs.manifest.read_text().splitlines()
        self.assertEqual(manifest[0], "# Frozen TEST outputs of prog: 1.0 false;  Package: p "
                                      "(comparison oracle only; see test_fixtures.py).")
        self.assertEqual(manifest[1], "# Run from LOSAT/: env <env> prog <argv> (LOSAT: losat prog <argv> <losat_extra>). "
                                      "Written by `freeze`; do not edit.")
        rows = {row["case_id"]: row for row in harness.read_manifest(fs.manifest)}
        self.assertEqual((rows["e"]["argv"], rows["e"]["exit"], rows["b"]["env"], rows["c"]["oracle_env"]),
                         ("-x 5", "3", "BLAST_USAGE_REPORT=0 CASE_VAR=w", "CASE_VAR=v OTHER=o"))
        # NCBI's runs: the usage report off whatever the caller or a case says, the
        # oracle's environment and arguments, and no LOSAT_ variable
        ncbi = self.runs()
        self.assertEqual(len(ncbi), len(self.cases()))
        self.assertTrue(all(" usage=false " in line and " foo= " in line for line in ncbi), ncbi)
        self.assertIn("prog usage=false other=o foo= -x 3", ncbi)
        self.assertIn("prog usage=false other= foo= -x 5 -nearest", ncbi)
        # LOSAT's runs: the good cases are the same; frozen bytes are in NCBI's words, LOSAT's are its own
        self.log.unlink()
        out = self.dir / "check.tsv"
        code, lines = self.check(fs, only="a,b,c,d,e", out=str(out), threads=3)
        self.assertEqual((code, lines), (0, ["a\tsame", "b\tsame", "c\tsame", "d.merged\tsame", "e\tsame",
                                             "5 cases, 0 differ"]))
        self.assertEqual(out.read_text(), "case_id\tresult\n" + "\n".join(lines[:-1]) + "\n")
        self.assertEqual(self.prepared, 2)
        losat = sorted(self.runs())
        self.assertEqual(len(losat), 5)
        self.assertIn("prog usage=0 other= foo= prog -x 2 -num_threads 2", losat)  # the case's own; no threads added
        self.assertIn("prog usage=true other= foo= prog -x 1 -num_threads 3", losat)
        self.assertIn("prog usage=true other= foo= prog -x 5 -num_threads 3", losat)  # LOSAT gets argv, not NCBI's

    def test_each_kind_of_difference(self):
        fs = self.fixture_set(self.cases())
        self.freeze(fs)
        (fs.fixtures / "x_frozen.out").write_bytes((fs.fixtures / "x_frozen.out").read_bytes() + b"more\n")
        code, lines = self.check(fs, only="x_")
        self.assertEqual(code, 1)
        self.assertEqual(dict(line.split("\t", 1) for line in lines[:-1]), {
            "x_status": "exit 4, expected 3",
            "x_last": "stdout differs (expected 1 lines, got 2; first difference at line 2)",
            "x_none": "stdout differs (expected 1 lines, got 0; first difference at line 1)",
            "x_warning": "stderr differs: b'other\\n'",
            "x_frozen": "frozen stdout file does not match the manifest; "
                        "stdout differs (expected 2 lines, got 1; first difference at line 2)"})
        self.assertEqual(lines[-1], "5 cases, 5 differ")

    def test_freeze_only_reruns_the_cases_of_the_prefixes(self):
        fs = self.fixture_set(self.cases())
        self.freeze(fs)
        self.log.unlink()
        self.assertTrue((fs.fixtures / "e.err").exists())
        with unittest.mock.patch.dict(os.environ, {"EXITCODE": "4", "NOWARN": "1"}):
            self.assertEqual(len(self.freeze(fs, only="x_s,e")), 2)
        # a rerun without a warning removes the file of the warning
        self.assertFalse((fs.fixtures / "e.err").exists())
        self.assertTrue((fs.fixtures / "a.err").exists())
        self.assertEqual(len(self.runs()), 2)
        exits = {row["case_id"]: row["exit"] for row in harness.read_manifest(fs.manifest)}
        self.assertEqual([k for k, v in exits.items() if v == "4"], ["e", "x_status"])
        self.assertEqual(len(exits), len(self.cases()))

    def test_an_unmatched_prefix_stops_before_anything_runs(self):
        fs = self.fixture_set(self.cases())
        self.freeze(fs)
        self.log.unlink()
        manifest, out = fs.manifest.read_text(), self.dir / "none.tsv"
        for only, prefix in (("a,typo", "'typo'"), ("a,", "''"), (",a", "''")):
            with self.subTest(only=only), self.assertRaises(SystemExit) as caught:
                self.check(fs, only=only, out=str(out))
            self.assertIn(prefix, str(caught.exception))
            with self.subTest(only=only, action="freeze"), self.assertRaises(SystemExit) as caught:
                self.freeze(fs, only=only)
            self.assertIn(prefix, str(caught.exception))
        self.assertEqual((self.prepared, self.runs(), out.exists(), fs.manifest.read_text()), (1, [], False, manifest))
        # the same in a freeze that has no files yet, and with a ~/.ncbirc that would refuse it
        fresh = self.fixture_set(self.cases())
        fresh = harness.FixtureSet(**{**fresh.__dict__, "fixtures": self.dir / "fresh"})
        with self.assertRaises(SystemExit) as caught:
            self.freeze(fresh, only="typo")
        self.assertFalse((self.dir / "fresh").exists())
        self.assertEqual((self.prepared, self.runs()), (1, []))

    def test_freeze_refuses_a_report_variable_or_ncbirc(self):
        fs = self.fixture_set(self.cases())
        with unittest.mock.patch.dict(os.environ, {"BATCH_SIZE": "5"}), self.assertRaises(SystemExit):
            self.freeze(fs)
        (Path(os.environ["HOME"]) / ".ncbirc").write_text("")
        with self.assertRaises(SystemExit):
            self.freeze(fs)
        self.assertEqual((fs.fixtures.exists(), self.prepared, self.runs()), (False, 0, []))

    def test_programs_of_a_directory(self):
        bin_dir = self.dir / "bin"
        bin_dir.mkdir()
        for name in ("blastn", "prog", "other"):
            script(bin_dir, name)
        fs = self.fixture_set([("a", "prog -x 1", "", "", ""), ("b", "other -x 2", "", "", "")], program="")
        self.assertEqual(fs.oracle_option, "--bin-dir")
        self.freeze(fs, bin_dir)
        self.assertEqual([line.split()[0] for line in self.runs()], ["prog", "other"])
        self.assertIn("env <env> <argv> (LOSAT: losat <argv> <losat_extra>)", fs.manifest.read_text().splitlines()[1])
        self.log.unlink()
        self.assertEqual(self.check(fs)[1], ["a\tsame", "b\tsame", "2 cases, 0 differ"])
        self.assertEqual(sorted(self.runs()), ["prog usage=true other= foo= other -x 2",
                                               "prog usage=true other= foo= prog -x 1"])

    def test_the_environment_of_a_run(self):
        # the variables that change NCBI's report or LOSAT's switches are dropped, LOSAT_X_REACH and a case's own stay
        env = {"BATCH_SIZE": "5", "CHUNK_SIZE": "6", "LOSAT_FOO": "1", "RAYON_NUM_THREADS": "3", "LOSAT_X_REACH": "r"}
        with unittest.mock.patch.dict(os.environ, env):
            result = harness.run_case("sh", [], "x", "-c 'echo $BATCH_SIZE.$CHUNK_SIZE.$LOSAT_FOO.$RAYON_NUM_THREADS."
                                      "$LOSAT_X_REACH.$A'", "A=1")
        self.assertEqual(result.stdout, b"....r.1\n")


if __name__ == "__main__":
    unittest.main()
