#!/usr/bin/env python3
"""Tests for regression_harness.py (the shared `freeze` and `check` of the frozen-output fixture sets). The
NCBI program and LOSAT are stand-in shell scripts: no NCBI or LOSAT binary runs."""
from __future__ import annotations

import contextlib
import csv
import io
import os
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import regression_harness as harness  # noqa: E402

# Prints the usage report variable of its run, warns on standard error and exits 3; `-version` prints two lines.
NCBI = """#!/bin/sh
if [ "$1" = -version ]; then echo "prog: 1.0 $BLAST_USAGE_REPORT"; echo " Package: p"; exit 0; fi
printf 'out:%s:%s\\n' "$BLAST_USAGE_REPORT" "$*"
echo warn >&2
exit 3
"""
# Prints its arguments (`program argv extra`) and the value of CASE_VAR.
LOSAT = """#!/bin/sh
printf 'args:%s var:%s\\n' "$*" "$CASE_VAR"
exit 0
"""


def script(directory: Path, name: str, text: str) -> Path:
    path = directory / name
    path.write_text(text)
    path.chmod(0o755)
    return path


@unittest.skipUnless(os.name == "posix", "the stand-in programs are shell scripts")
class HarnessTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        self.fixtures = self.dir / "fixtures"
        self.home = self.dir / "home"
        self.home.mkdir()
        # the freeze commands refuse to run with these set or with a ~/.ncbirc
        env = {k: v for k, v in os.environ.items() if k not in harness.REPORT_ENV}
        patch = unittest.mock.patch.dict(os.environ, env | {"HOME": str(self.home), "BLAST_USAGE_REPORT": "true"},
                                         clear=True)
        patch.start()
        self.addCleanup(patch.stop)

    def fixture_set(self, cases, **kwargs) -> harness.FixtureSet:
        return harness.FixtureSet(title="TEST outputs", script="test_fixtures.py", fixtures=self.fixtures,
                                  manifest=self.fixtures / "manifest.tsv", cases=cases, **kwargs)

    def freeze(self, fs, oracle, only=None) -> str:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(harness.freeze(fs, oracle, only), 0)
        return out.getvalue()

    def check(self, fs, losat, **kwargs) -> tuple[int, list[str]]:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = harness.check(fs, losat, kwargs.pop("jobs", 2), **kwargs)
        return code, out.getvalue().splitlines()

    def test_every_ncbi_run_has_the_usage_report_off(self):
        ncbi = script(self.dir, "prog", NCBI)
        # A case may name the variable (ncbirc.harmless_fmt0 does with 0): NCBI's run has it off all the same.
        cases = [("a", "-x 1", "", "", ""), ("b", "-x 2", "", "BLAST_USAGE_REPORT=0", ""),
                 ("c", "-x 3", "", "", "BLAST_USAGE_REPORT=true")]
        text = self.freeze(self.fixture_set(cases, program="prog"), ncbi)
        self.assertEqual(text.splitlines()[0], "a\texit 3\t1 lines\t5 stderr bytes")
        for case_id, number in (("a", 1), ("b", 2), ("c", 3)):
            self.assertEqual((self.fixtures / f"{case_id}.out").read_bytes(), f"out:false:-x {number}\n".encode())
        # the version line comes from a run with it off too
        header = (self.fixtures / "manifest.tsv").read_text().splitlines()
        self.assertEqual(header[0], "# Frozen TEST outputs of prog: 1.0 false;  Package: p "
                                    "(comparison oracle only; see test_fixtures.py).")
        self.assertEqual(header[1], "# Run from LOSAT/: env <env> prog <argv> (LOSAT: losat prog <argv> <losat_extra>). "
                                    "Written by `freeze`; do not edit.")
        self.assertEqual(header[2].split("\t"), harness.FIELDS)

    def test_oracle_argv_and_an_empty_stderr_file(self):
        ncbi = script(self.dir, "prog", NCBI)
        fs = self.fixture_set([("a", "-x 1", "", "", "")], program="prog", oracle_argv={"a": "-y 9"})
        self.fixtures.mkdir()
        (self.fixtures / "a.err").write_bytes(b"old")
        self.freeze(fs, ncbi)
        self.assertEqual((self.fixtures / "a.out").read_bytes(), b"out:false:-y 9\n")
        self.assertEqual((self.fixtures / "a.err").read_bytes(), b"warn\n")
        row = harness.read_manifest(fs.manifest)[0]
        self.assertEqual(row["argv"], "-x 1")  # the manifest keeps LOSAT's arguments
        script(self.dir, "prog", NCBI.replace("echo warn >&2\n", ""))
        self.freeze(fs, ncbi)
        self.assertFalse((self.fixtures / "a.err").exists())
        self.assertEqual(harness.read_manifest(fs.manifest)[0]["stderr_sha256"], "")

    def test_merged_case_has_stderr_in_stdout(self):
        ncbi = script(self.dir, "prog", NCBI)
        fs = self.fixture_set([("m.merged", "-x 1", "", "", "")], program="prog")
        self.freeze(fs, ncbi)
        self.assertEqual((self.fixtures / "m.merged.out").read_bytes(), b"out:false:-x 1\nwarn\n")
        self.assertFalse((self.fixtures / "m.merged.err").exists())

    def test_programs_of_a_directory(self):
        bin_dir = self.dir / "bin"
        bin_dir.mkdir()
        for name in ("blastn", "blastp"):
            script(bin_dir, name, NCBI)
        fs = self.fixture_set([("a", "blastp -x 1", "", "", ""), ("b", "blastn -x 2", "", "", "")],
                              oracle_option="--bin-dir")
        self.freeze(fs, bin_dir)
        self.assertEqual((self.fixtures / "b.out").read_bytes(), b"out:false:-x 2\n")
        lines = fs.manifest.read_text().splitlines()
        self.assertIn("(LOSAT: losat <argv> <losat_extra>)", lines[1])
        self.assertIn("env <env> <argv> (", lines[1])

    def test_freeze_only_keeps_the_other_rows(self):
        ncbi = script(self.dir, "prog", NCBI)
        cases = [("p.a", "-x 1", "", "", ""), ("q.b", "-x 2", "", "", "")]
        fs = self.fixture_set(cases, program="prog")
        self.freeze(fs, ncbi)
        before = fs.manifest.read_text()
        script(self.dir, "prog", NCBI.replace("exit 3", "exit 4"))
        text = self.freeze(fs, ncbi, "q.,zzz")
        self.assertEqual(text.splitlines(), ["q.b\texit 4\t1 lines\t5 stderr bytes"])
        rows = {row["case_id"]: row["exit"] for row in harness.read_manifest(fs.manifest)}
        self.assertEqual(rows, {"p.a": "3", "q.b": "4"})
        # no case of the prefix: nothing runs and every row stays
        self.assertEqual(self.freeze(fs, ncbi, "nothing"), "")
        self.assertEqual(sorted(row["case_id"] for row in harness.read_manifest(fs.manifest)), ["p.a", "q.b"])
        self.assertNotEqual(before, fs.manifest.read_text())

    def test_freeze_refuses_a_report_variable_or_ncbirc(self):
        ncbi = script(self.dir, "prog", NCBI)
        fs = self.fixture_set([("a", "-x 1", "", "", "")], program="prog")
        with unittest.mock.patch.dict(os.environ, {"BATCH_SIZE": "5"}), self.assertRaises(SystemExit):
            harness.freeze(fs, ncbi)
        (self.home / ".ncbirc").write_text("")
        with self.assertRaises(SystemExit):
            harness.freeze(fs, ncbi)
        self.assertFalse(self.fixtures.exists())

    def write_manifest(self, fs, rows) -> None:
        with open(fs.manifest, "w", newline="") as handle:
            handle.write("# header\n")
            writer = csv.DictWriter(handle, fieldnames=harness.FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    def frozen(self, cases):
        """A fixture set of `cases` whose frozen files are what the LOSAT stand-in prints for each case."""
        losat = script(self.dir, "losat", LOSAT)
        self.fixtures.mkdir()
        fs = self.fixture_set(cases, program="prog")
        rows = []
        for case_id, argv, extra, env, _ in cases:
            out = f"args:{' '.join(x for x in ('prog', argv, extra) if x)} var:{env.partition('=')[2]}\n".encode()
            (self.fixtures / f"{case_id}.out").write_bytes(out)
            rows.append({"case_id": case_id, "argv": argv, "losat_extra": extra, "exit": "0",
                         "stdout_sha256": harness.sha256(out), "stdout_bytes": str(len(out)), "stderr_sha256": "",
                         "env": env, "oracle_env": ""})
        self.write_manifest(fs, rows)
        return fs, losat

    def test_a_case_that_is_the_same(self):
        fs, losat = self.frozen([("a", "-x 1", "", "CASE_VAR=v", "")])
        code, lines = self.check(fs, losat)
        self.assertEqual((code, lines), (0, ["a\tsame", "1 cases, 0 differ"]))

    def test_each_kind_of_difference(self):
        cases = [(name, f"-x {n}", "", "", "") for n, name in enumerate("seofw", 1)]
        fs, losat = self.frozen(cases)
        rows = harness.read_manifest(fs.manifest)
        by_id = {row["case_id"]: row for row in rows}
        # s: two lines frozen, one printed; o: three frozen lines, the first differs
        for case_id, data in (("s", b"args:prog -x 1 var:\nmore\n"), ("o", b"first\nsecond\nthird\n")):
            (self.fixtures / f"{case_id}.out").write_bytes(data)
            by_id[case_id]["stdout_sha256"] = harness.sha256(data)
        by_id["e"]["exit"] = "7"
        (self.fixtures / "w.err").write_bytes(b"warning\n")
        self.write_manifest(fs, rows)
        # f: the frozen stdout file is not the one of the manifest
        (self.fixtures / "f.out").write_bytes((self.fixtures / "f.out").read_bytes() + b"x")
        out = self.dir / "check.tsv"
        code, lines = self.check(fs, losat, out=str(out))
        verdicts = dict(line.split("\t", 1) for line in lines[:-1])
        self.assertEqual(code, 1)
        self.assertEqual(lines[-1], "5 cases, 5 differ")
        self.assertEqual(verdicts["s"], "stdout differs (expected 2 lines, got 1; first difference at line 2)")
        self.assertEqual(verdicts["e"], "exit 0, expected 7")
        self.assertEqual(verdicts["o"], "stdout differs (expected 3 lines, got 1; first difference at line 1)")
        self.assertEqual(verdicts["f"], "frozen stdout file does not match the manifest; "
                                        "stdout differs (expected 1 lines, got 1; first difference at line 2)")
        self.assertEqual(verdicts["w"], "stderr differs: b''")
        self.assertEqual(out.read_text(), "case_id\tresult\n" + "\n".join(lines[:-1]) + "\n")

    def test_only_and_no_match(self):
        fs, losat = self.frozen([("p.a", "-x 1", "", "", ""), ("q.b", "-x 2", "", "", "")])
        self.assertEqual(self.check(fs, losat, only="q.")[1], ["q.b\tsame", "1 cases, 0 differ"])
        self.assertEqual(self.check(fs, losat, only="zz,p.")[1], ["p.a\tsame", "1 cases, 0 differ"])
        out = self.dir / "none.tsv"
        code, lines = self.check(fs, losat, only="nothing", out=str(out))
        self.assertEqual((code, lines), (0, ["", "0 cases, 0 differ"]))
        self.assertEqual(out.read_text(), "case_id\tresult\n\n")

    def test_threads_are_added_unless_the_case_has_them(self):
        losat = script(self.dir, "losat", LOSAT)
        ours = {"argv": "-x 1", "losat_extra": "", "case_id": "t", "env": ""}
        fs = self.fixture_set([], program="prog")
        self.fixtures.mkdir()
        (self.fixtures / "t.out").write_bytes(b"args:prog -x 1 -num_threads 3 var:\n")
        ours["stdout_sha256"] = harness.sha256((self.fixtures / "t.out").read_bytes())
        ours["exit"] = "0"
        self.assertEqual(harness.check_one(fs, str(losat), ours, 3)[1], "same")
        self.assertIn("stdout differs", harness.check_one(fs, str(losat), ours)[1])
        (self.fixtures / "t.out").write_bytes(b"args:prog -x 1 -num_threads 2 var:\n")
        ours.update(stdout_sha256=harness.sha256((self.fixtures / "t.out").read_bytes()), losat_extra="-num_threads 2")
        self.assertEqual(harness.check_one(fs, str(losat), ours, 3)[1], "same")

    def test_check_takes_the_program_from_argv_when_the_set_has_none(self):
        losat = script(self.dir, "losat", LOSAT)
        fs = self.fixture_set([])
        self.fixtures.mkdir()
        (self.fixtures / "r.out").write_bytes(b"args:blastp -x 1 var:\n")
        row = {"case_id": "r", "argv": "blastp -x 1", "losat_extra": "", "env": "", "exit": "0",
               "stdout_sha256": harness.sha256(b"args:blastp -x 1 var:\n")}
        self.assertEqual(harness.check_one(fs, str(losat), row)[1], "same")

    def test_losat_runs_keep_their_environment(self):
        # a case's own value for the usage report reaches LOSAT (it is NCBI's runs that have it off)
        fs, _ = self.frozen([("a", "-x 1", "", "BLAST_USAGE_REPORT=0", "")])
        losat = script(self.dir, "losat", LOSAT.replace("$CASE_VAR", "$BLAST_USAGE_REPORT"))
        self.assertEqual(self.check(fs, losat)[1], ["a\tsame", "1 cases, 0 differ"])


if __name__ == "__main__":
    unittest.main()
