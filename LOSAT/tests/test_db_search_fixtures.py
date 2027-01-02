#!/usr/bin/env python3
"""Tests for db_search_fixtures.py's limits on the runs it starts, its expectation of a run that fails a write,
its reader's rule on comment lines, its writer's rule on the manifest files that another run wrote, the form of
the frozen bytes on Windows and the mapping of the frozen bytes to LOSAT's words that it compares with
(losat_wording.py; no LOSAT binary is run).

No NCBI counterpart: the harness's process settings, not ported behavior."""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import itertools
import multiprocessing
import os
import random
import resource
import struct
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))

import db_search_fixtures  # noqa: E402
import losat_wording  # noqa: E402
import ncbi_own  # noqa: E402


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
        # One row of each kind of run, frozen under valgrind or natively, from the committed manifest. A kind of run
        # that no committed row has under valgrind (PSSM files: row db.ps.inmsa.r.lower.q is native, 2026-12-19)
        # runs its native row marked ` | ncbi-valgrind`.
        picked = {}
        for row in d.read_manifest()[1]:
            if row["kind"] == "ncbi" and not d.near_row_id(row) and d.copies_cell(row) is None \
                    and not d.thread_counts(row["row_id"]):
                picked.setdefault((d.under_valgrind(row), self.branch(row)), dict(row))
        for branch in ("search", "pssm", "rps", "fsize", "out-full"):
            if (True, branch) not in picked:
                native = picked[(False, branch)]
                picked[(True, branch)] = dict(native, covers=native["covers"] + " | ncbi-valgrind")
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


class ManifestWriteTests(unittest.TestCase):
    """Two freezes of one checkout, the second inside the first (it reads the manifest after the first and writes it
    before the first, as two processes side by side): each writes only the manifest files whose text it changed
    (`write_manifest`). Until 2026-12-19 the first wrote back every file whose text was not its own, so a row of
    another file that the second froze went back to the text the first had read (db.ps.inmsa.r.lower.q,
    2026-12-17)."""

    @staticmethod
    def manifest(directory: Path, files: dict[str, list[str]]) -> None:
        """A manifest of a comment line, the header and the rows `files[program]`, each frozen with the hash a*64."""
        header = "\t".join(db_search_fixtures.COLUMNS)
        for program in db_search_fixtures.PROGRAMS:
            rows = ["\t".join([row_id, program, "ncbi", "tests/db_search/paja", "tests/fasta/psiblast/tk.faa", "", "6",
                               "0", "a" * 64, "10", "", "a row of the test"]) for row_id in files.get(program, [])]
            (directory / f"{program}.tsv").write_text("\n".join(["# Rows db.wm.*: a comment", header, *rows]) + "\n")

    def process(self, name: str):
        """db_search_fixtures loaded once more, as a process of its own (its own `READ_TEXTS`)."""
        spec = importlib.util.spec_from_file_location(name, TESTS / "db_search_fixtures.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        self.addCleanup(sys.modules.pop, name, None)
        spec.loader.exec_module(module)
        return module

    @staticmethod
    def freeze(module, root: Path, only: str, inside=None) -> None:
        """`freeze --only ONLY` by `module` of the manifest in root/db_search_manifest: NCBI is not run, a selected
        row's new hash is b*64, and `inside` runs after the read and before the write."""
        def write_freeze(row, got):
            row.update(stdout_sha256="b" * 64)
            if inside:
                inside()
        with mock.patch.object(module, "MANIFEST", root / "db_search_manifest"), \
                mock.patch.object(module, "FROZEN", root / "frozen"), mock.patch.object(module, "ncbi_row_run"), \
                mock.patch.object(module, "write_freeze", write_freeze), contextlib.redirect_stdout(io.StringIO()):
            module.freeze(argparse.Namespace(ncbi_bin="/ncbi/bin", program="", only=only, valgrind=""))

    def setUp(self):
        directory = tempfile.TemporaryDirectory(prefix="db_search_write_")
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        (self.root / "db_search_manifest").mkdir()
        # The names of the manifest files written, in order.
        self.written = []
        write_text = Path.write_text

        def record(path, *args, **kw):
            self.written.append(path.name)
            return write_text(path, *args, **kw)
        patch = mock.patch.object(Path, "write_text", record)
        patch.start()
        self.addCleanup(patch.stop)

    def hashes(self) -> dict[str, str]:
        """The first letter of each row's stdout hash in the manifest on disk."""
        with mock.patch.object(db_search_fixtures, "MANIFEST", self.root / "db_search_manifest"):
            return {row["row_id"]: row["stdout_sha256"][0] for row in db_search_fixtures.read_manifest()[1]}

    def freeze_inside(self, files: dict[str, list[str]], first: str, second: str) -> None:
        """The manifest `files`, then the freeze of the rows `second` inside that of the rows `first`."""
        self.manifest(self.root / "db_search_manifest", files)
        self.written.clear()
        outer, inner = self.process("db_search_fixtures_outer"), self.process("db_search_fixtures_inner")
        self.freeze(outer, self.root, first, inside=lambda: self.freeze(inner, self.root, second))

    def test_freezes_of_rows_of_two_files_keep_both(self):
        self.freeze_inside({"blastp": ["db.wm.bp.6"], "psiblast": ["db.wm.ps.6"]}, "db.wm.bp", "db.wm.ps")
        self.assertEqual(self.hashes(), {"db.wm.bp.6": "b", "db.wm.ps.6": "b"})
        # Each writes only its own file, and a freeze that changes no row writes none.
        self.assertEqual(self.written, ["psiblast.tsv", "blastp.tsv"])
        self.freeze(self.process("db_search_fixtures_none"), self.root, "db.none")
        self.assertEqual(self.written, ["psiblast.tsv", "blastp.tsv"])

    def test_a_file_that_another_freeze_wrote_after_the_read_stops_the_freeze_and_is_kept(self):
        with self.assertRaises(SystemExit) as caught:
            self.freeze_inside({"blastp": ["db.wm.bp.a.6", "db.wm.bp.b.6"], "psiblast": ["db.wm.ps.6"]},
                               "db.wm.bp.a", "db.wm.bp.b")
        self.assertEqual(str(caught.exception),
                         "db_search_manifest/blastp.tsv: written after this freeze read the manifest (by another "
                         "freeze of rows of the same file in this checkout, or by hand); this freeze wrote no manifest "
                         "file, only the frozen files of its rows: freeze them again when that write is done")
        # The second freeze's row stays as it wrote it; the first wrote nothing.
        self.assertEqual(self.hashes(), {"db.wm.bp.a.6": "a", "db.wm.bp.b.6": "b", "db.wm.ps.6": "a"})
        self.assertEqual(self.written, ["blastp.tsv"])


class WindowsFormTests(unittest.TestCase):
    """`check` on Windows: the frozen Linux bytes in the form that NCBI's code writes there, and the rows that it
    leaves out. Run on Linux and macOS, where `WINDOWS`, which `check_row` and `temp_dir_of_length` read, is false
    (this module does not import on Windows: `resource`)."""

    @staticmethod
    def row(**cells) -> dict[str, str]:
        return {**dict.fromkeys(db_search_fixtures.COLUMNS, ""), "row_id": "db.wt.bp.6", "program": "blastp",
                "kind": "ncbi", "db": "tests/db_search/paja", "query": "tests/fasta/psiblast/tk.faa", "outfmt": "6",
                **cells}

    def test_the_paths_of_messages_get_the_separators_of_windows(self):
        for linux, windows in (
                (rb"protein database [d/nosuch] in search path [{cwd}::]. Please verify",
                 rb"protein database [d\nosuch] in search path [{cwd};;]. Please verify"),
                (rb"RPS-BLAST database file: tests/db_search/delta/prof_rps.wcounts",
                 rb"RPS-BLAST database file: tests\db_search\delta\prof_rps.wcounts"),
                (rb"RPS-BLAST auxiliary file: {cwd}/tests/dbs.aux", rb"RPS-BLAST auxiliary file: {cwd}\tests\dbs.aux"),
                (rb"Error: File ({db_dir}/v/rps_mini.psq) not found.",
                 rb"Error: File ({db_dir}\v\rps_mini.psq) not found."),
                # NCBI writes the name as the argument gives it, or the path of the volume it found.
                (b"tests/d/given contains no frequency ratios\nwhen searching against tests/d/given.",
                 b"tests/d/given contains no frequency ratios\nwhen searching against tests/d/given."),
                (b"tests/d/found contains no frequency ratios\nwhen searching against tests/d/found.",
                 b"tests\\d\\found contains no frequency ratios\nwhen searching against tests\\d\\found."),
                (b"{db_dir}/v.01 contains no frequency ratios\nwhen searching against {db_dir}/v.01.",
                 b"{db_dir}\\v.01 contains no frequency ratios\nwhen searching against {db_dir}\\v.01."),
                # The rest of a report is no path.
                (b"Identities = 3/4 (75%)\nhttps://a.example/b::c", b"Identities = 3/4 (75%)\nhttps://a.example/b::c")):
            with self.subTest(linux):
                self.assertEqual(db_search_fixtures.windows_text(linux, {}, ["-rpsdb", "tests/d/given"]), windows)

    def test_an_absolute_list_path_of_an_alias_file_is_joined_to_a_directory(self):
        def joined(name: str) -> bytes:
            paths = db_search_fixtures.alias_list_paths(self.row(db=f"tests/db_search/{name}"), None)
            return db_search_fixtures.windows_text(b"must exist: '/losat-idlist-fixture-missing/none.txt', "
                                                   b"'/losat-oidlist-fixture-missing/none.msk', '/'", paths, [])
        base = str(db_search_fixtures.ENGINE / "tests" / "db_search").replace("\\", "/").encode()
        # OIDLIST: the first volume's directory, or the alias file's when it lists alias files alone (`tfn` is one);
        # the others: the alias file's.
        self.assertIn(b"'" + base + b"/taxfilter//losat-oidlist-fixture-missing/none.msk'", joined("oidlist/p_miss"))
        self.assertIn(b"'" + base + b"/oidlist//losat-oidlist-fixture-missing/none.msk'", joined("oidlist/n_miss"))
        self.assertTrue(joined("oidlist/p_dir").endswith(b", '" + base + b"/taxfilter//'"))
        self.assertIn(b"'" + base + b"/idlist//losat-idlist-fixture-missing/none.txt'", joined("idlist/n_sqml"))
        self.assertEqual(db_search_fixtures.alias_list_paths(self.row(), None), {})
        self.assertEqual(db_search_fixtures.alias_list_paths(self.row(db="subject:tests/fasta/psiblast/tk.faa"), None),
                         {})

    def test_the_paths_of_an_argv_are_the_same_text_on_every_platform(self):
        row = self.row(extra_args="cwd=tests/db_search/html/rc_dir", db="tests/db_search/paja")
        relpath = db_search_fixtures.os.path.relpath
        with mock.patch.object(db_search_fixtures.os.path, "relpath",
                               lambda *paths: relpath(*paths).replace("/", "\\")), \
                mock.patch.object(db_search_fixtures.os, "sep", "\\"):
            self.assertEqual(db_search_fixtures.rebased(row["db"], row), "../../paja")

    def test_dev_null_is_given_by_the_name_of_the_platform(self):
        row = self.row(extra_args="-out_pssm /dev/null")
        with mock.patch.object(db_search_fixtures.os, "devnull", "nul"):
            argv = db_search_fixtures.search_argv(row)
        self.assertEqual(argv[argv.index("-out_pssm") + 1], "nul")

    def test_a_directory_of_an_exact_length(self):
        length = len(str(Path(tempfile.gettempdir()).resolve())) + 30
        directory = db_search_fixtures.temp_dir_of_length("wt_", length)
        self.addCleanup(directory.rmdir)
        self.assertEqual(len(str(directory)), length)

    def test_the_rows_that_windows_cannot_run(self):
        self.assertFalse(db_search_fixtures.windows_cannot(self.row()))
        self.assertTrue(db_search_fixtures.windows_cannot(self.row(query="pssm:tests/fixtures/pssm")))
        with tempfile.TemporaryDirectory(prefix="db_search_wt_") as name:
            root = Path(name)
            (root / "tests" / "of_file").mkdir(parents=True)
            (root / "tests" / "of_file" / ".ncbirc").write_text("")
            (root / "tests" / "of_dir" / ".ncbirc").mkdir(parents=True)
            (root / "db.wt.bp.6.err").write_bytes(
                b"Critical: (110.6) CNcbiRegistry: Syntax error in system-wide configuration file: "
                b"NCBI C++ Exception:\n")
            with mock.patch.object(db_search_fixtures, "ENGINE", root), \
                    mock.patch.object(db_search_fixtures, "FROZEN", root):
                self.assertFalse(db_search_fixtures.windows_cannot(self.row(extra_args="cwd=tests/of_file")))
                self.assertTrue(db_search_fixtures.windows_cannot(self.row(extra_args="cwd=tests/of_dir")))
                self.assertTrue(db_search_fixtures.windows_cannot(self.row(stderr_sha256="a" * 64)))
                (root / "db.wt.bp.6.err").write_bytes(b"Error: (110.4) [blastp] Error reading the registry\n")
                self.assertFalse(db_search_fixtures.windows_cannot(self.row(stderr_sha256="a" * 64)))


class LosatWordsTests(unittest.TestCase):
    """losat_wording.py tries its rules at the positions of `_rule_starts` alone, and reads many outputs in one
    process (`hash-forms`)."""

    # The texts that the rules read, whole and cut, and the bytes around them that the rules look at.
    PIECES = [*losat_wording._RULE_TEXTS, *(text for pair in losat_wording.INTERNAL_NAMES for text in pair),
              *(text for pair in losat_wording.ERROR_PREFIXES for text in pair),
              losat_wording.LOSAT_VERSION, losat_wording.REPORT_VERSION, losat_wording.VERSION_LINE_SUFFIX,
              b"BLASTP ", b"blastn: ", b"\x1a\x07", b"# ", b" error:", b"Post-RPSBLAST Processing Utility", b"C", b"T", b"(",
              b"CC", b"TT", b"((", b"CUser_field::C_Data::GetStr(): Invalid choice selection: ", b"User-field.data.int",
              b"CSeq_id::GetGi(): ", b"Invalid choice selection: Seq-id::Seq-id.local", b".not set",
              b"CDate_std::GetYear(): Attempt to get unassigned member NCBI-General::Date-std.year",
              b'T0 "a.cpp", line 12: Error: ', b'T10 "', b'", line 3: ', b"Critical: ", b"NCBI C++ Exception:\n    ",
              b"(CSeqIdException::eFormat) ", b"(CInvalidChoiceSelection::eFail) CSeq_id::f() - ", b"(CObject", b"Exception::eX) ",
              b' T10 "b.cpp", line 3: Critical: (CDbIndex_Exception::eX) f() - ', b"(CDbIndex_Exception::eX) ",
              b"(CBlast4Exception::eX) ",
              b"ncbi::objects::operator() - ", b'<program type="local">\n<name>blastn</name>\n', b"2.17.0</version>",
              b"41] in string at line 7\nA", b"FF] in string at byte 9 ", b"A", b"::", b":", b": ", b" ", b"\n", b"\t", b'"', b">",
              b"0", b"9", b"MKTCC", b"_x"]

    def test_no_rule_applies_away_from_its_starts(self):
        rng = random.Random(20261226)
        samples = [line.partition("\t")[0] for path in (losat_wording.SAMPLES, losat_wording.OUTPUT_SAMPLES)
                   for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith("#")]
        texts = [losat_wording.unescape_sample(sample).encode("latin-1", "replace") for sample in samples]
        for _ in range(20000):
            pieces = [rng.choice(self.PIECES) for _ in range(rng.randrange(1, 9))]
            if rng.random() < 0.3:
                cut = rng.randrange(len(pieces))
                pieces[cut] = pieces[cut][rng.randrange(2):rng.randrange(1, len(pieces[cut]) + 1)]
            texts.append(b"".join(pieces))
        changed = 0
        for text in texts:
            names = losat_wording._internal_name_starts(text)
            every = losat_wording._mapped_at(text, names, range(len(text)))
            self.assertEqual(losat_wording.losat_bytes(text), every, text)
            changed += every != text
        self.assertGreater(changed, 10000)

    def test_hash_forms_reads_each_output_as_alone(self):
        outputs = [b"", b"# BLASTP (" + losat_wording.LOSAT_VERSION + b")\n", b"a\n12\n", b"\n",
                   b"BLASTP " + losat_wording.NCBI_VERSION + b"\n",
                   b"terminate called after throwing an instance of 'std::__ios_failure'\n  what():  other"]
        stream = b"".join(b"%d\n" % len(output) + output for output in outputs)
        command = [sys.executable, "-I", str(TESTS / "losat_wording.py"), "hash-forms", "-"]
        run = subprocess.run(command, input=stream, capture_output=True, timeout=300)
        self.assertEqual((run.returncode, run.stderr), (0, b""))
        # NCBI's words of two lines (the last output's) are written on one.
        self.assertIn("\n", losat_wording.ncbi_words_sha256(outputs[-1]))
        self.assertEqual(run.stdout.decode().splitlines(),
                         [losat_wording.ncbi_words_sha256(output).replace("\n", "\\n") for output in outputs])
        # An output cut short is no output of its own.
        self.assertNotEqual(subprocess.run(command, input=b"5\nabc", capture_output=True, timeout=300).returncode, 0)

class ShortBtdTest(unittest.TestCase):
    def test_one_warning_stands_for_every_post_of_a_short_btd(self):
        post = b"Error: [blastp] Error: Offset error at end of taxdb file.\n"
        warning = (b"Warning: [blastp] The taxonomy database is damaged or its two files are of different releases: "
                   b"x\n")
        rule = losat_wording.without_short_btd
        self.assertEqual(rule(b"a\n" + post + b"b\n" + post, warning + b"a\nb\n"), (b"a\nb\n", b"a\nb\n"))
        # No warning, two, or one where NCBI posts nothing: as they are, which differ.
        for ncbi, losat in [(post, b""), (post, warning * 2), (b"", warning), (b"a\n", b"a\n")]:
            self.assertEqual(rule(ncbi, losat), (ncbi, losat))

    def test_one_archived_warning_stands_for_every_archived_post_of_a_short_btd(self):
        def archive(*messages):
            entries = b",\n".join(b'    {\n      code 2,\n      message "' + text + b'"\n    }' for text in messages)
            return b"  results {\n  }" + (b",\n  messages {\n" + entries + b"\n  }" if messages else b"") + b"\n}\n"

        post = b"Error: [psiblast] Error: Offset error at end of taxdb file."
        # The writer breaks a long text over lines.
        warning = (b"Warning: [psiblast] The taxonomy database is damaged or its two files \nare of different releases: "
                   b"\nx")
        rule = losat_wording.without_short_btd
        self.assertEqual(rule(archive(post) + archive(b"a", post), archive(warning) + archive(b"a")),
                         (archive() + archive(b"a"),) * 2)
        self.assertEqual(rule(post + b"\n" + archive(post, b"a"), warning.replace(b"\n", b"") + b"\n" + archive(b"a", warning)),
                         (archive(b"a"),) * 2)
        # The rest of the archive is compared; no archived warning, two, or one where NCBI archives nothing: as they are.
        self.assertEqual(rule(archive(post), archive(warning) + b"x"), (archive(), archive() + b"x"))
        for ncbi, losat in [(archive(post), archive()), (archive(post), archive(warning) * 2), (archive(), archive(warning))]:
            self.assertEqual(rule(ncbi, losat), (ncbi, losat))


class ExpectedTextTests(unittest.TestCase):
    """The text of a refusal: the library's message of LOSAT's own refusal has no `Error: `."""

    def test_the_library_has_the_refusal_without_its_error_word(self):
        text = db_search_fixtures.expected_text
        row = {"row_id": "r", "covers": "why | expect: Error: database sequence 1 | ncbi-near: x"}
        self.assertEqual(text(row), "Error: database sequence 1")
        self.assertEqual(text(row, library=True), "database sequence 1")
        both = {"row_id": "r", "covers": "expect: Error: a | library-expect: Error: b"}
        self.assertEqual((text(both), text(both, library=True)), ("Error: a", "b"))
        plain = {"row_id": "r", "covers": "expect: a"}
        self.assertEqual((text(plain), text(plain, library=True)), ("a", "a"))


class CountedRowTests(unittest.TestCase):
    """The judge of the `ncbi-pident` rows (`counted_row`): NCBI's run with `pident` stands for its 0 of `nident` alone."""

    def problems(self, outfmt: str, own: bytes, wide: bytes | None, part: str = "ncbi-pident",
                 frozen: bytes | None = None) -> tuple[list[str], bytes | None]:
        digest = db_search_fixtures.sha256(frozen or wide or b"")
        row = {"row_id": "r", "outfmt": outfmt, "covers": f"x | {part}", "side_sha256": f".pident.out={digest}"}
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(db_search_fixtures, "FROZEN", Path(folder)):
            (Path(folder) / "r.out").write_bytes(own)
            if wide is not None:
                (Path(folder) / "r.pident.out").write_bytes(wide)
            return (db_search_fixtures.counted_problems(row),
                    db_search_fixtures.counted_stdout(row) if wide is not None else None)

    def test_the_marker_is_a_part_of_covers(self):
        for covers, counted in [("x | ncbi-pident", True), ("x | ncbi-pident | y", True), ("ncbi-pident", False),
                                ("x ncbi-pident", False), ("x | ncbi-pident but lines 2", True),
                                ("x | ncbi-pident but lines", False), ("x | ncbi-pident-more", False)]:
            self.assertEqual(db_search_fixtures.counted_row({"covers": covers}), counted)
        self.assertEqual(db_search_fixtures.counted_kept({"covers": "x | ncbi-pident but lines 2,11 | y"}), [2, 11])
        self.assertEqual(db_search_fixtures.counted_kept({"covers": "x | ncbi-pident"}), [])

    def test_the_lines_of_another_record_stay_ncbis(self):
        own, wide = b"q\to\t0\nq\tQuery_1\t0\n", b"q\to\t300\t100.0\nq\tQuery_1\t300\t100.0\n"
        kept = "ncbi-pident but lines "
        self.assertEqual(self.problems("6 qseqid sseqid nident", own, wide, kept + "2"),
                         ([], b"q\to\t300\nq\tQuery_1\t0\n"))
        for lines in ("1,2", "3"):  # nothing differs; no such line
            self.assertEqual(len(self.problems("6 qseqid sseqid nident", own, wide, kept + lines)[0]), 1, lines)
        # NCBI's count there may be above 0 (a holder's), and its E-value another one with `pident` (a PSSM made of the
        # subjects as each table's lookups left them). A line that is the same in both runs needs no exception.
        self.assertEqual(self.problems("6 nident", b"0\n2\n", b"3\t9.5\n59\t9.5\n", kept + "2"), ([], b"3\n2\n"))
        self.assertEqual(self.problems("6 nident", b"0\n4\n", b"3\t9.5\n4\t9.5\n", kept + "2")[0],
                         ["line 2 stays NCBI's, but the run with pident has the same line"])
        own, wide = b"0\t1.0\n2\t1e-31\n", b"3\t1.0\t9.5\n59\t3e-45\t9.5\n"
        self.assertEqual(self.problems("6 nident evalue", own, wide, kept + "2"), ([], b"3\t1.0\n2\t1e-31\n"))
        self.assertEqual(len(self.problems("6 nident evalue", own, wide)[0]), 1)

    def test_the_manifest_holds_the_hash_of_the_run_with_pident(self):
        found, _ = self.problems("6 qseqid nident", b"q\t0\n", b"q\t4\t9.5\n", frozen=b"q\t3\t9.5\n")
        self.assertEqual(found, ["side_sha256 is not the hash of the frozen r.pident.out"])

    def test_the_run_with_pident_replaces_the_zeros(self):
        for outfmt, own, wide, shown in [
                ("6 qseqid nident evalue", b"q\t0\t1.0\nq\t7\t2.0\n", b"q\t3\t1.0\t9.5\nq\t7\t2.0\t50.0\n",
                 b"q\t3\t1.0\nq\t7\t2.0\n"),
                ("10 nident frames", b"0,0/0\n", b"3,1/1,9.5\n", b"3,1/1\n"),
                ("7 qseqid nident", b"# Fields: query id, identical\n# 1 hits found\nq\t0\n",
                 b"# Fields: query id, identical, % identity\n# 1 hits found\nq\t3\t9.5\n",
                 b"# Fields: query id, identical\n# 1 hits found\nq\t3\n"),
                ("6 qseqid nident", b"q\t0\n\nSearch has CONVERGED!\n", b"q\t3\t9.5\n\nSearch has CONVERGED!\n",
                 b"q\t3\n\nSearch has CONVERGED!\n")]:
            self.assertEqual(self.problems(outfmt, own, wide), ([], shown))

    def test_other_differences_and_other_tables_are_problems(self):
        for outfmt, own, wide in [
                ("6 qseqid nident", b"q\t0\n", None),  # no run with pident
                ("6 qseqid nident", b"q\t3\n", b"q\t3\t9.5\n"),  # nothing differs
                ("6 qseqid nident", b"q\t2\n", b"q\t3\t9.5\n"),  # NCBI's count is not 0
                ("6 qseqid nident", b"q\t0\n", b"p\t3\t9.5\n"),  # another field differs
                ("6 qseqid nident", b"q\t0\n", b"q\t3\t9.5\nq\t3\t9.5\n"),  # another number of rows
                ("6 qseqid nident pident", b"q\t0\t0\n", b"q\t3\t9.5\t9.5\n"), ("6 qseqid", b"q\n", b"q\t9.5\n"),
                ("5 nident", b"0\n", b"3\t9.5\n")]:
            self.assertEqual(len(self.problems(outfmt, own, wide)[0]), 1, (outfmt, own, wide))


class OwnIdTests(unittest.TestCase):
    """The judge of the `ncbi-own` rows (ncbi_own.py); `own-proof` runs it against NCBI's frozen bytes."""

    @staticmethod
    def records(*lines: bytes) -> list[ncbi_own.Record]:
        return [ncbi_own.Record(line.split(b"\x01"), b"ACGT") for line in lines]

    def test_the_marker_names_a_side(self):
        row = {"row_id": "r", "covers": "ids meet | ncbi-own: both"}
        self.assertEqual(ncbi_own.own_side(row), "both")
        self.assertIsNone(ncbi_own.own_side({"covers": "ncbi-own: both"}))
        for text in ("ncbi-own:", "ncbi-own: all", "ncbi-own: db of archive.asn"):
            with self.assertRaises(SystemExit):
                ncbi_own.own_side({"covers": f"x | {text}"})

    def test_an_id_keeps_its_type_version_and_chain(self):
        for word, cores in ((b"gi|123456|ref|NP_000002.1|", [b"123456", b"NP_000002"]),
                            (b"sp|P99999.2|TEST_HUMAN", [b"P99999", b"TEST_HUMAN"]), (b"gb||LOCUSY", [b"LOCUSY"]),
                            (b"pdb|1ABC|A", [b"1ABC"]), (b"1ABC_A", [b"1ABC"]), (b"lcl|a.b", [b"a.b"]),
                            (b"gnl|CDD|12", [b"12"]), (b"AAC12345.1", [b"AAC12345"]), (b"", [])):
            self.assertEqual([word[start:end] for start, end, _ in ncbi_own.id_cores(word)], cores, word)
        self.assertEqual(ncbi_own.id_cores(b"gnl|BL_ORD_ID|3"), [])
        # Their digits say whether they are of GenBank, EMBL, DDBJ or a third party.
        for word in (b"N00001.1", b"CAD29850.1", b"daa00001", b"SAI00001.1", b"CAA0000001.1", b"FR000001", b"LN000001.1"):
            with self.assertRaisesRegex(ncbi_own.Refused, "digits"):
                ncbi_own.id_cores(word)
        for word in (b"AAC00001.1", b"tpe|CAD29850.1|", b"CAK0000001.1", b"AF000001"):
            self.assertEqual(len(ncbi_own.id_cores(word)), 1, word)

    def test_an_accession_keeps_its_letters(self):
        """They say whether it is a protein; with W for V, NCBI reads a nucleotide accession and drops letters."""
        records = self.records(*(b"gb|V%05d.1|" % n for n in range(12)), b"V00020", b"pir||A1BCD2", b"lcl|abcd12345678",
                               *(b"gene%d" % n for n in range(9)))
        cores = [core for record in records for core in record.cores()]
        for down in (False, True):
            names = ncbi_own.new_names(cores, [line for record in records for line in record.deflines], down)
            for core, name in names.items():
                if not core.old.startswith(b"gene"):
                    self.assertEqual([c for c in name if not chr(c).isdigit()],
                                     [c for c in core.old if not chr(c).isdigit()])
            self.assertTrue(any(not name.startswith(b"gene") for core, name in names.items()
                                if core.old.startswith(b"gene")))

    def test_new_names_have_the_form_and_order_of_the_old(self):
        records = self.records(*(b"gene%d x" % n for n in range(1, 13)), b"NP_000001.1", b"NP_000002.1", b"gi|512|gb|AAA00001.1|",
                               b"1ABC_A", b"1ABC_B", b"abc", b"ABC")
        cores = [core for record in records for core in record.cores()]
        texts = [line for record in records for line in record.deflines]
        low, high = (ncbi_own.new_names(cores, texts, down) for down in (False, True))
        for names in (low, high):
            self.assertEqual(len(set(names.values())), len(cores))
            ordered = sorted((core for core in names if core.kind != "num"), key=lambda core: (core.old, names[core]))
            self.assertEqual([names[core] for core in ordered], sorted(names[core] for core in ordered))
            for core, name in names.items():
                self.assertEqual([chr(c).isdigit() + 2 * chr(c).isupper() for c in name],
                                 [chr(c).isdigit() + 2 * chr(c).isupper() for c in core.old])
                self.assertNotIn(name.lower(), {other.old.lower() for other in cores})
            self.assertTrue(names[next(core for core in cores if core.old == b"NP_000001")].startswith(b"NP_"))
        self.assertTrue(all(low[core] != high[core] for core in cores))

    def test_copies_keep_one_id_and_other_records_do_not(self):
        copies = self.records(b"lcl|a t", b"lcl|a t")
        self.assertEqual(copies[0].cores(), copies[1].cores())
        # A query and its copy in the database, or copies with two taxids: NCBI shows one's data for the other.
        for other in (ncbi_own.Record([b"lcl|a u"], b"ACGT"), ncbi_own.Record([b"lcl|a t"], b"ACGA"),
                      ncbi_own.Record([b"lcl|a t"], b"ACGT", True), ncbi_own.Record([b"lcl|a t"], b"ACGT", False, ("9606",))):
            self.assertNotEqual(copies[0].cores(), other.cores())
            names = ncbi_own.new_names(copies[0].cores() + other.cores(), [b"lcl|a t u"])
            self.assertEqual(len(set(names.values())), 2)

    def test_a_name_like_ncbis_own_keeps_its_first_part(self):
        """NCBI shows the title's first word for an id `lcl|Subject_...`."""
        cores = [core for record in self.records(*(b"Subject_%02d" % n for n in range(1, 60)), b"Query_x")
                 for core in record.cores()]
        for name in ncbi_own.new_names(cores, [b"Subject_1 Query_x"]).values():
            self.assertRegex(name, rb"^(Subject_[0-9]{2}|Query_[a-z])$")
        with self.assertRaises(ncbi_own.Refused):
            ncbi_own.new_names(cores[:9], [b"Subject_%02d" % n for n in range(9, 100)])

    def test_no_names_left_is_refused(self):
        with self.assertRaises(ncbi_own.Refused):
            ncbi_own.new_names([core for record in self.records(b"gi|1|", b"gi|2|", b"gi|3|", b"gi|4|", b"gi|5|")
                                for core in record.cores()], [b"1 2 3 4 5"])

    def test_the_text_after_and_before(self):
        generator = random.Random(1)
        for _ in range(500):
            places = [bytes(sorted(generator.sample(b"abcd", generator.randint(1, 3)))) for _ in
                      range(generator.randint(1, 3))]
            texts = sorted(bytes(text) for text in itertools.product(*places))
            before = bytes(generator.choice(b"abcde") for _ in range(generator.randint(1, 4)))
            self.assertEqual(ncbi_own.following(places, before, False),
                             min((text for text in texts if text > before), default=None))
            self.assertEqual(ncbi_own.following(places, before, True),
                             max((text for text in texts if text < before), default=None))

    def test_old_ids_go_back_as_words(self):
        old = {b"1XBC": b"1ABC", b"NP_9": b"NP_1", b"qz": b"qa"}
        self.assertEqual(ncbi_own.put_back(b"1XBC_A pdb|1XBC|A\tNP_9.1\tNP_91 qz qzz xqz\n(qz)", old),
                         b"1ABC_A pdb|1ABC|A\tNP_1.1\tNP_91 qa qzz xqz\n(qa)")

    def test_a_renamed_file_differs_in_its_ids_alone(self):
        data = b">a1 t a1\r\nAC\r\nGT\r\n>?100\nAC\n>lcl|b1\x01gb|AAA00001.1| u\nACGT\n> no id\nAC"
        records = ncbi_own.read_fasta(data)
        names = ncbi_own.new_names([core for record in records for core in record.cores()], [data])
        renamed = ncbi_own.rename_fasta(data, names)
        self.assertNotEqual(renamed, data)
        self.assertTrue(renamed.endswith(b"\nACGT\n> no id\nAC"))
        self.assertIn(b" t a1\r\nAC\r\nGT\r\n>?100\nAC\n>lcl|", renamed)
        self.assertEqual(ncbi_own.put_back(renamed, {name: core.old for core, name in names.items()}), data)

    def test_definition_lines_of_a_database(self):
        # Blast-def-line-set of one line: title "t", id lcl|a, taxid 9606.
        header = bytes.fromhex("3080 3080 a080 1a0174 0000 a180 3080 a080 a180 1a0161 0000 0000 0000 0000 a280 02022586 0000 0000 0000")
        with tempfile.TemporaryDirectory() as directory:
            index = struct.pack(">iii", 4, 1, 1) + b"T" + struct.pack(">i", 4) + b"date" + struct.pack(">iqi", 1, 4, 4)
            Path(directory, "d.pin").write_bytes(index + struct.pack(">ii", 0, len(header)))
            Path(directory, "d.phr").write_bytes(header)
            self.assertEqual(ncbi_own.headers(Path(directory), "d", "p"), [[(b"lcl|a", b"t", "9606")]])

    def test_a_header_file_differs_in_its_ids_alone(self):
        old = {b"AAB1": b"KCX7", b"100000": b"123456"}
        original = b"\x1a\x04KCX7 9KCX7\x02\x03" + (123456).to_bytes(3, "big") + b"\x1a\x02tt"
        renamed = b"\x1a\x04AAB1 9AAB1\x02\x03" + (100000).to_bytes(3, "big") + b"\x1a\x02tt"
        self.assertTrue(ncbi_own.is_renamed(renamed, original, old))
        for other in (renamed[:-1], renamed.replace(b" 9", b" 8"), renamed.replace(b"9AAB1", b"9AAB2")):
            self.assertFalse(ncbi_own.is_renamed(other, original, old))

    def test_a_new_number_has_the_size_of_the_old(self):
        """In a header file it is an integer of as many bytes, so that the offsets stay."""
        records = self.records(*(b"gi|%d|" % n for n in (5, 127, 128, 777, 9999, 32767, 32768, 70000)), b"lcl|007")
        cores = [core for record in records for core in record.cores()]
        texts = [line for record in records for line in record.deflines]
        for down in (False, True):
            names = ncbi_own.new_names(cores, texts, down)
            for core, name in names.items():
                self.assertEqual(len(name), len(core.old))
                self.assertEqual(int(name).bit_length() // 8, int(core.old).bit_length() // 8, (core.old, name))
                self.assertEqual(name.startswith(b"0"), core.old.startswith(b"0"))
            self.assertEqual([names[core] for core in cores[:8]], sorted((names[core] for core in cores[:8]), key=int))

    def test_the_ids_of_a_definition_line(self):
        self.assertEqual(ncbi_own.seq_ids(b"gi|5|ref|NP_000001.1||lcl|a"), [b"gi|5", b"ref|NP_000001.1|", b"lcl|a"])
        self.assertEqual(ncbi_own.seq_ids(b"pat|US|123|4|gnl|CDD|7"), [b"pat|US|123|4", b"gnl|CDD|7"])

    def test_ids_meet_a_generated_name_a_profile_or_a_pssm(self):
        record = ncbi_own.Record([b"gi|5|lcl|Subject_1 later"], b"MAK")
        for subject, meets in ((b"", True), (b"s1 title", False)):
            inputs = ncbi_own.Inputs(queries=[record], subjects=[ncbi_own.Record([subject], b"MAC")])
            self.assertEqual(ncbi_own.meeting(inputs, ["-parse_deflines"]), meets)
        query, profile = self.records(b"gnl|CDD|101 q", b"gnl|CDD|101 p")
        inputs = ncbi_own.Inputs(queries=[query], profiles=[ncbi_own.Record(profile.deflines, b"0")])
        self.assertTrue(ncbi_own.meeting(inputs, ["-parse_deflines"]))
        self.assertFalse(ncbi_own.meeting(inputs, []))
        inputs = ncbi_own.Inputs(profiles=self.records(b"sp|P69905.2|HBA_HUMAN t"), query_text=b'accession "P69905"')
        self.assertTrue(ncbi_own.meeting(inputs, []))

    def test_ids_that_still_meet(self):
        """After the renaming; text ids meet whatever their types, those of two versions or chains do not, and a word
        without a type meets each."""
        def meet(*lines: bytes, **others) -> bool:
            records = [ncbi_own.Record([line], b"%d" % at) for at, line in enumerate(lines)]
            database = ncbi_own.Database("d", "p", records, {"pog"})
            return ncbi_own.still_meeting(ncbi_own.Inputs(databases=[database], **others), []) is not None

        for lines, meets in (((b"ref|NM_1.1| a", b"ref|NM_1.1| b"), True), ((b"ref|NM_1.1| a", b"ref|NM_1| b"), True),
                             ((b"ref|NM_1.1| a", b"ref|NM_1.2| b"), False), ((b"ref|NM_1.1| a", b"gb|NM_1.1| b"), True),
                             ((b"pir||PIRW3 a", b"prf||PIRW3 b"), True), ((b"pir|PIRW3| a", b"gb|F1.1|PIRW3 b"), True),
                             ((b"gb|A1.1| a", b"emb|A1.2| b"), False), ((b"lcl|C3 a", b"gb|C3.1| b"), True),
                             ((b"pat|US|7|1 a", b"lcl|7 b"), False), ((b"gi|7 a", b"lcl|7 b"), False),
                             ((b"bbs|7 a", b"gim|7 b"), False), ((b"pdb|2XYZ| a", b"pdb|2XYZ|AA b"), True),
                             ((b"2XYZ_A a", b"pdb|2XYZ| b"), True), ((b"2XYZ_A a", b"2XYZ_B b"), False),
                             ((b"lcl|2XYZ a", b"pdb|2XYZ|A b"), True), ((b"lcl|2XYZ_A a", b"pdb|2XYZ|A b"), True),
                             ((b"lcl|2XYZ_B a", b"pdb|2XYZ|A b"), False),
                             ((b"bbm|123 a", b"gnl|ti|123 b"), False), ((b"gnl|ti|123 a", b"gnl|CDD|123 b"), False),
                             ((b"gi|5|gb|A.1| a", b"gi|6|gb|a.1| b"), True), ((b"NM_1.1 a", b"ref|NM_1.1| b"), True),
                             ((b"pdb|1ABC|A a", b"pdb|1ABC|B b"), False), ((b"pdb|1ABC|A a", b"1ABC_A b"), True),
                             ((b"gnl|BL_ORD_ID|3 a", b"gnl|BL_ORD_ID|3 b"), False), ((b"lcl|a.1 a", b"lcl|a b"), True)):
            self.assertEqual(meet(*lines), meets, lines)
        self.assertFalse(meet(b"lcl|Query_1 a"))
        self.assertTrue(meet(b"lcl|Query_1 a", queries=self.records(b"q")))
        self.assertTrue(meet(b"gb|AAA1| a", query_text=b'accession "AAA1"'))
        self.assertTrue(meet(b"gnl|CDD|7 a", profiles=self.records(b"gnl|CDD|7 b")))

    QUERY, SUBJECTS = b">seq1 query\nACGT\n", b">seq1 one\nACGA\n>seq2 two\nACGC\n"

    def judged(self, write, side: str = "both", outfmt: str = "6", subjects: bytes = SUBJECTS, one_file: bool = False,
               formats: list[str] | None = None, **change) -> bytes:
        """The judge on a row of a query file and a subject file whose ids meet; `write` gives a run's stdout, stderr and
        exit status from the two files' texts and whether its ids are new (2 where the run has a format other than the
        row's), NCBI's part; `formats` gets the format of each run."""
        with tempfile.TemporaryDirectory() as directory:
            engine = Path(directory, "LOSAT")
            (engine / "tests").mkdir(parents=True)
            (engine / "tests/q.fa").write_bytes(self.QUERY)
            (engine / "tests/s.fa").write_bytes(subjects)
            row = {"row_id": "r", "program": "blastn", "db": "subject:tests/s.fa", "extra_args": "-parse_deflines",
                   "query": "tests/s.fa" if one_file else "tests/q.fa", "outfmt": outfmt, "covers": "x"}
            inputs = ncbi_own.read_inputs(row, side, engine, Path("/none"), {})
            self.assertTrue(ncbi_own.meeting(inputs, ["-parse_deflines"]))
            self.assertEqual(ncbi_own.meeting(inputs, []), False)
            for name, value in change.items():
                setattr(inputs, name, value)

            def run_in(root: Path, asked: str) -> db_search_fixtures.NcbiRun:
                texts = [(root / name).read_bytes() for name in ("tests/q.fa", "tests/s.fa")]
                out, err, status = write(*texts, (root != engine) * (1 + (asked != outfmt)))
                formats is None or formats.append(asked)
                return db_search_fixtures.NcbiRun(SimpleNamespace(returncode=status), out, err)

            got = ncbi_own.judged_run(row, side, inputs, engine, Path("/none"), {}, run_in)
            self.assertEqual((engine / "tests/q.fa").read_bytes(), self.QUERY)
            return got.out

    def test_the_judge_puts_ids_back_and_refuses_what_it_cannot(self):
        def echo(query, subjects, new):
            return query + subjects, b"", 0

        texts = []
        self.assertEqual(self.judged(lambda *run: (texts.append(run), echo(*run))[1]), self.QUERY + self.SUBJECTS)
        ids = [[line.split()[0] for text in run[:2] for line in text.splitlines() if line.startswith(b">")] for run in texts]
        self.assertEqual([len(set(names)) for names in ids], [2, 3, 3])
        self.assertFalse(set(ids[1]) & set(ids[2]) or set(ids[0]) & set(ids[1] + ids[2]))
        for write, reason in ((lambda query, subjects, new: (query[1:3] + b"\n" + query[3:], b"", 0), "two outputs"),
                              (lambda query, subjects, new: (query, query, 0), "names an id"),
                              (lambda query, subjects, new: (query, b"", 3 * new), "exit 3"),
                              (lambda query, subjects, new: (query, b"", 3), "exit 3"),
                              (lambda query, subjects, new: (query, b"no sequence\n" * (1 + new), 0), "a message that")):
            with self.assertRaisesRegex(ncbi_own.Refused, reason):
                self.judged(write)
        with self.assertRaisesRegex(ncbi_own.Refused, "cannot be read"):
            self.judged(echo, "query", unread=True)
        # The two subjects have one id, which the side `query` leaves; one file has one id for its two uses.
        twice = self.SUBJECTS.replace(b"seq2", b"seq1")
        self.assertEqual(self.judged(echo, "db", subjects=twice), self.QUERY + twice)
        for change in ({"side": "query", "subjects": twice}, {"one_file": True}, {"side": "query", "one_file": True}):
            with self.assertRaisesRegex(ncbi_own.Refused, "have one id"):
                self.judged(echo, **change)

    def test_a_hit_that_ncbi_does_not_find_by_its_new_id(self):
        for outfmt, found, lost in (("0", b">a\nLength=48\n", b">a\nLength=0\n"), ("5", b"<Hit_len>9</", b"<Hit_len>0</"),
                                    ("16", b"<len>9</", b"<len>0</"), ("15", b'"len": 10,', b'"len": 0,'),
                                    ("6", b"q\ts\t9.0\t10\t0\n", b"q\ts\t0.0\t0\t0\n"), ("7 slen std", b"7\tq\n", b"0\tq\n"),
                                    ("10 mismatch length", b"0,1\n", b"0,0\n"),
                                    ("+6 delim=; std slen", b"q;s;9;5\n", b"q;s;0;0\n"),
                                    ("0", b"\n", b"id no longer exists in database\n")):
            self.assertEqual(self.judged(lambda q, s, new: (found, b"", 0), outfmt=outfmt), found)
            for plain in (found, lost):
                with self.assertRaisesRegex(ncbi_own.Refused, "length 0"):
                    self.judged(lambda q, s, new: (lost if new else plain, b"", 0), outfmt=outfmt)
        # A query of length 0 is no lost hit.
        empty = b"Query= q\n\nLength=0\n"
        self.assertEqual(self.judged(lambda q, s, new: (empty, b"", 0), outfmt="0"), empty)

    def test_a_table_without_lengths_runs_once_more_with_them(self):
        for outfmt, sized, lost in (("6 qseqid evalue", "6 slen qseqid evalue", b"0\tq\t1e-9\n"),
                                    ("10 delim=; stitle", "10 delim=; slen stitle", b"0;a;b\n"),
                                    ("+07 evalue", "+07 slen evalue", b"# 1\n0\t1e-9\n")):
            formats: list[str] = []
            row = b"title\n"
            self.assertEqual(self.judged(lambda q, s, new: (lost.replace(b"0", b"9", 1) if new == 2 else row, b"", 0),
                                         outfmt=outfmt, formats=formats), row)
            self.assertEqual(formats, [outfmt, *[outfmt, sized] * 2])
            for write, reason in ((lambda q, s, new: (lost if new == 2 else row, b"", 0), "length 0 .* slen"),
                                  (lambda q, s, new: (row, b"", new == 2), "exit .* slen")):
                with self.assertRaisesRegex(ncbi_own.Refused, reason):
                    self.judged(write, outfmt=outfmt)
        for outfmt in ("0", "6", "7 std", "10 slen", "6 qseqid length", "17", "18"):
            self.assertIsNone(ncbi_own.with_length(outfmt))

    def test_ids_go_back_in_every_file_of_a_run(self):
        got = db_search_fixtures.NcbiRun(None, b"1", b"1", SimpleNamespace(master=b"1", sides=[b"1", b"1"]),
                                         SimpleNamespace(files=[("n", b"1")]))
        self.assertEqual(ncbi_own.shown(ncbi_own.mapped(got, lambda data: data + b"2")),
                         [b"1", b"12", b"12", b"12", b"12", "n", b"12"])

    def test_rows_that_cannot_be_judged(self):
        row = {"db": "tests/db", "query": "tests/q.fa", "files": ""}
        for outfmt in ("0", "7", "10", "18"):
            self.assertIsNone(ncbi_own.own_problems(row, "both", [], outfmt))
        for change, side, arguments, outfmt in (
                *(({}, "query", [], outfmt) for outfmt in ("8", "9", "11", "12", "19", "20", "21", "+11", "08")),
                *(({}, "db", [option, "x"], "6") for option in ncbi_own.ID_FILES),
                *(({}, "query", [option, "x"], "6") for option in ncbi_own.STRATEGIES),
                ({"files": "pssm-asn"}, "query", [], "6"), ({"files": "pssm-both"}, "query", [], "6"),
                ({"query": "pssm:x"}, "query", [], "6"), ({"db": "rps-gz:x"}, "db", [], "6"), ({"db": ""}, "db", [], "6")):
            self.assertIsNotNone(ncbi_own.own_problems({**row, **change}, side, arguments, outfmt), (change, arguments, outfmt))

    # A program that takes a -subject search as NCBI does (the title that it shows is that of the first sequence with the
    # hit's id), or shows the hit's own title when its file is named `own`, with the column `slen` first where the format asks
    # for it (0 for a sequence with the title `lost`); and makeblastdb, whose files are the texts of its input.
    PROGRAM = """\
#!%s -I
import os, sys
option = lambda name: sys.argv[sys.argv.index(name) + 1]
records = lambda name: [line[1:].rstrip().split(" ", 1) for line in open(option(name)) if line[0] == ">"]
if "-in" in sys.argv:
    lines = open(option("-in")).read().split("\\n")[:-1]
    extra = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "title")
    title = open(extra).read() if os.path.exists(extra) else ""
    for name, part in (("phr", lines[::2]), ("psq", lines[1::2])):
        open(option("-out") + "." + name, "w").write("".join(part) + (title if name == "phr" else ""))
    open(option("-out") + ".pin", "wb").write(bytes.fromhex("0000000400000001") + bytes(8) + b"offsets")
else:
    queries, subjects = records("-query"), records("-subject")
    for query, _ in queries:
        for one, own in subjects:
            found = next(title for name, title in queries + subjects if name == one)
            length = [0 if own == "lost" else 4] if "slen" in option("-outfmt") else []
            print(*length, query, one, own if os.path.basename(sys.argv[0]) == "own" else found, sep="\\t")
"""

    def programs(self, *names: str) -> Path:
        directory = Path(self.enterContext(tempfile.TemporaryDirectory()))
        for name in names:
            (directory / name).write_text(self.PROGRAM % sys.executable)
            (directory / name).chmod(0o755)
        return directory

    def harness(self, directory: Path, *arguments: str) -> tuple[int, str]:
        """`db_search_fixtures.py --rows-dir directory/rows ARGUMENTS` with directory/LOSAT for LOSAT/."""
        d, text = db_search_fixtures, io.StringIO()
        with mock.patch.multiple(d, ENGINE=directory / "LOSAT", MANIFEST=d.MANIFEST, FROZEN=d.FROZEN), \
                mock.patch.object(d, "no_core_dumps"), contextlib.redirect_stdout(text), \
                mock.patch.object(sys, "argv", ["x", "--rows-dir", str(directory / "rows"), *arguments]):
            return d.main(), text.getvalue()

    def rows_dir(self, *rows: dict[str, str], subjects: bytes = SUBJECTS) -> Path:
        directory = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        (directory / "LOSAT/tests").mkdir(parents=True)
        (directory / "LOSAT/tests/q.fa").write_bytes(self.QUERY)
        (directory / "LOSAT/tests/s.fa").write_bytes(subjects)
        (directory / "rows").mkdir()
        base = dict.fromkeys(db_search_fixtures.COLUMNS, "") | {
            "program": "blastp", "kind": "ncbi", "db": "subject:tests/s.fa", "query": "tests/q.fa",
            "extra_args": "-parse_deflines", "outfmt": "6"}
        for program in db_search_fixtures.PROGRAMS:
            (directory / f"rows/{program}.tsv").write_text("\n".join("\t".join(cells) for cells in (
                db_search_fixtures.COLUMNS, *({**base, **row}.values() for row in rows if program == "blastp"))) + "\n")
        return directory

    def test_a_frozen_row_shows_each_hit_as_itself_and_check_compares_with_it(self):
        directory = self.rows_dir({"row_id": "db.a.6", "covers": "x | ncbi-own: both"}, {"row_id": "db.b.6", "covers": "x"})
        programs = self.programs("blastp", "own")
        self.assertEqual(self.harness(directory, "freeze", "--ncbi-bin", str(programs))[0], 0)
        frozen = directory / "rows/frozen"
        self.assertEqual((frozen / "db.a.6.out").read_bytes(), b"seq1\tseq1\tone\nseq1\tseq2\ttwo\n")
        self.assertEqual((frozen / "db.b.6.out").read_bytes(), b"seq1\tseq1\tquery\nseq1\tseq2\ttwo\n")
        for program, statuses in (("own", ["same", "differs"]), ("blastp", ["differs", "same"])):
            status, text = self.harness(directory, "check", "--losat", str(programs / program))
            self.assertEqual((status, [line.split("\t")[1] for line in text.splitlines()[:2]]), (1, statuses), text)

    def test_a_short_table_is_frozen_only_when_the_run_with_slen_finds_each_hit(self):
        row = {"row_id": "db.a.6", "covers": "x | ncbi-own: both", "outfmt": "6 qseqid sseqid stitle"}
        programs = self.programs("blastp")
        for title, refused in ((b"two", False), (b"lost", True)):
            directory = self.rows_dir(row, subjects=self.SUBJECTS.replace(b"two", title))
            with self.assertRaisesRegex(SystemExit, "column slen") if refused else contextlib.nullcontext():
                self.harness(directory, "freeze", "--ncbi-bin", str(programs))
            self.assertEqual((directory / "rows/frozen/db.a.6.out").exists(), not refused)

    def test_an_own_row_has_no_other_marker_and_no_threads(self):
        row = {"row_id": "r", "kind": "ncbi", "program": "blastp", "db": "d", "query": "q.fa", "extra_args": "", "outfmt": "6",
               "covers": "x | ncbi-own: both"}
        self.assertIn("ncbi-own", db_search_fixtures.threads_contract(row))
        for change in ({"covers": row["covers"] + " | ncbi-valgrind"}, {"covers": row["covers"] + " | ncbi-near: s"}):
            with self.assertRaisesRegex(SystemExit, "no other marker"):
                db_search_fixtures.freeze_own({**row, **change}, Path("/none"), {})

    def test_freeze_keeps_a_row_of_a_changed_input(self):
        row = {"row_id": "db.a.6", "covers": "x | ncbi-changed: the database in version 4"}
        self.assertEqual(db_search_fixtures.changed_input(row), "the database in version 4")
        self.assertIsNone(db_search_fixtures.changed_input({"covers": "ncbi-changed: y"}))
        with self.assertRaises(SystemExit):
            db_search_fixtures.changed_input({"covers": "x | ncbi-changed:"})
        directory = self.rows_dir(row)
        frozen = directory / "rows/frozen/db.a.6.out"
        frozen.parent.mkdir()
        frozen.write_bytes(b"kept\n")
        self.harness(directory, "freeze", "--ncbi-bin", str(self.programs("blastp")))
        self.assertEqual(frozen.read_bytes(), b"kept\n")
        rejection = self.rows_dir({**row, "kind": "losat-rejection", "stdout_bytes": "5",
                                   "covers": row["covers"] + " | expect: no | ncbi-first: 5 bytes"})
        kept = rejection / "rows/frozen/db.a.6.out"
        kept.parent.mkdir()
        kept.write_bytes(b"kept\n")
        self.harness(rejection, "freeze", "--ncbi-bin", str(self.programs("blastp")))
        self.assertEqual(kept.read_bytes(), b"kept\n")
        self.assertIn("ncbi-changed", db_search_fixtures.threads_contract(
            {**row, "kind": "ncbi", "program": "blastp", "db": "d", "query": "q.fa", "extra_args": "", "outfmt": "6"}))

    def test_the_proof_ends_with_1_where_a_row_differs(self):
        """Its workers take the rows of --rows-dir whatever way Python starts processes."""
        apart = self.SUBJECTS.replace(b"seq1", b"seq3")
        directory = self.rows_dir({"row_id": "db.a.6", "covers": "x"}, subjects=apart)
        programs, out = self.programs("blastp"), directory / "proof.tsv"
        arguments = ("own-proof", "--ncbi-bin", str(programs), "--jobs", "1", "--out", str(out))
        self.harness(directory, "freeze", "--ncbi-bin", str(programs))
        method = multiprocessing.get_start_method()
        multiprocessing.set_start_method("spawn", force=True)
        self.addCleanup(multiprocessing.set_start_method, method, force=True)
        status, text = self.harness(directory, *arguments)
        self.assertEqual((status, out.read_text().split("\t")[3:6]), (0, ["both", "apart", "same"]), text)
        manifest = directory / "rows/blastp.tsv"
        kept = manifest.read_text()
        manifest.write_text(kept.replace("\t6\t0\t", "\t6\t1\t"))
        self.assertEqual(self.harness(directory, *arguments)[0], 1)
        self.assertIn("exit 0, frozen 1", out.read_text())
        manifest.write_text(kept)
        (directory / "rows/frozen/db.a.6.out").write_bytes(b"seq1\n")
        self.assertEqual(self.harness(directory, *arguments)[0], 1)

    def test_a_database_is_judged_only_when_makeblastdb_writes_it_again(self):
        engine, programs = Path(self.enterContext(tempfile.TemporaryDirectory())), self.programs("makeblastdb")
        index = bytes.fromhex("0000000400000001") + bytes(8) + b"offsets"
        files = {"pin": index, "phr": b">lcl|a1 t>lcl|b2 u", "psq": b"MAKMAC"}
        for ext, data in files.items():
            (engine / f"d.{ext}").write_bytes(data)
        records = [ncbi_own.Record([b"lcl|a1 t"], b"MAK", taxids=("0",)), ncbi_own.Record([b"lcl|b2 u"], b"MAC", taxids=("0",))]
        database = ncbi_own.Database("d", "p", records, set(files))
        problem = lambda: ncbi_own.problem_of_build(database, engine, programs, {})
        self.assertIsNone(problem())
        names = ncbi_own.new_names([core for record in records for core in record.cores()], [])

        def rebuild() -> bytes:
            with tempfile.TemporaryDirectory() as root:
                shadow = ncbi_own.Shadow(engine, Path(root, "LOSAT"))
                ncbi_own.rebuilt(database, names, engine, shadow, programs, {})
                self.assertEqual((shadow.root / "d.pin").read_bytes(), index)
                return (shadow.root / "d.phr").read_bytes()

        self.assertEqual(rebuild(), b">" + records[0].renamed(names)[0] + b">" + records[1].renamed(names)[0])
        for ext, reason in (("phr", ".phr"), ("psq", ".psq"), ("pin", ".pin")):
            (engine / f"d.{ext}").write_bytes(files[ext] + b"x")
            self.assertIn(reason, problem())
            with self.assertRaisesRegex(ncbi_own.Refused, "other headers or sequences"):
                rebuild()
            (engine / f"d.{ext}").write_bytes(files[ext])
        database.extensions.add("pog")
        self.assertIn("writes no pog", problem())

    def test_a_record_under_the_number_of_another_is_refused(self):
        def value(tag: int, *parts: bytes) -> bytes:
            data = b"".join(parts)
            return bytes([tag, len(data)]) + data

        with tempfile.TemporaryDirectory() as directory:
            for number, refused in ((0, False), (1, True)):
                name = value(0xAA, value(0x30, value(0xA0, value(0x1A, b"BL_ORD_ID")),
                                         value(0xA1, value(0xA0, value(2, bytes([number]))))))
                header = value(0x30, value(0x30, value(0xA0, value(0x1A, b"t")), value(0xA1, value(0x30, name))))
                Path(directory, "d.phr").write_bytes(header)
                Path(directory, "d.psq").write_bytes(b"\0\x0c\0")
                Path(directory, "d.pin").write_bytes(struct.pack(">iii", 4, 1, 1) + b"T" + struct.pack(">i", 4) + b"date"
                                                     + struct.pack(">iqi", 1, 1, 1) + struct.pack(">4i", 0, len(header), 1, 3))
                read = lambda: ncbi_own.read_database(Path(directory), "d", "p", Path("/none"), {})
                if refused:
                    with self.assertRaisesRegex(ncbi_own.Refused, "under the number of another"):
                        read()
                else:
                    self.assertEqual(read().records, [ncbi_own.Record([b"t"], b"M", taxids=("0",))])


if __name__ == "__main__":
    unittest.main()
