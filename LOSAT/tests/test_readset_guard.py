"""Tests of readset_guard.py's trace reader, candidate list, allow table and row comparison (no binary, no strace)."""
from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import readset_guard as guard  # noqa: E402

ROOT = Path("/w/row")
# strace >= 5.15 with -y prints the working directory of AT_FDCWD (ws strace 5.16, Ubuntu 24.04's 6.8).
AT = "AT_FDCWD</w/row>"


class OpenedReads(unittest.TestCase):
    def test_reads_are_opens_without_writing_under_the_root(self) -> None:
        trace = "\n".join([
            f'7 openat({AT}, "n5.nin", O_RDONLY|O_CLOEXEC) = 3</w/row/n5.nin>',
            f'7 openat({AT}, "/w/row/dbs/p5.pin", O_RDWR) = 4</w/row/dbs/p5.pin>',
            f'7 openat({AT}, "out.txt", O_WRONLY|O_CREAT|O_TRUNC|O_CLOEXEC, 0666) = 5</w/row/out.txt>',
            f'7 openat({AT}, "dbs", O_RDONLY|O_NONBLOCK|O_CLOEXEC|O_DIRECTORY) = 6</w/row/dbs>',
            f'7 openat({AT}, "n5.nal", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
            f'7 openat({AT}, "/etc/ld.so.cache", O_RDONLY|O_CLOEXEC) = 3</etc/ld.so.cache>',
            f'7 openat({AT}, "n5.nsq", O_PATH) = 7</w/row/n5.nsq>',
            f'7 openat({AT}, "/w/rowx/a", O_RDONLY) = 8</w/rowx/a>',
            f'7 newfstatat({AT}, "n5.nhr", {{st_mode=S_IFREG|0644, st_size=1024, ...}}, 0) = 0',
            '7 openat2(3</w/row/dbs>, "d5.pin", {flags=O_RDONLY|O_CLOEXEC, resolve=0, mode=0}, 24) = 9</w/row/dbs/d5.pin>',
            '7 open("n5.nsq", O_RDONLY) = 10</w/row/n5.nsq>',
        ])
        self.assertEqual(guard.opened_reads(trace, ROOT), {"n5.nin", "dbs/p5.pin", "dbs/d5.pin", "n5.nsq"})

    def test_flags_come_from_the_flags_field_only(self) -> None:
        root = Path("/w/O_WRONLY.O_PATH/row")
        at = f"AT_FDCWD<{root}>"
        trace = "\n".join([
            f'7 openat({at}, "O_DIRECTORY.fa", O_RDONLY|O_CLOEXEC) = 3<{root}/O_DIRECTORY.fa>',
            f'7 openat({at}, "log", O_WRONLY|O_CREAT|O_APPEND|O_CLOEXEC, 0666) = 4<{root}/log>',
        ])
        self.assertEqual(guard.opened_reads(trace, root), {"O_DIRECTORY.fa"})

    def test_an_open_split_by_another_thread_is_joined(self) -> None:
        trace = "\n".join([
            f'8 openat({AT}, "taxdb.bti", O_RDONLY|O_CLOEXEC <unfinished ...>',
            f'9 openat({AT}, "n5.nhr", O_RDONLY|O_CLOEXEC) = 4</w/row/n5.nhr>',
            '8 <... openat resumed>) = 3</w/row/taxdb.bti>',
        ])
        self.assertEqual(guard.opened_reads(trace, ROOT), {"taxdb.bti", "n5.nhr"})


class AbsentPaths(unittest.TestCase):
    TRACE = "\n".join([
        f'7 openat({AT}, "n5.pal", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
        f'7 newfstatat({AT}, "index.alx", 0x7ffc4d5e8a10, 0) = -1 ENOENT (No such file or directory)',
        '7 openat(3</w/row/dbs>, "d5.pal", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
        f'7 statx({AT}, "/w/row/n5.pin", AT_STATX_SYNC_AS_STAT, STATX_ALL, 0x7ffc4d5e8a10) = -1 ENOENT (No such file or directory)',
        '7 access("blastn.ini", R_OK) = -1 ENOENT (No such file or directory)',
        f'7 openat({AT}, "nodir/x.nal", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
        f'7 openat({AT}, "n5.nin", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
        f'7 openat({AT}, "/etc/blast.ini", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
        f'7 openat({AT}, "../row2/x", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
        f'7 openat({AT}, "n5.nhr", O_RDONLY|O_CLOEXEC) = 3</w/row/n5.nhr>',
        f'7 newfstatat({AT}, "n5.nsq", 0x7ffc4d5e8a10, 0) = -1 EACCES (Permission denied)',
        f'8 newfstatat({AT}, "h4.nsd",  <unfinished ...>',
        f'9 openat({AT}, "nq.fa", O_RDONLY|O_CLOEXEC) = 4</w/row/nq.fa>',
        '8 <... newfstatat resumed>0x7ffc4d5e8a10, 0) = -1 ENOENT (No such file or directory)',
    ])

    def test_paths_looked_for_and_not_found_under_the_root(self) -> None:
        self.assertEqual(guard.absent_paths(self.TRACE, ROOT), {
            "n5.pal", "index.alx", "dbs/d5.pal", "n5.pin", "blastn.ini", "nodir/x.nal", "n5.nin", "h4.nsd"})

    def test_candidates_are_in_a_directory_of_the_corpus_and_not_its_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            corpus = Path(tmp)
            (corpus / "dbs").mkdir()
            (corpus / "n5.nin").write_bytes(b"")
            self.assertEqual(guard.candidates(self.TRACE, ROOT, corpus),
                             ["blastn.ini", "dbs/d5.pal", "h4.nsd", "index.alx", "n5.pal", "n5.pin"])

    def test_candidates_exclude_outputs_written_or_created_by_the_base_run(self) -> None:
        trace = "\n".join([
            f'7 statx({AT}, "/w/row/mk.ndb", AT_STATX_SYNC_AS_STAT, STATX_ALL, 0x1) = -1 ENOENT (No such file or directory)',
            f'7 openat({AT}, "/w/row/mk.ndb", O_RDWR|O_CREAT|O_TRUNC|O_CLOEXEC, 0664) = 6</w/row/mk.ndb>',
            f'7 statx({AT}, "/w/row/mk.ndb-lock", AT_STATX_SYNC_AS_STAT, STATX_ALL, 0x1) = -1 ENOENT (No such file or directory)',
            f'7 openat({AT}, "/w/row/mk.ndb-lock", O_RDWR|O_CREAT|O_CLOEXEC, 0664) = 7</w/row/mk.ndb-lock>',
            f'7 statx({AT}, "/w/row/mk.nin", AT_STATX_SYNC_AS_STAT, STATX_ALL, 0x1) = -1 ENOENT (No such file or directory)',
            f'7 statx({AT}, "/w/row/mk.nal", AT_STATX_SYNC_AS_STAT, STATX_ALL, 0x1) = -1 ENOENT (No such file or directory)',
        ])
        with tempfile.TemporaryDirectory() as td:
            self.assertEqual(guard.candidates(trace, ROOT, Path(td), {"mk.nin"}), ["mk.nal"])


class Allow(unittest.TestCase):
    def test_allow_rows_match_row_and_path_globs(self) -> None:
        allow = [{"rows": "blastn-*", "path": "*.nhr"}]
        self.assertTrue(guard.allowed(allow, "blastn-db", "n5.nhr"))
        self.assertFalse(guard.allowed(allow, "blastp-db", "n5.nhr"))
        self.assertFalse(guard.allowed(allow, "blastn-db", "n5.nsq"))

    def test_allow_rows_cite_ncbi_and_the_condition(self) -> None:
        cited = {"rows": "makeprofiledb", "path": "in/*.smp", "ncbi": "app/makeprofiledb/makeprofiledb.cpp:1374-1382",
                 "condition": "each .smp file the -in list names"}
        self.assertEqual(guard.allow_errors([cited]), [])
        for bad in ({**cited, "ncbi": ""}, {**cited, "ncbi": "makeprofiledb"}, {**cited, "condition": " "},
                    {"rows": "r", "path": "p", "ncbi": None, "condition": None}):
            self.assertEqual(len(guard.allow_errors([bad])), 1, bad)

    def test_dir_walk_allows_every_file_of_an_oid_test(self) -> None:
        # blastdbcheck -dir tests each OID once for the whole walk (NCBI 2.17.0 blastdbcheck.cpp:1083,
        # :479-483), so a later volume may open none of the files of an OID test, which the prediction
        # names for every volume: its headers, sequences and each id index whose ids it looks up
        # (string, GI, trace id; LOSAT/core/src/seqdb/db_use.rs `IdLookups::Held`). Row blastdbcheck-dir-rec
        # met it on the GI index of the corpus's database gm. The files the opening reads stay unallowed.
        allow = guard.read_tsv(guard.ALLOW)
        for row in ("blastdbcheck-dir", "blastdbcheck-dir-rec"):
            for kind in "np":
                for ext in ("hr", "sq", "si", "sd", "ni", "nd", "ti", "td"):
                    self.assertTrue(guard.allowed(allow, row, f"gm.{kind}{ext}"), (row, kind + ext))
            for path in ("gm.nal", "gm.nin", "gm.ndb", "dbs/d5.pin", "dbs/d5.pdb", "dbs/da.pal"):
                self.assertFalse(guard.allowed(allow, row, path), (row, path))


class Compare(unittest.TestCase):
    def test_known_findings_pass_and_flip(self) -> None:
        row = {"row": "r", "known": "leak:dbs/p5.pin@D40,over:taxdb.bti@D35"}
        self.assertEqual(guard.compare(row, ["leak:dbs/p5.pin", "over:taxdb.bti"]), [])
        messages = guard.compare(row, ["leak:dbs/p5.pin", "leak:nq.fa"])
        self.assertEqual(len(messages), 2)
        self.assertIn("leak:nq.fa (not in known", messages[0])
        self.assertIn("over:taxdb.bti of D35 no longer found", messages[1])


if __name__ == "__main__":
    unittest.main()
