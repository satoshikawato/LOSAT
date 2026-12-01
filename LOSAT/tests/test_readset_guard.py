"""Tests of readset_guard.py's trace reader and row comparison (no binary, no strace)."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import readset_guard as guard  # noqa: E402

ROOT = Path("/w/row")


class OpenedReads(unittest.TestCase):
    def test_reads_are_opens_without_writing_under_the_root(self) -> None:
        trace = "\n".join([
            '7 openat(AT_FDCWD, "n5.nin", O_RDONLY|O_CLOEXEC) = 3</w/row/n5.nin>',
            '7 openat(AT_FDCWD, "dbs/p5.pin", O_RDWR) = 4</w/row/dbs/p5.pin>',
            '7 openat(AT_FDCWD, "out.txt", O_WRONLY|O_CREAT|O_TRUNC|O_CLOEXEC, 0666) = 5</w/row/out.txt>',
            '7 openat(AT_FDCWD, "dbs", O_RDONLY|O_NONBLOCK|O_CLOEXEC|O_DIRECTORY) = 6</w/row/dbs>',
            '7 openat(AT_FDCWD, "n5.nal", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)',
            '7 openat(AT_FDCWD, "/etc/ld.so.cache", O_RDONLY|O_CLOEXEC) = 3</etc/ld.so.cache>',
            '7 openat(AT_FDCWD, "n5.nsq", O_PATH) = 7</w/row/n5.nsq>',
            '7 openat(AT_FDCWD, "/w/rowx/a", O_RDONLY) = 8</w/rowx/a>',
        ])
        self.assertEqual(guard.opened_reads(trace, ROOT), {"n5.nin", "dbs/p5.pin"})

    def test_an_open_split_by_another_thread_is_joined(self) -> None:
        trace = "\n".join([
            '8 openat(AT_FDCWD, "taxdb.bti", O_RDONLY|O_CLOEXEC <unfinished ...>',
            '9 openat(AT_FDCWD, "n5.nhr", O_RDONLY|O_CLOEXEC) = 4</w/row/n5.nhr>',
            '8 <... openat resumed>) = 3</w/row/taxdb.bti>',
        ])
        self.assertEqual(guard.opened_reads(trace, ROOT), {"taxdb.bti", "n5.nhr"})


class Compare(unittest.TestCase):
    def test_known_findings_pass_and_flip(self) -> None:
        row = {"row": "r", "known": "leak:dbs/p5.pin@D40,over:taxdb.bti@D35"}
        self.assertEqual(guard.compare(row, ["leak:dbs/p5.pin", "over:taxdb.bti"]), [])
        messages = guard.compare(row, ["leak:dbs/p5.pin", "leak:nq.fa"])
        self.assertEqual(len(messages), 2)
        self.assertIn("leak:nq.fa (not in known", messages[0])
        self.assertIn("over:taxdb.bti of D35 no longer found", messages[1])

    def test_allow_rows_match_row_and_path_globs(self) -> None:
        allow = [{"rows": "blastn-*", "path": "*.nhr"}]
        self.assertTrue(guard.allowed(allow, "blastn-db", "n5.nhr"))
        self.assertFalse(guard.allowed(allow, "blastp-db", "n5.nhr"))
        self.assertFalse(guard.allowed(allow, "blastn-db", "n5.nsq"))


if __name__ == "__main__":
    unittest.main()
