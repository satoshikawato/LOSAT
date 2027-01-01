"""Tests of wasm_performance.py: `execute` on synthetic subprocesses, and `validate_thread_evidence`.

No NCBI counterpart: the subprocesses exercise the harness only and never certify a search. The
thread records follow NCBI's prelim_stage.cpp, cited at the tests.
"""

import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import wasm_performance as perf


class GateTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.addCleanup(self.temp.cleanup)

    def execute(self, script, timeout=5):
        return perf.execute(
            [sys.executable, "-c", script, "-out", "unused"],
            self.root,
            self.root / "run",
            os.environ.copy(),
            timeout,
        )

    def test_bad_exit_even_with_expected_output(self):
        result = self.execute(
            "import pathlib,sys;pathlib.Path(sys.argv[-1]).write_bytes(b'');sys.exit(7)"
        )
        self.assertEqual(result["status"], "BAD_EXIT")
        # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
        # Exact recorded endpoints cover the same process lifetime on failure.
        self.assertGreater(result["monotonic_end"], result["monotonic_start"])
        self.assertEqual(result["wall_seconds"], result["monotonic_end"] - result["monotonic_start"])

    def test_missing_output(self):
        self.assertEqual(self.execute("pass")["status"], "MISSING_OUTPUT")

    def test_timeout_never_zero_time_pass(self):
        result = self.execute("import time;time.sleep(5)", timeout=0.05)
        self.assertEqual(result["status"], "TIMEOUT")
        self.assertGreater(result["wall_seconds"], 0)

    # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
    # An early host timer wake must not terminate a search before its deadline.
    def test_early_watchdog_wake_preserves_success_and_cancellation(self):
        timer = perf.threading.Timer
        with mock.patch.object(perf.threading, "Timer", side_effect=lambda interval, callback: timer(0.001, callback)):
            result = self.execute(
                "import time,pathlib,sys;time.sleep(0.08);pathlib.Path(sys.argv[-1]).write_bytes(b'ok')",
                timeout=0.5,
            )
        self.assertEqual(result["status"], "PASS")
        self.assertGreaterEqual(result["watchdog_clocks"]["early_wakeups"], 1)
        self.assertNotIn("fired", result["watchdog_clocks"])

    # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
    # The same early wake still terminates a hung child at the monotonic deadline.
    def test_early_watchdog_wake_still_expires_at_monotonic_deadline(self):
        timer = perf.threading.Timer
        with mock.patch.object(perf.threading, "Timer", side_effect=lambda interval, callback: timer(0.001, callback)):
            result = self.execute("import time;time.sleep(5)", timeout=0.07)
        self.assertEqual(result["status"], "TIMEOUT")
        clocks = result["watchdog_clocks"]
        self.assertGreaterEqual(clocks["fired"]["monotonic"] - clocks["started"]["monotonic"], 0.07)

    def test_default_omission_is_preserved(self):
        catalog = perf.authority.load_catalog(
            perf.ROOT, perf.authority.resolve_git_head_sha(perf.ROOT)
        )
        case = catalog.blastp_cases["pairwise_default_serial"]
        _, argv = catalog.blastp_audit.build_commands(
            case, Path("oracle"), Path("LOSAT"), self.root
        )
        self.assertNotIn("-max_target_seqs", argv)

    def test_readonly_output_directory(self):
        (self.root / "run").mkdir()
        with self.assertRaises(FileExistsError):
            self.execute("pass")


if __name__ == "__main__":
    unittest.main()


# NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:177-188
class ThreadEvidenceTests(unittest.TestCase):
    def record(self):
        import json
        lines = ["[losat-thread-pool] program=blastn requested_threads=2 pool_threads=2 caller_participates=true",
                 "[losat-thread-stage] program=blastn stage=subjects work_items=1 parallel_selected=false",
                 "[losat-thread-stage] program=blastn stage=dp_traceback work_items=8 parallel_selected=true"]
        for event in ["spawn_attempt", "spawned", "ready", "exited"]:
            for tid in [1]:
                lines.append("[losat-wasi-event] " + json.dumps(dict(event=event, tid=tid, code=0)))
        return "\n".join(lines)

    def test_serial_subject_stage_does_not_shrink_dp_pool(self):
        value = perf.validate_thread_evidence(self.record(), 2, "threaded")
        self.assertEqual(value["pool_threads"], 2)
        self.assertEqual(value["host_worker_counts"]["ready"], 1)

    def test_pool_label_case_differs_from_stage_program(self):
        text = self.record().replace("[losat-thread-pool] program=blastn", "[losat-thread-pool] program=BLASTX")
        text = text.replace("[losat-thread-stage] program=blastn", "[losat-thread-stage] program=blastx")
        self.assertIn("program=BLASTX", text)
        self.assertEqual(perf.validate_thread_evidence(text, 2, "threaded")["pool_threads"], 2)

    def test_stage_of_another_program_fails(self):
        text = self.record().replace("[losat-thread-stage] program=blastn", "[losat-thread-stage] program=blastp")
        with self.assertRaises(perf.GateFailure):
            perf.validate_thread_evidence(text, 2, "threaded")

    def test_missing_or_contradictory_worker_events_fail(self):
        for bad in [self.record().replace('"ready"', '"missing"', 1),
                    self.record().replace('caller_participates=true', 'caller_participates=false'),
                    self.record().replace('"code": 0', '"code": 1'),
                    self.record().replace('pool_threads=2', 'pool_threads=1'),
                    'effective_threads=2 parallel=false']:
            with self.assertRaises(perf.GateFailure):
                perf.validate_thread_evidence(bad, 2, "threaded")
