#!/usr/bin/env python3
"""Local evidence-harness contract checks; no Rust or real search is run."""
from __future__ import annotations
import ast
import contextlib
import io
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import ci_newton_common as common
import ci_newton_formal as formal
import ci_newton_gates as gates


def rejects(call):
    try:
        call()
    except (ValueError, RuntimeError):
        return
    raise AssertionError("invalid harness input was accepted")


def diagnostics():
    phases = ("prefetch_prepare", "redo_prepare", "range", "adjust", "lookup", "prefix", "input",
              "newton", "matrix", "redo_dp", "trace_walk", "edit_copy", "handoff")
    prepared = {key: 0 for key in ("enabled", "built", "hits", "misses", "declined", "dropped", "max_entries", "max_bytes")}
    prepared.update({name + suffix: 0 for name in phases for suffix in ("_ns", "_calls")})
    prepared["newton_ns"] = 100
    prepared["newton_calls"] = 1
    base = b"[X_STATS] NEWTONLANES prefetched=8 hits=8 misses=0 unused=0 batches=1 lane_rounds=80 busy_lane_rounds=60\n"
    prep = ("[PREPARED_COMPO] " + " ".join(k + "=" + str(v) for k, v in prepared.items()) + "\n").encode()
    f4 = base + prep
    f8 = base + b"[X_STATS] NEWTONLANES8 batches8=1 rounds8=10 tail_rounds=2\n" + b"[X_STATS] NEWTONLANES512 batches=1 pooled4_batches=0 workspace_payload_cap_bytes=359152\n" + prep
    assert common.validate_diagnostics(common.parse_diagnostics(f4), "native", "candidate-f4")["avx512_reached"] is False
    assert common.validate_diagnostics(common.parse_diagnostics(f4), "wasm", "candidate-f8")["avx512_reached"] is False
    assert common.validate_diagnostics(common.parse_diagnostics(f8), "native", "candidate-f8")["avx512_reached"] is True
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(f4), "native", "candidate-f8"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(f8), "native", "candidate-f4"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(f8 + base), "native", "candidate-f8"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(f8.replace(b"workspace_payload_cap_bytes=359152", b"workspace_payload_cap_bytes=1048576")), "native", "candidate-f8"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(f4.replace(b"busy_lane_rounds=60", b"busy_lane_rounds=81")), "native", "candidate-f4"))
    rejects(lambda: common.parse_diagnostics(f8 + b'[PAIR_BUILD] {"builds":1}\n'))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(f4.replace(b"enabled=0", b"enabled=1")), "native", "candidate-f4"))
    assert common.strip_diagnostics(f8 + b"real warning\n") == b"real warning\n"


class ProbeRun(common.Run):
    """Exercise the production search command/row builder without starting children."""
    def __init__(self, path):
        self.repo = self.work = self.evidence = path
        self.phase = "newton-formal"
        self.baseline = path / "fixed-baseline"
        self.candidate = path / "candidate"
        self.oracle = path / "oracle"
        self.diamond = None
        self.rows = []
        self.records = []
        self.databases = {}
        self._bytes = {}
    def database(self, case):
        record = {"command": {"wall_seconds": 2.0, "max_rss_kib": 100}}
        result = (self.repo / "db", None, record)
        self.databases[str(case["subject"])] = result
        return result
    def command(self, label, argv, *, env, **kwargs):
        row = {"label": label, "command": list(map(str, argv)), "returncode": 0, "timeout": False,
               "environment": env, "wall_seconds": 10.0, "user_seconds": 9.0,
               "system_seconds": 1.0, "max_rss_kib": 200, "major_page_faults": 0,
               "minor_page_faults": 1, "filesystem_inputs": 0, "filesystem_outputs": 1}
        self.records.append(row)
        self._bytes[label] = b""
        return row
    def bytes(self, row, kind="stdout"):
        return self._bytes[row["label"]]
    def append(self, name, value):
        pass


def row_contract():
    with tempfile.TemporaryDirectory() as temporary:
        run = ProbeRun(Path(temporary))
        case = {"name": "synthetic-harness-case", "mode": "blastp", "query": run.repo / "q", "subject": run.repo / "s", "kind": "prot"}
        for engine in formal.ENGINES:
            warm, _ = run.search(case, engine, "warmup")
            assert warm["formal_timing_eligible"] is False
            for trial in range(3):
                row, _ = run.search(case, engine, "measured", trial)
                assert row["formal_timing_eligible"] is True
                binary = run.baseline if engine in ("baseline", "baseline-level2") else run.candidate
                assert row["command"][3] == str(binary), (engine, row["command"])
                assert row["experiment_environment"] == common.STATES[engine]
                assert row["experiment_environment"]["LOSAT_X_PAIR_JOIN"] == "0"
                assert row["experiment_environment"]["LOSAT_X_PREPARED_COMPO"] == "0"
        diag, _ = run.search(case, "candidate-f8", "diagnostic", diagnostic=True)
        assert not diag["formal_timing_eligible"]
        oracle, _ = run.search(case, "ncbi", "oracle")
        assert not oracle["formal_timing_eligible"]
        rows, effects = formal.summarize(run, [case], {case["name"]: list(formal.ENGINES)})
        assert len(rows) == 4 and len(effects) == 1
        assert sum(row["formal_timing_eligible"] for row in run.rows) == 12
        assert all(row["retained_trials"] == 3 for row in rows)
        # Regression: a phase-name mismatch must fail at summary, not silently produce a speed result.
        run.phase = "formal"
        row, _ = run.search(case, "candidate-f8", "measured", 3)
        assert not row["formal_timing_eligible"]
        run.rows[0]["formal_timing_eligible"] = True
        rejects(lambda: formal.summarize(run, [case], {case["name"]: list(formal.ENGINES)}))


def source_contract():
    for name in ("ci_newton_common.py", "ci_newton_gates.py", "ci_newton_formal.py", "ci_newton_selfcheck.py"):
        ast.parse((ROOT / name).read_text(), filename=name)
    import yaml
    workflow_path = ROOT / "ci_newton.yml"
    if not workflow_path.is_file():
        workflow_path = ROOT.parent.parent / ".github/workflows/experimental-newton8.yml"
    workflow = yaml.load(workflow_path.read_text(), Loader=yaml.BaseLoader)
    assert workflow["on"]["push"]["branches"] == [common.BRANCH.removeprefix("refs/heads/")]
    assert workflow["env"]["BASELINE_SHA"] == common.BASELINE_SHA
    assert workflow["jobs"]["formal"]["needs"] == ["native_gate", "wasm_gate"]
    for job in workflow["jobs"].values():
        for step in job["steps"]:
            if "run" in step:
                subprocess.run(["bash", "-n"], input=step["run"].encode(), check=True)
    tests_path = ROOT / "candidate/LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs"
    if not tests_path.is_file():
        tests_path = ROOT.parent.parent / "LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs"
    tests = tests_path.read_text()
    for name in gates.COMMON_TESTS + (gates.AVX_TEST,):
        assert "fn " + name.rsplit("::", 1)[-1] + "(" in tests, name
    assert set(common.CANDIDATE_STATES) <= set(formal.ENGINES)
    assert common.STATES["baseline-level2"][common.SWITCH] == "2"


if __name__ == "__main__":
    source_contract()
    diagnostics()
    with contextlib.redirect_stdout(io.StringIO()):
        row_contract()
    result = {"status": "pass", "scope": "harness-only; no Rust build, NCBI search or performance measurement",
              "checks": ["Python AST", "workflow YAML identities and bash syntax", "exact unit-name presence",
                         "four-state baseline/candidate executable selection", "exactly twelve retained eligible rows for four states",
                         "warmup/diagnostic/oracle exclusion", "phase mismatch cannot produce a summary",
                         "AVX-512 reach and duplicate/wrong-state counter rejection", "prepared/pair isolation", "real stderr preserved"]}
    (ROOT / "ci_newton_selfcheck.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
