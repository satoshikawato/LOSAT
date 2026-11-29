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
import ci_workspace_common as common
import ci_workspace_formal as formal
import ci_workspace_gates as gates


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
    off = base + b"[X_STATS] NEWTONWORKSPACE enabled=0 pooled4_batches=0 workspace_payload_cap_bytes=119728\n" + prep
    on = base + b"[X_STATS] NEWTONWORKSPACE enabled=1 pooled4_batches=1 workspace_payload_cap_bytes=119728\n" + prep
    for target in ("native", "wasm"):
        assert common.validate_diagnostics(common.parse_diagnostics(off), target, "candidate-off")["workspace_reached"] is False
        assert common.validate_diagnostics(common.parse_diagnostics(on), target, "candidate-on")["workspace_reached"] is True
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off), target, "candidate-on"))
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on), target, "candidate-off"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on + base), "native", "candidate-on"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on.replace(b"workspace_payload_cap_bytes=119728", b"workspace_payload_cap_bytes=131073")), "native", "candidate-on"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off.replace(b"busy_lane_rounds=60", b"busy_lane_rounds=81")), "native", "candidate-off"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on.replace(b"pooled4_batches=1", b"pooled4_batches=2")), "native", "candidate-on"))
    rejects(lambda: common.parse_diagnostics(on + b'[PAIR_BUILD] {"builds":1}\n'))
    rejects(lambda: common.parse_diagnostics(on + b'[X_STATS] NEWTONLANES512 batches=1\n'))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off.replace(b"[PREPARED_COMPO] enabled=0", b"[PREPARED_COMPO] enabled=1")), "native", "candidate-off"))
    assert common.strip_diagnostics(on + b"real warning\n") == b"real warning\n"


def environment_contract():
    from unittest.mock import patch
    with patch.dict(common.os.environ, {"LOSAT_X_NEWTONEXACT_LEVEL": "2", "LOSAT_X_PAIR_JOIN": "1", "GLIBC_TUNABLES": "glibc.cpu.hwcaps=AVX512F",
                                      "RUSTFLAGS": "-C target-cpu=native", "CARGO_ENCODED_RUSTFLAGS": "-Ctarget-feature=+avx512f",
                                      "CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS": "-Ctarget-cpu=native"}):
        env = common.clean_environment(common.STATES["candidate-on"])
        assert env["LOSAT_X_NEWTONEXACT_LEVEL"] == "1"
        assert env[common.SWITCH] == "1"
        assert env["LOSAT_X_PAIR_JOIN"] == "0"
        assert env["GLIBC_TUNABLES"] == common.GLIBC_TUNABLES_AVX2
        assert not any(key in env for key in ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS"))
    rejects(lambda: common.clean_environment({"LOSAT_X_NEWTONEXACT_LEVEL": "2"}))
    rejects(lambda: common.clean_environment({"LOSAT_X_PREPARED_COMPO": "1"}))
    rejects(lambda: common.clean_environment({"RUSTFLAGS": "-Ctarget-cpu=native"}))
    rejects(lambda: common.clean_environment({"GLIBC_TUNABLES": ""}))


class ProbeRun(common.Run):
    """Exercise the production search command/row builder without starting children."""
    def __init__(self, path):
        self.repo = self.work = self.evidence = path
        self.phase = "workspace-formal"
        self.baseline = path / "fixed-baseline"
        self.candidate = path / "candidate"
        self.oracle = path / "oracle"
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
                binary = run.baseline if engine == "baseline" else run.candidate
                assert row["command"][3] == str(binary), (engine, row["command"])
                assert row["experiment_environment"] == common.STATES[engine]
                assert row["experiment_environment"]["LOSAT_X_NEWTONEXACT_LEVEL"] == "1"
                assert row["experiment_environment"]["LOSAT_X_PAIR_JOIN"] == "0"
                assert row["experiment_environment"]["LOSAT_X_PREPARED_COMPO"] == "0"
        rejects(lambda: run.search(case, "diamond-default", "measured"))
        diag, _ = run.search(case, "candidate-on", "diagnostic", diagnostic=True)
        assert not diag["formal_timing_eligible"]
        oracle, _ = run.search(case, "ncbi", "oracle")
        assert not oracle["formal_timing_eligible"]
        rows, effects = formal.summarize(run, [case], {case["name"]: list(formal.ENGINES)})
        assert len(rows) == 3 and len(effects) == 1
        assert sum(row["formal_timing_eligible"] for row in run.rows) == 9
        assert all(row["retained_trials"] == 3 for row in rows)
        # Regression: a phase-name mismatch must fail at summary, not silently produce a speed result.
        run.phase = "formal"
        row, _ = run.search(case, "candidate-on", "measured", 3)
        assert not row["formal_timing_eligible"]
        run.rows[0]["formal_timing_eligible"] = True
        rejects(lambda: formal.summarize(run, [case], {case["name"]: list(formal.ENGINES)}))


def source_contract():
    for name in ("ci_workspace_common.py", "ci_workspace_gates.py", "ci_workspace_formal.py", "ci_workspace_selfcheck.py"):
        ast.parse((ROOT / name).read_text(), filename=name)
    import yaml
    workflow_path = ROOT / "ci_workspace.yml"
    if not workflow_path.is_file():
        workflow_path = ROOT.parent.parent / ".github/workflows/experimental-avx2-workspace.yml"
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
    for name in gates.COMMON_TESTS:
        assert "fn " + name.rsplit("::", 1)[-1] + "(" in tests, name
    assert set(common.CANDIDATE_STATES) <= set(formal.ENGINES)
    assert len(gates.COMMON_TESTS) == 6
    assert len(formal.ENGINES) * 5 * 4 + 5 == 65
    assert len(formal.ENGINES) * 5 * 3 == 45
    assert gates.TEST_PROFILE_ENV == {"CARGO_PROFILE_TEST_OPT_LEVEL": "1", "CARGO_PROFILE_TEST_DEBUG": "line-tables-only"}
    assert all(state["LOSAT_X_NEWTONEXACT_LEVEL"] == "1" for state in common.STATES.values())
    assert {name: state[common.SWITCH] for name, state in common.STATES.items()} == {"baseline": "0", "candidate-off": "0", "candidate-on": "1"}
    assert workflow["concurrency"]["cancel-in-progress"] == "true"


if __name__ == "__main__":
    source_contract()
    diagnostics()
    environment_contract()
    with contextlib.redirect_stdout(io.StringIO()):
        row_contract()
    result = {"status": "pass", "scope": "harness-only; no Rust build, NCBI search or performance measurement",
              "checks": ["Python AST", "workflow YAML identities and bash syntax", "exact unit-name presence",
                         "three-state baseline/candidate executable selection", "exactly nine retained eligible rows for three states",
                         "warmup/diagnostic/oracle exclusion", "phase mismatch cannot produce a summary",
                         "F4 workspace reach and duplicate/wrong-state counter rejection", "LEVEL1 ceiling, fixed glibc IFUNC mask, and code-generation override removal", "prepared/pair isolation", "DIAMOND execution rejected by engine selection", "real stderr preserved"]}
    (ROOT / "ci_workspace_selfcheck.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
