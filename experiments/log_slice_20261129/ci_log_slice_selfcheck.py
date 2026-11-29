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
import ci_log_slice_common as common
import ci_log_slice_formal as formal
import ci_log_slice_gates as gates
import ci_log_slice_handoff as handoff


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
    prepared["newton_ns"], prepared["newton_calls"] = 100, 1
    base = b"[X_STATS] NEWTONLANES prefetched=8 hits=8 misses=0 unused=0 batches=1 lane_rounds=80 busy_lane_rounds=60\n"
    base += b"[X_STATS] NEWTONWORKSPACE enabled=0 pooled4_batches=0 workspace_payload_cap_bytes=119728\n"
    base += ("[PREPARED_COMPO] " + " ".join(k + "=" + str(v) for k, v in prepared.items()) + "\n").encode()
    off = base + b"[X_STATS] LOGSLICE enabled=0 slices=0 values=0 mode=unused\n"
    for target, mode in (("native", "fused"), ("wasm", "emulated")):
        on = base + ("[X_STATS] LOGSLICE enabled=1 slices=10 values=4000 mode=" + mode + "\n").encode()
        assert common.validate_diagnostics(common.parse_diagnostics(off), target, "candidate-off")["log_slice_reached"] is False
        assert common.validate_diagnostics(common.parse_diagnostics(on), target, "candidate-on")["log_slice_reached"] is True
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off), target, "candidate-on"))
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on), target, "candidate-off"))
        other = "emulated" if mode == "fused" else "fused"
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on.replace(("mode=" + mode).encode(), ("mode=" + other).encode())), target, "candidate-on"))
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on + base), target, "candidate-on"))
        rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(on.replace(b"slices=10", b"slices=0")), target, "candidate-on"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off.replace(b"workspace_payload_cap_bytes=119728", b"workspace_payload_cap_bytes=131073")), "native", "candidate-off"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off.replace(b"busy_lane_rounds=60", b"busy_lane_rounds=81")), "native", "candidate-off"))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off.replace(b"pooled4_batches=0", b"pooled4_batches=1")), "native", "candidate-off"))
    rejects(lambda: common.parse_diagnostics(off + b'[PAIR_BUILD] {"builds":1}\n'))
    rejects(lambda: common.parse_diagnostics(off + b'[X_STATS] NEWTONLANES512 batches=1\n'))
    rejects(lambda: common.validate_diagnostics(common.parse_diagnostics(off.replace(b"[PREPARED_COMPO] enabled=0", b"[PREPARED_COMPO] enabled=1")), "native", "candidate-off"))
    rejects(lambda: common.parse_diagnostics(off.replace(b"mode=unused", b"mode=automatic")))
    assert common.strip_diagnostics(off + b"real warning\n") == b"real warning\n"


def environment_contract():
    from unittest.mock import patch
    with patch.dict(common.os.environ, {"LOSAT_X_NEWTONEXACT_LEVEL": "2", "LOSAT_X_PAIR_JOIN": "1", "GLIBC_TUNABLES": "glibc.cpu.hwcaps=AVX512F",
                                      "RUSTFLAGS": "-C target-cpu=native", "CARGO_ENCODED_RUSTFLAGS": "-Ctarget-feature=+avx512f",
                                      "CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS": "-Ctarget-cpu=native", "CARGO_PROFILE_RELEASE_LTO": "false"}):
        env = common.clean_environment(common.STATES["candidate-on"])
        assert env["LOSAT_X_NEWTONEXACT_LEVEL"] == "1"
        assert env[common.SWITCH] == "1"
        assert env["LOSAT_X_PAIR_JOIN"] == "0"
        assert env["LOSAT_X_NEWTON_WORKSPACE"] == "0"
        assert env["GLIBC_TUNABLES"] == common.GLIBC_TUNABLES_AVX2
        assert not any(key in env for key in ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS", "CARGO_PROFILE_RELEASE_LTO"))
    rejects(lambda: common.clean_environment({"LOSAT_X_NEWTONEXACT_LEVEL": "2"}))
    rejects(lambda: common.clean_environment({"LOSAT_X_PREPARED_COMPO": "1"}))
    rejects(lambda: common.clean_environment({"LOSAT_X_NEWTON_WORKSPACE": "1"}))
    rejects(lambda: common.clean_environment({"RUSTFLAGS": "-Ctarget-cpu=native"}))
    rejects(lambda: common.clean_environment({"CARGO_PROFILE_RELEASE_LTO": "false"}))
    rejects(lambda: common.clean_environment({"GLIBC_TUNABLES": ""}))


class ProbeRun(common.Run):
    """Exercise the production search command/row builder without starting children."""
    def __init__(self, path):
        self.repo = self.work = self.evidence = path
        self.phase = "log-slice-formal"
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
                assert row["experiment_environment"]["LOSAT_X_NEWTON_WORKSPACE"] == "0"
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


def staged_source(name):
    for path in (ROOT / "candidate" / name, ROOT.parent.parent / name,
                 ROOT.parent / "avx2_workspace_stage/candidate" / name):
        if path.is_file():
            return path
    raise FileNotFoundError(name)


def source_contract():
    for path in sorted(ROOT.glob("ci_log_slice_*.py")):
        ast.parse(path.read_text(), filename=path.name)
    import yaml
    workflow_path = ROOT / "ci_log_slice.yml"
    if not workflow_path.is_file():
        workflow_path = ROOT.parent.parent / ".github/workflows/experimental-log-slice.yml"
    workflow = yaml.load(workflow_path.read_text(), Loader=yaml.BaseLoader)
    assert workflow["on"]["push"]["branches"] == [common.BRANCH.removeprefix("refs/heads/")]
    assert workflow["env"]["BASELINE_SHA"] == common.BASELINE_SHA
    assert workflow["jobs"]["formal"]["needs"] == ["baseline_build", "native_gate", "wasm_gate"]
    assert "needs" not in workflow["jobs"]["preflight"]
    assert workflow["jobs"]["baseline_build"]["needs"] == ["preflight"]
    assert workflow["jobs"]["native_gate"]["needs"] == ["preflight"]
    assert workflow["jobs"]["wasm_gate"]["needs"] == ["preflight"]
    for name, job in workflow["jobs"].items():
        for step in job["steps"]:
            if "run" in step:
                subprocess.run(["bash", "-n"], input=step["run"].encode(), check=True)
            if name == "formal":
                assert not step.get("uses", "").startswith("Swatinem/rust-cache")
                assert "cargo build" not in step.get("run", "")
            if "upload-artifact@" in step.get("uses", ""):
                upload = step["with"]
                assert upload["retention-days"] == "1"
                if "-executable-" in upload["name"]:
                    assert upload["path"].startswith("build-handoff/")
                    assert step.get("if", "success()") != "always()"
                else:
                    assert upload["path"].startswith("evidence/")
    newton = staged_source("LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs")
    assert common.sha(newton) == "c2e0f21cf377330fd63a81a94d8121319d4dd41029514720520ee10f4f8aa37a"
    for name in gates.COMMON_TESTS:
        assert "fn " + name.rsplit("::", 1)[-1] + "(" in newton.read_text(), name
    for name in gates.LOG_TESTS:
        file = "glibc_fma_libm_slice_tests.rs" if "::slice_tests::" in name else "x_logclone_tests.rs"
        assert "fn " + name.rsplit("::", 1)[-1] + "(" in staged_source("LOSAT/src/utils/" + file).read_text()
    assert len(gates.REVIEWED_RUNTIME_SHA256) == 6
    for name, digest in gates.REVIEWED_RUNTIME_SHA256.items():
        assert common.sha(staged_source(name)) == digest, name
    assert isinstance(gates.LOG_CASES, int) and gates.LOG_CASES > 0
    assert set(common.CANDIDATE_STATES) <= set(formal.ENGINES)
    assert len(gates.COMMON_TESTS) == 6 and len(gates.LOG_TESTS) == 3
    assert len(formal.ENGINES) * 5 * 4 + 5 == 65
    assert len(formal.ENGINES) * 5 * 3 == 45
    assert gates.TEST_PROFILE_ENV == {"CARGO_PROFILE_TEST_OPT_LEVEL": "1", "CARGO_PROFILE_TEST_DEBUG": "line-tables-only"}
    assert all(state["LOSAT_X_NEWTONEXACT_LEVEL"] == "1" and state["LOSAT_X_NEWTON_WORKSPACE"] == "0" for state in common.STATES.values())
    assert {name: state[common.SWITCH] for name, state in common.STATES.items()} == {"baseline": "0", "candidate-off": "0", "candidate-on": "1"}
    assert workflow["concurrency"]["cancel-in-progress"] == "true"
    source = (ROOT / "ci_log_slice_formal.py").read_text()
    tree = ast.parse(source)
    assert not any(isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == "build" for node in ast.walk(tree))
    assert "rebuild-exact" not in source and "baseline-release-build" not in source


def handoff_contract():
    from copy import deepcopy
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        bundle = root / "bundle"
        bundle.mkdir()
        header = bytearray(20)
        header[:6], header[18:20] = b"\x7fELF\x02\x01", (62).to_bytes(2, "little")
        binary = bundle / "losat"
        binary.write_bytes(bytes(header) + b"synthetic non-executed harness bytes")
        summary = root / "summary.json"
        common.save(summary, {"status": "pass", "scope": "synthetic metadata only"})
        manifest = {
            "schema": 1, "status": "pass", "role": "baseline", "repository": handoff.REPOSITORY,
            "workflow_path": handoff.WORKFLOW_PATH, "workflow_ref": common.BRANCH,
            "workflow_head_sha": "a" * 40, "run_id": "123", "run_attempt": "1", "producer_job": "baseline_build",
            "source_commit": common.BASELINE_SHA, "baseline_commit": common.BASELINE_SHA,
            "target": "x86_64-unknown-linux-gnu", "profile": "release", "features": "default", "source_clean": True,
            "rustc_verbose": "synthetic pinned rustc", "cargo_version": "synthetic pinned cargo",
            "producer_summary": {"bytes": summary.stat().st_size, "sha256": common.sha(summary)},
            "binary": common.info(binary, bundle), "source_runtime_tree": "b" * 40,
            "build_command": {"command": ["cargo", "build", "--release", "--locked", "--bin", "losat"],
                              "returncode": 0, "timeout": False,
                              "environment": dict(common.STATES["baseline"], GLIBC_TUNABLES=common.GLIBC_TUNABLES_AVX2)},
            "configuration": [{"path": name, "bytes": 1, "sha256": "c" * 64} for name in handoff.CONFIGURATION_FILES],
            "engine_environments": {"baseline": common.STATES["baseline"]},
        }
        def validate(value, **changes):
            common.save(bundle / "manifest.json", value)
            kwargs = dict(head="a" * 40, run_id="123", run_attempt="1", expected_binary_sha256=manifest["binary"]["sha256"],
                          expected_manifest_sha256=common.sha(bundle / "manifest.json"), expected_summary=summary,
                          rustc_verbose="synthetic pinned rustc", cargo_version="synthetic pinned cargo")
            kwargs.update(changes)
            return handoff.validate_bundle(bundle, "baseline", **kwargs)
        assert validate(manifest)["source_commit"] == common.BASELINE_SHA
        for key, value in (("source_commit", "d" * 40), ("run_id", "124"), ("run_attempt", "2"),
                           ("producer_job", "native_gate"), ("role", "candidate"), ("features", "diagnostics"),
                           ("configuration", []), ("source_clean", False)):
            wrong = deepcopy(manifest)
            wrong[key] = value
            rejects(lambda: validate(wrong))
        rejects(lambda: validate(manifest, expected_manifest_sha256="d" * 64))
        rejects(lambda: validate(manifest, expected_binary_sha256="d" * 64))
        wrong = deepcopy(manifest)
        wrong["build_command"]["environment"]["RUSTFLAGS"] = "-Ctarget-cpu=native"
        rejects(lambda: validate(wrong))
        wrong = deepcopy(manifest)
        wrong["build_command"]["environment"]["LOSAT_X_NEWTON_WORKSPACE"] = "1"
        rejects(lambda: validate(wrong))
        binary.write_bytes(binary.read_bytes() + b"changed")
        rejects(lambda: validate(manifest))


def formatter_contract():
    from unittest.mock import patch
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        source = root / "LOSAT/src/example.rs"
        source.parent.mkdir(parents=True)
        original = b"original committed source\n"
        source.write_bytes(original)
        class FormatterProbe:
            repo = root
            evidence = root / "evidence"
            check_exit = 1
            def command(self, label, argv, **kwargs):
                content = b""
                if label == "rustfmt-check":
                    return {"returncode": self.check_exit, "timeout": False, "content": content}
                if label == "rustfmt-patch-generation":
                    source.write_bytes(b"formatter output\n")
                elif label == "rustfmt-diff":
                    content = b"exact formatter patch\n"
                elif label == "rustfmt-paths":
                    content = b"LOSAT/src/example.rs\n"
                elif label == "post-formatter-source-clean":
                    assert source.read_bytes() == original
                else:
                    raise AssertionError(label)
                return {"returncode": 0, "timeout": False, "content": content}
            def bytes(self, record):
                return record["content"]
            def write(self, name, value):
                common.save(self.evidence / name, value)
        probe = FormatterProbe()
        probe.evidence.mkdir()
        with patch.object(gates.subprocess, "check_output", return_value=original):
            rejects(lambda: gates.formatter(probe))
        assert source.read_bytes() == original
        assert (probe.evidence / "rustfmt.patch").read_bytes() == b"exact formatter patch\n"
        assert json.loads((probe.evidence / "formatter.json").read_text())["check_exit"] == 1
        probe.check_exit = 0
        gates.formatter(probe)
        assert json.loads((probe.evidence / "formatter.json").read_text())["check_exit"] == 0


if __name__ == "__main__":
    source_contract()
    diagnostics()
    environment_contract()
    handoff_contract()
    formatter_contract()
    with contextlib.redirect_stdout(io.StringIO()):
        row_contract()
    result = {"status": "pass", "scope": "harness-only; no Rust build, ELF execution, NCBI search or performance measurement",
              "checks": ["Python AST", "workflow YAML identities and bash syntax", "nine scoped unit names and reviewed source hashes",
                         "strict formatter failure preserves patch, restores source and blocks builds", "independent baseline build and no formal builds/cache handoff", "binary/text artifact separation",
                         "same-run attempt/commit/toolchain/configuration/hash handoff contract and corrupted/mismatched metadata rejection",
                         "three-state baseline/candidate executable selection", "exactly nine retained eligible rows for three states",
                         "warmup/diagnostic/oracle exclusion", "phase mismatch cannot produce a summary",
                         "log-slice FMA/emulated reach and wrong-state/mode rejection", "workspace/pair/prepared isolation",
                         "LEVEL1 ceiling, fixed glibc mask, code-generation override removal", "DIAMOND execution rejected", "real stderr preserved"]}
    (ROOT / "ci_log_slice_selfcheck.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
