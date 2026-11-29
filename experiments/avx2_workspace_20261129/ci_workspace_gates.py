#!/usr/bin/env python3
"""Native/WASI bitwise gates for unchanged AVX2/F4 arithmetic and workspace reuse."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys

from ci_workspace_common import (Run, BASELINE_SHA, CANDIDATE_STATES, STATES,
                              CANONICAL, sha, info, parse_diagnostics,
                              validate_diagnostics, WORKSPACE_PAYLOAD_LIMIT)

PREFIX = "core::composition_adjustment::x_newton_lanes::tests::"
COMMON_TESTS = tuple(PREFIX + name for name in (
    "x_newton_lanes_match_exact_and_reference_bitwise",
    "x_newton_lanes8_match_exact_and_reference_bitwise",
    "x_newton_lanes_store_returns_only_exact_input_matches",
    "x_newton_drop_empties_the_store_at_the_next_prefetch",
    "x_newton_batch_gives_each_result_once_and_goes_when_all_are_taken",
    "x_newton_f4_workspace_reuse_matches_fresh_and_reference_bitwise",
))
WORKSPACE_TEST = COMMON_TESTS[-1]
# Use the repository test optimization level for the six scoped bitwise tests.
# Line tables reduce debug-data build cost. Ordinary release CLI gates separately
# validate the optimized production executable; this is not the broad CI gate.
TEST_PROFILE_ENV = {"CARGO_PROFILE_TEST_OPT_LEVEL": "1",
                    "CARGO_PROFILE_TEST_DEBUG": "line-tables-only"}


def hardware(gate, target):
    flags = set()
    if target == "native":
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("flags"):
                flags = set(line.split(":", 1)[1].split())
                break
    supported = target == "native" and platform.machine() == "x86_64" and "avx2" in flags
    record = {"target": target, "machine": platform.machine(), "avx2": "avx2" in flags,
              "native_avx2_hardware_admitted": supported, "required_native_features": ["avx2"],
              "newton_level": 1, "newton_maximum_vector_bits": 256,
              "scope": "current runner CPU; independently checked again on formal runner"}
    gate.write("hardware.json", record)
    if target == "native" and not supported:
        raise RuntimeError("native runner lacks AVX2; no native AVX2 path claim allowed")
    return record


def source_isa_contract(gate):
    # The existing scalar LEVEL2 implementation remains in the fixed baseline,
    # but every child environment is restricted to LEVEL1. New runtime source
    # must not add another wide-feature dispatch or enable host-native codegen.
    names = ("LOSAT/src/core/composition_adjustment/x_newton_exact.rs",
             "LOSAT/src/utils/glibc_fma_libm.rs", "LOSAT/.cargo/config.toml")
    rows = []
    for index, name in enumerate(names):
        old = gate.command("isa-baseline-source-" + str(index),
                           ["git", "show", BASELINE_SHA + ":" + name], preserve_stdout=False)
        if gate.bytes(old) != (gate.repo / name).read_bytes():
            raise RuntimeError("unreviewed CPU selector/compiler configuration change: " + name)
        rows.append(info(gate.repo / name, gate.repo))
    result = gate.command("isa-wide-source-paths", ["git", "grep", "-i", "-l", "-E",
                          r"avx512|_mm512|__m512|zmm[0-9]", "--", "LOSAT/src"],
                          required=False)
    if result["returncode"] not in (0, 1):
        raise RuntimeError("wide-feature source audit failed")
    paths = set(gate.bytes(result).decode().splitlines())
    if paths != set(names[:2]):
        raise RuntimeError("unreviewed wide-feature source site: " + repr(sorted(paths)))
    config = (gate.repo / names[2]).read_text()
    if "target-cpu" in config or "avx512" in config.lower():
        raise RuntimeError("host-native/wide compile target is forbidden")
    record = {"status": "pass", "preserved_sources": rows, "wide_source_paths": sorted(paths),
              "fixed_runtime_level": 1, "workspace_vector_lanes": 4,
              "build_flags": "repository target config only; inherited RUSTFLAGS and target overrides removed",
              "restriction": "existing scalar LEVEL2 is never selected; candidate introduces no AVX-512 code or dispatch"}
    gate.write("source-isa-contract.json", record)
    return record


def formatter(gate):
    check = gate.command("rustfmt-check", ["cargo", "fmt", "--", "--check"],
                         cwd=gate.repo / "LOSAT", timeout=300, required=False)
    if check["timeout"]:
        raise RuntimeError("formatter timed out")
    changed = []
    if check["returncode"]:
        gate.command("rustfmt-patch-generation", ["cargo", "fmt"], cwd=gate.repo / "LOSAT", timeout=300)
        patch = gate.command("rustfmt-diff", ["git", "diff", "--binary"], preserve_stdout=False)
        (gate.evidence / "rustfmt.patch").write_bytes(gate.bytes(patch))
        paths = gate.command("rustfmt-paths", ["git", "diff", "--name-only"])
        changed = gate.bytes(paths).decode().splitlines()
        if any(not name.startswith("LOSAT/") or not name.endswith(".rs") for name in changed):
            raise RuntimeError("formatter changed a non-crate-Rust file")
        formatted = [info(gate.repo / name, gate.repo) for name in changed]
        for name in changed:
            original = subprocess.check_output(["git", "show", "HEAD:" + name], cwd=gate.repo)
            (gate.repo / name).write_bytes(original)
        gate.write("formatted-source-not-tested.json", formatted)
    gate.command("post-formatter-source-clean", ["git", "diff", "--exit-code"])
    gate.write("formatter.json", {"check_exit": check["returncode"], "changed_paths": changed,
                                  "patch_only": bool(changed), "formatted_source_tested": False,
                                  "tested_source": "unchanged committed bytes on all gates and formal runs"})


def units(gate, target):
    directory = gate.repo / "targets" / ("workspace-" + target + "-unit")
    env = {"CARGO_TARGET_DIR": str(directory), **TEST_PROFILE_ENV}
    command = ["cargo", "test", "--locked", "--lib", "--no-run", "--message-format=json"]
    if target == "wasm":
        command += ["--target", "wasm32-wasip1", "--no-default-features"]
    result = gate.command("unit-build", command, cwd=gate.repo / "LOSAT", env=env,
                          timeout=1800, preserve_stdout=False, resource_measure=True)
    binaries = set()
    for line in gate.bytes(result).decode().splitlines():
        try:
            item = json.loads(line)
        except ValueError:
            continue
        if item.get("reason") == "compiler-artifact" and item.get("profile", {}).get("test") and item.get("executable"):
            binaries.add(Path(item["executable"]))
    if len(binaries) != 1:
        raise RuntimeError("expected one library test executable")
    binary = binaries.pop()
    prefix = [binary] if target == "native" else ["node", gate.repo / "web/tools/wasi-test-runner.mjs", binary]
    expected = COMMON_TESTS
    records = []
    for state in CANDIDATE_STATES:
        record = gate.command("unit-" + state, prefix + [PREFIX, "--nocapture", "--test-threads=1"],
                              cwd=gate.repo / "LOSAT", env=dict(env, **STATES[state]), timeout=600)
        stdout, stderr = gate.bytes(record).decode(), gate.bytes(record, "stderr").decode()
        counts = re.findall(r"test result: ok\. (\d+) passed; 0 failed;", stdout)
        passed = re.findall(r"^test ([^\r\n]+) \.\.\. ok[ \t]*$", stdout, flags=re.M)
        if len(counts) != 1 or int(counts[0]) != len(expected) or sorted(passed) != sorted(expected):
            raise RuntimeError("unexpected Newton test selection/count: " + state)
        markers = re.findall(r"\[NEWTON_WORKSPACE_TEST\] reuse_executed=(\d+) avx2_executed=(\d+) checked_problems=(\d+) workspace_payload_cap_bytes=(\d+)", stdout + "\n" + stderr)
        if len(markers) != 1:
            raise RuntimeError("workspace differential test marker is missing or duplicated")
        reuse, avx2, problems, payload = map(int, markers[0])
        if reuse != 1 or problems != 101 or not (0 < payload <= WORKSPACE_PAYLOAD_LIMIT):
            raise RuntimeError("workspace differential test did not cover the declared reuse contract")
        if avx2 != int(target == "native"):
            raise RuntimeError("workspace differential test AVX2 reach disagrees with native/WASI target")
        records.append({"state": state, "environment": STATES[state], "expected_names": list(expected),
                        "passed_names": passed, "passed": int(counts[0]), "workspace_markers": markers,
                        "returncode": record["returncode"]})
    summary = {"status": "pass", "target": target, "artifact": info(binary, gate.repo),
               "runs": records, "test_profile_environment": TEST_PROFILE_ENV,
               "optimized_production_validation": "separate ordinary release full-CLI comparisons and native F4 disassembly",
               "ignored_benchmark": "x_bench_newton_lanes is not executed or counted"}
    gate.write("unit-summary.json", summary)
    return summary


def build_command(gate, target):
    directory = gate.repo / "targets" / ("workspace-" + target + "-command")
    command = ["cargo", "build", "--release", "--locked", "--bin", "losat"]
    binary = directory / "release/losat"
    if target == "wasm":
        command += ["--target", "wasm32-wasip1", "--no-default-features", "--features", "no-web-abi-v1"]
        binary = directory / "wasm32-wasip1/release/losat.wasm"
    gate.command("command-build", command, cwd=gate.repo / "LOSAT", env={"CARGO_TARGET_DIR": str(directory)},
                 timeout=1800, resource_measure=True)
    if target == "native":
        destination = gate.repo / "binaries/workspace-candidate/losat"
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(binary.read_bytes())
        destination.chmod(0o755)
        binary = destination
    gate.candidate = binary
    gate.write("command-artifact.json", {**info(binary, gate.repo), "candidate_sha": os.environ["GITHUB_SHA"],
                                          "features": "ordinary default release" if target == "native" else "no-default-features,no-web-abi-v1",
                                          "diagnostics_xstats_features": False,
                                          "same_binary_for_normal_and_separate_diagnostic_runs": True})


def disassembly(gate):
    symbols = gate.command("symbol-sizes", ["nm", "-S", "-n", "--defined-only", gate.candidate],
                           timeout=120, preserve_stdout=False)
    selected = []
    for line in gate.bytes(symbols).decode().splitlines():
        match = re.fullmatch(r"([0-9a-fA-F]+)\s+([0-9a-fA-F]+)\s+[tT]\s+(.+)", line)
        if match and "solve_lanes_avx2" in match[3]:
            selected.append((int(match[1], 16), int(match[2], 16), match[3]))
    if not selected:
        raise RuntimeError("ordinary release has no inspectable existing solve_lanes_avx2 symbol")
    results = []
    for index, (address, size, symbol) in enumerate(selected):
        if size <= 0 or size > 4 * 1024 * 1024:
            raise RuntimeError("invalid AVX2 wrapper size")
        record = gate.command("avx2-disassembly-" + str(index),
                              ["objdump", "-d", "-C", "--start-address=" + hex(address),
                               "--stop-address=" + hex(address + size), gate.candidate],
                              timeout=120, preserve_stdout=False)
        assembly = gate.bytes(record).decode()
        path = gate.evidence / ("avx2-wrapper-" + str(index) + ".txt")
        path.write_text(assembly)
        arithmetic = [line for line in assembly.splitlines()
                      if re.search(r"\bv(?:add|sub|mul|div|sqrt)pd\b[^\n]*%ymm", line)]
        forbidden = [line for line in assembly.splitlines()
                     if re.search(r"%zmm[0-9]|%k[0-7]\b|^\s*[0-9a-f]+:\s+62\s", line)]
        results.append({"symbol": symbol, "address": hex(address), "bytes": size,
                        "disassembly": info(path, gate.repo), "ymm_fp_arithmetic_instructions": len(arithmetic),
                        "ymm_fp_examples": arithmetic[:20], "forbidden_wide_instructions": forbidden})
    admitted = all(row["ymm_fp_arithmetic_instructions"] > 0 and not row["forbidden_wide_instructions"] for row in results)
    result = {"status": "pass" if admitted else "fail", "candidate_sha": os.environ["GITHUB_SHA"],
              "binary": info(gate.candidate, gate.repo), "wrappers": results,
              "scope": "existing executed F4 AVX2 wrapper; this is not a whole-binary absence claim",
              "admission": "named F4 wrapper contains YMM arithmetic and no ZMM/opmask/EVEX instructions",
              "semantic_authority": "exact-bit fresh/retained comparisons against reference followed by live full-CLI comparisons"}
    gate.write("disassembly.json", result)
    if not admitted:
        raise RuntimeError("F4 wrapper lacks AVX2 arithmetic or contains a forbidden wide instruction")
    return result


def execute(gate, target):
    metadata = gate.identity()
    hardware(gate, target)
    source_isa_contract(gate)
    if target == "native":
        formatter(gate)
        for label, script in (("source-citations", "check_foreign_quotes.py"),
                              ("pure-rust-boundary", "check_pure_rust_runtime_boundary.py"),
                              ("inline-unit-layout", "check_inline_test_modules.py")):
            gate.command(label, [sys.executable, "LOSAT/tests/" + script, "--root", "."], timeout=300)
    else:
        if "simd128" not in (gate.repo / "LOSAT/.cargo/config.toml").read_text():
            raise RuntimeError("serial WASI SIMD build flags absent")
        gate.command("node", ["node", "--version"], timeout=60)
    unit_summary = units(gate, target)
    build_command(gate, target)
    original_sha = sha(gate.candidate)
    instruction_admission = disassembly(gate) if target == "native" else None
    gate.install_tools()
    cases = gate.fixtures(include_optional=False, include_ecoli=target == "native")
    results = []
    for case in cases:
        _, raw_oracle = gate.search(case, "ncbi", "oracle", timeout=180)
        oracle = gate.mapped(raw_oracle)
        expected = CANONICAL.get(case["name"])
        if expected and __import__("hashlib").sha256(oracle[1]).hexdigest() != expected:
            raise RuntimeError("live NCBI differs from declared canonical output: " + case["name"])
        result = {"case": case["name"], "mode": case["mode"], "states": {}}
        for state in CANDIDATE_STATES:
            normal_record, normal = gate.search(case, state, "normal-gate", timeout=180, wasm=target == "wasm")
            gate.compare(oracle, normal, case["name"] + "-" + state + "-normal")
            # Separate process; the ordinary release executable is unchanged.
            diag_record, diag = gate.search(case, state, "diagnostic", diagnostic=True,
                                           timeout=360, wasm=target == "wasm")
            gate.compare(oracle, diag, case["name"] + "-" + state + "-diagnostic", diagnostic=True)
            parsed = validate_diagnostics(parse_diagnostics(diag[3]), target, state)
            result["states"][state] = {"normal": normal_record, "diagnostic": diag_record, **parsed}
        results.append(result)
        gate.append("path-diagnostics.jsonl", result)
    workspace_reached = any(row["states"]["candidate-on"]["workspace_reached"] for row in results)
    if not workspace_reached:
        raise RuntimeError("whole-CLI runs did not execute pooled F4 workspace")
    if target == "native" and not any(row["case"] == "ecoli-self-blastp" and row["states"]["candidate-on"]["workspace_reached"] for row in results):
        raise RuntimeError("native Ecoli run did not execute pooled F4 workspace")
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    if sha(gate.candidate) != original_sha:
        raise RuntimeError("ordinary candidate executable changed during gates")
    gate.memory_snapshot("memory-after.json")
    summary = {"status": "pass", "candidate_sha": os.environ["GITHUB_SHA"], "baseline_sha": BASELINE_SHA,
               "target": target, "candidate_binary_sha256": original_sha, "workspace_reached": workspace_reached,
               "disassembly_admitted": instruction_admission is not None,
               "unit_tests_per_state": len(unit_summary["runs"][0]["passed_names"]),
               "unit_states": list(CANDIDATE_STATES), "cases": [case["name"] for case in cases],
               "scope": metadata["scope"], "search_processes": len(gate.rows),
               "formal_performance_measurement": False,
               "wasm_scope": "serial WASI checks the same F4 workspace body with plain arithmetic; native additionally exercises AVX2",
               "hard_gate": "exact named units and mapped live NCBI exit/output/stdout/stderr for normal and diagnostic processes"}
    gate.write("summary.json", summary)
    if os.environ.get("GITHUB_OUTPUT"):
        with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
            output.write("workspace_reached=" + str(workspace_reached).lower() + "\n")
            output.write("candidate_binary_sha256=" + original_sha + "\n")
    print("WORKSPACE_GATE_SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", required=True, choices=("native", "wasm"))
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "workspace-" + args.target + "-gate")
    try:
        execute(gate, args.target)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "error": repr(error), "completed_commands": len(gate.records),
                                    "completed_searches": len(gate.rows), "formal_may_run": False})
        raise


if __name__ == "__main__":
    main()
