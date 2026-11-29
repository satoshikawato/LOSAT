#!/usr/bin/env python3
"""Native/WASI bitwise gates and observed AVX-512 instruction/path admission."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys

from ci_newton_common import (Run, BASELINE_SHA, CANDIDATE_STATES, STATES,
                              CANONICAL, sha, info, parse_diagnostics,
                              validate_diagnostics)

PREFIX = "core::composition_adjustment::x_newton_lanes::tests::"
COMMON_TESTS = tuple(PREFIX + name for name in (
    "x_newton_lanes_match_exact_and_reference_bitwise",
    "x_newton_lanes8_match_exact_and_reference_bitwise",
    "x_newton_lanes_store_returns_only_exact_input_matches",
    "x_newton_drop_empties_the_store_at_the_next_prefetch",
    "x_newton_batch_gives_each_result_once_and_goes_when_all_are_taken",
    "x_newton_workspace_reuse_matches_fresh_and_reference_bitwise",
))
AVX_TEST = PREFIX + "x_newton_avx512_matches_four_lanes_and_reference_bitwise"


def hardware(gate, target):
    flags = set()
    if target == "native":
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("flags"):
                flags = set(line.split(":", 1)[1].split())
                break
    supported = target == "native" and platform.machine() == "x86_64" and {"avx2", "avx512f"} <= flags
    record = {"target": target, "machine": platform.machine(), "avx2": "avx2" in flags,
              "avx512f": "avx512f" in flags, "native_avx512_hardware_admitted": supported,
              "required_native_features": ["avx2", "avx512f"],
              "scope": "current runner CPU; independently checked again on formal runner"}
    gate.write("hardware.json", record)
    if target == "native" and not supported:
        raise RuntimeError("native runner lacks the required AVX2 plus AVX-512F hardware; no eight-lane claim allowed")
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
    directory = gate.repo / "targets" / ("newton-" + target + "-unit")
    env = {"CARGO_TARGET_DIR": str(directory), "CARGO_PROFILE_TEST_OPT_LEVEL": "3",
           "CARGO_PROFILE_TEST_DEBUG": "line-tables-only"}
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
    expected = COMMON_TESTS + ((AVX_TEST,) if target == "native" else ())
    records = []
    for state in CANDIDATE_STATES:
        record = gate.command("unit-" + state, prefix + [PREFIX, "--nocapture", "--test-threads=1"],
                              cwd=gate.repo / "LOSAT", env=dict(env, **STATES[state]), timeout=600)
        stdout, stderr = gate.bytes(record).decode(), gate.bytes(record, "stderr").decode()
        counts = re.findall(r"test result: ok\. (\d+) passed; 0 failed;", stdout)
        passed = re.findall(r"^test ([^\r\n]+) \.\.\. ok[ \t]*$", stdout, flags=re.M)
        if len(counts) != 1 or int(counts[0]) != len(expected) or sorted(passed) != sorted(expected):
            raise RuntimeError("unexpected Newton test selection/count: " + state)
        markers = re.findall(r"\[NEWTON512_TEST\] avx512_executed=(\d+) batches=(\d+)", stdout + "\n" + stderr)
        if target == "native" and (len(markers) != 1 or markers[0][0] != "1" or int(markers[0][1]) <= 0):
            raise RuntimeError("native eight-lane differential test did not execute AVX-512")
        if target == "wasm" and markers:
            raise RuntimeError("x86-only AVX-512 test appeared in WASI")
        records.append({"state": state, "environment": STATES[state], "expected_names": list(expected),
                        "passed_names": passed, "passed": int(counts[0]), "avx512_markers": markers,
                        "returncode": record["returncode"]})
    summary = {"status": "pass", "target": target, "artifact": info(binary, gate.repo),
               "runs": records, "ignored_benchmark": "x_bench_newton_lanes is not executed or counted"}
    gate.write("unit-summary.json", summary)
    return summary


def build_command(gate, target):
    directory = gate.repo / "targets" / ("newton-" + target + "-command")
    command = ["cargo", "build", "--release", "--locked", "--bin", "losat"]
    binary = directory / "release/losat"
    if target == "wasm":
        command += ["--target", "wasm32-wasip1", "--no-default-features", "--features", "no-web-abi-v1"]
        binary = directory / "wasm32-wasip1/release/losat.wasm"
    gate.command("command-build", command, cwd=gate.repo / "LOSAT", env={"CARGO_TARGET_DIR": str(directory)},
                 timeout=1800, resource_measure=True)
    if target == "native":
        destination = gate.repo / "binaries/newton-candidate/losat"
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
        if match and "solve_lanes8_avx512" in match[3]:
            selected.append((int(match[1], 16), int(match[2], 16), match[3]))
    if not selected:
        raise RuntimeError("ordinary release has no inspectable solve_lanes8_avx512 symbol")
    results = []
    for index, (address, size, symbol) in enumerate(selected):
        if size <= 0 or size > 4 * 1024 * 1024:
            raise RuntimeError("invalid AVX-512 wrapper size")
        record = gate.command("avx512-disassembly-" + str(index),
                              ["objdump", "-d", "-C", "--start-address=" + hex(address),
                               "--stop-address=" + hex(address + size), gate.candidate],
                              timeout=120, preserve_stdout=False)
        assembly = gate.bytes(record).decode()
        path = gate.evidence / ("avx512-wrapper-" + str(index) + ".txt")
        path.write_text(assembly)
        arithmetic = [line for line in assembly.splitlines()
                      if re.search(r"\bv(?:add|sub|mul|div|sqrt)pd\b[^\n]*%zmm", line)]
        fma = [line for line in assembly.splitlines() if re.search(r"\bvfn?m(?:add|sub)[a-z0-9]*\b", line)]
        results.append({"symbol": symbol, "address": hex(address), "bytes": size,
                        "disassembly": info(path, gate.repo), "zmm_fp_arithmetic_instructions": len(arithmetic),
                        "zmm_fp_examples": arithmetic[:20], "fma_instruction_count": len(fma), "fma_examples": fma[:20]})
    admitted = all(row["zmm_fp_arithmetic_instructions"] > 0 for row in results)
    result = {"status": "pass" if admitted else "fail", "candidate_sha": os.environ["GITHUB_SHA"],
              "binary": info(gate.candidate, gate.repo), "wrappers": results,
              "admission": "every compiled named wrapper contains 512-bit packed-double arithmetic, not just loads",
              "fma_interpretation": "recorded for independent source/disassembly review; unchanged log implementation can contain explicit FMA; no blanket no-FMA claim",
              "semantic_authority": "exact-bit tests versus existing F4 and NCBI reference, followed by live full-CLI comparisons"}
    gate.write("disassembly.json", result)
    if not admitted:
        raise RuntimeError("eight-lane wrapper lacks actual zmm floating-point arithmetic")
    return result


def execute(gate, target):
    metadata = gate.identity()
    hardware(gate, target)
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
    avx512_reached = target == "native" and any(row["case"] == "ecoli-self-blastp" and
                         row["states"]["candidate-f8"]["avx512_reached"] for row in results)
    if target == "native" and not avx512_reached:
        raise RuntimeError("Ecoli whole-CLI run did not execute eight-lane AVX-512 batches")
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    if sha(gate.candidate) != original_sha:
        raise RuntimeError("ordinary candidate executable changed during gates")
    gate.memory_snapshot("memory-after.json")
    summary = {"status": "pass", "candidate_sha": os.environ["GITHUB_SHA"], "baseline_sha": BASELINE_SHA,
               "target": target, "candidate_binary_sha256": original_sha, "avx512_reached": avx512_reached,
               "disassembly_admitted": instruction_admission is not None,
               "unit_tests_per_state": len(unit_summary["runs"][0]["passed_names"]),
               "unit_states": list(CANDIDATE_STATES), "cases": [case["name"] for case in cases],
               "scope": metadata["scope"], "search_processes": len(gate.rows),
               "formal_performance_measurement": False,
               "wasm_scope": "serial WASI checks unchanged F4 fallback and shared workspace body; no WASI AVX-512 claim",
               "hard_gate": "exact named units and mapped live NCBI exit/output/stdout/stderr for normal and diagnostic processes"}
    gate.write("summary.json", summary)
    if os.environ.get("GITHUB_OUTPUT"):
        with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
            output.write("avx512_reached=" + str(avx512_reached).lower() + "\n")
            output.write("candidate_binary_sha256=" + original_sha + "\n")
    print("NEWTON_GATE_SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", required=True, choices=("native", "wasm"))
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "newton-" + args.target + "-gate")
    try:
        execute(gate, args.target)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "error": repr(error), "completed_commands": len(gate.records),
                                    "completed_searches": len(gate.rows), "formal_may_run": False})
        raise


if __name__ == "__main__":
    main()
