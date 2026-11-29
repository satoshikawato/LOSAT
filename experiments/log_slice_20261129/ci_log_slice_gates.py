#!/usr/bin/env python3
"""Native/WASI bitwise gates for scalar logarithm-slice dispatch with an AVX2 ceiling."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys

from ci_log_slice_common import (Run, BASELINE_SHA, CANDIDATE_STATES, STATES,
                              CANONICAL, sha, info, byte_sha, parse_diagnostics,
                              validate_diagnostics, WORKSPACE_PAYLOAD_LIMIT)

from ci_log_slice_handoff import publish_binary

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
LOG_TESTS = (
    "utils::glibc_fma_libm::slice_tests::ln_slice_matches_scalar_bitwise",
    "utils::glibc_fma_libm::slice_tests::ln_slice_zip_semantics",
    "utils::x_logclone::tests::log_slice_dispatch_preserves_public_semantics",
)
# Reviewed source identities; refresh only after a concrete source or formatter review.
REVIEWED_RUNTIME_SHA256 = {
    "LOSAT/src/utils/glibc_fma_libm.rs": "fc0f106476b848bc00cd308f8b5a1f56e341d3ca6681c8e222fd4d67f481c7d5",
    "LOSAT/src/utils/glibc_fma_libm_slice_tests.rs": "61ab580a7e225531af8fef6a45a3bc8b1ba3530c7ff3099eb933d62efa22509a",
    "LOSAT/src/utils/x_logclone.rs": "33711de8adf656311fbfda8f418158d72654836f576d7fca3a3ffe9c9464967e",
    "LOSAT/src/utils/x_logclone_tests.rs": "eb9ed160c1b2366830d09e5bab5eafcf10bc4ce0744c80d83799c36d3a1cf490",
    "LOSAT/src/core/composition_adjustment/x_newton_lanes.rs": "43f55e9c01176f3968e1be29703ff5577651baa4932d5d7baa7f9fe72b166079",
    "LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs": "c2e0f21cf377330fd63a81a94d8121319d4dd41029514720520ee10f4f8aa37a"
}
LOG_CASES = 40088
FMA_SLICE_SYMBOL = "ln_slice_fused"
# Use the repository test optimization level for the nine scoped bitwise tests.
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
    supported = target == "native" and platform.machine() == "x86_64" and "avx2" in flags and "fma" in flags
    record = {"target": target, "machine": platform.machine(), "avx2": "avx2" in flags,
              "fma": "fma" in flags, "native_avx2_fma_hardware_admitted": supported, "required_native_features": ["avx2", "fma"],
              "newton_level": 1, "newton_maximum_vector_bits": 256,
              "scope": "current runner CPU; independently checked again on formal runner"}
    gate.write("hardware.json", record)
    if target == "native" and not supported:
        raise RuntimeError("native runner lacks AVX2 or FMA; native dispatch admission requires both")
    return record


def function_source(text, name):
    matches = list(re.finditer(r"\bfn\s+" + re.escape(name) + r"\b", text))
    if len(matches) != 1:
        raise RuntimeError("arithmetic function missing or ambiguous: " + name)
    start = matches[0].start()
    opening = text.index("{", start)
    depth = 1
    for index in range(opening + 1, len(text)):
        if text[index] == "{":
            depth += 1
        elif text[index] == "}":
            depth -= 1
            if depth == 0:
                return text[start:index + 1].encode()
    raise RuntimeError("unclosed arithmetic function: " + name)


def source_isa_contract(gate):
    # The existing LEVEL2 implementation is retained in source but never selected.
    # Pin the reviewed changed files; do not waive the existing FMA source/binary ledger.
    names = ("LOSAT/src/core/composition_adjustment/x_newton_exact.rs",
             "LOSAT/.cargo/config.toml", "LOSAT/Cargo.toml", "LOSAT/Cargo.lock",
             "rust-toolchain.toml", "LOSAT/tests/check_fp_contract.py")
    rows = []
    for index, name in enumerate(names):
        old = gate.command("isa-baseline-source-" + str(index),
                           ["git", "show", BASELINE_SHA + ":" + name], preserve_stdout=False)
        if gate.bytes(old) != (gate.repo / name).read_bytes():
            raise RuntimeError("unreviewed unchanged-kernel/compiler/FP-ledger change: " + name)
        rows.append(info(gate.repo / name, gate.repo))
    expected_paths = {
        "LOSAT/src/utils/glibc_fma_libm.rs", "LOSAT/src/utils/glibc_fma_libm_slice_tests.rs",
        "LOSAT/src/utils/x_logclone.rs", "LOSAT/src/utils/x_logclone_tests.rs",
        "LOSAT/src/core/composition_adjustment/x_newton_lanes.rs",
        "LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs",
    }
    if set(REVIEWED_RUNTIME_SHA256) != expected_paths:
        raise RuntimeError("final reviewed log-slice source hashes have not been bound")
    reviewed = []
    for name, expected in REVIEWED_RUNTIME_SHA256.items():
        actual = info(gate.repo / name, gate.repo)
        if actual["sha256"] != expected:
            raise RuntimeError("changed log-slice source differs from independently reviewed bytes: " + name)
        reviewed.append(actual)
    libm_name = "LOSAT/src/utils/glibc_fma_libm.rs"
    old = gate.command("original-log-arithmetic", ["git", "show", BASELINE_SHA + ":" + libm_name], preserve_stdout=False)
    before, after = gate.bytes(old).decode(), (gate.repo / libm_name).read_text()
    arithmetic = []
    for name in ("ln_impl", "ln_poly", "ln1_poly"):
        original, candidate = function_source(before, name), function_source(after, name)
        if original != candidate:
            raise RuntimeError("original scalar logarithm arithmetic changed: " + name)
        arithmetic.append({"function": name, "bytes": len(original), "sha256": byte_sha(original)})
    lane_name = "LOSAT/src/core/composition_adjustment/x_newton_lanes.rs"
    old_lanes = gate.command("original-f4-arithmetic", ["git", "show", BASELINE_SHA + ":" + lane_name], preserve_stdout=False)
    lane_regions = []
    for text in (gate.bytes(old_lanes).decode(), (gate.repo / lane_name).read_text()):
        start = text.index("trait LaneVec")
        end = text.index('#[cfg(target_arch = "x86_64")]\n#[target_feature(enable = "avx2")]', start)
        lane_regions.append(text[start:end].encode())
    if lane_regions[0] != lane_regions[1]:
        raise RuntimeError("inherited F4 formatting change touched the unchanged arithmetic region")
    change = gate.command("wide-feature-delta", ["git", "diff", "--unified=0", BASELINE_SHA, "HEAD", "--", "LOSAT/src"], preserve_stdout=False)
    if any(re.search(r"avx512|_mm512|__m512|zmm[0-9]", line, re.I)
           for line in gate.bytes(change).decode().splitlines() if line.startswith("+") and not line.startswith("+++")):
        raise RuntimeError("candidate adds a forbidden wide-feature site")
    result = gate.command("isa-wide-source-paths", ["git", "grep", "-i", "-l", "-E",
                          r"avx512|_mm512|__m512|zmm[0-9]", "--", "LOSAT/src"], required=False)
    if result["returncode"] not in (0, 1):
        raise RuntimeError("wide-feature source audit failed")
    paths = set(gate.bytes(result).decode().splitlines())
    if paths != {names[0], libm_name}:
        raise RuntimeError("unreviewed wide-feature source site: " + repr(sorted(paths)))
    config = (gate.repo / "LOSAT/.cargo/config.toml").read_text()
    if "target-cpu" in config or "avx512" in config.lower():
        raise RuntimeError("host-native/wide compile target is forbidden")
    record = {"status": "pass", "preserved_sources": rows, "reviewed_runtime_sources": reviewed,
              "unchanged_logarithm_arithmetic": arithmetic, "wide_source_paths": sorted(paths),
              "unchanged_f4_arithmetic_region": {"bytes": len(lane_regions[0]), "sha256": byte_sha(lane_regions[0])},
              "fixed_runtime_level": 1, "f4_workspace_disabled": True,
              "build_flags": "repository target config only; inherited Rust/codegen/profile overrides removed",
              "restriction": "existing scalar LEVEL2 is never selected; new slice dispatch adds no AVX-512 code; FP checker and allowlist unchanged"}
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
    if check["returncode"]:
        raise RuntimeError("strict formatting preflight failed; exact rustfmt.patch retained, heavy builds blocked")


def selected_test_result(gate, label, command, expected, env, timeout=600):
    result = gate.command(label, command, cwd=gate.repo / "LOSAT", env=env, timeout=timeout)
    stdout, stderr = gate.bytes(result).decode(), gate.bytes(result, "stderr").decode()
    counts = re.findall(r"test result: ok\. (\d+) passed; 0 failed;", stdout)
    passed = re.findall(r"^test ([^\r\n]+) \.\.\. ok[ \t]*$", stdout, flags=re.M)
    if len(counts) != 1 or int(counts[0]) != len(expected) or sorted(passed) != sorted(expected):
        raise RuntimeError("unexpected scoped unit selection/count: " + label)
    return {"expected_names": list(expected), "passed_names": passed, "passed": int(counts[0]),
            "returncode": result["returncode"]}, stdout + "\n" + stderr


def units(gate, target):
    directory = gate.repo / "targets" / ("log-slice-" + target + "-unit")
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
    if not isinstance(LOG_CASES, int) or LOG_CASES <= 0:
        raise RuntimeError("reviewed logarithm test case count is not bound")
    records = []
    for state in CANDIDATE_STATES:
        test_env = dict(env, **STATES[state])
        newton, newton_text = selected_test_result(gate, "unit-newton-" + state,
            prefix + [PREFIX, "--nocapture", "--test-threads=1"], COMMON_TESTS, test_env)
        markers = re.findall(r"\[NEWTON_WORKSPACE_TEST\] reuse_executed=(\d+) avx2_executed=(\d+) checked_problems=(\d+) workspace_payload_cap_bytes=(\d+)", newton_text)
        if len(markers) != 1:
            raise RuntimeError("workspace differential test marker is missing or duplicated")
        reuse, avx2, problems, payload = map(int, markers[0])
        if reuse != 1 or problems != 101 or not (0 < payload <= WORKSPACE_PAYLOAD_LIMIT) or avx2 != int(target == "native"):
            raise RuntimeError("unchanged Newton workspace/AVX2 differential coverage is incomplete")
        groups, log_text = [newton], ""
        for index, name in enumerate(LOG_TESTS):
            group, text = selected_test_result(gate, "unit-log-" + state + "-" + str(index),
                prefix + [name, "--exact", "--nocapture", "--test-threads=1"], (name,), test_env)
            groups.append(group)
            log_text += text + "\n"
        log_markers = re.findall(r"\[LOG_SLICE_TEST\] exact_bits=(\d+) selected_mode=(fused|emulated) fma_executed=(\d+) cases=(\d+)", log_text)
        if len(log_markers) != 1:
            raise RuntimeError("log-slice differential marker is missing or duplicated")
        exact, mode, fma, cases = log_markers[0]
        if int(exact) != 1 or int(cases) != LOG_CASES or int(fma) != int(target == "native") or mode != ("fused" if target == "native" else "emulated"):
            raise RuntimeError("log-slice differential test did not execute its declared exact/FMA contract")
        passed = [name for group in groups for name in group["passed_names"]]
        if sorted(passed) != sorted(COMMON_TESTS + LOG_TESTS):
            raise RuntimeError("incomplete combined Newton and log-slice test selection")
        records.append({"state": state, "environment": STATES[state], "groups": groups,
                        "passed_names": passed, "passed": len(passed), "workspace_markers": markers,
                        "log_slice_markers": log_markers})
    summary = {"status": "pass", "target": target, "artifact": info(binary, gate.repo),
               "runs": records, "test_profile_environment": TEST_PROFILE_ENV,
               "optimized_production_validation": "separate ordinary release full-CLI comparisons and native source/binary FP contract checks",
               "ignored_benchmark": "x_bench_newton_lanes is not executed or counted"}
    gate.write("unit-summary.json", summary)
    return summary


def build_command(gate, target):
    directory = gate.repo / "targets" / ("log-slice-" + target + "-command")
    command = ["cargo", "build", "--release", "--locked", "--bin", "losat"]
    binary = directory / "release/losat"
    if target == "wasm":
        command += ["--target", "wasm32-wasip1", "--no-default-features", "--features", "no-web-abi-v1"]
        binary = directory / "wasm32-wasip1/release/losat.wasm"
    gate.command("command-build", command, cwd=gate.repo / "LOSAT", env={"CARGO_TARGET_DIR": str(directory)},
                 timeout=1800, resource_measure=True)
    if target == "native":
        destination = gate.repo / "binaries/log-slice-candidate/losat"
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


def fma_slice_disassembly(gate):
    symbols = gate.command("log-slice-symbols", ["nm", "-S", "-n", "--defined-only", gate.candidate],
                           timeout=120, preserve_stdout=False)
    selected = []
    for line in gate.bytes(symbols).decode().splitlines():
        match = re.fullmatch(r"([0-9a-fA-F]+)\s+([0-9a-fA-F]+)\s+[tT]\s+(.+)", line)
        if match and FMA_SLICE_SYMBOL in match[3]:
            selected.append((int(match[1], 16), int(match[2], 16), match[3]))
    if not selected:
        raise RuntimeError("ordinary release has no inspectable FMA logarithm-slice wrapper")
    wrappers = []
    for index, (address, size, symbol) in enumerate(selected):
        if size <= 0 or size > 4 * 1024 * 1024:
            raise RuntimeError("invalid logarithm-slice wrapper size")
        record = gate.command("log-slice-disassembly-" + str(index),
                              ["objdump", "-d", "-C", "--start-address=" + hex(address),
                               "--stop-address=" + hex(address + size), gate.candidate],
                              timeout=120, preserve_stdout=False)
        text = gate.bytes(record).decode()
        path = gate.evidence / ("log-slice-wrapper-" + str(index) + ".txt")
        path.write_text(text)
        fma = [line for line in text.splitlines() if re.search(r"\bvfn?m(?:add|sub)(?:132|213|231)?sd\b", line)]
        forbidden = [line for line in text.splitlines()
                     if re.search(r"%zmm[0-9]|%k[0-7]\b|^\s*[0-9a-f]+:\s+62\s", line)]
        wrappers.append({"symbol": symbol, "address": hex(address), "bytes": size,
                         "scalar_fma_instructions": len(fma), "fma_examples": fma[:20],
                         "forbidden_wide_instructions": forbidden, "disassembly": info(path, gate.repo)})
    passed = all(row["scalar_fma_instructions"] > 0 and not row["forbidden_wide_instructions"] for row in wrappers)
    result = {"status": "pass" if passed else "fail", "candidate_sha": os.environ["GITHUB_SHA"],
              "binary": info(gate.candidate, gate.repo), "wrappers": wrappers,
              "scope": "the new scalar FMA slice wrapper only; unchanged check_fp_contract separately checks FMA confinement across the whole binary"}
    gate.write("log-slice-disassembly.json", result)
    if not passed:
        raise RuntimeError("logarithm-slice wrapper lacks scalar FMA or contains a forbidden wide instruction")
    return result


def execute(gate, target):
    metadata = gate.identity()
    hardware(gate, target)
    source_isa_contract(gate)
    if target == "native":
        for label, script in (("source-citations", "check_foreign_quotes.py"),
                              ("pure-rust-boundary", "check_pure_rust_runtime_boundary.py"),
                              ("inline-unit-layout", "check_inline_test_modules.py")):
            gate.command(label, [sys.executable, "LOSAT/tests/" + script, "--root", "."], timeout=300)
    else:
        if "simd128" not in (gate.repo / "LOSAT/.cargo/config.toml").read_text():
            raise RuntimeError("serial WASI SIMD build flags absent")
        gate.command("node", ["node", "--version"], timeout=60)
    if target == "native":
        gate.command("fp-contract-source", [sys.executable, "LOSAT/tests/check_fp_contract.py", "source", "--root", "."], timeout=300)
    unit_summary = units(gate, target)
    build_command(gate, target)
    original_sha = sha(gate.candidate)
    instruction_admission = disassembly(gate) if target == "native" else None
    log_instruction_admission = None
    if target == "native":
        gate.command("fp-contract-binary", [sys.executable, "LOSAT/tests/check_fp_contract.py", "binary",
                     "--losat", gate.candidate, "--out", gate.evidence / "fp-contract-counts.tsv"], timeout=300)
        log_instruction_admission = fma_slice_disassembly(gate)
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
    log_slice_reached = any(row["states"]["candidate-on"]["log_slice_reached"] for row in results)
    if not log_slice_reached:
        raise RuntimeError("whole-CLI runs did not execute the logarithm-slice implementation")
    if target == "native" and not any(row["case"] == "ecoli-self-blastp" and row["states"]["candidate-on"]["log_slice_reached"] for row in results):
        raise RuntimeError("native Ecoli run did not execute the logarithm-slice FMA implementation")
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    if sha(gate.candidate) != original_sha:
        raise RuntimeError("ordinary candidate executable changed during gates")
    gate.memory_snapshot("memory-after.json")
    summary = {"status": "pass", "candidate_sha": os.environ["GITHUB_SHA"], "baseline_sha": BASELINE_SHA,
               "target": target, "candidate_binary_sha256": original_sha, "log_slice_reached": log_slice_reached,
               "disassembly_admitted": instruction_admission is not None and log_instruction_admission is not None,
               "fp_contract_source_passed": target == "native", "fp_contract_binary_passed": target == "native",
               "native_selected_mode": "fused" if target == "native" else None,
               "unit_tests_per_state": len(unit_summary["runs"][0]["passed_names"]),
               "unit_states": list(CANDIDATE_STATES), "cases": [case["name"] for case in cases],
               "scope": metadata["scope"], "search_processes": len(gate.rows),
               "formal_performance_measurement": False,
               "wasm_scope": "serial WASI checks exact Emulated logarithm slice semantics; per-value opaque dispatch removal is a generic native x86 speed hypothesis only",
               "hard_gate": "exact named units and mapped live NCBI exit/output/stdout/stderr for normal and diagnostic processes"}
    gate.write("summary.json", summary)
    if target == "native":
        publish_binary(gate, "candidate", gate.candidate, gate.repo, summary)
    if os.environ.get("GITHUB_OUTPUT"):
        with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
            output.write("log_slice_reached=" + str(log_slice_reached).lower() + "\n")
            output.write("candidate_binary_sha256=" + original_sha + "\n")
    print("LOG_SLICE_GATE_SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", required=True, choices=("native", "wasm"))
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "log-slice-" + args.target + "-gate")
    try:
        execute(gate, args.target)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "error": repr(error), "completed_commands": len(gate.records),
                                    "completed_searches": len(gate.rows), "formal_may_run": False})
        raise


if __name__ == "__main__":
    main()
