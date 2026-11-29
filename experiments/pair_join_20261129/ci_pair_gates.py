#!/usr/bin/env python3
"""Native/WASI hard correctness gates, then separate experimental-path admission."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from ci_pair_common import (Run, BASELINE_SHA, STATES, CANONICAL, OPTIONAL_MAX_SECONDS,
                            OPTIONAL_FORMAL_BUDGET_SECONDS, MAX_RSS_KIB, sha, info,
                            parse_diagnostics, validate_counters)

SEED_PREFIX = "algorithm::common::x_pair_join::tests::"
SEED_TESTS = tuple(SEED_PREFIX + name for name in (
    "isolation_exhaustive_candidates_and_next_subject",
    "isolation_random_contexts_barriers_and_aliases",
    "exact_selfword_and_threshold_zero_survive_prefix_pruning",
    "occupied_pair_join_matches_all_hits_only_in_tests",
    "block_halos_and_original_lookup_order_are_preserved",
    "zero_one_forty_keeps_overlap_support",
    "pair_join_falls_back_before_any_replay",
    "mixed_fallback_blocks_preserve_candidates_and_next_subject",
    "compact_offset_width_and_payload_accounting",
    "invalid_domains_are_rejected",
))
REDO_PREFIX = "core::composition_adjustment::adjust_scores::x_prepared_compo::tests::"
REDO_TESTS = tuple(REDO_PREFIX + name for name in (
    "prepared_compo_matches_full_adjustment",
    "prepared_compo_rejects_changed_inputs_before_consumption",
    "prepared_compo_is_bounded_and_consumes_once",
    "prepared_compo_preserves_failed_newton_fallback",
))
ADAPTER_PREFIX = "algorithm::tblastx::lookup::x_pair_seed::tests::"
ADAPTER_TESTS = tuple(ADAPTER_PREFIX + name for name in (
    "adapter_preserves_real_lookup_order_and_compact_rank",
    "adapter_declines_unrepresented_eligible_codes_and_duplicate_locations",
))


def formatter(gate):
    check = gate.command("rustfmt-check", ["cargo", "fmt", "--", "--check"], cwd=gate.repo / "LOSAT", timeout=300, required=False)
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
        # The CI checkout was proved clean before formatting. Restore only these
        # formatter-produced bytes, then build every target from committed source.
        for name in changed:
            original = subprocess.check_output(["git", "show", "HEAD:" + name], cwd=gate.repo)
            (gate.repo / name).write_bytes(original)
        gate.write("formatted-source-not-tested.json", formatted)
    gate.command("post-formatter-source-clean", ["git", "diff", "--exit-code"])
    gate.write("formatter.json", {"check_exit": check["returncode"], "changed_paths": changed,
                                  "patch_only": bool(changed), "formatted_source_tested": False,
                                  "tested_source": "original clean committed bytes on native, WASI, diagnostics, and formal",
                                  "interpretation": "format-only differences are retained for final cleanup; semantic gates use the exact commit"})


def units(gate, target):
    directory = gate.repo / "targets" / ("pair-" + target + "-unit")
    env = {"CARGO_TARGET_DIR": str(directory), "CARGO_PROFILE_TEST_OPT_LEVEL": "3",
           "CARGO_PROFILE_TEST_DEBUG": "line-tables-only"}
    command = ["cargo", "test", "--locked", "--lib", "--no-run", "--message-format=json"]
    if target == "wasm":
        command += ["--target", "wasm32-wasip1", "--no-default-features"]
    result = gate.command("unit-build", command, cwd=gate.repo / "LOSAT", env=env, timeout=1800, preserve_stdout=False, resource_measure=True)
    executables = set()
    for line in gate.bytes(result).decode().splitlines():
        try:
            item = json.loads(line)
        except ValueError:
            continue
        if item.get("reason") == "compiler-artifact" and item.get("profile", {}).get("test") and item.get("executable"):
            executables.add(Path(item["executable"]))
    if len(executables) != 1:
        raise RuntimeError("expected exactly one library test executable")
    binary = executables.pop()
    prefix = [binary] if target == "native" else ["node", gate.repo / "web/tools/wasi-test-runner.mjs", binary]
    records = []
    for switch in ("0", "1"):
        for label, name, expected in (("seed", SEED_PREFIX, SEED_TESTS), ("adapter", ADAPTER_PREFIX, ADAPTER_TESTS), ("redo", REDO_PREFIX, REDO_TESTS)):
            environment = dict(env, LOSAT_X_PAIR_JOIN=switch, LOSAT_X_PREPARED_COMPO=switch)
            record = gate.command("unit-" + label + "-" + switch,
                                  prefix + [name, "--nocapture", "--test-threads=1"], cwd=gate.repo / "LOSAT", env=environment, timeout=600)
            text = gate.bytes(record).decode("utf-8", "replace")
            counts = re.findall(r"test result: ok\. (\d+) passed; 0 failed;", text)
            passed = re.findall(r"^test ([^\r\n]+) \.\.\. ok[ \t]*$", text, flags=re.M)
            if len(counts) != 1 or int(counts[0]) != len(expected) or sorted(passed) != sorted(expected):
                raise RuntimeError("wrong unit selection/count: " + label)
            records.append({"label": label, "filter": name, "switches": environment,
                            "expected_names": list(expected), "passed_names": passed, "passed": int(counts[0]), "returncode": record["returncode"]})
    gate.write("unit-summary.json", {"status": "pass", "target": target, "artifact": info(binary, gate.repo), "runs": records})


def build_command(gate, target):
    directory = gate.repo / "targets" / ("pair-" + target + "-command")
    command = ["cargo", "build", "--release", "--locked", "--bin", "losat"]
    binary = directory / "release/losat"
    if target == "wasm":
        command += ["--target", "wasm32-wasip1", "--no-default-features", "--features", "no-web-abi-v1"]
        binary = directory / "wasm32-wasip1/release/losat.wasm"
    gate.command("command-build", command, cwd=gate.repo / "LOSAT", env={"CARGO_TARGET_DIR": str(directory)}, timeout=1800, resource_measure=True)
    if target == "native":
        destination = gate.repo / "binaries/candidate/losat"
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(binary.read_bytes())
        destination.chmod(0o755)
        binary = destination
    gate.candidate = binary
    gate.write("command-artifact.json", {**info(binary, gate.repo), "candidate_sha": os.environ["GITHUB_SHA"],
                                          "features": "ordinary default release" if target == "native" else "no-default-features,no-web-abi-v1",
                                          "diagnostics_xstats_features": False,
                                          "simd_source": "repository .cargo/config.toml, +simd128 for serial WASI"})


def check_case(gate, case, states, target, *, oracle=None, normal_off=None):
    if oracle is None:
        _, original = gate.search(case, "ncbi", "oracle", timeout=180)
        oracle = gate.mapped(original)
        expected = CANONICAL.get(case["name"])
        if expected and __import__("hashlib").sha256(oracle[1]).hexdigest() != expected:
            raise RuntimeError("current live NCBI differs from frozen declared-case output: " + case["name"])
    result = {"case": case["name"], "mode": case["mode"], "states": {}, "output_sha256": __import__("hashlib").sha256(oracle[1]).hexdigest()}
    for state in states:
        if state == "candidate-off" and normal_off is not None:
            normal_record, actual = normal_off
        else:
            normal_record, actual = gate.search(case, state, "normal-gate", timeout=180, wasm=target == "wasm")
        gate.compare(oracle, actual, case["name"] + "-" + state + "-normal")
        diagnostic_record, diagnostic = gate.search(case, state, "diagnostic", diagnostic=True, timeout=360, wasm=target == "wasm")
        gate.compare(oracle, diagnostic, case["name"] + "-" + state + "-diagnostic", diagnostic=True)
        parsed = validate_counters(parse_diagnostics(diagnostic[3]), case["mode"], state,
                                   require_profile=not case.get("optional", False))
        result["states"][state] = {"normal": normal_record, "diagnostic_record": diagnostic_record, **parsed}
    gate.append("path-diagnostics.jsonl", result)
    return result


def execute(gate, target):
    metadata = gate.identity()
    if target == "native":
        formatter(gate)
        gate.command("source-citations", [sys.executable, "LOSAT/tests/check_foreign_quotes.py", "--root", "."], timeout=300)
        gate.command("pure-rust-boundary", [sys.executable, "LOSAT/tests/check_pure_rust_runtime_boundary.py", "--root", "."], timeout=300)
        gate.command("inline-unit-layout", [sys.executable, "LOSAT/tests/check_inline_test_modules.py", "--root", "."], timeout=300)
    else:
        config = (gate.repo / "LOSAT/.cargo/config.toml").read_text()
        if "simd128" not in config:
            raise RuntimeError("serial WASI SIMD build flags absent")
        gate.command("node", ["node", "--version"], timeout=60)
    units(gate, target)
    build_command(gate, target)
    original_binary_sha = sha(gate.candidate)
    gate.install_tools()
    cases = gate.fixtures(include_optional=target == "native", include_ecoli=target == "native")
    required = [case for case in cases if not case.get("optional")]
    results = [check_case(gate, case, list(STATES), target) for case in required]
    viral = [row for row in results if row["case"].startswith("viral-")]
    seed_reached = len(viral) == 4 and all(row["states"][state]["seed_reached"]
                                          for row in viral for state in ("candidate-seed", "candidate-both"))
    redo_cases = [row for row in results if row["case"] == ("ecoli-self-blastp" if target == "native" else "viral-blastp")]
    redo_reached = len(redo_cases) == 1 and all(redo_cases[0]["states"][state]["redo_reached"]
                                              for state in ("candidate-redo", "candidate-both"))
    selected_states = ["candidate-off"]
    if seed_reached:
        selected_states.append("candidate-seed")
    if redo_reached:
        selected_states.append("candidate-redo")
    if seed_reached and redo_reached:
        selected_states.append("candidate-both")
    optional_records = []
    selected_names = [case["name"] for case in required]
    remaining = OPTIONAL_FORMAL_BUDGET_SECONDS
    if target == "native" and (seed_reached or redo_reached):
        for case in (item for item in cases if item.get("optional")):
            # Predeclared resource admission uses the OFF path, never a speedup.
            oracle_row, raw = gate.search(case, "ncbi", "admission-oracle", timeout=90, required=False)
            if oracle_row["returncode"] or oracle_row["timeout"]:
                optional_records.append({"case": case["name"], "selected": False, "reason": "live-oracle did not complete within admission cap", "record": oracle_row})
                continue
            off_row, off = gate.search(case, "candidate-off", "admission-off", timeout=90, required=False)
            if off_row["returncode"] or off_row["timeout"] or off_row.get("max_rss_kib", MAX_RSS_KIB + 1) > MAX_RSS_KIB:
                optional_records.append({"case": case["name"], "selected": False, "reason": "OFF did not complete within admission resource cap", "record": off_row})
                continue
            mapped = gate.mapped(raw)
            gate.compare(mapped, off, case["name"] + "-admission-off")
            projected = 4 * (len(selected_states) + 1) * off_row["wall_seconds"] * 1.25
            admitted = off_row["wall_seconds"] <= OPTIONAL_MAX_SECONDS and projected <= remaining
            optional_records.append({"case": case["name"], "selected": admitted, "off_seconds_diagnostic_only": off_row["wall_seconds"],
                                     "projected_formal_budget_seconds": projected, "budget_before_seconds": remaining,
                                     "reason": "predeclared OFF-time resource admission"})
            if admitted:
                remaining -= projected
                result = check_case(gate, case, selected_states, target, oracle=mapped, normal_off=(off_row, off))
                results.append(result)
                selected_names.append(case["name"])
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    if sha(gate.candidate) != original_binary_sha:
        raise RuntimeError("candidate executable changed during gates")
    gate.memory_snapshot("memory-after.json")
    summary = {
        "status": "pass", "candidate_sha": os.environ["GITHUB_SHA"], "baseline_sha": BASELINE_SHA,
        "target": target, "candidate_binary_sha256": original_binary_sha,
        "hard_gate": "exact named units and every declared normal/diagnostic CLI output, stdout, stderr, exit code",
        "seed_eligible": seed_reached, "redo_eligible": redo_reached,
        "seed_reason": "positive successful-block reach in all four viral modes" if seed_reached else "correctness passed but four-mode successful reach absent; seed and both excluded from formal",
        "redo_reason": "prepared build and consumed-hit counters positive" if redo_reached else "correctness passed but prepared reuse absent; redo and both excluded from formal",
        "selected_states": selected_states, "selected_cases": selected_names, "optional_admission": optional_records,
        "optional_max_off_seconds": OPTIONAL_MAX_SECONDS, "optional_formal_budget_seconds": OPTIONAL_FORMAL_BUDGET_SECONDS,
        "runs": len(gate.rows), "formal_performance_measurement": False,
        "diagnostic_warning": "PAIR_PROFILE adds a second complete-hit scan; TIMING fields are nested; no diagnostic elapsed time enters formal medians",
        "scope": metadata["scope"],
    }
    gate.write("summary.json", summary)
    gate.write("case-selection.json", {"candidate_sha": os.environ["GITHUB_SHA"], "selected_cases": selected_names, "optional_admission": optional_records})
    if os.environ.get("GITHUB_OUTPUT"):
        with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
            output.write("seed_eligible=" + str(seed_reached).lower() + "\n")
            output.write("redo_eligible=" + str(redo_reached).lower() + "\n")
            output.write("candidate_binary_sha256=" + original_binary_sha + "\n")
    print("PAIR_GATE_SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", required=True, choices=("native", "wasm"))
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, args.target + "-gate", seconds=3300)
    try:
        execute(gate, args.target)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "error": repr(error), "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "completed_commands": len(gate.records), "completed_searches": len(gate.rows),
                                    "formal_may_run": False})
        raise


if __name__ == "__main__":
    main()
