#!/usr/bin/env python3
"""Ordinary-release four-state comparison after native/WASI semantic admission.

Both baseline labels use the fixed baseline executable. Both candidate labels use
one candidate executable. The old LEVEL2 scalar choice is measured separately
from the new eight-lane plus pooled-tail change; only the latter is new code.
"""
from __future__ import annotations
import argparse
import csv
import json
import os
from pathlib import Path
import statistics

from ci_newton_common import Run, BASELINE_SHA, STATES, CANONICAL, byte_sha, info, sha
from ci_newton_gates import hardware

ENGINES = ("baseline", "baseline-level2", "candidate-f4", "candidate-f8")


def read_gate(path, target, commit):
    summary = json.loads((path / "summary.json").read_text())
    if summary.get("status") != "pass" or summary.get("target") != target or summary.get("candidate_sha") != commit or summary.get("baseline_sha") != BASELINE_SHA:
        raise RuntimeError("semantic gate identity/status mismatch: " + str(path))
    if (path / "failure.json").exists():
        raise RuntimeError("semantic gate includes a failure record")
    if target == "native" and (summary.get("avx512_reached") is not True or summary.get("disassembly_admitted") is not True):
        raise RuntimeError("native semantic gate lacks observed eight-lane and instruction admission")
    return summary


def build(gate, expected):
    gate.candidate = gate.repo / "binaries/newton-candidate/losat"
    candidate_target = gate.repo / "targets/newton-native-command"
    old_hash = sha(gate.candidate) if gate.candidate.is_file() else None
    reused = old_hash == expected
    if not reused:
        gate.command("rebuild-exact-gated-candidate", ["cargo", "build", "--release", "--locked", "--bin", "losat"],
                     cwd=gate.repo / "LOSAT", env={"CARGO_TARGET_DIR": str(candidate_target)},
                     timeout=1800, resource_measure=True)
        gate.candidate.parent.mkdir(parents=True, exist_ok=True)
        gate.candidate.write_bytes((candidate_target / "release/losat").read_bytes())
        gate.candidate.chmod(0o755)
    if sha(gate.candidate) != expected:
        raise RuntimeError("formal executable differs from ordinary release admitted by native gate")
    gate.write("cache-identity.json", {"candidate_expected_sha256": expected, "cached_binary_sha256": old_hash,
                                       "cache_hit": os.environ.get("BUILD_CACHE_HIT"), "candidate_build_skipped": reused,
                                       "candidate_binary_sha256": sha(gate.candidate), "candidate_commit": os.environ["GITHUB_SHA"]})
    baseline_root = gate.repo / "newton-baseline"
    gate.command("baseline-worktree", ["git", "worktree", "add", "--detach", baseline_root, BASELINE_SHA], timeout=300)
    baseline_head = gate.command("baseline-head", ["git", "rev-parse", "HEAD"], cwd=baseline_root)
    if gate.bytes(baseline_head).decode().strip() != BASELINE_SHA:
        raise RuntimeError("wrong baseline checkout")
    gate.command("baseline-clean", ["git", "diff", "--exit-code"], cwd=baseline_root)
    gate.command("baseline-release-build", ["cargo", "build", "--release", "--locked", "--bin", "losat"],
                 cwd=baseline_root / "LOSAT", env={"CARGO_TARGET_DIR": str(candidate_target)},
                 timeout=1800, resource_measure=True)
    gate.baseline = gate.repo / "binaries/newton-baseline/losat"
    gate.baseline.parent.mkdir(parents=True, exist_ok=True)
    gate.baseline.write_bytes((candidate_target / "release/losat").read_bytes())
    gate.baseline.chmod(0o755)
    gate.write("losat-binaries.json", {"baseline": info(gate.baseline, gate.repo), "candidate": info(gate.candidate, gate.repo),
                                       "baseline_commit": BASELINE_SHA, "candidate_commit": os.environ["GITHUB_SHA"],
                                       "baseline_engines": ["baseline", "baseline-level2"],
                                       "candidate_engines": ["candidate-f4", "candidate-f8"],
                                       "features": "ordinary default release; no diagnostics/xstats build features",
                                       "engine_environments": {name: STATES[name] for name in ENGINES}})


def summarize(gate, cases, engines_by_case):
    summary = []
    for case in cases:
        for engine in engines_by_case[case["name"]]:
            rows = [row for row in gate.rows if row["case"] == case["name"] and row["engine"] == engine and row["formal_timing_eligible"]]
            if len(rows) != 3 or {row["trial"] for row in rows} != {0, 1, 2}:
                raise RuntimeError("not exactly three retained trials")
            if len({row["output_sha256"] for row in rows}) != 1:
                raise RuntimeError("unstable search output")
            record = {"case": case["name"], "mode": case["mode"], "engine": engine, "retained_trials": 3,
                      "output_sha256": rows[0]["output_sha256"], "output_lines": rows[0]["output_lines"],
                      "output_relation": "different algorithm; not matched sensitivity" if engine.startswith("diamond-") else "exact live mapped NCBI output"}
            for field in ("wall_seconds", "user_seconds", "system_seconds", "max_rss_kib", "major_page_faults", "minor_page_faults", "filesystem_inputs", "filesystem_outputs"):
                values = [row[field] for row in rows]
                record.update({field + "_median": statistics.median(values), field + "_min": min(values), field + "_max": max(values)})
            _, _, database = gate.databases[str(case["subject"])]
            prep = database["diamond"]["command"] if engine.startswith("diamond-") else database["command"]
            record["database_preparation_seconds_once"] = prep["wall_seconds"]
            record["database_preparation_peak_rss_kib"] = prep["max_rss_kib"]
            for suffix in ("median", "min", "max"):
                record["single_use_prepare_plus_search_seconds_" + suffix + "_estimate"] = prep["wall_seconds"] + record["wall_seconds_" + suffix]
                record["single_use_phase_peak_rss_kib_" + suffix] = max(prep["max_rss_kib"], record["max_rss_kib_" + suffix])
            summary.append(record)
    effects = []
    for case in cases:
        by_engine = {row["engine"]: row for row in summary if row["case"] == case["name"]}
        base1, base2, new1, new2 = (by_engine[name] for name in ENGINES)
        for row in by_engine.values():
            row["speedup_vs_fixed_default_baseline"] = base1["wall_seconds_median"] / row["wall_seconds_median"]
            row["speedup_vs_candidate_level1"] = new1["wall_seconds_median"] / row["wall_seconds_median"]
            row["rss_ratio_vs_candidate_level1"] = row["max_rss_kib_median"] / new1["max_rss_kib_median"]
        b1, b2, n1, n2 = (row["wall_seconds_median"] for row in (base1, base2, new1, new2))
        effects.append({"case": case["name"],
                        "baseline_existing_scalar_level2_speedup": b1 / b2,
                        "candidate_whole_level2_speedup": n1 / n2,
                        "new_implementation_at_same_level2_speedup": b2 / n2,
                        "candidate_level1_speedup_vs_fixed_level1": b1 / n1,
                        "existing_scalar_level2_seconds_saved": b1 - b2,
                        "candidate_whole_level2_seconds_saved": n1 - n2,
                        "difference_of_level_effects_seconds": (n1 - n2) - (b1 - b2),
                        "interpretation": "F8 plus pooled small-batch/tail change is combined; baseline LEVEL2 controls pre-existing scalar AVX-512 selection; differences of medians are descriptive, not a causal proof or confidence interval"})
    return summary, effects


def execute(gate, native_path, wasm_path):
    metadata = gate.identity()
    hardware(gate, "native")
    commit = os.environ["GITHUB_SHA"]
    native = read_gate(native_path, "native", commit)
    wasm = read_gate(wasm_path, "wasm", commit)
    gate.write("admission.json", {"native_summary": info(native_path / "summary.json", gate.repo),
                                  "wasm_summary": info(wasm_path / "summary.json", gate.repo),
                                  "observed_native_avx512": native["avx512_reached"],
                                  "actual_zmm_arithmetic": native["disassembly_admitted"], "engines": list(ENGINES),
                                  "scope": "hard semantic or hardware failures block formal timing"})
    build(gate, native["candidate_binary_sha256"])
    candidate_sha, baseline_sha = sha(gate.candidate), sha(gate.baseline)
    gate.install_tools(diamond=True)
    cases = gate.fixtures(include_optional=False, include_ecoli=True)
    if [case["name"] for case in cases] != native["cases"]:
        raise RuntimeError("formal cases differ from native semantic gate")
    count_engines = sum(len(ENGINES) + (2 if case["name"] == "ecoli-self-blastp" else 0) for case in cases)
    expected_searches = len(cases) + 4 * count_engines
    metadata.update(candidate_binary_sha256=candidate_sha, baseline_binary_sha256=baseline_sha,
                    engines=list(ENGINES), warmups=1, retained_trials=3,
                    expected_search_processes=expected_searches, expected_measured_processes=3 * count_engines,
                    formal_environment="all inherited LOSAT variables removed; PAIR_JOIN=0 and PREPARED_COMPO=0; only existing NEWTONEXACT_LEVEL differs",
                    engine_environments={name: STATES[name] for name in ENGINES},
                    ncbi_role="one mapped live exact-output oracle per case, not a formal speed comparator",
                    diamond_role="same-runner Ecoli default/sensitive throughput context; differing algorithms and outputs",
                    rotation="case index plus retained trial index; all processes serial on CPU 0",
                    statistical_limit="three samples, full min-max, no confidence interval or best-sample selection",
                    attribution="same-level baseline LEVEL2 controls prior scalar AVX-512 behavior; new F8 and workspace pooling measured as one change",
                    database_preparation="search medians use prebuilt database; preparation costs separately retained",
                    internal_setup="all internal allocation, translation, index/preparation and output included in each CLI sample")
    gate.write("environment.json", metadata)
    engines_by_case, parity = {}, []
    for case_index, case in enumerate(cases):
        name = case["name"]
        _, raw_ncbi = gate.search(case, "ncbi", "oracle", timeout=180)
        expected = gate.mapped(raw_ncbi)
        if byte_sha(expected[1]) != CANONICAL[name]:
            raise RuntimeError("live NCBI canonical output changed")
        engines = list(ENGINES)
        if name == "ecoli-self-blastp":
            engines += ["diamond-default", "diamond-sensitive"]
        engines_by_case[name] = engines
        warm = {}
        for engine in engines:
            _, warm[engine] = gate.search(case, engine, "warmup", timeout=180)
            if not engine.startswith("diamond-"):
                gate.compare(expected, warm[engine], name + "-" + engine + "-warmup")
        for trial in range(3):
            offset = (case_index + trial) % len(engines)
            for engine in engines[offset:] + engines[:offset]:
                _, actual = gate.search(case, engine, "measured", trial, timeout=180)
                gate.compare(warm[engine] if engine.startswith("diamond-") else expected, actual,
                             name + "-" + engine + "-measured-" + str(trial), diamond=engine.startswith("diamond-"))
        parity.append({"case": name, "status": "pass", "engines": list(ENGINES),
                       "output_sha256": byte_sha(expected[1]),
                       "compared": "exit code, complete output, stdout and stderr after existing wording mapping only"})
        gate.write("parity.json", parity)
    if len(gate.rows) != expected_searches or sha(gate.candidate) != candidate_sha or sha(gate.baseline) != baseline_sha:
        raise RuntimeError("process count or executable identity changed")
    rows, effects = summarize(gate, cases, engines_by_case)
    result = {"status": "pass", "candidate_sha": commit, "baseline_sha": BASELINE_SHA,
              "search_processes": expected_searches, "live_oracles": len(cases), "warmups": count_engines,
              "measured_processes": 3 * count_engines, "engines": list(ENGINES), "rows": rows,
              "effects": effects, "parity": parity, "scope": metadata["scope"],
              "ncbi_speed_summary": "not measured; oracle timings excluded", "diagnostic_timings_included": False,
              "single_use_estimates": "one measured database preparation plus each search trial; construction is not three-sample evidence; phase RSS uses max, never addition"}
    gate.write("summary.json", result)
    with (gate.evidence / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    gate.memory_snapshot("memory-after.json")
    print("NEWTON_FORMAL_SUMMARY_JSON " + json.dumps(result, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    parser.add_argument("--native-gate", required=True, type=Path)
    parser.add_argument("--wasm-gate", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "newton-formal")
    try:
        execute(gate, args.native_gate, args.wasm_gate)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "error": repr(error), "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "completed_commands": len(gate.records), "completed_searches": len(gate.rows)})
        raise


if __name__ == "__main__":
    main()
