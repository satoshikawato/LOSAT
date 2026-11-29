#!/usr/bin/env python3
"""Ordinary-release three-state comparison after native/WASI exact-output gates.

One fixed baseline and one candidate executable are measured at LEVEL1 only.
Candidate OFF/ON isolates scalar logarithm-slice dispatch; F4 workspace stays OFF.
"""
from __future__ import annotations
import argparse
import csv
import json
import os
from pathlib import Path
import statistics

from ci_log_slice_common import Run, BASELINE_SHA, STATES, CANONICAL, byte_sha, info, sha
from ci_log_slice_gates import hardware, source_isa_contract
from ci_log_slice_handoff import consume_binary

ENGINES = ("baseline", "candidate-off", "candidate-on")


def read_gate(path, target, commit):
    summary = json.loads((path / "summary.json").read_text())
    if summary.get("status") != "pass" or summary.get("target") != target or summary.get("candidate_sha") != commit or summary.get("baseline_sha") != BASELINE_SHA:
        raise RuntimeError("semantic gate identity/status mismatch: " + str(path))
    if (path / "failure.json").exists():
        raise RuntimeError("semantic gate includes a failure record")
    if target == "native" and (summary.get("log_slice_reached") is not True or summary.get("disassembly_admitted") is not True or summary.get("fp_contract_binary_passed") is not True or summary.get("fp_contract_source_passed") is not True or summary.get("native_selected_mode") != "fused"):
        raise RuntimeError("native semantic gate lacks observed fused logarithm-slice and AVX2 instruction admission")
    return summary


def binaries(gate, native, native_path, baseline_path, candidate_bundle, baseline_bundle,
             baseline_binary_sha256, baseline_manifest_sha256, candidate_manifest_sha256):
    summary_path = baseline_path / "summary.json"
    baseline = json.loads(summary_path.read_text())
    if (baseline_path / "failure.json").exists() or baseline.get("status") != "pass" or baseline.get("kind") != "fixed-baseline-build" or baseline.get("baseline_sha") != BASELINE_SHA or baseline.get("candidate_sha") != os.environ["GITHUB_SHA"] or baseline.get("source_commit") != BASELINE_SHA:
        raise RuntimeError("fixed-baseline build identity/status mismatch")
    if baseline.get("fp_contract_source_passed") is not True or baseline.get("fp_contract_binary_passed") is not True or baseline["binary"]["sha256"] != baseline_binary_sha256:
        raise RuntimeError("fixed baseline lacks required build/FP evidence")
    gate.candidate = consume_binary(gate, candidate_bundle, "candidate", native["candidate_binary_sha256"],
                                    candidate_manifest_sha256, native_path / "summary.json")
    gate.baseline = consume_binary(gate, baseline_bundle, "baseline", baseline_binary_sha256,
                                   baseline_manifest_sha256, summary_path)
    gate.write("losat-binaries.json", {"baseline": info(gate.baseline, gate.repo), "candidate": info(gate.candidate, gate.repo),
               "baseline_commit": BASELINE_SHA, "candidate_commit": os.environ["GITHUB_SHA"],
               "baseline_engines": ["baseline"], "candidate_engines": ["candidate-off", "candidate-on"],
               "features": "ordinary default release; no diagnostics/xstats build features",
               "engine_environments": {name: STATES[name] for name in ENGINES},
               "delivery": "same-run Actions artifacts validated against producer outputs, source commits, configurations and exact byte hashes",
               "builds_in_formal": 0, "binary_artifacts_are_archival_raw_evidence": False})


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
                      "output_relation": "exact live mapped NCBI output"}
            for field in ("wall_seconds", "user_seconds", "system_seconds", "max_rss_kib", "major_page_faults", "minor_page_faults", "filesystem_inputs", "filesystem_outputs"):
                values = [row[field] for row in rows]
                record.update({field + "_median": statistics.median(values), field + "_min": min(values), field + "_max": max(values)})
            _, _, database = gate.databases[str(case["subject"])]
            prep = database["command"]
            record["database_preparation_seconds_once"] = prep["wall_seconds"]
            record["database_preparation_peak_rss_kib"] = prep["max_rss_kib"]
            for suffix in ("median", "min", "max"):
                record["single_use_prepare_plus_search_seconds_" + suffix + "_estimate"] = prep["wall_seconds"] + record["wall_seconds_" + suffix]
                record["single_use_phase_peak_rss_kib_" + suffix] = max(prep["max_rss_kib"], record["max_rss_kib_" + suffix])
            summary.append(record)
    effects = []
    for case in cases:
        by_engine = {row["engine"]: row for row in summary if row["case"] == case["name"]}
        baseline, off, on = (by_engine[name] for name in ENGINES)
        for row in by_engine.values():
            row["speedup_vs_fixed_baseline"] = baseline["wall_seconds_median"] / row["wall_seconds_median"]
            row["speedup_vs_candidate_off"] = off["wall_seconds_median"] / row["wall_seconds_median"]
            row["rss_ratio_vs_candidate_off"] = row["max_rss_kib_median"] / off["max_rss_kib_median"]
        base_time, off_time, on_time = (row["wall_seconds_median"] for row in (baseline, off, on))
        effects.append({"case": case["name"],
                        "log_slice_on_vs_off_speedup": off_time / on_time,
                        "log_slice_seconds_saved": off_time - on_time,
                        "candidate_on_vs_fixed_baseline_speedup": base_time / on_time,
                        "candidate_off_vs_fixed_baseline_speedup": base_time / off_time,
                        "log_slice_peak_rss_ratio": on["max_rss_kib_median"] / off["max_rss_kib_median"],
                        "newton_level": 1,
                        "interpretation": "same candidate OFF/ON measures per-slice scalar logarithm dispatch with unchanged ln arithmetic; fixed baseline controls unrelated executable/code-layout drift; differences of medians are descriptive, not a confidence interval"})
    return summary, effects


def execute(gate, native_path, wasm_path, baseline_path, candidate_bundle, baseline_bundle,
            baseline_binary_sha256, baseline_manifest_sha256, candidate_manifest_sha256):
    metadata = gate.identity()
    hardware(gate, "native")
    source_isa_contract(gate)
    commit = os.environ["GITHUB_SHA"]
    native = read_gate(native_path, "native", commit)
    wasm = read_gate(wasm_path, "wasm", commit)
    gate.write("admission.json", {"native_summary": info(native_path / "summary.json", gate.repo),
                                  "wasm_summary": info(wasm_path / "summary.json", gate.repo),
                                  "observed_native_log_slice": native["log_slice_reached"],
                                  "avx2_instruction_admitted": native["disassembly_admitted"], "engines": list(ENGINES),
                                  "scope": "hard semantic or hardware failures block formal timing"})
    binaries(gate, native, native_path, baseline_path, candidate_bundle, baseline_bundle,
             baseline_binary_sha256, baseline_manifest_sha256, candidate_manifest_sha256)
    candidate_sha, baseline_sha = sha(gate.candidate), sha(gate.baseline)
    gate.install_tools()
    cases = gate.fixtures(include_optional=False, include_ecoli=True)
    if [case["name"] for case in cases] != native["cases"]:
        raise RuntimeError("formal cases differ from native semantic gate")
    count_engines = len(ENGINES) * len(cases)
    expected_searches = len(cases) + 4 * count_engines
    metadata.update(candidate_binary_sha256=candidate_sha, baseline_binary_sha256=baseline_sha,
                    engines=list(ENGINES), warmups=1, retained_trials=3,
                    expected_search_processes=expected_searches, expected_measured_processes=3 * count_engines,
                    formal_environment="all inherited LOSAT variables removed; LEVEL1, NEWTON_WORKSPACE=0, PAIR_JOIN=0 and PREPARED_COMPO=0 fixed; only LOG_SLICE differs",
                    engine_environments={name: STATES[name] for name in ENGINES},
                    ncbi_role="one mapped live exact-output oracle per case, not a formal speed comparator",
                    comparator_omission="DIAMOND is not executed in this experiment: the prebuilt comparator may automatically select AVX-512 and has no verified runtime cap; omitted to honor the user's ISA restriction, not because of a benchmark result",
                    rotation="case index plus retained trial index; all processes serial on CPU 0",
                    statistical_limit="three samples, full min-max, no confidence interval or best-sample selection",
                    attribution="same candidate executable OFF/ON isolates per-slice scalar logarithm dispatch on native generic x86; fixed baseline measures executable drift; all states run LEVEL1",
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
        engines_by_case[name] = engines
        warm = {}
        for engine in engines:
            _, warm[engine] = gate.search(case, engine, "warmup", timeout=180)
            gate.compare(expected, warm[engine], name + "-" + engine + "-warmup")
        for trial in range(3):
            offset = (case_index + trial) % len(engines)
            for engine in engines[offset:] + engines[:offset]:
                _, actual = gate.search(case, engine, "measured", trial, timeout=180)
                gate.compare(expected, actual, name + "-" + engine + "-measured-" + str(trial))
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
              "comparator_omission": metadata["comparator_omission"],
              "single_use_estimates": "one measured database preparation plus each search trial; construction is not three-sample evidence; phase RSS uses max, never addition"}
    gate.write("summary.json", result)
    with (gate.evidence / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    gate.memory_snapshot("memory-after.json")
    print("LOG_SLICE_FORMAL_SUMMARY_JSON " + json.dumps(result, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    parser.add_argument("--native-gate", required=True, type=Path)
    parser.add_argument("--wasm-gate", required=True, type=Path)
    parser.add_argument("--baseline-build", required=True, type=Path)
    parser.add_argument("--candidate-bundle", required=True, type=Path)
    parser.add_argument("--baseline-bundle", required=True, type=Path)
    parser.add_argument("--baseline-binary-sha256", required=True)
    parser.add_argument("--baseline-manifest-sha256", required=True)
    parser.add_argument("--candidate-manifest-sha256", required=True)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "log-slice-formal")
    try:
        execute(gate, args.native_gate, args.wasm_gate, args.baseline_build,
                args.candidate_bundle, args.baseline_bundle, args.baseline_binary_sha256,
                args.baseline_manifest_sha256, args.candidate_manifest_sha256)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "error": repr(error), "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "completed_commands": len(gate.records), "completed_searches": len(gate.rows)})
        raise


if __name__ == "__main__":
    main()
