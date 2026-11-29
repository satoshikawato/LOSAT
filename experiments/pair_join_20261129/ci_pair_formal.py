#!/usr/bin/env python3
"""Formal full-process 2x2 ablation, only after both semantic jobs pass.

Candidate OFF/seed/redo/both share one identical release executable. A correct
but unreached path is excluded by an explicit admission record, independently
of the other path. No instrumented run or prior CI time is a formal sample.
"""
from __future__ import annotations
import argparse
import csv
import json
import os
from pathlib import Path
import statistics

from ci_pair_common import Run, BASELINE_SHA, STATES, CANONICAL, byte_sha, info, sha


def read_gate(path, target, commit):
    summary = json.loads((path / "summary.json").read_text())
    if summary.get("status") != "pass" or summary.get("target") != target or summary.get("candidate_sha") != commit or summary.get("baseline_sha") != BASELINE_SHA:
        raise RuntimeError("semantic gate identity/status mismatch: " + str(path))
    if (path / "failure.json").exists():
        raise RuntimeError("semantic gate includes a failure record")
    return summary


def build(gate, expected):
    gate.candidate = gate.repo / "binaries/candidate/losat"
    candidate_target = gate.repo / "targets/pair-native-command"
    old_hash = sha(gate.candidate) if gate.candidate.is_file() else None
    reused = old_hash == expected
    if not reused:
        # A cache fallback may contain another commit. It is never executed.
        gate.command("rebuild-exact-gated-candidate", ["cargo", "build", "--release", "--locked", "--bin", "losat"],
                     cwd=gate.repo / "LOSAT", env={"CARGO_TARGET_DIR": str(candidate_target)}, timeout=1800, resource_measure=True)
        gate.candidate.parent.mkdir(parents=True, exist_ok=True)
        gate.candidate.write_bytes((candidate_target / "release/losat").read_bytes())
        gate.candidate.chmod(0o755)
    if sha(gate.candidate) != expected:
        raise RuntimeError("formal executable differs from ordinary release used by native correctness gate")
    gate.write("cache-identity.json", {"candidate_expected_sha256": expected, "cached_binary_sha256": old_hash,
                                       "cache_hit": os.environ.get("BUILD_CACHE_HIT"), "candidate_build_skipped": reused,
                                       "candidate_binary_sha256": sha(gate.candidate), "candidate_commit": os.environ["GITHUB_SHA"],
                                       "cache_scope": "same repository/branch Actions cache; executable not included in evidence artifacts"})
    baseline_root = gate.repo / "baseline"
    gate.command("baseline-worktree", ["git", "worktree", "add", "--detach", baseline_root, BASELINE_SHA], timeout=300)
    baseline_head = gate.command("baseline-head", ["git", "rev-parse", "HEAD"], cwd=baseline_root)
    if gate.bytes(baseline_head).decode().strip() != BASELINE_SHA:
        raise RuntimeError("wrong baseline checkout")
    gate.command("baseline-clean", ["git", "diff", "--exit-code"], cwd=baseline_root)
    # Preserve candidate first, then reuse its compiled dependency directory.
    gate.command("baseline-release-build", ["cargo", "build", "--release", "--locked", "--bin", "losat"],
                 cwd=baseline_root / "LOSAT", env={"CARGO_TARGET_DIR": str(candidate_target)}, timeout=1800, resource_measure=True)
    gate.baseline = gate.repo / "binaries/baseline/losat"
    gate.baseline.parent.mkdir(parents=True, exist_ok=True)
    gate.baseline.write_bytes((candidate_target / "release/losat").read_bytes())
    gate.baseline.chmod(0o755)
    gate.write("losat-binaries.json", {"baseline": info(gate.baseline, gate.repo), "candidate": info(gate.candidate, gate.repo),
                                       "baseline_commit": BASELINE_SHA, "candidate_commit": os.environ["GITHUB_SHA"],
                                       "candidate_all_states_same_binary": True, "features": "ordinary default release; no diagnostics/xstats features",
                                       "build_flags": ["cargo", "build", "--release", "--locked", "--bin", "losat"]})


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
            # Phase peaks are sequential; this is max(), never an invented sum.
            summary.append(record)
    for case in cases:
        off = next(row for row in summary if row["case"] == case["name"] and row["engine"] == "candidate-off")
        baseline = next(row for row in summary if row["case"] == case["name"] and row["engine"] == "baseline")
        for row in summary:
            if row["case"] == case["name"]:
                row["speedup_vs_fixed_baseline"] = baseline["wall_seconds_median"] / row["wall_seconds_median"]
                row["speedup_vs_candidate_off"] = off["wall_seconds_median"] / row["wall_seconds_median"]
                row["rss_ratio_vs_candidate_off"] = row["max_rss_kib_median"] / off["max_rss_kib_median"]
    return summary


def execute(gate, native_path, wasm_path):
    metadata = gate.identity()
    commit = os.environ["GITHUB_SHA"]
    native = read_gate(native_path, "native", commit)
    wasm = read_gate(wasm_path, "wasm", commit)
    seed = native["seed_eligible"] and wasm["seed_eligible"]
    redo = native["redo_eligible"] and wasm["redo_eligible"]
    if not (seed or redo):
        raise RuntimeError("neither experimental path has passed native/WASI admission; no formal timing allowed")
    states = ["candidate-off"]
    if seed:
        states.append("candidate-seed")
    if redo:
        states.append("candidate-redo")
    if seed and redo:
        states.append("candidate-both")
    gate.write("admission.json", {"native_summary": info(native_path / "summary.json", gate.repo),
                                  "wasm_summary": info(wasm_path / "summary.json", gate.repo),
                                  "seed_eligible": seed, "redo_eligible": redo, "selected_states": states,
                                  "note": "hard semantic failures block this job; lack of successful reach excludes only that path"})
    build(gate, native["candidate_binary_sha256"])
    candidate_sha, baseline_sha = sha(gate.candidate), sha(gate.baseline)
    gate.install_tools(diamond=True)
    all_cases = gate.fixtures(include_optional=True)
    names = native["selected_cases"]
    cases = [case for case in all_cases if case["name"] in names]
    if [case["name"] for case in cases] != names:
        raise RuntimeError("selected native-gate cases unavailable or reordered")
    count_engines = sum(len(states) + 1 + (2 if case["name"] == "ecoli-self-blastp" else 0) for case in cases)
    expected_searches = len(cases) + 4 * count_engines
    metadata.update(candidate_binary_sha256=candidate_sha, baseline_binary_sha256=baseline_sha,
                    states=states, candidate_all_states_same_binary=True, warmups=1, retained_trials=3,
                    expected_search_processes=expected_searches, expected_measured_processes=3 * count_engines,
                    formal_environment="all inherited LOSAT_* removed; only two explicitly recorded experiment switches set on candidate",
                    ncbi_role="one live mapped exact-output oracle per case; no formal NCBI speed median",
                    diamond_role="new same-runner Ecoli default/sensitive measurements; differing algorithms and outputs; not a parity oracle or matched sensitivity",
                    rotation="case index plus retained trial index; all variants serial on CPU 0",
                    statistical_limit="three retained samples; report full range; no confidence interval or fastest-sample selection",
                    database_preparation="search medians use prebuilt DB; single-use preparation plus search is reported separately",
                    query_index_build="all internal index/translation/preparation time is inside each CLI wall sample")
    gate.write("environment.json", metadata)
    engines_by_case, parity = {}, []
    for case_index, case in enumerate(cases):
        name = case["name"]
        _, ncbi = gate.search(case, "ncbi", "oracle", timeout=180)
        expected = gate.mapped(ncbi)
        if name in CANONICAL and byte_sha(expected[1]) != CANONICAL[name]:
            raise RuntimeError("live NCBI canonical output changed")
        engines = ["baseline"] + states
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
        parity.append({"case": name, "status": "pass", "engines": [e for e in engines if not e.startswith("diamond-")],
                       "output_sha256": byte_sha(expected[1]), "compared": "exit code, output file, stdout and stderr after existing wording mapping only"})
        gate.write("parity.json", parity)
    if len(gate.rows) != expected_searches or sha(gate.candidate) != candidate_sha or sha(gate.baseline) != baseline_sha:
        raise RuntimeError("process count or executable identity changed")
    rows = summarize(gate, cases, engines_by_case)
    result = {"status": "pass", "candidate_sha": commit, "baseline_sha": BASELINE_SHA,
              "search_processes": expected_searches, "live_oracles": len(cases), "warmups": count_engines,
              "measured_processes": 3 * count_engines, "selected_states": states,
              "rows": rows, "parity": parity, "scope": metadata["scope"],
              "ncbi_speed_summary": "not measured; oracle timings excluded", "diagnostic_timings_included": False,
              "single_use_estimates": "one measured database preparation plus each search trial; preparation itself was not repeated three times; phase RSS combined with max, never addition"}
    gate.write("summary.json", result)
    with (gate.evidence / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    gate.memory_snapshot("memory-after.json")
    print("PAIR_FORMAL_SUMMARY_JSON " + json.dumps(result, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    parser.add_argument("--native-gate", required=True, type=Path)
    parser.add_argument("--wasm-gate", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "formal", seconds=3300)
    try:
        execute(gate, args.native_gate, args.wasm_gate)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "error": repr(error), "candidate_sha": os.environ.get("GITHUB_SHA"),
                                    "completed_commands": len(gate.records), "completed_searches": len(gate.rows)})
        raise


if __name__ == "__main__":
    main()
