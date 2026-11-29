#!/usr/bin/env python3
"""Independently audit the four integrated-experiment evidence directories.

Reads saved evidence only: no search, compilation, network, or CI operations.
Recomputes formal statistics from raw records and GNU time files, and keeps
instrumented/auxiliary results separate from the formal measurements.

Example:
  python verify_integrated_evidence.py --formal results-formal \
    --native results-native --wasm results-wasm --refined results-refined \
    --output integrated_evidence_analysis.json

Exit 0 means all implemented checks passed; exit 1 means missing or inconsistent
evidence. The JSON is written on either outcome. This audits the retained hashes
and CI comparison records: full search outputs and executables are deliberately
absent from the evidence bundle and are not independently rerun here.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys


BASELINE = "f58753e096b9f7e2d7021c7cec650f79d821eca6"
CANDIDATE = "909486b78e1ea5f731072f63cac073dfdbece43c"
BASELINE_BINARY = "f729b631e83ad7aa65d98c1050b204123c0b60cede43531e56c1212c652e5e4a"
EMPTY_SHA256 = hashlib.sha256(b"").hexdigest()
CASES = {
    "viral-blastp": ("blastp", "a8ef0a3e396ba1991350efb0c6424753daf55fb96b14a8691ad0665f5f519f03"),
    "viral-blastx": ("blastx", "dd16b5959b4fdf0d3e66606e3d1ca0cd79dea992e8f1ffc4536c00928c1f3446"),
    "viral-tblastn": ("tblastn", "e38d30c40ef214fad354d943a753b8174f170f4866f176d0df07e608c8424007"),
    "viral-tblastx": ("tblastx", "eb6237a6c27d7a4bc1a0c94a276a54675c916973404ba384a95d493b527437ea"),
    "ecoli-self-blastp": ("blastp", "7cb1364c1527201b33d69af5c1638cea408a98ef5aebfd0ecff6df229b973fa0"),
}
INPUTS = {
    "MjeNMV.faa": "28978f3829521be1ea03f5e5cf94d4a5401010f4186b7f6fb81d317ab5bc50fd",
    "MjeNMV.fasta": "46789440577a4a874e148dec44a2b65ca57655b8254c10c2537f3c44fee4ddd1",
    "MeenMJNV.faa": "4d686e0cdd0c4bd386507cb60838d34014205f9b1e8dae1cbc5f9528b56e9f54",
    "MeenMJNV.fasta": "0cea593f509539b0ca6cc7782fa1a1c79b24ba081f2e8cf2495f2bed17357f54",
    "Ecoli_K12_MG1655.faa": "295d1df9c925468db10e67919b20e36ac6217b539785b0284544bb83c6c8978f",
}
LOSAT_ENGINES = ("baseline", "candidate-off", "candidate-on")
TIME_FIELDS = (
    "user_seconds", "system_seconds", "max_rss_kib", "major_page_faults",
    "minor_page_faults", "filesystem_inputs", "filesystem_outputs",
    "voluntary_context_switches", "involuntary_context_switches",
)
SUMMARY_FIELDS = ("wall_seconds", "user_seconds", "system_seconds", "max_rss_kib")
CACHE_FIELDS = ("DP_ADJTABLE_BUILDS", "DP_ADJTABLE_HITS", "DP_ADJTABLE_DECLINED")
PROTEIN_WRAPPER = "algorithm::blastp::gapalign::tests::wide_lanes_give_the_scalar_ports_results"
ADJUSTED_TABLE_TESTS = (
    "utils::xdrop_simd::adjtable_tests::adjusted_tables_cache_keys_every_score_and_stays_bounded",
    "utils::xdrop_simd::adjtable_tests::adjusted_tables_keep_dp_results_and_fallbacks",
    "utils::xdrop_simd::adjtable_tests::adjusted_tables_reach_lane_boundaries_and_preserve_lazy_fallback",
)
REQUIRED_SHARED_SOURCES = {
    "LOSAT/src/utils/xdrop_simd.rs", "LOSAT/src/utils/xdrop_adjtable_tests.rs",
    "LOSAT/src/utils/xstats.rs", "LOSAT/src/algorithm/blastp/gapalign.rs",
    "LOSAT/src/algorithm/blastp/blast_engine.rs", "LOSAT/Cargo.toml",
    "LOSAT/Cargo.lock", "LOSAT/.cargo/config.toml",
}
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def finite_number(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def near(a, b, tolerance=1e-10) -> bool:
    return finite_number(a) and finite_number(b) and math.isclose(a, b, rel_tol=1e-10, abs_tol=tolerance)


def scalar_summary(values):
    if not values or not all(finite_number(x) for x in values):
        raise ValueError("statistics require finite, nonempty samples")
    return {"median": statistics.median(values), "min": min(values), "max": max(values)}


def engines_for(case):
    return list(LOSAT_ENGINES) + (["diamond-default", "diamond-sensitive"] if case == "ecoli-self-blastp" else [])


def expected_formal_keys():
    result = []
    for case_number, case in enumerate(CASES):
        engines = engines_for(case)
        result.append((case, "ncbi", "oracle", 0))
        result.extend((case, engine, "warmup", 0) for engine in engines)
        for trial in range(3):
            offset = (case_number + trial) % len(engines)
            result.extend((case, engine, "measured", trial) for engine in engines[offset:] + engines[:offset])
    return result


def parse_timing_lines(text):
    """Parse actual stderr; do not trust the helper's pre-parsed JSON alone."""
    result = []
    for line in text.splitlines():
        match = re.fullmatch(r"\[TIMING\]\s+([^:]+):\s*(.*)", line)
        if match is None:
            continue
        name, body = match.groups()
        seconds = {}
        for item in re.finditer(r"\b([A-Za-z][A-Za-z_0-9]*)\s+(" + NUMBER + r")s\b", body):
            seconds[item.group(1)] = float(item.group(2))
        leading = re.match(r"(" + NUMBER + r")s\b", body)
        if leading:
            seconds["value"] = float(leading.group(1))
        assignments = dict(re.findall(r"\b([A-Za-z][A-Za-z_0-9]*)=([^\s,)]+)", body))
        row = {"name": name, "raw": line, "seconds": seconds, "assignments": assignments}
        count = re.match(r"([0-9]+)(?=\s|$|\()", body)
        if count and leading is None:
            row["leading_count"] = int(count.group(1))
        result.append(row)
    return result


def parse_cache_counters(text):
    counters = {}
    for match in re.finditer(r"^\[X_STATS\] (DP_ADJTABLE_(?:BUILDS|HITS|DECLINED))=(\d+)$", text, re.MULTILINE):
        name, value = match.groups()
        if name in counters:
            raise ValueError("duplicate counter: " + name)
        counters[name] = int(value)
    if set(counters) != set(CACHE_FIELDS):
        raise ValueError("missing cache counter(s)")
    return counters


def block_coverage(blocks, query_count=4321):
    """Reject gaps, duplicate/overlapping intervals, and out-of-order replay."""
    cursor = 0
    intervals = []
    for block in blocks:
        start = int(block["assignments"]["first_query"])
        count = int(block["assignments"]["queries"])
        if count <= 0 or start != cursor:
            raise ValueError(f"block coverage/order error: expected {cursor}, got [{start}, {start + count})")
        cursor = start + count
        intervals.append({"first_query": start, "queries": count, "end_query_exclusive": cursor})
    if not intervals or cursor != query_count:
        raise ValueError(f"block coverage ends at {cursor}, expected {query_count}")
    return intervals


def amdahl(total, component, factor=None):
    if not (finite_number(total) and finite_number(component) and 0 <= component < total):
        raise ValueError("Amdahl component must lie in [0, total)")
    denominator = total - component + (component / factor if factor is not None else 0)
    return total / denominator


class EvidenceMissing(Exception):
    pass


class Audit:
    def __init__(self, expected_candidate, auxiliary_candidate=None):
        self.expected_candidate = expected_candidate
        self.expected_auxiliary = auxiliary_candidate or expected_candidate
        self.auxiliary_explicit = auxiliary_candidate is not None
        self.checks = []
        self.warnings = []
        self.inputs = {}

    def check(self, name, condition, *, observed=None, expected=None):
        item = {"id": name, "status": "pass" if condition else "fail"}
        if observed is not None:
            item["observed"] = observed
        if expected is not None:
            item["expected"] = expected
        self.checks.append(item)
        return bool(condition)

    def warn(self, name, message):
        self.warnings.append({"id": name, "message": message})

    def read(self, path: Path) -> bytes:
        if not path.is_file():
            self.check("file_exists:" + str(path), False)
            raise EvidenceMissing(str(path))
        data = path.read_bytes()
        self.inputs[str(path.resolve())] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
        return data

    def json(self, path):
        return json.loads(self.read(path))

    def jsonl(self, path):
        return [json.loads(line) for line in self.read(path).splitlines() if line.strip()]

    def info_matches(self, name, path, metadata):
        data = self.read(path)
        self.check(name + ":bytes", len(data) == metadata["bytes"], observed=len(data), expected=metadata["bytes"])
        actual = hashlib.sha256(data).hexdigest()
        self.check(name + ":sha256", actual == metadata["sha256"], observed=actual, expected=metadata["sha256"])
        return data

    def summary_pass(self, prefix, obj):
        self.check(prefix + ":status", obj.get("status") == "pass", observed=obj.get("status"), expected="pass")

    def no_failure_files(self, prefix, directory):
        failures = [p.name for p in directory.glob("*failure*.json")] + [p.name for p in directory.glob("first-divergence.json")]
        self.check(prefix + ":no_failure_records", not failures, observed=failures)

    def timer(self, prefix, path, row):
        lines = self.read(path).decode().splitlines()
        parts = lines[-1].split("\t") if lines else []
        if not self.check(prefix + ":gnu_time_field_count", len(parts) == 9, observed=len(parts), expected=9):
            return
        values = [float(value) if index < 2 else int(value) for index, value in enumerate(parts)]
        for field, value in zip(TIME_FIELDS, values):
            self.check(prefix + ":gnu_time:" + field, near(row.get(field), value), observed=row.get(field), expected=value)

    def inputs_match(self, prefix, rows, names):
        actual = {Path(item["path"]).name: item["sha256"] for item in rows}
        expected = {name: INPUTS[name] for name in names}
        self.check(prefix + ":input_hashes", actual == expected, observed=actual, expected=expected)


def check_formal(audit, directory):
    prefix = "formal"
    audit.no_failure_files(prefix, directory)
    env = audit.json(directory / "environment.json")
    summary = audit.json(directory / "summary.json")
    raw = audit.jsonl(directory / "raw.jsonl")
    audit.summary_pass(prefix, summary)
    audit.check(prefix + ":baseline_commit", env.get("baseline_sha") == BASELINE)
    audit.check(prefix + ":candidate_commit", env.get("candidate_sha") == audit.expected_candidate)
    audit.check(prefix + ":candidate_commit_file", audit.read(directory / "candidate-sha.txt").decode().strip() == audit.expected_candidate)
    audit.check(prefix + ":baseline_commit_file", audit.read(directory / "baseline-sha.txt").decode().strip() == BASELINE)
    audit.check(prefix + ":fixed_baseline_binary", env.get("baseline_binary_sha256") == BASELINE_BINARY)
    audit.check(prefix + ":same_candidate_binary_declared", env.get("candidate_off_on_same_binary") is True)
    audit.check(prefix + ":threads_and_cpu", env.get("threads") == 1 and env.get("pinned_cpu") == 0)
    audit.check(prefix + ":repetition_contract", env.get("warmups") == 1 and env.get("retained_trials") == 3)
    audit.check(prefix + ":ordinary_release_features", env.get("formal_losat_features") == "default release; no diagnostics or xstats features")
    audit.check(prefix + ":comparison_versions", env.get("ncbi_version") == "2.17.0" and env.get("diamond_version") == "2.2.9")
    audit.inputs_match(prefix, audit.json(directory / "inputs.json"), INPUTS)
    hashes = {}
    for line in audit.read(directory / "losat-executables.sha256").decode().splitlines():
        digest, path = line.split(maxsplit=1)
        hashes[path.lstrip("*")] = digest
    audit.check(prefix + ":preserved_baseline_binary", hashes.get("binaries/baseline/losat") == BASELINE_BINARY)
    candidate_hash = env["candidate_binary_sha256"]
    audit.check(prefix + ":preserved_candidate_binary", hashes.get("binaries/candidate/losat") == candidate_hash)
    binary_entries = {x["path"]: x["sha256"] for x in env["binaries"]}
    audit.check(prefix + ":binary_manifest", binary_entries.get("binaries/baseline/losat") == BASELINE_BINARY and binary_entries.get("binaries/candidate/losat") == candidate_hash)
    expected_keys = expected_formal_keys()
    keys = [(r["case"], r["engine"], r["phase"], r["trial"]) for r in raw]
    audit.check(prefix + ":raw_count", len(raw) == 73, observed=len(raw), expected=73)
    audit.check(prefix + ":exact_record_multiset", Counter(keys) == Counter(expected_keys))
    audit.check(prefix + ":declared_rotation_order", keys == expected_keys)
    counts = dict(Counter(r["phase"] for r in raw))
    audit.check(prefix + ":phase_counts", counts == {"oracle": 5, "warmup": 17, "measured": 51}, observed=counts)
    for key, expected in (("search_processes", 73), ("live_oracles", 5), ("warmups", 17), ("measured_processes", 51)):
        audit.check(prefix + ":summary_count:" + key, summary.get(key) == expected)
    candidate_paths = set()
    per_case_commands = {}
    for row in raw:
        case, engine, phase, trial = row["case"], row["engine"], row["phase"], row["trial"]
        name = f"{prefix}:{case}:{engine}:{phase}:{trial}"
        if case not in CASES or engine not in engines_for(case) + ["ncbi"]:
            audit.check(name + ":known_record", False)
            continue
        audit.check(name + ":success", row.get("returncode") == 0 and row.get("timeout") is False)
        audit.check(name + ":mode", row["mode"] == CASES[case][0])
        eligible = phase == "measured" and engine != "ncbi"
        audit.check(name + ":eligibility", row.get("formal_timing_eligible") == eligible)
        expected_env = {"LOSAT_X_DPADJTABLE": "0"} if engine == "candidate-off" else {"LOSAT_X_DPADJTABLE": "1"} if engine == "candidate-on" else {}
        audit.check(name + ":environment", row.get("experiment_environment") == expected_env)
        audit.check(name + ":finite_measurements", all(finite_number(row.get(field)) and row[field] >= 0 for field in SUMMARY_FIELDS) and row["wall_seconds"] > 0 and row["max_rss_kib"] > 0)
        command, wrapped = row["command"], row["wrapped_command"]
        audit.check(name + ":wrapped_command", wrapped[-len(command):] == command and wrapped[-len(command)-3:-len(command)] == ["taskset", "-c", "0"])
        if engine in LOSAT_ENGINES or engine == "ncbi":
            for flag, expected in (("-outfmt", "6"), ("-num_threads", "1"), ("-evalue", "10"), ("-max_target_seqs", "500"), ("-matrix", "BLOSUM62"), ("-word_size", "3")):
                audit.check(name + ":argv:" + flag, flag in command and command[command.index(flag) + 1] == expected)
            for flag in (["-query_gencode"] if row["mode"] in ("blastx", "tblastx") else []) + (["-db_gencode"] if row["mode"] in ("tblastn", "tblastx") else []):
                audit.check(name + ":argv:" + flag, flag in command and command[command.index(flag) + 1] == "1")
            arguments = command[1:] if engine == "ncbi" else command[2:]
            previous = per_case_commands.setdefault(case, arguments)
            audit.check(name + ":identical_search_arguments", arguments == previous)
        else:
            for flag, expected in (("--threads", "1"), ("--evalue", "10"), ("--max-target-seqs", "500"), ("--outfmt", "6")):
                audit.check(name + ":argv:" + flag, flag in command and command[command.index(flag) + 1] == expected)
            audit.check(name + ":diamond_mode", ("--sensitive" in command) == (engine == "diamond-sensitive"))
        if engine in ("candidate-off", "candidate-on"):
            candidate_paths.add(command[0])
            audit.check(name + ":candidate_binary_path", command[0].endswith("/binaries/candidate/losat"))
        if engine in LOSAT_ENGINES:
            audit.check(name + ":canonical_output", row["output_sha256"] == CASES[case][1])
            audit.check(name + ":stdout_empty", row["stdout_sha256"] == EMPTY_SHA256)
        stem = f"{case}-{engine}-{phase}-{trial}"
        stderr = audit.read(directory / (stem + ".stderr"))
        audit.check(name + ":stderr_hash", hashlib.sha256(stderr).hexdigest() == row["stderr_sha256"])
        if engine in LOSAT_ENGINES:
            audit.check(name + ":uninstrumented_stderr", b"[TIMING]" not in stderr and b"[X_STATS]" not in stderr)
        audit.timer(name, directory / (stem + ".time.tsv"), row)
    audit.check(prefix + ":one_candidate_path", len(candidate_paths) == 1, observed=sorted(candidate_paths))
    for case in CASES:
        sample = [r for r in raw if r["case"] == case and r["engine"] in LOSAT_ENGINES]
        audit.check(prefix + ":losat_stderr_consistency:" + case, len({r["stderr_sha256"] for r in sample}) == 1)
        audit.check(prefix + ":losat_output_size_consistency:" + case, len({(r["output_bytes"], r["output_lines"]) for r in sample}) == 1)
    for engine in ("diamond-default", "diamond-sensitive"):
        sample = [r for r in raw if r["engine"] == engine]
        audit.check(prefix + ":diamond_stable_output:" + engine, len(sample) == 4 and len({(r["output_sha256"], r["stdout_sha256"], r["output_bytes"], r["output_lines"]) for r in sample}) == 1)
    parity = audit.json(directory / "parity.json")
    audit.check(prefix + ":parity_cases", len(parity) == 5 and Counter(x["case"] for x in parity) == Counter(CASES.keys()))
    audit.check(prefix + ":summary_parity_copy", summary.get("parity") == parity)
    for item in parity:
        audit.check(prefix + ":live_mapped_parity:" + item["case"], item.get("status") == "pass" and item["output_sha256"] == CASES[item["case"]][1] and item.get("compared") == "exit code, mapped output file, mapped stdout, mapped stderr")
    provided = {(r["case"], r["engine"]): r for r in summary["rows"]}
    expected_pairs = {(case, engine) for case in CASES for engine in engines_for(case)}
    audit.check(prefix + ":summary_pairs", len(summary["rows"]) == 17 and set(provided) == expected_pairs)
    csv_rows = list(csv.DictReader(audit.read(directory / "summary.csv").decode().splitlines()))
    csv_map = {(r["case"], r["engine"]): r for r in csv_rows}
    audit.check(prefix + ":csv_pairs", len(csv_rows) == 17 and set(csv_map) == expected_pairs)
    recomputed = []
    for case in CASES:
        for engine in engines_for(case):
            sample = sorted((r for r in raw if r["case"] == case and r["engine"] == engine and r["phase"] == "measured"), key=lambda r: r["trial"])
            audit.check(f"formal:sample:{case}:{engine}", len(sample) == 3 and [r["trial"] for r in sample] == [0, 1, 2])
            if not sample:
                continue
            item = {"case": case, "engine": engine, "retained_trials": len(sample), "output_sha256": sample[0]["output_sha256"], "output_lines": sample[0]["output_lines"], "output_bytes": sample[0]["output_bytes"]}
            stated = provided.get((case, engine), {})
            csv_item = csv_map.get((case, engine), {})
            audit.check(f"formal:summary_trials:{case}:{engine}", stated.get("retained_trials") == 3)
            audit.check(f"formal:summary_output:{case}:{engine}", stated.get("output_sha256") == item["output_sha256"])
            audit.check(f"formal:csv_identity:{case}:{engine}", csv_item.get("retained_trials") == "3" and csv_item.get("output_sha256") == item["output_sha256"])
            for field in SUMMARY_FIELDS:
                values = [r[field] for r in sample]
                item[field + "_samples"] = values
                for metric, value in scalar_summary(values).items():
                    key = field + "_" + metric
                    item[key] = value
                    audit.check(f"formal:summary:{case}:{engine}:{key}", near(stated.get(key), value), observed=stated.get(key), expected=value)
                    audit.check(f"formal:csv:{case}:{engine}:{key}", key in csv_item and near(float(csv_item[key]), value))
            recomputed.append(item)
    table = {(r["case"], r["engine"]): r for r in recomputed}
    comparisons = []
    for case in CASES:
        b, off, on = (table[case, engine] for engine in LOSAT_ENGINES)
        comparisons.append({"case": case,
            "baseline_over_candidate_on_wall_median": b["wall_seconds_median"] / on["wall_seconds_median"],
            "candidate_off_over_on_wall_median": off["wall_seconds_median"] / on["wall_seconds_median"],
            "baseline_over_candidate_off_wall_median": b["wall_seconds_median"] / off["wall_seconds_median"],
            "off_on_wall_ranges_overlap": not (on["wall_seconds_max"] < off["wall_seconds_min"] or off["wall_seconds_max"] < on["wall_seconds_min"]),
            "candidate_on_minus_off_rss_median_kib": on["max_rss_kib_median"] - off["max_rss_kib_median"],
            "candidate_on_minus_baseline_rss_median_kib": on["max_rss_kib_median"] - b["max_rss_kib_median"],
            "note": "Ratios of three-sample medians; range overlap is descriptive, not a significance test."})
    diamond = []
    for engine in ("diamond-default", "diamond-sensitive"):
        d = table["ecoli-self-blastp", engine]
        b, on = (table["ecoli-self-blastp", e] for e in ("baseline", "candidate-on"))
        diamond.append({"engine": engine, "baseline_over_diamond_wall_median": b["wall_seconds_median"] / d["wall_seconds_median"], "candidate_on_over_diamond_wall_median": on["wall_seconds_median"] / d["wall_seconds_median"], "output_sha256": d["output_sha256"], "output_lines": d["output_lines"], "interpretation": "Algorithmic comparator; neither NCBI parity nor matched sensitivity is claimed."})
    return {"environment": env, "summary_sha256": sha256(directory / "summary.json"), "summary_recomputed": recomputed, "comparisons": comparisons, "diamond_comparisons": diamond, "raw_counts": counts, "candidate_binary_sha256": candidate_hash, "candidate_paths": sorted(candidate_paths), "raw": raw, "source_files": audit.json(directory / "source-files.json"), "timing_scope": env.get("timing_scope"), "rss_scope": env.get("rss_scope"), "ncbi_speed_summary": "Not produced: five oracle timings are excluded."}


def check_runtime_equivalence(audit, directory, mode, commands, formal):
    """A separate helper commit is allowed only with positive source evidence."""
    prefix = mode + ":runtime_equivalence"
    proof = audit.json(directory / "runtime-source-equivalence.json")
    hashes = audit.json(directory / "source-hash-equivalence.json")
    before = audit.json(directory / "source-before-format.json")
    reference, execution = audit.expected_candidate, audit.expected_auxiliary
    audit.check(prefix + ":reference_commit", proof.get("runtime_reference_commit") == reference and hashes.get("reference_source_commit") == reference)
    audit.check(prefix + ":execution_commit", proof.get("auxiliary_commit") == execution and hashes.get("execution_commit") == execution)
    expected_diff = ["git", "diff", "--exit-code", reference, "HEAD", "--", "LOSAT"]
    diff = commands["runtime-source-diff"]
    audit.check(prefix + ":git_diff_command", proof.get("git_diff_command") == expected_diff and diff["command"] == expected_diff)
    audit.check(prefix + ":git_diff_clean", proof.get("git_diff_returncode") == 0 and diff["returncode"] == 0 and diff["timeout"] is False and diff["stdout"]["sha256"] == EMPTY_SHA256)
    trees = commands["runtime-source-trees"]
    audit.check(prefix + ":git_tree_command", trees["command"] == ["git", "rev-parse", reference + ":LOSAT", "HEAD:LOSAT"])
    tree_values = audit.read(directory / "runtime-source-trees.stdout.txt").decode().splitlines()
    valid_trees = len(tree_values) == 2 and all(re.fullmatch(r"[0-9a-f]{40}", value) for value in tree_values)
    audit.check(prefix + ":full_committed_tree_equal", valid_trees and tree_values[0] == tree_values[1] and proof.get("reference_tree_oid") == tree_values[0] and proof.get("tested_tree_oid") == tree_values[1] and proof.get("source_tree_equal") is True)
    audit.check(prefix + ":checkout_clean", commands["initial-tracked-clean"]["returncode"] == 0 and commands["initial-tracked-clean"]["timeout"] is False)
    head = audit.read(directory / "candidate-head.stdout.txt").decode().strip()
    audit.check(prefix + ":checkout_head", head == execution)
    audit.summary_pass(prefix + ":selected_hash_proof", hashes)
    audit.check(prefix + ":reference_artifact_provenance", isinstance(hashes.get("reference_artifact_id"), int) and hashes["reference_artifact_id"] > 0 and re.fullmatch(r"[0-9a-f]{64}", hashes.get("reference_artifact_zip_sha256", "")) is not None)
    files = hashes["files"]
    audit.check(prefix + ":selected_source_set", len(files) == 15 and len({item["path"] for item in files}) == 15 and all(item["path"].startswith("LOSAT/") for item in files))
    before_by_relative = {}
    for item in files:
        path = item["path"]
        matching = [entry for entry in before if entry["path"] == path or entry["path"].endswith("/" + path)]
        audit.check(prefix + ":before_format_present:" + path, len(matching) == 1)
        valid_hash = re.fullmatch(r"[0-9a-f]{64}", item.get("actual_sha256", "")) is not None
        audit.check(prefix + ":selected_hash_match:" + path, valid_hash and item.get("match") is True and item.get("actual_sha256") == item.get("expected_sha256") and len(matching) == 1 and matching[0]["sha256"] == item["actual_sha256"])
        if len(matching) == 1:
            before_by_relative[path] = matching[0]["sha256"]
    shared = []
    if formal is None:
        audit.check(prefix + ":formal_sources_available", False)
    else:
        for item in formal["source_files"]:
            path = item["path"]
            if path.startswith("LOSAT/") and path in before_by_relative:
                equal = item["candidate_sha256"] == before_by_relative[path]
                audit.check(prefix + ":formal_hash_match:" + path, equal)
                shared.append({"path": path, "formal_sha256": item["candidate_sha256"], "auxiliary_before_format_sha256": before_by_relative[path], "match": equal})
        audit.check(prefix + ":critical_shared_sources", REQUIRED_SHARED_SOURCES.issubset({item["path"] for item in shared}), observed=sorted(item["path"] for item in shared), expected=sorted(REQUIRED_SHARED_SOURCES))
    return {"runtime_reference_commit": reference, "auxiliary_execution_commit": execution, "full_committed_tree_proof": proof, "selected_source_hash_proof": hashes, "shared_formal_sources": shared, "scope": "Committed LOSAT tree and selected file bytes before native rustfmt; any later formatter diff remains a separate recorded review."}


def check_auxiliary(audit, directory, mode, formal=None):
    prefix = mode
    audit.no_failure_files(prefix, directory)
    env = audit.json(directory / "environment.json")
    summary = audit.json(directory / "summary.json")
    audit.summary_pass(prefix, summary)
    audit.check(prefix + ":candidate_commit", env.get("candidate_commit") == audit.expected_auxiliary and summary.get("candidate_commit") == audit.expected_auxiliary)
    separate_commit = audit.expected_auxiliary != audit.expected_candidate
    recheck = separate_commit or env.get("runtime_source_commit") is not None
    audit.check(prefix + ":auxiliary_commit_authorized", not separate_commit or audit.auxiliary_explicit)
    if recheck:
        audit.check(prefix + ":execution_commit", env.get("execution_commit") == audit.expected_auxiliary and summary.get("execution_commit") == audit.expected_auxiliary)
        audit.check(prefix + ":runtime_reference", env.get("runtime_source_commit") == audit.expected_candidate and summary.get("runtime_source_commit") == audit.expected_candidate)
    audit.check(prefix + ":mode", env.get("mode") == mode and summary.get("mode") == mode)
    audit.check(prefix + ":baseline_commit", env.get("baseline_commit") == BASELINE)
    audit.check(prefix + ":excluded_from_performance", env.get("formal_performance_measurement") is False and summary.get("formal_performance_measurement") is False)
    commands = audit.jsonl(directory / "commands.jsonl")
    by_label = {r["label"]: r for r in commands}
    audit.check(prefix + ":unique_command_labels", len(by_label) == len(commands))
    audit.check(prefix + ":build_records_present", {"unit-build", "command-build"}.issubset(by_label))
    audit.check(prefix + ":command_count", summary.get("command_count") == len(commands))
    for row in commands:
        label = row["label"]
        if label != "rustfmt-check":
            audit.check(prefix + ":command_success:" + label, row["returncode"] == 0 and row["timeout"] is False)
        audit.check(prefix + ":diagnostic_command:" + label, row.get("formal_performance_measurement") is False)
        for stream in ("stdout", "stderr"):
            if stream + "_evidence" in row:
                info = row[stream + "_evidence"]
                data = audit.info_matches(prefix + ":retained_log:" + label + ":" + stream, directory / Path(info["path"]).name, info)
                if info.get("truncated") is False:
                    audit.check(prefix + ":full_log_identity:" + label + ":" + stream, hashlib.sha256(data).hexdigest() == row[stream]["sha256"] and len(data) == row[stream]["bytes"])
    unit = audit.json(directory / "unit-summary.json")
    audit.summary_pass(prefix + ":unit", unit)
    wrapper_filter = PROTEIN_WRAPPER if recheck else "wide_lanes_give_the_scalar_ports_results"
    expected_units = {(name, switch): count for switch in ("0", "1") for name, count in (("adjusted_tables_", 3), (wrapper_filter, 1))}
    actual_units = {(r["filter"], r["switch"]): r for r in unit["runs"]}
    audit.check(prefix + ":unit_cases", len(unit["runs"]) == 4 and set(actual_units) == set(expected_units) and summary.get("unit_invocations") == 4)
    unit_artifact = audit.json(directory / "unit-artifact.json")
    audit.check(prefix + ":same_unit_artifact", unit.get("artifact") == unit_artifact)
    for (name, switch), count in expected_units.items():
        short_name = "wide_lanes_give_the_scalar_ports_results" if name == PROTEIN_WRAPPER else name
        label = "unit-" + short_name + switch
        row = by_label[label]
        actual = actual_units.get((name, switch), {})
        stdout = audit.read(directory / (label + ".stdout.txt")).decode(errors="replace")
        results = re.findall(r"test result: ok\. (\d+) passed; (\d+) failed;", stdout)
        audit.check(prefix + ":actual_unit_result:" + label, len(results) == 1 and results[0] == (str(count), "0"))
        audit.check(prefix + ":unit_summary:" + label, actual.get("passed") == count and actual.get("returncode") == 0)
        audit.check(prefix + ":unit_switch:" + label, row["environment"].get("LOSAT_X_DPADJTABLE") == switch)
        audit.check(prefix + ":unit_binary:" + label, unit_artifact["path"] in row["command"])
        if recheck:
            exact = name == PROTEIN_WRAPPER
            expected_names = (PROTEIN_WRAPPER,) if exact else ADJUSTED_TABLE_TESTS
            passed_names = re.findall(r"^test ([^\r\n]+) \.\.\. ok[ \t]*$", stdout, re.MULTILINE)
            audit.check(prefix + ":unit_exact_selection:" + label, actual.get("label") == label and actual.get("exact") is exact and ("--exact" in row["command"]) is exact and name in row["command"])
            audit.check(prefix + ":unit_passed_names:" + label, Counter(passed_names) == Counter(expected_names) and actual.get("passed_names") == passed_names)
    command_artifact = audit.json(directory / "command-artifact.json")
    result = {"candidate_commit": env["candidate_commit"], "unit_invocations": unit["runs"], "unit_artifact": unit_artifact, "command_artifact": command_artifact, "formal_performance_measurement": False}
    if recheck:
        result["runtime_equivalence"] = check_runtime_equivalence(audit, directory, mode, by_label, formal)
    if mode == "native":
        repair = audit.json(directory / "format-repair.json")
        result["format_repair"] = repair
        if repair.get("repair_performed"):
            audit.warn("native:post_format_source", "Native semantic gate uses cargo-fmt-repaired source; exact source/citation/patch review is a separate owner check, not a performance sample.")
            audit.check("native:successful_format_recheck", "rustfmt-recheck" in by_label and by_label["rustfmt-recheck"]["returncode"] == 0)
        else:
            audit.check("native:clean_format_check", by_label["rustfmt-check"]["returncode"] == 0)
        audit.inputs_match(prefix, audit.json(directory / "inputs.json"), ["Ecoli_K12_MG1655.faa"])
        cache = audit.json(directory / "cache-reuse.json")
        audit.summary_pass(prefix + ":cache", cache)
        audit.check(prefix + ":cache_scope", cache.get("instrumented") is True and cache.get("formal_performance_measurement") is False and cache.get("live_ncbi_search_in_this_job") is False)
        audit.check(prefix + ":cache_runs", len(cache["runs"]) == 2 and {r["switch"] for r in cache["runs"]} == {"0", "1"})
        counters = {}
        for record in cache["runs"]:
            switch = record["switch"]
            label = "ecoli-diagnostic-" + switch
            command = by_label[label]
            stderr = audit.read(directory / (label + ".stderr.txt"))
            found = parse_cache_counters(stderr.decode())
            counters[switch] = found
            audit.check(prefix + ":cache_counter_identity:" + switch, found == record["counters"])
            audit.check(prefix + ":cache_stderr_identity:" + switch, hashlib.sha256(stderr).hexdigest() == record["stderr"]["sha256"])
            audit.check(prefix + ":cache_stderr_command_identity:" + switch, record["stderr"] == command["stderr"])
            audit.check(prefix + ":cache_expected_behavior:" + switch, all(v == 0 for v in found.values()) if switch == "0" else found["DP_ADJTABLE_HITS"] > 0 and found["DP_ADJTABLE_BUILDS"] > 0)
            audit.check(prefix + ":cache_canonical_output:" + switch, record["output"]["sha256"] == CASES["ecoli-self-blastp"][1] and command["stdout"] == record["output"])
            audit.check(prefix + ":cache_binary:" + switch, command_artifact["path"] in command["command"])
            audit.check(prefix + ":cache_switch:" + switch, command["environment"].get("LOSAT_X_DPADJTABLE") == switch and command["environment"].get("LOSAT_X_STATS") == "1")
        exact = audit.json(directory / "ecoli-off-on-output.json")
        audit.check(prefix + ":cache_exact_output", exact.get("equal") is True and exact.get("first_difference") is None and exact["left"]["sha256"] == exact["right"]["sha256"] == CASES["ecoli-self-blastp"][1] and exact["left"]["bytes"] == exact["right"]["bytes"])
        audit.check(prefix + ":cache_output_command_identity", exact["left"] == by_label["ecoli-diagnostic-0"]["stdout"] and exact["right"] == by_label["ecoli-diagnostic-1"]["stdout"])
        result["cache_counters_from_stderr"] = counters
        if counters.get("1", {}).get("DP_ADJTABLE_BUILDS", 0):
            result["on_hits_per_build"] = counters["1"]["DP_ADJTABLE_HITS"] / counters["1"]["DP_ADJTABLE_BUILDS"]
    else:
        audit.inputs_match(prefix, audit.json(directory / "inputs.json"), ["MjeNMV.faa", "MeenMJNV.faa"])
        parity = audit.json(directory / "wasm-parity.json")
        audit.summary_pass(prefix + ":parity", parity)
        audit.check(prefix + ":serial_scope", parity.get("mode") == "serial wasm32-wasip1" and parity.get("off_on_output_and_stderr_exact") is True and parity.get("formal_performance_measurement") is False)
        comparisons = []
        for label in ("wasm-0-ncbi-output", "wasm-0-ncbi-stderr", "wasm-1-ncbi-output", "wasm-1-ncbi-stderr", "wasm-off-on-output", "wasm-off-on-stderr"):
            record = audit.json(directory / (label + ".json"))
            audit.check(prefix + ":comparison:" + label, record.get("equal") is True and record.get("first_difference") is None and record["left"]["sha256"] == record["right"]["sha256"] and record["left"]["bytes"] == record["right"]["bytes"])
            if label.endswith("output"):
                audit.check(prefix + ":canonical:" + label, record["left"]["sha256"] == CASES["viral-blastp"][1])
            kind = "stdout" if label.endswith("output") else "stderr"
            if label.startswith("wasm-off-on"):
                left = by_label["viral-wasm-0"][kind]
                right = by_label["viral-wasm-1"][kind]
            else:
                switch = label.split("-")[1]
                left = by_label["viral-wasm-" + switch][kind]
                right = by_label["mapped-ncbi-output" if kind == "stdout" else "mapped-ncbi-stderr"]["stdout"]
            audit.check(prefix + ":comparison_command_identity:" + label, record["left"] == left and record["right"] == right)
            comparisons.append(record)
        for switch in ("0", "1"):
            row = by_label["viral-wasm-" + switch]
            audit.check(prefix + ":search_binary:" + switch, command_artifact["path"] in row["command"])
            audit.check(prefix + ":search_switch:" + switch, row["environment"].get("LOSAT_X_DPADJTABLE") == switch)
            audit.check(prefix + ":search_canonical:" + switch, row["stdout"]["sha256"] == CASES["viral-blastp"][1])
        audit.check(prefix + ":live_oracle_canonical", by_label["viral-ncbi"]["stdout"]["sha256"] == CASES["viral-blastp"][1])
        result["parity"] = parity
        result["comparisons"] = comparisons
    return result


def check_refined(audit, directory, formal):
    prefix = "refined"
    audit.no_failure_files(prefix, directory)
    provenance = audit.json(directory / "provenance.json")
    raw = audit.json(directory / "raw.json")
    summary = audit.json(directory / "summary.json")
    timing_saved = audit.json(directory / "timing.json")
    stderr = audit.info_matches(prefix + ":stderr", directory / "ecoli.stderr", raw["stderr"])
    stdout = audit.info_matches(prefix + ":stdout", directory / "ecoli.stdout", raw["stdout"])
    timings = parse_timing_lines(stderr.decode())
    audit.check(prefix + ":independent_timing_parse", timings == timing_saved)
    audit.check(prefix + ":timing_line_count", len(timings) == raw.get("timing_lines"))
    audit.summary_pass(prefix, summary)
    audit.check(prefix + ":raw_summary_identity", all(summary.get(k) == v for k, v in raw.items()))
    audit.check(prefix + ":candidate_commit", provenance.get("candidate_commit") == audit.expected_candidate)
    audit.check(prefix + ":excluded_from_formal", provenance.get("formal_performance_measurement") is False and raw.get("formal_timing_eligible") is False and summary.get("formal_performance_measurement") is False and provenance.get("runs") == 1)
    audit.check(prefix + ":success", raw.get("returncode") == 0 and raw.get("timeout") is False)
    audit.check(prefix + ":canonical_output", raw.get("output", {}).get("sha256") == CASES["ecoli-self-blastp"][1])
    audit.check(prefix + ":stdout_empty", hashlib.sha256(stdout).hexdigest() == EMPTY_SHA256)
    audit.check(prefix + ":query_identity", provenance["query"]["sha256"] == INPUTS["Ecoli_K12_MG1655.faa"])
    audit.check(prefix + ":off_timing_environment", provenance.get("environment_changes") == {"LOSAT_X_DPADJTABLE": "0", "LOSAT_TIMING": "1"})
    audit.timer(prefix, directory / "ecoli.time.tsv", raw)
    if formal is not None:
        audit.check(prefix + ":same_formal_candidate_binary", provenance["binary"]["sha256"] == formal["candidate_binary_sha256"])
        audit.check(prefix + ":formal_summary_identity", provenance["formal_summary"]["sha256"] == formal["summary_sha256"])
        source = provenance["source_formal_record"]
        choices = [r for r in formal["raw"] if r["case"] == "ecoli-self-blastp" and r["engine"] == "candidate-off" and r["phase"] == "measured"]
        audit.check(prefix + ":source_formal_record", source in choices)
        expected_command = list(source["command"])
        output_index = expected_command.index("-out") + 1
        expected_command[output_index] = provenance["command"][output_index]
        audit.check(prefix + ":only_output_path_changed", expected_command == provenance["command"])
        matching_source = [x for x in formal["source_files"] if x["path"] == "LOSAT/src/algorithm/blastp/blast_engine.rs"]
        audit.check(prefix + ":same_formal_source_hash", len(matching_source) == 1 and matching_source[0]["candidate_sha256"] == provenance["source"]["sha256"])
    else:
        audit.check(prefix + ":formal_crosscheck_available", False)
    by_name = {}
    for row in timings:
        by_name.setdefault(row["name"], []).append(row)
    blocks = by_name.get("blastp_prelim_block", [])
    intervals = block_coverage(blocks)
    audit.check(prefix + ":block_exact_coverage", True)
    audit.check(prefix + ":helper_interval_agreement", intervals == raw.get("prelim_block_query_intervals") and raw.get("prelim_block_exact_once_coverage") is True)
    audit.check(prefix + ":block_counts", raw.get("prelim_block_lines") == len(blocks) and raw.get("prelim_block_queries_sum") == 4321)
    required_block_fields = {"query_encoding_seg", "subject_encoding", "build_lookup", "scan_ungapped", "prelim_gapped", "prelim_merge_sort"}
    aggregate = {name: sum(b["seconds"].get(name, 0) for b in blocks) for name in required_block_fields}
    count_aggregate = {name: sum(int(b["assignments"][name]) for b in blocks) for name in ("scan_calls", "gapped_calls", "merge_calls")}
    audit.check(prefix + ":nonzero_scan_and_gapped_calls", count_aggregate["scan_calls"] > 0 and count_aggregate["gapped_calls"] > 0)
    audit.check(prefix + ":scan_count_agreement", count_aggregate["scan_calls"] == raw.get("prelim_block_scan_calls_sum"))
    for index, block in enumerate(blocks):
        values = block["seconds"]
        audit.check(prefix + f":block_fields:{index}", set(values) == required_block_fields and all(finite_number(v) and v >= 0 for v in values.values()))
        audit.check(prefix + f":block_nested_stage_bound:{index}", values["prelim_merge_sort"] + 0.0015001 >= values["scan_ungapped"] + values["prelim_gapped"])
    for key, value in aggregate.items():
        audit.check(prefix + ":block_aggregate_agreement:" + key, near(raw.get("prelim_block_seconds_sum", {}).get(key), value))
    names = ("common", "blastp_build_lookup", "blastp_scan_ungapped", "blastp_prelim_gapped", "blastp_prelim_merge_sort", "blastp_kappa_redo", "blastp_final_traceback_stats", "blastp_output_format")
    for name in names:
        audit.check(prefix + ":one_parent_timing:" + name, len(by_name.get(name, [])) == 1)
    parent = {name: by_name[name][0] for name in names}
    for name in ("blastp_scan_ungapped", "blastp_prelim_gapped"):
        audit.check(prefix + ":parent_delegates:" + name, int(parent[name]["assignments"]["calls"]) == 0)
    common = parent["common"]["seconds"]
    total = common["since_start"]
    lookup = common["build_lookup"]
    parent_lookup = parent["blastp_build_lookup"]["seconds"]["value"]
    lookup_tolerance = 0.0005 * (len(blocks) + 2) + 1e-7
    audit.check(prefix + ":lookup_parent_children_identity", abs(lookup - parent_lookup - aggregate["build_lookup"]) <= lookup_tolerance, observed=lookup, expected=parent_lookup + aggregate["build_lookup"])
    parent_sort = parent["blastp_prelim_merge_sort"]["seconds"]["value"]
    preliminary = aggregate["prelim_merge_sort"] + parent_sort
    scan, gapped = aggregate["scan_ungapped"], aggregate["prelim_gapped"]
    kappa = parent["blastp_kappa_redo"]["seconds"]["value"]
    final = parent["blastp_final_traceback_stats"]["seconds"]["value"]
    output = parent["blastp_output_format"]["seconds"]["value"]
    residual = total - lookup - preliminary - kappa - final - output
    tolerance = 0.0005 * (len(blocks) + 7) + 1e-7
    audit.check(prefix + ":exclusive_stage_residual", residual >= -tolerance, observed=residual, expected="nonnegative within rounded-timer tolerance")
    audit.check(prefix + ":search_union_bounds", 0 <= common["search"] <= total + 0.001 and common["search_sum"] + 0.001 >= common["search"])
    audit.check(prefix + ":outside_search_identity", abs(total - common["search"] - common["outside_search"]) <= 0.0015001)
    audit.check(prefix + ":external_wall_bounds", raw["wall_seconds_diagnostic_only"] + 0.001 >= total)
    stages = [("lookup_and_context_setup", lookup), ("database_preliminary_and_final_preliminary_sort", preliminary), ("kappa_redo", kappa), ("finalization", final), ("output", output), ("other", residual)]
    implications = {
        "assumption": "Other measured durations fixed; rounded, instrumented, one-run diagnostic, not a measured speed prediction.",
        "eliminate_scan_two_hit_ungapped_all": amdahl(total, scan),
        "eliminate_scan_and_all_lookup": amdahl(total, scan + lookup),
        "eliminate_entire_preliminary_and_lookup": amdahl(total, preliminary + lookup),
        "kappa_redo_2x": amdahl(total, kappa, 2),
        "eliminate_entire_kappa_redo": amdahl(total, kappa),
        "eliminate_everything_except_kappa_redo": total / kappa,
        "warning": "scan includes ungapped extension; kappa includes much more than CBS or adjusted-table construction. Neither component is the cache target's exclusive time.",
    }
    return {"candidate_commit": provenance["candidate_commit"], "candidate_binary_sha256": provenance["binary"]["sha256"], "formal_performance_measurement": False, "denominator_seconds": total, "external_wall_seconds_diagnostic_only": raw["wall_seconds_diagnostic_only"], "block_count": len(blocks), "query_intervals": intervals, "block_call_counts": count_aggregate, "block_seconds_sum": aggregate, "exclusive_stages": [{"name": name, "seconds": value, "percent": 100 * value / total} for name, value in stages], "nested_preliminary_breakdown": {"scan_two_hit_ungapped_seconds": scan, "preliminary_gapped_seconds": gapped, "other_preliminary_seconds": preliminary - scan - gapped, "note": "Children of the preliminary stage; never add them again to the exclusive stage total."}, "common_search_union_seconds": common["search"], "common_search_sum_seconds": common["search_sum"], "overlap_excess_seconds": common["search_sum"] - common["search"], "rounding_tolerance_seconds": tolerance, "conditional_amdahl": implications}


def run_section(audit, name, function):
    try:
        return function()
    except Exception as error:
        audit.check(name + ":section_completed", False, observed=type(error).__name__ + ": " + str(error))
        return None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("formal", "native", "wasm", "refined"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-candidate", default=CANDIDATE)
    parser.add_argument("--auxiliary-candidate", help="Explicit helper-only execution commit; requires full committed LOSAT tree/diff proof and pre-format source hashes matching the formal runtime source.")
    args = parser.parse_args(argv)
    audit = Audit(args.expected_candidate, args.auxiliary_candidate)
    formal = run_section(audit, "formal", lambda: check_formal(audit, args.formal))
    native = run_section(audit, "native", lambda: check_auxiliary(audit, args.native, "native", formal))
    wasm = run_section(audit, "wasm", lambda: check_auxiliary(audit, args.wasm, "wasm", formal))
    refined = run_section(audit, "refined", lambda: check_refined(audit, args.refined, formal))
    if formal is not None:
        # Raw inputs are already retained and hashed; do not duplicate all commands in analysis.
        formal.pop("raw", None)
        formal.pop("source_files", None)
    failures = [check for check in audit.checks if check["status"] == "fail"]
    output = {"schema_version": 2, "status": "pass" if not failures else "fail", "generated_at_utc": datetime.now(timezone.utc).isoformat(), "script_sha256": sha256(Path(__file__)), "expected_baseline_commit": BASELINE, "expected_candidate_commit": args.expected_candidate, "expected_auxiliary_commit": audit.expected_auxiliary, "auxiliary_commit_explicitly_selected": audit.auxiliary_explicit, "scope": "Independent retained-evidence audit; no search or compilation executed. Full-CLI performance is the formal timing-off section only.", "limitations": ["Full search outputs and executables are not bundled: output identity is audited through canonical hashes, raw hash consistency, and retained CI exact-comparison records.", "Native and WASI auxiliary gates may use different runners. Their elapsed times are never performance samples or cross-platform speed ratios.", "Source/citation/rustfmt-patch semantic review is separate. A native format repair is disclosed, not treated as proof of unchanged source bytes.", "Three samples provide medians and observed ranges, not a confidence interval or general performance guarantee.", "Refined timing is a separate instrumented run; its intervals are not combined with formal wall-time samples."], "checks_total": len(audit.checks), "checks_passed": len(audit.checks) - len(failures), "failures": failures, "warnings": audit.warnings, "formal": formal, "native": native, "wasm": wasm, "refined": refined, "input_files": audit.inputs, "checks": audit.checks}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"status": output["status"], "checks": len(audit.checks), "failed_checks": len(failures), "warnings": len(audit.warnings), "analysis": str(args.output.resolve())}, sort_keys=True))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
