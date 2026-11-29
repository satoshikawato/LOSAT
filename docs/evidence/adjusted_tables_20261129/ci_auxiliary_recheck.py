#!/usr/bin/env python3
"""Narrow native/WASI semantic gates and actual adjusted-table reuse counters.

Runs only on the explicitly selected experimental candidate checkout. NCBI tools
are installed after Rust builds and are comparison/setup executables only. This
helper produces no formal performance claim and exports no binary, DB, or full
search output. Everything uses the standard library and external tools in CI.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import sys
import time


BASELINE = "f58753e096b9f7e2d7021c7cec650f79d821eca6"
RUNTIME_SOURCE = "909486b78e1ea5f731072f63cac073dfdbece43c"
BRANCH = "refs/heads/experiment/ncbi-compatible-integrated-20261129"
NCBI_URL = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast%2B/2.17.0/ncbi-blast-2.17.0%2B-x64-linux.tar.gz"
NCBI_DIR = "ncbi-blast-2.17.0+"
NCBI_HASHES = {
    "makeblastdb": "c1ffdcf6f15d1d8d75377cc9f37afa42bc9fa06678903bad77c2641e60778fce",
    "blastp": "5ce267c04e4988c265357bfbedc64e809545b6fcfae7ff6775266fabbee8ba0e",
}
ECOLI_URL = "https://raw.githubusercontent.com/cdanielmachado/carveme/5b25ce504de41060fb5dbaf4c87e13627c650632/carveme/data/benchmark/fasta/Ecoli_K12_MG1655.faa"
INPUT_HASHES = {
    "Ecoli_K12_MG1655.faa": "295d1df9c925468db10e67919b20e36ac6217b539785b0284544bb83c6c8978f",
    "MjeNMV.faa": "28978f3829521be1ea03f5e5cf94d4a5401010f4186b7f6fb81d317ab5bc50fd",
    "MeenMJNV.faa": "4d686e0cdd0c4bd386507cb60838d34014205f9b1e8dae1cbc5f9528b56e9f54",
}
ECOLI_OUTPUT = "7cb1364c1527201b33d69af5c1638cea408a98ef5aebfd0ecff6df229b973fa0"
VIRAL_OUTPUT = "a8ef0a3e396ba1991350efb0c6424753daf55fb96b14a8691ad0665f5f519f03"
CANDIDATE_RUST = {
    "LOSAT/src/utils/xdrop_simd.rs",
    "LOSAT/src/utils/xdrop_adjtable_tests.rs",
    "LOSAT/src/utils/xstats.rs",
    "LOSAT/src/algorithm/blastp/gapalign.rs",
    "LOSAT/src/algorithm/blastp/blast_engine.rs",
}
SOURCE_PATHS = sorted(CANDIDATE_RUST | {
    "LOSAT/Cargo.toml", "LOSAT/Cargo.lock", "LOSAT/.cargo/config.toml",
    "rust-toolchain.toml", "AGENTS.md", "docs/agents/diagnostics.md",
    "LOSAT/src/wording.rs", "LOSAT/tests/losat_wording.py",
    "LOSAT/tests/run_losat_wasi.js", "LOSAT/tests/wasi_artifact.js",
    "LOSAT/tests/wasi_files.js", "web/tools/wasi-test-runner.mjs",
    "LOSAT/tests/check_foreign_quotes.py", "LOSAT/tests/check_pure_rust_runtime_boundary.py",
    "experiments/integrated_20261129/ci_auxiliary.py",
    "docs/evidence/adjusted_tables_20261129/ci_auxiliary_recheck.py",
})
CACHE_COUNTERS = ("DP_ADJTABLE_BUILDS", "DP_ADJTABLE_HITS", "DP_ADJTABLE_DECLINED")
PROTEIN_WRAPPER = "algorithm::blastp::gapalign::tests::wide_lanes_give_the_scalar_ports_results"
ADJUSTED_TABLE_TESTS = (
    "utils::xdrop_simd::adjtable_tests::adjusted_tables_cache_keys_every_score_and_stays_bounded",
    "utils::xdrop_simd::adjtable_tests::adjusted_tables_keep_dp_results_and_fallbacks",
    "utils::xdrop_simd::adjtable_tests::adjusted_tables_reach_lane_boundaries_and_preserve_lazy_fallback",
)


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def info(path: Path) -> dict:
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha(path)}


def first_difference(a: Path, b: Path) -> dict | None:
    offset = 0
    with a.open("rb") as left, b.open("rb") as right:
        while True:
            x, y = left.read(1024 * 1024), right.read(1024 * 1024)
            if x != y:
                at = next((i for i, (u, v) in enumerate(zip(x, y)) if u != v), min(len(x), len(y)))
                return {"offset": offset + at, "left": info(a), "right": info(b),
                        "left_context_hex": x[max(0, at - 32):at + 64].hex(),
                        "right_context_hex": y[max(0, at - 32):at + 64].hex()}
            if not x:
                return None
            offset += len(x)


class Gate:
    def __init__(self, mode: str, repo: Path, evidence: Path):
        self.mode, self.repo, self.evidence = mode, repo, evidence
        self.crate = repo / "LOSAT"
        self.work = repo / ".aux-work" / (mode + "-gate")
        self.evidence.mkdir(parents=True, exist_ok=True)
        self.work.mkdir(parents=True, exist_ok=True)
        self.deadline = time.monotonic() + 3300
        self.records: list[dict] = []
        self.env = dict(os.environ)
        for key in list(self.env):
            if key.startswith("LOSAT_"):
                del self.env[key]
        self.env.update(LC_ALL="C", LANG="C", TZ="UTC", NODE_NO_WARNINGS="1",
                        CARGO_INCREMENTAL="0", OMP_NUM_THREADS="1",
                        OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        self.test_env = dict(self.env, CARGO_PROFILE_TEST_OPT_LEVEL="3",
                             CARGO_PROFILE_TEST_DEBUG="line-tables-only")

    def save(self, name: str, obj) -> None:
        (self.evidence / name).write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")

    def run(self, label: str, command, *, cwd=None, env=None, timeout=1200,
            required=True, full_logs=False, keep_stdout=True) -> dict:
        command = list(map(str, command))
        stdout, stderr = self.work / (label + ".stdout"), self.work / (label + ".stderr")
        remaining = self.deadline - time.monotonic()
        if remaining <= 0:
            raise RuntimeError("auxiliary helper time budget exhausted")
        chosen_env = dict(self.env if env is None else env)
        start = time.monotonic()
        timed_out = False
        with stdout.open("wb") as out, stderr.open("wb") as err:
            process = subprocess.Popen(command, cwd=cwd or self.repo, env=chosen_env,
                                       stdout=out, stderr=err, start_new_session=True)
            try:
                code = process.wait(timeout=min(timeout, remaining))
            except subprocess.TimeoutExpired:
                timed_out = True
                os.killpg(process.pid, signal.SIGKILL)
                code = process.wait()
        record = {"label": label, "command": command, "cwd": str(cwd or self.repo),
                  "returncode": code, "timeout": timed_out,
                  "elapsed_seconds_diagnostic_only": time.monotonic() - start,
                  "formal_performance_measurement": False,
                  "environment": {k: v for k, v in sorted(chosen_env.items())
                                  if k.startswith(("LOSAT_", "CARGO_")) or k in
                                  ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "NODE_NO_WARNINGS", "LC_ALL", "LANG", "TZ")},
                  "stdout": info(stdout), "stderr": info(stderr)}
        # Build/test logs are bounded evidence. Search stdout never enters the artifact.
        for kind, path, preserve in (("stdout", stdout, keep_stdout), ("stderr", stderr, True)):
            if not preserve:
                continue
            raw = path.read_bytes()
            limit = 256 * 1024
            truncated = not full_logs and len(raw) > limit
            shown = raw if not truncated else raw[:limit // 2] + b"\n[bounded log excerpt]\n" + raw[-limit // 2:]
            target = self.evidence / (label + "." + kind + ".txt")
            target.write_bytes(shown)
            record[kind + "_evidence"] = {**info(target), "truncated": truncated}
        self.records.append(record)
        with (self.evidence / "commands.jsonl").open("a") as handle:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
        print("AUX_COMMAND_JSON " + json.dumps(record, sort_keys=True), flush=True)
        if required and (code or timed_out):
            raise RuntimeError("command failed: " + label)
        return record

    @staticmethod
    def output(record: dict, kind="stdout") -> Path:
        return Path(record[kind]["path"])

    def source_snapshot(self, name: str):
        self.save(name, [info(self.repo / path) for path in SOURCE_PATHS if (self.repo / path).exists()])

    def compare(self, label: str, left: Path, right: Path):
        difference = first_difference(left, right)
        record = {"label": label, "equal": difference is None,
                  "left": info(left), "right": info(right), "first_difference": difference}
        self.save(label + ".json", record)
        if difference is not None:
            raise RuntimeError("byte comparison failed: " + label)

    def prepare(self):
        self.save("environment.json", {
            "mode": self.mode, "candidate_commit": os.environ.get("GITHUB_SHA"),
            "execution_commit": os.environ.get("GITHUB_SHA"),
            "runtime_source_commit": RUNTIME_SOURCE,
            "baseline_commit": BASELINE, "github_ref": os.environ.get("GITHUB_REF"),
            "platform": platform.platform(), "python": platform.python_version(),
            "allowed_cpus": sorted(os.sched_getaffinity(0)),
            "formal_performance_measurement": False, "search_threads": 1,
            "scope": "narrow semantic tests and one real workload OFF/ON; no general certification",
            "unit_profile": {"release": False, "opt_level": 3, "debug": "line-tables-only"},
            "diagnostic_release_features": "diagnostics,xstats" if self.mode == "native" else None,
            "wasm_command_features": "no-default-features,no-web-abi-v1" if self.mode == "wasm" else None,
            "wasm_unit_features": "no-default-features" if self.mode == "wasm" else None,
            "wasm_rustflags_source": "LOSAT/.cargo/config.toml target.wasm32-wasip1 (+simd128)",
        })
        if os.environ.get("GITHUB_REPOSITORY") != "satoshikawato/LOSAT" or os.environ.get("GITHUB_REF") != BRANCH:
            raise RuntimeError("helper is restricted to the named experiment repository and branch")
        head = self.run("candidate-head", ["git", "rev-parse", "HEAD"])
        if self.output(head).read_text().strip() != os.environ.get("GITHUB_SHA"):
            raise RuntimeError("checked-out candidate is not the workflow commit")
        self.run("initial-tracked-clean", ["git", "diff", "--exit-code"])
        # A helper-only follow-up must retain the exact original crate tree. This
        # includes production Rust, build logic, dependencies, tests, and fixtures.
        runtime_diff = self.run("runtime-source-diff", [
            "git", "diff", "--exit-code", RUNTIME_SOURCE, "HEAD", "--", "LOSAT",
        ], required=False)
        runtime_trees = self.run("runtime-source-trees", [
            "git", "rev-parse", RUNTIME_SOURCE + ":LOSAT", "HEAD:LOSAT",
        ])
        tree_oids = self.output(runtime_trees).read_text().splitlines()
        if len(tree_oids) != 2 or any(re.fullmatch(r"[0-9a-f]{40}", oid) is None for oid in tree_oids):
            raise RuntimeError("expected exactly two valid runtime tree identifiers")
        source_tree_equal = tree_oids[0] == tree_oids[1]
        self.save("runtime-source-equivalence.json", {
            "runtime_reference_commit": RUNTIME_SOURCE,
            "auxiliary_commit": os.environ.get("GITHUB_SHA"),
            "git_diff_command": runtime_diff["command"],
            "git_diff_returncode": runtime_diff["returncode"],
            "reference_tree_oid": tree_oids[0], "tested_tree_oid": tree_oids[1],
            "source_tree_equal": source_tree_equal,
            "scope": "Full committed LOSAT tree, before the recorded native formatter repair.",
        })
        if runtime_diff["returncode"] != 0 or runtime_diff["timeout"] or not source_tree_equal:
            raise RuntimeError("auxiliary checkout differs from the fixed runtime source")
        self.source_snapshot("source-before-format.json")
        if self.mode == "native":
            self.run("source-quote-citation-gate", [sys.executable, "LOSAT/tests/check_foreign_quotes.py", "--root", "."], timeout=300)
            self.run("pure-rust-runtime-boundary", [sys.executable, "LOSAT/tests/check_pure_rust_runtime_boundary.py", "--root", "."], timeout=300)
            checked = self.run("rustfmt-check", ["cargo", "fmt", "--", "--check"],
                               cwd=self.crate, timeout=300, required=False, full_logs=True)
            if checked["returncode"] or checked["timeout"]:
                self.run("rustfmt-repair", ["cargo", "fmt"], cwd=self.crate, timeout=300, full_logs=True)
                self.run("rustfmt-recheck", ["cargo", "fmt", "--", "--check"],
                         cwd=self.crate, timeout=300, full_logs=True)
            dirty = self.run("post-format-diff", ["git", "diff", "--binary"], full_logs=True)
            (self.evidence / "rustfmt.patch").write_bytes(self.output(dirty).read_bytes())
            names = self.run("post-format-changed-files", ["git", "diff", "--name-only"])
            changed = self.output(names).read_text().splitlines()
            self.save("format-repair.json", {
                "initial_check_exit": checked["returncode"],
                "repair_performed": bool(checked["returncode"] or checked["timeout"]),
                "changed_files": changed, "candidate_rust_files": sorted(set(changed) & CANDIDATE_RUST),
                "unrelated_baseline_rust_files": [p for p in changed if p.endswith(".rs") and p not in CANDIDATE_RUST],
                "patch": info(self.evidence / "rustfmt.patch"),
                "changed_file_hashes": [info(self.repo / p) for p in changed if (self.repo / p).is_file()],
                "interpretation": "This job tests post-format source; the exact dirty patch is retained.",
            })
        self.source_snapshot("source-tested.json")
        for label, command in (("rustc", ["rustc", "-vV"]), ("cargo", ["cargo", "-V"]),
                               ("cpu", ["lscpu"]), ("platform", ["uname", "-a"])):
            self.run(label, command, timeout=60, full_logs=True)
        if self.mode == "wasm":
            self.run("node", ["node", "--version"], timeout=60)

    def units(self):
        target = self.repo / "targets" / ("aux-" + self.mode + "-unit")
        environment = dict(self.test_env, CARGO_TARGET_DIR=str(target))
        command = ["cargo", "test", "--locked", "--lib", "--no-run", "--message-format=json"]
        if self.mode == "wasm":
            command += ["--target", "wasm32-wasip1", "--no-default-features"]
        built = self.run("unit-build", command, cwd=self.crate, env=environment, timeout=1800, keep_stdout=False)
        executables = []
        for line in self.output(built).read_text().splitlines():
            try:
                item = json.loads(line)
            except ValueError:
                continue
            if item.get("reason") == "compiler-artifact" and item.get("profile", {}).get("test") and item.get("executable"):
                executables.append(Path(item["executable"]))
        executables = sorted(set(executables))
        if len(executables) != 1:
            raise RuntimeError("expected one library test artifact: " + repr(executables))
        binary = executables[0]
        self.save("unit-artifact.json", info(binary))
        prefix = [str(binary)] if self.mode == "native" else ["node", str(self.repo / "web/tools/wasi-test-runner.mjs"), str(binary)]
        results = []
        selections = (
            ("adjusted_tables_", "adjusted_tables_", False, ADJUSTED_TABLE_TESTS),
            ("wide_lanes_give_the_scalar_ports_results", PROTEIN_WRAPPER, True, (PROTEIN_WRAPPER,)),
        )
        for setting in ("0", "1"):
            for short_name, name, exact, expected_names in selections:
                label = "unit-" + short_name + setting
                arguments = [name] + (["--exact"] if exact else []) + ["--nocapture", "--test-threads=1"]
                result = self.run(label, prefix + arguments,
                                  cwd=self.crate, env=dict(environment, LOSAT_X_DPADJTABLE=setting), timeout=600)
                text = self.output(result).read_text(errors="replace")
                matches = re.findall(r"test result: ok\. (\d+) passed; 0 failed;", text)
                passed_names = re.findall(r"^test ([^\r\n]+) \.\.\. ok[ \t]*$", text, re.MULTILINE)
                if len(matches) != 1 or int(matches[0]) != len(expected_names) or sorted(passed_names) != sorted(expected_names):
                    raise RuntimeError("unit test selection/count mismatch: " + name)
                results.append({"filter": name, "label": label, "exact": exact,
                                "passed_names": passed_names, "switch": setting,
                                "passed": int(matches[0]), "returncode": result["returncode"]})
        self.save("unit-summary.json", {"status": "pass", "runs": results, "artifact": info(binary)})

    def build_command(self) -> Path:
        target = self.repo / "targets" / ("aux-native-diag" if self.mode == "native" else "aux-wasm-command")
        command = ["cargo", "build", "--release", "--locked", "--bin", "losat"]
        if self.mode == "native":
            command += ["--features", "diagnostics,xstats"]
            binary = target / "release/losat"
        else:
            command += ["--target", "wasm32-wasip1", "--no-default-features", "--features", "no-web-abi-v1"]
            binary = target / "wasm32-wasip1/release/losat.wasm"
        self.run("command-build", command, cwd=self.crate, env=dict(self.env, CARGO_TARGET_DIR=str(target)), timeout=1800)
        self.save("command-artifact.json", info(binary))
        return binary

    def oracle_tools(self) -> dict[str, Path]:
        folder = self.work / "comparison-tools"
        folder.mkdir(exist_ok=True)
        archive = folder / "ncbi.tar.gz"
        self.run("download-ncbi", ["curl", "--fail", "--location", "--retry", "3", "--max-time", "180", "--output", archive, NCBI_URL], timeout=600)
        programs = ["makeblastdb"] + (["blastp"] if self.mode == "wasm" else [])
        self.run("extract-ncbi", ["tar", "-xzf", archive, "-C", folder] + [NCBI_DIR + "/bin/" + p for p in programs], timeout=120)
        tools = {name: folder / NCBI_DIR / "bin" / name for name in programs}
        self.save("oracle-provenance.json", {"url": NCBI_URL, "archive": info(archive), "executables": [info(p) for p in tools.values()], "purpose": "comparison/setup only; installed after all Rust builds"})
        for name, path in tools.items():
            if sha(path) != NCBI_HASHES[name]:
                raise RuntimeError("official executable checksum mismatch: " + name)
            self.run(name + "-version", [path, "-version"], timeout=60)
        return tools

    def database(self, subject: Path, makeblastdb: Path) -> Path:
        database = self.work / "subject-db"
        made = self.run("database-build", [makeblastdb, "-in", subject, "-dbtype", "prot", "-parse_seqids",
                                          "-blastdb_version", "4", "-out", database], timeout=180)
        self.save("database-provenance.json", {"command_record": made, "input": info(subject),
                                              "files": [info(p) for p in sorted(self.work.glob("subject-db.*")) if p.is_file()],
                                              "excluded_from_any_search_time": True})
        return database

    def search_args(self, query: Path, database: Path) -> list[str]:
        return ["-query", str(query), "-db", str(database), "-outfmt", "6", "-num_threads", "1",
                "-evalue", "10", "-max_target_seqs", "500", "-matrix", "BLOSUM62", "-word_size", "3"]

    def check_inputs(self, paths):
        self.save("inputs.json", [info(p) for p in paths])
        for path in paths:
            if sha(path) != INPUT_HASHES[path.name]:
                raise RuntimeError("fixture checksum mismatch: " + str(path))

    def native_search(self, binary: Path, tools):
        query = self.work / "Ecoli_K12_MG1655.faa"
        self.run("download-ecoli", ["curl", "--fail", "--location", "--retry", "3", "--max-time", "180", "--output", query, ECOLI_URL], timeout=600)
        self.check_inputs([query])
        database = self.database(query, tools["makeblastdb"])
        self.save("fixture-origin.json", {"url": ECOLI_URL, "input": info(query), "expected_output_sha256": ECOLI_OUTPUT,
                                           "prior_live_ncbi_run": "https://github.com/satoshikawato/LOSAT/actions/runs/46139332841"})
        cpu = min(os.sched_getaffinity(0))
        results = []
        for setting in ("0", "1"):
            command = ["taskset", "-c", str(cpu), binary, "blastp"] + self.search_args(query, database)
            result = self.run("ecoli-diagnostic-" + setting, command,
                              env=dict(self.env, LOSAT_X_DPADJTABLE=setting, LOSAT_X_STATS="1"),
                              timeout=600, keep_stdout=False, full_logs=True)
            counters = {}
            for line in self.output(result, "stderr").read_text().splitlines():
                found = re.fullmatch(r"\[X_STATS\] (DP_ADJTABLE_(?:BUILDS|HITS|DECLINED))=(\d+)", line)
                if found:
                    if found.group(1) in counters:
                        raise RuntimeError("duplicate cache counter")
                    counters[found.group(1)] = int(found.group(2))
            if set(counters) != set(CACHE_COUNTERS):
                raise RuntimeError("missing production-path cache counters")
            if setting == "0" and any(counters.values()):
                raise RuntimeError("OFF unexpectedly used the cache")
            if setting == "1" and (counters["DP_ADJTABLE_HITS"] <= 0 or counters["DP_ADJTABLE_BUILDS"] <= 0):
                raise RuntimeError("ON did not demonstrate production table reuse")
            output = self.output(result)
            if sha(output) != ECOLI_OUTPUT:
                self.save("output-hash-failure.json", {"switch": setting, "expected": ECOLI_OUTPUT, "actual": info(output)})
                raise RuntimeError("diagnostic Ecoli output differs from prior exact oracle")
            results.append({"switch": setting, "counters": counters, "output": info(output), "stderr": info(self.output(result, "stderr"))})
        self.compare("ecoli-off-on-output", Path(results[0]["output"]["path"]), Path(results[1]["output"]["path"]))
        self.save("cache-reuse.json", {"status": "pass", "case": "4321-protein Ecoli self BLASTP", "cpu": cpu,
                                      "runs": results, "instrumented": True, "formal_performance_measurement": False,
                                      "stderr_scope": "diagnostics retained; OFF/ON counter-bearing stderr intentionally differs",
                                      "live_ncbi_search_in_this_job": False})

    def wasm_search(self, binary: Path, tools):
        query = self.crate / "tests/fasta/MjeNMV.faa"
        subject = self.crate / "tests/fasta/MeenMJNV.faa"
        self.check_inputs([query, subject])
        database = self.database(subject, tools["makeblastdb"])
        args = self.search_args(query, database)
        cpu = min(os.sched_getaffinity(0))
        oracle = self.run("viral-ncbi", ["taskset", "-c", str(cpu), tools["blastp"]] + args,
                          timeout=300, keep_stdout=False, full_logs=True)
        if sha(self.output(oracle)) != VIRAL_OUTPUT:
            self.save("oracle-hash-failure.json", {"expected": VIRAL_OUTPUT, "actual": info(self.output(oracle))})
            raise RuntimeError("live viral oracle differs from prior canonical output")
        wording = self.crate / "tests/losat_wording.py"
        mapped_output = self.run("mapped-ncbi-output", [sys.executable, "-I", wording, "map-output", self.output(oracle)], keep_stdout=False)
        mapped_error = self.run("mapped-ncbi-stderr", [sys.executable, "-I", wording, "map-message", self.output(oracle, "stderr")], keep_stdout=False)
        outputs = []
        for setting in ("0", "1"):
            result = self.run("viral-wasm-" + setting,
                              ["taskset", "-c", str(cpu), "node", self.crate / "tests/run_losat_wasi.js", binary, "blastp"] + args,
                              env=dict(self.env, LOSAT_X_DPADJTABLE=setting, NODE_NO_WARNINGS="1"),
                              timeout=600, keep_stdout=False, full_logs=True)
            self.compare("wasm-" + setting + "-ncbi-output", self.output(result), self.output(mapped_output))
            self.compare("wasm-" + setting + "-ncbi-stderr", self.output(result, "stderr"), self.output(mapped_error))
            outputs.append(result)
        self.compare("wasm-off-on-output", self.output(outputs[0]), self.output(outputs[1]))
        self.compare("wasm-off-on-stderr", self.output(outputs[0], "stderr"), self.output(outputs[1], "stderr"))
        self.save("wasm-parity.json", {"status": "pass", "mode": "serial wasm32-wasip1", "cpu": cpu,
                                      "case": "full MjeNMV.faa to MeenMJNV.faa BLASTP", "composition": "default CBS, unchanged",
                                      "reference": "live official NCBI BLAST+ 2.17.0, existing wording mapping only",
                                      "off_on_output_and_stderr_exact": True, "formal_performance_measurement": False,
                                      "known_limit": "one real CBS workload plus narrow units; not all-mode certification"})

    def execute(self):
        self.prepare()
        self.units()
        binary = self.build_command()
        tools = self.oracle_tools()
        if self.mode == "native":
            self.native_search(binary, tools)
        else:
            self.wasm_search(binary, tools)
        self.source_snapshot("source-final.json")
        self.save("summary.json", {"status": "pass", "mode": self.mode, "candidate_commit": os.environ.get("GITHUB_SHA"),
                                   "execution_commit": os.environ.get("GITHUB_SHA"), "runtime_source_commit": RUNTIME_SOURCE,
                                   "command_count": len(self.records), "unit_invocations": 4,
                                   "formal_performance_measurement": False, "artifacts_exclude": ["binaries", "databases", "full search stdout"],
                                   "scope": "See cache-reuse.json or wasm-parity.json; this is not a broad compatibility certificate."})


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("native", "wasm"), required=True)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--evidence", type=Path, required=True)
    args = parser.parse_args()
    gate = Gate(args.mode, args.repo.resolve(), args.evidence.resolve())
    try:
        gate.execute()
    except Exception as error:
        gate.save("failure.json", {"status": "fail", "mode": args.mode, "error": repr(error),
                                   "execution_commit": os.environ.get("GITHUB_SHA"), "runtime_source_commit": RUNTIME_SOURCE,
                                   "completed_commands": len(gate.records), "last_command": gate.records[-1] if gate.records else None,
                                   "formal_performance_measurement": False})
        print("AUXILIARY_GATE_FAILED " + repr(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
