#!/usr/bin/env python3
"""Comparison-only plumbing for the isolated scalar logarithm-slice dispatch trial.

Nothing here is imported by LOSAT. Official NCBI executables are test oracles.
NCBI tools are runner-local. Archival evidence is text only; compiled LOSAT
executables use separate short-lived same-run CI handoff artifacts.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import time

BASELINE_SHA = "c5df90e6ec0054fca22d2174942b76112d6b3ac6"
BRANCH = "refs/heads/experiment/ncbi-log-slice-20261129"
NCBI_URL = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast%2B/2.17.0/ncbi-blast-2.17.0%2B-x64-linux.tar.gz"
NCBI_DIRECTORY = "ncbi-blast-2.17.0+"
NCBI_HASHES = {
    "blastp": "5ce267c04e4988c265357bfbedc64e809545b6fcfae7ff6775266fabbee8ba0e",
    "blastx": "0dac09bed17043dfdf93ad71d50e6e177f273d5311897b9e653e45142bb3ef80",
    "tblastn": "fea14b77d4452a524a003196824f414812126bd3fb64d950feec8bacccf4976c",
    "tblastx": "583e5d60bbd444ac455d20e0956c5aa0aeef675da8daee8204d8f9376ddb8804",
    "makeblastdb": "c1ffdcf6f15d1d8d75377cc9f37afa42bc9fa06678903bad77c2641e60778fce",
}
ECOLI_URL = "https://raw.githubusercontent.com/cdanielmachado/carveme/5b25ce504de41060fb5dbaf4c87e13627c650632/carveme/data/benchmark/fasta/Ecoli_K12_MG1655.faa"
INPUT_HASHES = {
    "MjeNMV.faa": "28978f3829521be1ea03f5e5cf94d4a5401010f4186b7f6fb81d317ab5bc50fd",
    "MjeNMV.fasta": "46789440577a4a874e148dec44a2b65ca57655b8254c10c2537f3c44fee4ddd1",
    "MeenMJNV.faa": "4d686e0cdd0c4bd386507cb60838d34014205f9b1e8dae1cbc5f9528b56e9f54",
    "MeenMJNV.fasta": "0cea593f509539b0ca6cc7782fa1a1c79b24ba081f2e8cf2495f2bed17357f54",
    "Ecoli_K12_MG1655.faa": "295d1df9c925468db10e67919b20e36ac6217b539785b0284544bb83c6c8978f",
    "MG1655.fna": "6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7",
    "Sakai.fna": "d2144b241e49c16d5e09d3218f1d2f65bf424a4c813f2633874f983ac15d1999",
}
CANONICAL = {
    "viral-blastp": "a8ef0a3e396ba1991350efb0c6424753daf55fb96b14a8691ad0665f5f519f03",
    "viral-blastx": "dd16b5959b4fdf0d3e66606e3d1ca0cd79dea992e8f1ffc4536c00928c1f3446",
    "viral-tblastn": "e38d30c40ef214fad354d943a753b8174f170f4866f176d0df07e608c8424007",
    "viral-tblastx": "eb6237a6c27d7a4bc1a0c94a276a54675c916973404ba384a95d493b527437ea",
    "ecoli-self-blastp": "7cb1364c1527201b33d69af5c1638cea408a98ef5aebfd0ecff6df229b973fa0",
}
SWITCH = "LOSAT_X_LOG_SLICE"
COMMON_SWITCHES = {"LOSAT_X_PAIR_JOIN": "0", "LOSAT_X_PREPARED_COMPO": "0",
                   "LOSAT_X_NEWTONEXACT_LEVEL": "1", "LOSAT_X_NEWTON_WORKSPACE": "0"}
STATES = {
    "baseline": dict(COMMON_SWITCHES, LOSAT_X_LOG_SLICE="0"),
    "candidate-off": dict(COMMON_SWITCHES, LOSAT_X_LOG_SLICE="0"),
    "candidate-on": dict(COMMON_SWITCHES, LOSAT_X_LOG_SLICE="1"),
}
CANDIDATE_STATES = ("candidate-off", "candidate-on")
WORKSPACE_PAYLOAD_LIMIT = 128 * 1024
# glibc 2.39: manual/tunables.texi:505-518 and sysdeps/x86/cpu-tunables.c:88-100,170-186.
# Disable only these supported glibc dispatch capabilities, preserving FMA.
# This controls glibc IFUNC selection, not independent CPUID dispatch in other libraries.
GLIBC_TUNABLES_AVX2 = "glibc.cpu.hwcaps=-AVX512F,-AVX512CD,-AVX512BW,-AVX512DQ,-AVX512ER,-AVX512PF,-AVX512VL"
GLIBC_CONTROL_SOURCES = [
    "https://github.com/bminor/glibc/blob/glibc-2.39/manual/tunables.texi#L505-L518",
    "https://github.com/bminor/glibc/blob/glibc-2.39/sysdeps/x86/cpu-tunables.c#L88-L100",
    "https://github.com/bminor/glibc/blob/glibc-2.39/sysdeps/x86/cpu-tunables.c#L170-L186",
]
DIAGNOSTIC_ENV = {"LOSAT_TIMING": "1", "LOSAT_X_STATS": "1", "LOSAT_PREPARED_TIMING": "1"}
DIAGNOSTIC_PREFIXES = (b"[TIMING] ", b"[X_STATS] ", b"[PREPARED_COMPO] ")
TIME_FIELDS = ("user_seconds", "system_seconds", "max_rss_kib", "major_page_faults",
               "minor_page_faults", "filesystem_inputs", "filesystem_outputs",
               "voluntary_context_switches", "involuntary_context_switches")
MAX_RSS_KIB = 4 * 1024 * 1024


def sha(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def byte_sha(value):
    return hashlib.sha256(value).hexdigest()


def fasta_info(path, root):
    lengths = []
    for line in Path(path).read_bytes().splitlines():
        if line.startswith(b">"):
            lengths.append(0)
        elif line.strip():
            if not lengths:
                raise ValueError("FASTA sequence before header")
            lengths[-1] += len(b"".join(line.split()))
    return {**info(path, root), "records": len(lengths), "residues": sum(lengths),
            "longest_record": max(lengths, default=0)}


def info(path, root=None):
    path = Path(path)
    display = str(path.relative_to(root)) if root and path.is_relative_to(root) else str(path)
    return {"path": display, "bytes": path.stat().st_size, "sha256": sha(path)}


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def clean_environment(extra=None):
    # Preserve repository target flags (including WASI SIMD and native loop
    # alignment). Never inherit host-specific code-generation overrides.
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("LOSAT_", "RAYON_"))
           and k not in ("BL2SEQ_LEGACY", "RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS",
                         "RUSTDOCFLAGS", "CARGO_ENCODED_RUSTDOCFLAGS", "CARGO_BUILD_RUSTFLAGS", "GLIBC_TUNABLES")
           and not k.startswith("CARGO_PROFILE_")
           and not (k.startswith("CARGO_TARGET_") and k.endswith("_RUSTFLAGS"))}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               LC_ALL="C", LANG="C", TZ="UTC", NODE_NO_WARNINGS="1", CARGO_INCREMENTAL="0")
    env["GLIBC_TUNABLES"] = GLIBC_TUNABLES_AVX2
    env.update(COMMON_SWITCHES)
    env[SWITCH] = "0"
    if extra:
        env.update(extra)
    if any(env.get(k) != v for k, v in COMMON_SWITCHES.items()):
        raise ValueError("all processes require LEVEL1 and disabled workspace/pair/prepared experiments")
    if env.get("GLIBC_TUNABLES") != GLIBC_TUNABLES_AVX2:
        raise ValueError("glibc wide-vector capability mask must remain fixed")
    if env[SWITCH] not in ("0", "1"):
        raise ValueError("log-slice state must be explicit OFF or ON")
    if any(k in env for k in ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_RUSTFLAGS")):
        raise ValueError("unreviewed code-generation override")
    if any(k.startswith("CARGO_PROFILE_RELEASE_") for k in env):
        raise ValueError("ordinary release profile must remain repository-defined")
    return env


def difference(a, b):
    end = min(len(a), len(b))
    offset = next((i for i in range(end) if a[i] != b[i]), end)
    aa, bb = a.splitlines(), b.splitlines()
    line = next((i for i in range(min(len(aa), len(bb))) if aa[i] != bb[i]), min(len(aa), len(bb)))
    left = aa[line] if line < len(aa) else b""
    right = bb[line] if line < len(bb) else b""
    result = {"first_byte_0based": offset, "first_line_1based": line + 1,
              "expected_sha256": byte_sha(a), "actual_sha256": byte_sha(b),
              "expected_bytes": len(a), "actual_bytes": len(b),
              "expected_line": left[:2000].decode("utf-8", "replace"),
              "actual_line": right[:2000].decode("utf-8", "replace")}
    keys = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore".split()
    fields_a, fields_b = left.split(b"\t"), right.split(b"\t")
    if len(fields_a) == len(fields_b) == 12:
        result["fields"] = {k: {"expected": fields_a[i].decode("utf-8", "replace"),
                                "actual": fields_b[i].decode("utf-8", "replace")}
                            for i, k in enumerate(keys) if fields_a[i] != fields_b[i]}
    return result


def strip_diagnostics(stderr):
    return b"".join(line for line in stderr.splitlines(keepends=True)
                    if not line.startswith(DIAGNOSTIC_PREFIXES))


def parse_diagnostics(stderr):
    data = {name: [] for name in ("NEWTONLANES", "NEWTONWORKSPACE", "LOGSLICE", "PREPARED_COMPO")}
    data["TIMING"] = []
    for line in stderr.decode("utf-8", "strict").splitlines():
        if line.startswith(("[PAIR_BUILD] ", "[PAIR_JOIN] ", "[PAIR_PROFILE] ")):
            raise ValueError("pair-seed diagnostic unexpectedly active in log-slice-only run")
        if line.startswith(("[X_STATS] NEWTONLANES8 ", "[X_STATS] NEWTONLANES512 ")):
            raise ValueError("unexpected wide-lane path in x86 AVX2/F4 or WASI workspace run")
        if line.startswith("[TIMING] "):
            data["TIMING"].append(line)
            continue
        match = re.fullmatch(r"\[X_STATS\] (NEWTONLANES|NEWTONWORKSPACE|LOGSLICE) (.*)", line)
        if match:
            name, body = match.groups()
        elif line.startswith("[PREPARED_COMPO] "):
            name, body = "PREPARED_COMPO", line[len("[PREPARED_COMPO] "):]
        else:
            continue
        values = {}
        for field in body.split():
            key, value = field.split("=", 1)
            if key in values:
                raise ValueError("duplicate diagnostic field")
            if name == "LOGSLICE" and key == "mode":
                if value not in ("unused", "fused", "emulated"):
                    raise ValueError("unknown log-slice dispatch mode")
                values[key] = value
            else:
                if not value.isdigit():
                    raise ValueError("malformed numeric diagnostic field")
                values[key] = int(value)
        data[name].append(values)
    return data


def validate_diagnostics(data, target, state):
    if state not in CANDIDATE_STATES or target not in ("native", "wasm"):
        raise ValueError("unknown log-slice state/target")
    schemas = {
        "NEWTONLANES": {"prefetched", "hits", "misses", "unused", "batches", "lane_rounds", "busy_lane_rounds"},
        "NEWTONWORKSPACE": {"enabled", "pooled4_batches", "workspace_payload_cap_bytes"},
        "LOGSLICE": {"enabled", "slices", "values", "mode"},
    }
    for name, schema in schemas.items():
        rows = data[name]
        if len(rows) != 1 or any(set(row) != schema for row in rows):
            raise ValueError("missing, unexpected or duplicate Newton diagnostic schema: " + name)
    if len(data["PREPARED_COMPO"]) != 1:
        raise ValueError("missing process-wide prepared summary")
    base, workspace = data["NEWTONLANES"][0], data["NEWTONWORKSPACE"][0]
    if base["unused"] != max(0, base["prefetched"] - base["hits"]):
        raise ValueError("Newton unused count disagrees with prefetched/hits")
    if base["busy_lane_rounds"] > base["lane_rounds"]:
        raise ValueError("busy Newton lane-rounds exceed total lane-rounds")
    if workspace["enabled"] or workspace["pooled4_batches"]:
        raise ValueError("unrelated F4 workspace experiment unexpectedly active")
    if workspace["pooled4_batches"] > base["batches"]:
        raise ValueError("pooled F4 batches exceed total Newton batches")
    if not (0 < workspace["workspace_payload_cap_bytes"] <= WORKSPACE_PAYLOAD_LIMIT):
        raise ValueError("invalid bounded F4 workspace payload")
    prepared = data["PREPARED_COMPO"][0]
    required = {"enabled", "built", "hits", "misses", "declined", "dropped", "max_entries", "max_bytes"}
    phases = ("prefetch_prepare", "redo_prepare", "range", "adjust", "lookup", "prefix", "input",
              "newton", "matrix", "redo_dp", "trace_walk", "edit_copy", "handoff")
    if set(prepared) != required | {phase + suffix for phase in phases for suffix in ("_ns", "_calls")}:
        raise ValueError("unexpected prepared timing schema")
    if any(prepared[key] for key in required):
        raise ValueError("prepared CBS experiment unexpectedly active")
    log = data["LOGSLICE"][0]
    if log["enabled"] != int(state == "candidate-on"):
        raise ValueError("log-slice counter disagrees with explicit state")
    if not log["slices"] and (log["values"] or log["mode"] != "unused"):
        raise ValueError("log-slice mode/value count without an executed slice")
    if state == "candidate-off" and (log["slices"] or log["values"] or log["mode"] != "unused"):
        raise ValueError("OFF state entered logarithm-slice implementation")
    selected = "fused" if target == "native" else "emulated"
    if log["slices"] and log["mode"] != selected:
        raise ValueError("log-slice selected mode disagrees with native FMA/WASI target")
    return {"log_slice_reached": log["slices"] > 0 and log["values"] > 0,
            "log_slice_selected": bool(log["enabled"]), "selected_mode": log["mode"],
            "newton_level": 1, "workspace_payload_limit_bytes": WORKSPACE_PAYLOAD_LIMIT,
            "workspace_experiment_disabled": True,
            "prepared_experiment_disabled": True, "pair_experiment_disabled": True,
            "records": data,
            "timing_warning": "separate diagnostic process; nested phase timers are not added to whole-CLI samples"}


class Run:
    def __init__(self, repo, evidence, phase, seconds=3300):
        self.repo, self.evidence = Path(repo).resolve(), Path(evidence).resolve()
        self.phase = phase
        self.work = self.repo / ".log-slice-work" / phase
        self.evidence.mkdir(parents=True, exist_ok=True)
        self.work.mkdir(parents=True, exist_ok=True)
        self.deadline = time.monotonic() + seconds
        self.records, self.rows, self.databases, self.preparations = [], [], {}, []
        spec = importlib.util.spec_from_file_location("losat_wording", self.repo / "LOSAT/tests/losat_wording.py")
        self.wording = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.wording)

    def write(self, name, value):
        save(self.evidence / name, value)

    def append(self, name, value):
        with (self.evidence / name).open("a") as stream:
            stream.write(json.dumps(value, sort_keys=True) + "\n")

    def command(self, label, argv, *, env=None, cwd=None, timeout=180, required=True,
                preserve_stdout=True, resource_measure=False):
        argv = list(map(str, argv))
        environment = clean_environment(env)
        stdout_path, stderr_path = self.work / (label + ".stdout"), self.work / (label + ".stderr")
        time_path = self.work / (label + ".time.tsv")
        wrapped = (["/usr/bin/time", "-f", "%U\t%S\t%M\t%F\t%R\t%I\t%O\t%w\t%c", "-o", str(time_path)]
                   + argv if resource_measure else argv)
        remaining = min(timeout, self.deadline - time.monotonic())
        if remaining <= 0:
            raise RuntimeError("job helper deadline reached")
        print("LOG_SLICE_START " + label, flush=True)
        before = time.perf_counter()
        process = subprocess.Popen(wrapped, cwd=cwd or self.repo, env=environment,
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True)
        expired = False
        try:
            stdout, stderr = process.communicate(timeout=remaining)
        except subprocess.TimeoutExpired:
            expired = True
            os.killpg(process.pid, signal.SIGKILL)
            stdout, stderr = process.communicate()
        elapsed = time.perf_counter() - before
        code = process.returncode
        stdout_path.write_bytes(stdout)
        stderr_path.write_bytes(stderr)
        row = {"label": label, "command": argv, "wrapped_command": wrapped, "cwd": str(cwd or self.repo),
               "returncode": code, "timeout": expired, "wall_seconds": elapsed,
               "environment": {k: v for k, v in environment.items() if k.startswith(("LOSAT_", "CARGO_")) or k in ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "GLIBC_TUNABLES")},
               "stdout": info(stdout_path, self.repo), "stderr": info(stderr_path, self.repo)}
        if resource_measure and code == 0 and not expired:
            values = time_path.read_text().splitlines()[-1].split("\t")
            if len(values) != len(TIME_FIELDS):
                raise RuntimeError("unexpected GNU time record")
            row.update({k: float(v) if i < 2 else int(v) for i, (k, v) in enumerate(zip(TIME_FIELDS, values))})
            row["gnu_time_raw"] = time_path.read_text()
        self.records.append(row)
        self.append("commands.jsonl", row)
        # cargo's JSON diagnostics are on stdout. Preserve a failed command's
        # stdout even when successful output is intentionally omitted, and make
        # the rendered compiler errors visible without waiting for an artifact.
        failed = code != 0 or expired
        for kind, path, retain in (("stdout", stdout_path, preserve_stdout or failed), ("stderr", stderr_path, True)):
            if retain:
                raw = path.read_bytes()
                limit = 512 * 1024
                shown = raw if len(raw) <= limit else raw[:limit // 2] + b"\n[bounded log excerpt]\n" + raw[-limit // 2:]
                self.append("logs.jsonl", {"label": label, "stream": kind, "original": info(path, self.repo),
                                           "truncated": len(raw) > limit, "text": shown.decode("utf-8", "replace")})
        print("LOG_SLICE_COMMAND_JSON " + json.dumps(row, sort_keys=True), flush=True)
        if failed:
            compiler_errors = []
            for line in stdout.decode("utf-8", "replace").splitlines():
                try:
                    message = json.loads(line)
                except ValueError:
                    continue
                detail = message.get("message", {}) if isinstance(message, dict) else {}
                if isinstance(detail, dict) and detail.get("level") == "error":
                    compiler_errors.append(detail.get("rendered") or detail.get("message", ""))
            failure_excerpt = "\n".join(compiler_errors) or stderr.decode("utf-8", "replace")[-16000:]
            print("LOG_SLICE_FAILURE_DIAGNOSTICS " + json.dumps({"label": label, "text": failure_excerpt[:64000]}), flush=True)
        if required and (code != 0 or expired):
            raise RuntimeError("command failed: " + label)
        return row

    def bytes(self, row, kind="stdout"):
        return (self.repo / row[kind]["path"]).read_bytes()

    def identity(self):
        if os.environ.get("GITHUB_REPOSITORY") != "satoshikawato/LOSAT" or os.environ.get("GITHUB_REF") != BRANCH:
            raise RuntimeError("restricted to the explicitly reviewed experiment branch")
        if 0 not in os.sched_getaffinity(0):
            raise RuntimeError("required CPU 0 unavailable")
        head = self.command("head", ["git", "rev-parse", "HEAD"])
        if self.bytes(head).decode().strip() != os.environ.get("GITHUB_SHA"):
            raise RuntimeError("checkout does not match workflow commit")
        self.command("tracked-clean", ["git", "diff", "--exit-code"])
        self.command("index-clean", ["git", "diff", "--cached", "--exit-code"])
        self.command("base-present", ["git", "cat-file", "-e", BASELINE_SHA + "^{commit}"])
        self.command("base-ancestor", ["git", "merge-base", "--is-ancestor", BASELINE_SHA, "HEAD"])
        changed = self.command("source-paths", ["git", "diff", "--name-only", BASELINE_SHA, "HEAD", "--", "LOSAT"])
        names = set(self.bytes(changed).decode().splitlines()) | {
            "AGENTS.md", "LOSAT/Cargo.toml", "LOSAT/Cargo.lock", "LOSAT/.cargo/config.toml",
            "LOSAT/src/wording.rs", "LOSAT/tests/losat_wording.py", "rust-toolchain.toml",
            "LOSAT/tests/run_losat_wasi.js", "web/tools/wasi-test-runner.mjs",
            "LOSAT/tests/check_foreign_quotes.py", "LOSAT/tests/check_pure_rust_runtime_boundary.py",
            "LOSAT/tests/check_fp_contract.py",
        }
        names.update(str(p.relative_to(self.repo)) for p in Path(__file__).resolve().parent.glob("ci_log_slice*.*"))
        self.write("sources.json", [info(self.repo / n, self.repo) for n in sorted(names) if (self.repo / n).is_file()])
        runtime_tree = self.command("runtime-tree", ["git", "rev-parse", "HEAD:LOSAT"])
        meta = {"baseline_sha": BASELINE_SHA, "candidate_sha": os.environ["GITHUB_SHA"], "github_ref": BRANCH,
                "runtime_tree": self.bytes(runtime_tree).decode().strip(), "phase": self.phase,
                "platform": platform.platform(), "python": platform.python_version(),
                "allowed_cpus": sorted(os.sched_getaffinity(0)), "pinned_cpu": 0, "threads": 1,
                "scope": "isolated scalar logarithm-slice dispatch experiment with AVX2 ceiling; scoped four-mode cases, no full release certification",
                "formal_performance_measurement": self.phase == "log-slice-formal",
                "max_search_rss_kib": MAX_RSS_KIB,
                "glibc_tunables": GLIBC_TUNABLES_AVX2, "glibc_control_sources": GLIBC_CONTROL_SOURCES,
                "rss_scope": "GNU time child-process peak RSS; excludes global page cache; all engine index/build/scan/output resident allocations included",
                "timing_scope": "full CLI process including engine translation/index setup and output; external database construction retained separately",
                "memory_scope": "database/index disk bytes, per-process RSS, faults and global memory snapshot recorded separately; never summed as simultaneous peak"}
        self.write("environment.json", meta)
        for label, argv in (("rustc", ["rustc", "-vV"]), ("cargo", ["cargo", "-V"]),
                            ("cpu", ["lscpu"]), ("platform", ["uname", "-a"])):
            self.command(label, argv, timeout=60)
        self.memory_snapshot("memory-before.json")
        return meta

    def memory_snapshot(self, name):
        paths = [Path("/proc/meminfo"), Path("/sys/fs/cgroup/memory.max"), Path("/sys/fs/cgroup/memory.peak")]
        self.write(name, {str(p): p.read_text() for p in paths if p.is_file()})

    def install_tools(self):
        folder = self.work / "comparison-tools"
        folder.mkdir(exist_ok=True)
        archive = folder / "ncbi.tar.gz"
        self.command("download-ncbi", ["curl", "--fail", "--location", "--retry", "3", "--max-time", "180", "--output", archive, NCBI_URL], timeout=600)
        self.command("extract-ncbi", ["tar", "-xzf", archive, "-C", folder] + [NCBI_DIRECTORY + "/bin/" + p for p in NCBI_HASHES])
        self.oracle = folder / NCBI_DIRECTORY / "bin"
        for name, expected in NCBI_HASHES.items():
            if sha(self.oracle / name) != expected:
                raise RuntimeError("official binary digest mismatch: " + name)
            self.command("version-" + name, [self.oracle / name, "-version"], timeout=60)
        metadata = {"ncbi_url": NCBI_URL, "ncbi_archive": info(archive, self.repo),
                    "ncbi_binaries": [info(self.oracle / n, self.repo) for n in NCBI_HASHES],
                    "purpose": "comparison-only executables; not LOSAT runtime/build dependencies"}
        self.write("comparison-tools.json", metadata)

    def fixtures(self, include_optional=False, include_ecoli=True):
        fasta = self.repo / "LOSAT/tests/fasta"
        sources = [fasta / n for n in ("MjeNMV.faa", "MjeNMV.fasta", "MeenMJNV.faa", "MeenMJNV.fasta")]
        cases = [
            {"name": "viral-blastp", "mode": "blastp", "query": sources[0], "subject": sources[2], "kind": "prot"},
            {"name": "viral-blastx", "mode": "blastx", "query": sources[1], "subject": sources[2], "kind": "prot"},
            {"name": "viral-tblastn", "mode": "tblastn", "query": sources[0], "subject": sources[3], "kind": "nucl"},
            {"name": "viral-tblastx", "mode": "tblastx", "query": sources[1], "subject": sources[3], "kind": "nucl"},
        ]
        if include_ecoli:
            ecoli = self.work / "Ecoli_K12_MG1655.faa"
            self.command("download-ecoli", ["curl", "--fail", "--location", "--retry", "3", "--max-time", "180", "--output", ecoli, ECOLI_URL], timeout=600)
            sources.append(ecoli)
            cases.append({"name": "ecoli-self-blastp", "mode": "blastp", "query": ecoli, "subject": ecoli, "kind": "prot"})
        derived = []
        if include_optional:
            mg, sakai = fasta / "MG1655.fna", fasta / "Sakai.fna"
            sources += [mg, sakai]
            prefix = self.work / "MjeNMV.first16.faa"
            records = sources[0].read_bytes().split(b">")[1:]
            if len(records) < 16:
                raise RuntimeError("small-query extraction needs 16 original complete records")
            prefix.write_bytes(b"".join(b">" + part for part in records[:16]))
            fragment = self.work / "MjeNMV.first6000nt.fna"
            dna_lines = sources[1].read_bytes().splitlines()
            if sum(line.startswith(b">") for line in dna_lines) != 1:
                raise RuntimeError("genomic fragment input must be exactly one original sequence")
            sequence = b"".join(line.strip() for line in dna_lines if not line.startswith(b">"))[:6000]
            fragment.write_bytes(b">MjeNMV_first6000nt_real_genomic_segment\n" + b"\n".join(sequence[i:i+80] for i in range(0, len(sequence), 80)) + b"\n")
            derived = [
                {"file": info(prefix, self.repo), "source": info(sources[0], self.repo), "operation": "first 16 complete records, original FASTA bytes preserved"},
                {"file": info(fragment, self.repo), "source": info(sources[1], self.repo), "operation": "first 6000 bases of first genuine viral genome; one contiguous genomic fragment, not annotated CDS or independent biological sample"},
            ]
            cases += [
                {"name": "long-query-blastx", "mode": "blastx", "query": mg, "subject": sources[2], "kind": "prot", "optional": True},
                {"name": "small-query-long-subject-tblastn", "mode": "tblastn", "query": prefix, "subject": sakai, "kind": "nucl", "optional": True},
                {"name": "small-query-long-subject-tblastx", "mode": "tblastx", "query": fragment, "subject": sakai, "kind": "nucl", "optional": True},
            ]
        for path in sources:
            if sha(path) != INPUT_HASHES[path.name]:
                raise RuntimeError("fixture checksum mismatch: " + str(path))
        self.write("inputs.json", {"originals": [fasta_info(p, self.repo) for p in sources], "derived": derived,
                                   "ecoli_url": ECOLI_URL, "fixture_source_commit": BASELINE_SHA,
                                   "replication": "none; no duplicated subjects or manufactured proteome"})
        return cases

    def database(self, case):
        subject = case["subject"]
        key = str(subject)
        if key in self.databases:
            return self.databases[key]
        db = self.work / ("db-" + str(len(self.databases)))
        prep = self.command("prepare-" + db.name, ["taskset", "-c", "0", self.oracle / "makeblastdb", "-in", subject,
                            "-dbtype", case["kind"], "-parse_seqids", "-blastdb_version", "4", "-out", db], resource_measure=True)
        db_files = [info(p, self.repo) for p in sorted(self.work.glob(db.name + ".*")) if p.is_file()]
        record = {"subject": info(subject, self.repo), "kind": case["kind"], "command": prep,
                  "files": db_files, "total_database_bytes": sum(p["bytes"] for p in db_files)}
        self.preparations.append(record)
        self.write("database-preparation.json", self.preparations)
        self.databases[key] = (db, None, record)
        return self.databases[key]

    def search(self, case, engine, phase, trial=0, *, diagnostic=False, timeout=180, required=True, wasm=False):
        db, _, _ = self.database(case)
        output = self.work / "search.out"
        output.unlink(missing_ok=True)
        if engine not in STATES and engine != "ncbi":
            raise ValueError("unknown search engine/state")
        environment = dict(STATES.get(engine, COMMON_SWITCHES))
        if diagnostic:
            environment.update(DIAGNOSTIC_ENV)
        binary = self.oracle / case["mode"] if engine == "ncbi" else (self.baseline if engine == "baseline" else self.candidate)
        command = ([binary] if engine == "ncbi" else (["node", self.repo / "LOSAT/tests/run_losat_wasi.js", binary, case["mode"]] if wasm else [binary, case["mode"]]))
        command += ["-query", case["query"], "-db", db, "-outfmt", "6", "-num_threads", "1",
                    "-evalue", "10", "-max_target_seqs", "500", "-matrix", "BLOSUM62", "-word_size", "3", "-out", output]
        if case["mode"] in ("blastx", "tblastx"):
            command += ["-query_gencode", "1"]
        if case["mode"] in ("tblastn", "tblastx"):
            command += ["-db_gencode", "1"]
        label = "-".join((case["name"], engine, phase, str(trial)))
        row = self.command(label, ["taskset", "-c", "0"] + command, env=environment,
                           timeout=timeout, required=False, preserve_stdout=False, resource_measure=True)
        data = output.read_bytes() if output.exists() else b""
        result = (row["returncode"], data, self.bytes(row), self.bytes(row, "stderr"))
        row.update(case=case["name"], mode=case["mode"], engine=engine, phase=phase, trial=trial,
                   experiment_environment=environment, diagnostic=diagnostic,
                   formal_timing_eligible=self.phase == "log-slice-formal" and phase == "measured" and engine != "ncbi" and not diagnostic,
                   output_sha256=byte_sha(data), output_bytes=len(data), output_lines=data.count(b"\n"))
        self.rows.append(row)
        self.append("raw.jsonl", row)
        print("LOG_SLICE_RAW_JSON " + json.dumps(row, sort_keys=True), flush=True)
        if required and (row["returncode"] or row["timeout"] or row.get("max_rss_kib", 0) > MAX_RSS_KIB):
            raise RuntimeError("search exit/timeout/memory gate failed: " + label)
        return row, result

    def mapped(self, result):
        return (result[0], self.wording.losat_output_bytes(result[1]), self.wording.losat_output_bytes(result[2]), self.wording.losat_bytes(result[3]))

    def compare(self, expected, actual, label, *, diagnostic=False):
        if diagnostic:
            actual = actual[:3] + (strip_diagnostics(actual[3]),)
        equal = expected == actual
        record = {"label": label, "equal": equal, "expected_exit": expected[0], "actual_exit": actual[0],
                  "diagnostic_stderr_removed": diagnostic}
        for i, name in enumerate(("output", "stdout", "stderr"), 1):
            record[name] = {"expected_sha256": byte_sha(expected[i]), "actual_sha256": byte_sha(actual[i]),
                            "expected_bytes": len(expected[i]), "actual_bytes": len(actual[i])}
            if expected[i] != actual[i]:
                record[name]["first_difference"] = difference(expected[i], actual[i])
        self.append("comparisons.jsonl", record)
        if not equal:
            self.write("first-divergence.json", record)
            raise RuntimeError("exact output/exit comparison failed: " + label)
        return record
