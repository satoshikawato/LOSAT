#!/usr/bin/env python3
"""One independent Linux benchmark scenario, one process per execution.

Run from LOSAT/ with python3 ../scripts/queue_probe/measure.py LOSAT PROBE SCENARIO.
The primary timers and VmHWM come from the Rust driver. real_ns additionally
includes starting the process, all output serialization and termination.
"""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time

from datasets import prepare

CASES = {"short": (12, 1024, "short"), "mixed": (20, 256, "mixed"),
         "dense": (24, 256, "dense"), "large": (80, 128, "short")}
# Label, mode, query limit, residue limit, milliseconds, simulate sparse arrivals
ROUTES = [
    ("single", "single", 0, 0, 15, 0),
    ("batch", "batch", 0, 0, 15, 0),
    ("reuse", "reuse", 1, 0, 15, 0),
    ("q32", "queue", 32, 2400, 15, 0),
    ("q128", "queue", 128, 9600, 15, 0),
    ("q512", "queue", 512, 36000, 15, 0),
]
CHECK = [("check_single", "single", 0, 0, 5, 0),
         ("check_queue", "queue", 3, 200, 5, 1)]
FILES = ("tsv", "meta", "diag")


def log(kind, scenario, fields):
    data = {**fields, "kind": kind, "scenario": scenario}
    print("BQ " + json.dumps(data, separators=(",", ":")), flush=True)


def sha256(path):
    with path.open("rb") as source:
        digest = hashlib.sha256()
        while block := source.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def compare(reference, path):
    # Keep the single-query reference on disk. Never normalize rows or compare
    # hashes alone. Equal byte counts do not establish equal contents.
    if reference.stat().st_size != path.stat().st_size:
        return False
    with reference.open("rb") as a, path.open("rb") as b:
        while block := a.read(1 << 20):
            if block != b.read(len(block)):
                return False
        return b.read(1) == b""


def run(cmd, folder, cpus):
    def pin():
        os.sched_setaffinity(0, cpus)

    peak = samples = 0
    with tempfile.TemporaryFile(mode="w+t", dir=folder) as out:
        start = time.perf_counter_ns()
        with subprocess.Popen(cmd, cwd=folder, preexec_fn=pin, stdout=out) as child:
            status = Path(f"/proc/{child.pid}/status")
            while child.poll() is None:
                try:
                    after = status.read_bytes().partition(b"\nRssAnon:")[2]
                except (FileNotFoundError, ProcessLookupError):
                    break
                if after:
                    peak = max(peak, int(after.split(None, 1)[0]))
                    samples += 1
                time.sleep(0.001)
            code = child.wait()
        elapsed = time.perf_counter_ns() - start
        out.seek(0)
        lines = [line[7:] for line in out if line.startswith("RESULT ")]
    if code:
        raise subprocess.CalledProcessError(code, cmd)
    if len(lines) != 1 or not samples:
        raise RuntimeError(f"expected one result and RSS observations: {cmd}")
    return {**json.loads(lines[0]), "sampled_anon_kib": peak, "samples": samples,
            "real_ns": elapsed}


# NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
# The Rust probe supplies the same BLASTP options for each scheduling route.
# Only the grouping and lifetime of the database and pool differ.
def measure(scenario, probe, cpus, root, db, fasta, routes, kind, repeats):
    mismatches = trials = 0
    reference = root / (kind + "_ref")
    for rep in range(repeats + 1):
        offset = rep % len(routes)
        for label, mode, count, letters, wait, test in routes[offset:] + routes[:offset]:
            first = rep == 0 and label == routes[0][0]
            output = reference if first else root / (kind + "_out")
            cmd = list(map(str, [probe, mode, db, fasta, output, len(cpus),
                                 count, letters, wait, test]))
            row = run(cmd, root, cpus)
            row.update(label=label, mode=mode, rep=rep, threads=len(cpus),
                       max_queries=count, max_residues=letters, wait_ms=wait, test=test)
            for suffix in FILES:
                path = output.with_suffix("." + suffix)
                baseline = reference.with_suffix("." + suffix)
                row[suffix + "_bytes"] = path.stat().st_size
                row[suffix + "_sha256"] = sha256(path)
                row[suffix + "_matches"] = compare(baseline, path)
                if not first:
                    path.unlink()
            row["matches"] = all(row[key + "_matches"] for key in FILES)
            mismatches += int(not row["matches"])
            trials += 1
            log(kind, scenario, row)
    return trials, mismatches


def main():
    losat, probe = map(lambda p: Path(p).resolve(strict=True), sys.argv[1:3])
    scenario = sys.argv[3]
    cpus = sorted(os.sched_getaffinity(0))[:4]
    cpu = next((line.partition(":")[2].strip() for line in Path("/proc/cpuinfo")
                .read_text().splitlines() if line.startswith("model name")), "unknown")
    version = subprocess.run([str(losat), "--version"], capture_output=True, text=True)
    log("env", scenario, {
        "commit": os.getenv("GITHUB_SHA"), "run_id": os.getenv("GITHUB_RUN_ID"),
        "python": platform.python_version(), "cpu": cpu, "cpus": cpus,
        "platform": platform.platform(), "threads": len(cpus),
        "allocator_arenas": os.getenv("MALLOC_ARENA_MAX"),
        "losat_sha256": sha256(losat), "probe_sha256": sha256(probe),
        "version": (version.stdout or version.stderr).strip()[:128],
        "version_exit": version.returncode,
    })
    with tempfile.TemporaryDirectory(prefix="bounded-") as tmp:
        root = Path(tmp)
        db, query, data = prepare(losat, root, *CASES[scenario])
        log("input", scenario, data)
        checks = failures = 0
        if scenario == "mixed":
            smoke = root / "smoke.faa"
            smoke.write_bytes(b"".join(query.read_bytes().splitlines(keepends=True)[:12]))
            checks, failures = measure(scenario, probe, cpus, root, db, smoke, CHECK, "smoke", 0)
        routes = [r for r in ROUTES if scenario == "mixed" or r[1] != "reuse"]
        trials, differences = measure(scenario, probe, cpus, root, db, query, routes, "trial", 3)
        log("end", scenario, {"trials": trials, "smoke": checks, "mismatches": differences,
                              "smoke_mismatches": failures})


if __name__ == "__main__":
    main()
