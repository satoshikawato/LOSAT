#!/usr/bin/env python3
"""Serial and query-parallel BLASTP. Check all Outcome bytes outside the timed run_collect calls.

Run python3 scripts/bench_mu.py LOSAT_BIN PLAIN_EXE EXPERIMENTAL_EXE.
Each process starts with an empty index. The sixteen warm calls use distinct
queries from the original FASTAs, even against the permuted database.
"""
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
import tempfile
import time

from bench_db_skip import FIELDS as BASE_FIELDS, WARM, fasta_sources, fragments, sha

FOUR = False
FIELDS = (*BASE_FIELDS[:11], "index_ns", "pairs_visited", "candidates")
MODES = ("plain", "direct", "mu", "compact")
WIDTHS = (30, 100, 300, 900)
SUMMARY = ("cold_ns", "warm_ns_per_query", "warm_cpu_ns_per_query", "total_ns",
           "index_ns", "index_bytes", "peak_RSS_kib")


def log(kind, value):
    print(("M4_" if FOUR else "MU_") + kind, json.dumps(value, separators=(",", ":")), flush=True)


def decoys(source, dest):
    # Stable random keys per original residue, with ties broken in input order.
    # Keep each OID, defline, length and amino acid multiset intact.
    with dest.open("wb") as out:
        for oid, record in enumerate(source.read_bytes()[1:].split(b"\n>")):
            header, *lines = record.splitlines()
            protein = b"".join(lines)
            keys = hashlib.shake_256(f"LOSAT-mu-v1/{oid}".encode()).digest(8 * len(protein))
            order = sorted(range(len(protein)), key=lambda i: keys[8*i:8*i+8])
            shuffled = bytes(protein[i] for i in order)
            if sorted(shuffled) != sorted(protein):
                raise RuntimeError(f"composition changed at {oid}")
            out.write(b">" + header + b"\n" + shuffled + b"\n")


# NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
# NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-606
def probe(folder, env, exe, mode, db, queries, oids, residues):
    output = folder / "out.bin"
    output.unlink(missing_ok=True)
    command = [exe, mode, "blastp", db, queries, output]
    result = subprocess.run(command, cwd=folder, env=env, check=True,
                            stdout=subprocess.PIPE, text=True)
    fields = result.stdout.split()
    if len(fields) != len(FIELDS) + 1 or fields[0] != "SAMPLE":
        raise RuntimeError(f"unexpected sample {result.stdout!r}")
    sample = dict(zip(FIELDS, map(int, fields[1:])))
    scans, positions = sample["direct_scans"], sample["direct_positions"]
    if min(sample.values()) < 0 or not sample["cold_ns"] or not sample["warm_sum_ns"]:
        raise RuntimeError(f"invalid timing {sample}")
    if sample["skipped_oids"] or sample["skipped_aa"]:
        raise RuntimeError(f"unexpected reader skips in {mode}")
    if mode == "plain":
        if scans or positions or sample["index_bytes"]:
            raise RuntimeError(f"ordinary search used an index {sample}")
    elif scans != oids * WARM or not sample["index_bytes"]:
        raise RuntimeError(f"incomplete index coverage in {mode} {sample}")
    elif mode == "direct":
        if not 0 < positions <= (residues - 2 * oids) * WARM:
            raise RuntimeError(f"direct positions out of bounds {sample}")
    elif not sample["pairs_visited"] or positions > sample["pairs_visited"]:
        raise RuntimeError(f"inconsistent hit counters in {mode} {sample}")
    data = output.read_bytes()
    if not data:
        raise RuntimeError("missing structured result")
    return sample, data


def compare(label, expected, actual):
    if expected != actual:
        at = next((i for i, (a, b) in enumerate(zip(expected, actual)) if a != b),
                  min(len(expected), len(actual)))
        raise RuntimeError(f"{label} first difference byte {at}, "
                           f"expected {sha(expected)} got {sha(actual)}")


def run_case(folder, env, binaries, db, oids, residues, name, width, queries, control=False):
    reference = None
    samples = {mode: [] for mode in MODES}
    for rep in range(1 if control else 4):
        # Round zero warms the file cache. Check its bytes and exclude its timings.
        for mode in MODES[rep:] + MODES[:rep]:
            sample, data = probe(folder, env, binaries[mode], mode, db, queries, oids, residues)
            log("CHECK" if control else "SAMPLE",
                [name, width, mode, rep, *sample.values(), len(data), sha(data)])
            if reference is None:
                reference, hsps = data, sample["hsps"]
                if (name == "no_hit" and hsps) or (name == "real" and not hsps):
                    raise RuntimeError(f"unexpected HSP count in {name} {width}: {hsps}")
            label = f"{name} {width} {mode} repetition {rep}"
            compare(label, reference, data)
            if hsps != sample["hsps"]:
                raise RuntimeError(f"HSP count changed in {label}")
            if rep:
                sample["warm_ns_per_query"] = sample["warm_sum_ns"] / WARM
                sample["warm_cpu_ns_per_query"] = sample["warm_cpu_sum_ns"] / WARM
                sample["total_ns"] = sample["cold_ns"] + sample["warm_sum_ns"]
                samples[mode].append(sample)
    if not control:
        for mode, rows in samples.items():
            if len(rows) != 3:
                raise RuntimeError("expected three retained samples")
            stats = [sorted(row[field] for row in rows) for field in SUMMARY]
            log("SUMMARY", [name, width, mode, *[[median(v), v[0], v[-1]] for v in stats]])


    return reference

def benchmark(folder, losat, plain, experimental):
    global FOUR
    env = {k: os.environ[k] for k in ("PATH", "LD_LIBRARY_PATH", "RUST_MIN_STACK")
           if k in os.environ}
    env.update(HOME=str(folder), TMPDIR=str(folder), LC_ALL="C", NCBI_DONT_USE_NCBIRC="1",
               NCBI_DONT_USE_LOCAL_CONFIG="1")
    binaries = {mode: plain if mode == "plain" else experimental for mode in MODES}
    cpu = next((line.partition(":")[2].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")), platform.processor())
    version = subprocess.check_output([losat, "--version"], cwd=folder, env=env,
                                      text=True, stderr=subprocess.STDOUT).strip()
    log("ENV", {"os": platform.platform(), "cpu": cpu, "cpus": os.cpu_count(), "threads": 1,
                "commit": os.getenv("GITHUB_SHA"), "python": platform.python_version(),
                "version": version, "sha256_losat_plain_experimental":
                [sha(exe.read_bytes()) for exe in (losat, plain, experimental)]})
    log("FORMAT", {"sample": ["workload", "aa", "mode", "rep", *FIELDS, "output_bytes", "sha256"],
                   "rep0": "discarded warmup", "summary": ["workload", "aa", "mode", *SUMMARY],
                   "stat_order": ["median", "min", "max"], "query_coordinates": "zero-based OID,start"})
    original, shuffled = folder / "real.faa", folder / "decoy.faa"
    groups, sources = fasta_sources(original)
    proteins = [seq for group in groups for seq in group]
    oids, residues = len(proteins), sum(map(len, proteins))
    if not all(3 <= len(seq) <= 65535 for seq in proteins):
        raise RuntimeError("controls require every subject to be eligible")
    log("SOURCES", sources)
    decoys(original, shuffled)
    panels = {}
    for width in WIDTHS:
        records = fragments(groups, width)
        path = folder / f"q{width}.faa"
        path.write_bytes(b"".join(b">q%d\n%s\n" % (i, seq)
                                  for i, (_, _, seq) in enumerate(records)))
        panels[width] = path
        log("QUERIES", [width, sha(path.read_bytes()), [[o, p] for o, p, _ in records]])
    parts = [seq for _, _, seq in fragments(groups, 100)]
    alphabet = b"ACDEFGHIKLMNPQRSTVWY"
    controls = {
        "shuffled": [bytes(seq[37 * i % 100] for i in range(100)) for seq in parts],
        "repeated": [seq[:20] * 8 for seq in parts],
        "no_hit": [alphabet[i:i + 4] for i in range(1 + WARM)],
    }
    for name, subjects in (("real", original), ("decoy", shuffled)):
        db = folder / f"{name}-db"
        log("DB", {"workload": name, "sequences": oids, "residues": residues,
                   "fasta_sha256": sha(subjects.read_bytes()), "cold_queries": 1, "warm_queries": WARM})
        cmd = [str(losat), "makeblastdb", "-in", str(subjects), "-dbtype", "prot",
               "-blastdb_version", "4", "-out", str(db)]
        start = time.perf_counter_ns()
        subprocess.run(cmd, cwd=folder, env=env, check=True)
        log("BUILD", {"workload": name, "command": cmd, "wall_ns": time.perf_counter_ns() - start})
        for width, queries in panels.items():
            expected = run_case(folder, env, binaries, db, oids, residues, name, width, queries)
            FOUR = True
            multi = dict(env, MU_BENCH_FOUR="1")
            result = run_case(folder, multi, binaries, db, oids, residues, name, width, queries)
            compare(f"serial vs four workers {name} {width}", expected, result)
            FOUR = False
        if name == "real":
            for label, seqs in controls.items():
                path = folder / f"{label}.faa"
                path.write_bytes(b"".join(b">c%d\n%s\n" % pair for pair in enumerate(seqs)))
                log("CONTROL", [label, sha(path.read_bytes())])
                run_case(folder, env, binaries, db, oids, residues, label, len(seqs[0]), path, True)
    log("PASS", {"cases": 2 * len(WIDTHS), "worker_counts": [1, 4], "processes": 16 * len(WIDTHS) * len(MODES),
                 "additional_control_processes": len(controls) * len(MODES),
                 "byte_references": 2 * len(WIDTHS) + len(controls), "queries_per_process": 1 + WARM})


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: bench_mu.py LOSAT_BIN PLAIN_EXE EXPERIMENTAL_EXE")
    with tempfile.TemporaryDirectory(prefix="losat-mu-") as folder:
        benchmark(Path(folder).resolve(), *(Path(p).resolve(strict=True) for p in sys.argv[1:]))
