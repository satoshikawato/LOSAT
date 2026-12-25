#!/usr/bin/env python3
"""Compare serial BLASTP readers on the repository's five complete protein FASTAs.

Run python3 scripts/bench_db_skip.py LOSAT_BIN PLAIN_EXE EXPERIMENTAL_EXE.
One process measures one cold query and 16 subsequent individual queries. Cold
refers to the word index, not the OS page cache. No timing starts at DB creation.
All SAMPLE rows, including the warmup, are compared to the first plain output.
Separate CHECK runs exercise shuffled, repetitive and short negative controls.
"""
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ("NZ_CP006932", "AP027078", "AP027131", "AP027132", "AP027133")
WARM = 16
MODES = ("plain", "pairs", "direct")
CASES = [("blastp", n, MODES) for n in (30, 100, 300, 900)]
FIELDS = ("cold_ns", "warm_sum_ns", "skipped_oids", "skipped_aa", "index_bytes",
          "cold_cpu_ns", "warm_cpu_sum_ns", "peak_RSS_kib", "hsps",
          "direct_scans", "direct_positions", "index_ns", "pairs_visited", "candidates")
SUMMARY = ("cold_ns", "warm_ns_per_query", "cold_cpu_ns", "warm_cpu_ns_per_query",
           "skipped_oids", "skipped_aa", "index_bytes", "peak_RSS_kib",
           "direct_scans", "direct_positions")


def log(kind, value):
    print("DBSKIP_" + kind, json.dumps(value, separators=(",", ":")), flush=True)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fasta_sources(subject_file):
    groups, metadata = [], []
    with subject_file.open("wb") as merged:
        for name in SOURCES:
            path = ROOT / "LOSAT" / "tests" / "fasta" / (name + ".faa")
            data = path.read_bytes()
            if not data.startswith(b">") or not data.endswith(b"\n"):
                raise ValueError(path)
            merged.write(data)
            records = [b"".join(record.splitlines()[1:]) for record in data[1:].split(b"\n>")]
            if any(not seq or seq.strip(b"ACDEFGHIKLMNPQRSTVWY") for seq in records):
                raise ValueError(f"unexpected FASTA record in {path}")
            groups.append(records)
            metadata.append([name, len(records), sum(map(len, records)), sha(data)])
    return groups, metadata


def fragments(groups, width):
    # Stable ordering independent of Python's PRNG and hash seed. Try the sources
    # round-robin. Each source protein supplies at most one candidate per case.
    pools, first_oid = [], 0
    for group in groups:
        pool = []
        for oid, protein in enumerate(group, first_oid):
            if len(protein) < width:
                continue
            key = hashlib.sha256(f"LOSAT-v1/{width}/{oid}".encode()).digest()
            pos = int.from_bytes(key[8:16], "big") % (len(protein) - width + 1)
            pool.append((key, oid, pos, protein))
        pools.append(sorted(pool))
        first_oid += len(group)

    selected, fingerprints, seen = [], [], set()
    for row in zip_longest(*pools):
        for item in row:
            if item is None:
                continue
            _, oid, pos, protein = item
            seq = protein[pos:pos + width]
            if protein in seen or len(set(seq)) < 7:
                continue
            # Reject fragments sharing more than 25% of either distinct 5-mer set.
            fingerprint = {seq[i:i + 5] for i in range(width - 4)}
            if any(4 * len(old & fingerprint) > min(len(old), len(fingerprint))
                   for old in fingerprints):
                continue
            seen.add(protein)
            fingerprints.append(fingerprint)
            selected.append((oid, pos, seq))
            if len(selected) == WARM + 1:
                return selected
    raise RuntimeError(f"insufficient distinct {width}-residue fragments")


def summarize(task, width, mode, samples):
    if len(samples) != 3:
        raise RuntimeError("expected exactly three retained samples")
    def stats(column):
        values = [sample[column] for sample in samples]
        return [median(values), min(values), max(values)]
    log("SUMMARY", [task, width, mode, *map(stats, SUMMARY)])


def probe(folder, env, binaries, mode, task, db, queries, oids, residues):
    output = folder / "out.bin"
    output.unlink(missing_ok=True)
    command = [binaries[mode], mode, task, db, queries, output]
    result = subprocess.run(command, cwd=folder, env=env, check=True,
                            stdout=subprocess.PIPE, text=True)
    fields = result.stdout.split()
    if len(fields) != len(FIELDS) + 1 or fields[0] != "SAMPLE":
        raise RuntimeError(f"invalid sample {result.stdout!r}")
    values = list(map(int, fields[1:]))
    sample = dict(zip(FIELDS, values))
    if min(values) < 0 or not sample["warm_sum_ns"] or not sample["cold_ns"]:
        raise RuntimeError(f"invalid measurement {values}")
    if sample["skipped_oids"] > oids * WARM or sample["skipped_aa"] > residues * WARM:
        raise RuntimeError(f"skip count exceeds database size {values}")
    if mode == "plain" and (sample["skipped_oids"] or sample["skipped_aa"]):
        raise RuntimeError("control unexpectedly skipped subjects")
    scans, positions = sample["direct_scans"], sample["direct_positions"]
    if mode == "direct":
        if scans != oids * WARM or not (0 < positions <= (residues - 2 * oids) * WARM):
            raise RuntimeError(f"direct coverage mismatch {scans=} {positions=}")
    elif scans or positions:
        raise RuntimeError(f"unexpected direct scans in {mode}")
    data = output.read_bytes()
    if not data:
        raise RuntimeError("missing structured result")
    return sample, data


def check_controls(folder, env, binaries, db, groups, oids, residues):
    queries = folder / "controls.faa"
    parts = [seq for _, _, seq in fragments(groups, 100)]
    # A permutation of all 100 positions, eight copies of a natural motif,
    # and four residues (no two non-overlapping 3-mers).
    alphabet = b"ACDEFGHIKLMNPQRSTVWY"
    cases = {
        "shuffled": [bytes(seq[37 * i % 100] for i in range(100)) for seq in parts],
        "repeated": [seq[:20] * 8 for seq in parts],
        "no_hit": [alphabet[i:i + 4] for i in range(1 + WARM)],
    }
    for name, sequences in cases.items():
        queries.write_bytes(b"".join(b">c%d\n%s\n" % pair for pair in enumerate(sequences)))
        control, expected = probe(folder, env, binaries, "plain", "blastp", db, queries, oids, residues)
        direct, actual = probe(folder, env, binaries, "direct", "blastp", db, queries, oids, residues)
        if (actual != expected or direct["hsps"] != control["hsps"]
                or (name == "no_hit" and control["hsps"])):
            raise RuntimeError(f"control failed: {name} {sha(expected)} {sha(actual)}")
        log("CHECK", [name, sha(queries.read_bytes()), sha(actual), direct["hsps"],
                      direct["direct_scans"], direct["direct_positions"]])


def measure(folder, env, task, width, modes, db, groups, binaries, oids, residues):
    queries = folder / "query.faa"
    records = fragments(groups, width)
    queries.write_bytes(b"".join(b">q%d\n%s\n" % (i, seq)
                                 for i, (_, _, seq) in enumerate(records)))
    log("QUERIES", [task, width, sha(queries.read_bytes()), [[o, p] for o, p, _ in records]])
    samples = {mode: [] for mode in modes}
    reference, expected_hsps = None, None
    for rep in range(4):
        # Round zero warms the OS cache and establishes the byte reference.
        shift = rep % len(modes)
        for mode in modes[shift:] + modes[:shift]:
            sample, data = probe(folder, env, binaries, mode, task, db, queries, oids, residues)
            log("SAMPLE", [task, width, mode, rep, *sample.values(), len(data), sha(data)])
            if reference is None:
                reference, expected_hsps = data, sample["hsps"]
            elif data != reference or sample["hsps"] != expected_hsps:
                raise RuntimeError(f"result mismatch {task} {width} {mode} repetition {rep}, "
                                   f"expected {sha(reference)} hsps={expected_hsps}")
            if rep:
                sample["warm_ns_per_query"] = sample["warm_sum_ns"] / WARM
                sample["warm_cpu_ns_per_query"] = sample["warm_cpu_sum_ns"] / WARM
                samples[mode].append(sample)
    for mode, rows in samples.items():
        summarize(task, width, mode, rows)


def benchmark(folder, losat, plain, experimental):
    env = {k: os.environ[k] for k in ("PATH", "LD_LIBRARY_PATH", "RUST_MIN_STACK")
           if k in os.environ}
    env.update(HOME=str(folder), TMPDIR=str(folder), LC_ALL="C", NCBI_DONT_USE_NCBIRC="1",
               NCBI_DONT_USE_LOCAL_CONFIG="1")
    binaries = {"plain": plain, "pairs": experimental, "direct": experimental}
    cpu = platform.processor()
    info = Path("/proc/cpuinfo")
    if info.exists():
        cpu = next((x.partition(":")[2].strip() for x in info.read_text().splitlines()
                    if x.startswith("model name")), cpu)
    version = subprocess.check_output([losat, "--version"], cwd=folder, env=env,
                                      text=True, stderr=subprocess.STDOUT).strip()
    log("ENV", {"os": platform.platform(), "cpu": cpu, "cpus": os.cpu_count(), "threads": 1,
                "commit": os.getenv("GITHUB_SHA"), "python": platform.python_version(),
                "version": version, "sha256_losat_plain_experimental":
                [sha(exe.read_bytes()) for exe in (losat, plain, experimental)]})
    subjects, db = folder / "proteins.faa", folder / "db"
    groups, sources = fasta_sources(subjects)
    proteins = [protein for group in groups for protein in group]
    oids, residues = len(proteins), sum(map(len, proteins))
    if not all(3 <= len(seq) <= 65535 for seq in proteins):
        raise RuntimeError("controls require every subject to be eligible")
    log("SOURCES", sources)
    log("DB", {"sequences": oids, "unique": len(set(proteins)), "residues": residues,
               "fasta_sha256": sha(subjects.read_bytes()), "cold_queries": 1, "warm_queries": WARM,
               "warm_oid_denominator": oids * WARM, "warm_aa_denominator": residues * WARM})
    command = [str(losat), "makeblastdb", "-in", str(subjects), "-dbtype", "prot",
               "-blastdb_version", "4", "-out", str(db)]
    start = time.perf_counter_ns()
    subprocess.run(command, cwd=folder, env=env, check=True)
    elapsed = time.perf_counter_ns() - start
    log("BUILD", {"command": command, "wall_ns": elapsed})
    log("FORMAT", {"sample": ["task", "aa", "mode", "rep", *FIELDS, "output_bytes", "sha256"],
                   "rep0": "discarded warmup", "summary": ["task", "aa", "mode", *SUMMARY],
                   "stat_order": ["median", "min", "max"], "query_coordinates": "zero-based OID,start"})
    for task, width, modes in CASES:
        measure(folder, env, task, width, modes, db, groups, binaries, oids, residues)
    check_controls(folder, env, binaries, db, groups, oids, residues)
    log("PASS", {"cases": len(CASES), "processes": 4 * sum(len(m) for _, _, m in CASES),
                 "additional_control_processes": 6,
                 "byte_references": len(CASES), "queries_per_process": 1 + WARM})


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: bench_db_skip.py LOSAT_BIN PLAIN_EXE EXPERIMENTAL_EXE")
    with tempfile.TemporaryDirectory(prefix="losat-db-skip-") as directory:
        benchmark(Path(directory).resolve(), *(Path(p).resolve(strict=True) for p in sys.argv[1:]))
