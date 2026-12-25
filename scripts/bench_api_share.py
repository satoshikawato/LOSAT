#!/usr/bin/env python3
"""End-to-end Linux BLASTP library benchmark for independent requests.

Run from LOSAT/ with python3 ../scripts/bench_api_share.py LOSAT PROBE.
One process per method, case and repetition. No DB build, query parsing or
verification serialization in the timing. Keep the outcomes in memory
through the RSS observation. The input fragments are warm queries 1..8 from
scripts/bench_db_skip.py at cbf5f98e, including their original record names.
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
N = 8
LENGTHS = (30, 100, 300, 900)
MODES = ("single", "batch", "coalesce", "shared", "concurrent")
FIELDS = ("wall_ns", "cpu_ns", "rss_kib", "logical_scans", "blocks_read",
          "oids_read", "bytes_read", "shared_reuses", "hsps", "fallback_count")
SUMMARY = (*FIELDS, "anon_kib", "ns_per_query")
# (copies of the DB, thread budget, residues per query, number of queries)
CASES = ([(1, 1, aa, 8) for aa in LENGTHS]
         + [(1, 1, aa, width) for aa in (30, 300) for width in (2, 4)]
         + [(1, 4, aa, 8) for aa in (30, 300)]
         + [(5, threads, aa, 8) for aa in (30, 300) for threads in (1, 4)])


def log(tag, value):
    print("SHARE_" + tag, json.dumps(value, separators=(",", ":")), flush=True)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load_inputs():
    groups, original = [], []
    for name in SOURCES:
        data = (ROOT / "LOSAT" / "tests" / "fasta" / (name + ".faa")).read_bytes()
        if not data.startswith(b">") or not data.endswith(b"\n"):
            raise ValueError(name)
        records = [b"".join(rec.splitlines()[1:]) for rec in data[1:].split(b"\n>")]
        if any(not s or s.strip(b"ACDEFGHIKLMNPQRSTVWY") for s in records):
            raise ValueError("unexpected protein input in " + name)
        groups.append(records)
        original.append(data)
        log("SOURCE", [name, len(records), sum(map(len, records)), sha(data)])
    return groups, b"".join(original)


def fragments(groups, length):
    # Round-robin by input file; disallow identical proteins or excessive
    # overlap of distinct 5-mers. Skip the old benchmark's cold query.
    pools, offset = [], 0
    for group in groups:
        pool = []
        for oid, seq in enumerate(group, offset):
            if len(seq) >= length:
                key = hashlib.sha256(f"LOSAT-v1/{length}/{oid}".encode()).digest()
                start = int.from_bytes(key[8:16], "big") % (len(seq) - length + 1)
                pool.append((key, oid, start, seq))
        offset += len(group)
        pools.append(sorted(pool))
    selected, fingerprints, used = [], [], set()
    for row in zip_longest(*pools):
        for item in row:
            if item is None:
                continue
            _, oid, start, protein = item
            q = protein[start:start + length]
            if protein in used or len(set(q)) < 7:
                continue
            kmers = {q[i:i + 5] for i in range(len(q) - 4)}
            if any(4 * len(f & kmers) > min(len(f), len(kmers)) for f in fingerprints):
                continue
            used.add(protein)
            fingerprints.append(kmers)
            selected.append((oid, start, q))
            if len(selected) == N + 1:
                return selected[1:]
    raise ValueError("not enough distinct records")


def query_file(folder, label, sequences):
    path = folder / (label + ".faa")
    data = b"".join(b">q%d\n%s\n" % (i, seq) for i, seq in enumerate(sequences, 1))
    path.write_bytes(data)
    log("INPUT", [label, list(map(len, sequences)), sha(data)])
    return path


def make_database(folder, env, losat, groups, original, copies):
    # The larger DB intentionally contains exact ties across separate OIDs.
    # It tests crossing the 1 MiB block boundary, not independent diversity.
    proteins = [seq for group in groups for seq in group]
    db = folder / f"db{copies}"
    source = db.with_suffix(".faa")
    with source.open("wb") as out:
        out.write(original)
        for k in range(1, copies):
            for i, seq in enumerate(proteins):
                out.write(b">repeat_%d_%d\n%s\n" % (k, i, seq))
    cmd = list(map(str, [losat, "makeblastdb", "-in", source, "-dbtype", "prot",
                         "-blastdb_version", "4", "-out", db]))
    start = time.perf_counter_ns()
    subprocess.run(cmd, cwd=folder, env=env, check=True)
    elapsed = time.perf_counter_ns() - start
    log("BUILD", {"command": cmd, "wall_ns": elapsed, "copies": copies,
                  "oids": copies * len(proteins), "aa": copies * sum(map(len, proteins)),
                  "psq_bytes": db.with_suffix(".psq").stat().st_size,
                  "sha256": sha(source.read_bytes())})
    return db


def stats(values):
    return [median(values), min(values), max(values)]


def sample(folder, env, command, cpus, stop):
    # The probe writes the marker at the RSS observation, before serializing
    # its debug snapshot. RssAnon is sampled, while VmHWM comes from the probe.
    peak, count = 0, 0

    def pin():
        os.sched_setaffinity(0, cpus)

    with subprocess.Popen(command, cwd=folder, env=env, preexec_fn=pin,
                          stdout=subprocess.PIPE, text=True) as child:
        path = Path(f"/proc/{child.pid}/status")
        while child.poll() is None and not stop.exists():
            try:
                entry = path.read_bytes().partition(b"\nRssAnon:")[2]
            except (ProcessLookupError, FileNotFoundError):
                break
            if entry and not stop.exists():
                peak = max(peak, int(entry.split(None, 1)[0]))
                count += 1
            time.sleep(0.0005)
        output, _ = child.communicate()
    fields = output.split()
    if child.returncode or len(fields) != len(FIELDS) + 1 or fields[0] != "SAMPLE":
        raise RuntimeError(f"status={child.returncode} stdout={output[:500]!r}")
    result = dict(zip(FIELDS, map(int, fields[1:])))
    if min(result.values()) < 0 or not result["wall_ns"] or not result["rss_kib"]:
        raise RuntimeError(f"invalid sample {result}")
    if not stop.exists() or not count:
        raise RuntimeError("missing memory marker or RssAnon samples")
    result.update(anon_kib=peak, anon_samples=count)
    return result


def compare(expected, data, name, key):
    if expected == data:
        return True
    offset = next((i for i, (a, b) in enumerate(zip(expected, data)) if a != b),
                  min(len(expected), len(data)))
    window = slice(max(offset - 32, 0), offset + 80)
    log("DIFF", [*key, name, offset, repr(expected[window]), repr(data[window])])
    return False


def measure(folder, env, probe, label, threads, width, db, queries, extra, timed):
    cpus = sorted(os.sched_getaffinity(0))[:threads]
    log("CASE", {"label": label, "threads": threads, "cpus": cpus, "width": width,
                 "db": db.name, "query_file": queries.name, "options": extra, "timed": timed})
    output, report, stop = (folder / ("output" + ext) for ext in ("", ".tsv", ".stop"))
    samples = {mode: [] for mode in MODES}
    reference = None
    failures = 0
    for rep in range(4 if timed else 1):
        # First run in each mode warms the file cache. Shift the lead method.
        shift = (2 * rep) % len(MODES)
        for mode in MODES[shift:] + MODES[:shift]:
            key = [label, mode, rep]
            cmd = [probe, mode, str(threads), db, queries, output, *extra]
            for path in (output, report, stop):
                path.unlink(missing_ok=True)
            try:
                row = sample(folder, env, cmd, cpus, stop)
                row["ns_per_query"] = row["wall_ns"] / width
                snapshot, tsv = output.read_bytes(), report.read_bytes()
                if not snapshot or (row["hsps"] and not tsv):
                    raise ValueError("empty verification data")
                if mode == "single" and reference is None:
                    reference = (snapshot, tsv)
                if reference is None:
                    raise ValueError("single-query reference unavailable")
                ok_debug = compare(reference[0], snapshot, "structured", key)
                ok_tsv = compare(reference[1], tsv, "outfmt6", key)
                log("SAMPLE", [*key, *(row[k] for k in FIELDS), row["anon_kib"],
                               row["anon_samples"], len(snapshot), sha(snapshot),
                               len(tsv), sha(tsv), ok_debug, ok_tsv])
                failures += int(not (ok_debug and ok_tsv))
                if rep:
                    samples[mode].append(row)
            except (OSError, ValueError, RuntimeError) as exc:
                log("ERROR", [*key, str(exc)])
                failures += 1
    if timed:
        for mode, rows in samples.items():
            if len(rows) == 3:
                log("SUMMARY", [label, mode, *(stats([r[k] for r in rows]) for k in SUMMARY)])
    return failures


def benchmark(folder, losat, probe):
    env = {k: os.environ[k] for k in ("PATH", "LD_LIBRARY_PATH", "RUST_MIN_STACK")
           if k in os.environ}
    env.update(HOME=str(folder), TMPDIR=str(folder), LC_ALL="C", MALLOC_ARENA_MAX="2",
               NCBI_DONT_USE_NCBIRC="1", NCBI_DONT_USE_LOCAL_CONFIG="1")
    cpu = next((line.partition(":")[2].strip() for line in Path("/proc/cpuinfo")
                .read_text().splitlines() if line.startswith("model name")), platform.processor())
    version = subprocess.check_output([losat, "--version"], cwd=folder, env=env,
                                      text=True, stderr=subprocess.STDOUT).strip()
    log("ENV", {"platform": platform.platform(), "cpu": cpu, "allowed": sorted(os.sched_getaffinity(0)),
                "commit": os.getenv("GITHUB_SHA"), "version": version,
                "python": platform.python_version(), "MALLOC_ARENA_MAX": 2,
                "binary_sha256": [sha(p.read_bytes()) for p in (losat, probe)]})
    log("FORMAT", {"sample": ["case", "mode", "rep", *FIELDS, "anon_kib", "anon_samples",
                              "debug_bytes", "debug_sha256", "tsv_bytes", "tsv_sha256",
                              "debug_matches", "tsv_matches"],
                   "summary": ["case", "mode", *SUMMARY], "stat_order": ["median", "min", "max"],
                   "rep0": "discarded warmup or untimed check", "coordinates": "zero-based OID,start",
                   "memory": "VmHWM; RssAnon polling with 0.5 ms sleep until stop marker"})
    groups, original = load_inputs()
    dbs = {k: make_database(folder, env, losat, groups, original, k) for k in (1, 5)}
    seqs = {}
    for length in LENGTHS:
        records = fragments(groups, length)
        log("QUERIES", [length, [[oid, start] for oid, start, _ in records]])
        seqs[length] = [seq for _, _, seq in records]
    failures = 0
    for copies, threads, length, width in CASES:
        label = f"d{copies}_t{threads}_l{length}_w{width}"
        query = query_file(folder, label, seqs[length][:width])
        failures += measure(folder, env, probe, label, threads, width,
                            dbs[copies], query, [], True)
    # Extra comparisons cover low complexity, ambiguous residues, a reversed
    # fragment, duplicates with distinct names, and tied cutoffs.
    mixed = [seqs[30][0], seqs[30][1][::-1], seqs[100][1], seqs[30][0],
             seqs[100][2][:20] + b"A" * 40 + seqs[100][2][60:],
             seqs[30][2] + b"X" * 7 + seqs[30][3], *seqs[100][4:6]]
    for name, copies, inputs, options in (
        ("mixed", 1, mixed, []),
        ("seg", 1, mixed, ["-seg", "yes"]),
        ("tie", 5, seqs[30], ["-max_target_seqs", "7"]),
    ):
        query = query_file(folder, name, inputs)
        failures += measure(folder, env, probe, name, 1, len(inputs),
                            dbs[copies], query, options, False)
    log("END", {"timed_cases": len(CASES), "checks": 3, "modes": MODES,
                "processes": (4 * len(CASES) + 3) * len(MODES), "failures": failures})
    if failures:
        raise SystemExit(f"{failures} failed samples; see SHARE_DIFF and SHARE_ERROR")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: bench_api_share.py LOSAT PROBE")
    with tempfile.TemporaryDirectory(prefix="losat-share-") as tmp:
        benchmark(Path(tmp).resolve(), *(Path(p).resolve(strict=True) for p in sys.argv[1:]))
