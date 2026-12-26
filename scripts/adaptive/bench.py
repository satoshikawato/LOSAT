#!/usr/bin/env python3
"""Linux benchmark for BLASTP session scheduling, one child per trial.

python3 scripts/adaptive/bench.py LOSAT PROBE RESULTS short [--modes batch,C]
Writes RESULTS/short/. Rep 0 validates a warmup for every route. Positive
reps are timed trials. Generate a fresh RESULTS directory for a repeat run.
The subprocess timer and CPU usage include setup, serialization and shutdown.
The API wall timer reported by PROBE excludes the validation sink.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time

# Nominal db residues, query count, cycle of query lengths. Synthetic DBs
# contain complete equal-length records, rounded up to reach the target.
SHORT = (30,)
CASES = {
    "smoke": (50_000, 24, SHORT),
    "short": (10_000_000, 1024, SHORT), "core": (10_000_000, 4096, SHORT),
    "large": (80_000_000, 1024, SHORT), "bigger": (100_000_000, 128, SHORT),
    "huge": (510_000_000, 128, SHORT), "ten": (10_000_000, 10_000, SHORT),
    "stream1": (50_000, 1024, SHORT), "stream10": (50_000, 10_000, SHORT),
    "stream": (50_000, 100_000, SHORT),
    "switch": (10_000_000, 1024, SHORT),
    "normal": (1_000_000, 128, (100, 150, 200, 250, 300)),
    "mix": (1_000_000, 128, (30, 30, 30, 150, 300, 1000, 30, 120)),
    "long": (250_000, 128, (1000, 1050, 1100, 1200)),
    "sparse": (512_000, 128, SHORT), "low": (512_000, 128, SHORT),
    "dup": (512_000, 128, SHORT), "dense": (512_000, 128, SHORT),
    "tie": (512_000, 128, SHORT), "real": (None, 128, (30, 100, 200)),
    "budget": (1_000_000, 1024, SHORT),
}
MODES = "single,batch,reuse,q32,q128,q512,A,B,C"
SEED = 71263491
ALPHABET = b"ACDEFGHIKLMNPQRSTVWY"
TABLE = bytes(ALPHABET[i % 20] for i in range(256))
# Construct a genuinely sparse workload using separate alphabets in most
# queries and subjects, with occasional positive controls in the stream.
SPARSE_DB = bytes(b"ADGILPVESTR"[i % 11] for i in range(256))
SPARSE_Q = bytes(b"CFHKMNQWY"[i % 9] for i in range(256))
FILES = ("tsv", "meta", "diag")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        while block := source.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def same(a, b):
    if a.stat().st_size != b.stat().st_size:
        return False
    with a.open("rb") as x, b.open("rb") as y:
        while block := x.read(1 << 20):
            if block != y.read(len(block)):
                return False
        return y.read(1) == b""


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")


def route(label):
    if label in ("batch", "single", "reuse"):
        return label, int(label == "reuse"), 0, 0
    if label in ("q32", "q128", "q512"):
        n = int(label[1:])
        return "queue", n, {32: 2400, 128: 9600, 512: 36000}[n], 0
    match = re.fullmatch(r"([ABCDS])([1-9][0-9]*)?", label)
    if not match:
        raise ValueError("Unknown mode " + label)
    return match[1], 1024, 36000, int(match[2] or "128")


# NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
# Use the same prebuilt v4 DB for all routes. Change workload properties
# through the data, never by disabling search or statistical processing.
def prepare(losat, root, scenario):
    nominal, count, cycle = CASES[scenario]
    db, source, query = (root / name for name in ("db", "db.faa", "q.faa"))
    manifest = {}
    aa = oids = 0
    if scenario == "real":
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "queue_probe"))
        try:
            from datasets import _inputs
            records, manifest = _inputs()
        finally:
            sys.path.pop(0)
        subjects = iter(records)
        pool = records
        copies = 1
    else:
        rng = random.Random(SEED)
        width = max(300, max(cycle))
        n = (nominal + width - 1) // width
        copies = {"dense": 128, "switch": 64, "tie": 16}.get(scenario, 1)
        table = SPARSE_DB if scenario.startswith("stream") or scenario == "sparse" else TABLE
        prototype = rng.randbytes(width).translate(table)
        # Only save a bounded prefix for sampling. The largest DB does not
        # require holding the entire FASTA in the measurement process.
        pool = []
        subjects = (prototype if i < copies else rng.randbytes(width).translate(table)
                    for i in range(n))
    with source.open("wb") as output:
        for i, seq in enumerate(subjects):
            output.write(b">s%d\n%s\n" % (i, seq))
            oids += 1
            aa += len(seq)
            if scenario != "real" and i < 4096:
                pool.append(seq)
    qrng = random.Random(SEED + 1)
    available = {k: [s for s in pool if len(s) >= k] for k in set(cycle)}
    streamset = [pool[i][:30] if i % 16 == 0 else qrng.randbytes(30).translate(SPARSE_Q)
                 for i in range(32)]
    total = 0
    with query.open("wb") as output:
        for i in range(count):
            k = cycle[i % len(cycle)]
            if scenario.startswith("stream"):
                q = streamset[i % len(streamset)]
            elif scenario == "sparse":
                q = qrng.randbytes(k).translate(SPARSE_Q)
            elif scenario == "switch" and i < count // 2:
                q = qrng.randbytes(k).translate(TABLE)
            elif scenario == "low":
                q = (b"A" * k, b"PQ" * (k // 2), b"ASG" * (k // 3))[i % 3]
            elif scenario == "dup":
                q = pool[0][:k]
            else:
                s = pool[0] if copies > 1 else qrng.choice(available[k])
                start = qrng.randrange(len(s) + 1 - k)
                q = s[start:start + k]
            assert len(q) == k
            output.write(b">q%d\n%s\n" % (i + 1, q))
            total += k
    command = [str(losat), "makeblastdb", "-in", str(source), "-dbtype", "prot",
               "-blastdb_version", "4", "-out", str(db)]
    start = time.perf_counter_ns()
    subprocess.run(command, check=True, cwd=root, stdout=subprocess.DEVNULL)
    build_ns = time.perf_counter_ns() - start
    return db, query, dict(scenario=scenario, aa=aa, oids=oids, letters=total, queries=count,
                           length_cycle=cycle, first_subject_copies=copies, build_ns=build_ns,
                           source_sha256=manifest, db_sha256=sha256(source), query_sha256=sha256(query),
                           db_sha256_input="FASTA", psq_bytes=db.with_suffix(".psq").stat().st_size,
                           seed=SEED, query_seed=SEED + 1, build_command=command,
                           max_target_seqs=5 if scenario == "tie" else 0)


def compress(source, dest):
    with source.open("rb") as f, gzip.open(dest, "wb", compresslevel=3) as g:
        shutil.copyfileobj(f, g)
    source.unlink()


def run(cmd, root, cpus, out, oracle=False):
    def pin():
        os.sched_setaffinity(0, cpus)

    sample = root / "rss.csv"
    rss = anon = file = samples = hwm = 0
    with sample.open("w") as mem, tempfile.TemporaryFile(mode="w+t", dir=root) as stdout:
        mem.write("elapsed_ns,rss_kib,anon_kib,file_kib\n")
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        start = time.perf_counter_ns()
        with subprocess.Popen(cmd, cwd=root, preexec_fn=pin, stdout=stdout) as child:
            status = Path(f"/proc/{child.pid}/status")
            while child.poll() is None:
                try:
                    data = status.read_bytes()
                except (FileNotFoundError, ProcessLookupError):
                    break
                t = time.perf_counter_ns() - start
                parts = [data.partition(b"\n" + key + b":")[2]
                         for key in (b"VmRSS", b"RssAnon", b"RssFile", b"VmHWM")]
                if all(parts):
                    r, a, f, h = (int(s.split(None, 1)[0]) for s in parts)
                    rss, anon, file, hwm = max(rss, r), max(anon, a), max(file, f), max(hwm, h)
                    samples += 1
                    mem.write(f"{t},{r},{a},{f}\n")
                time.sleep(0.001)
            code = child.wait()
        elapsed = time.perf_counter_ns() - start
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        stdout.seek(0)
        lines = [line[7:] for line in stdout if line.startswith("RESULT ")]
    compress(sample, out / "rss.csv.gz")
    if code:
        raise subprocess.CalledProcessError(code, cmd)
    if not samples or (not oracle and len(lines) != 1):
        raise RuntimeError(f"no measurements or invalid result: {cmd}")
    user = round(1e9 * (after.ru_utime - before.ru_utime))
    system = round(1e9 * (after.ru_stime - before.ru_stime))
    result = {"wall_ns": elapsed, "rss_kib": hwm} if oracle else json.loads(lines[0])
    return dict(result, user_ns=user, sys_ns=system, cpu_ns=user + system,
                sampled_rss_kib=rss, sampled_anon_kib=anon, sampled_file_kib=file,
                samples=samples, real_ns=elapsed)


def write_csv(path, rows):
    # A partial sweep remains readable if the enclosing job times out.
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def measure(args, root, dest, cpus, db, query, inputs, labels):
    rows = []
    reference = root / "reference"
    saved_diff = False
    for rep in range(args.reps + 1):
        shift = rep % len(labels)
        for label in labels[shift:] + labels[:shift]:
            first = not rows
            output = reference if first else root / "out"
            out = dest / f"{label}_{rep}"
            out.mkdir()
            oracle = label == "ncbi"
            limit = inputs["max_target_seqs"]
            if oracle:
                mode, count, letters, wait, budget = "ncbi", 0, 0, 0, 0
                cmd = [args.blastp, "-db", db, "-query", query, "-outfmt", 6, "-out",
                       output.with_suffix(".tsv"), "-num_threads", len(cpus)]
                if limit:
                    cmd.extend(["-max_target_seqs", limit])
            else:
                mode, count, letters, budget = route(label)
                wait = 15
                cmd = [args.probe, mode, db, query, output, len(cpus), count, letters,
                       wait, budget, inputs["aa"], inputs["oids"], limit]
            cmd = list(map(str, cmd))
            row = dict(scenario=args.scenario, label=label, mode=mode, rep=rep,
                       threads=len(cpus), max_queries=count, max_residues=letters,
                       wait_ms=wait, budget_mib=budget, aa=inputs["aa"], oids=inputs["oids"],
                       letters=inputs["letters"], queries=inputs["queries"], max_target_seqs=limit,
                       reference=labels[0], clock="process" if oracle else "api",
                       command=json.dumps(cmd))
            row.update(run(cmd, root, cpus, out, oracle))
            if row["queries"] != inputs["queries"]:
                raise ValueError("probe lost a request")
            row["qps"] = inputs["queries"] * 1e9 / row["wall_ns"]
            row["process_qps"] = inputs["queries"] * 1e9 / row["real_ns"]
            if "loaded" in row:
                row["passes"] = row["loaded"] / inputs["oids"]
            suffixes = ("tsv",) if oracle else FILES
            for suffix in suffixes:
                path = output.with_suffix("." + suffix)
                baseline = reference.with_suffix("." + suffix)
                row[suffix + "_bytes"] = path.stat().st_size
                row[suffix + "_sha256"] = sha256(path)
                row[suffix + "_matches"] = same(baseline, path)
            row["matches"] = all(row[x + "_matches"] for x in suffixes)
            if not row["matches"] and not saved_diff:
                for suffix in suffixes:
                    for prefix in (reference, output):
                        src = prefix.with_suffix("." + suffix)
                        with src.open("rb") as f, gzip.open(out / (src.name + ".gz"), "wb") as g:
                            shutil.copyfileobj(f, g)
                saved_diff = True
            if not first:
                for suffix in suffixes:
                    output.with_suffix("." + suffix).unlink()
            for suffix in ("groups", "latency"):
                source = output.with_suffix("." + suffix)
                if source.exists():
                    compress(source, out / (suffix + ".csv.gz"))
            rows.append(row)
            write_csv(dest / "trials.csv", rows)
            print("AD", args.scenario, label, rep, f'{row["wall_ns"] / 1e9:.4f}s',
                  row["rss_kib"], row["sampled_anon_kib"], row["matches"], flush=True)
    print("END", args.scenario, "runs", len(rows),
          "mismatches", sum(not r["matches"] for r in rows), flush=True)


def version(exe, opt):
    run = subprocess.run([str(exe), opt], capture_output=True, text=True)
    return (run.stdout or run.stderr).strip()[:200]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("losat", type=Path)
    parser.add_argument("probe", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("scenario", choices=CASES)
    parser.add_argument("--modes", help="comma-separated names, first route supplies reference bytes")
    parser.add_argument("--reps", type=int, default=3, help="timed repetitions after warmup")
    parser.add_argument("--blastp", type=Path, help="also run NCBI CLI against the same prebuilt DB")
    args = parser.parse_args()
    if args.reps < 0:
        parser.error("negative repetition count")
    standard = MODES
    if args.scenario.startswith("stream"):
        standard = "S"
    if args.scenario == "budget":
        standard = "batch,C64,C128,C256,C512,C1024,C2048"
    labels = (args.modes or standard).split(",")
    if len(labels) != len(set(labels)):
        parser.error("duplicate route")
    for label in labels:
        route(label)
    args.losat, args.probe = args.losat.resolve(strict=True), args.probe.resolve(strict=True)
    dest = args.results.resolve() / args.scenario
    dest.mkdir(parents=True, exist_ok=False)
    cpus = sorted(os.sched_getaffinity(0))[:4]
    cpu = next((line.partition(":")[2].strip() for line in Path("/proc/cpuinfo")
                .read_text().splitlines() if line.startswith("model name")), "unknown")
    env = {"MALLOC_ARENA_MAX": "2", "RUST_MIN_STACK": "8388608",
           "NCBI_DONT_USE_NCBIRC": "1", "NCBI_DONT_USE_LOCAL_CONFIG": "1"}
    for key, val in env.items():
        os.environ.setdefault(key, val)
    data = dict(commit=os.getenv("GITHUB_SHA"), run_id=os.getenv("GITHUB_RUN_ID"),
                python=platform.python_version(), cpu=cpu, cpus=cpus, platform=platform.platform(),
                threads=len(cpus), env={k: os.environ[k] for k in env},
                losat_sha256=sha256(args.losat), probe_sha256=sha256(args.probe),
                version=version(args.losat, "--version"), argv=sys.argv, reps=args.reps)
    if args.blastp:
        args.blastp = args.blastp.resolve(strict=True)
        data.update(blastp_version=version(args.blastp, "-version"), blastp_sha256=sha256(args.blastp))
        labels.append("ncbi")
    save_json(dest / "env.json", data)
    with tempfile.TemporaryDirectory(prefix="adaptive-") as tmp:
        root = Path(tmp)
        db, query, inputs = prepare(args.losat, root, args.scenario)
        save_json(dest / "input.json", inputs)
        measure(args, root, dest, cpus, db, query, inputs, labels)


if __name__ == "__main__":
    main()
