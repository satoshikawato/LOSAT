#!/usr/bin/env python3
"""Benchmark native BLASTP CLI and a Rust API consumer. Run from the repo root.

Usage: python3 scripts/combined/bench.py {pilot,mixed,many,protein,large,scale,tight}
Requires bin/{base,trial,base_api,trial_api}, NCBI BLAST+ in PATH, Linux with cc.
The comparison includes process startup and the same final tabular output.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

# NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
# No tuning of BLAST defaults for a benchmark. Share one v4 DB per case.
CASES = {
    "pilot": (600_000, 112, (30, 100, 200, 300)),
    "tiny": (600_000, 12, (250,)),
    "many": (10_000_000, 10_000, (30,)),
    "protein": (10_000_000, 1000, (240,)),
    "tight": (10_000_000, 2048, (30,)),
    "large": (80_000_000, 1024, (30,)),
    "scale": (500_000_000, 256, (30,)),
    "mixed": (5_000_000, 1000, (30, 50, 70, 100, 125, 160, 220, 280, 360, 500)),
}
SEED = 8122607
ALPHABET = b"ACDEFGHIKLMNPQRSTVWY"
TRANSLATE = bytes(ALPHABET[i % 20] for i in range(256))
TESTS = ("NZ_CP006932", "AP027078", "AP027131", "AP027132", "AP027133")
RESULTS = Path("results")
SUMMARY_FIELDS = ("wall_s", "rss_kib", "anon_kib")
ENV_KEYS = ("LOSAT_COMBO_MIB", "LOSAT_BP_CROSS", "LOSAT_BP_REPORT")


def sha(path):
    with path.open("rb") as inp:
        h = hashlib.sha256()
        while data := inp.read(1 << 20):
            h.update(data)
        return h.hexdigest()


def fixtures():
    pool, hashes = [], {}
    for name in TESTS:
        path = Path("LOSAT/tests/fasta") / (name + ".faa")
        hashes[name] = sha(path)
        data = path.read_bytes()
        assert data.startswith(b">"), path
        for record in data[1:].split(b"\n>"):
            seq = b"".join(record.splitlines()[1:])
            assert seq and not seq.strip(ALPHABET), path
            pool.append(seq)
    return pool, hashes


def prepare(case, folder):
    target, nq, lengths = CASES[case]
    rng = random.Random(SEED)
    pool, hashes = fixtures() if case == "mixed" else ([], {})
    source, query, db = (folder / n for n in ("db.faa", "q.faa", "prot"))
    aa = oid = 0
    original = len(pool)
    with source.open("wb") as stream:
        while aa < target:
            if original:
                seq = pool[oid % original]
                if oid >= original:
                    shuffled = bytearray(seq)
                    rng.shuffle(shuffled)
                    seq = bytes(shuffled)
            else:
                seq = rng.randbytes(rng.randint(257, 425)).translate(TRANSLATE)
                if oid < 4096:
                    pool.append(seq)
            stream.write(b">s%d\n%s\n" % (oid, seq))
            aa += len(seq)
            oid += 1
    rng = random.Random(SEED + 1)
    candidates = {n: [seq for seq in pool if len(seq) >= n] for n in lengths}
    counts, used = Counter(), set()
    with query.open("wb") as stream:
        for i in range(nq):
            n = lengths[i % len(lengths)]
            # Stratify within each length, avoiding confounding query length with control type.
            slot = (i + i // len(lengths)) % 10 if len(lengths) > 1 else i % 10
            kind = "random" if slot == 9 else ("mutated" if slot >= 6 else "fragment")
            for _ in range(500):
                if kind == "random":
                    q = rng.randbytes(n).translate(TRANSLATE)
                else:
                    s = rng.choice(candidates[n])
                    j = rng.randrange(len(s) - n + 1)
                    q = s[j:j+n]
                    if kind == "mutated":
                        m = bytearray(q)
                        for pos in rng.sample(range(n), max(1, n // 10)):
                            m[pos] = rng.choice(ALPHABET.replace(m[pos:pos+1], b""))
                        q = bytes(m)
                if q not in used:
                    used.add(q)
                    break
            else:
                raise RuntimeError("insufficient different queries")
            record = b">q%d\n%s\n" % (i+1, q)
            stream.write(record)
            counts[kind] += 1
    mk = ["makeblastdb", "-in", str(source), "-dbtype", "prot",
          "-blastdb_version", "4", "-out", str(db)]
    before = time.perf_counter_ns()
    subprocess.run(mk, check=True, stdout=subprocess.DEVNULL)
    build_s = (time.perf_counter_ns() - before) / 1e9
    shutil.copyfile(query, RESULTS / f"{case}.faa")
    info = dict(seed=SEED, query_seed=SEED+1, db_aa=aa, subjects=oid, queries=nq,
                query_aa=sum(map(len, used)), lengths=lengths, query_types=counts,
                source_proteins=original, fixture_sha=hashes, db_fasta_sha=sha(source),
                query_sha=sha(query), makeblastdb=mk, db_build_s=build_s)
    return db, query, info


def compare(actual, reference):
    # Full bytes, with order and multiplicity. Unordered counts are explanatory only.
    if actual == reference:
        return {"equal": True, "pos_diff": 0, "missing": 0, "extra": 0}
    a, b = actual.splitlines(keepends=True), reference.splitlines(keepends=True)
    ac, bc = Counter(a), Counter(b)
    first, diff = None, 0
    for i, (left, right) in enumerate(itertools.zip_longest(a, b), 1):
        if left != right:
            diff += 1
            if first is None:
                first = [i, str(left)[:160], str(right)[:160]]
    return dict(equal=False, pos_diff=diff, missing=sum((bc-ac).values()),
                extra=sum((ac-bc).values()), first=first)


# Isolate wait4 from Python's resident pages. Linux accounts memory before
# exec, so wait4 on a direct child may inherit a large Python memory floor.
LAUNCH = r"""
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <errno.h>
#include <time.h>
static long long tick(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec * 1000000000LL + t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc < 2) return 125;
    FILE *control = stdout;
    struct rusage r;
    int status;
    long long start = tick();
    pid_t pid = fork();
    if (pid < 0) return 125;
    if (!pid) {
        if (!freopen("/dev/null", "w", stdout)) _exit(125);
        execvp(argv[1], &argv[1]);
        perror(argv[1]);
        _exit(127);
    }
    fprintf(control, "%ld\n", (long)pid);
    fflush(control);
    while (wait4(pid, &status, 0, &r) < 0) {
        if (errno != EINTR) return 125;
    }
    fprintf(control, "%lld %ld %.6f %d\n", tick()-start, r.ru_maxrss,
        r.ru_utime.tv_sec + r.ru_stime.tv_sec + (r.ru_utime.tv_usec+r.ru_stime.tv_usec)*1e-6,
        WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status));
    return 0;
}
"""


def measure(cmd, env, err):
    peak = dict(RssAnon=0, VmRSS=0, VmHWM=0)
    samples, gap = 0, 0
    with err.open("wb") as stderr:
        last = time.perf_counter_ns()
        proc = subprocess.Popen([str(err.parent/"waiter"), *cmd], env=env,
                                stdout=subprocess.PIPE, stderr=stderr)
        pid = int(proc.stdout.readline())
        status = Path(f"/proc/{pid}/status")
        while proc.poll() is None:
            try:
                lines = status.read_bytes().splitlines()
            except (FileNotFoundError, ProcessLookupError):
                break
            for line in lines:
                if line.startswith((b"RssAnon:", b"VmHWM:", b"VmRSS:")):
                    name, num, _ = line.split()
                    key = name[:-1].decode()
                    peak[key] = max(peak[key], int(num))
                    if key == "RssAnon":
                        now = time.perf_counter_ns()
                        gap = max(gap, now - last)
                        last = now
                        samples += 1
            time.sleep(.001)
        elapsed, rss, cpu, rc = proc.stdout.readline().split()
        if proc.wait() != 0:
            raise RuntimeError("wait4 launcher failed")
        proc.stdout.close()
    return dict(wall_s=int(elapsed) / 1e9, cpu_s=float(cpu),
                rss_kib=int(rss), anon_kib=peak["RssAnon"], n_samples=samples,
                sampled_rss_kib=peak["VmRSS"], sampled_hwm_kib=peak["VmHWM"],
                max_gap_ms=gap/1e6, rc=int(rc))


def bench(case, args):
    log = RESULTS / f"{case}.jsonl"
    def emit(kind, **fields):
        line = json.dumps(dict(case=case, kind=kind, **fields), separators=(",", ":"))
        with log.open("a") as f:
            f.write(line+"\n")
        print("COMBO "+line, flush=True)

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        subprocess.run(["cc", "-O2", "-x", "c", "-", "-o", str(root/"waiter")],
                       input=LAUNCH, text=True, check=True)
        db, query, info = prepare(case, root)
        cpus = sorted(os.sched_getaffinity(0))[:args.threads]
        os.sched_setaffinity(0, cpus)
        env = os.environ.copy()
        for key in ENV_KEYS:
            env.pop(key, None)
        env.update(BLAST_USAGE_REPORT="false", NCBI_DONT_USE_NCBIRC="1",
                   NCBI_DONT_USE_LOCAL_CONFIG="1")
        model = next((s.partition(":")[2].strip() for s in Path("/proc/cpuinfo").read_text()
                      .splitlines() if s.startswith("model name")), "unknown")
        exe = {"ncbi": shutil.which("blastp")}
        modes = ["auto"]
        if case in ("tiny", "pilot"):
            modes += ["off", "defer"]
        elif case == "tight":
            modes += ["off"]
        for suffix, surface in [("", "cli"), ("_api", "api")]:
            exe[surface+"_base"] = "bin/base"+suffix
            exe.update({surface+"_"+k: "bin/trial"+suffix for k in modes})
        emit("input", **info, commit=os.getenv("GITHUB_SHA"), platform=platform.platform(),
             python=sys.version.split()[0], cpu=model, cpus=cpus, threads=len(cpus),
             budget_mib=args.mib, ncbi=subprocess.check_output(["blastp", "-version"],
             env=env, text=True).splitlines()[0], binaries={v: sha(Path(v)) for v in set(exe.values())},
             allocator=env.get("MALLOC_ARENA_MAX"), reps=args.reps)
        out, err = root/"result.tsv", root/"stderr.txt"
        refs, rows, saved = {}, [], set()
        def run(label, rep, q):
            surface, _, mode = label.partition("_")
            child = env.copy()
            if mode in modes:
                child.update(LOSAT_COMBO_MIB=str(args.mib), LOSAT_BP_CROSS=mode, LOSAT_BP_REPORT="1")
            cmd = [exe[label]] + ([] if label == "ncbi" else ["blastp"])
            cmd += ["-query", str(q), "-db", str(db), "-out", str(out),
                    "-num_threads", str(len(cpus)), "-outfmt", "6"]
            out.unlink(missing_ok=True)
            times = measure(cmd, child, err)
            stderr = err.read_bytes()
            if stderr:
                (RESULTS / f"{case}_{label}_{rep}.stderr").write_bytes(stderr)
            preview = stderr if len(stderr) <= 550 else stderr[:240]+b"..."+stderr[-300:]
            telemetry = preview.decode("utf-8", "replace").strip()
            if times["rc"] or not out.is_file():
                emit("error", label=label, rep=rep, **times, cmd=cmd, stderr=telemetry)
                raise RuntimeError(f"{case} {label} failed")
            data = out.read_bytes()
            digest = hashlib.sha256(data).hexdigest()
            if digest not in saved:
                with gzip.open(RESULTS / f"{case}_{digest}.tsv.gz", "wb") as gz:
                    gz.write(data)
                saved.add(digest)
            if label == "ncbi" or mode == "base":
                refs.setdefault(label, data)
            row = dict(label=label, rep=rep, **times, bytes=len(data), lines=data.count(b"\n"),
                       sha=digest, stderr=telemetry, ncbi=compare(data, refs["ncbi"]))
            if label != "ncbi":
                row["dev"] = compare(data, refs[surface+"_base"])
            emit("trial", **row)
            if rep >= 0:
                rows.append(row)
        run("ncbi", 0, query)
        order = [k for k in exe if k != "ncbi"]
        for label in order:
            run(label, -1, query)
        for rep in range(1, args.reps+1):
            labels = order if rep % 2 else order[::-1]
            if rep % 4 in (0, 3):
                midpoint = len(labels)//2
                labels = labels[midpoint:] + labels[:midpoint]
            for label in labels:
                run(label, rep, query)
        def measurements(label, field):
            return [r[field] for r in rows if r["label"] == label]
        for label in order:
            base = label.split("_")[0]+"_base"
            subset = [r for r in rows if r["label"] == label]
            metrics = {}
            for field in SUMMARY_FIELDS:
                v, b = measurements(label, field), measurements(base, field)
                m, bm = statistics.median(v), statistics.median(b)
                metrics[field] = [min(v), m, max(v), round(100*(m/bm-1), 3) if bm else None]
            emit("summary", label=label, dev_equal=all(r["dev"]["equal"] for r in subset),
                 ncbi_equal=all(r["ncbi"]["equal"] for r in subset), metrics=metrics)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scenario", choices=list(CASES))
    p.add_argument("--mib", type=int, default=64)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--reps", type=int, default=3)
    args = p.parse_args()
    assert min(args.reps, args.threads, args.mib) > 0
    RESULTS.mkdir(exist_ok=True)
    if args.scenario == "pilot":
        bench("tiny", args)
    bench(args.scenario, args)
