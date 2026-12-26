"""Input generator derived from 1429419064 scripts/combined/bench.py, stdout captured."""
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
    "both": (50_000_000,4096,(30,)),
    "step1": (10_000_000,1024,(30,)),
    "step4": (10_000_000,4096,(30,)),
    "compare": (1_000_000,4096,(30,)),
    "high": (300_000,2048,(60,)),
    "low": (300_000,2048,(60,)),
    "novel": (800_000,1000,(90,)),
    "fast": (2_000_000,1500,(140,)),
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


def prepare(case, folder, parsed, version):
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
    if case in ("low", "high", "novel"):
        rng = random.Random(SEED+501)
        with query.open("wb") as stream:
            for i in range(nq):
                n = rng.randint(25,340) if case == "novel" else 60
                q = pool[0][:n] if case == "high" else rng.randbytes(n).translate(TRANSLATE)
                stream.write(b">q%d\n%s\n" % (i+1,q))
        if case == "high":
            with source.open("ab") as stream:
                for i in range(60):
                    stream.write(b">extra%d\n%s\n"%(i,pool[0]))
                    aa += len(pool[0])
                    oid += 1
        counts={case:nq}
    mk = ["makeblastdb", "-in", str(source), "-dbtype", "prot",
          "-blastdb_version", str(version), "-out", str(db)] + (["-parse_seqids"] if parsed else [])
    before = time.perf_counter_ns()
    subprocess.run(mk, check=True, stdout=subprocess.DEVNULL)
    build_s = (time.perf_counter_ns() - before) / 1e9

    info = dict(seed=SEED, query_seed=(None if case=="high" else SEED+(501 if case in ("low","novel") else 1)), db_aa=aa, subjects=oid, queries=nq,
                query_aa=sum(len(l) for l in query.read_bytes().splitlines() if l[:1]!=b">"), lengths=("uniform 25..340" if case=="novel" else lengths), query_types=counts,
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
        if (!freopen("child.stdout", "w", stdout)) _exit(125);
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


