#!/usr/bin/env python3
"""Linux release CLI benchmarks. Run from a LOSAT checkout, e.g.
python3 -u scripts/dead_bench.py bin/dev bin/trial results tune --modes dev off b c cf
python3 -u scripts/dead_bench.py bin/dev bin/trial results main --best d
Times use the same independent generator and wait4 meter as the shared-seed trials.
All comparisons use unaltered files, stdout, stderr and process exit status.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import tempfile
import platform
from statistics import median
import subprocess as sp
import sys
import time

import tile_inputs

WEIGHTS = [20, 3, 13, 16, 9, 17, 5, 14, 14, 23, 6, 10, 11, 10, 13, 16, 13, 16, 3, 8]
LETTER_MAP = bytes(a for a, n in zip(tile_inputs.AA, WEIGHTS) for _ in range(n))
assert len(LETTER_MAP) == 240
LETTER_MAP += bytes(16)
ROOT = Path(__file__).resolve().parent

CASES = {
    "tune800":  ("short",    400_000,  800, 26122517),
    "tune2000": ("short",    400_000, 2000, 26122517),
    "main":     ("short", 50_000_000, 2000, 26122641),
    "large":    ("short", 50_000_000, 4000, 26122641),
    "mixed":    ("mixed", 50_000_000, 2000, 26122741),
    "real":     ("real",   3_000_000, 1200, 100),
    "previous": ("random",50_000_000, 2400, 50),
}
GROUPS = {"tune": ["tune800", "tune2000"],
          "final": ["main", "large", "mixed", "real", "previous"]}
LONG = {"large", "mixed", "previous"}
PATHS = ("b","c","cf","d","e")
# Previously recorded db.fa and q.fa SHA-256, independently verified before use.
HASHES = {
    "tune800": ("3f301856e2a974f6960321e6d10f4d0a19971260301ff16e3d36449310b409cc",
               "df11d78385f416846230e83b9e3f64965caf0c021e795c9bfc6ebd5b3be5eded"),
    "tune2000": ("3f301856e2a974f6960321e6d10f4d0a19971260301ff16e3d36449310b409cc",
               "14b0738e9a6ad9b1609be154b69eba7634cf36d667992fbd8ffc4983c1e070fa"),
    "main": ("b08b191782608e9a5de18e2197589f8a3b145e148fd04f990f8810aa79371d90",
               "3f77da34ccf608ba43925e631fbcfd894fe044e4765d95f9cb8f487a7b21d4b3"),
    "large": ("b08b191782608e9a5de18e2197589f8a3b145e148fd04f990f8810aa79371d90",
               "8271ce4bb6f70cbdfd46d73b9777ca3c701330e927386fc97777888dc739acbb"),
    "mixed": ("3924cd30958ac952c4828d1aee61818f8f42b83cf51557cef6131282bfc4c303",
               "4a98266b5c757468801e8e0421b5f28b639b99b9f25f419e13b264107f5e2e6d"),
    "real": ("f01726e3c4a5457ae8de745939d9e18b8ada0244eba012bd6ef73c4ad67f5ea6",
               "0aa40696909a7a52166b07d14462c877ed774f4c64f9ccba8e866772d5356a06"),
    "previous": ("e744f3d6ea17f9b90357c253e2726916bf8daee786e3cda3c74def084204179c",
               "0f09913c02615f8db17b9a8834256d22a2bfad4198a2aeed83d2a57f95317e3c"),
}
def digest(data):
    return hashlib.sha256(data).hexdigest()


def letters(rng, n):
    buf = bytearray()
    while len(buf) < n:
        buf.extend(rng.randbytes((n - len(buf)) * 11 // 10 + 32)
                   .translate(LETTER_MAP, tile_inputs.DELETE))
    return bytes(buf[:n])


def lengths(style, rng, n):
    if style == "short":
        # Each 200-query block has 10,000 letters. Shuffle each
        # separately so that shorter series are prefixes of longer ones.
        assert n % 200 == 0
        for _ in range(n // 200):
            first = [rng.randrange(30, 51) for _ in range(100)]
            group = first + [100 - x for x in first]
            rng.shuffle(group)
            yield from group
    else:
        for i in range(n):
            lo, hi = [(40, 91), (120, 261), (200, 381), (300, 621)][i % 4]
            yield rng.randrange(lo, hi)


def independent(folder, style, target, nq, seed):
    db_rng, q_rng, len_rng = (random.Random(seed + i) for i in range(3))
    db, query = folder / "db.fa", folder / "q.fa"
    total = count = 0
    subjects, queries = set(), set()
    with db.open("wb") as handle:
        while total < target:
            seq = letters(db_rng, db_rng.randint(120, 580))
            subjects.add(seq)
            total += len(seq)
            count += 1
            handle.write(b">s%d\n%s\n" % (count, seq))
    lens = list(lengths(style, len_rng, nq))
    with query.open("wb") as handle:
        for i, size in enumerate(lens, 1):
            seq = letters(q_rng, size)
            queries.add(seq)
            handle.write(b">q%d\n%s\n" % (i, seq))
    dups = [count - len(subjects), nq - len(queries), len(subjects & queries)]
    if any(dups):
        raise ValueError(f"Unexpected independent-input duplicates {dups}")
    return dict(mode=style, seed=seed, query_seed=seed+1, length_seed=seed+2,
                alphabet=tile_inputs.AA.decode(), weights=WEIGHTS,
                nseq=count, naa=total, nq=nq, qaa=sum(lens), qmin=min(lens), qmax=max(lens),
                db_dups=dups[0], query_dups=dups[1], shared_sequences=dups[2],
                planted_hits=0, db_sha256=tile_inputs.sha(db),
                query_sha256=tile_inputs.sha(query))


def _prepare(folder, style, target, nq, seed):
    folder.mkdir(exist_ok=True, parents=True)
    if style in ("short", "mixed"):
        return independent(folder, style, target, nq, seed)
    # For the previous generator 'seed' is the length argument.
    gen = [sys.executable, str(ROOT / "tile_inputs.py"), str(folder), style,
           str(target), str(nq), str(seed)]
    info = json.loads(sp.check_output(gen))
    def records(name):
        with (folder / name).open("rb") as src:
            return Counter(next(src).strip() for _ in src)
    db, q = records("db.fa"), records("q.fa")
    return dict(**info, qaa=nq * seed, db_dups=info["nseq"] - len(db),
                query_dups=nq - len(q), shared_sequences=len(db.keys() & q.keys()),
                positive_control="q1 is a fragment of s1, with a tied subject")



def prepare(folder, style, target, nq, seed):
    info = _prepare(Path(folder), style, target, nq, seed)
    for case, spec in CASES.items():
        if spec == (style, target, nq, seed):
            if HASHES[case] != (info["db_sha256"], info["query_sha256"]):
                raise ValueError(f"{case}: input hashes do not match {info}")
            info["verified_against"] = case
    return info


# Supplement only. Never vary the scoring or seed thresholds. These two
# lengths use the existing BATCH_SIZE override, one batch per block. Each
# variant has a control running the untouched dev executable with the same env.
EXTRA_BLOCKS = {"12": "12600", "14": "14500", "pa": "10000"}
EXTRA_MODES = [m + k for k in EXTRA_BLOCKS for m in ("ctl","d")]


def extra_settings(mode):
    code=mode[-2:]
    return dict(LOSAT_X_BPQBLOCK="10000", LOSAT_X_BPLKPAHEAD="1" if code=="pa" else "0",
                LOSAT_X_BPLK16="1", **({"BATCH_SIZE": EXTRA_BLOCKS[code]} if code!="pa" else {}),
                **({"LOSAT_X_DEADLINE":"d"} if mode.startswith("d") else {}))


def settings(mode):
    if mode in EXTRA_MODES:
        return extra_settings(mode)
    opts = {}
    if mode.endswith(("10","20")):
        opts.update(LOSAT_X_BPQBLOCK=mode[-2:]+"000", LOSAT_X_BPLKPAHEAD="0", LOSAT_X_BPLK16="1")
        mode = mode[:-2]
    if mode == "reference":
        return dict(LOSAT_X_BPDIAG="0", LOSAT_X_BPHITBF="0")
    if mode in PATHS:
        opts["LOSAT_X_DEADLINE"] = mode
    elif mode not in ("dev", "off", "ctl"):
        raise ValueError(mode)
    return opts


def clean():
    return {k: v for k, v in os.environ.items()
            if not k.startswith("LOSAT_") and k != "BATCH_SIZE"}


def first_diff(a, b):
    if a == b:
        return None
    at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return dict(pos=at, dev=repr(a[at:at+120]), trial=repr(b[at:at+120]))


def measured(cmd, opts, folder):
    out = Path(cmd[-1])
    out.unlink(missing_ok=True)
    env = clean()
    env.update(opts)
    meter = folder / "meter.txt"
    meter.unlink(missing_ok=True)
    status = sp.run(["./meter", *cmd], cwd=folder, env=env, capture_output=True)
    if not meter.is_file():
        raise RuntimeError(repr((cmd, opts, status.stderr[-1000:])))
    fields = meter.read_text().split()
    wall, rss, anon, hwm, samples, gap, user, system, inputs = fields[:9]
    extras = dict(zip(("outputs", "minflt", "majflt"), map(int, fields[9:])))
    exists = out.is_file()
    data = out.read_bytes() if exists else b""
    stdout, stderr, rc = status.stdout, status.stderr, status.returncode
    stats = dict(wall=float(wall), rss=int(rss), anon=int(anon), hwm=int(hwm),
                 n=int(samples), maxgap=float(gap), user=float(user), system=float(system),
                 cpu=round(float(user)+float(system), 6), inputs=int(inputs), **extras,
                 rows=data.count(b"\n"), size=len(data), sha=digest(data), file=exists,
                 stdout=digest(stdout), stderr=digest(stderr), rc=rc)
    return (data, stdout, stderr, rc), stats


def read_if_present(path):
    try:
        return Path(path).read_text().strip()
    except OSError:
        return None


def machine():
    cpu = read_if_present("/proc/cpuinfo") or ""
    return dict(python=sys.version, platform=platform.platform(),
                cpu=next((s.split(":",1)[1].strip() for s in cpu.splitlines()
                          if s.startswith("model name")), None),
                avx2="avx2" in cpu.split(), affinity=sorted(os.sched_getaffinity(0)),
                cpu_max=read_if_present("/sys/fs/cgroup/cpu.max"),
                memory_max=read_if_present("/sys/fs/cgroup/memory.max"),
                runner=os.getenv("GITHUB_RUN_ID"), commit=os.getenv("GITHUB_SHA"))


def workload(args, case, folder, log, out):
    best = args.best
    modes = args.modes or (["dev", best, "ctl20", best+"20"] if case in LONG else
                           ["dev", "off", *PATHS, "ctl20", best+"20"])
    modes = list(dict.fromkeys(["dev", *modes]))
    reps = args.reps or (3 if case in LONG else 5)
    info = prepare(folder, *CASES[case])
    log("input", **info)
    make = [args.dev, "makeblastdb", "-in", str(folder / "db.fa"),
            "-dbtype", "prot", "-out", str(folder / "prot")]
    start = time.monotonic()
    sp.run(make, check=True, env=clean(), cwd=folder)
    log("build", cmd=make, elapsed=time.monotonic()-start)
    search = ["blastp", "-db", str(folder / "prot"), "-query", str(folder / "q.fa"),
              "-num_threads", str(args.threads), "-outfmt", "6", "-out", str(folder / "out")]
    # The split-only control uses the immutable dev executable. Both off
    # and dev leave LOSAT_X_DEADLINE unset to exercise actual defaults.
    bins = {m: args.dev if m=="dev" or m.startswith("ctl") else args.trial for m in modes}
    cfg = {m: settings(m) for m in modes}
    log("plan", options=cfg, argv=search, executables=bins, rounds=reps, warmup=1, best=best)
    reference = writer = None
    retained = {m: {} for m in modes}
    errors = []

    def run(mode, rep, order):
        nonlocal reference, writer
        result, stats = measured([bins[mode], *search], cfg[mode], folder)
        data, stdout, stderr, rc = result
        if reference is None:
            assert mode == "dev" and rep == 0
            reference = result
        same = (stats["file"] and result == reference and rc == 0)
        valid = min(stats["anon"], stats["rss"], stats["n"]) > 0
        if not same:
            errors.append(f"mismatch:{mode}/{rep}")
            log("difference", mode=mode, rep=rep, file=first_diff(reference[0], data),
                stdout=first_diff(reference[1], stdout), stderr=first_diff(reference[2], stderr),
                dev_rc=reference[3], rc=rc, end=repr(stderr[-500:]))
        if not valid:
            errors.append(f"meter:{mode}/{rep}")
        row = dict(case=case, mode=mode, rep=rep, order=order, warm=rep == 0, threads=args.threads,
                   naa=info["naa"], nq=info["nq"], qaa=info["qaa"], ok=same, meter=valid, **stats)
        if writer is None:
            writer = csv.DictWriter(out, fieldnames=list(row))
            writer.writeheader()
        writer.writerow(row)
        log("sample", **row)
        if rep:
            retained[mode][rep] = stats
        if rc:
            raise RuntimeError((mode, rep, rc, stderr[-1500:]))

    for rep in range(reps+1):
        # Pair forward/reverse rounds and rotate between pairs.
        shift = (rep + 1) // 2 % len(modes)
        current = modes[shift:] + modes[:shift]
        if rep and rep % 2 == 0:
            current.reverse()
        for order, mode in enumerate(current):
            run(mode, rep, order)

    def mid(m):
        return median(row["wall"] for row in retained[m].values())
    pairs = [("dev","d10"), ("ctl10","d10"), ("d10","d20"), ("dev", best), ("ctl20", best+"20"), ("dev", best+"20"),
             ("off", "b"), ("b", "cf"), ("c", "cf"), ("cf", "d"), ("c", "d")]
    pairs += [("dev", "d"+k) for k in EXTRA_BLOCKS]
    near = [(a,b) for a,b in pairs if a in modes and b in modes and abs(mid(b)/mid(a)-1) <= .02]
    if not errors and near and args.extra:
        tied = {"dev", *(m for pair in near for m in pair)}
        log("near_tie", pairs=near, modes=sorted(tied), relative_threshold=.02, extra_rounds=2)
        for rep in [reps+1, reps+2]:
            for order, m in enumerate(sorted(tied, reverse=rep == reps+2)):
                run(m, rep, order)
    for mode, rows in retained.items():
        metrics = {}
        for k in ("wall", "rss", "anon", "cpu", "user", "system", "hwm", "inputs",
                  "outputs", "minflt", "majflt", "n", "maxgap"):
            values = [row[k] for row in rows.values()]
            metrics[k] = [min(values), median(values), max(values)]
        paired = [retained["dev"][i]["wall"]/row["wall"] for i,row in rows.items()]
        log("summary", mode=mode, n=len(rows), metrics=metrics,
            paired_speedup=[min(paired),median(paired),max(paired)])
    log("end", errors=errors)
    return errors


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dev", type=os.path.abspath)
    p.add_argument("trial", type=os.path.abspath)
    p.add_argument("results", type=Path)
    p.add_argument("stage", choices=[*CASES,*GROUPS])
    p.add_argument("--best", default="d", choices=PATHS)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--reps", type=int)
    p.add_argument("--modes", nargs="+", choices=["dev","off","ctl20","ctl10","d10",*EXTRA_MODES,*PATHS,*(m+"20" for m in PATHS)])
    p.add_argument("--extra", action=argparse.BooleanOptionalAction, default=True)
    args = p.parse_args()
    if args.threads < 1 or (args.reps is not None and args.reps < 1):
        p.error("positive threads and repetitions required")
    args.results.mkdir(exist_ok=True,parents=True)
    provenance = machine()
    provenance["executables"] = {b:tile_inputs.sha(Path(b)) for b in (args.dev,args.trial)}
    provenance["units"] = dict(time="seconds", memory="KiB", interval="seconds")
    errors = []
    for case in GROUPS.get(args.stage,[args.stage]):
        with tempfile.TemporaryDirectory(prefix="losat-deadline-") as temp, \
             (args.results/f"{case}.jsonl").open("w", buffering=1) as raw, \
             (args.results/f"{case}.csv").open("w", newline="", buffering=1) as out:
            folder = Path(temp).resolve()
            sp.run(["gcc","-Wall","-O2",str(ROOT/"tile_meter.c"),"-o",str(folder/"meter")],
                   check=True)
            def log(kind, **item):
                line = json.dumps({"case":case,"kind":kind,**item},separators=(",",":"))
                print(line, file=raw)
                print("DEADJSON " + line, flush=True)
            log("env", cli=sys.argv, **provenance)
            errors.extend(workload(args,case,folder,log,out))
    if errors:
        raise SystemExit(str(errors))


if __name__ == "__main__":
    main()
