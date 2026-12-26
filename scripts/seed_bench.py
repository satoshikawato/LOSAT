#!/usr/bin/env python3
"""Independent CLI trials. Run from the root of a LOSAT checkout.

    python3 -u scripts/seed_bench.py pilot
    python3 -u scripts/seed_bench.py large --threads 4

Expects bin/base (pinned dev) and bin/trial (opt-in experiment).
Requires Python 3.11+, GCC and Linux. No third-party Python packages.
Diagnostics on warmups only. Times include process creation through CLI exit.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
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
RESULTS = Path("results")
BINS = ["bin/base", "bin/trial"]
MAIN = "dev t100 d100 f100 ctl50 ctl100 off"
SMALL = "dev t40 d40 f40 ctl20 ctl40"
SCALE = "dev t100 d100 f100 ctl50"
TUNE_SEED, EVAL_SEED = 26122517, 26122641

# (input type, DB letters, queries, seed/length, modes) on one host.
CASES = {
    "adjust": [("short",400_000,2000,TUNE_SEED, MAIN+" g100 t40 d40 f40 g40")],
    "holdout": [("short",50_000_000,2000,EVAL_SEED, MAIN+" g100")],
    "pilot": [("short", 400_000, 2000, TUNE_SEED, "dev t100 d100 ctl50 ctl100 t40 d40")],
    "tune": [("short", 400_000, 2000, TUNE_SEED, MAIN + " ctl20 ctl40 t40 d40 f40"),
             ("short", 400_000, 800, TUNE_SEED, SMALL)],
    "real": [("real", 3_000_000, 1200, 100, MAIN + " ctl20 t20 ctl40 t40 d40 f40")],
    "proper": [("mixed", 1_000_000, 2000, EVAL_SEED + 100, MAIN)],
    "scaleq": [("short", 1_000_000, nq, EVAL_SEED, SCALE) for nq in [1200, 2000, 4000]],
    "scaledb": [("short", naa, 2000, EVAL_SEED, SCALE)
                for naa in [500_000, 2_000_000, 5_000_000]],
    "large": [("short", 50_000_000, 2000, EVAL_SEED, MAIN)],
    "large40": [("short", 50_000_000, 2000, EVAL_SEED, SMALL)],
    "previous": [("random", 50_000_000, 2400, 50, "dev ctl20 t20 ctl40 t40")],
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


def prepare(folder, style, target, nq, seed):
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


def settings(mode, kib):
    if mode in ("dev", "off"):
        return {}
    match = re.fullmatch(r"(ctl|t|d|f|g)(20|40|50|60|100)", mode)
    if match is None:
        raise ValueError(f"Unknown mode {mode}")
    label, width = match.groups()
    opts = dict(LOSAT_X_BPQBLOCK=str(int(width)*1000),
                LOSAT_X_BPLKPAHEAD="0", LOSAT_X_BPLK16="1")
    if label != "ctl":
        batches = {"20": 1, "40": 2, "50": 1, "60": 3, "100": 5}[width]
        opts.update(LOSAT_TILE_BATCHES=str(batches), LOSAT_TILE_KIB=str(kib))
    if label in ("d", "f", "g"):
        opts["LOSAT_SEED_MODE"] = {"d": "direct", "f": "buffer", "g":"dense"}[label]
    return opts


def first_diff(a, b):
    if a == b:
        return None
    at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return dict(pos=at, dev=repr(a[at:at+120]), trial=repr(b[at:at+120]))


def measured(cmd, opts, warm):
    out = Path(cmd[-1])
    out.unlink(missing_ok=True)
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("LOSAT_") and k != "BATCH_SIZE"}
    env.update(opts)
    if warm and cmd[0] == BINS[1]:
        env["LOSAT_TILE_STATS"] = "1"
    meter = Path("meter.txt")
    meter.unlink(missing_ok=True)
    status = sp.run(["./meter", *cmd], env=env, capture_output=True)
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


def workload(args, spec, index, log, samples):
    style, target, nq, seed, default = spec
    modes = args.modes or default.split()
    if modes[0] != "dev":
        modes = ["dev", *modes]
    label = f"{args.case}-{index}"
    folder = Path("seed-data") / label
    info = prepare(folder, style, target, nq, seed)
    log("input", **info)
    make = [BINS[0], "makeblastdb", "-in", str(folder / "db.fa"),
            "-dbtype", "prot", "-out", str(folder / "prot")]
    start = time.monotonic()
    sp.run(make, check=True)
    log("build", cmd=make, elapsed=time.monotonic()-start)
    # x_db_cut: sequence bytes per four blocks/thread, capped at 96 KiB
    # by x_db_keep. Tiles choose KiB (round to the nearest KiB). Previous
    # controls retain the original 64 KiB setting to reproduce that trial.
    seq_bytes = info["naa"] + info["nseq"] + 1
    cut = max(4096, min(98304, seq_bytes // (4*args.threads))) if args.threads > 1 else 98304
    kib = 64 if args.case == "previous" else round(cut / 1024)
    cfg = {m: settings(m, kib) for m in modes}
    search = ["blastp", "-db", str(folder / "prot"), "-query", str(folder / "q.fa"),
              "-num_threads", str(args.threads), "-outfmt", "6", "-out", str(folder / "out")]
    log("plan", options=cfg, argv=search, approx_dev_block_bytes=cut,
        valid_starts_per_pass=info["naa"]-2*info["nseq"])
    reference = None
    retained = {m: [] for m in modes}
    errors = []
    def run(mode, rep, order):
        nonlocal reference
        warm = rep == 0
        argv = [BINS[0] if mode == "dev" else BINS[1], *search]
        result, stats = measured(argv, cfg[mode], warm)
        data, stdout, stderr, rc = result
        if reference is None:
            reference = result
        if warm:
            (RESULTS / f"{label}-{mode}.stderr").write_bytes(stderr)
            traces = stderr.decode(errors="replace").splitlines()
            tiles = [s for s in traces if s.startswith("[TILES]")]
            parts = [int(p) for line in tiles for p in re.findall(r"\bparts=(\d+)", line)]
            active = True
            if "LOSAT_TILE_BATCHES" in cfg[mode]:
                active = max(parts, default=0) >= 2
            if "LOSAT_SEED_MODE" in cfg[mode]:
                tag = "mode=" + cfg[mode]["LOSAT_SEED_MODE"]
                active &= any(s.startswith("[SEED]") and tag in s for s in traces)
            if not active:
                errors.append(f"route:{mode}")
            log("trace", mode=mode, parts=parts, active=active, lines=traces)
        # Diagnostics are in warmup stderr only. All retained runs compare
        # each byte of the raw file, stdout, stderr, and exit status to dev.
        ok = (stats["file"] and rc == reference[3] == 0 and
              data == reference[0] and stdout == reference[1] and (warm or stderr == reference[2]))
        if not ok:
            errors.append(f"mismatch:{mode}/{rep}")
            log("difference", mode=mode, rep=rep, file=first_diff(reference[0], data),
                stdout=first_diff(reference[1], stdout), stderr=first_diff(reference[2], stderr),
                dev_rc=reference[3], rc=rc)
        if not warm and min(stats["anon"], stats["n"]) <= 0:
            errors.append(f"meter:{mode}/{rep}")
        item = dict(mode=mode, rep=rep, order=order, threads=args.threads,
                    naa=info["naa"], nq=info["nq"], qaa=info["qaa"], ok=ok, **stats)
        log("sample", **item)
        samples(item)
        if not warm:
            retained[mode].append(stats)
        if rc:
            raise RuntimeError((argv, stderr[-1500:]))

    for rep in range(args.reps+1):
        shift = rep % len(modes)
        current = modes[shift:] + modes[:shift]
        if rep and rep % 2 == 0:
            current.reverse()
        for order, mode in enumerate(current):
            run(mode, rep, order)

    # A tied D/E or D/F comparison gets two more paired observations.
    # Retain all samples and record why the extra rounds were scheduled.
    def mid(m):
        return median(row["wall"] for row in retained[m])
    if not errors and args.reps == 3 and args.extra:
        tied = set()
        for m in modes:
            other = "t"+m[1:]
            if m.startswith(("d", "f","g")) and other in retained and abs(mid(m)/mid(other)-1) <= .02:
                tied.update((other, m))
        if tied:
            log("near_tie", modes=sorted(tied), relative_threshold=.02, extra_rounds=2)
            for rep in [4, 5]:
                for order, m in enumerate(sorted(tied, reverse=rep == 5)):
                    run(m, rep, order)
    for mode, rows in retained.items():
        metrics = {}
        for k in ("wall", "rss", "anon", "cpu", "inputs", "minflt", "majflt"):
            if k in rows[0]:
                values = [row[k] for row in rows]
                metrics[k] = [min(values), median(values), max(values)]
        log("summary", mode=mode, n=len(rows), metrics=metrics)
    log("end", errors=errors)
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=list(CASES))
    parser.add_argument("--threads", type=int, default=int(os.environ.get("SEED_THREADS", "4")))
    parser.add_argument("--reps", type=int, default=int(os.environ.get("SEED_REPS", "3")))
    parser.add_argument("--modes", nargs="+", default=os.environ.get("SEED_MODES", "").split())
    parser.add_argument("--extra", action=argparse.BooleanOptionalAction,
                        default=os.environ.get("SEED_EXTRA", "1") != "0")
    args = parser.parse_args()
    if min(args.threads, args.reps) < 1:
        parser.error("positive threads and reps required")
    sp.run(["gcc", "-Wall", "-O2", str(ROOT / "tile_meter.c"), "-o", "meter"], check=True)
    RESULTS.mkdir(exist_ok=True)
    errors = []
    with (RESULTS / f"{args.case}.jsonl").open("w", buffering=1) as raw, \
            (RESULTS / f"{args.case}.csv").open("w", newline="", buffering=1) as out:
        writer = None
        for index, spec in enumerate(CASES[args.case]):
            common = dict(case=args.case, index=index)
            def log(kind, **item):
                line = json.dumps(dict(**common, kind=kind, **item), separators=(",", ":"))
                print(line, file=raw)
                print("SEEDJSON " + line, flush=True)
            def samples(item):
                nonlocal writer
                row = {**common, **item}
                if writer is None:
                    writer = csv.DictWriter(out, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
            log("env", python=sys.version.split()[0], cli=sys.argv,
                sha256={b: tile_inputs.sha(Path(b)) for b in BINS}, options=vars(args))
            errors.extend(workload(args, spec, index, log, samples))
    if errors:
        raise SystemExit(str(errors))


if __name__ == "__main__":
    main()
