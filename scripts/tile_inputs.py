#!/usr/bin/env python3
"""Construct BLASTP CLI workloads from repository fixtures or random amino acids.

python3 tile_inputs.py OUTDIR {real,random} NAA NQUERIES LENGTH

'real' means fixture-derived. Keep one copy of the fixture sequences, then
reorder each protein's non-overlapping triplets for each extra copy. This
is a scaling workload, not a sample from a larger natural proteome.
"""
import argparse
import hashlib
import json
from pathlib import Path
import random
import sys

SOURCES = ("NZ_CP006932", "AP027078", "AP027131", "AP027132", "AP027133")
AA = b"ACDEFGHIKLMNPQRSTVWY"
MAP = bytes(AA[i % len(AA)] for i in range(256))
DELETE = bytes(range(240, 256))
SEED = 261226


def uniform(rng, n):
    # Discard out-of-range bytes to avoid modulo bias.
    chunk = rng.randbytes(n * 11 // 10 + 64).translate(MAP, DELETE)
    while len(chunk) < n:
        chunk += rng.randbytes(n - len(chunk) + 64).translate(MAP, DELETE)
    return chunk[:n]


def fixtures():
    base = next(p / "LOSAT/tests/fasta"
                for p in (*Path(__file__).resolve().parents, Path.cwd(), Path.cwd().parent)
                if (p / "LOSAT/tests/fasta/NZ_CP006932.faa").is_file())
    records, hashes = [], {}
    for name in SOURCES:
        raw = (base / (name + ".faa")).read_bytes()
        hashes[name] = hashlib.sha256(raw).hexdigest()
        records.extend(b"".join(r.splitlines()[1:]) for r in raw[1:].split(b"\n>"))
    if (len(records), sum(map(len, records))) != (2822, 973452):
        raise ValueError("unexpected FASTA source size")
    if any(not seq or seq.strip(AA) for seq in records):
        raise ValueError("unexpected residue in input")
    return records, hashes


def subjects(source, length):
    rng = random.Random(SEED)
    if source:
        first = next(s for s in source if len(s) >= length)
        yield first, "original"
        skipped = False
        for seq in source:
            if not skipped and seq == first:
                skipped = True
                continue
            yield seq, "original"
    else:
        first = uniform(rng, max(400, length))
        yield first, "uniform"
    yield first, "tie"
    if not source:
        while True:
            yield uniform(rng, rng.randint(120, max(580, 2 * length))), "uniform"
    records = list(source)
    while True:
        rng.shuffle(records)
        for seq in records:
            parts = [seq[i:i+3] for i in range(0, len(seq), 3)]
            rng.shuffle(parts)
            yield b"".join(parts), "reordered"


def sha(path):
    with path.open("rb") as inp:
        h=hashlib.sha256()
        while chunk:=inp.read(262144):
            h.update(chunk)
        return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("mode", choices=["real", "random"])
    for field in ("naa", "nq", "length"):
        parser.add_argument(field, type=int)
    args = parser.parse_args()
    if min(args.naa, args.nq, args.length) < 1:
        parser.error("positive sizes expected")
    args.out.mkdir(exist_ok=True, parents=True)
    db, query = args.out / "db.fa", args.out / "q.fa"
    source, hashes = fixtures() if args.mode == "real" else ([], {})
    if source and args.length > max(map(len, source)):
        parser.error("no source record long enough")
    total = eligible = 0
    origins = {}
    with db.open("wb") as out:
        for n, (seq, kind) in enumerate(subjects(source, args.length), 1):
            origins[kind] = origins.get(kind, 0) + 1
            out.write(b">s%d\n%s\n" % (n, seq))
            total += len(seq)
            eligible += len(seq) >= args.length
            if total >= args.naa:
                break

    # Select rows without replacement until exhausted, then resample.
    # The first query comes from the first subject (also the deliberate tie).
    rng = random.Random(SEED + 1)
    selected = [0]
    while len(selected) < args.nq:
        k = min(eligible, args.nq - len(selected))
        selected.extend(rng.sample(range(eligible), k))
    wanted = set(selected)
    fragments = {}
    index = 0
    with db.open("rb") as inp:
        for header in inp:
            seq = next(inp).rstrip()
            if len(seq) >= args.length:
                if index in wanted:
                    pos = rng.randrange(len(seq) - args.length + 1)
                    fragments[index] = seq[pos:pos + args.length]
                index += 1
    negatives = repeats = 0
    with query.open("wb") as out:
        for i, index in enumerate(selected, 1):
            q = fragments[index]
            if i % 31 == 0:
                q = fragments[0]
                repeats += 1
            elif i % 10 == 0:
                q = uniform(rng, args.length)
                negatives += 1
            out.write(b">q%d\n%s\n" % (i, q))
    print(json.dumps(dict(mode=args.mode, seed=SEED, python=sys.version.split()[0],
                          source_sha256=hashes, nseq=n, naa=total, origins=origins,
                          eligible=eligible, nq=args.nq, length=args.length,
                          random_controls=negatives, forced_query_repeats=repeats,
                          db_sha256=sha(db), query_sha256=sha(query)),
                     separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()

