#!/usr/bin/env python3
"""The inputs of tests/blastn_diag_history.rs: `query.fa` (20 hit-dense queries) and `db.fa` (two
subjects, `s1` and `s2`). Each query is a mutated copy of one random 320-letter template, cut or
padded to 255 letters, so every query starts 256 letters after the one before it in the batch's
concatenation (both strands) and the copies' diagonals on one subject copy fall in one bucket of
megablast's diagonal hash (512 buckets, bucket = diagonal mod 512). Each subject is 100 mutated
copies of the template, each after 30-120 random letters. Python's `random` with seed 1; run
`python3 gen.py 1 <dir>` to write the files again (the files here are its output).
usage: gen.py SEED OUTDIR"""
import os
import random
import sys


def mutate(rng, s, sub, indel):
    out = []
    for c in s:
        r = rng.random()
        if r < indel / 2:
            continue
        if r < indel:
            out.append(rng.choice("ACGT"))
        out.append(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < sub else c)
    return "".join(out)


def wrap(s, w=80):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w))


def rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def main():
    seed, outdir = int(sys.argv[1]), sys.argv[2]
    qlen, nq, ncopy = 255, 20, 100
    rng = random.Random(seed)
    t = rand(rng, 320)
    queries = []
    for i in range(nq):
        q = mutate(rng, t, 0.06, 0.01)[:qlen]
        queries.append((f"q{i}", q + rand(rng, qlen - len(q))))

    def subject():
        return "".join(rand(rng, rng.randint(30, 120)) + mutate(rng, t, 0.03, 0.005)
                       for _ in range(ncopy))

    s1, s2 = subject(), subject()
    with open(os.path.join(outdir, "query.fa"), "w") as f:
        for n, q in queries:
            f.write(f">{n}\n{wrap(q)}\n")
    with open(os.path.join(outdir, "db.fa"), "w") as f:
        for sid, s in (("s1", s1), ("s2", s2)):
            f.write(f">{sid}\n{wrap(s)}\n")


if __name__ == "__main__":
    main()
