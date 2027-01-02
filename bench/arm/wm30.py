#!/usr/bin/env python3
"""wm30.py DEV.wasm HEAD.wasm: tblastx and tblastn in WebAssembly, this branch against dev (a second dev arm for the spread), one core"""
import hashlib, os, statistics, subprocess, sys, time
D, H = sys.argv[1:3]; F = "tests/fasta/"
def read(p): return "".join(l.strip() for l in open(p) if l[0] != ">")
seq, e = read(F+"MG1655.fna"), read(F+"EDL933.fna")
def cut(n, s, parts): open(f"/tmp/{n}.fna", "w").write("".join(f">{n}_{a}\n{s[a:a+k]}\n" for a, k in parts))
cut("q300", seq, [(336000, 300)]); cut("q1k5", seq, [(336000, 1500)]); cut("q5", seq, [(336000+700000*i, 1500) for i in range(5)]); cut("q200k", seq, [(1000000, 200000)]); cut("s500k", e, [(1000000, 500000)])
ARMS = {"dev": D, "null": D, "head": H}; env = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")}
def one(q, s, arm):
    t = time.monotonic()
    subprocess.run(["taskset", "-c", "1", "node", "tests/run_losat_wasi_threads.js", ARMS[arm], "tblastx", "-query", f"/tmp/{q}.fna", "-subject", s, "-outfmt", "6", "-num_threads", "1", "-out", "/tmp/w.out"], env=env, check=True)
    return time.monotonic()-t, hashlib.sha256(open("/tmp/w.out", "rb").read()).hexdigest()[:16]
for q, s in (("q300", F+"EDL933.fna"), ("q1k5", F+"EDL933.fna"), ("q5", F+"EDL933.fna"), ("q200k", "/tmp/s500k.fna")):
    one(q, s, "head"); got = {a: [] for a in ARMS}; names = list(ARMS)
    for r in range(18):
        k = r % 3; o = names[k:]+names[:k]
        for a in (o if r//3 % 2 == 0 else o[::-1]): got[a].append(one(q, s, a))
    same = len({x[1] for v in got.values() for x in v}) == 1
    for a in ("null", "head"):
        rat = [x[0]/y[0] for x, y in zip(got[a], got["dev"])]
        print("WM", q, a, "dev_s", round(statistics.median(y[0] for y in got["dev"]), 3), "x", round(statistics.median(rat), 4), [round(min(rat), 3), round(max(rat), 3)], "same" if same else "DIFFERS", flush=True)
