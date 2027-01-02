#!/usr/bin/env python3
"""wm3.py CMD...: tblastx of short queries in WebAssembly, LOSAT_X_TBXSCANBYTE on against =0, one core"""
import hashlib, os, statistics, subprocess, sys, time
cmd = sys.argv[1:]; F = "tests/fasta/"
seq = "".join(l.strip() for l in open(F+"MG1655.fna") if l[0] != ">")
def cut(n, parts): open(f"/tmp/{n}.fna", "w").write("".join(f">{n}_{a}\n{seq[a:a+k]}\n" for a, k in parts))
cut("q300", [(336000, 300)]); cut("q1k5", [(336000, 1500)]); cut("q5", [(336000+700000*i, 1500) for i in range(5)])
ARMS = {"on": {}, "null": {}, "off": {"LOSAT_X_TBXSCANBYTE": "0"}}; env0 = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")}
def one(q, ws, arm):
    t = time.monotonic()
    subprocess.run(["taskset", "-c", "1", *cmd, "tblastx", "-query", f"/tmp/{q}.fna", "-subject", F+"EDL933.fna", "-outfmt", "6", "-word_size", ws, "-num_threads", "1", "-out", "/tmp/w.out"], env={**env0, **ARMS[arm]}, check=True)
    return time.monotonic()-t, hashlib.sha256(open("/tmp/w.out", "rb").read()).hexdigest()[:16]
for q, ws in (("q300", "3"), ("q1k5", "3"), ("q5", "3"), ("q1k5", "4")):
    one(q, ws, "on"); got = {a: [] for a in ARMS}; names = list(ARMS)
    for r in range(12):
        k = r % 3; o = names[k:]+names[:k]
        for a in (o if r//3 % 2 == 0 else o[::-1]): got[a].append(one(q, ws, a))
    same = len({x[1] for v in got.values() for x in v}) == 1
    for a in ("on", "null"):
        rat = [x[0]/y[0] for x, y in zip(got[a], got["off"])]
        print("WM", q, "w"+ws, a, "off_s", round(statistics.median(y[0] for y in got["off"]), 3), "x", round(statistics.median(rat), 4), [round(min(rat), 3), round(max(rat), 3)], "same" if same else "DIFFERS", flush=True)
