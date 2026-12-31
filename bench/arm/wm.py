#!/usr/bin/env python3
"""wm.py KIND CMD...: megablast with LOSAT_X_GREEDYROWFUSE on and off, one core, 12 rounds, orders turned"""
import hashlib, json, os, resource, statistics, subprocess, sys, time
kind, cmd = sys.argv[1], sys.argv[2:]
F = "tests/fasta/"
CASES = {"mega": ["Sakai.fna", "MG1655.fna", "6"], "mega0": ["Sakai.fna", "EDL933.fna", "0"]}
ARMS = {"on": {}, "null": {}, "off": {"LOSAT_X_GREEDYROWFUSE": "0"}}
env0 = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")}
def one(case, arm):
    q, s, f = CASES[case]; out = f"/tmp/{kind}.out"
    a = resource.getrusage(resource.RUSAGE_CHILDREN); t = time.monotonic()
    subprocess.run(["taskset", "-c", "1", *cmd, "blastn", "-task", "megablast", "-query", F+q, "-subject", F+s, "-outfmt", f, "-num_threads", "1", "-out", out], env={**env0, **ARMS[arm]}, check=True)
    w = time.monotonic()-t; b = resource.getrusage(resource.RUSAGE_CHILDREN)
    return w, b.ru_utime-a.ru_utime, hashlib.sha256(open(out, "rb").read()).hexdigest()[:16]
for case in CASES:
    one(case, "on"); got = {a: [] for a in ARMS}; names = list(ARMS)
    for r in range(12):
        k = r % 3; o = names[k:]+names[:k]
        for a in (o if r//3 % 2 == 0 else o[::-1]): got[a].append(one(case, a))
    same = len({x[2] for v in got.values() for x in v}) == 1
    for a in ("on", "null"):
        for i, n in ((0, "wall"), (1, "user")):
            rat = [x[i]/y[i] for x, y in zip(got[a], got["off"])]
            print("WM", kind, case, a, n, "off_s", round(statistics.median(y[i] for y in got["off"]), 3), "x", round(statistics.median(rat), 4), [round(min(rat), 3), round(max(rat), 3)], "same" if same else "DIFFERS", flush=True)
