#!/usr/bin/env python3
"""cp29.py W OUT CASE ART: tblastx, every table of 3-letter words on presence bytes (ARM-14B): flat = as measured in cp28, run = long chains eight hits a step, head = and a stopped block resumed; ART holds losat-{dev,flat,run,head}."""
import hashlib, json, shutil, statistics, subprocess, sys, time
from pathlib import Path
import bench, platform
PERF = ["perf", "stat", "-x,", "-e", "cycles:u,instructions:u", "-o"] if platform.machine() == "aarch64" else []
ARMS = {"dev": ("dev", {}), "null": ("nul", {}), "flat": ("flat", {}), "run": ("run", {}), "head": ("head", {})}
AP = ("AP027131.fasta", "AP027133.fasta")
CASES = {"sk1m": ("sakai.fna", "e1m.fna", 10, "4"), "edsk": ("e4m.fna", "s500k.fna", 15, "4"), "e900k1": ("e900k.fna", "s500k.fna", 15, "1"), "e2m1": ("e2m.fna", "s500k.fna", 10, "1"), "ap": (*AP, 20, "1"), "ap4": (*AP, 15, "1"), "q5": ("bx5.fna", "EDL933.fna", 30, "1"), "q50": ("q50.fna", "EDL933.fna", 20, "1"), "q300": ("bx300.fna", "EDL933.fna", 40, "1")}
def run(cmd, env, w, t, n):
    out, stat, mem = t/"run.out", t/"run.stat", t/"run.rss"
    full = ["taskset", "-c", "0-3", *PERF, *([str(stat)] if PERF else []), "/usr/bin/time", "-q", "-f", "%M", "-o", str(mem), *cmd, "-num_threads", n, "-out", str(out)]
    a = time.monotonic(); p = subprocess.run(full, cwd=w, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE); wall = time.monotonic()-a
    if p.returncode: raise SystemExit(f"rc {p.returncode}: {full}\n{p.stderr.decode()[-2000:]}")
    c = {f[2].split(":")[0]: int(f[0]) for f in (l.split(",") for l in (stat.read_text().splitlines() if PERF else [])) if len(f) > 2 and f[0].isdigit()}
    b = out.read_bytes()
    return dict(wall=wall, rss=int(mem.read_text()), cyc=c.get("cycles", 1), ins=c.get("instructions", 1), sha=hashlib.sha256(b).hexdigest(), lines=b.count(b"\n")), p.stderr.decode(errors="replace")
def main(w, out, case, art):
    q, s, rounds, n_thr = CASES[case]; t = bench.tmp(w); g = next(bench.fasta(Path("LOSAT/tests/fasta/Sakai.fna")))[1]; e = next(bench.fasta(Path("LOSAT/tests/fasta/EDL933.fna")))[1]
    for n, x in (("sakai", g), ("e1m", e[1000000:2000000]), ("e300k", e[1000000:1300000]), ("e4m", e[500000:5300000]), ("s500k", g[2000000:2500000]), ("e900k", e[1000000:1900000]), ("e2m", e[1000000:3000000]), ("EDL933", e)):
        p = t/n; bench.write(p, [(n, x)]); p.replace(w/f"{n}.fna")
    bench.write(w/"q50.fna", [(f"q50_{i}", g[100000 + 25000*i:101000 + 25000*i]) for i in range(50)])
    for a in ("dev", "nul", "flat", "run", "head"): shutil.copy(art/("losat-dev" if a == "nul" else f"losat-{a}"), t/f"losat-{a}")
    cmd = f"tblastx -query {q} -subject {s} -outfmt 6{' -query_gencode 4 -db_gencode 4' if case == 'ap4' else ''}".split(); names = list(ARMS)
    def one(a, more=()): return run([str(t/f"losat-{ARMS[a][0]}"), *cmd], {**bench.base_env(), **ARMS[a][1], **dict(more)}, w, t, n_thr)
    for a in ("dev", "head"):   # which path ran; warms the page cache
        r = t/"reach"; shutil.rmtree(r, ignore_errors=True); r.mkdir(); one(a, {"LOSAT_X_REACH": str(r)})
        print("PATH", case, a, sorted({l for f in r.iterdir() for l in f.read_text().splitlines() if any(k in l for k in ("QSLICE", "TBXPREFETCH", "EXTBATCH", "PAIRPAR", "SCANBYTE"))}), flush=True)
    got = {a: [] for a in names}
    for r in range(rounds):
        k = r % len(names); order = names[k:]+names[:k]
        if r % 2: order.reverse()
        for a in order: got[a].append(one(a)[0])
    same = len({m["sha"] for ms in got.values() for m in ms}) == 1
    for a in names[1:]:
        line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["dev"]), 3))
        for key in ("wall", "cyc", "ins", "rss"):
            rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"])]
            line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
        print("SUM", json.dumps(line), flush=True)
    (out/f"qs-{case}.json").write_text(json.dumps(got))
a = sys.argv[1:]; Path(a[1]).mkdir(exist_ok=True)
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], Path(a[3]).resolve())
