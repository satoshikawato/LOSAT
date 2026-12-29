#!/usr/bin/env python3
"""kern.py W OUT GROUP ROUNDS DEV PROBE: 128-bit kernels on aarch64, one build with switches, one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
OFF = {X+"BXCROSS128": "0", X+"BPCELL128": "0", X+"BPGAP128": "0"}
def on(*k, **more): return {**{a: b for a, b in OFF.items() if a[len(X):] not in k}, **{X+a: b for a, b in more.items()}}
P = bench.PROF
G = {
  "bp1": ({"blastp1": P["blastp"]["blastp1"]}, "bp"),
  "bp100": ({"blastp100": P["blastp"]["blastp100"]}, "bp"),
  "bpfast": ({"blastpfast100": P["blastp"]["blastpfast100"]}, "bp"),
  "weak": ({"ec100xsc-e5": "blastp -query ec100.faa -db scp -evalue 1e-5 -outfmt 6",
            "sc64xec-e10": "blastp -query sc64.faa -db ecp -evalue 1e-10 -outfmt 6",
            "ec100xall-e5": "blastp -query ec100.faa -db all -evalue 1e-5 -outfmt 6"}, "weak"),
  "bxs": ({k: bench.BX.format(q=k) for k in ("bx300", "bx1k5", "bx5")}, "bx"),
  "bxl": ({k: bench.BX.format(q=k) for k in ("bx10k", "bx50k")}, "bx"),
}
ARMS = {
  "bp": {"off": OFF, "cell": on("BPCELL128"), "cellall": on("BPCELL128", BPMASKEDMIN="0"),
         "gap": on("BPGAP128"), "all": {}},
  "weak": {"off": OFF, "gap": on("BPGAP128"), "all": {}},
  "bx": {"off": OFF, "cross": on("BXCROSS128"), "gap": on("BPGAP128"), "all": {}},
}
def subsets(w, probe):
    """databases of one proteome each (ecp, scp) out of `all`: titles start with the proteome's letters"""
    import subprocess
    txt = subprocess.run([probe, "blastdbcmd", "-db", "all", "-entry", "all", "-outfmt", "%t %s"], cwd=w,
                         capture_output=True, check=True).stdout.decode('latin-1').replace('\xff', 'X')  # 0xff: a letter without a code, as NCBI writes it
    for k in ("ec", "sc"):
        recs = [l.split() for l in txt.splitlines() if l.startswith(k)]
        print("DB", k, len(recs), flush=True); assert len(recs) > 3000 and all(len(r) == 2 for r in recs)
        bench.write(w/f"{k}p.faa", recs)
        subprocess.run([probe, "makeblastdb", "-in", f"{k}p.faa", "-dbtype", "prot", "-out", f"{k}p"], cwd=w, check=True,
                       stdout=subprocess.DEVNULL)
def main(w, out, group, rounds, dev, probe):
    if group == "weak": subsets(w, str(Path(probe).resolve()))
    out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w)
    shutil.copy(dev, t/"losat-a"); shutil.copy(dev, t/"losat-b"); shutil.copy(probe, t/"losat-c")
    cases, kind = G[group]
    arms = {"dev": ("a", {}), "null": ("b", {}), **{k: ("c", v) for k, v in ARMS[kind].items()}}
    names = list(arms); rows = []; summ = []
    for case, cmd in cases.items():
        def one(a, extra=()):
            b, sw = arms[a]
            return bench.run([str(t/f"losat-{b}"), *cmd.split()], {**bench.base_env(), **sw, **dict(extra)}, w)
        for a in names:
            reach = t/"reach"; shutil.rmtree(reach, ignore_errors=True); reach.mkdir()
            _, err = one(a, {"LOSAT_X_STATS": "1", "LOSAT_X_REACH": str(reach)})
            lines = err.splitlines() + [l for f in reach.iterdir() for l in f.read_text().splitlines()]
            if group == "weak" and a == "gap": assert not any("BPGAP fast=0 " in l for l in lines), "BPGAP128 not reached: " + case
            print("PATH", case, a, [l[:300] for l in lines if any(k in l for k in ("128", "BPDIAG", "BXDIAG", "BXCROSS", "BPGAP", "BPMASKEDMIN"))], flush=True)
        got = {a: [] for a in names}
        for r in range(rounds):
            k = r % len(names); order = names[k:] + names[:k]
            if r // len(names) % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for ref in ("dev", "off"):
            for a in names:
                line = dict(case=case, ref=ref, arm=a, same_output=same, lines=got[a][0]["lines"])
                for key in ("wall", "cyc", "ins", "rss"):
                    rat = [m[key]/b[key] for m, b in zip(got[a], got[ref])]
                    line[key+"_x"] = round(statistics.median(rat), 4)
                    if key == "cyc": line["range"] = [round(min(rat), 4), round(max(rat), 4)]
                summ.append(line); print("SUM", json.dumps(line), flush=True)
    (out/f"kern-{group}.json").write_text(json.dumps(dict(rows=rows, summary=summ), indent=1))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], int(a[3]), a[4], a[5])
