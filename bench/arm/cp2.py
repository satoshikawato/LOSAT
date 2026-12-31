#!/usr/bin/env python3
"""cp.py W OUT PART BIN: the compacted table's scan forms (ARM-13), one build, one core."""
import json, shutil, statistics, subprocess, sys
from pathlib import Path
import bench
V = "LOSAT_PROBE_COMPACT"
FORMS = (4, 5, 6, 7)
FLY = "tblastx -query {q}.fna -db fly -outfmt 6"
PARTS = {"small": (15, {"tbxec": "tblastx -query bx1k5.fna -db EDL933 -outfmt 6", "tbxec300": "tblastx -query bx300.fna -db EDL933 -outfmt 6", "tbxec5": "tblastx -query bx5.fna -db EDL933 -outfmt 6"}),
         "fly": (5, {"tbxfly": FLY.format(q="bx1k5")}), "fly300": (5, {"tbxfly300": FLY.format(q="bx300")}), "fly5": (5, {"tbxfly5": FLY.format(q="bx5")})}
def main(w, out, part, binary):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a in ("a", "b"): shutil.copy(binary, t/f"losat-{a}")
    arms = {"dev": ("a", {}), "null": ("b", {}), **{f"f{k}": ("a", {V: str(k)}) for k in FORMS}}
    names = list(arms)
    def cmdline(a, cmd): return [str(t/f"losat-{arms[a][0]}"), *cmd.split()]
    for case, cmd in cases.items():
        def one(a): return bench.run(cmdline(a, cmd), {**bench.base_env(), **arms[a][1]}, w)
        one("dev"); got = {a: [] for a in names}
        for r in range(rounds):
            k = r % len(names); order = names[k:] + names[:k]
            if r // len(names) % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for a in names[1:]:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["dev"]), 3))
            for key in ("wall", "cyc", "ins", "rss"):
                rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"]) if m[key] and b[key]]
                if rat: line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
        if bench.NO_PERF: continue
        for a in ("dev", "f5", "f6", "f7"):
            env = {**bench.base_env(), **arms[a][1]}; tail = ["-num_threads", "1", "-out", "/dev/null"]
            p = subprocess.run(["taskset", "-c", bench.CORE, "perf", "stat", "-x,", "-e", "cycles:u,instructions:u,branch-misses:u,L1-dcache-load-misses:u,stalled-cycles-frontend:u,stalled-cycles-backend:u", *cmdline(a, cmd), *tail], cwd=w, env=env, capture_output=True, text=True)
            print("STAT", case, a, [",".join(l.split(",")[:3:2]) for l in p.stderr.splitlines() if ":u" in l], flush=True)
            subprocess.run(["taskset", "-c", bench.CORE, "perf", "record", "-q", "-e", "cycles:u", "-o", str(t/"p.data"), *cmdline(a, cmd), *tail], cwd=w, env=env, check=True, stderr=subprocess.DEVNULL)
            rep = subprocess.run(["perf", "report", "-i", str(t/"p.data"), "--stdio", "--no-children", "-F", "overhead,symbol"], capture_output=True, text=True).stdout
            top = [l.strip() for l in rep.splitlines() if "%" in l][:7]; print("TOP", case, a, top, flush=True)
            sym = next((l.split("[.]")[1].strip() for l in top if "x_scan_bf" in l and "[.]" in l), None)
            if sym:
                ann = subprocess.run(["perf", "annotate", "-i", str(t/"p.data"), "--stdio", "-s", sym], capture_output=True, text=True, timeout=120).stdout
                (out/f"ann-{case}-{a}.txt").write_text(ann)
    (out/f"cp-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()))
