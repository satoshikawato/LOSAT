#!/usr/bin/env python3
"""cb3.py W OUT PART ART: LOSAT_X_CLUTBLOCK's NEON lister on one arm64 core; ART holds bin-*/losat-*."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
K = "LOSAT_X_CLUTBLOCK"
ARMS = {"dev": ("dev", {}), "null": ("nul", {}), "head": ("head", {}), "off": ("head", {K: "0"}), "v1": ("v1", {})}
T, B = "tblastn -task tblastn-fast -query {} -db {} -outfmt 6", "blastx -task blastx-fast -query {}.fna -db all -outfmt 6"
CASES = {"tbn": {"tbnfast1": T.format("sc1.faa", "fly"), "tbnfast4": T.format("sc4.faa", "fly"), "tbnfast40": T.format("sc40.faa", "fly"), "tbnfast40-ec": T.format("sc40.faa", "EDL933"),
    "tbn-w6": "tblastn -word_size 6 -threshold 21 -query sc4.faa -db fly -outfmt 6", "tbn-w7": "tblastn -word_size 7 -threshold 21 -query sc4.faa -db fly -outfmt 6"},
  "bx": {"bxfast300": B.format("bx300"), "bxfast5": B.format("bx5"), "bxfast10k": B.format("bx10k"), "bxfast50k": B.format("bx50k")}}
def main(w, out, part, art):
    t = bench.tmp(w)
    for a in ("dev", "nul", "head", "v1"): shutil.copy(art/("bin-dev" if a == "nul" else f"bin-{a}")/("losat-dev" if a == "nul" else f"losat-{a}"), t/f"losat-{a}")
    names = list(ARMS)
    for case, cmd in CASES[part].items():
        def one(a, more=()): return bench.run([str(t/f"losat-{ARMS[a][0]}"), *cmd.split()], {**bench.base_env(), **ARMS[a][1], **dict(more)}, w)
        for a in ("dev", "head", "off"): print("PATH", case, a, [l for l in one(a, {"LOSAT_X_STATS": "1"})[1].splitlines() if "CLUTBLOCK" in l], flush=True)
        got = {a: [] for a in names}
        first = one("dev")[0]["wall"]; rounds = max(5, min(20, int(50/(5*first))))
        for r in range(rounds):
            k = r % 5; order = names[k:]+names[:k]
            if r // 5 % 2: order.reverse()
            for a in order: got[a].append(one(a)[0])
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for a in names[1:]:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["dev"]), 3))
            for key in ("wall", "cyc", "ins", "rss"):
                rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"])]
                line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
a = sys.argv[1:]; Path(a[1]).mkdir(exist_ok=True)
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], Path(a[3]).resolve())
