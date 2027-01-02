#!/usr/bin/env python3
"""cp31.py W OUT PART ART: the chain copy of ARM-14B in three forms against dev, one core: head = eights behind one test, peel = one four before them, fours = four a step."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
TX = "tblastx -query {q}.fna -db {d} -outfmt 6"; TN = "tblastn -query {q}.faa -db {d} -outfmt 6"; BX = "blastx -query {q}.fna -db all -outfmt 6"
PARTS = {"tn1": (21, {"tbn1": TN.format(q="sc1", d="fly"), "ecoli1": TN.format(q="sc1", d="EDL933"), "ecoli40": TN.format(q="sc40", d="EDL933")}),
         "tn": (7, {"tbn4": TN.format(q="sc4", d="fly"), "tbn16": TN.format(q="sc16", d="fly")}),
         "tnm": (3, {"tbn64": TN.format(q="sc64", d="fly")}),
         "bx": (15, {k: BX.format(q=k) for k in ("bx300", "bx1k5", "bx5", "bx10k")}),
         "bxm": (7, {"bx50k": BX.format(q="bx50k")}),
         "ap": (10, {"ap": "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"}),
         "e2m": (8, {"e2m": "tblastx -query e2m.fna -subject s500k.fna -outfmt 6"}),
         "e900k": (12, {"e900k": "tblastx -query e900k.fna -subject s500k.fna -outfmt 6"}),
         "w4": (15, {"w4": TX.format(q="bx1k5", d="EDL933") + " -word_size 4", "t10k": TX.format(q="bx10k", d="EDL933"), "t300": TX.format(q="bx300", d="EDL933")})}
def main(w, out, part, art):
    g, e = (next(bench.fasta(Path(f"LOSAT/tests/fasta/{n}.fna")))[1] for n in ("Sakai", "EDL933"))
    for n, x in (("s500k", g[2000000:2500000]), ("e900k", e[1000000:1900000]), ("e2m", e[1000000:3000000])): bench.write(w/f"{n}.fna", [(n, x)])
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a in ("dev", "nul", "head", "peel", "fours"): shutil.copy(art/("losat-dev" if a == "nul" else f"losat-{a}"), t/f"losat-{a}")
    arms = {"base": ("dev", {}), "null": ("nul", {}), "head": ("head", {}), "peel": ("peel", {}), "fours": ("fours", {})}; names = list(arms)
    for case, cmd in cases.items():
        def one(a): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1]}, w)
        for a in names: one(a)
        got = {a: [] for a in names}
        for r in range(rounds):
            k = r % len(names); order = names[k:] + names[:k]
            if r // len(names) % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for a in names[1:]:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["base"]), 3))
            for key in ("wall", "cyc", "ins", "rss"):
                rat = [m[key]/b[key] for m, b in zip(got[a], got["base"]) if m[key] and b[key]]
                if rat: line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
    (out/f"cp-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], Path(a[3]).resolve())
