#!/usr/bin/env python3
"""cp32.py W OUT PART ART: the final code of ARM-14B against dev and a second dev arm."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
TX = "tblastx -query {q}.fna -db {d} -outfmt 6"; TN = "tblastn -query {q}.faa -db {d} -outfmt 6"; BX = "blastx -query {q}.fna -db all -outfmt 6"
AP = "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"; LONG = "tblastx -query {q}.fna -subject {s}.fna -outfmt 6".format
PARTS = {"tn1": (21, {"tbn1": TN.format(q="sc1", d="fly"), "ecoli1": TN.format(q="sc1", d="EDL933"), "ecoli40": TN.format(q="sc40", d="EDL933")}),
         "tn": (11, {"tbn4": TN.format(q="sc4", d="fly"), "tbn16": TN.format(q="sc16", d="fly")}),
         "tnm": (5, {"tbn64": TN.format(q="sc64", d="fly")}),
         "bx": (21, {k: BX.format(q=k) for k in ("bx300", "bx1k5", "bx5", "bx10k")}),
         "ec": (15, {"t300": TX.format(q="bx300", d="EDL933"), "t1k5": TX.format(q="bx1k5", d="EDL933"), "t5": TX.format(q="bx5", d="EDL933"), "t10k": TX.format(q="bx10k", d="EDL933"), "w4": TX.format(q="bx1k5", d="EDL933") + " -word_size 4"}),
         "fly": (7, {"f300": TX.format(q="bx300", d="fly"), "f1k5": TX.format(q="bx1k5", d="fly"), "f5": TX.format(q="bx5", d="fly")}),
         "many": (11, {"q10k1": TX.format(q="q10k1", d="EDL933"), "q50": TX.format(q="q50", d="EDL933"), "q200s": TX.format(q="q200s", d="EDL933"), "q30k": TX.format(q="q30k", d="EDL933")}),
         "ap": (15, {"ap": AP, "ap4": AP + " -query_gencode 4 -db_gencode 4"}),
         "aped": (11, {"aped": TX.format(q="ap31", d="EDL933")}),
         "e2m": (11, {"e2m": LONG(q="e2m", s="s500k"), "e900k": LONG(q="e900k", s="s500k")}),
         "sk": (9, {"sk1m": LONG(q="sakai", s="e1m")}),
         "ed": (11, {"edsk": LONG(q="e4m", s="s500k")})}
def main(w, out, part, art):
    g, e = (next(bench.fasta(Path(f"LOSAT/tests/fasta/{n}.fna")))[1] for n in ("Sakai", "EDL933"))
    for n, x in (("s500k", g[2000000:2500000]), ("e900k", e[1000000:1900000]), ("e2m", e[1000000:3000000]), ("e1m", e[1000000:2000000]), ("e4m", e[500000:5300000]), ("sakai", g), ("ap31", next(bench.fasta(w/"AP027131.fasta"))[1]), ("q30k", g[100000:130000])): bench.write(w/f"{n}.fna", [(n, x)])
    for n, m, k in (("q50", 50, 1000), ("q200s", 200, 300), ("q10k1", 10, 1000)): bench.write(w/f"{n}.fna", [(f"{n}_{i}", g[100000 + 25000*i:100000 + 25000*i + k]) for i in range(m)])
    if part in ("sk", "ed"): bench.THREADS, bench.CORE = "4", "0-3"
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a in ("dev", "nul", "head"): shutil.copy(art/("losat-dev" if a == "nul" else f"losat-{a}"), t/f"losat-{a}")
    arms = {"base": ("dev", {}), "null": ("nul", {}), "head": ("head", {})}; names = list(arms)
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
