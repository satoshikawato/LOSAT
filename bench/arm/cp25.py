#!/usr/bin/env python3
"""cp25.py W OUT PART DEV HEAD PROBE: PROBE_FULL = no table of word size 3 compacted, all on presence bytes; LOSAT_X_TBXSCANBYTE on compacted tables (ARM-14B), the product code against dev, one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
SWITCH = "LOSAT_X_TBXSCANBYTE"
TX = "tblastx -query {q}.fna -db {d} -outfmt 6"; TN = "tblastn -query {q}.faa -db {d} -outfmt 6"; BX = "blastx -query {q}.fna -db all -outfmt 6"
W = " -word_size {}".format
PARTS = {"ec": (11, {"tbxec": TX.format(q="bx1k5", d="EDL933"), "tbxec300": TX.format(q="bx300", d="EDL933"), "tbxec5": TX.format(q="bx5", d="EDL933"), "tbxec10k": TX.format(q="bx10k", d="EDL933")}),
         "fly": (5, {"tbxfly": TX.format(q="bx1k5", d="fly"), "tbxfly300": TX.format(q="bx300", d="fly")}),
         "fly5": (5, {"tbxfly5": TX.format(q="bx5", d="fly")}),
         "many": (5, {"q50": TX.format(q="q50", d="EDL933"), "q200s": TX.format(q="q200s", d="EDL933")}),
         "far": (7, {"ap": "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6", "tbxec30k": TX.format(q="q30k", d="EDL933")}),
         "mix": (7, {"q20s": TX.format(q="q20s", d="EDL933"), "q10k1": TX.format(q="q10k1", d="EDL933"), "q20st4": TX.format(q="q20s", d="EDL933") + " -num_threads 4"}),
         "ap4": (7, {"ap4": "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6 -query_gencode 4 -db_gencode 4", "aped": TX.format(q="ap31", d="EDL933")}),
         "oth": (9, {"tbn16ec": TN.format(q="sc16", d="EDL933"), "tbn1ec": TN.format(q="sc1", d="EDL933"), "bx1k5": BX.format(q="bx1k5"), "tbx4": TX.format(q="bx1k5", d="EDL933") + W(4)})}
def queries(w):
    shutil.copy(w/"AP027131.fasta", w/"ap31.fna")
    """fragments of Sakai: 50 of 1,000 bases, 200 of 300, one of 30,000"""
    g = next(bench.fasta(w/"Sakai.fna"))[1].upper()
    for name, n, k in (("q50", 50, 1000), ("q200s", 200, 300), ("q30k", 1, 30000), ("q20s", 20, 300), ("q10k1", 10, 1000)):
        bench.write(w/f"{name}.fna", [(f"{name}_{i}", g[100000 + 25000*i:100000 + 25000*i + k]) for i in range(n)])
def main(w, out, part, dev, head, probe):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []; queries(w)
    for a, b in (("dev", dev), ("nul", dev), ("new", head), ("prb", probe)): shutil.copy(b, t/f"losat-{a}")
    arms = {"base": ("dev", {}), "null": ("nul", {}), "head": ("new", {}), "all": ("prb", {"PROBE_ALL": "1"}), "full": ("prb", {"PROBE_FULL": "1"})}; names = list(arms)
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
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], *(str(Path(x).resolve()) for x in a[3:6]))
