#!/usr/bin/env python3
"""cp20.py W OUT PART DEV HEAD: LOSAT_X_TBXCELLCOPY in the branch-free scan of a full backbone (ARM-14C), the product code against dev, one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
SWITCH = "LOSAT_X_TBXCELLCOPY"
TX = "tblastx -query {q}.fna -db {d} -outfmt 6"; TN = "tblastn -query {q}.faa -db {d} -outfmt 6"; BX = "blastx -query {q}.fna -db all -outfmt 6"
W = " -word_size {}".format
PARTS = {"tnw": (11, {"tnw4": TN.format(q="sc1", d="fly") + W(4), "tnw4q16": TN.format(q="sc16", d="EDL933") + W(4), "tnw2": TN.format(q="sc1", d="EDL933") + W(2)}),
         "bxw": (11, {"bxw4": BX.format(q="bx1k5") + W(4), "bxw4q5": BX.format(q="bx5") + W(4), "bxw2": BX.format(q="bx300") + W(2), "bxw4s": BX.format(q="bx300") + W(4)}),
         "tx3": (11, {"tbxec": TX.format(q="bx1k5", d="EDL933"), "tbxec300": TX.format(q="bx300", d="EDL933"), "tbxec5": TX.format(q="bx5", d="EDL933"), "tbxec10k": TX.format(q="bx10k", d="EDL933")}),
         "txf": (5, {"tbxfly": TX.format(q="bx1k5", d="fly"), "tbxfly300": TX.format(q="bx300", d="fly")}),
         "tx24": (9, {"ec4": TX.format(q="bx1k5", d="EDL933") + W(4), "ec4s": TX.format(q="bx300", d="EDL933") + W(4), "ec4q5": TX.format(q="bx5", d="EDL933") + W(4), "ec2s": TX.format(q="bx300", d="EDL933") + W(2)})}
def main(w, out, part, dev, head):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a, b in (("dev", dev), ("nul", dev), ("new", head)): shutil.copy(b, t/f"losat-{a}")
    arms = {"base": ("dev", {}), "null": ("nul", {}), "head": ("new", {}), "off": ("new", {SWITCH: "0"})}; names = list(arms)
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
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], *(str(Path(x).resolve()) for x in a[3:5]))
