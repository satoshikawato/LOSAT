#!/usr/bin/env python3
"""cp18.py W OUT PART BIN: ARM-14 prototype, one build, its forms by SPDARM14 (bits 0-1 the long step of the two-step copy 1: 8, 2: 24, 3: 16 hits
without a branch; 4 candidates of a compacted table from presence bytes; 8 vector forms for tblastx's full tables on aarch64), one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
TX = "tblastx -query {q}.fna -db {d} -outfmt 6"; TN = "tblastn -query {q}.faa -db {d} -outfmt 6"; BX = "blastx -query {q}.fna -db all -outfmt 6"
# second form: bits 0-1 1 = short cells first, then two steps with 16 hits without a branch, 2 = the same with 8, 3 = two steps from the start (16);
# 16 = the reference loop (other word sizes) copies with x_copy_block
F = {"s16": 1, "s8": 2, "f16": 3}; C = {"s16": 5, "s8": 6, "f16": 7}; L = {"s16": 9, "f16": 11}; B = {"bf": 16}
PARTS = {"tn1": (11, F, {"tbn1": TN.format(q="sc1", d="fly"), "ecoli1": TN.format(q="sc1", d="EDL933"), "ecoli40": TN.format(q="sc40", d="EDL933")}),
         "tn": (5, F, {"tbn4": TN.format(q="sc4", d="fly"), "tbn16": TN.format(q="sc16", d="fly")}),
         "tnm": (3, F, {"tbn64": TN.format(q="sc64", d="fly")}),
         "bx": (7, F, {k: BX.format(q=k) for k in ("bx300", "bx1k5", "bx5", "bx10k")}),
         "bxm": (5, F, {"bx50k": BX.format(q="bx50k")}),
         "txc": (11, C, {"tbxec": TX.format(q="bx1k5", d="EDL933"), "tbxec300": TX.format(q="bx300", d="EDL933"), "tbxec5": TX.format(q="bx5", d="EDL933"), "tbxec10k": TX.format(q="bx10k", d="EDL933")}),
         "txf": (5, C, {"tbxfly": TX.format(q="bx1k5", d="fly"), "tbxfly300": TX.format(q="bx300", d="fly"), "tbxfly5": TX.format(q="bx5", d="fly")}),
         "txl": (5, L, {"ap": "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6", "ec50k": TX.format(q="bx50k", d="EDL933")}),
         "bf": (7, B, {"tnw4": TN.format(q="sc1", d="fly") + " -word_size 4", "tnw4q16": TN.format(q="sc16", d="EDL933") + " -word_size 4", "tnw2": TN.format(q="sc1", d="EDL933") + " -word_size 2",
                       "bxw4": BX.format(q="bx1k5") + " -word_size 4", "bxw4q5": BX.format(q="bx5") + " -word_size 4", "bxw2": BX.format(q="bx300") + " -word_size 2"})}
def main(w, out, part, binary):
    rounds, forms, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    shutil.copy(binary, t/"losat")
    arms = {"base": 0, "null": 0, **forms}; names = list(arms)
    for case, cmd in cases.items():
        def one(a): return bench.run([str(t/"losat"), *cmd.split()], {**bench.base_env(), "SPDARM14": str(arms[a])}, w)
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
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()))
