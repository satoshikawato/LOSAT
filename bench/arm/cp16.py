#!/usr/bin/env python3
"""cp16.py W OUT PART DEV OLD HEAD: #2714 with the word loop of 2 to 4 letters as one counted loop (old = 1c4872b5), one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
T = "tblastx -query {q}.fna -db {d} -outfmt 6"; W4 = T + " -word_size 4"
BX = "blastx -query {q}.fna -db all -outfmt 6"; TN = "tblastn -query sc{n}.faa -db {d} -outfmt 6"; BP = "blastp -query {q}.faa -db all -outfmt 6"
PARTS = {"ec": (11, {"tbxec": T.format(q="bx1k5", d="EDL933"), "tbxec300": T.format(q="bx300", d="EDL933"), "tbxec5": T.format(q="bx5", d="EDL933"),
                     "w4ec": W4.format(q="bx1k5", d="EDL933"), "w4ec300": W4.format(q="bx300", d="EDL933"), "w4ec5": W4.format(q="bx5", d="EDL933"), "w2ec300": T.format(q="bx300", d="EDL933") + " -word_size 2"}),
         "fly": (5, {"tbxfly": T.format(q="bx1k5", d="fly"), "tbxfly300": T.format(q="bx300", d="fly"), "w4fly300": W4.format(q="bx300", d="fly")}),
         "fly5": (5, {"tbxfly5": T.format(q="bx5", d="fly"), "w4fly": W4.format(q="bx1k5", d="fly")}),
         "bp": (11, {"bpshort1": BP.format(q="pep1") + " -task blastp-short", "bpshort10": BP.format(q="pep10") + " -task blastp-short", "bpw2": BP.format(q="sc4") + " -word_size 2", "bpw4": BP.format(q="sc4") + " -word_size 4"}),
         "bx": (7, {"bxw4": BX.format(q="bx1k5") + " -word_size 4", "bxw4q5": BX.format(q="bx5") + " -word_size 4", "bxw2": BX.format(q="bx300") + " -word_size 2"}),
         "tbn": (21, {"tnw4": TN.format(n=1, d="fly") + " -word_size 4", "tnw4q16": TN.format(n=16, d="EDL933") + " -word_size 4", "tnw2": TN.format(n=1, d="EDL933") + " -word_size 2"})}
def peptides(w):
    recs = list(bench.fasta(w/"sc16.faa"))
    bench.write(w/"pep1.faa", [("p0", recs[0][1][50:65])]); bench.write(w/"pep10.faa", [(f"p{i}", r[1][50:65]) for i, r in enumerate(recs[:10])])
def main(w, out, part, dev, old, head):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []; peptides(w)
    for a, b in (("dev", dev), ("nul", dev), ("old", old), ("new", head)): shutil.copy(b, t/f"losat-{a}")
    arms = {"dev": ("dev", {}), "head": ("new", {}), "off": ("new", {"LOSAT_X_TBXCELLCOPY": "0"}), "old": ("old", {}), "null": ("nul", {})}
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, more={}): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **more}, w)
        for a in ("head", "off"):
            _, err = one(a, {"LOSAT_X_STATS": "1"}); print("PATH", case, a, [l for l in err.splitlines() if "CELLCOPY" in l], flush=True)
        got = {a: [] for a in names}
        for r in range(rounds):
            k = r % len(names); order = names[k:] + names[:k]
            if r // len(names) % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        print("RSSKB", case, {a: statistics.median(m["rss"] for m in got[a]) for a in names}, flush=True)
        for a in names[1:]:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["dev"]), 3))
            for key in ("wall", "cyc", "ins", "rss"):
                rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"]) if m[key] and b[key]]
                if rat: line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
    (out/f"cp-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], *(str(Path(x).resolve()) for x in a[3:6]))
