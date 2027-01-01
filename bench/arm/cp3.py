#!/usr/bin/env python3
"""cp3.py W OUT PART DEV HEAD PROBE: LOSAT_X_TBXCELLMAP (ARM-13), the product code, one core. f7 = the probe's form 7."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
T = "tblastx -query {q}.fna -db {d} -outfmt 6"; W4 = T + " -word_size 4"
PARTS = {"small": (15, {"tbxec": T.format(q="bx1k5", d="EDL933"), "tbxec300": T.format(q="bx300", d="EDL933"), "tbxec5": T.format(q="bx5", d="EDL933")}),
         "fly": (5, {"tbxfly": T.format(q="bx1k5", d="fly")}), "fly300": (7, {"tbxfly300": T.format(q="bx300", d="fly")}), "fly5": (5, {"tbxfly5": T.format(q="bx5", d="fly")}),
         "w4": (7, {"w4ec": W4.format(q="bx1k5", d="EDL933"), "w4ec300": W4.format(q="bx300", d="EDL933"), "w4ec5": W4.format(q="bx5", d="EDL933"), "w2ec300": T.format(q="bx300", d="EDL933") + " -word_size 2"}),
         "w4fly": (5, {"w4fly": W4.format(q="bx1k5", d="fly")}), "w4fly5": (3, {"w4fly5": W4.format(q="bx5", d="fly")})}
def main(w, out, part, dev, head, probe):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a, b in (("dev", dev), ("nul", dev), ("new", head), ("prb", probe)): shutil.copy(b, t/f"losat-{a}")
    arms = {"dev": ("dev", {}), "null": ("nul", {}), "off": ("new", {"LOSAT_X_TBXCELLMAP": "0"}), "head": ("new", {}), "f7": ("prb", {"LOSAT_PROBE_COMPACT": "7"})}
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, more={}): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **more}, w)
        for a in ("off", "head"):
            _, err = one(a, {"LOSAT_X_STATS": "1"}); print("PATH", case, a, [l for l in err.splitlines() if "CELLMAP" in l], flush=True)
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
