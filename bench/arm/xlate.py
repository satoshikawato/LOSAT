#!/usr/bin/env python3
"""xlate.py W OUT PART DEV PROBE: tblastn's subject translation on aarch64, one build with switches, one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
PARTS = {"one": (9, {"tbn1": bench.TB.format(n=1), "tbn4": bench.TB.format(n=4)}),
         "few": (7, {"tbn16": bench.TB.format(n=16), "ecoli1": "tblastn -query ec1.faa -db EDL933 -outfmt 6", "subj": "tblastn -query ec1.faa -subject Sakai.fna -outfmt 6"}),
         "tbx": (7, {"tbxfly": "tblastx -query bx1k5.fna -db fly -outfmt 6", "tbxec": "tblastx -query bx1k5.fna -db EDL933 -outfmt 6", "tbxsubj": "tblastx -query bx1k5.fna -subject Sakai.fna -outfmt 6"})}
def main(w, out, part, dev, probe):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a, b in (("dev", dev), ("nul", dev), ("prb", probe)): shutil.copy(b, t/f"losat-{a}")
    arms = {"dev": ("dev", {}), "null": ("nul", {}), "off": ("prb", {X+"TBNXLATE128": "0"}), "head": ("prb", {})}
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, extra=()): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **dict(extra)}, w)
        for a in names:
            _, err = one(a, {X+"STATS": "1"}); lines = [l for l in err.splitlines() if "TBNXLATESIMD" in l]
            print("PATH", case, a, lines, flush=True); assert ("codons_vector=0 " not in lines[0]) == (a == "head"), (case, a)
        got = {a: [] for a in names}
        for r in range(rounds):
            k = r % len(names); order = names[k:] + names[:k]
            if r // len(names) % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for a in names[1:]:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["dev"]), 3))
            for key in ("wall", "cyc", "ins", "rss"):
                rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"])]
                line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
        if True:  # the share of each function
            import subprocess
            for a in ("dev", "head"):
                subprocess.run(["taskset", "-c", bench.CORE, "perf", "record", "-q", "-e", "cycles:u", "-o", str(t/"p.data"), str(t/f"losat-{arms[a][0]}"), *cmd.split(), "-num_threads", "1", "-out", "/dev/null"],
                               cwd=w, env=bench.base_env(), check=True, stderr=subprocess.DEVNULL)
                rep = subprocess.run(["perf", "report", "-i", str(t/"p.data"), "--stdio", "--no-children", "-F", "overhead,symbol"], capture_output=True, text=True).stdout
                print("TOP", case, a, [l.strip() for l in rep.splitlines() if "%" in l][:9], flush=True)
    (out/f"xlate-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()), str(Path(a[4]).resolve()))
