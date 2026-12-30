#!/usr/bin/env python3
"""scan2.py W OUT PART BASE HEAD: the scan on presence bytes on aarch64 (ARM-7), one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
AP = "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"
PARTS = {"tbx": (9, {"apg4": AP + " -query_gencode 4 -db_gencode 4", "ap": AP, "tbxecoli": "tblastx -query AP027131.fasta -db EDL933 -query_gencode 4 -outfmt 6"}),
         "one": (9, {"tbn1": bench.TB.format(n=1), "tbn4": bench.TB.format(n=4), "ecoli1": "tblastn -query ec1.faa -db EDL933 -outfmt 6"}),
         "few": (7, {"tbn16": bench.TB.format(n=16), "bx1k5": bench.BX.format(q="bx1k5")}),
         "bx": (7, {"bx300": bench.BX.format(q="bx300"), "bx10k": bench.BX.format(q="bx10k"), "tbxfly": "tblastx -query bx1k5.fna -db fly -outfmt 6"})}
def main(w, out, part, dev, probe):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a, b in (("dev", dev), ("nul", dev), ("prb", probe)): shutil.copy(b, t/f"losat-{a}")
    off = {X+k: "0" for k in ("TBNSCANBYTE", "BXSCANBYTE", "TBXSCANBYTE")}  # each program reads its own
    arms = {"dev": ("dev", {}), "null": ("nul", {}), "head": ("prb", {}), "nohold": ("prb", {X+"COPYHOLD": "0"}), "off": ("prb", off)}
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, extra=()): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **dict(extra)}, w)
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
            for a in ("dev", "head", "nohold"):
                subprocess.run(["taskset", "-c", bench.CORE, "perf", "record", "-q", "-e", "cycles:u", "-o", str(t/"p.data"), "env", *[f"{k}={v}" for k, v in arms[a][1].items()], str(t/f"losat-{arms[a][0]}"), *cmd.split(), "-num_threads", "1", "-out", "/dev/null"],
                               cwd=w, env=bench.base_env(), check=True, stderr=subprocess.DEVNULL)
                rep = subprocess.run(["perf", "report", "-i", str(t/"p.data"), "--stdio", "--no-children", "-F", "overhead,symbol"], capture_output=True, text=True).stdout
                print("TOP", case, a, [l.strip() for l in rep.splitlines() if "%" in l][:9], flush=True)
    (out/f"scan-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()), str(Path(a[4]).resolve()))
