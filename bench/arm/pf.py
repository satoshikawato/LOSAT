#!/usr/bin/env python3
"""pf.py W OUT PART BASE HEAD: the cache hints on aarch64 (ARM-8), one core."""
import json, shutil, statistics, subprocess, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
AP = "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"
MB = bench.MB
OFF = {"pf0": {X+"TBXPREFETCH": "0"}, "pf2": {X+"TBXPREFETCH": "2"}, "eb0": {X+"TBXEXTBATCH": "0"}, "qs0": {X+"TBXQSLICE": "0"}}
PARTS = {
 "tbx": (7, OFF, {"ap": AP, "apg4": AP + " -query_gencode 4 -db_gencode 4", "tbxfew": "tblastx -query bx1k5.fna -db EDL933 -outfmt 6"}),
 "tbxl": (5, OFF, {"tbxecoli": "tblastx -query AP027131.fasta -db EDL933 -query_gencode 4 -outfmt 6"}),
 "mb": (15, {}, {"mega": MB.format(t="megablast"), "dcmega": MB.format(t="dc-megablast"), "megashort": "blastn -task megablast -query bx50k.fna -db fly -outfmt 6"}),
 "bn": (9, {}, {"blastn": MB.format(t="blastn")}),
 "bp": (9, {}, {"blastp1": "blastp -query ec1.faa -db all -outfmt 6", "fast100": "blastp -task blastp-fast -query ec100.faa -db all -outfmt 6"}),
 "bp100": (5, {}, {"blastp100": "blastp -query ec100.faa -db all -outfmt 6"}),
 "bt": (7, {}, {"bx10k": bench.BX.format(q="bx10k"), "bx50k": bench.BX.format(q="bx50k"), "tbn16": bench.TB.format(n=16)}),
}
def main(w, out, part, dev, probe):
    rounds, extra, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a, b in (("dev", dev), ("nul", dev), ("prb", probe)): shutil.copy(b, t/f"losat-{a}")
    arms = {"dev": ("dev", {}), "null": ("nul", {}), "head": ("prb", {}), **{k: ("prb", v) for k, v in extra.items()}}
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, more=()): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **dict(more)}, w)
        reach = t/"reach"; shutil.rmtree(reach, ignore_errors=True); reach.mkdir()
        one("head", {X+"REACH": str(reach)})  # which path ran; warms the page cache
        print("PATH", case, sorted({l for f in reach.iterdir() for l in f.read_text().splitlines() if any(k in l for k in ("TBXPRE", "EXTBATCH", "QSLICE", "MBFILL"))}), flush=True)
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
                rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"]) if m[key] and b[key]]
                if not rat: continue
                line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
        if not bench.NO_PERF:
          for a in ("dev", "head"):
            subprocess.run(["taskset", "-c", bench.CORE, "perf", "record", "-q", "-e", "cycles:u", "-o", str(t/"p.data"), "env", *[f"{k}={v}" for k, v in arms[a][1].items()], str(t/f"losat-{arms[a][0]}"), *cmd.split(), "-num_threads", "1", "-out", "/dev/null"],
                           cwd=w, env=bench.base_env(), check=True, stderr=subprocess.DEVNULL)
            rep = subprocess.run(["perf", "report", "-i", str(t/"p.data"), "--stdio", "--no-children", "-F", "overhead,symbol"], capture_output=True, text=True).stdout
            print("TOP", case, a, [l.strip() for l in rep.splitlines() if "%" in l][:9], flush=True)
    (out/f"pf-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()), str(Path(a[4]).resolve()))
