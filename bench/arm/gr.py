#!/usr/bin/env python3
"""gr.py W OUT PART ART: megablast greedy rows in two passes (ARM-9), one core; ART holds bin-*/losat-*."""
import json, shutil, statistics, subprocess, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
AP = "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"
MB = bench.MB
P = {"dev": ("dev", {}), "null": ("nul", {}), "head": ("head", {})}
ARMS = {**P, "off": ("head", {X+"GREEDYROWFUSE": "0"})}
PARTS = {"gr": (20, ARMS, {
  "mega": MB.format(t="megablast"),
  "megaself": "blastn -task megablast -query EDL933.fna -subject Sakai.fna -outfmt 0",
  "megaap": "blastn -task megablast -query AP027131.fasta -subject AP027133.fasta -outfmt 6",
  "megashort": "blastn -task megablast -query bx50k.fna -db fly -outfmt 6"})}
def cuts(w, t):
    g = next(bench.fasta(w/"Sakai.fna"))[1]; s = next(bench.fasta(w/"AP027133.fasta"))[1]
    for name, seq in (("q900k", g[1000000:1900000]), ("q3m6", g[500000:4100000]), ("s40k", s[20000:60000])):
        p = t/name; bench.write(p, [(name, seq)]); p.replace(w/f"{name}.fna")
def main(w, out, part, art):
    rounds, arms, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a in {b for b, _ in arms.values()}:
        b = "dev" if a == "nul" else a; shutil.copy(art/f"bin-{b}"/f"losat-{b}", t/f"losat-{a}")
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, more=()): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **dict(more)}, w)
        reach = t/"reach"; shutil.rmtree(reach, ignore_errors=True); reach.mkdir()
        one("head", {X+"REACH": str(reach)})  # which path ran; warms the page cache
        print("PATH", case, sorted({l for f in reach.iterdir() for l in f.read_text().splitlines() if any(k in l for k in ("GREEDY", "MBFILL"))}), flush=True)
        _, err = one("head", {X+"STATS": "1"}), subprocess.run([str(t/"losat-head"), *cmd.split(), "-num_threads", "1", "-out", "/dev/null"], cwd=w, env={**bench.base_env(), X+"STATS": "1"}, capture_output=True, text=True).stderr
        print("ROWS", case, [l for l in err.splitlines() if "GREEDYROW" in l], flush=True)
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
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], Path(a[3]).resolve())
