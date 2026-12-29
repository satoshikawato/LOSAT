#!/usr/bin/env python3
"""gap.py W OUT PART DEV HEAD: blastp's restricted alignment on aarch64, build against build, one core."""
import gzip, json, shutil, statistics, subprocess, sys
from pathlib import Path
import bench
PARTS = {   # rounds, whether head must reach the 128-bit rows, cases
  "weak": (9, True, {"ec100xsc-e5": "blastp -query ec100.faa -db scp -evalue 1e-5 -outfmt 6",
                     "sc64xec-e10": "blastp -query sc64.faa -db ecp -evalue 1e-10 -outfmt 6",
                     "ec100xall-e5": "blastp -query ec100.faa -db all -evalue 1e-5 -outfmt 6"}),
  "big": (5, True, {"sc16xsprot-e3": "blastp -query sc16.faa -db sprot -evalue 1e-3 -outfmt 6",
                    "sc16xsprot-e5": "blastp -query sc16.faa -db sprot -evalue 1e-5 -outfmt 6"}),
  "few": (9, None, {"ec100xall": bench.PROF["blastp"]["blastp100"], "ec100xall-fast": bench.PROF["blastp"]["blastpfast100"],
                    "ec1xall": bench.PROF["blastp"]["blastp1"]}),
}
def subsets(w, losat):
    """databases of one proteome each (ecp, scp) out of `all`: titles start with the proteome's letters"""
    txt = subprocess.run([losat, "blastdbcmd", "-db", "all", "-entry", "all", "-outfmt", "%t %s"], cwd=w,
                         capture_output=True, check=True).stdout.decode("latin-1").replace("\xff", "X")
    for k in ("ec", "sc"):
        recs = [l.split() for l in txt.splitlines() if l.startswith(k)]
        assert len(recs) > 3000 and all(len(r) == 2 for r in recs)
        bench.write(w/f"{k}p.faa", recs); mkdb(w, losat, f"{k}p")
def mkdb(w, losat, name):
    subprocess.run([losat, "makeblastdb", "-in", f"{name}.faa", "-dbtype", "prot", "-out", name], cwd=w, check=True)
def main(w, out, part, dev, head):
    rounds, reached, cases = PARTS[part]
    if part == "weak": subsets(w, dev)
    if part == "big":
        with gzip.open(w/"sprot.gz") as f, open(w/"sprot.faa", "wb") as g: shutil.copyfileobj(f, g)
        mkdb(w, dev, "sprot")
    out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w)
    arms = {"dev": dev, "null": dev, "head": head}; names = list(arms); rows = []
    for a, b in arms.items(): shutil.copy(b, t/f"losat-{a:_<4}")
    for case, cmd in cases.items():
        def one(a, extra=()): return bench.run([str(t/f"losat-{a:_<4}"), *cmd.split()], {**bench.base_env(), **dict(extra)}, w)
        for a in names:       # which rows ran (not timed); warms the page cache
            _, err = one(a, {"LOSAT_X_STATS": "1"})
            lines = [l for l in err.splitlines() if "BPGAP" in l]; print("PATH", case, a, lines, flush=True)
            if a == "head" and reached: assert lines and not any("fast=0 " in l for l in lines), "not reached: " + case
        got = {a: [] for a in names}
        for r in range(rounds):
            k = r % 3; order = names[k:] + names[:k]
            if r // 3 % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for a in names[1:]:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"], dev_wall=round(statistics.median(m["wall"] for m in got["dev"]), 3), dev_rss=statistics.median(m["rss"] for m in got["dev"]))
            for key in ("wall", "cyc", "ins", "rss"):
                rat = [m[key]/b[key] for m, b in zip(got[a], got["dev"])]
                line[key+"_x"] = round(statistics.median(rat), 4); line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
            print("SUM", json.dumps(line), flush=True)
    (out/f"gap-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()), str(Path(a[4]).resolve()))
