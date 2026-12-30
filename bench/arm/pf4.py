#!/usr/bin/env python3
"""pf4.py W OUT PART ART: the cache hints on aarch64 (ARM-8), the real change, one core; ART holds bin-*/losat-*."""
import json, shutil, statistics, subprocess, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
AP = "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"
MB = bench.MB
P = {"dev": ("dev", {}), "null": ("nul", {}), "head": ("head", {})}
ARMS = {**P, "d32": ("d32", {}), "d64": ("d64", {})}
PARTS = {
 "dist": (6, ARMS, {"ap": AP, "q900k": "tblastx -query q900k.fna -subject AP027133.fasta -outfmt 6"}),
 "ecoli": (5, ARMS, {"tbxecoli": "tblastx -query AP027131.fasta -db EDL933 -query_gencode 4 -outfmt 6"}),
}
RSS = {"bx10k": bench.BX.format(q="bx10k"), "tbxfew": "tblastx -query bx1k5.fna -db EDL933 -outfmt 6", "megashort": "blastn -task megablast -query bx50k.fna -db fly -outfmt 6", "blastp1": "blastp -query ec1.faa -db all -outfmt 6"}
def rss(w, out, art):
    """the highest RssAnon and RssFile of a run (polled), VmHWM's parts"""
    t = bench.tmp(w); rows = []
    for a in ("dev", "head"):
        shutil.copy(art/f"bin-{a}"/f"losat-{a}", t/f"losat-{a}")
        print("SIZE", a, subprocess.run(["size", "-A", str(t/f"losat-{a}")], capture_output=True, text=True).stdout.split("\n")[2:], flush=True)
    for case, cmd in RSS.items():
        for r in range(7):
            for a in ("dev", "head") if r % 2 else ("head", "dev"):
                p = subprocess.Popen(["taskset", "-c", bench.CORE, str(t/f"losat-{a}"), *cmd.split(), "-num_threads", "1", "-out", "/dev/null"], cwd=w, env=bench.base_env())
                top = {}
                while p.poll() is None:
                    try: st = Path(f"/proc/{p.pid}/status").read_text()
                    except OSError: continue
                    if "\nVmHWM" not in st or "losat" not in st.split("\n")[0]: continue
                    for l in st.splitlines():
                        k, _, v = l.partition(":")
                        if k in ("VmHWM", "RssAnon", "RssFile", "VmData"): top[k] = max(top.get(k, 0), int(v.split()[0]))
                rows.append(dict(case=case, arm=a, round=r, rc=p.returncode, **top))
        for k in ("VmHWM", "RssAnon", "RssFile", "VmData"):
            m = {a: statistics.median(x[k] for x in rows if x["case"] == case and x["arm"] == a) for a in ("dev", "head")}
            print("RSS", case, k, m["dev"], m["head"], m["head"]-m["dev"], flush=True)
    (out/"rss.json").write_text(json.dumps(rows))
def cuts(w, t):
    g = next(bench.fasta(w/"Sakai.fna"))[1]; s = next(bench.fasta(w/"AP027133.fasta"))[1]
    for name, seq in (("q900k", g[1000000:1900000]), ("q3m6", g[500000:4100000]), ("s40k", s[20000:60000])):
        p = t/name; bench.write(p, [(name, seq)]); p.replace(w/f"{name}.fna")
def main(w, out, part, art):
    rounds, arms, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a in {b for b, _ in arms.values()}:
        b = "dev" if a == "nul" else a; shutil.copy(art/f"bin-{b}"/f"losat-{b}", t/f"losat-{a}")
    if part == "dist": cuts(w, t)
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
if a[2] == "rss": Path(a[1]).mkdir(parents=True, exist_ok=True); rss(Path(a[0]).resolve(), Path(a[1]).resolve(), Path(a[3]).resolve()); sys.exit()
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], Path(a[3]).resolve())
