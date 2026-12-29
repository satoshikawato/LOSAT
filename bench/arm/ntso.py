#!/usr/bin/env python3
"""ntso.py W OUT PART DEV PROBE: blastn's score-only X-drop kernel on aarch64, one build with switches, one core."""
import json, shutil, statistics, sys
from pathlib import Path
import bench
X = "LOSAT_X_"
T = "blastn -task {t} -query {q} {s} -outfmt 6"
AP = "-subject AP027133.fasta"
PARTS = {"blastn": (7, {"blastn": bench.MB.format(t="blastn")}),
         "dc": (9, {"dcmega": bench.MB.format(t="dc-megablast"), "ap": T.format(t="blastn", q="AP027131.fasta", s=AP), "aprm": T.format(t="rmblastn", q="AP027131.fasta", s=AP)}),
         "fly": (9, {"short50k": T.format(t="blastn", q="bx50k.fna", s="-db fly"), "blastn10k": T.format(t="blastn", q="bx10k.fna", s="-db EDL933")}),
         # the shared kernels (the any-lane test of x_xdrop_neon2.rs); DPNTSO does not run
         "other": (9, {"mb": bench.MB.format(t="megablast"), "bp": "blastp -query ec100.faa -db all -outfmt 6", "bx": bench.BX.format(q="bx10k"), "tbn": bench.TB.format(n=4)})}
def main(w, out, part, dev, probe):
    rounds, cases = PARTS[part]; out.mkdir(parents=True, exist_ok=True); t = bench.tmp(w); rows = []
    for a, b in (("dev", dev), ("nul", dev), ("prb", probe)): shutil.copy(b, t/f"losat-{a}")
    arms = {"dev": ("dev", {}), "null": ("nul", {}), "off": ("prb", {X+"DPNTSO": "0"}), "head": ("prb", {})}
    names = list(arms)
    for case, cmd in cases.items():
        def one(a, extra=()): return bench.run([str(t/f"losat-{arms[a][0]}"), *cmd.split()], {**bench.base_env(), **arms[a][1], **dict(extra)}, w)
        for a in names:
            _, err = one(a, {X+"STATS": "1"}); lines = [l for l in err.splitlines() if "DPNTSO" in l]
            print("PATH", case, a, lines, flush=True); assert bool(lines) == (a == "head" and part != "other"), (case, a)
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
        if part != "other":  # the kernel's share of the time
            import subprocess
            for a in ("dev", "head"):
                subprocess.run(["taskset", "-c", bench.CORE, "perf", "record", "-q", "-e", "cycles:u", "-o", str(t/"p.data"), str(t/f"losat-{arms[a][0]}"), *cmd.split(), "-num_threads", "1", "-out", "/dev/null"],
                               cwd=w, env=bench.base_env(), check=True, stderr=subprocess.DEVNULL)
                rep = subprocess.run(["perf", "report", "-i", str(t/"p.data"), "--stdio", "--no-children", "-F", "overhead,symbol"], capture_output=True, text=True).stdout
                print("TOP", case, a, [l.strip() for l in rep.splitlines() if "%" in l][:9], flush=True)
    (out/f"ntso-{part}.json").write_text(json.dumps(rows))
a = sys.argv[1:]
main(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], str(Path(a[3]).resolve()), str(Path(a[4]).resolve()))
