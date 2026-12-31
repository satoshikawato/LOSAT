#!/usr/bin/env python3
"""top.py W OUT BIN: where tblastn-fast and blastx-fast spend their cycles on one arm64 core (ARM-11's ceiling)."""
import re, statistics, subprocess, sys
from pathlib import Path
import bench
CASES = {"tbnfast1": "tblastn -task tblastn-fast -query sc1.faa -db fly -outfmt 6",
  "tbnfast40": "tblastn -task tblastn-fast -query sc40.faa -db fly -outfmt 6",
  "tbnfast40-ec": "tblastn -task tblastn-fast -query sc40.faa -db EDL933 -outfmt 6",
  "bxfast5": "blastx -task blastx-fast -query bx5.fna -db all -outfmt 6",
  "bxfast10k": "blastx -task blastx-fast -query bx10k.fna -db all -outfmt 6",
  "bxfast50k": "blastx -task blastx-fast -query bx50k.fna -db all -outfmt 6"}
w, out, losat = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), str(Path(sys.argv[3]).resolve())
for case, cmd in CASES.items():
    c = cmd.split(); full = [losat, *c]
    bench.run(full, bench.base_env(), w)
    ms = [bench.run(full, bench.base_env(), w)[0] for _ in range(3)]
    print("RUN", case, {k: statistics.median(m[k] for m in ms) for k in ("wall", "cyc", "ins", "rss")}, "lines", ms[0]["lines"], flush=True)
    data = bench.tmp(w)/"perf.data"
    bench.run(full, bench.base_env(), w, ["perf", "record", "-q", "-F", "1997", "-e", "cycles:u", "-o", str(data), "--"])
    txt = subprocess.run(["perf", "report", "-i", str(data), "--stdio", "--percent-limit", "0.5", "-s", "symbol"], capture_output=True, text=True).stdout
    (out/f"perf-{case}.txt").write_text(txt)
    print("\n".join([l[:170] for l in txt.splitlines() if re.match(r"\s+\d", l)][:14]), flush=True)
