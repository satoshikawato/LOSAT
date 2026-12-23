#!/usr/bin/env python3
"""RL4 s79 C4 probe 2b: each (query, subject) pair alone (one match per run: no earlier match, no stale list):
NCBI native x2 and LOSAT; plus NCBI gdb trace of qok1_rc alone vs subj.faa."""
import hashlib, subprocess, sys
from pathlib import Path
NCBI, OUT, LOSAT = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
env = {"PATH": "/usr/bin:/bin", "HOME": str(OUT), "TMPDIR": str(OUT), "BLASTDB": str(OUT), "LC_ALL": "C"}
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore score qframe"
def recs(p):
    out, cur = {}, None
    for line in Path(p).read_text().splitlines():
        if line.startswith(">"):
            cur = line[1:].split()[0]; out.setdefault(cur, [line])
        elif cur:
            out[cur].append(line)
    return out
def args(q, s):
    return ["-subject", s, "-query", q, "-searchsp", "1000", "-evalue", "1e4", "-sum_stats", "false", "-use_sw_tback",
            "-outfmt", FMT, "-num_threads", "1"]
def run(tag, cmd):
    r = subprocess.run(cmd, env=env, cwd=OUT, capture_output=True, timeout=200)
    print(f"  {tag} rc {r.returncode} out {len(r.stdout)} sha {hashlib.sha256(r.stdout).hexdigest()[:12]} err {r.stderr[:90]!r}", flush=True)
    if r.stdout:
        print("     |", r.stdout.decode(errors="replace").replace("\n", " | ")[:500], flush=True)
    return r
Q = {**recs(OUT / "rcw.fna"), **recs(OUT / "qok1_w12.fna")}
S = {**recs(OUT / "subj.faa"), **recs(OUT / "subj4.faa")}
for name, rec in list(Q.items()) + list(S.items()):
    if name.startswith("nohit"):
        continue
    (OUT / f"_one_{name}.fa").write_text("\n".join(rec) + "\n")
for qn in ("qok1_rc", "tks_W_nt", "qok1_nt"):
    for sn in ("sfail", "sfail4", "sok1"):
        print("== pair", qn, sn, flush=True)
        a = args(str(OUT / f"_one_{qn}.fa"), str(OUT / f"_one_{sn}.fa"))
        run("ncbi1", [f"{NCBI}/blastx", *a]); run("ncbi2", [f"{NCBI}/blastx", *a]); run("losat", [LOSAT, "blastx", *a])
print("== gdb qok1_rc alone vs subj.faa", flush=True)
base = [f"{NCBI}/blastx", *args(str(OUT / "_one_qok1_rc.fa"), str(OUT / "subj.faa"))]
r = subprocess.run(["gdb", "-batch", "-x", str(OUT / "trace.gdb"), "--args", *base], env=env, cwd=OUT,
                   capture_output=True, timeout=200, stdin=subprocess.DEVNULL)
txt = (r.stdout + r.stderr).decode(errors="replace")
print("  gdb", [l.replace("SWTRACE ", "") for l in txt.splitlines() if "SWTRACE" in l or "signal" in l or "exited" in l][:40], flush=True)
run("losat q0 alone", [LOSAT, "blastx", *args(str(OUT / "_one_qok1_rc.fa"), str(OUT / "subj.faa"))])
