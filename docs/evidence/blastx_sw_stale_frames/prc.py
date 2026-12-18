#!/usr/bin/env python3
"""RL4 s79 C4 probe 2c, case (b) without exception 23's read: pre20 in frame -1 (q0), tks_W (q1), 10 no-hit queries
(12 queries: every context < query count) against X4's sw_subjects: the failed tks_W/sfail frame +1 list dangles when
pre20_rc/sok1 (no frame +1 HSP) is redone. Reference: pre20_rc + 11 no-hit queries (no failed match before)."""
import hashlib, subprocess, sys
from pathlib import Path
NCBI, VG, OUT, LOSAT, SRC, SUBJ = sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4], Path(sys.argv[5]), sys.argv[6]
env = {"PATH": "/usr/bin:/bin", "HOME": str(OUT), "TMPDIR": str(OUT), "BLASTDB": str(OUT), "LC_ALL": "C"}
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore score qframe"
recs, cur = [], None
for line in SRC.read_text().splitlines():
    if line.startswith(">"):
        cur = [line]; recs.append(cur)
    else:
        cur.append(line)
seq = "".join(recs[0][1:])
rc = seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))
pre_rc = [">pre20_rc pre20 in frame -1", rc]
(OUT / "prc_w12.fna").write_text("\n".join("\n".join(r) for r in [pre_rc] + recs[1:]) + "\n")
nh = recs[2][1:]
(OUT / "prc_ref_w12.fna").write_text("\n".join("\n".join(r) for r in [pre_rc, [">nohit01 CCCCGGGGAACC repeated", *nh]] + recs[2:]) + "\n")
def args(q):
    return ["-subject", SUBJ, "-query", str(OUT / q), "-searchsp", "1000", "-evalue", "1e4", "-sum_stats", "false",
            "-use_sw_tback", "-outfmt", FMT, "-num_threads", "1"]
def run(tag, cmd, extra=None, show=False):
    e = dict(env); e.update(extra or {})
    r = subprocess.run(cmd, env=e, cwd=OUT, capture_output=True, timeout=200)
    print(f"  {tag} rc {r.returncode} out {len(r.stdout)} sha {hashlib.sha256(r.stdout).hexdigest()[:12]} err {r.stderr[:120]!r}", flush=True)
    if show and r.stdout:
        print("     |", r.stdout.decode(errors="replace").replace("\n", " | ")[:500], flush=True)
for q, full in (("prc_w12.fna", True), ("prc_ref_w12.fna", False)):
    print("==", q, flush=True)
    base = [f"{NCBI}/blastx", *args(q)]
    run("n1", base, show=True); run("n2", base)
    if full:
        run("n3", base); run("p170", base, {"MALLOC_PERTURB_": "170"}, show=True); run("p85", base, {"MALLOC_PERTURB_": "85"}, show=True)
        log = OUT / "prc.vg"
        run("vg", [VG, "-q", f"--log-file={log}"] + base, show=True)
        print("  vg errors:", [l.split("== ", 1)[-1][:100] for l in log.read_text(errors="replace").splitlines()
                               if "Invalid" in l or "free'd" in l or "double" in l.lower()][:8], flush=True)
        r = subprocess.run(["gdb", "-batch", "-x", str(OUT / "trace.gdb"), "--args", *base], env=env, cwd=OUT,
                           capture_output=True, timeout=200, stdin=subprocess.DEVNULL)
        txt = (r.stdout + r.stderr).decode(errors="replace")
        print("  gdb", [l.replace("SWTRACE ", "") for l in txt.splitlines() if "SWTRACE" in l or "signal" in l or "exited" in l][:40], flush=True)
    run("l1", [LOSAT, "blastx", *args(q)], show=True); run("l2", [LOSAT, "blastx", *args(q)])
