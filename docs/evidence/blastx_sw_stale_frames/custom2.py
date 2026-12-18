#!/usr/bin/env python3
"""RL4 s79 C4 probe 2: NCBI blastx -use_sw_tback (row options) on probe inputs: native x3, MALLOC_PERTURB_ 170/85,
valgrind -q, gdb trace; NCBI per query alone (clean reference); LOSAT (C6 binary) x2."""
import hashlib, os, subprocess, sys
from pathlib import Path
NCBI, VG, OUT, LOSAT = sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4]
env = {"PATH": "/usr/bin:/bin", "HOME": str(OUT), "TMPDIR": str(OUT), "BLASTDB": str(OUT), "LC_ALL": "C"}
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore score qframe"
def args(q, s):
    return ["-subject", s, "-query", q, "-searchsp", "1000", "-evalue", "1e4", "-sum_stats", "false", "-use_sw_tback",
            "-outfmt", FMT, "-num_threads", "1"]
def run(tag, cmd, extra=None, show=False):
    e = dict(env); e.update(extra or {})
    try:
        r = subprocess.run(cmd, env=e, cwd=OUT, capture_output=True, timeout=240)
    except subprocess.TimeoutExpired:
        print(f"  {tag} TIMEOUT", flush=True); return None
    print(f"  {tag} rc {r.returncode} out {len(r.stdout)} sha {hashlib.sha256(r.stdout).hexdigest()[:12]} err {r.stderr[:160]!r}", flush=True)
    if show:
        print("     |", r.stdout.decode(errors="replace").replace("\n", " | ")[:700], flush=True)
    return r
for case in sys.argv[5:]:
    q, s = case.split(":")
    base = [f"{NCBI}/blastx", *args(q, s)]
    print("==", case, flush=True)
    for tag, extra in (("n1", {}), ("n2", {}), ("n3", {}), ("p170", {"MALLOC_PERTURB_": "170"}), ("p85", {"MALLOC_PERTURB_": "85"})):
        run(tag, base, extra, show=(tag == "n1"))
    log = OUT / f"{Path(q).stem}.{Path(s).stem}.vg"
    run("vg", [VG, "-q", f"--log-file={log}"] + base, show=True)
    vgl = log.read_text(errors="replace").splitlines()
    print("  vg errors:", [l.split("== ", 1)[-1][:90] for l in vgl if "Invalid" in l or "free" in l.lower() and "at 0x" not in l and "by 0x" not in l][:8], flush=True)
    r = subprocess.run(["gdb", "-batch", "-x", str(OUT / "trace.gdb"), "--args", *base], env=env, cwd=OUT,
                       capture_output=True, timeout=240, stdin=subprocess.DEVNULL)
    txt = (r.stdout + r.stderr).decode(errors="replace")
    print("  gdb", [l.replace("SWTRACE ", "") for l in txt.splitlines() if "SWTRACE" in l or "signal" in l or "exited" in l or "rror" in l][:40], flush=True)
    # clean reference: each query alone
    recs, cur = [], None
    for line in Path(q).read_text().splitlines():
        if line.startswith(">"):
            cur = [line]; recs.append(cur)
        elif cur is not None:
            cur.append(line)
    clean = b""
    for i, rec in enumerate(recs):
        if rec[0].startswith(">nohit") and i > 4:
            continue
        f = OUT / f"_q{i}.fna"; f.write_text("\n".join(rec) + "\n")
        rr = run(f"ncbi-q{i}:{rec[0][1:12]}", [f"{NCBI}/blastx", *args(str(f), s)])
        if rr is not None and rr.returncode == 0:
            clean += rr.stdout
    print(f"  clean(concat rc0 per-query) out {len(clean)} sha {hashlib.sha256(clean).hexdigest()[:12]}", flush=True)
    for tag in ("l1", "l2"):
        run(tag, [LOSAT, "blastx", *args(q, s)], show=(tag == "l1"))
