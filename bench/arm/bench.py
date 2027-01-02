#!/usr/bin/env python3
"""SPD-ARM: A/B of LOSAT switches/builds and perf profiles on one core.
bench.py prep W FASTA PROT [--dm6 dm6.fa] [--small]   inputs and databases (makeblastdb on PATH)
bench.py ab   W OUT GROUP ROUNDS BIN [BIN2]           A/B of the cases of one group
bench.py prof W OUT PART BIN NCBI_BIN_DIR             profile + NCBI time of the cases of one part
"""
import hashlib, json, os, re, shutil, statistics, subprocess, sys, time
from pathlib import Path

CORE = os.environ.get("BENCH_CORE", "2")
NO_PERF = os.environ.get("BENCH_NO_PERF") == "1"

def fasta(path):
    head, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if head: yield head, "".join(seq)
            head, seq = line[1:].split()[0], []
        else: seq.append(line.strip())
    if head: yield head, "".join(seq)

def write(path, recs):
    with open(path, "w") as f:
        for h, s in recs:
            f.write(f">{h}\n")
            for i in range(0, len(s), 70): f.write(s[i:i+70] + "\n")

def prep(w, fa, prot, dm6, small):
    w.mkdir(parents=True, exist_ok=True)
    sc = [r for r in fasta(prot/"sc.faa") if 200 <= len(r[1]) <= 800]
    step = len(sc)//128
    pick = [sc[i*step] for i in range(128)]
    for n in (1, 4, 16, 40, 64): write(w/f"sc{n}.faa", pick[:n])
    ec = list(fasta(prot/"ec.faa"))
    es = [r for r in ec if len(r[1]) >= 100]
    write(w/"ec1.faa", [r for r in es if 300 <= len(r[1]) <= 500][:1])
    write(w/"ec100.faa", es[::len(es)//100][:100])
    g = next(fasta(fa/"MG1655.fna"))[1].upper()
    cut = lambda name, parts: write(w/f"{name}.fna", [(f"{name}_{a}", g[a:a+n]) for a, n in parts])
    cut("bx300", [(336000, 300)]); cut("bx1k5", [(336000, 1500)])
    cut("bx5", [(336000 + 700000*i, 1500) for i in range(5)])
    cut("bx10k", [(1000000, 10000)]); cut("bx50k", [(1000000, 50000)])
    names = ("ec", "yl") if small else ("kl", "sc", "yl", "ec")
    with open(w/"all.faa", "w") as f:
        n = 0
        for k in names:
            for h, s in fasta(prot/f"{k}.faa"):
                n += 1; f.write(f">{k}{n}\n{s}\n")
    jobs = [("all.faa", "prot")]
    for src in ("EDL933.fna", "Sakai.fna"): shutil.copy(fa/src, w/src)
    jobs.append(("EDL933.fna", "nucl"))
    if dm6:
        shutil.copy(dm6, w/"fly.fna"); jobs.append(("fly.fna", "nucl"))
    ps = [subprocess.Popen(["makeblastdb", "-in", str(w/i), "-dbtype", t, "-out", str(w/i.split(".")[0])],
                           stdout=subprocess.DEVNULL) for i, t in jobs]
    if any(p.wait() for p in ps): raise SystemExit("makeblastdb failed")
    for name in ("AP027131.fasta", "AP027133.fasta"): shutil.copy(fa/name, w/name)

TB = "tblastn -query sc{n}.faa -db fly -outfmt 6"
BX = "blastx -query {q}.fna -db all -outfmt 6"
MB = "blastn -task {t} -query Sakai.fna -db EDL933 -outfmt 6"
GROUPS = {
  "tbn-few": {f"tbn{n}": TB.format(n=n) for n in (1, 4)},
  "tbn-mid": {"tbn16": TB.format(n=16)},
  "tbn-many": {"tbn64": TB.format(n=64)},
  "bx": {q: BX.format(q=q) for q in ("bx300", "bx1k5", "bx5", "bx10k", "bx50k")},
  "mb-mega": {"megablast": MB.format(t="megablast")},
  "mb-blastn": {"blastn": MB.format(t="blastn")},
  "other": {"tblastx": "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6",
            "tblastx-few": "tblastx -query bx1k5.fna -db EDL933 -outfmt 6",
            "blastp1": "blastp -query ec1.faa -db all -outfmt 6",
            "megashort": "blastn -task megablast -query bx50k.fna -db fly -outfmt 6"},
}
PROF = {
  "blastp": {"blastp1": "blastp -query ec1.faa -db all -outfmt 6",
           "blastp100": "blastp -query ec100.faa -db all -outfmt 6",
           "blastpfast100": "blastp -task blastp-fast -query ec100.faa -db all -outfmt 6",
           },
  "blastx": {"bx5": BX.format(q="bx5"), "bx50k": BX.format(q="bx50k")},
  "tblastn": {"tbn1": TB.format(n=1), "tbn40": TB.format(n=40)},
  "blastn": {**GROUPS["mb-mega"], **GROUPS["mb-blastn"]},
  "tblastx": {"tblastx": "tblastx -query AP027131.fasta -subject AP027133.fasta -outfmt 6"},
}

def tmp(w):
    """this process's own folder, so that parts can run side by side"""
    t = w/f"t{os.getpid()}"; t.mkdir(exist_ok=True)
    return t

def cmp(w, out, losat, ncbi):
    """both programs' tblastx reports, kept for a diff"""
    c = PROF["tblastx"]["tblastx"].split(); out.mkdir(parents=True, exist_ok=True)
    for who, full in (("losat", [losat, *c]), ("ncbi", [f"{ncbi}/{c[0]}", *c[1:]])):
        run(full, base_env(), w); shutil.copy(tmp(w)/"run.out", out/f"tblastx-{who}.tsv")

THREADS = "1"   # a caller may set it (with CORE)

def base_env():
    e = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")}
    e.update(LC_ALL="C", BLAST_USAGE_REPORT="false", NCBI_DONT_USE_NCBIRC="1")
    return e

def run(cmd, env, w, prefix=()):
    """wall, max RSS (KiB), cycles, instructions, sha256 of the output"""
    # RSS from GNU time, which forks a small child: os.wait4's ru_maxrss is never below this Python's own peak
    # (Linux carries the parent's peak over exec), about 62 MB, which hid every smaller LOSAT.
    t = tmp(w); out = t/"run.out"; stat = t/"run.stat"; mem = t/"run.rss"
    stat.unlink(missing_ok=True); mem.unlink(missing_ok=True)
    perf = [] if NO_PERF or prefix else ["perf", "stat", "-x,", "-e", "cycles:u,instructions:u", "-o", str(stat)]
    full = ["taskset", "-c", CORE, *perf, *prefix, "/usr/bin/time", "-q", "-f", "%M", "-o", str(mem), *cmd, "-num_threads", THREADS, "-out", str(out)]
    t = time.monotonic()
    p = subprocess.Popen(full, cwd=w, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    err = p.stderr.read()
    _, st, ru = os.wait4(p.pid, 0); p.returncode = os.waitstatus_to_exitcode(st)
    wall = time.monotonic() - t
    if p.returncode: raise SystemExit(f"rc {p.returncode}: {' '.join(full)}\n{err.decode()[-2000:]}")
    cyc = ins = None
    if perf:
        for line in stat.read_text().splitlines():
            f = line.split(",")
            if len(f) > 2 and f[0].isdigit():
                if f[2].startswith("cycles"): cyc = int(f[0])
                if f[2].startswith("instructions"): ins = int(f[0])
    return dict(wall=wall, rss=int(mem.read_text()), cyc=cyc, ins=ins, sha=hashlib.sha256(out.read_bytes()).hexdigest(),
                lines=out.read_bytes().count(b"\n")), err.decode(errors="replace")

def ab(w, out, group, rounds, bins):
    out.mkdir(parents=True, exist_ok=True)
    b = tmp(w)
    arms = {"base": (b/"losat-a", None), "null": (b/"losat-b", None)}
    for p, _ in arms.values(): shutil.copy(bins[0], p)
    for name, src, c in zip(("head", "prfm"), bins[1:], "cd"):
        shutil.copy(src, b/f"losat-{c}"); arms[name] = (b/f"losat-{c}", None)
    names = list(arms); rows = []; summary = []
    for case, cmd in GROUPS[group].items():
        def one(a, extra=None):
            env = base_env()
            if arms[a][1]: env[arms[a][1]] = "3"
            if extra: env.update(extra)
            return run([str(arms[a][0]), *cmd.split()], env, w)
        for a in names:                         # which path ran (not timed); warms the page cache
            reach = tmp(w)/"reach"; shutil.rmtree(reach, ignore_errors=True); reach.mkdir()
            _, err = one(a, {"LOSAT_X_STATS": "1", "LOSAT_X_REACH": str(reach)})
            keep = [l for l in err.splitlines() if "SCANBYTE" in l]
            keep += [l for f in reach.iterdir() for l in f.read_text().splitlines() if "SCANBYTE" in l or "MBFILL" in l]
            print(f"PATH {case} {a}: {keep}", flush=True)
        got = {a: [] for a in names}
        for r in range(rounds):
            k = r % len(names)
            order = names[k:] + names[:k]
            if r // len(names) % 2: order.reverse()
            for a in order:
                m, _ = one(a); got[a].append(m); rows.append(dict(case=case, arm=a, round=r, **m))
        same = len({m["sha"] for ms in got.values() for m in ms}) == 1
        for a in names:
            line = dict(case=case, arm=a, same_output=same, lines=got[a][0]["lines"])
            for key in ("wall", "cyc", "ins", "rss"):
                v = [m[key] for m in got[a]]
                if None in v: continue
                base = [m[key] for m in got["base"]]
                rat = [x/y for x, y in zip(v, base)]
                line[key] = statistics.median(v); line[key+"_x"] = round(statistics.median(rat), 4)
                line[key+"_range"] = [round(min(rat), 4), round(max(rat), 4)]
                if key in ("wall", "cyc"): line[key+"_wins"] = sum(x < 1 for x in rat)
            summary.append(line); print("SUM", json.dumps(line), flush=True)
    (out/f"ab-{group}.json").write_text(json.dumps(dict(rows=rows, summary=summary), indent=1))

def prof(w, out, part, losat, ncbi):
    out.mkdir(parents=True, exist_ok=True)
    for case, cmd in PROF[part].items():
        c = cmd.split(); res = {}
        shas = {}
        for who, full in (("losat", [losat, *c]), ("ncbi", [f"{ncbi}/{c[0]}", *c[1:]])):
            ms = [run(full, base_env(), w)[0]]
            for _ in range(2 if ms[0]["wall"] < 60 else 0): ms.append(run(full, base_env(), w)[0])
            res[who] = {k: statistics.median(m[k] for m in ms) for k in ("wall", "rss", "cyc", "ins") if ms[0][k] is not None}
            shas[who] = ms[0]["sha"]
        res["same_output"] = shas["losat"] == shas["ncbi"]
        res["ncbi/losat"] = round(res["ncbi"]["wall"]/res["losat"]["wall"], 3)
        print("PROF", case, json.dumps(res), flush=True)
        (out/f"time-{case}.json").write_text(json.dumps(res))
        if NO_PERF: continue
        data = tmp(w)/"perf.data"
        run([losat, *c], base_env(), w, ["perf", "record", "-q", "-F", "997", "-e", "cycles:u", "-o", str(data), "--"])
        txt = subprocess.run(["perf", "report", "-i", str(data), "--stdio", "--percent-limit", "0.5", "-s", "symbol"],
                             capture_output=True, text=True).stdout
        (out/f"perf-{case}.txt").write_text(txt)
        top = [l for l in txt.splitlines() if re.match(r"\s+\d", l)][:18]
        print("\n".join(top), flush=True)
        ann = subprocess.run(["perf", "annotate", "-i", str(data), "--stdio", "-s", re.sub(r".*\[\.\]\s+", "", top[0]).strip()],
                             capture_output=True, text=True).stdout if top else ""
        (out/f"annotate-{case}.txt").write_text(ann[:3_000_000])

if __name__ == "__main__":
    a = sys.argv[1:]; w = Path(a[1]).resolve()
    if a[0] == "prep":
        prep(w, Path(a[2]), Path(a[3]), a[a.index("--dm6")+1] if "--dm6" in a else None, "--small" in a)
    elif a[0] == "ab": ab(w, Path(a[2]).resolve(), a[3], int(a[4]), [Path(x).resolve() for x in a[5:]])
    elif a[0] == "cmp": cmp(w, Path(a[2]).resolve(), str(Path(a[3]).resolve()), a[4])
    else: prof(w, Path(a[2]).resolve(), a[3], str(Path(a[4]).resolve()), a[5])
