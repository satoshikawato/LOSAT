"""Live, uninstrumented BLASTP comparisons. Run from repository root after building bin/A..D.
NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:256-292
The oracle runs only here. The only normalization is the repository's wording map.
"""
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import resource
import subprocess
import sys
import tempfile
from collections import Counter

ROOT = Path(os.getenv("SPLITLAB_ROOT", ".")).resolve()
sys.path.insert(0, str(ROOT / "LOSAT/tests"))
from losat_wording import losat_output_bytes

LANES = ("A", "B", "C", "D")
FIELDS = ("exit", "stdout", "stderr", "file")
EXT = "6 std qlen slen qcovs qcovhsp btop saccver sallseqid stitle staxids"
OUT = Path(os.getenv("SPLITLAB_RESULTS", "results"))
BIN = Path(os.getenv("SPLITLAB_BIN", "bin")).resolve()


def fasta(pairs):
    return "".join(f">{i} title {n}\n{s}\n" for n, (i, s) in enumerate(pairs)).encode()


def cases(root, env):
    rng = random.Random(745331)
    def seq(n):
        return "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=n))
    aa = [seq(120) for _ in range(14)]
    aa[-1] = aa[-2] = aa[0]  # equal scores, different subject IDs
    (root / "s.fa").write_bytes(fasta((f"s{i}", s) for i, s in enumerate(aa)))
    for ver in [4, 5]:
        for parsed in [0, 1]:
            args = ["makeblastdb", "-in", "s.fa", "-out", f"v{ver}p{parsed}",
                    "-dbtype", "prot", "-blastdb_version", str(ver)]
            if parsed:
                args += ["-parse_seqids", "-taxid", "9606"]
            subprocess.run(args, check=True, cwd=root, env=env, capture_output=True)
    def q(rows):
        return fasta((f"q{i}", s) for i, s in enumerate(rows))
    std = q(aa[:7])
    warn = q([aa[0], "", "O" + aa[2][1:], aa[3], "OOBZX" + aa[4][5:], aa[5], aa[6]])
    for db in ("v4p0", "v4p1", "v5p0", "v5p1"):
        for t in (1, 4):
            def row(label, data=std, fmt="6", opt=(), io="stdout", batch=120, block=240):
                return db, t, label, data, fmt, opt, io, batch, block
            for f in ("6", EXT, "7", "0", "5", "11"):
                yield row("ties", fmt=f, io="stdin" if f == "7" else "new")
            for f in ("6", "7"):
                yield row("fast", fmt=f, opt=("-task", "blastp-fast"))
            yield row("self", fasta((f"s{i}", s) for i, s in enumerate(aa[:7])),
                      EXT, ("-parse_deflines",))
            yield row("warn", warn, "7", io="existing")
            # Exercise both database paths with no overrides even on input errors.
            if db.startswith("v4") and t == 4:
                many = q(aa[i % 10][:60] for i in range(1024))
                yield row("natural_warn", many + b">tail\nMOOXQFHRL\n", "7",
                          io="existing", batch=None, block=None)
                yield row("natural_invalid", many + b">lcl|\nMKPPRFRTG\n", "6",
                          ("-parse_deflines",), "new", None, None)
                yield row("natural_write_full", many, "6", io="full", batch=None, block=None)
                yield row("natural_dup", fasta(("same", aa[i % 10][:60]) for i in range(1024)),
                          EXT, io="stdin", batch=None, block=None)
                yield row("natural_long_tail", many + b">tail\n" + (aa[1]*40).encode() + b"\n",
                          "7", ("-dbsize", str((2**63-1)//900)), "new", None, None)
            if db != "v4p1":
                continue
            for f in ("6", "5", "11", "0"):
                yield row("warn", warn, f)
            yield row("empty", b"", io="existing")
            yield row("empty_stdin", b"", "7", io="stdin")
            yield row("no_hits", q([seq(90) for _ in range(10)]),
                      "6", ("-evalue", "1e-30"), io="new")
            yield row("duplicate", fasta(("same", s) for s in aa[:7]), EXT)
            yield row("duplicate_parsed", fasta(("same", s) for s in aa[:7]),
                      "7", ("-parse_deflines",))
            yield row("seg", q(["A" * 48 + s[:50].lower() + "XZB" for s in aa[:9]]),
                      EXT, ("-seg", "yes", "-lcase_masking"))
            yield row("fallback10", fmt="10")
            yield row("fallback_loc", opt=("-query_loc", "2-83"))
            yield row("fallback_ungapped", opt=("-ungapped", "-comp_based_stats", "0"))
            yield row("late_bad", std + b">bad\n%$#?9999999!@\n>tail\nMOX\n", "7", io="existing")
            yield row("late_defline", std + b">lcl|\nMKKLGGPPII\n", "6",
                      ("-parse_deflines",), io="existing")
            # PR 2201's replay case: 2 + (1 good, 1 failed) batches, then a warning.
            fail = q(aa[:3] + [seq(2400), "OOO" + aa[5]])
            for f in ("6", "7"):
                yield row("later_overflow", fail, f, ("-dbsize", str((2**63-1)//600)), "new")
            for f in ("0", "6", "7"):
                yield row("write_full", q(aa * 2), f, io="full")
            for n in (239, 240, 241):
                yield row(f"block_{n}", block=n)
            for n in (119, 120, 121):
                yield row(f"batch_{n}", batch=n)
            if t != 4:
                continue
            # Explicit controls above, unforced native block controls below.
            yield row("long_one", q([seq(33000) + aa[1] + seq(20000)]), "6", batch=None, block=None)
            yield row("oversize_batch", q(aa * 32), "6", batch=40000, block=None)
            for n in (639, 640, 641):
                yield row(f"count_{n}", q(aa[i % 10][:32] for i in range(n)),
                          "7", batch=1024, block=None)
            for n in (31999, 32000, 32001, 49999, 50000, 50001):
                yield row(f"residues_{n}", q([seq(8000) for _ in range(3)] + [seq(n - 24000)]),
                          batch=8000, block=None)
            dense = q(aa[i % 10][:55] for i in range(1300))
            for f in ("6", EXT, "7"):
                yield row("natural", dense, f, io="new", batch=None, block=None)
            yield row("natural_fast", dense, "6", ("-task", "blastp-fast"),
                      "stdout", None, None)


def run(root, base_env, case, lane):
    db, threads, label, data, fmt, extra, io, batch, block = case
    env = base_env.copy()
    if batch is not None:
        env["BATCH_SIZE"] = str(batch)
    if lane != "N" and block is not None:
        env["LOSAT_X_BPQBLOCK"] = str(block)
    cmd = (["blastp"] if lane == "N" else [str(BIN / lane), "blastp"])
    cmd += ["-db", db, "-query", "-" if io == "stdin" else "q.fa", "-outfmt", fmt,
            "-num_threads", str(threads), *extra]
    dest = root / "report"
    dest.unlink(missing_ok=True)
    if io == "existing":
        dest.write_bytes(b"old report\n")
    if io in ("existing", "new", "full"):
        cmd += ["-out", "/dev/full" if io == "full" else dest.name]
    try:
        proc = subprocess.run(cmd, cwd=root, env=env, capture_output=True, timeout=45,
                              input=data if io == "stdin" else b"")
        return (proc.returncode, proc.stdout, proc.stderr, dest.read_bytes() if dest.exists() else None)
    except subprocess.TimeoutExpired as e:
        return ("timeout", e.stdout or b"", e.stderr or b"", dest.read_bytes() if dest.exists() else None)


def first(x, y):
    if x is None or y is None or not isinstance(x, bytes) or not isinstance(y, bytes):
        return {"expected": str(x)[:100], "actual": str(y)[:100]}
    pos = next((i for i, (a, b) in enumerate(zip(x, y)) if a != b), min(len(x), len(y)))
    def excerpt(v):
        return repr(v[max(0, pos-28):pos+60])
    return {"byte0": pos, "line1": 1 + x[:pos].count(b"\n"),
            "expected": excerpt(x), "actual": excerpt(y)}


def fingerprint(v):
    if v is None:
        return "absent"
    return f"{len(v)}:{hashlib.sha256(v).hexdigest()}"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    env = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")
           and k not in ("BATCH_SIZE", "CHUNK_SIZE")}
    stats = Counter()
    with tempfile.TemporaryDirectory() as directory, (OUT / "parity.csv").open("w") as f, \
            (OUT / "parity_diff.jsonl").open("w") as d:
        root = Path(directory)
        writer = csv.writer(f)
        writer.writerow(["id","db","threads","case","fmt","options","io","batch","block",
                         "q_bytes_sha256","lane","exit","stdout","stderr","file",
                         "vs_raw","vs_mapped","vs_A","vs_C"])
        for idx, case in enumerate(cases(root, env), 1):
            db, t, name, data, fmt, opt, io, batch, block = case
            (root / "q.fa").write_bytes(data)
            outputs = {lane: run(root, env, case, lane) for lane in ("N", *LANES)}
            raw = outputs["N"]
            mapped = (raw[0],) + tuple(losat_output_bytes(v) if v is not None else None
                                      for v in raw[1:])
            refs = {"raw":raw, "mapped":mapped, "A":outputs["A"], "C":outputs["C"]}
            for lane, values in outputs.items():
                changes = []
                for kind, ref in refs.items():
                    bad = [key for key,x,y in zip(FIELDS,ref,values) if x != y]
                    changes.append("|".join(bad))
                    if lane != "N" and bad:
                        stats[lane + "/" + kind] += 1
                        diff = {key:first(x,y) for key,x,y in zip(FIELDS,ref,values) if x!=y}
                        d.write(json.dumps(dict(id=idx, lane=lane, reference=kind, diff=diff))+"\n")
                writer.writerow([idx,db,t,name,fmt," ".join(opt),io,batch,block,
                                 fingerprint(data),lane,values[0],*map(fingerprint,values[1:]),
                                 *(changes if lane != "N" else [""]*4)])
                if values[0] == "timeout":
                    stats[lane + "/timeout"] += 1
            f.flush()
            d.flush()
            if idx % 25 == 0:
                print("parity",idx,dict(stats),flush=True)
    print("parity total",idx,dict(stats),flush=True)
    if any(key.endswith("/timeout") for key in stats):
        raise SystemExit("inspect timeouts in parity.csv")


if __name__ == "__main__":
    main()
