#!/usr/bin/env python3
"""Run from repo root with python3 -u scripts/general_compat.py [results].

All inputs are deterministic and synthetic. PATH must resolve the BLAST+
2.17.0+ programs. Each mode's raw output, stdout, stderr and exit status
are compared before any report mapping. A missing file is distinct from
an empty file. Diagnostics from bin/diag are always independent invocations.
"""
from collections import Counter
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import subprocess as sp
import sys
import tempfile

sys.path.insert(0, str(Path("LOSAT/tests").resolve()))
from losat_wording import NCBI_VERSION, losat_bytes, losat_output_bytes

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "results").resolve()
OBJ = OUT / "objects"
OBJ.mkdir(parents=True, exist_ok=True)
ROUTES = OUT / "routes"
ROUTES.mkdir(exist_ok=True)
SEED = 524703
RNG = random.Random(SEED)
EXTRA = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score qseq sseq btop"
CHANNELS = ("file", "stdout", "stderr")
PROGRAMS = ("blastp", "blastx", "tblastn", "tblastx")
VARIANT = os.environ.get("GENERAL_VARIANT", "gd")
assert VARIANT in ("gd","gr","ga")
MATRIX = ["dev", "off", VARIANT]
BASE = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")
        and k not in ("BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE")}
BASE.update(LC_ALL="C", BLAST_USAGE_REPORT="false", NCBI_DONT_USE_NCBIRC="1",
            NCBI_DONT_USE_LOCAL_CONFIG="1")
NCBI = {name: shutil.which(name) for name in
        (*PROGRAMS, "blastn", "makeblastdb", "segmasker", "dustmasker", "blastdbcmd")}
totals = Counter()
by_program = {p: Counter() for p in PROGRAMS + ("blastn",)}
issues = []
known = []
rejected = []
skips = []
def log(kind, **fields):
    manifest.write(json.dumps({"type": kind, **fields}, separators=(",", ":")) + "\n")
    manifest.flush()


def save(data, keep=True):
    if data is None:
        return None
    key = hashlib.sha256(data).hexdigest()
    path = OBJ / (key + ".gz")
    if keep and not path.exists():
        path.write_bytes(gzip.compress(data, compresslevel=3, mtime=0))
    return key


def fa(path, seqs, prefix):
    path.write_text("".join(f">{prefix}{i}\n{seq}\n" for i, seq in enumerate(seqs)))
    keep = path.stat().st_size <= 1_000_000
    return dict(sha256=save(path.read_bytes(), keep), stored=keep, n=len(seqs),
                aa=sum(map(len, seqs)), duplicates=len(seqs) - len(set(seqs)))


def aa(n):
    weights = [20, 3, 13, 16, 9, 17, 5, 14, 14, 23, 6, 10, 11, 10, 13, 16, 13, 16, 3, 8]
    return "".join(RNG.choices("ACDEFGHIKLMNPQRSTVWY", weights, k=n))


def tool(cmd):
    r = sp.run(cmd, env=BASE, capture_output=True, timeout=120)
    log("tool", cmd=cmd, rc=r.returncode, stdout=save(r.stdout), stderr=save(r.stderr))
    if r.returncode:
        raise RuntimeError(f"{cmd}: {r.stderr[:400]!r}")
    return r.stdout



# The positives have homologous segments in either orientation and in all
# three reading frames. Negative controls and unrelated flanks use the same
# amino-acid weights as the main benchmark.
CODON = dict(zip("ACDEFGHIKLMNPQRSTVWYX*",
                 "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT NNN TAA".split()))


def dna(seq, frame, minus):
    coding = "GC"[:frame] + "".join(CODON[x] for x in seq) + "A"
    if minus:
        return coding.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    return coding


def prepare(name, queries, subjects, prog, mask=False):
    query, subject, db = (str(tmp / (name + s)) for s in (".q", ".s", ".db"))
    q_nt = prog in ("blastx", "tblastx", "blastn")
    s_nt = prog in ("tblastn", "tblastx", "blastn")
    if q_nt:
        queries = [dna(s, i % 3, i % 2) for i, s in enumerate(queries)]
    if s_nt:
        subjects = [dna(s, (i+1) % 3, i % 2 == 0) for i, s in enumerate(subjects)]
    log("input", name=name, query=fa(Path(query), queries, "q"),
        subject=fa(Path(subject), subjects, "s"), query_nt=q_nt, subject_nt=s_nt)
    make = [NCBI["makeblastdb"], "-in", subject, "-dbtype", "nucl" if s_nt else "prot",
            "-blastdb_version", "4", "-out", db, "-title", name]
    if mask:
        filename = str(tmp / (name + ".asnb"))
        masker = "dustmasker" if s_nt else "segmasker"
        tool([NCBI[masker], "-in", subject, "-parse_seqids", "-outfmt",
              "maskinfo_asn1_bin", "-out", filename])
        make += ["-parse_seqids", "-mask_data", filename]
    tool(make)
    args = ["-query", query, "-db", db]
    if mask:
        info = tool([NCBI["blastdbcmd"], "-db", db, "-info"])
        ident = re.search(rb"(?im)^\s*(\d+)\s+(?:seg|dust)\S*", info)
        if not ident:
            raise RuntimeError(f"Missing masking algorithm id: {info[:700]!r}")
        return args, ident.group(1).decode()
    return args


def run(name, prog, mode, args, env, diagnostic=False):
    command = ([NCBI[prog]] if mode == "ncbi" else
               ["bin/base" if mode == "dev" else "bin/diag" if diagnostic else "bin/trial", prog])
    output = tmp / "report"
    output.unlink(missing_ok=True)
    params = dict(env)
    if mode == VARIANT:
        params["LOSAT_X_DEADLINE"] = VARIANT
    if diagnostic:
        params["LOSAT_DEAD_STATS"] = "1"
    try:
        r = sp.run(command + args, capture_output=True, env={**BASE, **params}, timeout=60)
    except sp.TimeoutExpired as e:
        issues.append([name, mode, "timeout", diagnostic])
        r = sp.CompletedProcess(command + args, 124, e.stdout or b"", e.stderr or b"")
    values = (output.read_bytes() if output.exists() else None, r.stdout, r.stderr)
    log("run", name=name, mode=mode, diagnostic=diagnostic, cmd=command + args, env=params,
        rc=r.returncode, **dict(zip(CHANNELS, map(save, values))))
    if diagnostic:
        (ROUTES / f"{name}.stderr").write_bytes(r.stderr)
    return (r.returncode, *values)


def mapped(r):
    return (r[0], losat_output_bytes(r[1]) if r[1] is not None else None,
            losat_output_bytes(r[2]), losat_bytes(r[3]))


def diff(ref, got, tabular):
    changes = {}
    if ref[0] != got[0]:
        changes["exit"] = [ref[0], got[0]]
    for channel, a, b in zip(CHANNELS, ref[1:], got[1:]):
        if a == b:
            continue
        if a is None or b is None:
            changes[channel] = {"missing": "ref" if a is None else "actual"}
            continue
        pos = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        detail = {"sizes": [len(a), len(b)], "offset": pos, "line": 1 + a.count(b"\n", 0, pos),
                  "ref": a[max(0, pos-20):pos+70].decode(errors="replace"),
                  "actual": b[max(0, pos-20):pos+70].decode(errors="replace")}
        if tabular and channel != "stderr":
            x, y = ([row for row in buf.splitlines() if row and not row.startswith(b"#")]
                    for buf in (a, b))
            cx, cy = Counter(x), Counter(y)
            detail.update(rows=[len(x), len(y)], order_only=x != y and cx == cy,
                          missing=sum((cx-cy).values()), extra=sum((cy-cx).values()))
            for i, (u, v) in enumerate(zip(x, y)):
                if u != v:
                    detail["first_row"] = i + 1
                    detail["fields_changed"] = [j+1 for j, (l, r) in
                                                enumerate(zip(u.split(b"\t"), v.split(b"\t"))) if l != r]
                    break
        changes[channel] = detail
    return changes


def check(prog, label, data, fmt="6", nt=1, flags=(), env=None, stdout=False, diag=True):
    name = f"{prog}-{label}"
    args = [*data, "-num_threads", str(nt), "-outfmt", fmt, *flags]
    if not stdout:
        args += ["-out", str(tmp / "report")]
    env = env or {}
    runs = {m: run(name, prog, m, args, env) for m in ["ncbi", *MATRIX]}
    oracle, dev, off, gd = (runs[m] for m in ("ncbi", *MATRIX))
    official = mapped(oracle)
    target = 2 if stdout else 1
    if diag:
        d = run(name, prog, VARIANT, args, env, diagnostic=True)
        if gd[:3] != d[:3]:
            issues.append([name, VARIANT, "diagnostic-changed-output"])
    if dev[0] != 0 or oracle[0] != 0:
        rejected.append([name, oracle[0], dev[0]])
    elif dev != official:
        known.append(name)
    if label.startswith("panel-") and not dev[0] and not dev[target]:
        issues.append([name, "dev", "empty-main-output"])
    stats = Counter(cases=1, base_raw_equal=int(dev == oracle), base_wording_equal=int(dev == official),
                    base_success=int(dev[0] == oracle[0] == 0), gd_vs_off=int(gd == off))
    for mode in MATRIX:
        r = runs[mode]
        raw, wording, delta, change = [diff(x, r, fmt[0] in "67")
                                       for x in (oracle, official, dev, off)]
        if delta:
            verdict = "dev-delta"
            issues.append([name, mode, "vs-dev"])
        elif oracle[0] or dev[0]:
            verdict = "base-nonzero"
        elif wording:
            verdict = "existing-difference"
        elif raw:
            verdict = "wording-only"
        else:
            verdict = "identical"
        log("compare", name=name, mode=mode, raw=raw, wording=wording, vs_dev=delta,
            vs_off=change, verdict=verdict)
        report = r[target] or b""
        csvout.writerow([name, fmt, nt, "stdout" if stdout else "file", mode, r[0],
                         len(report), report.count(b"\n"), int(not raw), int(not wording),
                         int(not delta), *("|".join(d) for d in (raw, wording, delta)),
                         *[save(x) for x in r[1:]], prog, oracle[0], dev[0], int(not change),
                         "|".join(change), verdict])
        stats["ncbi_comparisons"] += 1
        stats["ncbi_raw_equal"] += int(not raw)
        stats["ncbi_wording_equal"] += int(not wording)
        stats["successful_wording_equal"] += int(not wording and r[0] == 0)
        if mode != "dev":
            stats["dev_comparisons"] += 1
            stats["dev_equal"] += int(not delta)
    table.flush()
    totals.update(stats)
    by_program[prog].update(stats)
    print("COMPAT", name, "rc", [r[0] for r in runs.values()], "raw", dev == oracle,
          "mapped", dev == official, "off", dev == off, "gd", dev == gd, flush=True)


def suite(prog, q, s):
    panel = prepare(prog, q, s, prog)
    if prog == "blastn":
        for nt in (1, 4):
            check(prog, f"standard-{nt}", panel, nt=nt, flags=["-task", "blastn"])
        return
    for label, fmt in [("6", "6"), ("ext", EXTRA), ("7", "7"), ("0", "0"), ("1", "1")]:
        for nt in (1, 4):
            for dest in ("file", "stdout"):
                check(prog, f"panel-{label}-{nt}-{dest}", panel, fmt, nt,
                      stdout=dest == "stdout", diag=(label == "6" and dest == "file"))
    tiny = prepare(prog + "-tiny", q[:2], [q[0], q[1], q[0][1:]], prog)
    for label, opts in [
        ("word2", ["-word_size", "2", "-threshold", "9"]),
        ("word4", ["-word_size", "4", "-threshold", "16"]),
        ("window3", ["-window_size", "3"]),
        ("one-hit", ["-window_size", "0"]),
        ("matrix80", ["-matrix", "BLOSUM80"]),
        ("matrix45", ["-matrix", "BLOSUM45"]),
    ]:
        check(prog, label, tiny, EXTRA, flags=opts)
    for label, opts in [
        ("threshold", ["-threshold", "14"]),
        ("window20", ["-window_size", "20"]),
        ("window80", ["-window_size", "80"]),
        ("explicit", ["-word_size", "3", "-threshold", "11", "-window_size", "40",
                      "-matrix", "BLOSUM62"]),
        ("seg-ties", ["-seg", "yes", "-max_target_seqs", "5"]),
        ("seg-off", ["-seg", "no"]),
        ("empty", ["-evalue", "1e-160"]),
    ]:
        check(prog, label, panel, EXTRA, nt=4, flags=opts)
    if prog != "tblastx":
        check(prog, "ungapped", panel, EXTRA, flags=["-ungapped", "-comp_based_stats", "0"])
        check(prog, "fast", tiny, EXTRA, nt=4, flags=["-task", prog + "-fast"])
    if prog == "blastp":
        check(prog, "short", prepare(prog + "-short", [x[:18] for x in q[:3]], s[:7], prog),
              EXTRA, flags=["-task", "blastp-short"])
    if prog in ("blastx", "tblastx"):
        check(prog, "strand", panel, EXTRA, flags=["-strand", "minus", "-query_gencode", "2"])
    if prog in ("tblastn", "tblastx"):
        check(prog, "dbcode", panel, EXTRA, flags=["-db_gencode", "2"])
    # Odd tails, tiny subjects, repeated words, far and near ring returns,
    # hits on both sides of a query batch boundary and query-offset ties.
    edge = prepare(prog + "-edge", q[:4] + [q[2]] * 15 + [q[3]] * 16 + [q[1]] * 17,
                   ["M", "AC", "FTW"] + [q[2][0:i] for i in (7, 8, 9, 15, 16, 17, 31, 32, 33)]
                   + [q[3], q[1], q[2], q[0]], prog)
    check(prog, "edge", edge, EXTRA, env={"BATCH_SIZE": "512"})
    check(prog, "tails", edge, EXTRA)
    # The repeated words above need not reach dense-table SIMD dispatch.
    # A larger independent panel also exercises the actual selected route.
    dense = prepare(prog + "-dense", q[:4] + [aa(72) for _ in range(220)], s[:8], prog)
    check(prog, "dense", dense, EXTRA, nt=1)
    try:
        data, alg = prepare(prog + "-mask", q[:5], [q[0] + "P" * 80 + q[1], q[2]], prog, True)
    except (OSError, RuntimeError, TypeError, sp.TimeoutExpired) as e:
        skips.append([prog, "db-mask", str(e)])
    else:
        for method in ("hard", "soft"):
            check(prog, method + "-mask", data, EXTRA, flags=[f"-db_{method}_mask", alg])


if __name__ == "__main__":
    with (OUT / "manifest.jsonl").open("w") as manifest, (OUT / "compat.csv").open("w", newline="") as table, \
            tempfile.TemporaryDirectory(prefix="general-", dir=".") as directory:
        tmp = Path(directory)
        csvout = csv.writer(table)
        csvout.writerow(["case", "fmt", "threads", "dest", "mode", "rc", "bytes", "lines",
                         "raw_equal", "wording_equal", "dev_equal", "raw_diff", "wording_diff",
                         "dev_diff", "file_sha256", "stdout_sha256", "stderr_sha256", "program",
                         "ncbi_rc", "dev_rc", "off_equal", "off_diff", "verdict"])
        programs = PROGRAMS + (("blastn",) if NCBI["blastn"] else ())
        versions = {n: tool([NCBI[n], "-version"]).decode() for n in (*programs, "makeblastdb")}
        log("start", seed=SEED, versions=versions, modes=MATRIX, python=sys.version)
        if any(x.split()[1] != "2.17.0+" for x in versions.values()) or NCBI_VERSION != b"2.17.0+":
            raise SystemExit(f"Check BLAST+ versions: {versions!r}, {NCBI_VERSION!r}")
        queries = [aa(n) for n in (60, 67, 72, 83, 49, 105, 31, 61, 94, 76, 59, 72)]
        queries[6] = queries[6][:10] + "XXX" + queries[6][13:]
        queries[7] = queries[7][:14] + "WQP" * 10 + queries[7][44:]
        queries[8] = queries[8][:22] + "A" * 22 + queries[8][44:]
        queries[-1] = queries[2]
        subjects = queries[:6] + [queries[0]] * 4 + [queries[6], queries[7], queries[8]]
        subjects += [queries[3][:32] + "M" + queries[3][34:], aa(43), aa(100), aa(1024)]
        for program in programs:
            suite(program, queries, subjects)
        summary = dict(totals=totals, by_program=by_program, issues=issues, known=known,
                       nonzero=rejected, skipped=skips, modes=MATRIX, versions=versions)
        (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        log("summary", **summary)
        print("COMPAT_SUMMARY", json.dumps(summary))
        if issues:
            raise SystemExit("See compatibility discrepancies")
