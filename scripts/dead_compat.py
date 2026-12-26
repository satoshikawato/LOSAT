#!/usr/bin/env python3
"""Run in repo root: python3 -u scripts/dead_compat.py DEV TRIAL OUT.

Set NCBI_BIN or PATH to the 2.17.0+ programs. Raw bytes (including stderr)
are in objects/<sha256>.gz. A missing file is distinct from an empty file.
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

DEV, TRIAL, OUT = (Path(x).resolve() for x in sys.argv[1:4])
OBJ = OUT / "objects"
OBJ.mkdir(parents=True, exist_ok=True)
ROUTES = OUT / "routes"
ROUTES.mkdir(exist_ok=True)
SEED = 524703
RNG = random.Random(SEED)
EXTRA = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score qseq sseq btop"
CHANNELS = ("file", "stdout", "stderr")
MODES = os.getenv("DEAD_COMPAT_MODES", "b c cf d").split()
MATRIX = ["dev", "off", *MODES, "ctl20", *(x + "20" for x in MODES)]
if os.getenv("DEAD_TEN"):
    MATRIX = ["dev", "off", "d", "ctl10", "d10"]
if os.getenv("DEAD_SPLITS"):
    from dead_bench import EXTRA_MODES, extra_settings
    MATRIX = ["dev","d",*EXTRA_MODES]
BASE = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")
        and k not in ("BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE")}
BASE.update(LC_ALL="C", BLAST_USAGE_REPORT="false", NCBI_DONT_USE_NCBIRC="1",
            NCBI_DONT_USE_LOCAL_CONFIG="1")
NCBI = {n: (str(Path(os.environ["NCBI_BIN"]) / n) if os.environ.get("NCBI_BIN")
            else shutil.which(n)) for n in ("blastp", "makeblastdb", "segmasker", "blastdbcmd")}
issues = []
totals = Counter()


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


def prepare(name, queries, subjects, mask=False):
    query, subject, db = (str(tmp / (name + s)) for s in (".q", ".s", ".db"))
    log("input", name=name, query=fa(Path(query), queries, "q"),
        subject=fa(Path(subject), subjects, "s"))
    make = [NCBI["makeblastdb"], "-in", subject, "-dbtype", "prot",
            "-blastdb_version", "4", "-out", db, "-title", name]
    if mask:
        filename = str(tmp / "seg.asnb")
        tool([NCBI["segmasker"], "-in", subject, "-parse_seqids", "-outfmt",
              "maskinfo_asn1_bin", "-out", filename])
        make += ["-parse_seqids", "-mask_data", filename]
    tool(make)
    args = ["-query", query, "-db", db]
    if mask:
        info = tool([NCBI["blastdbcmd"], "-db", db, "-info"])
        ident = re.search(rb"(?im)^\s*(\d+)\s+seg\S*", info)
        if not ident:
            raise RuntimeError(f"Missing SEG algorithm id: {info[:700]!r}")
        return args, ident.group(1).decode()
    return args


def settings(mode):
    if mode in ("ncbi", "dev"):
        return {}
    if os.getenv("DEAD_SPLITS") and mode in EXTRA_MODES:
        return extra_settings(mode)
    split = mode.endswith(("10","20"))
    opts = dict(LOSAT_X_BPQBLOCK=mode[-2:]+"000", LOSAT_X_BPLKPAHEAD="0", LOSAT_X_BPLK16="1") if split else {}
    opts["LOSAT_X_DEADLINE"] = "off" if mode.startswith("ctl") else mode[:-2] if split else mode
    return opts


def run(name, mode, args, env, diagnostic=False):
    command = ([NCBI["blastp"]] if mode == "ncbi" else
               [str(DEV if mode == "dev" else (os.getenv("DEAD_DIAG",TRIAL) if diagnostic else TRIAL)), "blastp"])
    output = tmp / "report"
    output.unlink(missing_ok=True)
    opts = settings(mode)
    if "BATCH_SIZE" in env:
        opts.pop("BATCH_SIZE",None)
    env = {**env, **opts}
    if diagnostic:
        env["LOSAT_DEAD_STATS"] = "1"
    r = sp.run(command + args, capture_output=True, env={**BASE, **env}, timeout=180)
    values = (output.read_bytes() if output.exists() else None, r.stdout, r.stderr)
    log("run", name=name, mode=mode, diagnostic=diagnostic, cmd=command + args, env=env,
        rc=r.returncode, **dict(zip(CHANNELS, map(save, values))))
    if diagnostic:
        (ROUTES / f"{name}-{mode}.stderr").write_bytes(r.stderr)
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


def check(name, data, fmt="6", nt=1, flags=(), env=None, stdout=False, empty=False, diag=False):
    args = [*data, "-num_threads", str(nt), "-outfmt", fmt, *flags]
    if "-evalue" not in flags and name != "tiny":
        args += ["-evalue", "1e-4"]
    if not stdout:
        args += ["-out", str(tmp / "report")]
    env = env or {}
    oracle = run(name, "ncbi", args, env)
    official = mapped(oracle)
    dev = run(name, "dev", args, env)
    target = 2 if stdout else 1
    if oracle[0] != 0 or dev[0] != 0:
        issues.append([name, "base-exit", oracle[0], dev[0]])
    if dev[target] is None or bool(dev[target]) == empty:
        issues.append([name, "expected-empty" if empty else "expected-hits"])
    for mode in MATRIX:
        r = dev if mode == "dev" else run(name, mode, args, env)
        if diag and mode != "dev":
            d = run(name, mode, args, env, diagnostic=True)
            if r[:3] != d[:3]:
                issues.append([name, "diagnostic-changed-output", mode])
        raw, wording, delta = [diff(x, r, fmt[0] in "67") for x in (oracle, official, dev)]
        log("compare", name=name, mode=mode, raw=raw, wording=wording, vs_dev=delta)
        report = r[target] or b""
        csvout.writerow([name, fmt, nt, "stdout" if stdout else "file", mode, r[0],
                         len(report), report.count(b"\n"), int(not raw), int(not wording),
                         int(not delta), *("|".join(d) for d in (raw, wording, delta)),
                         *[save(x) for x in r[1:]]])
        totals["ncbi_comparisons"] += 1
        totals["ncbi_raw_equal"] += int(not raw)
        totals["ncbi_wording_equal"] += int(not wording)
        if mode != "dev":
            totals["dev_comparisons"] += 1
            totals["dev_equal"] += int(not delta)
        if delta:
            issues.append([name, "vs-dev", mode])
    table.flush()
    totals["cases"] += 1
    totals["base_raw_equal"] += int(dev == oracle)
    totals["base_wording_equal"] += int(dev == official)
    print("COMPAT", name, "raw", dev == oracle, "mapped", dev == official,
          "issues", len(issues), flush=True)


def width_suite():
    q = [aa(100) for _ in range(401)]
    # In addition to order tests, observe actual table widths before and after
    # query splitting. Keep the small input with a 32-bit lookup as a control.
    for span in (65534,65535,65536):
        a=aa(span)
        for label,seqs in [('single',[a]),('group',[a[:32000],a[32001:]])]:
            name=f"span-{span}-{label}"
            data=prepare(name,seqs,[a[:150],a[-120:],a[9000:9240]])
            check(name,data,EXTRA,env={"CHUNK_SIZE":"250000","BATCH_SIZE":"100000"},diag=True)
    seqs=[aa(100) for _ in range(401)]
    data=prepare("wide",seqs,[seqs[i] for i in (0,1,101,398,400)])
    check("wide",data,EXTRA,env={"LOSAT_X_BPLK16":"0"},diag=True)
    # Short, just in range, out of range, short again. The order on one
    # thread is important, so exercise both directions on the same table.
    a=aa(32627)+q[2]
    b=q[3]+aa(32628)
    m=[q[0],a,b,q[1],q[4],aa(65830)+q[5],q[6],q[7]]
    data=prepare("width-switch",q[:250],m)
    for nt in (1,4):
        check(f"width-switch-{nt}",data,EXTRA,nt,diag=True)
    data=prepare("width-reverse",q[:250],m[::-1])
    check("width-reverse",data,EXTRA,diag=True)


def suite():
    q = [aa(100) for _ in range(401)]
    q[199] = q[200] = q[399] = q[0]
    q[203] = q[203][:25] + "XBZJ" * 5 + q[203][45:]
    q[201] = q[201][:15] + "WQP" * 20 + q[201][75:]
    q[299] = "A" * 45 + q[299][45:]
    s = [q[0]] * 13 + [q[203], q[201], q[299], q[-1], q[398], q[298], q[301], q[198], q[205]]
    s += [q[30][:50] + "GPS" + q[30][51:], "CDE", "BZJX"]
    s += [aa(i) for i in (4, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128, 255, 256, 257)]
    data = prepare("panel", q, s)
    for label, fmt in [("6", "6"), ("ext", EXTRA), ("7", "7"), ("0", "0"), ("1", "1")]:
        for nt in (1, 4):
            for dest in ("file", "stdout"):
                check(f"panel-{label}-{nt}-{dest}", data, fmt, nt, stdout=dest == "stdout",
                      diag=(label == "6" and nt == 1 and dest == "file"))
    check("seg-ties", data, "7", 4, ["-seg", "yes", "-max_target_seqs", "5"])
    check("frequent", data, EXTRA, 4, ["-seg", "no", "-comp_based_stats", "0"], stdout=True)
    check("empty", data, flags=["-evalue", "1e-140"], empty=True)
    check("window20", data, flags=["-window_size", "20"], diag=True)
    check("threshold12", data, flags=["-threshold", "12"], diag=True)
    check("scalar", data, env={"LOSAT_X_BPDIAG_SIMD": "0"}, diag=True)
    check("perhit-original",data,env={"LOSAT_X_BPDIAG":"0","LOSAT_X_BPHITBF":"0"},diag=True)
    check("no-sentinel", data, env={"LOSAT_X_BPUNGAPSENT":"0"},diag=True)
    check("no-bpdiag", data, env={"LOSAT_X_BPDIAG": "0"}, diag=True)
    check("no-masked", data, env={"LOSAT_X_BPMASKED": "0"}, diag=True)
    check("no-defer", data, env={"LOSAT_X_BPDEFER": "0"}, diag=True)
    masked = prepare("masked", ["A" * 100] * 200 + q[200:345], s[:20])
    check("masked", masked, flags=["-seg", "yes"], diag=True)
    check("subject-66k", prepare("subject-66k", q[:250], [
        aa(65521) + q[201] + q[0] + aa(900), q[222]]), EXTRA, diag=True)
    for span in (65534, 65535, 65536):
        seq = [aa(10000) for _ in range(5)] + [aa(span - 50005)]
        assert sum(map(len, seq)) + len(seq) - 1 == span
        seq += [aa(10000) for _ in range(3)]
        edge = prepare("edge" + str(span), seq, [seq[5][-120:], seq[6][:90], seq[8][-90:]])
        check(f"edge-{span}", edge, EXTRA, env={"CHUNK_SIZE": "250000"}, diag=True)
    one = aa(85000)
    check("long-single", prepare("long-single", [one], [one[:150], one[9850:10150], one[-120:]]),
          EXTRA, diag=True)
    small = [aa(40) for _ in range(17)]
    small[5] = small[0]
    tiny = prepare("tiny", small, [small[0], small[3], small[8], small[13]])
    check("tiny", tiny, EXTRA, env={"BATCH_SIZE": "80"}, diag=True)
    short = prepare("short", small, [small[0], "W", "MX", small[9]])
    check("short", short, EXTRA, env={"BATCH_SIZE": "80"}, diag=True)
    check("word2", tiny, flags=["-word_size", "2"], diag=True)
    # MAX_DBSEQ_LEN is 5,000,000 aa. Span the 100-aa overlap and revisit the ring.
    longseq = aa(4_999_885) + q[3] + q[4] + aa(777) + q[9]
    check("split-subject", prepare("split-subject", [q[3] + q[4], q[9]], [longseq, q[9]]),
          EXTRA, diag=True)
    try:
        masked_db, alg = prepare("segdb", q[:201], [q[0] + "P" * 80 + q[1], q[2]], mask=True)
    except (OSError, RuntimeError, TypeError) as e:
        issues.append(["segdb", str(e)])
        return
    for kind in ("hard", "soft"):
        check(kind + "-mask", masked_db, flags=[f"-db_{kind}_mask", alg], diag=True)


if __name__ == "__main__":
    with (OUT / "manifest.jsonl").open("w") as manifest, (OUT / "compat.csv").open("w", newline="") as table, \
            tempfile.TemporaryDirectory(prefix="dead-", dir=".") as directory:
        tmp = Path(directory)
        csvout = csv.writer(table)
        csvout.writerow(["case", "fmt", "threads", "dest", "mode", "rc", "bytes", "lines",
                         "raw_equal", "wording_equal", "dev_equal", "raw_diff", "wording_diff",
                         "dev_diff", "file_sha256", "stdout_sha256", "stderr_sha256"])
        versions = {n: tool([NCBI[n], "-version"]).decode() for n in ("blastp", "makeblastdb")}
        log("start", seed=SEED, versions=versions, modes=MATRIX, python=sys.version)
        if any(x.split()[1] != "2.17.0+" for x in versions.values()) or NCBI_VERSION != b"2.17.0+":
            raise SystemExit(f"Check BLAST+ versions: {versions!r}, {NCBI_VERSION!r}")
        if os.getenv('DEAD_WIDTH'):
            width_suite()
        else:
            suite()
        summary = dict(totals=dict(totals), issues=issues, modes=MATRIX, versions=versions)
        (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        log("summary", **summary)
        print("COMPAT_SUMMARY", json.dumps(summary))
        if issues:
            raise SystemExit("See compatibility discrepancies")
