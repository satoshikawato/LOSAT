#!/usr/bin/env python3
"""Compare the CLI with dev and a single BLAST+ installation. Run from repo root.

python3 -u scripts/seed_compat.py
NCBI_BIN may name the directory containing blastp and makeblastdb.
Each .gz under results/compat/objects is named by the SHA-256 of its raw bytes.
No diagnostic run supplies the bytes used in the compatibility comparisons.
"""
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path("LOSAT/tests").resolve()))
from losat_wording import NCBI_VERSION, losat_bytes, losat_output_bytes

OUT = Path("results/compat")
OBJ = OUT / "objects"
OBJ.mkdir(parents=True, exist_ok=True)
TMP = Path("compat-input")
TMP.mkdir(exist_ok=True)
MANIFEST = (OUT / "manifest.jsonl").open("w")
SEED = 524703
RNG = random.Random(SEED)
EXTRA = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score qseq sseq btop"
CHANNELS = ("output", "stdout", "stderr")
MATRIX = ["dev", "off", "split", "whole", "tile", "direct", "buffer", "dense"]
BASE_ENV = {k: v for k, v in os.environ.items()
            if not k.startswith("LOSAT_") and k not in ("BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE")}
BASE_ENV.update(LC_ALL="C", BLAST_USAGE_REPORT="false")
NCBI = {n: str(Path(os.environ["NCBI_BIN"]) / n) if os.environ.get("NCBI_BIN")
        else shutil.which(n) for n in ("blastp", "makeblastdb")}


def log(kind, echo=True, **fields):
    line = json.dumps({"type": kind, **fields}, separators=(",", ":"))
    MANIFEST.write(line + "\n")
    MANIFEST.flush()
    if echo:
        print("SEEDCOMPAT " + line, flush=True)


def save(data):
    if data is None:
        return None
    key = hashlib.sha256(data).hexdigest()
    path = OBJ / (key + ".gz")
    if not path.exists():
        path.write_bytes(gzip.compress(data, compresslevel=3, mtime=0))
    return key


def fa(path, seqs, prefix):
    path.write_text("".join(f">{prefix}{i}\n{seq}\n" for i, seq in enumerate(seqs)))
    return {"sha": save(path.read_bytes()), "n": len(seqs), "aa": sum(map(len, seqs)),
            "duplicates": len(seqs) - len(set(seqs))}


def random_aa(n):
    weights = [20, 3, 13, 16, 9, 17, 5, 14, 14, 23, 6, 10, 11, 10, 13, 16, 13, 16, 3, 8]
    return "".join(RNG.choices("ACDEFGHIKLMNPQRSTVWY", weights, k=n))


def prepare(name, queries, subjects):
    qpath = TMP / (name + ".q")
    spath = TMP / (name + ".s")
    db = str(TMP / (name + ".db"))
    qry = fa(qpath, queries, "q")
    subj = fa(spath, subjects, "s")
    cmd = [NCBI["makeblastdb"], "-in", str(spath), "-dbtype", "prot",
           "-blastdb_version", "4", "-out", db, "-title", name]
    subprocess.run(cmd, env=BASE_ENV, stdout=subprocess.DEVNULL, check=True)
    log("input", name=name, queries=qry, subjects=subj, make=cmd)
    return ["-query", str(qpath), "-db", db]


def configs(mode, panel, width):
    if mode in ("dev", "off", "ncbi"):
        return {}
    tile = mode in ("tile", "direct", "buffer", "dense")
    env = dict(LOSAT_X_BPQBLOCK=str(width * 10000 if mode == "split" else panel),
               LOSAT_X_BPLKPAHEAD="0", LOSAT_X_BPLK16="1",
               LOSAT_TILE_BATCHES=str(width if tile else 0), LOSAT_TILE_KIB="64")
    if mode in ("direct", "buffer", "dense"):
        env["LOSAT_SEED_MODE"] = mode
    return env


def execute(name, mode, args, env, diagnosis=False):
    cmd = ([NCBI["blastp"]] if mode == "ncbi" else
           ["bin/base" if mode == "dev" else "bin/trial", "blastp"])
    output = TMP / "report"
    output.unlink(missing_ok=True)
    if diagnosis:
        env = {**env, "LOSAT_TILE_STATS": "1"}
    result = subprocess.run(cmd + args, capture_output=True, env={**BASE_ENV, **env}, timeout=180)
    outputs = (output.read_bytes() if output.exists() else None, result.stdout, result.stderr)
    log("run", echo=False, name=name, mode=mode, diagnosis=diagnosis, cmd=cmd + args, env=env,
        rc=result.returncode, **dict(zip(CHANNELS, map(save, outputs))))
    return (result.returncode, *outputs)


def mapped(run, normalize_banner=False):
    def translate(output):
        if output is None:
            return None
        if normalize_banner and observed != NCBI_VERSION:
            # Report this *separately* when Ubuntu ships a different release.
            output = re.sub(rb"(?m)^((?:# )?BLASTP )" + re.escape(observed) + rb"(?=$)",
                            lambda m: m[1] + NCBI_VERSION, output)
        return losat_output_bytes(output)

    return run[0], translate(run[1]), translate(run[2]), losat_bytes(run[3])


def different(ref, got, tabular):
    differences = {}
    if ref[0] != got[0]:
        differences["exit"] = [ref[0], got[0]]
    for channel, a, b in zip(CHANNELS, ref[1:], got[1:]):
        if a == b:
            continue
        if a is None or b is None:
            differences[channel] = {"missing": "ref" if a is None else "actual"}
            continue
        pos = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        detail = {"sizes": [len(a), len(b)], "offset": pos, "line": 1 + a.count(b"\n", 0, pos),
                  "ref": a[max(0, pos-20):pos+70].decode(errors="replace"),
                  "actual": b[max(0, pos-20):pos+70].decode(errors="replace")}
        if tabular and channel != "stderr":
            # Never replace the strict comparison with an unordered one.
            x, y = ([line for line in buf.splitlines() if line and not line.startswith(b"#")]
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
        differences[channel] = detail
    return differences


totals = Counter()
issues = []


def check(name, data, fmt="6", nt=4, flags=(), panel=40000, width=2, extra_env=None,
          expect=True, to_stdout=False, empty=False):
    if name != "tiny" and "-evalue" not in flags:
        flags = [*flags, "-evalue", "1e-4"]
    opts = [*data, "-num_threads", str(nt), "-outfmt", fmt, *flags]
    if not to_stdout:
        opts.extend(["-out", str(TMP / "report")])
    tabular = fmt[0] in "67"
    outputs = {}
    routes = {}
    traces = {}
    for mode in ["ncbi", *MATRIX]:
        env = {**(extra_env or {}), **configs(mode, panel, width)}
        outputs[mode] = execute(name, mode, opts, env)
        if mode not in ("direct", "buffer", "dense", "tile"):
            continue
        if name == "tiny":
            env["LOSAT_SEED_TRACE"] = "1"
        diag = execute(name, mode, opts, env, diagnosis=True)
        if name == "tiny":
            traces[mode] = [l for l in diag[3].splitlines()
                            if l.startswith((b"[WORD]", b"[TWO]", b"[EXT]", b"[INIT]"))]
        lines = [s.decode(errors="replace") for s in diag[3].splitlines()
                 if s.startswith((b"[SEED", b"[TILES", b"[TABLE", b"[BOUND", b"[FALLBACK"))]
        active = sum(bool(re.search(r"\bparts=[2-9]\b", s)) if mode == "tile"
                     else s.startswith("[SEED] mode=" + mode) for s in lines)
        routes[mode] = active
        if diag[:3] != outputs[mode][:3]:
            issues.append([name, "instrumented-output-diff", mode])
        if expect is True and not active:
            issues.append([name, "route-not-reached", mode])
        if expect is False and mode in ("direct", "buffer", "dense") and active:
            issues.append([name, "expected-fallback", mode])
        if mode == "direct" or (not active and expect is True):
            log("route", name=name, mode=mode, diagnostic=lines[:6])
    if traces:
        ref = traces["tile"]
        counts = Counter(l.split()[0].decode() for l in ref)
        if not all(counts[c] for c in ("[WORD]", "[TWO]", "[EXT]", "[INIT]")):
            issues.append([name, "missing-trace-stage", dict(counts)])
        for mode, seq in traces.items():
            index = next((i for i, (a, b) in enumerate(zip(ref, seq)) if a != b),
                         min(len(ref), len(seq)))
            mismatch = None
            if ref != seq:
                mismatch = dict(event=index, tile=str(ref[index:index+1]), actual=str(seq[index:index+1]))
                issues.append([name, "trace-diff", mode])
            log("trace", mode=mode, counts=dict(counts), first_diff=mismatch,
                sha=save(b"\n".join(seq) + b"\n"))
    dev, ncbi = outputs["dev"], outputs["ncbi"]
    exact = mapped(ncbi)
    banner = mapped(ncbi, True)
    target = dev[2 if to_stdout else 1]
    if not all(r[0] == 0 for r in outputs.values()):
        issues.append([name, "exit", {k: r[0] for k, r in outputs.items() if r[0]}])
    if target is None or (empty and target) or (not empty and not target):
        issues.append([name, "empty-output-check"])
    base_delta = different(banner, dev, tabular)
    new = {}
    for mode in MATRIX:
        out = outputs[mode]
        raw = different(ncbi, out, tabular)
        official = different(exact, out, tabular)
        residual = different(banner, out, tabular)
        delta = different(dev, out, tabular)
        log("compare", echo=False, name=name, mode=mode, vs_dev=delta, ncbi_raw=raw,
            ncbi_wording=official, ncbi_release_header_then_wording=residual)
        if delta:
            new[mode] = delta
            issues.append([name, "vs-dev", mode])
        totals["ncbi_comparisons"] += 1
        totals["ncbi_raw_equal"] += int(not raw)
        totals["ncbi_wording_equal"] += int(not official)
        totals["ncbi_header_wording_equal"] += int(not residual)
        if mode != "dev":
            totals["dev_comparisons"] += 1
            totals["dev_equal"] += int(not delta)
    totals["cases"] += 1
    totals["active_direct_cases"] += int(routes["direct"] > 0)
    totals["active_buffer_cases"] += int(routes["buffer"] > 0)
    log("case", name=name, fmt=fmt, nt=nt, flags=flags, panel=panel, width=width, active=routes,
        rc=[ncbi[0], dev[0]], nbytes=len(target or b""), nl=(target or b"").count(b"\n"),
        dev_raw=dev == ncbi, dev_wording=dev == exact, dev_residual=base_delta, new=new)


def suite():
    # Ten complete 10k-aa batches, one final record, repeated queries crossing
    # tile boundaries, non-canonical letters, a high-frequency word and OID ties.
    q = [random_aa(100) for _ in range(1001)]
    q[199] = q[200] = q[500] = q[999] = q[0]
    q[203] = q[203][:25] + "XBZJ" * 5 + q[203][45:]
    q[401] = q[401][:15] + "WQP" * 20 + q[401][75:]
    q[799] = "A" * 45 + q[799][45:]
    s = [q[0]] * 13 + [q[203], q[401], q[799], q[-1], q[898], q[498], q[501], q[198], q[205]]
    # One mismatch and an indel straddling the middle of a full-length hit.
    s.extend([q[30][:50] + "GPS" + q[30][51:], "CDE", "BZJX"])
    s.extend(random_aa(i) for i in [4, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128,
                                   255, 256, 257])
    data = prepare("panel", q, s)
    for label, fmt in [("6", "6"), ("ext", EXTRA), ("7", "7"), ("0", "0"), ("1", "1")]:
        for nt in (1, 4):
            check(f"panel-{label}-{nt}", data, fmt, nt, panel=100000 if nt == 4 else 40000,
                  width=5 if nt == 4 else 2)
    check("seg-ties", data, "7", 4, ["-seg", "yes", "-max_target_seqs", "5"])
    check("stdout", data, EXTRA, 4, ["-seg", "no", "-comp_based_stats", "0"], to_stdout=True)
    check("empty-hit", data, "6", 1, ["-evalue", "1e-140"], empty=True)
    check("different-window", data, "6", 4, ["-window_size", "20"], expect=False)
    check("threshold", data, "6", 4, ["-threshold", "12"], expect=False)
    # One tile has no eligible words at all after masking.
    masked = prepare("masked", ["A" * 100] * 200 + q[200:545], s[:20])
    check("masked", masked, "6", 4, ["-seg", "yes"], expect=None)
    check("large-subject", prepare("large-subject", q[:601], [
        random_aa(65521) + q[201] + q[0] + random_aa(900), q[400]]), EXTRA)
    for span in (65534, 65535, 65536):
        # Six records plus five sentinels. CHUNK_SIZE isolates table width from
        # the ordinary protein chunk splitter, identical for every executable.
        seq = [random_aa(10000) for _ in range(5)] + [random_aa(span - 50005)]
        assert sum(map(len, seq)) + len(seq) - 1 == span
        seq += [random_aa(10000) for _ in range(3)]
        edge = prepare("edge" + str(span), seq, [seq[5][-120:], seq[6][:90], seq[8][-90:]])
        check(f"edge-{span}", edge, EXTRA, panel=80000, width=6,
              extra_env={"CHUNK_SIZE": "250000"}, expect=span <= 65535)
    one = random_aa(85000)
    check("long-single", prepare("long-single", [one], [one[:150], one[9850:10150], one[-120:]]),
          EXTRA, expect=False)
    # No complete long table needed for this intentionally tiny, paired test.
    small = [random_aa(40) for _ in range(17)]
    small[5] = small[0]
    tiny = prepare("tiny", small, [small[0], small[3], small[8], small[13]])
    check("tiny", tiny, EXTRA, 1, panel=320, width=2, extra_env={"BATCH_SIZE": "80"})
    short = prepare("short-subject", small, [small[0], "W", "MX", small[9]])
    check("short-subject", short, EXTRA, 1, panel=320, width=2,
          extra_env={"BATCH_SIZE": "80"}, expect=False)
    check("different-word", tiny, "6", 4, ["-word_size", "2"], panel=320, width=2,
          extra_env={"BATCH_SIZE": "80"}, expect=False)


if __name__ == "__main__":
    versions = {n: subprocess.check_output([p, "-version"], env=BASE_ENV).decode() for n, p in NCBI.items()}
    observed = versions["blastp"].split()[1].encode()
    log("start", seed=SEED, versions=versions, official_release=NCBI_VERSION.decode(),
        modes=MATRIX, python=sys.version)
    suite()
    log("summary", totals=dict(totals), issues=issues)
    if issues:
        raise SystemExit("Check SEEDCOMPAT summary")
