#!/usr/bin/env python3
"""Summarize left-walk diagnostics. Run on a CASE.THREADS.MODE.stderr file.

Each LEFT record already encodes an ordered sequence in one worker. Only the
records, never events inside one record or the CLI output, are put in the
canonical ((call number << 32) | first query, OID, chunk) order. Missing or duplicate keys invalidate
a stream comparison. Each SHA-256 stream contains decimal, tab-separated
qbase, oid, chunk, events, stage digest followed by LF, without a header.
"""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

KEYS = ("qbase", "oid", "chunk", "events", "hash", "result", "init", "late")
STAGES = ("events", "result", "init", "late")
ARRAY = re.compile(r'\[[\s,0-9+-]*\]')


def reduce_timing(lines):
    """Times in seconds as printed. Do not combine worker times and wall time."""
    t = {}
    for line in lines:
        name, _, body = line.removeprefix("[TIMING] ").partition(":")
        name = name.strip().removeprefix("blastp_")
        m = re.match(r'\s*([0-9.]+)s(?:\s*\(calls=(\d+)\))?', body)
        if m:
            t[name] = round(t.get(name, 0.0) + float(m[1]), 9)
            if m[2]:
                t[name+"_calls"] = t.get(name+"_calls", 0) + int(m[2])
        if name in ("x_bpdiag", "x_bpmasked"):
            dest = t.setdefault(name, {})
            for key, value in re.findall(r'(\w+)=([^,\s)]+)', body):
                if key in ("cells", "batched_hits", "candidates", "tables_masked", "tables_deferred"):
                    dest[key] = dest.get(key, 0) + int(value)
                elif key not in dest:
                    dest[key] = value
                elif dest[key] != value:
                    dest[key] = "mixed"
    return t


def record(line, totals):
    if "[" in line:
        line = ARRAY.sub(lambda m: m[0].replace(" ", ""), line)
    pairs = line.split()[1:]
    data = dict(item.split("=", 1) for item in pairs)
    if len(pairs) != len(data):
        raise ValueError("repeated LEFT field")
    row = tuple(int(data.pop(k)) for k in KEYS)
    for k, v in data.items():
        if "," in v or v.startswith("["):
            a = [int(x) for x in v.strip("[],").split(",") if x]
            if k not in totals:
                totals[k] = a
            else:
                b = totals[k]
                if len(a) != len(b):
                    raise ValueError(f"changed histogram width for {k}")
                for i, x in enumerate(a):
                    b[i] += x
        else:
            totals[k] = totals.get(k, 0) + int(v)
    return row


def summarize(path):
    raw = path.with_suffix("") if path.suffix == ".gz" else path
    case, threads, mode = raw.stem.rsplit(".", 2)
    totals, rows, timing = {}, [], []
    call = 0
    sizes = []
    count = 0
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", errors="replace") as src:
        for n, line in enumerate(src, 1):
            if line.startswith("LEFT "):
                try:
                    r=record(line, totals)
                    # A process may make multiple complete run_call searches,
                    # each with a local qbase of zero. The end-of-call timing
                    # marker is printed after its workers join.
                    assert 0<=r[0]<2**32
                    rows.append(((call<<32)|r[0], *r[1:]))
                    count+=1
                except (KeyError, ValueError, TypeError) as err:
                    raise ValueError(f"{path}:{n} malformed LEFT record: {err}") from err
            elif line.startswith("[TIMING] "):
                timing.append(line.rstrip())
                if line.startswith("[TIMING] blastp_total:"):
                    sizes.append(count)
                    count=0
                    call+=1
    if count:
        raise ValueError("unterminated block")
    if not sizes:
        raise ValueError("no timing block")

    rows.sort(key=lambda r: r[:3])
    digests = [hashlib.sha256() for _ in STAGES]
    prev = None
    duplicates, nblocks, events = 0, 0, 0
    with gzip.GzipFile(filename=str(raw.with_suffix(".tsv.gz")), mode="wb",
                       compresslevel=3, mtime=0) as dst:
        dst.write(("\t".join(KEYS)+"\n").encode())
        for r in rows:
            key = r[:3]
            duplicates += key == prev
            nblocks += prev is None or prev[0] != key[0]
            prev = key
            events += r[3]
            fields = [str(x).encode() for x in r]
            dst.write(b"\t".join(fields) + b"\n")
            prefix = b"\t".join(fields[:4]) + b"\t"
            for sha, value in zip(digests, fields[4:]):
                sha.update(prefix + value + b"\n")
    summary = dict(kind="diag", case=case, threads=int(threads), mode=mode,
                   subjects=len(rows), blocks=nblocks, events=events, call_sizes=sizes,
                   duplicate_keys=duplicates, valid_keys=bool(rows) and not duplicates,
                   timing=reduce_timing(timing),
                   **{k+"_sha": v.hexdigest() for k, v in zip(STAGES, digests)})
    if summary.keys() & totals.keys():
        raise ValueError(f"reserved metric name: {summary.keys() & totals.keys()}")
    summary.update(totals)
    raw.with_suffix(".diag.json").write_text(
        json.dumps(dict(summary, timing_lines=timing), indent=2) + "\n")
    return summary


if __name__ == "__main__":
    data = summarize(Path(sys.argv[1]))
    print("LEFTJSON " + json.dumps(data, separators=(",", ":")), flush=True)
