#!/usr/bin/env python3
"""Summarize independent seed_bench runs, keeping machines and inputs separate.

python3 scripts/summary_seed.py -o tables run1/results run2/results
python3 scripts/summary_seed.py -o tables downloaded-actions.log

Use JSONL when possible. Directories are searched recursively for JSONL.
If there are none, use CSV from the same harness, then text logs. Explicit
files may include Actions logs with the SEEDJSON prefix. Pass each source
once. Paired effects match repetition numbers within one source and workload.
Negative percentages are reductions. Never pool results from different hosts.
"""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
from statistics import median

METRICS = ("wall", "cpu", "rss", "anon", "hwm", "inputs", "outputs", "minflt", "majflt",
           "n", "maxgap", "user", "system")
TAG = re.compile(r"\[(SEED|TABLE|TILES|COUNT)\]\s*(.*)")
KV = re.compile(r'(\w+)=("[^"]*"|\[[^\]]*\]|\S+)')


def paths(items):
    seen = set()
    for item in items:
        if item.is_file():
            files = [item]
        else:
            files = (sorted(item.rglob("*.jsonl")) or sorted(item.rglob("*.csv"))
                     or sorted(item.rglob("*.log")) or sorted(item.rglob("*.txt")))
        for path in files:
            if path.resolve() not in seen:
                seen.add(path.resolve())
                yield path


def records(path):
    with path.open(encoding="utf-8-sig", errors="replace") as src:
        if path.suffix == ".csv":
            for row in csv.DictReader(src):
                if not {"case", "rep", "mode", "wall", "ok"}.issubset(row):
                    break
                row["ok"] = row["ok"].lower() in ("true", "1")
                for k in METRICS:
                    if row.get(k):
                        row[k] = float(row[k])
                for k in ("rep", "index", "nq", "naa", "qaa", "threads", "rc"):
                    if row.get(k):
                        row[k] = int(row[k])
                yield dict(kind="sample", **row)
        else:
            for line in src:
                if "SEEDJSON " in line:
                    line = line.split("SEEDJSON ", 1)[1]
                elif not line.startswith("{"):
                    continue
                try:
                    row, _ = json.JSONDecoder().raw_decode(line.strip())
                except json.JSONDecodeError:
                    continue
                if isinstance(row, dict) and "case" in row and "kind" in row:
                    yield row


def emit(path, rows):
    with path.open("w", newline="") as out:
        if not rows:
            return
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def triplet(row, name, values):
    if values:
        row[name + "_median"] = median(values)
        row[name + "_min"] = min(values)
        row[name + "_max"] = max(values)


def controls(mode):
    """dev, feature-off, split, one-table, and read-sharing controls."""
    refs = ["dev"]
    if mode != "off":
        refs.append("off")
    match = re.fullmatch(r"(d|t|f)(20|40|60|100)", mode)
    if match:
        variant, suffix = match.groups()
        refs.append("ctl" + suffix)
        if suffix in ("40", "100", "60"):
            refs.append("ctl" + str(int(suffix) // 2))
        if variant in ("d", "f"):
            refs.append("t" + suffix)
        if variant == "f":
            refs.append("d" + suffix)
    return [] if mode == "dev" else refs


def summarize(meta, draws, modes, status, outputs):
    # A row with a measured failure stays visible, but cannot pass a gate.
    valid = {}
    for mode, by_rep in draws.items():
        trial = next(iter(by_rep.values()))
        rows = [r for rep, r in sorted(by_rep.items()) if rep > 0]
        trace = modes.get(mode, {})
        active = trace.get("active", "")
        parts = trace.get("parts", [])
        retained = len(rows)
        ok = all(r["ok"] and int(r.get("rc", 0)) == 0 for r in by_rep.values())
        good_meter = all(r.get("anon", 0) > 0 and r.get("n", 0) > 0 for r in rows)
        valid[mode] = (ok and good_meter and active is True and retained >= 3
                       and 0 in by_rep)
        stats = dict(**meta, mode=mode, threads=trial.get("threads"), naa=trial.get("naa"),
                     nq=trial.get("nq"), qaa=trial.get("qaa"), retained=retained,
                     warmup=0 in by_rep, ok=ok, active=active, meter_ok=good_meter,
                     complete=status, panels=len(parts) if parts else "",
                     parts="|".join(map(str, parts)),
                     tables=sum(parts) if parts else "", rows=trial.get("rows"),
                     output_sha256=trial.get("sha"))
        for k in METRICS:
            triplet(stats, k, [r[k] for r in rows if k in r])
        outputs["summary"].append(stats)
        for r in by_rep.values():
            outputs["samples"].append({**meta, **r})
    for mode, test in draws.items():
        for baseline in controls(mode):
            if baseline not in draws:
                continue
            base = draws[baseline]
            reps = sorted(i for i in test.keys() & base.keys() if i > 0)
            if not reps:
                continue
            paired = dict(**meta, baseline=baseline, mode=mode, pairs=len(reps),
                          usable=valid[mode] and valid[baseline] and len(reps) >= 3)
            for metric in ("wall", "cpu", "rss", "anon"):
                if any(not base[r].get(metric) or not test[r].get(metric) for r in reps):
                    paired["usable"] = False
                    continue
                # Ratio of all retained medians and paired-repetition ratios
                # answer different questions when tie-break rounds were added.
                b = median(v[metric] for k, v in base.items() if k > 0)
                t = median(v[metric] for k, v in test.items() if k > 0)
                paired[metric+"_pct"] = 100 * (t/b - 1)
                ratios = [100*(test[r][metric]/base[r][metric]-1) for r in reps]
                triplet(paired, metric+"_paired_pct", ratios)
            if baseline == "dev" and paired["usable"]:
                paired["meets_three_numeric_targets"] = all(
                    paired[k+"_pct"] <= threshold
                    for k, threshold in [("wall", -10), ("rss", -30), ("anon", -30)])
            outputs["effects"].append(paired)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sources", nargs="+", type=Path)
    ap.add_argument("-o", "--out", type=Path, default=Path("tables"))
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    outputs = {k: [] for k in ["summary", "effects", "samples", "diagnostics", "inputs", "errors"]}
    for path in paths(args.sources):
        if args.out.resolve() in path.resolve().parents:
            continue
        runs, numbers = {}, defaultdict(int)
        for row in records(path):
            case = row["case"], row.get("index", 0)
            if row["kind"] == "env":
                numbers[case] += 1
            key = (*case, numbers[case])
            if key not in runs:
                meta = dict(source=str(path), case=case[0], index=case[1], run=key[-1])
                runs[key] = dict(meta=meta, draws=defaultdict(dict), modes={}, status="unknown")
            current = runs[key]
            meta = current["meta"]
            mode = row.get("mode")
            if row["kind"] == "sample":
                target = current["draws"][mode]
                if row["rep"] in target and target[row["rep"]] != row:
                    raise ValueError(f"Conflicting samples for {meta} {mode} rep={row['rep']}")
                target[row["rep"]] = row
            elif row["kind"] == "input":
                outputs["inputs"].append({**meta, **row})
            elif row["kind"] == "trace":
                current["modes"][mode] = row
                for n, line in enumerate(row.get("lines", [])):
                    match = TAG.search(line)
                    if not match:
                        continue
                    tag, body = match.groups()
                    fields = {"diag_"+k: v for k, v in KV.findall(body)}
                    outputs["diagnostics"].append(dict(**meta, mode=mode, line=n,
                                                       tag=tag, **fields, raw=line))
            elif row["kind"] == "difference":
                outputs["errors"].append({**meta, **row})
            elif row["kind"] == "end":
                current["status"] = "failed" if row.get("errors") else "ok"
                if row.get("errors"):
                    outputs["errors"].append({**meta, **row})
        for group in runs.values():
            summarize(**group, outputs=outputs)
    if not outputs["summary"]:
        raise SystemExit("No seed_bench samples found")
    for name, rows in outputs.items():
        emit(args.out / f"{name}.csv", rows)
        print(name, len(rows))


if __name__ == "__main__":
    main()
