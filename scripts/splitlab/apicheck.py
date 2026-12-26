"""Run at repository root. All generated records are synthetic and deterministic."""
from pathlib import Path
import csv
import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path("LOSAT/tests").resolve()))
from losat_wording import losat_bytes, losat_output_bytes

def digest(b):
    return hashlib.sha256(b).hexdigest() if b is not None else "absent"

def diff(ref, got):
    for k in sorted(ref.keys() | got.keys()):
        x, y = ref.get(k), got.get(k)
        if x == y:
            continue
        if x is None or y is None:
            return f"{k}: missing from {'ref' if x is None else 'actual'}"
        at = next((i for i, (a, b) in enumerate(zip(x,y)) if a != b), min(len(x), len(y)))
        return f"{k} byte {at} ref={x[at:at+55]!r} got={y[at:at+55]!r}"
    return ""

def run(folder, key, mode, query, db, n, task, parse):
    p = folder / "report"
    for x in folder.glob("report*"):
        x.unlink()
    e = os.environ.copy()
    if key == "N":
        cmd = ["blastp", "-query", query, "-db", db, "-num_threads", str(n),
               "-outfmt", "6", "-task", task, "-out", p]
        if parse:
            cmd.append("-parse_deflines")
    else:
        cmd = [f"bin/{key}-api", mode, query, db, p, str(n), "check"]
        e["SPLIT_TASK"] = task
        if parse:
            e["SPLIT_PARSE"] = "1"
    r = subprocess.run(cmd, capture_output=True, env=e, timeout=60)
    return {"rc": str(r.returncode).encode(), "out": r.stdout, "err": r.stderr,
            **{x.name:x.read_bytes() for x in folder.glob("report*")}}

def main():
    folder = Path("results")
    folder.mkdir(exist_ok=True)
    rows, diffs = [], []
    rng = random.Random(7128259)
    subjects = ["".join(rng.choices("ARNDCQEGHILKMFPSTWYV",k=90+i)) for i in range(20)]
    # Equal scores on different OIDs.
    subjects.append(subjects[0])
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp)
        fasta = root / "s.faa"
        fasta.write_text("".join(f">s{i} sample\n{s}\n" for i,s in enumerate(subjects)))
        for parsed in [False, True]:
            db = root / ("pid" if parsed else "ord")
            subprocess.run(["makeblastdb", "-in", fasta, "-dbtype", "prot", "-out", db,
                            "-blastdb_version","4"] + (["-parse_seqids"] if parsed else []),
                           check=True, stdout=subprocess.DEVNULL)
            for case, task, parse, count in [
                ("many", "blastp", False, 1203),
                ("fast", "blastp-fast", False, 1149),
                ("ids", "blastp", True, 1021),
                ("late", "blastp", False, 1007),
                ("badid", "blastp", True, 1007),
                ("long", "blastp", False, 2),
            ]:
                q = root / "q.faa"
                text = []
                for i in range(count):
                    prefix = i if parse else i % 97
                    s = subjects[i%20][:54+i%11]
                    if i % 277 == 0 and case != "long":
                        s = "X"*55
                    if case == "long" and i == 0:
                        s = "".join(rng.choices("ARNDCQEGHILKMFPSTWYV", k=50121))
                    text.append(f">q{prefix} row{i}\n{s}\n")
                if case == "late":
                    text.append(">broken\n1234567890\n")
                if case == "badid":
                    text.append(">lcl|\nMKKLGGPPII\n")
                q.write_text("".join(text))
                for threads in (1, 4):
                    ncbi = run(root, "N", "run", q, db, threads, task, parse)
                    mapped = {**ncbi, "err": losat_bytes(ncbi["err"])}
                    if "report" in ncbi:
                        mapped["report"] = losat_output_bytes(ncbi["report"])
                    refs = {}
                    for key in "ABCD":
                        ops = {}
                        for mode in ("run", "collect", "batches"):
                            item = run(root, key, mode, q, db, threads, task, parse)
                            ops[mode] = item
                            small = {k:v for k,v in item.items() if "." not in k}
                            same_modes = {"dev":diff(refs.setdefault(("A",mode),item),item)}
                            if key == "C":
                                refs["C",mode] = item
                            if key == "D":
                                same_modes["pr"] = diff(refs["C",mode],item)
                            if mode != "batches":
                                same_modes["raw"] = diff(ncbi, small)
                                same_modes["mapped"] = diff(mapped, small)
                            if mode == "collect":
                                same_modes["writer"] = diff(ops["run"], small)
                            if mode == "batches" and item["rc"] == b"0" and ops["collect"]["rc"] == b"0":
                                co = ops["collect"]
                                same_modes["typed"] = diff(
                                    {"records":co.get("report.records"), "bytes":co.get("report.binary"),
                                     "diagnostics":co["err"]},
                                    {"records":item.get("report.records"), "bytes":item.get("report"),
                                     "diagnostics":item["err"]})
                            record = item.get("report.records", b"")
                            row = dict(case=case, parsed=int(parsed), threads=threads,
                                   variant=key, mode=mode, rc=int(item["rc"]), ncbi_rc=int(ncbi["rc"]),
                                   hsp=record.count(b"\nH "), query=record.count(b"\nQ ")+int(record.startswith(b"Q ")),
                                   report_sha=digest(item.get("report")), err_sha=digest(item["err"]),
                                   records_sha=digest(item.get("report.records")), meta_sha=digest(item.get("report.meta")),
                                   ncbi_sha=digest(ncbi.get("report")))
                            for kind, detail in same_modes.items():
                                row[kind] = int(not detail)
                                if detail:
                                    diffs.append({k: row[k] for k in ("case","parsed","threads","variant","mode")}
                                                 | {"kind":kind,"first":detail})
                            rows.append(row)
    with (folder/"api.csv").open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)
    (folder/"api_diff.json").write_text(json.dumps(diffs, indent=1))
    print("API checks",len(rows), "different vs A",sum(1-r["dev"] for r in rows),
          "different vs C",sum(1-r.get("pr",1) for r in rows),
          "rust panics",sum(r["rc"] == 101 for r in rows))

if __name__ == "__main__":
    main()
