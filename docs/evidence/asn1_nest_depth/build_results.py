#!/usr/bin/env python3
"""results.tsv of this folder from its raw tables, one line per run (stdlib only, deterministic).

usage: python3 -I build_results.py RAW_MAIN RAW_BIG > results.tsv

RAW_* have one line per run (case, arm, stack, rc, ...): the arms are `ncbi` with an 8 MiB stack (up to 3 runs),
`ncbi` with no stack limit and `losat` with an 8 MiB stack. One output row per case, in the order of the raw files.
"""
import csv
import sys

COLUMNS = ["case", "program", "input", "enc", "kind", "depth", "ncbi_8MiB rc x3/out/err",
           "ncbi_unlimited rc/out/err", "losat_8MiB rc/out/err", "losat = ncbi_unlimited",
           "ncbi_8MiB = ncbi_unlimited", "stdout SHA-256 prefix (ncbi_unlimited)", "dbfiles (ncbi_unlimited)", "note"]

NOTES = {
    "ss_set_rpsblast": "LOSAT refuses the import by name (docs/manual/src/refusals.md:53)",
    "ss_set_rpstblastn": "LOSAT refuses the import by name (docs/manual/src/refusals.md:53)",
    "rpsbproc_align_text": "LOSAT refuses disc segments (docs/manual/src/refusals-edge-cases.md#rpsbproc)",
}


def read(path: str) -> list:
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def triple(r: dict) -> str:
    return f"{r['rc']}/{r['out_n']}/{r['err_n']}"


def same(a: dict, b: dict) -> bool:
    keys = ["rc", "outn_sha", "errn_sha"]
    if a["program"] == "makeblastdb":
        keys.append("dbfiles")
    return all(a[k] == b[k] for k in keys)


def main() -> None:
    cases = {}
    for path in sys.argv[1:]:
        for r in read(path):
            cases.setdefault(r["case"], []).append(r)
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(COLUMNS)
    for name, runs in cases.items():
        n8 = [r for r in runs if r["arm"] == "ncbi" and r["stack"] == "8192"]
        nu = [r for r in runs if r["arm"] == "ncbi" and r["stack"] == "unlimited"]
        l8 = [r for r in runs if r["arm"] == "losat" and r["stack"] == "8192"]
        assert len(nu) == 1 and len(l8) == 1 and n8, name
        nu, l8 = nu[0], l8[0]
        first = n8[0]
        label = name.rsplit("_", 1)[0]
        out.writerow([
            name, first["program"], first["input"], first["enc"], first["kind"], first["depth"],
            "/".join(r["rc"] for r in n8) + " " + f"{first['out_n']}/{first['err_n']}",
            triple(nu), triple(l8),
            "yes" if same(l8, nu) else "no",
            "yes" if same(first, nu) else "no",
            nu["outn_sha"], nu["dbfiles"], NOTES.get(label, ""),
        ])


if __name__ == "__main__":
    main()
