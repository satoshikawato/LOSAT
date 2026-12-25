#!/usr/bin/env python3
"""deltablast `-show_domain_hits` with a domain database whose record NCBI's loader cannot read.

Writes, from LOSAT/ (`python3 tests/db_search/dlz/make_dlz_hd.py NCBI_BIN`, NCBI_BIN the directory of NCBI
BLAST+ 2.17.0's makeblastdb):

- for each edit EDIT of EDITS the copy `tests/db_search/dlz/hd/<EDIT>/dg2.*` of the domain database
  `tests/db_search/dlz/dg2` (version 4) whose header record of OID 2 (`lcl|888 ^A gi|888`, which the domain
  loader finds first for the `-db pg2` hit `gi|888`) is edited by `tests/db_search/t5/make_t5.py`'s
  `HEADER_EDITS[EDIT]`: `title` (NCBI's `CSerialException`: `unexpected tag: OctetString (4), should be:
  VisibleString (26)`), `cut` (the record cut 4 bytes before its end: a `CSerialException::eEOF` in the
  taxid's member frame) and `eof` (the record cut after its first byte: the `CEofException` that
  `HandleEOF` rethrows, which the search programs' `CATCH_ALL` ends without a post). The base name stays
  `dg2`, the name the probes used. These are copied and patched, with no NCBI program.
- for each NAME of HOLDERS the `-db` database `tests/db_search/dlz/hd/<NAME>` (`<NAME>.faa`, then
  makeblastdb `-parse_seqids -blastdb_version 4 -title <NAME>`) of one sequence `gi|999` whose second
  definition line holds `gi|888`, the id whose domain record throws: listed after `pg2` in `-db`, its
  sequence is loaded for the report before or after `gi|888`'s. `hf` holds the letters of `zq.faa`'s
  query (24, ranked before `gi|888`), `hl` their first 16 (ranked after it).
- the query files `tests/db_search/dlz/hd/<NAME>.faa` of QUERIES, read with `-parse_deflines`: `q888`
  holds the one query `gi|888` (`zq.faa`'s letters), the id whose domain record throws, which NCBI's
  scope finds as the query before it asks a loader; `zq888` holds `zq.faa`'s query, then that one.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.join("tests", "db_search", "dlz")
EDITS = ("title", "cut", "eof")
# The OID of `lcl|888 ^A gi|888` in `dg2`.
OID = 2
# The one record of each `-db` database: `gi|999` with `gi|888` on its second definition line (^A).
DEFLINE = "gi|999 main protein 9\x01gi|888 held line"
HOLDERS = {
    "hf": "KTPAIRLLDKAKIPYELHKKWWGV",
    "hl": "KTPAIRLLDKAKIPYE",
}
# The query files: the records of each (id and title, letters).
QUERIES = {
    "q888": [("gi|888 q888", "KTPAIRLLDKAKIPYELHKKWWGV")],
    "zq888": [("lcl|zzq other query", "KTPAIRLLDKAKIPYELHKKWWGV"), ("gi|888 q888", "KTPAIRLLDKAKIPYELHKKWWGV")],
}


def make_queries():
    for name, records in QUERIES.items():
        with open(os.path.join(HERE, "hd", f"{name}.faa"), "w", encoding="ascii", newline="\n") as f:
            f.writelines(f">{title}\n{letters}\n" for title, letters in records)


def make_holders(ncbi_bin):
    out = os.path.join(HERE, "hd")
    os.makedirs(out, exist_ok=True)
    env = {key: value for key, value in os.environ.items() if key != "BLASTDB"}
    for name, letters in HOLDERS.items():
        base = os.path.join(out, name)
        with open(f"{base}.faa", "w", encoding="ascii", newline="\n") as f:
            f.write(f">{DEFLINE}\n{letters}\n")
        subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", f"{base}.faa", "-dbtype", "prot",
                        "-parse_seqids", "-blastdb_version", "4", "-title", name, "-out", base],
                       check=True, env=env, stdout=subprocess.DEVNULL)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 tests/db_search/dlz/make_dlz_hd.py NCBI_BIN (from LOSAT/)")
    sys.path.insert(0, os.path.join("tests", "db_search", "t5"))
    import make_t5

    names = sorted(name for name in os.listdir(HERE) if name.startswith("dg2."))
    assert names, "run from LOSAT/"
    for edit in EDITS:
        out = os.path.join(HERE, "hd", edit)
        os.makedirs(out, exist_ok=True)
        for name in names:
            shutil.copyfile(os.path.join(HERE, name), os.path.join(out, name))
        make_t5.patch_record(os.path.join(out, "dg2"), "p", OID, make_t5.HEADER_EDITS[edit][1])
    make_holders(sys.argv[1])
    make_queries()


if __name__ == "__main__":
    main()
