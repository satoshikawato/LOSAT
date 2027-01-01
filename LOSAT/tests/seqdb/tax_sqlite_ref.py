#!/usr/bin/env python3
"""Writes the expected descendants of the `#[ignore]` test `real_file_equals_sqlite3` of
LOSAT/src/seqdb/tax_sqlite.rs (`LOSAT_TEST_TAX_SQLITE_EXPECTED`) from the real
`taxonomy4blast.sqlite3` (`LOSAT_TEST_TAX_SQLITE`), with Python's `sqlite3`.

Usage: tax_sqlite_ref.py TAXONOMY4BLAST_SQLITE OUT
       tax_sqlite_ref.py --tree     (makes the fixture taxsqlite/tree.sqlite3 and its tree.ref)

OUT has one line `T: sorted descendants` per taxid: taxid 1 first (NCBI's query never ends
for it: taxid 1 is its own parent; the line is a walk of the whole tree that visits each
taxid once; the fixture has such lines for its two-taxid cycle too), then 12 fixed taxids (0 and -5 have none) and 200 drawn with seed 20261029, half
internal nodes and half leaves, each from NCBI's own query (tax4blastsqlite.cpp) run by SQLite.
The descendants leave out the taxid itself; taxids are read as NCBI's `Int4` (`get_int`).
"""
import os
import random
import sqlite3
import sys

QUERY = """
WITH RECURSIVE descendants_from(taxid, parent) AS
    (SELECT ?1, NULL
     UNION ALL
     SELECT T.taxid, T.parent
       FROM descendants_from D, TaxidInfo T
       WHERE D.taxid = T.parent)
SELECT taxid from descendants_from;
"""
# NCBI's two statements (REFUSAL of tax_sqlite.rs: any other text is refused).
SCHEMA = (
    "CREATE TABLE TaxidInfo (\n    taxid           INTEGER PRIMARY KEY,\n    parent          INTEGER\n)",
    "CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)",
)
CYCLE = (3, 4)
FIXED = [0, -5, 2, 561, 562, 543, 1224, 9606, 40674, 7742, 10090, 99999999]


def get_int(v):
    return ((v + (1 << 31)) % (1 << 32)) - (1 << 31)


def make_tree(path):
    """1,500 taxids of one to four bytes under random parents, as NCBI's file in form: taxid 1 its own
    parent, a cycle of two with children, and parents without a row."""
    rnd = random.Random(20261231)
    rows = {1: 1, 3: 4, 4: 3, 5: 77, 2147483647: 1}
    for top in (100, 30000, 8000000, 2100000000):
        for taxid in rnd.sample(range(100 if top > 100 else 6, top), 25 if top == 100 else 490):
            if taxid != 77 and taxid not in rows:
                rows[taxid] = rnd.choice(list(rows))
    if os.path.exists(path):
        os.remove(path)
    con = sqlite3.connect(path)
    con.execute("PRAGMA page_size=4096")
    for statement in SCHEMA:
        con.execute(statement)
    con.executemany("INSERT INTO TaxidInfo VALUES (?, ?)", sorted(rows.items()))
    con.commit()
    con.execute("VACUUM")
    con.close()


def pick(con, n, seed, cycles):
    rnd = random.Random(seed)
    rows = con.execute("SELECT taxid FROM TaxidInfo").fetchall()
    parents = {r[0] for r in con.execute("SELECT DISTINCT parent FROM TaxidInfo WHERE parent IS NOT NULL")}
    inner = [r[0] for r in rows if r[0] in parents and r[0] not in cycles and r[0] < 2**31]
    leaves = [r[0] for r in rows if r[0] not in parents and r[0] < 2**31]
    return rnd.sample(inner, n // 2) + rnd.sample(leaves, n - n // 2)


def reached(con, start):
    kids = {}
    for t, p in con.execute("SELECT taxid, parent FROM TaxidInfo WHERE parent IS NOT NULL"):
        kids.setdefault(p, []).append(t)
    seen, todo = {start}, [start]
    while todo:
        for k in kids.get(todo.pop(), []):
            if k not in seen:
                seen.add(k)
                todo.append(k)
    return sorted(get_int(t) for t in seen if get_int(t) != start)


def descendants(con, t):
    if t <= 0:
        return []
    return sorted(g for g in (get_int(r[0]) for r in con.execute(QUERY, (t,))) if g != t)


def main(db, out, cycle=()):
    con = sqlite3.connect("file:%s?mode=ro" % db, uri=True)
    lines = ["%d: %s" % (t, " ".join(map(str, reached(con, t)))) for t in (1, *cycle)]
    for t in FIXED + pick(con, 200, 20261029, (1, *cycle)):
        lines.append("%d: %s" % (t, " ".join(map(str, descendants(con, t)))))
    with open(out, "w") as f:
        f.write("".join(line.rstrip() + "\n" for line in lines))


if __name__ == "__main__":
    if sys.argv[1:] == ["--tree"]:
        tree = os.path.join(os.path.dirname(os.path.abspath(__file__)), "taxsqlite", "tree")
        make_tree(tree + ".sqlite3")
        main(tree + ".sqlite3", tree + ".ref", CYCLE)
    else:
        main(sys.argv[1], sys.argv[2])
