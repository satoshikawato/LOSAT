#!/usr/bin/env python3
"""Line DBID item pdbblank (review 9 N1 and N2, 2026-12-27): the warning (803.10) of a lookup and an error of the
taxonomy database in one prefetch, with a blank pdb chain that another subject's load registers.

Writes, from LOSAT/ (`python3 tests/db_search/kb12i/make_pv8.py NCBI_BIN`, NCBI_BIN the directory of NCBI BLAST+
2.17.0's makeblastdb), the version 5 protein database pv8 of pv8.faa and its queries (pq8_bx.faa: B, then X; .fna: the
same, one codon per residue, make_nv4.py's CODON):
- C pdb|1ABC|A, B pdb|1ABC| ^A gb|AAA00001.1| ^A gb|AAA00002.1| and A gb|AAA00001| of pv6 (make_pv6.py): A's load
  gives B and registers B's own id too, so B is written as itself;
- E pdb|2XYZ|B and X pdb|2XYZ| ^A gb|EEE00001.1|: the lookup of X's id gives E, whose record does not hold it (no
  Bioseq). E's title is a UTF8String (tag 0x0c) in pv8.phr where makeblastdb writes a VisibleString (0x1a), the length
  the same, so that load writes the warning (803.10).
Every sequence but C has a taxid (pv8.taxid_map, 562): with BLASTDB=tests/seqdb/taxdb/bad_magic the first load that
looks up a name writes `Tax database file has wrong magic number.`, and no later one does. NCBI writes the error, then
the warning, whichever place the load of B's own id has.
"""

import os
import random
import subprocess
import sys

from make_nv4 import HERE, back_translate

LETTERS = "ACDEFGHIKLMNPQRSTVWY"
TITLE = b"chain B"


def records(path):
    with open(path) as f:
        for record in f.read().split(">")[1:]:
            title, _, seq = record.partition("\n")
            yield title, seq.replace("\n", "")


def main(ncbi_bin):
    rnd = random.Random(2240)
    e, x = ("".join(rnd.choice(LETTERS) for _ in range(n)) for n in (130, 155))
    c, b, a, _ = records(os.path.join(HERE, "pv6.faa"))

    def write(name, recs):
        with open(os.path.join(HERE, name), "w") as f:
            for title, seq in recs:
                f.write(">%s\n%s\n" % (title, "\n".join(seq[k:k + 60] for k in range(0, len(seq), 60))))

    write("pv8.faa", [c, b, a, ("pdb|2XYZ|B chain B", e), ("pdb|2XYZ| blank two\x01gb|EEE00001.1| two", x)])
    write("pq8_bx.faa", [("qb", b[1]), ("qx", x)])
    back_translate(os.path.join(HERE, "pq8_bx.faa"), os.path.join(HERE, "pq8_bx.fna"))
    with open(os.path.join(HERE, "pv8.taxid_map"), "w") as f:
        f.write("AAA00001.1 562\nAAA00002.1 562\nAAA00001 562\n2XYZ_B 562\nEEE00001.1 562\n")
    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": work, "BLAST_USAGE_REPORT": "false"}
    subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", "pv8.faa", "-dbtype", "prot", "-parse_seqids",
                    "-blastdb_version", "5", "-title", "pv8", "-out", "pv8", "-taxid_map", "pv8.taxid_map"],
                   check=True, cwd=HERE, env=env, stdout=subprocess.DEVNULL)
    os.rmdir(work)
    header = os.path.join(HERE, "pv8.phr")
    with open(header, "rb") as f:
        data = f.read()
    text = bytes([len(TITLE)]) + TITLE
    if data.count(b"\x1a" + text) != 1:
        raise SystemExit("pv8.phr: E's title is not there once")
    with open(header, "wb") as f:
        f.write(data.replace(b"\x1a" + text, b"\x0c" + text))


if __name__ == "__main__":
    main(sys.argv[1])
