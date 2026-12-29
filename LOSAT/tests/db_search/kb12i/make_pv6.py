#!/usr/bin/env python3
"""Line DBID item pdbblank (review 7 B1 and S1, 2026-12-26): a blank pdb chain that another subject's load registers.

Writes, from LOSAT/ (`python3 tests/db_search/kb12i/make_pv6.py NCBI_BIN`, NCBI_BIN the directory of NCBI BLAST+
2.17.0's makeblastdb), the files below and the version 5 databases that makeblastdb builds of them with -parse_seqids:
- pv6 (protein; nv6: the same records, one codon per residue, make_nv4.py's CODON):
  C pdb|1ABC|A; B pdb|1ABC| ^A gb|AAA00001.1| ^A gb|AAA00002.1|; A gb|AAA00001|, whose second half is B's with some
  letters changed; I gb|AAA00002|, unlike the others. The lookup of B's own id gives C, whose record does not hold
  it: no Bioseq. The lookup of A's or I's id gives B, and that load registers B's own id too.
  Taxids (pv6 alone): 562 for A and for B's second id, 9606 for C.
- pv6d (nv6d): D gb|DDD00001.1| ^A pdb|1ABC|; the alias pv6m (nv6m) joins pv6 and pv6d.
- queries (.faa, .fna): pq6_ab (B whole: hits B, then A), pq6_ba (A whole:
  hits A, then B), pq6_bib (B's first half, which hits B alone; I; B's first
  half), pq6_bdb (D in the middle), pq6_ibcb (I; B's first half; C and B's first half joined), pq6_ybi (Y = I and
  B's first half joined, between I and B's first half).
- queries of line DBID-HLB step 2e-1 (.faa alone; rows db.hlb.{tn,bp,ps}.*, 2026-12-27): pq6_rank (B's first half,
  which hits B alone; J = I and B from its letter 91 joined, which hits I, B and A: the ranks of the -html links),
  pq6_found2 (I under the id gb|AAA00002|, the query that -parse_deflines makes NCBI's scope find for the sequence I;
  B's first half), pq6_found3 (B's first half before them too).

The databases' dates are those of their build, and NCBI's outfmt 0 writes them (`Posted date`): a rebuild needs the
rows that read them frozen again.
"""

import os
import random
import subprocess
import sys

from make_nv4 import CODON, HERE

LETTERS = "ACDEFGHIKLMNPQRSTVWY"


def main(ncbi_bin):
    rnd = random.Random(2239)

    def letters(n):
        return "".join(rnd.choice(LETTERS) for _ in range(n))

    c, b, i, d = letters(150), letters(170), letters(140), letters(180)
    half = b[:80]
    tail = list(b[90:])
    for at in rnd.sample(range(len(tail)), 8):
        tail[at] = rnd.choice([x for x in LETTERS if x != tail[at]])
    a = letters(60) + "".join(tail)

    protein, codons = (".faa", str), (".fna", lambda s: "".join(CODON[x] for x in s))

    def write(stem, records, forms=(protein, codons)):
        for ext, conv in forms:
            name = stem if stem.startswith("pq") or ext == ".faa" else "n" + stem[1:]
            with open(os.path.join(HERE, name + ext), "w") as f:
                for title, seq in records:
                    seq = conv(seq)
                    f.write(">%s\n%s\n" % (title, "\n".join(seq[k:k + 60] for k in range(0, len(seq), 60))))

    write("pv6", [("pdb|1ABC|A chain A", c),
                  ("pdb|1ABC| blank line\x01gb|AAA00001.1| second line\x01gb|AAA00002.1| third line", b),
                  ("gb|AAA00001| own title of A", a), ("gb|AAA00002| own title of I", i)])
    write("pv6d", [("gb|DDD00001.1| own line of D\x01pdb|1ABC| blank line of D", d)])
    write("pq6_ab", [("qb", b)])
    write("pq6_ba", [("qa", a)])
    write("pq6_bib", [("qh1", half), ("qi", i), ("qh2", half)])
    write("pq6_bdb", [("qh1", half), ("qd", d), ("qh2", half)])
    write("pq6_ibcb", [("qi", i), ("qh", half), ("qch", c + half)])
    write("pq6_ybi", [("qi1", i), ("qih", i + half), ("qh", half)])
    write("pq6_rank", [("qh1", half), ("qj", i + b[90:])], [protein])
    found = [("gb|AAA00002| query I", i), ("qh2 half", half)]
    write("pq6_found2", found, [protein])
    write("pq6_found3", [("qh1 half", half)] + found, [protein])
    with open(os.path.join(HERE, "pv6.taxid_map"), "w") as f:
        f.write("1ABC_A 9606\nAAA00001.1 562\nAAA00001 562\n")

    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": work, "BLAST_USAGE_REPORT": "false"}
    for name, ext, mol, extra in (("pv6", ".faa", "prot", ["-taxid_map", "pv6.taxid_map"]), ("pv6d", ".faa", "prot", []),
                                  ("nv6", ".fna", "nucl", []), ("nv6d", ".fna", "nucl", [])):
        subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", name + ext, "-dbtype", mol, "-parse_seqids",
                        "-blastdb_version", "5", "-title", name + ext, "-out", name] + extra,
                       check=True, cwd=HERE, env=env, stdout=subprocess.DEVNULL)
    os.rmdir(work)
    for alias, ext in (("pv6", ".pal"), ("nv6", ".nal")):
        with open(os.path.join(HERE, alias + "m" + ext), "w") as f:
            f.write("TITLE %sm (two databases, parsed Seq-ids)\nDBLIST %s %sd\n" % (alias, alias, alias))


if __name__ == "__main__":
    main(sys.argv[1])
