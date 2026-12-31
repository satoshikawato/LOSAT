#!/usr/bin/env python3
"""Line DBID item pdbblank (review 4 S-1, 2026-12-23): pv4's records as nucleotides, for the sorted refusal of
BLASTN, TBLASTN, TBLASTX and BLASTX.

Writes, from LOSAT/ (`python3 tests/db_search/kb12i/make_nv4.py NCBI_BIN`, NCBI_BIN the directory of NCBI BLAST+
2.17.0's makeblastdb), `tests/db_search/kb12i/nv4.fna`, the records of `pv4.faa` (pdb|1ABC|A, gb|JHT00002.1| and
pdb|1ABC|, in that order) with each residue written as one codon (CODON), `pq.fna`, `pq.faa` so written, and the
version 5 nucleotide database `tests/db_search/kb12i/nv4` that makeblastdb builds from nv4.fna with -parse_seqids
(title nv4.fna). As in pv4, NCBI's lookup of pdb|1ABC| gives pdb|1ABC|A first and its scope has no Bioseq for the
blank chain's handle; one codon per residue keeps the alignments of pq.faa against pv4 in every program (blastn
-query pq.fna and tblastx -query pq.fna against nv4, tblastn -query pq.faa against nv4, blastx -query pq.fna
against pv4), so that -sorthits 2 puts the blank chain next to pdb|1ABC|A and -sorthits 1 keeps them apart (rows
db.kb12i.{blastn,tblastn,tblastx}.nv4.* and db.kb12i.blastx.pv4.*).

The database's dates (the `.nin` and `.njs` "last-updated") are those of its build, and NCBI's outfmt 0 writes
them (`Posted date`): a rebuild needs the rows that read nv4 frozen again.
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CODON = dict(A="GCT", R="CGT", N="AAT", D="GAT", C="TGT", Q="CAA", E="GAA", G="GGT", H="CAT", I="ATT",
             L="CTG", K="AAA", M="ATG", F="TTT", P="CCG", S="TCT", T="ACC", W="TGG", Y="TAT", V="GTT")


def back_translate(src, dst):
    """Writes the FASTA records of `src` to `dst` with each residue as its codon, 60 letters a line."""
    out, name, letters = [], None, []

    def flush():
        if name is not None:
            seq = "".join(CODON[residue] for residue in "".join(letters))
            out.append(name + "\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")

    with open(src) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                name, letters = line, []
            else:
                letters.append(line)
    flush()
    with open(dst, "w") as f:
        f.write("".join(out))


def main(ncbi_bin):
    back_translate(os.path.join(HERE, "pv4.faa"), os.path.join(HERE, "nv4.fna"))
    back_translate(os.path.join(HERE, "pq.faa"), os.path.join(HERE, "pq.fna"))
    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": work, "BLAST_USAGE_REPORT": "false"}
    subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", "nv4.fna", "-dbtype", "nucl", "-parse_seqids",
                    "-blastdb_version", "5", "-title", "nv4.fna", "-out", "nv4"],
                   check=True, cwd=HERE, env=env, stdout=subprocess.DEVNULL)
    os.rmdir(work)


if __name__ == "__main__":
    main(sys.argv[1])
