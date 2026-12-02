#!/usr/bin/env python3
"""Write the FASTA of the line DBID hr2c3 contig databases (`make_ids.py --contig-only` builds them) and their queries.

Assemblies whose contigs share a name, searched together (`-db "nctg_a nctg_l"`): each FASTA holds one record
`>contig_1`, which `makeblastdb -parse_seqids` stores as `lcl|contig_1`, so NCBI's formatters find the first
database's sequence by the Seq-align id of the second's and write its letters and length with the second's
alignment. A random coding region C of 100 sense codons between two random flanks of 150 bases (seed 20261201):
  nctg_a.fna  flank, C, flank (600 bases)
  nctg_l.fna  the same with 8 codons of C replaced by codons of other amino acids (600 bases, other letters)
  nctg_g.fna  nctg_a's letters and 150 random bases after them (750 bases, longer)
  nctg_s.fna  nctg_a's first 480 bases (shorter; C, bases 151-450, within them)
  nctg_0t.fna nctg_a's first 300 bases (C passes its end; named to sort before nctg_a: NCBI 2.17.0 writes its
              record for nctg_a's hit in either order of `-db "nctg_0t nctg_a"`)
  nctg_m.fna  the flanks around C's reverse complement (600 bases, C on the minus strand)
  nctg_mg.fna nctg_m's letters and 152 random bases after them (752 bases; 152 is not a multiple of 3, so the minus
              frames of the two lengths have other numbers)
  nctg_ms.fna nctg_m's first 520 bases (shorter by 80, not a multiple of 3; C within them)
  nctg_0p.fna 151 random bases and nctg_a's letters after them (751 bases: C at 302-601, past nctg_a's end), the
              holder of nctg_a's contig_1 in `-db "nctg_0p nctg_a"`, whose own HSP and nctg_a's are one Bioseq's
              rows in the query-anchored reports
  nctg_0pm.fna the same 151 bases and nctg_m's letters after them (751 bases, C on the minus strand at 302-601)
`pctg_q.faa` holds C's translation and `nctg_q.fna` C's bases, both as `q1`. The draws of the later files follow
those of the earlier, so adding files leaves the earlier ones as they were.

usage: make_contig_fasta.py [--out LOSAT/tests/db_search/ids]
"""
import argparse
import random
from pathlib import Path

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {x + y + z: AMINO[16 * i + 4 * j + k]
        for i, x in enumerate(BASES) for j, y in enumerate(BASES) for k, z in enumerate(BASES)}
SENSE = [codon for codon, amino in CODE.items() if amino != "*"]


def fasta(name: str, letters: str) -> str:
    return f">{name}\n" + "\n".join(letters[i:i + 60] for i in range(0, len(letters), 60)) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()
    rng = random.Random(20261201)
    dna = lambda n: "".join(rng.choice("ACGT") for _ in range(n))  # noqa: E731
    flank_l, cds, flank_r = dna(150), [rng.choice(SENSE) for _ in range(100)], dna(150)
    a = flank_l + "".join(cds) + flank_r
    other = list(cds)
    for k in rng.sample(range(5, 95), 8):
        other[k] = rng.choice([codon for codon in SENSE if CODE[codon] != CODE[cds[k]]])
    letters = flank_l + "".join(other) + flank_r
    longer = a + dna(150)
    shorter = a[:480]
    minus = flank_l + "".join(cds)[::-1].translate(str.maketrans("ACGT", "TGCA")) + flank_r
    minus_longer = minus + dna(152)
    head = dna(151)
    for name, text in (("pctg_q.faa", fasta("q1", "".join(CODE[codon] for codon in cds))),
                       ("nctg_q.fna", fasta("q1", "".join(cds))),
                       ("nctg_a.fna", fasta("contig_1", a)), ("nctg_l.fna", fasta("contig_1", letters)),
                       ("nctg_g.fna", fasta("contig_1", longer)), ("nctg_s.fna", fasta("contig_1", shorter)),
                       ("nctg_0t.fna", fasta("contig_1", a[:300])), ("nctg_m.fna", fasta("contig_1", minus)),
                       ("nctg_mg.fna", fasta("contig_1", minus_longer)),
                       ("nctg_ms.fna", fasta("contig_1", minus[:520])),
                       ("nctg_0p.fna", fasta("contig_1", head + a)),
                       ("nctg_0pm.fna", fasta("contig_1", head + minus))):
        (args.out / name).write_text(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
