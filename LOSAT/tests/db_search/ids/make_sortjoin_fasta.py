#!/usr/bin/env python3
"""Write the FASTA of the line WPUB SORT databases (`make_ids.py --sortjoin-only` builds them) and their queries.

Copies of one record that only `-sorthits` puts next to each other, which NCBI's pairwise reports then show as one hit.
A random protein Q1 of 320 residues (seed 20261222) and its back-translation N1 (960 nucleotides, the queries
`psort_q.faa` and `nsort_q.fna`); the protein records in `psort_a.faa`, `psort_b.faa` and the nucleotide records of the
same layout in `nsort_a.fna`, `nsort_b.fna` (each residue that a record keeps from Q1 has N1's codon, each other one a
codon of its own):
  s1 gb|JHS00001.1|  in a and b (two copies): P, a piece of Q1 (residues 151-260, 8 % substitutions), a spacer S of
                     150 other residues, then R, the residues of X's second piece in another order (the same
                     composition, no hit)
  s3 gb|JHS00003.1|  in b, before s1's copy: residues 31-300 of Q1 with 45 % substitutions (a hit with other scores)
  s2 gb|JHS00002.1|  in a, after s1: P, S, then a second piece of Q1 (residues 21-80, 12 % substitutions; before P's
                     piece in the query, after it in the record, so the two HSPs are never linked)
s2's best HSP is that of s1's copies (the same score and E-value, the records of one length), so NCBI orders the three
by their ordinal ids, the later first: s1 of b, s2, s1 of a. Its second HSP gives s2 the higher total score and query
cover, so `-sorthits 2` and `-sorthits 4` put it first and the copies next to each other.

Two records whose Seq-align ids match but that are not copies (another id and title), with s1's letters, and s2 between
them (`psort_m1.faa`, `psort_m2.faa`, `nsort_m1.fna`, `nsort_m2.fna`): `-sorthits 2` puts them next to each other.
  m1  gb|JHT00001.1| record one, gb|JHT00002.1| record two (s2), gb|JHT00001| record one again: NCBI's lookup of
      the third's id gives the first, whose letters and names NCBI shows for both (one Bioseq)
  m2  gb|JHT00001| record one, gb|JHT00002.1| record two (s2), gb|JHT00001.1| record one again: two Bioseqs, which
      NCBI's pairwise reports show as one hit after the sort (LOSAT refuses them)
  so  gb|JHT00001.1| record one, gb|JHT00001| record one again (`psort_so.faa`, `nsort_so.fna`): next to each other
      in the search's order; NCBI's lookup of the second's id gives the first (one Bioseq, one hit without -sorthits)

`nsort_q4.fna` (line WPUB SORT22B): a random query q0 of 300 nucleotides (seed 20261225) that has no hit on `nsort_so`
at `-evalue 1e-10`, then N1 three times (t1, t2, t3): a run whose query batches (`BATCH_SIZE`) are prefetched or
read one by one (`PRE_FETCH_SEQS_LIMIT`) after a query without hits.

`nsort_rep.fna` and its query `nsort_qr.fna` (line WPUB SORT23): a random unit U of 200 nucleotides (seed 20261226),
the query, and one record of 650 that holds it once and its first 150 nt once more: U at 101-300, the first 150 at
401-550 (random nucleotides between and around them), as gb|JHT00009.1| and then gb|JHT00009| (ids of the so pair's
kind, one record's letters): a BLASTN hit whose alignments overlap on the query.

`psort_hs.faa` and `nsort_hs.fna` (line WPUB SORT32; random residues of seed 20261227 around pieces of Q1, each with
its codon): three records of 160 residues, which the search finds in the order second, first, third:
  gb|JHT00001.1| record one          residues 1-60 of Q1
  gb|JHT00001| record one again      residues 61-150 of Q1; NCBI's lookup of its id gives the first: one hit with it
  gb|JHT00001.2| record one, new     residues 81-120 of Q1; its id matches the second's, not the first's
`-sorthsps 2` (query start) puts the second's HSP last in the hit of the first two, next to the third.
`psort_qs.faa` (line WPUB S47): residues 1-105 of Q1, a query that finds the three in their own order, first, second,
third: NCBI's outfmt 0 shows them as one hit (the third's id matches the second's), its outfmt 5 the third in a hit of
its own (it does not match the first's).

Two of the three alone (line WPUB S49):
  psort_h2.faa  gb|JHT00001.1|, then gb|JHT00001|
  psort_hr.faa  the same two in the other order, so that a lookup of gb|JHT00001| gives its own record
  nsort_h2.fna  gb|JHT00001.1| and gb|JHT00001| with each other's letters, so that a search finds the first first
Queries of the line WPUB S49, for these databases:
  psort_qv.faa, nsort_qv.fna  three queries that find one record each: v1 the last 60 residues of the first, v2 those
                              of the third, v3 the last 50 of the second (30 of them from Q1)
  psort_qb.faa                v3, then residues 1-95 of Q1, which find the first and then the second
  psort_qf.faa                Q1 as `psq1`, then its residues 1-159 as gb|JHT00001.3|: NCBI finds the second record's id
                              as this query with -parse_deflines
  nsort_qf.fna                N1 as gb|JHT00001.3|
  psort_ql.faa, psort_qo.faa  the records of psort_qf.faa in the other order, and its second alone (line RG-X, #2201)
  psort_qn.faa                gb|JHT00001.3| as in psort_qf.faa, then psort_qs.faa's residues 1-105 of Q1 (line RG-X, #2201)
Line RG-X, #2201 (queries whose id finds gb|JHT00001| with -parse_deflines):
  psort_sp.faa  gb|JHT00001.1| (residues 61-150 of Q1), gb|JHT00001| (1-60), gb|JHT00001.2| (151-190): the ids of the
                first and the third match the second's, not each other's, and `-sorthsps 2` puts those two next to
                each other
  psort_2p.faa  gb|JHT00001.2| (residues 21-28 of Q1, a hit above psiblast's inclusion threshold), gb|JHT00001|
                (61-150): one hit in both parts of the table of psiblast's second round
  psort_3p.faa  gb|JHT00003.1| (residues 56-155 of Q1, a fifth of them replaced, most of 86-115), gb|JHT00001| (1-55),
                gb|JHT00002.1| (34 residues of the first, which Q1 finds only by the first's model), gb|JHT00001.1|
                (6-18): in psiblast's second round the third stands between the two of matching ids, which follow
                each other in the part of the sequences found again
  psort_tx.faa  the records of psort_h2.faa, built with taxid 9606
  psort_4p.faa  gb|JHT00003.1| (residues 51-80 of Q1, 50 others, 131-155), gb|JHT00001| (those 50), gb|JHT00002.1|
                (201-213 of Q1), gb|JHT00001.1| (18 of the 50; `psort_4p.map` gives it and the second taxid 9606): the first's model finds the
                second and the fourth in psiblast's second round, the third, found by both rounds, between them
  psort_v0.faa, psort_v1.faa  gb|JHT00001| (residues 11-150 of Q1) and gb|JHT00001.1| (151-200); another record
                gb|JHT00001.1| (151-190): three sequences of one hit, all ids of which match, in two databases
  psort_w0.faa, psort_w1.faa  psort_hs.faa's first two records, and its third: the three in two databases
  psort_fl.faa  gb|JHT00001.1| (no piece of Q1; make_ids.py puts a byte 0xE9 for the `#` of its title), gb|JHT00001.2|
                (residues 61-155 of Q1), gb|JHT00001| (1-58), gb|JHT00001.3| (101-125): the first two hits have
                matching ids, and the lookup of gb|JHT00001| gives the first record, which is no hit
  psort_qw.faa, psort_q1.faa  Q1 as gb|JHT00001.3| and as gb|JHT00001.1|
  psort_qh.faa  gb|JHT00001.3| as in psort_qf.faa, then residues 1-58 of Q1, which find gb|JHT00001.1| alone
Line WPUB S50:
  psort_qe.faa                residues 101-145 of Q1, then 1-60: the second's alignment comes first in the query
  psort_qm.faa                residues 35-90 of Q1, the end of the first's piece and the start of the second's

`psort_pdb1.faa` and `psort_pdb2.faa` (line WPUB S47): the letters of the three as `-subject` records with PDB ids, for
`-parse_deflines`. An id without a chain matches both chains, and the chains do not match each other. With `psort_q.faa`
the search finds the second record first, then the first, then the third:
  pdb1  pdb|1ABC|AA, pdb|1ABC|, pdb|1ABC|BB: found first is the one without a chain; one hit in outfmt 5
  pdb2  pdb|1ABC|, pdb|1ABC|AA, pdb|1ABC|BB: found first is chain AA; the third is a hit of its own in outfmt 5
`psort_pdb3.faa` and `nsort_pdb3.fna` (line WPUB S61): the letters of `m1` as `pdb|1ABC|A`, `gb|JHT00002.1|` and
`pdb|1ABC|`: the first and the third match, with the second between them until `-sorthits 2`.

usage: make_sortjoin_fasta.py [--out LOSAT/tests/db_search/ids]
"""
import argparse
import random
from pathlib import Path

AA = "ACDEFGHIKLMNPQRSTVWY"
CODONS = {
    "A": ["GCT", "GCC", "GCA", "GCG"], "C": ["TGT", "TGC"], "D": ["GAT", "GAC"], "E": ["GAA", "GAG"],
    "F": ["TTT", "TTC"], "G": ["GGT", "GGC", "GGA", "GGG"], "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"],
    "K": ["AAA", "AAG"], "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"], "M": ["ATG"], "N": ["AAT", "AAC"],
    "P": ["CCT", "CCC", "CCA", "CCG"], "Q": ["CAA", "CAG"], "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], "T": ["ACT", "ACC", "ACA", "ACG"],
    "V": ["GTT", "GTC", "GTA", "GTG"], "W": ["TGG"], "Y": ["TAT", "TAC"],
}
TITLES = {
    "s1": "gb|JHS00001.1| copied record one",
    "s2": "gb|JHS00002.1| two-piece record two",
    "s3": "gb|JHS00003.1| other record three",
}
LAYOUT = {"a": ["s1", "s2"], "b": ["s3", "s1"]}
# Records whose Seq-align ids match but that are not copies: (title, record) in the order of the database.
MATCHING = {
    "m1": [("gb|JHT00001.1| record one", "s1"), ("gb|JHT00002.1| record two", "s2"),
           ("gb|JHT00001| record one again", "s1")],
    "m2": [("gb|JHT00001| record one", "s1"), ("gb|JHT00002.1| record two", "s2"),
           ("gb|JHT00001.1| record one again", "s1")],
    "so": [("gb|JHT00001.1| record one", "s1"), ("gb|JHT00001| record one again", "s1")],
}


def wrap(seq: str) -> str:
    return "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    out = ap.parse_args().out
    rng = random.Random(20261222)
    q1 = "M" + "".join(rng.choice(AA) for _ in range(319))
    n1 = [rng.choice(CODONS[a]) for a in q1]

    def piece(start: int, end: int, rate: float) -> list[tuple[str, str]]:
        """Residues start..end of Q1 with substitutions, each with its codon."""
        kept = []
        for at in range(start, end):
            if rng.random() < rate:
                residue = rng.choice([a for a in AA if a != q1[at]])
                kept.append((residue, rng.choice(CODONS[residue])))
            else:
                kept.append((q1[at], n1[at]))
        return kept

    p = piece(150, 260, 0.08)
    spacer = [(a, rng.choice(CODONS[a])) for a in (rng.choice(AA) for _ in range(150))]
    second = piece(20, 80, 0.12)
    shuffled = second[:]
    rng.shuffle(shuffled)
    records = {"s1": p + spacer + shuffled, "s2": p + spacer + second, "s3": piece(30, 300, 0.45)}
    (out / "psort_q.faa").write_text(f">psq1 query one\n{wrap(q1)}")
    (out / "nsort_q.fna").write_text(f">nsq1 query one\n{wrap(''.join(n1))}")
    for db, names in LAYOUT.items():
        for kind, column, extension in (("psort", 0, "faa"), ("nsort", 1, "fna")):
            (out / f"{kind}_{db}.{extension}").write_text("".join(
                f">{TITLES[name]}\n{wrap(''.join(pair[column] for pair in records[name]))}" for name in names))
    for db, titled in MATCHING.items():
        for kind, column, extension in (("psort", 0, "faa"), ("nsort", 1, "fna")):
            (out / f"{kind}_{db}.{extension}").write_text("".join(
                f">{title}\n{wrap(''.join(pair[column] for pair in records[name]))}" for title, name in titled))
    other = random.Random(20261225)
    q0 = "".join(other.choice("ACGT") for _ in range(300))
    (out / "nsort_q4.fna").write_text(f">q0 nohit\n{wrap(q0)}" + "".join(
        f">{name} copy\n{wrap(''.join(n1))}" for name in ("t1", "t2", "t3")))
    rep = random.Random(20261226)

    def nucleotides(count: int) -> str:
        return "".join(rep.choice("ACGT") for _ in range(count))

    unit = nucleotides(200)
    record = nucleotides(100) + unit + nucleotides(100) + unit[:150] + nucleotides(100)
    (out / "nsort_qr.fna").write_text(f">qr unit\n{wrap(unit)}")
    (out / "nsort_rep.fna").write_text(
        f">gb|JHT00009.1| record nine\n{wrap(record)}>gb|JHT00009| record nine again\n{wrap(record)}")
    around = random.Random(20261227)

    def held(before: int, start: int, end: int) -> list[tuple[str, str]]:
        """160 residues, each with its codon: `before` random ones, start..end of Q1, then random ones."""
        filler = [(a, around.choice(CODONS[a])) for a in (around.choice(AA) for _ in range(160 - (end - start)))]
        return filler[:before] + list(zip(q1[start:end], n1[start:end])) + filler[before:]

    pieces = [("gb|JHT00001.1| record one", held(20, 0, 60)), ("gb|JHT00001| record one again", held(50, 60, 150)),
              ("gb|JHT00001.2| record one, new", held(30, 80, 120))]
    for name, column in (("psort_hs.faa", 0), ("nsort_hs.fna", 1)):
        (out / name).write_text("".join(
            f">{title}\n{wrap(''.join(pair[column] for pair in record))}" for title, record in pieces))
    (out / "psort_qs.faa").write_text(f">psq1s query one, start\n{wrap(q1[:105])}")
    exchanged = [(pieces[0][0], pieces[1][1]), (pieces[1][0], pieces[0][1])]
    for name, column, pair_of in (("psort_h2.faa", 0, pieces[:2]), ("psort_hr.faa", 0, pieces[1::-1]),
                                  ("nsort_h2.fna", 1, exchanged)):
        (out / name).write_text("".join(
            f">{title}\n{wrap(''.join(pair[column] for pair in record))}" for title, record in pair_of))
    ends = [("v1 end of record one", pieces[0][1][100:]), ("v2 end of record one, new", pieces[2][1][100:]),
            ("v3 end of record one again", pieces[1][1][110:])]
    for name, column in (("psort_qv.faa", 0), ("nsort_qv.fna", 1)):
        (out / name).write_text("".join(
            f">{title}\n{wrap(''.join(pair[column] for pair in record))}" for title, record in ends))
    (out / "psort_qb.faa").write_text(
        f">{ends[2][0]}\n{wrap(''.join(pair[0] for pair in ends[2][1]))}>psq1b query one, start\n{wrap(q1[:95])}")
    (out / "psort_qf.faa").write_text(
        f">psq1 plain query\n{wrap(q1)}>gb|JHT00001.3| another query\n{wrap(q1[:159])}")
    found = f">gb|JHT00001.3| another query\n{wrap(q1[:159])}"
    (out / "psort_ql.faa").write_text(f"{found}>psq1 plain query\n{wrap(q1)}")
    (out / "psort_qo.faa").write_text(found)
    (out / "psort_qh.faa").write_text(f"{found}>psq1h query one, start\n{wrap(q1[:58])}")
    (out / "psort_qn.faa").write_text(f"{found}>psq1s query one, start\n{wrap(q1[:105])}")
    (out / "psort_qe.faa").write_text(f">psq1e query one, end and start\n{wrap(q1[100:145] + q1[:60])}")
    (out / "psort_qm.faa").write_text(f">psq1m query one, middle\n{wrap(q1[34:90])}")
    (out / "nsort_qf.fna").write_text(f">gb|JHT00001.3| query one\n{wrap(''.join(n1))}")
    for name, ids in (("psort_pdb1.faa", ("AA", "", "BB")), ("psort_pdb2.faa", ("", "AA", "BB"))):
        (out / name).write_text("".join(
            f">pdb|1ABC|{chain} chain record\n{wrap(''.join(pair[0] for pair in record))}"
            for chain, (_, record) in zip(ids, pieces)))
    for kind, column, extension in (("psort", 0, "faa"), ("nsort", 1, "fna")):
        (out / f"{kind}_pdb3.{extension}").write_text("".join(
            f">{title} subject\n{wrap(''.join(pair[column] for pair in records[name]))}"
            for title, (_, name) in zip(("pdb|1ABC|A", "gb|JHT00002.1|", "pdb|1ABC|"), MATCHING["m1"])))
    three = [("gb|JHT00001.1| record one", held(20, 60, 150)), ("gb|JHT00001| record one again", held(20, 0, 60)),
             ("gb|JHT00001.2| record one, new", held(20, 150, 190))]
    parts = [("gb|JHT00001.2| record one, new", held(60, 20, 28)),
             ("gb|JHT00001| record one again", held(35, 60, 150))]
    for name, records_of in (("psort_sp.faa", three), ("psort_2p.faa", parts), ("psort_tx.faa", pieces[:2])):
        (out / name).write_text("".join(
            f">{title}\n{wrap(''.join(pair[0] for pair in record))}" for title, record in records_of))
    model = random.Random(93)

    def letters(count: int) -> str:
        return "".join(model.choice(AA) for _ in range(count))

    far = "".join(model.choice(AA) if model.random() < (.8 if 30 <= at < 60 else .2) else residue
                  for at, residue in enumerate(q1[55:155]))
    (out / "psort_3p.faa").write_text("".join(f">{title}\n{wrap(record)}" for title, record in (
        ("gb|JHT00003.1| record three", letters(20) + far + letters(30)),
        ("gb|JHT00001| record one again", letters(40) + q1[:55] + letters(50)),
        ("gb|JHT00002.1| record two", letters(40) + far[28:62] + letters(60)),
        ("gb|JHT00001.1| record one", letters(50) + q1[5:18] + letters(70)))))
    model = random.Random(94)
    new = letters(50)
    fill = letters(18)
    model = random.Random(95)
    for name, titled in (
            ("psort_4p", (("gb|JHT00003.1| record three", q1[50:80] + new + q1[130:155]),
                          ("gb|JHT00001| record one again", letters(20) + new + letters(20)),
                          ("gb|JHT00002.1| record two", letters(30) + q1[200:213] + letters(30)),
                          ("gb|JHT00001.1| record one", letters(20) + new[10:28] + letters(30)))),
            ("psort_v0", (("gb|JHT00001| record one again", q1[10:150]),
                          ("gb|JHT00001.1| record one", fill + q1[150:200]))),
            ("psort_v1", (("gb|JHT00001.1| record one, second volume", fill + q1[150:190] + "AC"),))):
        (out / f"{name}.faa").write_text("".join(f">{title}\n{wrap(record)}" for title, record in titled))
    (out / "psort_4p.map").write_text("JHT00001.1 9606\n")
    for name, records_of in (("psort_w0.faa", pieces[:2]), ("psort_w1.faa", pieces[2:])):
        (out / name).write_text("".join(
            f">{title}\n{wrap(''.join(pair[0] for pair in record))}" for title, record in records_of))
    model = random.Random(96)
    (out / "psort_fl.faa").write_text("".join(f">{title}\n{wrap(record)}" for title, record in (
        ("gb|JHT00001.1| record # one", letters(120)),
        ("gb|JHT00001.2| record one, new", letters(20) + q1[60:155] + letters(20)),
        ("gb|JHT00001| record one again", letters(20) + q1[:58] + letters(20)),
        ("gb|JHT00001.3| record one, newer", letters(20) + q1[100:125] + letters(20)))))
    (out / "psort_qw.faa").write_text(f">gb|JHT00001.3| whole query\n{wrap(q1)}")
    (out / "psort_q1.faa").write_text(f">gb|JHT00001.1| whole query\n{wrap(q1)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
