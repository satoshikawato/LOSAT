#!/usr/bin/env python3
"""Line ANONMEM, ANON-MASKEND (2026-12-26): the inputs of the rows db.maskpast.* in dbmask/past/ (nucleotide) and
dbmaskp/past/ (protein): databases whose masks end, or start, past the end of a sequence, so that the unmasked ranges
that a search scans pass the sequence's own letters.

One database of each kind holds one sequence per edge, `past`; the alias files search a part of it (`past_k<N>` its
first N sequences, `past_f<N>` those from the N-th on). makeblastdb refuses a mask past its sequence, so the database is
made with as many masks inside each sequence (`past.asnt`), and each of them is then replaced in the mask column's two
data files (`.?ac`, little-endian, and `.?ab`, big-endian) by the pair of NUCLEOTIDE or PROTEIN below; an end can be
negative as NCBI's Int4. The sequences come in the order kept, then refused, so a search of `past` names the first
refused one. With the masks [s, e) of a sequence, NCBI scans [0, s), [e, next s) .. [e, length).

Nucleotide sequences (1001 bases, 251 bytes of packed data = 1004 bases; every frame 333 residues):
  OID 0 [2000000000, -2000000000): its length overflows Int4; not scanned (`-db_hard_mask`: masks out of order, so
    the hard rows start at OID 1)
  OID 1 [990, 1003) is scanned: past the letters, inside the packed data
  OID 2 [1100, 1105) is past the sequence and shorter than a word: not scanned
  OID 3 the mask runs past the end: no range after it
  OID 4 [0, 1004): to the end of the packed data; the last one BLASTN keeps
  OID 5 [0, 1005): one base more; BLASTN refuses it
  OID 6 [0, 1010): one word (3 residues) past a frame; the last right end the translated searches keep
  OID 7 [-11, 1001): one word before a frame, which they would keep, but [0, 336) on frame -3, whose word at the end
    sentinel's place reads past NCBI's translation of the sequence: refused there; BLASTN refuses it too
  OID 8 [0, 1011) and OID 9 [-12, 1001): one base more, one residue more in a frame; the translated searches refuse them
Protein sequences (400 residues):
  OID 0 the mask runs past the end; OID 1 [0, 403) and OID 2 [-3, 400): one word of 3 past the sequence, kept (with
  words of 2, `-task blastp-short`, OID 1 is refused); OID 3 [0, 404) and OID 4 [-4, 400): refused

Eight smaller databases follow, each in its own folder (sequences of 401 or 403 bases, 200 residues, where no length is
given):
  dbmaskp/past_first: OID 0 [-1, 200), the first byte of the .psq file, and OID 1 [0, 2) then [50, 500), of which the
    one-hit scan (`-window_size 0`) reads nothing, as the first range is shorter than a word
  dbmaskp/past_before: OID 0 [-2, 200), one byte before the .psq file; refused
  dbmask/past_onehit: OID 0 [0, 0) then [60, 1500), as OID 1 of dbmaskp/past_first; OID 1 a mask inside
  dbmask/past_first: OID 0 [-1, 401): BLASTN keeps it where the lookup word is shorter than the word (W - lookup word
    >= 1); q.fna and q_long.fna differ in it for `-task blastn-short` (6 and 7 letters for words of 7)
  dbmask/past_end: OID 0 (403 bases) [101, 404), OID 1 (401 bases) [0, 402) and OID 2 (401 bases) [0, 403): all but
    the last end one base past the sequence, which `-db_hard_mask -ungapped` keeps; it refuses two. Query q0 has 11
    letters of OID 0 with the last at 403, a pad of the last packed byte: the only lookup word that the scan from
    101 + 3 in steps of 4 finds of them is [396, 404). q_two.fna has these 11 and, 10 other letters before them, 13
    more of OID 0 on the same diagonal: two words for a two-hit window
  dbmask/past_greedy: OID 0 (2501 bases) [0, 2504); the query lacks one base in the middle, so that the greedy
    alignment runs far from its seed
  dbmask/past_short: OID 1 (27 bases) [0, 28): shorter than a word of 28, with a word in the range that is scanned
  dbmask/past_next: OID 0 (1000 bases) [0, 1004), OID 1 (1000 bases) a mask inside; the query has a word of 11 that ends
    4 bases past OID 0, and the first 14 bases of OID 1 on the diagonal that the next sequence takes over from it

Usage: make_dbmask_past.py NCBI_BIN (the bin directory of NCBI BLAST+ 2.17.0), in any directory."""
import os
import random
import struct
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NCBI_BIN = Path(sys.argv[1]).resolve()
INT4 = 2**32
AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = dict(zip(AA, "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCG CAG CGT AGC ACC GTG TGG TAT".split()))
FAR = 2_000_000_000

NUCLEOTIDE = [
    [(100, FAR), (INT4 - FAR, 900)],
    [(900, 990), (1003, 1100)],
    [(900, 1100), (1105, 1200)],
    [(900, 1100)],
    [(1004, 1100)],
    [(1005, 1100)],
    [(1010, 1200)],
    [(100, INT4 - 11)],
    [(1011, 1200)],
    [(100, INT4 - 12)],
]
PROTEIN = [
    [(350, 500)],
    [(403, 500)],
    [(100, INT4 - 3)],
    [(404, 500)],
    [(100, INT4 - 4)],
]


def fasta(records):
    out = []
    for name, seq in records:
        out.append(f">{name}\n")
        out.extend(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))
    return "".join(out)


def mask_info(program, masks):
    """The Blast-db-mask-info of `masks`, one list of stored [start, end) pairs per sequence (local ids 1, 2, ..)."""
    parts = []
    for oid, pairs in enumerate(masks):
        items = [f"        {{\n          from {start},\n          to {end - 1},\n"
                 f"          id local id {oid + 1}\n        }}"
                 for start, end in pairs]
        parts.append("      packed-int {\n" + ",\n".join(items) + "\n      }")
    return (f"Blast-db-mask-info ::= {{\n  algo-id 2,\n  algo-program {program},\n"
            "  algo-options \"replaced by masks past the end\",\n"
            "  masks {\n    masks {\n" + ",\n".join(parts) + "\n    },\n    more FALSE\n  }\n}\n")


def build(folder, kind, program, sequences, masks, aliases):
    folder.mkdir(exist_ok=True)
    letter = kind[0]
    source = f"past.f{'n' if kind == 'nucl' else 'a'}a"
    (folder / source).write_text(fasta((f"s{oid} OID {oid}", seq) for oid, seq in enumerate(sequences)))
    inside = [[(20 * j + 10, 20 * j + 11 + oid) for j in range(len(pairs))] for oid, pairs in enumerate(masks)]
    (folder / "past.asnt").write_text(mask_info(program, inside))
    subprocess.run([NCBI_BIN / "makeblastdb", "-in", source, "-dbtype", kind, "-out", "past", "-title",
                    "masks past the end", "-blastdb_version", "4", "-mask_data", "past.asnt"], cwd=folder,
                   env=dict(os.environ, BLAST_USAGE_REPORT="false"), check=True, stdout=subprocess.DEVNULL)
    (folder / f"past.{letter}js").unlink(missing_ok=True)
    for extension, order in (("ac", "<"), ("ab", ">")):
        path = folder / f"past.{letter}{extension}"
        data = path.read_bytes()
        for old, new in zip(inside, masks):
            old, new = (struct.pack(f"{order}{2 * len(p)}I", *(v for pair in p for v in pair)) for p in (old, new))
            assert data.count(old) == 1, (path, old)
            data = data.replace(old, new)
        path.write_bytes(data)
    for name, line in aliases.items():
        (folder / f"past_{name}.{letter}al").write_text(f"TITLE masks past the end\nDBLIST past\n{line}\n")
    print(folder.name, len(sequences), "sequences")


rng = random.Random(20261226)
nucleotide = ["".join(rng.choice("ACGT") for _ in range(1001)) for _ in NUCLEOTIDE]
# The last 25 codons of frame +1 are an open reading frame, so that the protein queries reach the end.
tails = ["".join(rng.choice(AA) for _ in range(25)) for _ in NUCLEOTIDE]
nucleotide = [seq[:924] + "".join(CODON[a] for a in tail) + seq[999:] for seq, tail in zip(nucleotide, tails)]
protein = ["".join(rng.choice(AA) for _ in range(400)) for _ in PROTEIN]

past_n, past_p = HERE / "dbmask/past", HERE / "dbmaskp/past"
build(past_n, "nucl", "dust", nucleotide, NUCLEOTIDE,
      {"k5": "LAST_OID 5", "k7": "LAST_OID 7", "f2k5": "FIRST_OID 2\nLAST_OID 5", "f6": "FIRST_OID 6",
       "f8": "FIRST_OID 8", "f9": "FIRST_OID 9", "f10": "FIRST_OID 10"})
build(past_p, "prot", "seg", protein, PROTEIN, {"k3": "LAST_OID 3", "f5": "FIRST_OID 5"})
(past_n / "q.fna").write_text(fasta((f"q{oid} OID {oid} 939-998", seq[939:999]) for oid, seq in enumerate(nucleotide)))
(past_n / "q.faa").write_text(fasta((f"q{oid} OID {oid} frame +1 308-332", tail) for oid, tail in enumerate(tails)))
(past_p / "q.faa").write_text(fasta((f"q{oid} OID {oid} 340-399", seq[340:]) for oid, seq in enumerate(protein)))
(past_p / "q.fna").write_text(fasta((f"q{oid} OID {oid} 340-399", "".join(CODON[a] for a in seq[340:]))
                                    for oid, seq in enumerate(protein)))


# The smaller databases, each with letters of its own, so that a new one changes no other.
def small(folder, kind, seed, lengths, masks, aliases=None):
    """`build` of random sequences of `lengths` letters in the new folder `folder`; the last 25 codons of a nucleotide
    sequence are open in frame +1. Returns the sequences and those 25 residues of each (none for a protein)."""
    draw = random.Random(seed)
    letters = "ACGT" if kind == "nucl" else AA
    sequences = ["".join(draw.choice(letters) for _ in range(length)) for length in lengths]
    ends = []
    if kind == "nucl":
        ends = ["".join(draw.choice(AA) for _ in range(25)) for _ in lengths]
        for i, end in enumerate(ends):
            stop = len(sequences[i]) // 3 * 3
            sequences[i] = sequences[i][:stop - 75] + "".join(CODON[a] for a in end) + sequences[i][stop:]
    build(folder, kind, "dust" if kind == "nucl" else "seg", sequences, masks, aliases or {})
    return sequences, ends


for name, seed, masks in (("past_first", 1, [[(100, INT4 - 1)], [(2, 50), (500, 600)]]),
                          ("past_before", 2, [[(100, INT4 - 2)]])):
    folder = HERE / "dbmaskp" / name
    sequences, _ = small(folder, "prot", seed, [200] * len(masks), masks)
    (folder / "q.faa").write_text(fasta((f"q{i} OID {i} 1-60", seq[:60]) if i == 0 else (f"q{i} OID {i} 101-160", seq[100:160])
                                        for i, seq in enumerate(sequences)))
    (folder / "q.fna").write_text(fasta((f"q{i} OID {i}", "".join(CODON[a] for a in (seq[:60] if i == 0 else seq[100:160])))
                                        for i, seq in enumerate(sequences)))

folder = HERE / "dbmask/past_onehit"
sequences, ends = small(folder, "nucl", 3, [401, 401], [[(0, 60), (1500, 1600)], [(100, 150)]])
(folder / "q.faa").write_text(fasta((f"q{i} OID {i} frame +1 109-133", end) for i, end in enumerate(ends)))
(folder / "q.fna").write_text(fasta((f"q{i} OID {i} 325-399", seq[324:399]) for i, seq in enumerate(sequences)))

folder = HERE / "dbmask/past_first"
(sequence,), _ = small(folder, "nucl", 4, [401], [[(80, INT4 - 1)]])
(folder / "q.fna").write_text(fasta([("q0 OID 0 1-60", sequence[:60])]))
(folder / "q_long.fna").write_text(fasta([("q0 OID 0 1-300", sequence[:300])]))

folder = HERE / "dbmask/past_end"
sequences, _ = small(folder, "nucl", 5, [403, 401, 401], [[(100, 101), (404, 500)], [(402, 500)], [(403, 500)]],
                     {"k2": "LAST_OID 2"})
# The pad of a last byte with 3 bases is T (the count of its bases); other letters stand on both sides of the 11.
other = dict(zip("ACGT", "CATG"))
(folder / "q.fna").write_text(fasta(
    [("q0 OID 0 394-403 and the pad", other[sequences[0][392]] * 12 + sequences[0][393:] + "T" + "G" * 12)]
    + [(f"q{i} OID {i} 362-401", sequences[i][361:] + "AAGG") for i in (1, 2)]))
two = sequences[0][370:383] + "".join(other[base] for base in sequences[0][383:393]) + sequences[0][393:] + "T"
(folder / "q_two.fna").write_text(fasta([("q0 OID 0 371-383 and 394-403 with the pad", other[sequences[0][369]] * 12 + two + "G" * 12)]))


# The databases of BLASTN's edges between sequences and past the greedy aligner's window: random letters only.
def plain(name, seed, lengths, masks):
    """`build` of random sequences of `lengths` bases in dbmask/`name`: the folder, the sequences and the generator."""
    draw = random.Random(seed)
    sequences = ["".join(draw.choice("ACGT") for _ in range(length)) for length in lengths]
    build(HERE / "dbmask" / name, "nucl", "dust", sequences, masks, {})
    return HERE / "dbmask" / name, sequences, draw


folder, (sequence,), _ = plain("past_greedy", 6, [2501], [[(2504, 5000)]])
(folder / "q.fna").write_text(fasta([("q0 OID 0 without base 1251", sequence[:1250] + sequence[1251:])]))

folder, sequences, _ = plain("past_short", 7, [400, 27], [[(100, 150)], [(28, 2000)]])
(folder / "q.fna").write_text(fasta([("q1 OID 1 1-27 and the pad", "CATGAC" + sequences[1] + "T" + "CTGACTGATC")]))

folder, (first, second), draw = plain("past_next", 8, [1000, 1000], [[(1004, 5000)], [(100, 111)]])
# The query's place of OID 0's word (from base 993, 0-based) and the same diagonal of OID 1's first base, in a table of 128.
word, start = 20, (20 - 993) % 128
query = [draw.choice("ACGT") for _ in range(100)]
query[word - 1:word + 12] = other[first[992]] + first[993:] + "AAAA" + "C"
query[start:start + 15] = second[:14] + other[second[14]]
(folder / "q.fna").write_text(fasta([("q OID 0 994-1000 and 4 pads, OID 1 1-14", "".join(query))]))
