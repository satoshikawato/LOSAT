#!/usr/bin/env python3
"""The profile databases with definition lines without a Seq-id ("lineless" lines; line RG, series D, rps-lineless,
2026-11-27), and their queries.

No NCBI counterpart: test inputs for build.sh (`build.sh - OUT_DIR lineless`). makeprofiledb writes one definition line
with a Seq-id per profile, so these are the committed headers of this directory rewritten: the `.phr` and the header
offsets of the `.pin` of rps_mini, rps_mini3v.00, rps_mini3v.02 and tx3v00 (inflated from their .gz files here), with
make_idlist.py's `drop_seqids` (its source run without its `main()` call, which would rebuild the idlist fixtures).
The other files of each database are the committed ones, so a row replaces only these two
(`rps-gz:rps_mini!phr=ln_a.phr.gz!pin=ln_a.pin.gz`). The rewrite reads only committed bytes: a rebuild gives the
committed files (after `gzip -9 -n`).

Usage: make_lineless.py OUT_DIR   (writes OUT_DIR/ln_*.phr, ln_*.pin, lnw.phr, lnw.pin and OUT_DIR/ln*.faa, ln*.fna)

rps_mini: OID 0 = gnl|CDD|101 (f101 TK-TMK ...), OID 1 = gnl|CDD|102 (f102 ribonucleotide reductase ...), OID 2 =
gnl|CDD|103 (f103 DNA polymerase ...), one line each. The variants:
  ln_a    OID 0: its line, then a copy without the Seq-id titled "f101x extra lineless"
  ln_a0   OID 0: its line, then a copy without the Seq-id and without a title
  ln_b    OID 1: a copy without the Seq-id titled "f102x lead lineless", then its line
  ln_b0   OID 1: a copy without the Seq-id and without a title, then its line
  ln_c    OID 2: its only line without its Seq-id (no Seq-align)
  ln_abc  the edits of ln_a, ln_b and ln_c in one database
rps_mini3v (three volumes of one profile each, searched by the alias rps_mini3v):
  ln3v_a00  rps_mini3v.00 (profile 101) edited as ln_a
  ln3v_c02  rps_mini3v.02 (profile 103) edited as ln_c
tx3v00 (rps_mini3v.00 made with makeprofiledb -taxid 9606), searched alone as rps_mini3v.00 with a taxonomy database:
  lntx_a  edited as ln_a
  lntx_b  its line after a copy without the Seq-id titled "f101y lead lineless"

lnw (line RG-F, item F2g, 2026-11-29): rps_mini with lines of other Seq-ids before a line without one (`set_lines`, which
writes whole definition-line sets: drop_seqids only edits and copies the committed lines, whose copies keep the display id),
so that the outfmt 0 description's walk of the lines (showdefline.cpp:500-536; LOSAT's
`ParsedSubject::description_meets_lineless_line`) passes 4096 bytes before that line when the subject's title is read as a
protein's and not when it is read as a nucleotide's, or the reverse:
  OID 0  gnl|CDD|101 and a local id of 65 bytes (the display id, NCBI's WorstRank choice; the Seq-align id is
         gnl|CDD|101), a title with eight `. [` (a protein's title is eight bytes shorter), then lcl|w101 with a title that
         puts the walk at 4092 bytes as protein and 4100 as nucleotide, then a line without a Seq-id: NCBI's `catch`,
         whose start is the Seq-align id's (`CDD:101 Unknown`)
  OID 1  gnl|CDD|102 and a local id of 65 bytes without a title (`unnamed protein product`, 23 bytes, as protein; empty
         as nucleotide), then lcl|w102 with a title that puts the walk at 4108 bytes as protein and 4085 as nucleotide,
         then a line without a Seq-id: no `catch`, so the start is the display id's, longer than 65 bytes, and NCBI
         BLAST+ 2.17.0 pads the line with spaces without end (LOSAT refuses it)
  OID 2  rps_mini's
  Rows db.il.rtbn.lnw.* search it with -evalue 1e-10, so that q101's report shows only profile 101 (without it, q101's
  report also shows profile 102, whose line NCBI never ends).

Queries (the fragments of build.sh, ids q101 ...; `.fna`, the rpstblastn queries, back-translated with make_idlist.py's
codons: ln101, ln101d, ln102 and ln2b):
  ln101  q101 (profile 101)          ln102  q102 (profile 102)
  ln101d q101d: f101, 30 G, f101 (two HSPs on profile 101)
  ln31   q31: f103, 30 G, f101 (profiles 103 and 101)
  lnall  q101, q102, q103            ln2b   q102, then q101 (two query batches with BATCH_SIZE=1)
"""

import gzip
import struct
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOSAT = HERE.parents[2]

# make_idlist.py's helpers, without its main() call (the file ends with a bare `main()`).
SOURCE = HERE.parent / "make_idlist.py"
text = SOURCE.read_text()
cut = text.rindex("\nmain()")
assert text[cut:].strip() == "main()", "unexpected end of make_idlist.py"
helpers = {"__file__": str(SOURCE), "__name__": "make_idlist_helpers"}
exec(compile(text[:cut] + "\n", str(SOURCE), "exec"), helpers)
drop_seqids, back_translate = helpers["drop_seqids"], helpers["back_translate"]
ber_parse, ber_encode = helpers["ber_parse"], helpers["ber_encode"]

# (output name, committed volume, its .phr/.pin source names, drop_seqids arguments: lines, titles, copies)
EDIT_A = ({0: {1}}, {0: {1: b"f101x extra lineless"}}, {0: [(1, 0)]})
EDIT_B = ({1: {0}}, {1: {0: b"f102x lead lineless"}}, {1: [(0, 0)]})
EDIT_C = ({2: {0}}, None, None)
VARIANTS = [
    ("ln_a", "rps_mini", EDIT_A),
    ("ln_a0", "rps_mini", ({0: {1}}, {0: {1: None}}, {0: [(1, 0)]})),
    ("ln_b", "rps_mini", EDIT_B),
    ("ln_b0", "rps_mini", ({1: {0}}, {1: {0: None}}, {1: [(0, 0)]})),
    ("ln_c", "rps_mini", EDIT_C),
    ("ln_abc", "rps_mini", ({**EDIT_A[0], **EDIT_B[0], **EDIT_C[0]}, {**EDIT_A[1], **EDIT_B[1]},
                            {**EDIT_A[2], **EDIT_B[2]})),
    ("ln3v_a00", "rps_mini3v.00", EDIT_A),
    ("ln3v_c02", "rps_mini3v.02", ({0: {0}}, None, None)),
    ("lntx_a", "tx3v00", EDIT_A),
    ("lntx_b", "tx3v00", ({0: {0}}, {0: {0: b"f101y lead lineless"}}, {0: [(0, 0)]})),
]


def general(db: bytes, tag: int):
    """The BER Seq-id `general` (Dbtag with an integer tag), as makeprofiledb writes gnl|CDD|101."""
    return (0xAA, [(0x30, [(0xA0, [(0x1A, db)]), (0xA1, [(0xA0, [(0x02, tag.to_bytes((tag.bit_length() + 8) // 8, "big"))])])])])


def local(name: bytes):
    """The BER Seq-id `local` with a string tag (lcl|NAME)."""
    return (0xA0, [(0xA1, [(0x1A, name)])])


def set_lines(base: Path, sets):
    """Puts the definition lines `sets` ({oid: [(Seq-ids, title or None)]}, BER Seq-ids of `general` and `local`; no
    Seq-id is a line without one) in place of those of each OID of the version 5 volume `base` (.phr and the header
    offsets of its .pin, as drop_seqids), each line with the taxid of the OID's first line."""
    pin = bytearray(Path(f"{base}.pin").read_bytes())
    phr = Path(f"{base}.phr").read_bytes()
    at = 12  # version, sequence type, volume number
    for _ in range(3):  # title, LMDB name, date
        at += 4 + struct.unpack(">i", pin[at:at + 4])[0]
    num_oids = struct.unpack(">i", pin[at:at + 4])[0]
    at += 4 + 8 + 4  # OIDs, total length, longest
    offsets = [struct.unpack(">i", pin[at + 4 * i:at + 4 * i + 4])[0] for i in range(num_oids + 1)]
    out, starts = bytearray(), []
    for oid in range(num_oids):
        record = phr[offsets[oid]:offsets[oid + 1]]
        starts.append(len(out))
        if oid in sets:
            node, end = ber_parse(record, 0)
            assert end == len(record)
            taxid = [member for member in node[1][0][1] if member[0] == 0xA2]
            node[1][:] = [(0x30, ([(0xA0, [(0x1A, title)])] if title is not None else [])
                           + [(0xA1, [(0x30, list(ids))])] + taxid) for ids, title in sets[oid]]
            record = ber_encode(node)
        out += record
    starts.append(len(out))
    for i, start in enumerate(starts):
        pin[at + 4 * i:at + 4 * i + 4] = struct.pack(">i", start)
    Path(f"{base}.phr").write_bytes(bytes(out))
    Path(f"{base}.pin").write_bytes(bytes(pin))


def filler(tag: str, length: int) -> bytes:
    """A title of `length` bytes: words `TAG-0001 TAG-0002 ...`, cut at `length`, its last byte not a space."""
    words = " ".join(f"{tag}-{i:04d}" for i in range(1, length // 5 + 2))[:length]
    return (words[:-1] + "z" if words.endswith(" ") else words).encode()


def long_display(tag: str) -> bytes:
    """A local id of 65 bytes, whose outfmt 0 description start (the id and a space) is longer than 65 bytes."""
    name = f"d{tag}-a-local-display-id-longer-than-the-65-bytes-of-a-description".encode()
    assert len(name) == 65
    return name


# The walk of a line of other Seq-ids adds ` >`, the FASTA label of its WorstRank id, a space and its title.
TITLE_101 = b"f101 walk. [a]. [b]. [c]. [d]. [e]. [f]. [g]. [h]"


def walk_101(display: bytes, protein_walk: int):
    """OID 0 of lnw: the walk at `protein_walk` bytes as protein, 8 more as nucleotide."""
    return [([general(b"CDD", 101), local(display)], TITLE_101),
            ([local(b"w101")], filler("w101", protein_walk - (len(TITLE_101) - 8) - len(b" >lcl|w101 "))),
            ([], b"f101z lineless after the walk")]


def walk_102(display: bytes, nucleotide_walk: int):
    """OID 1 of lnw: the walk at `nucleotide_walk` bytes as nucleotide, 23 more as protein."""
    return [([general(b"CDD", 102), local(display)], None),
            ([local(b"w102")], filler("w102", nucleotide_walk - len(b" >lcl|w102 "))),
            ([], b"f102z lineless after the walk")]


WALKS = [("lnw", "rps_mini", {0: walk_101(long_display("101"), 4092), 1: walk_102(long_display("102"), 4085)})]

# The fragments of build.sh: (CDD tag, WSSV record, first residue, last residue), 1-based.
FRAGMENTS = {"101": ("YP_009220601.1", 1, 190), "102": ("YP_009220529.1", 301, 480),
             "103": ("YP_009220649.1", 1101, 1290)}
LINKER = "G" * 30
NUCLEOTIDE_QUERIES = {"ln101", "ln101d", "ln102", "ln2b"}


def main():
    out = Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    for name, volume, (lines, titles, copies) in VARIANTS:
        for ext in ("phr", "pin"):
            (out / f"{name}.{ext}").write_bytes(gzip.decompress((HERE / f"{volume}.{ext}.gz").read_bytes()))
        drop_seqids(out / name, lines, titles=titles, copies=copies)
    for name, volume, sets in WALKS:
        for ext in ("phr", "pin"):
            (out / f"{name}.{ext}").write_bytes(gzip.decompress((HERE / f"{volume}.{ext}.gz").read_bytes()))
        set_lines(out / name, sets)
    records, record = {}, None
    for row in (LOSAT / "tests/fasta/WSSV.faa").read_text().splitlines():
        if row.startswith(">"):
            record = row[1:].split()[0]
            records[record] = ""
        else:
            records[record] += row
    frag = {tag: records[acc][first - 1:last] for tag, (acc, first, last) in FRAGMENTS.items()}
    queries = {
        "ln101": [("q101", frag["101"])],
        "ln102": [("q102", frag["102"])],
        "ln101d": [("q101d", frag["101"] + LINKER + frag["101"])],
        "ln31": [("q31", frag["103"] + LINKER + frag["101"])],
        "lnall": [("q101", frag["101"]), ("q102", frag["102"]), ("q103", frag["103"])],
        "ln2b": [("q102", frag["102"]), ("q101", frag["101"])],
    }
    for name, recs in queries.items():
        (out / f"{name}.faa").write_text("".join(f">{n}\n{s}\n" for n, s in recs))
        if name in NUCLEOTIDE_QUERIES:
            back_translate(out / f"{name}.faa", out / f"{name}.fna")


main()
