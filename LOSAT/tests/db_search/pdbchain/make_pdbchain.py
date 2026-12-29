#!/usr/bin/env python3
"""Line RG item K4j: a protein database whose `pdb` Seq-ids hold a chain INTEGER outside 0-255.

Writes, from LOSAT/ (`python3 tests/db_search/pdbchain/make_pdbchain.py NCBI_BIN [NAME ...]`, NCBI_BIN the
directory of NCBI BLAST+ 2.17.0's makeblastdb, psiblast and makeprofiledb, NAME one of DATABASES, all by default), the version 4 database
`tests/db_search/pdbchain/pdbchain` (`.phr .pin .psq .pjs .pog .psd .psi`) of CHAINS: one short protein per
record (`pdup.faa` with one letter changed), with an EMPTY title and the Seq-ids `gb|AB60000<n>.1|` and
`pdb { mol "1AB<n>", chain <N> }` with NO chain-id; and (line RG-KB item 12) `tests/db_search/pdbchain/pdbonly`,
the same records with the pdb Seq-id alone, and `tests/db_search/pdbchain/pdbnorm`, the pdb Seq-ids of NORMALIZED
alone (each record's taxid from `-taxid_map`, TAXIDS): ids whose handle `Normalize` builds anew (a lower-case
molecule, a release date that normalizes) or whose chain is in 128..255, and ids whose handle keeps them (a date
that does not normalize: month 16 or a season; a normalized chain that equals the stored one).

Why: NCBI's `CDeflineGenerator::x_SetTitleFromPDB` (c++/src/objmgr/util/create_defline.cpp:1842-1843)
makes the title of a `pdb` Seq-id without a chain-id from `isprint` of `m_PDBChain` cast to
`unsigned char` and a one-character string of `m_PDBChain` cast to `char`: the low byte of the chain
INTEGER. So chain 321 (0x141) and -191 (0xFF41) give `Chain A`, 383 (0x17F) is not printable and
gives no PDB title, 65 gives `Chain A`, and an absent chain (the ASN.1 DEFAULT 32, which is not
"set") gives no PDB title either.

makeblastdb cannot write such a chain: it writes `chain` = the letter and `chain-id` = the letter
(`pdb|1AB1|A`), so the database is made by makeblastdb with `-parse_seqids -blastdb_version 4` from the
FASTA ids `gb|AB60000<n>.1|pdb|1AB<n>|<letter>` and its stored deflines (`.phr`, BER with indefinite
lengths) are then rewritten: the `chain` INTEGER of the pdb Seq-id set to the wanted value, the
`chain-id` removed, and the header offsets of the index (`.pin`) written again (the approach of
`../t5/make_t5.py` `patch_first_taxid`).

In `pdbchain` the gb Seq-id comes first, so that the report loads the sequence by it. In `pdbonly` a record
whose only Seq-id is such a pdb one is found by NCBI's search but its sequence is not loaded for the report: the
data loader looks up the Seq-id of the id's handle, whose chain is the normalized one (the chain's low byte read back as
a signed char: 65 for 321 and -191, 127 for 383), and serves the sequence only where a stored id compares equal
to it, which `CPDB_seq_id::Match` (chain against chain) does not for 321, -191 and 383: outfmt 0 then prints
`Unknown` and `no longer exists in database...alignment skipped`, XML `Unknown`, and the tabular formats the rows
of a failed lookup (a null pointer exception at the subject accession).

In `pdbnorm` the handle's chain is `chain-id[0]` read as a signed char for an id that `Normalize` builds anew
(c++/src/objects/seq/seq_id_tree.cpp `CSeq_id_PDB_Info::Normalize`: a lower-case molecule letter, or a `rel` Date-std
of year 1-4095, month 1-15, day 1-31, hour 0-30, minute and second 0-62 and no season), and the chain's low byte
read as a signed char for a chain without a chain-id: chain 66 with chain-id "A" then looks up chain 65, which the
stored id does not match (no Bioseq), as chain 200 without a chain-id looks up -56. Chain 66 with chain-id "A" and
a date of month 16 or a season, and chain 65 with chain-id "A" and a date of month 13, load.

In `pdbtwo` (review 2 of item 12, N3) each record has two definition lines: the first holds `pdb|1AB<n>|B` rewritten to
chain 321 without a chain-id (the Seq-align id, whose handle looks up chain 65 = `A`), the second `pdb|1AB<n>|A` (chain
65, chain-id `A`) with the title `t1`; the first line of `1AB1` has no title, that of `1AB2` the title `t0` (TWO_LINES).
NCBI's data loader serves the sequence by the second line, so the reports' Bioseq is made of it: the description line,
the organism report and the heading's generated title of an untitled line show `t1`, the heading lists both lines.
Each line has its own taxid (`-taxid_map`: 100001 for `B`, 100002 for `A`). Its keys are not patched: the first line's
`b` key leads to no lookup that the reports make.

`q_norm0.faa` is the query of the letters of `pdbnorm`'s first record (`1ab6`, which has no Bioseq): its alignment comes
first, before that of `1AB8`, whose label NCBI's BLAST XML cannot write.

`q_pdb1ab6.faa` (line DBID hlb, fix round 2 of slice 2b, N-r2-5) is the query `pdb|1ab6|A` of the letters of `pdbnorm`'s
first record: read with `-parse_deflines`, it holds that record's Seq-align id, whose own lookup gives no Bioseq, so
NCBI's scope finds the query for it, and the query-anchored views (outfmt 1 to 4) write that subject's rows as the
query's Bioseq. `pdbnself` (the same round, P-B1) is `pdbnorm` (its definition lines, rewrites, keys and taxids) whose
first record holds the letters of `../of1/selfseg3.fa`, and `q_pdb1ab6s.faa` the query `pdb|1ab6|A` of those letters:
with `-parse_deflines -seg yes`, NCBI 2.17.0 aborts on the query-anchored views (exit 134), as it does for
`../of1/selfseg3`, whose record is both a query and a subject (PD-LOSAT-NCBI-DEFECTS 1.23).

`pdbnnorm` and `pdbnnself` (line DBID-HLB hlb-pb2, review rv2 P-B2 of PR #1992) are their BLASTN twins: nucleotide
databases of `pdbnorm`'s records back-translated (its definition lines, rewrites and keys; no taxids), `pdbnnself`'s first
record holding the letters of `../of1/bself81.fa`. `q_pdb1ab6.fna` is the query `pdb|1ab6|A` of `pdbnnorm`'s first
record's letters, whose rows BLASTN's outfmt 1 to 4 write as the query's Bioseq under `-parse_deflines`; `q_pdb1ab6s.fna`
the query `pdb|1ab6|A` of the letters of `../of1/bself81_q.fa`: with `-task blastn -parse_deflines`, NCBI 2.17.0 aborts on
the query-anchored views (exit 134), as it does for `../of1/bself81`, whose record is both a query and a subject.

`q_pdb1ab1.faa` is the query `pdb|1AB1|A` of the duplicated record's letters (decision KB-12-1 of line RG-KB item 12): read
with `-parse_deflines`, its Bioseq holds the id of the handle of `1AB1` chain 321 (chain 65), so NCBI's scope finds the
query for that sequence in `pdbonly` and `pdbtwo`.

`q_gbpdb1ab1.faa` (line PS, PS-FQB) is the query `gb|AB999999.1|ABNAME|pdb|1AB1|A` of the same letters, and
`q_gbpdb1ab1_n0.faa` that query followed by `q_norm0.faa`'s: read with `-parse_deflines`, the query holds the Seq-align id
`pdb|1AB1|A` of `pdbdual`'s first record, so NCBI's scope finds the query for that sequence in the reports of PSIBLAST and
DELTABLAST (rows `db.fqb.*`).

`q_pdb1ab1_n0.faa` (line PS, PS-FQB-O3) is `q_pdb1ab1.faa`'s query followed by `q_norm0.faa`'s (`qn0`, whose hits
include the dual record), `q_n0_pdb1ab1.faa` the same two queries the other way round, and `q_pdb1ab1_z.faa` and
`q_z_pdb1ab1.faa` that query with `qz`, letters with no hit in `pdbdual`: PSIBLAST reads them in batches of one query,
so the prefetch of `qn0`'s batch loads the dual record without the query that holds its Seq-align id and stops the run
(exit 2), while with `qz` the query's report writes the dual record's `Hit` as the catch of its load (rows
`db.fqb.o3.*`). `q_pdb1ab1_x.faa` is the query `pdb|1AB1|A` of `pdbdualx`'s X letters: read with `-parse_deflines`, X's
`Hit` is tied to the query, and its load throws as the lookup of `pdb|1AB1|A` gives the dual record, so its catch writes
the dual record's length (rows `db.fqb.o3.ps.qx.*`). `q_dn_pdb1ab1.faa` (line PS, PS-FQB-O3-L) is `qdn`, the letters of
`pdbdualdomn`'s dual record `dom notkept`, followed by `q_pdb1ab1.faa`'s query, and `q_pdb1ab1_dn.faa` the same two
queries the other way round: with `pdbdualdomn` as the domain database, `qdn`'s domain section shows that record
(rows `db.fqb.o3l.dl.domn.*`). `q_dn.faa` is `qdn` alone: no query holds that record's Seq-align id, so with the
prefetch off NCBI writes its domain section `Hit` as the catch of its `-db` load (rows `db.fqb.o3l.dl.domn.dn.*`).
`q_pdb1ab1_gbn0.faa` (line PS, PS-FQB-O3) is `q_pdb1ab1_n0.faa` with `qn0` named `gb|AB600001.1|`, the Seq-align id of
`-db` `Hit`s of the first query: with DELTABLAST's rounds and `-show_domain_hits` (`pdbdualdom`), the second query's
domain section makes the first query's held report before its round 1's prefetch stops the run (exit 2), and the scope
of that batch finds the second query for those `Hit`s, so the XML2 and JSON reports write its title there (rows
`db.fqb.o3.dl.dom.pg.*`; `db.fqb.o3.dl.dom.pn.*` are `q_pdb1ab1_n0.faa`'s).

`q_pdbonly_two.faa` (line RG-KB item 12-exc, review L1) holds two queries: `qd4`, the letters of `pdbonly`'s `1AB4` record
(chain 65, which loads), whose best hit is that record, then `pdq`, the duplicated record's letters, whose best hit is
`1AB3` (chain 383, an empty Bioseq handle): with `-max_target_seqs 1` the first query's report is written in full before
the second query's row stops.

`pdbn` (review 3 of item 12, F2) is the nucleotide database of `pdbonly`'s first two records back-translated (one codon
per letter, BACK), with the Seq-ids `pdb|1AB1|A` and `pdb|1AB2|A` as makeblastdb writes them (no rewrite), and
`q_pdb1ab1.fna` the query `pdb|1AB1|A` of the duplicated record's letters back-translated: NCBI's scope finds the query
(`q_pdb1ab1.faa` in TBLASTN, `q_pdb1ab1.fna` in BLASTN and TBLASTX) for `1AB1`.

`pdbdualdom` (line PS, PS-FQB-O3) is DELTABLAST's domain database (-rpsdb; -db is `pdbdual`) of DUALDOM: one profile
for each of `pdbdual`'s four records (their letters, Seq-ids and titles `dom first`, `dom dual`, `dom after`, `dom alt`),
made by makeprofiledb -dbtype delta -blastdb_version 4 from one PSSM each (psiblast's PSSM of the record's letters
against a database of DUALDOM's letters, with the record's Seq-ids, no scores, and as the delta columns each letter's
weighted frequency 1 and 10 independent observations), its dual record's pdb Seq-ids then rewritten as `pdbdual`'s
(`with_pdbs`). So the domain loader's lookup of `pdb|1AB1|A` gives the domain's dual record, whose load throws as
`pdbdual`'s does: with `-show_domain_hits`, the domain section's `Hit` of that record is NCBI's catch form, and so is
`pdbdual`'s dual record's `Hit`, whose walk of the loaders ends at the domain loader's throw (rows `db.fqb.o3.dl.dom.*`).
`pdbdualdoms` is the same with the domain's dual record cut to its first DUALDOM_SHORT letters: NCBI's catch writes
the length that the domain loader gives for the id, asked before `-db`'s, so `pdbdual`'s dual record's `Hit` has `len`
200, not its own 220 (rows `db.fqb.o3.dl.doms.*`). `pdbdualdomn` is `pdbdualdom` with the domain's dual record replaced by
`dom notkept`: DUALDOMN_LETTERS letters that hit no query (`alt_letters`, seed DUALDOMN_SEED), made with the one pdb
Seq-id 1AB1 chain A and rewritten to 1AB1 chain 321 without a chain-id, so the domain lookup of `pdb|1AB1|A` gives it
and its load keeps no Bioseq (rows `db.fqb.o3.dl.domn.*`). `pdbdualdomok` holds one profile, `dom ok`: DUALDOMOK_LETTERS
letters that hit no query (`alt_letters`, seed DUALDOMOK_SEED), more than the queries' 220, with the Seq-id `pdb|1AB1|A`
as makeprofiledb writes it (no rewrite), so the domain lookup of `pdb|1AB1|A` gives it and its load does not throw:
with `-show_domain_hits` NCBI's scope takes it for `pdbdual`'s dual record, whose own load throws (rows
`db.fqb.o3.dl.domok.*`).

`pdbdualdomh` (line PS, PS-FQB-O3-L) is `pdbdualdomn` with `dom after` replaced by a record of letters that hit no other
record (`alt_letters`, seed DUALDOMH_SEED) and two definition lines: `gb|AB600003.1| dom holder`, then `pdb|1AB1|A dom
second`, the Seq-align id of `dom notkept`. It is made with the one definition line `dom holder` of the Seq-ids
`gb|AB600003.1|` and `pdb|1AC1|A`, whose pdb Seq-id is then moved into a line of its own as 1AB1 (`with_second_line`),
and its keys of 1AC1 rewritten to 1AB1 (`patch_holder_keys`). The domain lookup of `pdb|1AB1|A` still gives `dom notkept`,
but a load of this record registers the id in NCBI's domain loader, which then gives this record for it.
`q_domh_dn.faa` is the query `qh1` of this record's letters, then `qdn`: with the prefetch off, the first query's
domain section loads this record and NCBI writes it as the domain `Hit` of the second query; `q_dn.faa` loads it after
its domain section (rows `db.fqb.o3l.dl.domh.*`).

Two more holders of the id (line PS, PS-FQB-O3-L; rows `db.fqb.o3l.dl.mh.*`, `db.fqb.o3l.dl.domh.*` and
`db.fqb.o3l.dl.domkh.*`). `pdbdualmh` (-db) is `pdbdual` with `after` replaced by a record of the letters of
`pdbdualdomh`'s third record and two definition lines, `gb|AB600009.1| main holder` and `pdb|1AB1|A main second`, made as
that one: -db's own data loader, once it has loaded this record (the query `qh1` of `q_domh_dn.faa`), gives it for the
id. `pdbdomkh` (-rpsdb) is `pdbdualdomh` with its dual record's Seq-ids (titled `dom kept throws`) as `pdbdualdom`'s, so
that the domain loader keeps that record for the id and its build throws. `q_dnhdual.faa` is the query `qc`: the letters
of `dom notkept`, the first HOLDER_PART letters of `pdbdualdomh`'s third record, then `pdbdual`'s dual record's (with
`pdbdualy` as -db: the domain section's catch, the load of the holder, then -db's `Hit` of the id); `q_hdual.faa` is the
query `qh` of the last two parts, without the domain `Hit` of `dom notkept`. `q_n_own.faa` holds `qn`, the letters of
`pdbdualnorm`'s record of `pdb|1AB1|A`, then that record itself (its id, title and letters) as a query (rows
`db.fqb.o3l.dl.own.*`).

`pdbdualnorm` (line PS, PS-FQB-O3) is `pdbdual` with its dual record replaced by a normal record of the same letters (220)
whose one Seq-id is `pdb|1AB1|A` as makeblastdb writes it: its load does not throw. With `pdbdualdomn` as the domain
database, whose lookup of that id gives the 200 letters of `dom notkept`, NCBI's tabular `slen` of the record asks the
domain loader for the id's length before `-db`'s, and that loader answers 200 where the batch's scope holds no Bioseq of
the id: a row without a field that loads the subject, in the first round with the prefetch off, writes 200; with the
prefetch on, which loads the record into the scope first, 220; in the second round, after the first round's PSSM read
loaded it, 220 (rows `db.fqb.o3.dl.norm.*`).

`pdbtagdual` (line DBID pf9b, review of the merge of item pfoff-9, M1) holds the three records of
`../ids/pordtagc.faa` (`gnl|BL_ORD_ID|x051`, a packed text tag whose lookup throws on its id) and `pdbdual`'s `dual`
and `first`; `pdbntagdual` is its back-translation, and `q_tagdual.faa` / `q_tagdual.fna` the queries `qd` (the
duplicated record's letters) and `qa`, `qb` of `../ids/nordtag_q.faa`. NCBI's prefetch fails at the text tag before it
looks `dual` up, and the reports read `dual` one by one, as with the prefetch off.

`pdbtagdualx` (line DBID pf9b, review pf9br, M1) holds `pdbtagdual`'s three records of `../ids/pordtagc.faa`, the dual
record, `pdbdualx`'s X and `first`; `pdbntagdualx` is its back-translation, and `q_tagdualx.faa` / `q_tagdualx.fna` the
queries `qad` (the letters of `qa` of `../ids/nordtag_q.faa`, then the dual record's) and `qx` (X's letters). With
BATCH_SIZE=1 the first batch's prefetch fails at the text tag and its reports load the dual record, whose throwing load
registers the handle of `pdb|1AB1|A` with it in NCBI's data loader; the second batch's prefetch stops at X, whose
lookup gives the dual record, which the data loader now gives without the lookup: the same throw, exit 2.

The XML2 and JSON reports (outfmt 13-16) of a `Hit` whose load throws (line PS item DLTX-S2): NCBI's `Hit` catches the
throw of its Bioseq's build and writes its Seq-align id alone, and each later `Hit` loads its own Seq-align id.
`q_dualxb.faa` is the query `gb|AB999999.1|ABNAME|pdb|1AB1|A` of X's letters (its hits: X, whose Seq-align id
`pdb|1AB1|A` gives the dual record first, then `first`, then the dual record itself, caught again);
`q_dualxd.faa` the query `gb|AB999997.1|ABNAMG|pdb|1AB1|A` of the dual record's letters, then X's (the dual record's
`Hit` first, X later). `pdbdual2x` holds `pdbdualx`'s records and a second group of 1AB2: `dual2` (chains 321 and
65 of 1AB2 without chain-ids, the letters of the third record of `pdup.faa`) and X2 (`pdb|1AB2|C` rewritten to 1AB2
chain 65, ALT_X2 letters of seed ALT_X2_SEED), and `q_dual2x.faa` the query `gb|AB999999.1|ABNAME|pdb|1AB1|A|pdb|1AB2|A`
of X's letters, then X2's: X2's Seq-align id is another than X's, and its `Hit` is caught too. `pdbdualy` holds
`first`, the dual record and Y, a record of X's letters with the Seq-id `gb|AB600005.1|` alone: with the prefetch
off, `q_dualx.faa` (`qx`) runs two rounds whose second report carries the dual record's caught `Hit`.
`q_dualfirst.fna` (line RG-KB item X7-3 PR-D, review rv70r8 LOW-1) is the query `gb|AB600001.1|`, the Seq-id of
`first`, of the duplicated record's letters back-translated: read with `-parse_deflines`, NCBI's scope finds the query
for `first` in `pdbdualx`, and BLASTX's prefetch of the batch stops at the dual record, whose Bioseq's build throws.
`q_tagdualdt.faa` (`qdt`) is the query of `qd`'s letters, then `qa`'s: on `pdbtagdual` with the prefetch off, its
report catches the dual record's `Hit`, and the later `Hit` of the record with the text tag throws on its id in
the `catch` too (the length's lookup, outside any `try`), which ends the report where NCBI's ends.

`pdbblank` and `pdbblankb` (line WQA D63-presort-join, M1 and M2) hold two records whose Seq-align ids match (a blank
chain matches any chain) and that are not copies of one record: `pdb|1AB1| blank` (makeblastdb's own form, not rewritten)
and `pdbdual`'s `dual` (the Seq-align id `pdb|1AB1|A`, whose Bioseq build throws). With the prefetch off
(PRE_FETCH_SEQS_LIMIT=0) NCBI's reports join them into one hit, and its XML and JSON look each HSP's subject up by the
HSP's own Seq-align id (`blastxml_format.cpp` and `blastxml2_format.cpp`, each HSP in its own `try`): the HSPs of `dual`
are caught (no coordinates, no letters), those of the blank record written in full. In `pdbblank` the dual record's
letters are the strong ones (the hit's first Seq-align id is the one that throws), in `pdbblankb` the blank record's
(the joined subject's own lookup throws). The weak letters (`weak_letters`) score below the strong ones.

`pdbnthrow` (line DBID item rf-2, review 1 L1) is a nucleotide database of two records: `lcl|nohit0` (letters
without a hit, NOHIT_SEED), then `pdbn`'s first record with one definition line of the Seq-ids `pdb|1AB1|B`,
rewritten to chain 321 without a chain-id (the Seq-align id, whose handle looks up chain 65 = `A`), and
`pdb|1AB1|A`, titled `t1`: NCBI's load of it throws (no definition line holds the handle's id as the load reads
the ids), but `q_pdb1ab1.faa` read with `-parse_deflines` holds that id, so NCBI's scope finds the query and
nothing is loaded. The record that the query hits is the second (rank 0 among the reported, ordinal 1). Its keys
are not patched, as `pdbtwo`'s.

The sequence index files (`.psd`, `.psi`) keep the ids as makeblastdb wrote them except that the letter
that ends a pdb key is the low byte of the stored chain (`GetChain()` cast to `char`, as
`CPDB_seq_id` forms the chain of a Seq-id without a chain-id), lower case, the keys the search looks
each hit's sequence up by.
The key lines have the same length, so `.psi` (the first key of each page) does not change.

`pdbcopya` to `pdbcopyd` (line PS, PS-FQB-O3; version 5) hold `q_norm0.faa`'s letters in two swapped parts
(`swapped_letters`), so that each record has two alignments: `gb|AB600003.1|` then `gb|AB609998.1|`; `gb|AB600003.1|`
again; `gb|AB600003|`; and `gb|AB600003.3|`. `pdbdualdomn` holds `gb|AB600003.1|`: in `-db "pdbcopya pdbcopyb"` its sequence answers two
hits with another between them (rows `db.fqb.o3.dl.copy.*`).

`pdbdualu` and `pdbdualdomnu` (line PS, PS-FQB-O3) are `pdbdual` and `pdbdualdomn` with one title stored as a
UTF8String, whose read makes NCBI post its warning (803.10): `first` in the first, `dom notkept` in the second. They are
copies of the two databases' files (without `.pjs`, which names them) with that title's tag byte changed (UTF8_TITLES;
rows `db.fqb.o3.dl.u8.*`).

`pdbv5ids` and `pdbv5noids` (line PS, PS-FQB-O3) are version 5 databases of V5_DATABASES, the first with Seq-ids
(-parse_seqids: `pdb|1AB1|A` and `gb|AB600003.1|`), the second, of X's letters, without: searched together
(`-db "pdbv5ids pdbv5noids"`), the lookup of an accession fails in the second's files (`DB contains no accession info.`;
rows `db.fqb.o3.dl.v5.*`).

Python 3 standard library only; makeblastdb, blastdbcmd, psiblast and makeprofiledb are NCBI's (the comparison oracle
builds the inputs, under the caller's `flock` on the oracle lock; makeblastdb and makeprofiledb write the build
date into the index file, and makeblastdb into the `.pjs` file too, so a rebuild differs from the files in their dates
alone; `pdbdualu` and `pdbdualdomnu` are copied from the files that are there).
"""
import os
import random
import re
import struct
import subprocess
import sys

HERE = os.path.join("tests", "db_search", "pdbchain")
PDUP = os.path.join("tests", "db_search", "ids", "pdup.faa")

# (record id, FASTA chain letter, chain INTEGER stored; None: the chain left out, the DEFAULT 32).
CHAINS = [
    ("1AB1", "A", 321),
    ("1AB2", "B", -191),
    ("1AB3", "C", 383),
    ("1AB4", "D", 65),
    ("1AB5", "E", None),
]


def letters(path):
    return "".join(line.strip() for line in open(path) if not line.startswith(">"))


def tlv_end(data, at):
    """The end of the BER value at `at` (indefinite constructed values walked)."""
    at += 1
    first = data[at]
    at += 1
    if first == 0x80:
        while data[at:at + 2] != b"\x00\x00":
            at = tlv_end(data, at)
        return at + 2
    if first < 0x80:
        return at + first
    count = first - 0x80
    return at + count + int.from_bytes(data[at:at + count], "big")


def ber_integer(value):
    """The minimal two's complement content of an INTEGER."""
    size = 1
    while not -(1 << (8 * size - 1)) <= value < (1 << (8 * size - 1)):
        size += 1
    return value.to_bytes(size, "big", signed=True)


def with_chain(record, chain):
    """`record` (a `Blast-def-line-set` of one line, as makeblastdb writes it for `gb|ACC|pdb|ID|X`: title
    [0], seqid [1] holding `gb { accession }` and `pdb { mol [0], chain [1], chain-id [3] }`, taxid [2])
    with the chain INTEGER of the pdb Seq-id `chain` (None: no `chain` element, the DEFAULT 32) and no
    chain-id."""
    assert record[:4] == b"\x30\x80\x30\x80", record[:4].hex()
    at = 4
    while record[at] != 0xA1:
        at = tlv_end(record, at)
    assert record[at:at + 4] == b"\xa1\x80\x30\x80", record[at:at + 4].hex()
    at += 4  # the Seq-ids of the set
    while record[at] != 0xAE:  # pdb [14]
        assert record[at:at + 2] == b"\xa4\x80", record[at:at + 2].hex()  # gb [4]
        at = tlv_end(record, at)
    assert record[at:at + 4] == b"\xae\x80\x30\x80", record[at:at + 4].hex()
    seq = at + 2
    end = tlv_end(record, seq)
    inner = seq + 2
    mol_end = tlv_end(record, inner)
    assert record[inner] == 0xA0, record[inner:mol_end].hex()
    chain_end = tlv_end(record, mol_end)
    assert record[mol_end] == 0xA1, record[mol_end:chain_end].hex()
    id_end = tlv_end(record, chain_end)
    assert record[chain_end] == 0xA3 and id_end == end - 2, record[chain_end:end].hex()
    new = record[inner:mol_end]
    if chain is not None:
        content = ber_integer(chain)
        new += b"\xa1\x80\x02" + bytes([len(content)]) + content + b"\x00\x00"
    return record[:inner] + new + record[end - 2:]


# The records of `pdbnorm`: (molecule, FASTA chain letter, chain INTEGER, release date, chain-id). The date is
# None or the Date-std members as {name: value} (year, month, day, season).
NORMALIZED = [
    ("1ab6", "A", 66, None, "A"),
    ("1AB7", "A", 66, {"year": 2000, "month": 13}, "A"),
    ("1AB8", "C", 200, None, None),
    ("1AB9", "A", 66, {"year": 2000, "month": 16}, "A"),
    ("1ABA", "A", 66, {"year": 2000, "season": "spring"}, "A"),
    ("1ABB", "A", 65, {"year": 2000, "month": 13}, "A"),
]

# The databases of NORMALIZED's records: `pdbnorm`, and `pdbnself`, whose first record holds SELFSEG3's letters;
# their nucleotide twins (NUCL_NORM_DATABASES, line DBID hlb-pb2): `pdbnnorm`, `pdbnorm` back-translated, and
# `pdbnnself`, whose first record holds BSELF81's letters.
NUCL_NORM_DATABASES = ("pdbnnorm", "pdbnnself")
NORM_DATABASES = ("pdbnorm", "pdbnself") + NUCL_NORM_DATABASES
SELFSEG3 = os.path.join("tests", "db_search", "of1", "selfseg3.fa")
BSELF81 = os.path.join("tests", "db_search", "of1", "bself81.fa")
BSELF81_Q = os.path.join("tests", "db_search", "of1", "bself81_q.fa")

# The taxid of each record of `pdbnorm` (`-taxid_map`), so that the organism report (outfmt 18) shows the loaded
# ones and leaves out those without a Bioseq.
TAXIDS = [9606, 10090, 9606, 10090, 9606, 10090]

# The records of `pdbtwo`: (molecule, the title of the first definition line or None).
TWO_LINES = [("1AB1", None), ("1AB2", "t0")]

# The records of `pdbdual` (protein) and `pdbndual` (its back-translation): (FASTA line, the k of
# `record_letters`, None for ALT's letters, and the shapes `(mol, chain)` that each pdb Seq-id of the line is
# rewritten to in its order, without a chain-id).
DUAL = [
    ("gb|AB600001.1| first", 0, []),
    ("pdb|1AB1|A|pdb|1AB1|B dual", 1, [("1AB1", 321), ("1AB1", 65)]),
    ("gb|AB600003.1| after", 2, []),
    ("gb|AB600004.1| alt", None, []),
]

# The records of `pdbdualx` (protein) and `pdbndualx` (its back-translation), line DBID pf9b (review 2 of item
# pfoff-9, M1): `first` and `dual` of DUAL, then X, whose one pdb Seq-id `pdb|1AB1|C` is rewritten to 1AB1 chain 65
# without a chain-id (the Seq-align id `pdb|1AB1|A`, whose lookup gives `dual` first) and whose letters are ALT_X
# letters of `alt_letters`, so that X's length differs from `dual`'s.
DUALX = [
    ("gb|AB600001.1| first", 0, []),
    ("pdb|1AB1|A|pdb|1AB1|B dual", 1, [("1AB1", 321), ("1AB1", 65)]),
    ("pdb|1AB1|C other", None, [("1AB1", 65)]),
]
ALT_X = 200

# The records of `pdbdual2x` (line PS item DLTX-S2): DUALX, then `dual2` (the letters of record 2 of `pdup.faa`, the
# pdb Seq-ids rewritten to 1AB2 chains 321 and 65) and X2 (ALT_X2 letters of `alt_letters` with ALT_X2_SEED, its
# pdb Seq-id rewritten to 1AB2 chain 65); "X2" in the letters column is X2's letters.
DUAL2X = DUALX + [
    ("pdb|1AB2|A|pdb|1AB2|B dual2", 2, [("1AB2", 321), ("1AB2", 65)]),
    ("pdb|1AB2|C other2", "X2", [("1AB2", 65)]),
]
ALT_X2 = 190
ALT_X2_SEED = 777

# The records of `pdbdualy` (line PS item DLTX-S2): `first` and `dual` of DUAL, then Y, X's letters (None) with the
# Seq-id `gb|AB600005.1|` alone.
DUALY = DUAL[:2] + [("gb|AB600005.1| y", None, [])]

# The records of `pdbtagdual` (protein) and `pdbntagdual` (its back-translation), line DBID pf9b (review of the merge
# of item pfoff-9, M1): the three records of TAGC (an accession, `gnl|BL_ORD_ID|x051`, a packed text tag whose lookup
# throws on its id, and another accession), then `dual` and `first` of DUAL. NCBI's prefetch looks the packed handles
# up first: its lookup of the text tag fails before that of `dual`'s Seq-align id `pdb|1AB1|A`, which it never makes.
# The FASTA lines of the first three are TAGC's; their Seq-ids are not rewritten.
TAGC = os.path.join("tests", "db_search", "ids", "pordtagc.faa")
TAGDUAL = [(None, None, [])] * 3 + [DUAL[1], DUAL[0]]

# The records of `pdbtagdualx` (protein) and `pdbntagdualx` (its back-translation), line DBID pf9b (review pf9br, M1):
# TAGC's three records, then `dual` of DUAL, X of DUALX (ALT_X letters) and `first`.
TAGDUALX = [(None, None, [])] * 3 + [DUAL[1], DUALX[2], DUAL[0]]

# The records of `pdbdualnorm` (line PS, PS-FQB-O3): DUAL with its dual record replaced by a normal one of the same
# letters, the one Seq-id `pdb|1AB1|A` as makeblastdb writes it (chain 65, chain-id "A"; nothing rewritten), whose load
# keeps a Bioseq.
DUALNORM = [DUAL[0], ("pdb|1AB1|A normal", 1, []), DUAL[2], DUAL[3]]

# The records of `pdbdualmh` (line PS, PS-FQB-O3-L): DUAL with its third record replaced by one of `pdbdualdomh`'s third
# record's letters ("MH"), whose pdb Seq-id `patch` moves into a second definition line of the title DUALMH_SECOND.
DUALMH = DUAL[:2] + [("gb|AB600009.1|pdb|1AC1|A main holder", "MH", []), DUAL[3]]
DUALMH_SECOND = "main second"

# The -db databases of the description line's title (line PS, PS-FQB-O3-L; one record each, none rewritten): name ->
# (FASTA line, letters: "DN", the query `qdn`'s and TITLES_TAIL more of `alt_letters` with TITLES_SEED; "OWN",
# TITLES_OWN letters of `alt_letters` with TITLES_OWN_SEED, which hit no other record; "LESS", the query without its last
# TITLES_LESS letters and as many of `alt_letters` with TITLES_LESS_SEED, a lower score than "DN").
TITLES = {
    "pdbtitles": ("pdb|1AB1|A loaded\x01gb|AB800001.1| second\x01gb|AB700001.1| third", "DN"),
    "pdbtitlea": ("gb|AB700001.1| own", "OWN"),
    "pdbtitlek": ("gb|AB700001.1||pdb|1AB1|A loaded", "DN"),
    "pdbtitleg": ("gi|78|gb|AB600003.1| mine", "DN"),
    "pdbtitlem": ("gi|78|gb|AB700001.1| mine", "LESS"),
    "pdbtitlen": ("gi|77|gb|AB800001.1| sfirst\x01gi|78|gb|AB600003.1| sholder", "DN"),
}
TITLES_TAIL, TITLES_SEED = 12, 4343
TITLES_OWN, TITLES_OWN_SEED = 207, 4444
TITLES_LESS, TITLES_LESS_SEED = 40, 4545
# The -db database `pdbtitlev` (line PS, PS-FQB-O3-L; review r13 of #2266), as makeblastdb writes it: a filler, `own`
# (the query `qdn`'s letters and TITLEV_TAIL), and a sequence of two definition
# lines whose second holds `gb|AB700001.3|`. FAR and the filler are the first TITLEV_FAR and the next TITLEV_FILLER
# letters that one generator of the standard library seeded with TITLEV_FAR_SEED draws, and hit no query.
TITLEV_TAIL = "C" * 12
TITLEV_FAR, TITLEV_FILLER, TITLEV_FAR_SEED = 207, 180, 9
TITLEV_SECOND = "pdb|1AB1|A loaded\x01gb|AB700001.3| second"

# The records of `pdbblank` and `pdbblankb` (line WQA D63-presort-join): the blank-chain record `pdb|1AB1| blank`
# (not rewritten) and `dual` of DUAL; "W" in the letters column is `weak_letters` of the duplicated record.
BLANK_LINE = "pdb|1AB1| blank"
BLANK = [(BLANK_LINE, "W", []), DUAL[1]]
BLANKB = [(BLANK_LINE, 1, []), (DUAL[1][0], "W", DUAL[1][2])]

# The databases whose records are rewritten by `with_pdbs` (their rows' shapes; none for `pdbdualnorm`).
DUAL_DATABASES = ("pdbdual", "pdbndual", "pdbdualx", "pdbndualx", "pdbtagdual", "pdbntagdual", "pdbtagdualx",
                  "pdbntagdualx", "pdbdual2x", "pdbdualy", "pdbdualnorm", "pdbdualmh", "pdbblank",
                  "pdbblankb")

# The databases: name -> whether each record has the gb Seq-id before the pdb one.
DATABASES = {
    "pdbchain": True,
    "pdbonly": False,
    "pdbnorm": False,
    "pdbnself": False,
    "pdbnnorm": False,
    "pdbnnself": False,
    "pdbtwo": False,
    "pdbn": False,
    "pdbnonly": False,
    "pdbnthrow": False,
    "pdbdual": False,
    "pdbndual": False,
    "pdbdualx": False,
    "pdbndualx": False,
    "pdbtagdual": False,
    "pdbntagdual": False,
    "pdbtagdualx": False,
    "pdbntagdualx": False,
    "pdbdual2x": False,
    "pdbdualy": False,
    "pdbdualnorm": False,
    "pdbblank": False,
    "pdbblankb": False,
    "pdbdualdom": False,
    "pdbdualdoms": False,
    "pdbdualdomn": False,
    "pdbdualdomok": False,
    "pdbdualdomh": False,
    "pdbdualmh": False,
    "pdbdomkh": False,
    "pdbdualdomt": False,
    "pdbtitles": False,
    "pdbtitlea": False,
    "pdbtitlek": False,
    "pdbtitleg": False,
    "pdbtitlem": False,
    "pdbtitlen": False,
    "pdbtitlev": False,
    "pdbdualu": False,
    "pdbdualdomnu": False,
    "pdbv5ids": False,
    "pdbv5noids": False,
    "pdbcopya": False,
    "pdbcopyb": False,
    "pdbcopyc": False,
    "pdbcopyd": False,
}

# The copies with a UTF8String title: name -> (the database copied, the title).
UTF8_TITLES = {"pdbdualu": ("pdbdual", b"first"), "pdbdualdomnu": ("pdbdualdomn", b"dom notkept")}

# The version 5 databases: name -> (FASTA line, the k of `record_letters`, None for X's letters, "swap" for
# `swapped_letters`).
V5_DATABASES = {
    "pdbv5ids": [("pdb|1AB1|A v5 dual letters", 1), ("gb|AB600003.1| after", 2)],
    "pdbv5noids": [("plain1 other", None)],
    "pdbcopya": [("gb|AB600003.1| copy", "swap"), ("gb|AB609998.1| between", "swap")],
    "pdbcopyb": [("gb|AB600003.1| copy", "swap")],
    "pdbcopyc": [("gb|AB600003| bare", "swap")],
    "pdbcopyd": [("gb|AB600003.3| third", "swap")],
}

# `pdbdualdom` and `pdbdualdoms` (line PS, PS-FQB-O3): DELTABLAST domain databases of DUALDOM, one profile per
# sequence (makeprofiledb); `pdbdualdoms`'s dual record holds the first DUALDOM_SHORT letters of `pdbdual`'s.
# (title, the k of `record_letters` or None for ALT's letters, the PSSM query's Seq-ids as ASN.1 text). The dual
# record's pdb Seq-ids are then rewritten as DUAL's (`patch`).
DUALDOM = [
    ("dom first", 0, 'genbank { accession "AB600001", version 1 }'),
    ("dom dual", 1, 'pdb { mol "1AB1", chain 65, chain-id "A" }, pdb { mol "1AB1", chain 66, chain-id "B" }'),
    ("dom after", 2, 'genbank { accession "AB600003", version 1 }'),
    ("dom alt", None, 'genbank { accession "AB600004", version 1 }'),
]
DUALDOM_SHORT = 200
# `pdbdualdomn`'s dual record (title, the letters' length and seed, its Seq-id before `patch`), and the pdb Seq-ids of its
# records (`patch`).
DUALDOMN_LETTERS = 200
DUALDOMN_SEED = 4242
DUALDOMN_DUAL = ("dom notkept", 'pdb { mol "1AB1", chain 65, chain-id "A" }')
DUALDOMN = [DUAL[0], ("x", 1, [("1AB1", 321)]), DUAL[2], DUAL[3]]
# `pdbdualdomok`'s one record: the letters' length and seed, its title and Seq-id, which `patch` leaves.
DUALDOMOK_LETTERS = 240
DUALDOMOK_SEED = 778
DUALDOMOK_RECORD = ("dom ok", 'pdb { mol "1AB1", chain 65, chain-id "A" }')
DUALDOMOK = [("x", None, [])]
# `pdbdualdomh`'s third record (title, its Seq-ids before `patch`), the seed of its letters and the title of its second
# definition line.
DUALDOMH_HOLDER = ("dom holder", 'genbank { accession "AB600003", version 1 }, '
                                 'pdb { mol "1AC1", chain 65, chain-id "A" }')
DUALDOMH_SEED = 777
DUALDOMH_SECOND = "dom second"
# `pdbdualdomt`'s one record: DUALDOMOK_RECORD with a second pdb Seq-id, which `patch` moves into a line of its own.
DUALDOMT_RECORD = ("dom ok", 'pdb { mol "1AB1", chain 65, chain-id "A" }, pdb { mol "1AC1", chain 65, chain-id "A" }')
# `pdbdomkh`'s dual record: `pdbdualdomn`'s letters with this title and DUALDOM's Seq-ids.
DOMKH_TITLE = "dom kept throws"
# The letters of `pdbdualdomh`'s third record in `q_dnhdual.faa` and `q_hdual.faa`.
HOLDER_PART = 120
DUALDOM_DATABASES = ("pdbdualdom", "pdbdualdoms", "pdbdualdomn", "pdbdualdomok", "pdbdualdomh", "pdbdomkh",
                    "pdbdualdomt")
# The databases whose third record holds `pdb|1AB1|A` in a second definition line (`with_second_line`): its title.
# (`pdbdualdomt`'s one record holds `pdb|1AC1|A` in such a line, DUALDOMH_SECOND too.)
SECOND_LINES = {"pdbdualdomh": DUALDOMH_SECOND, "pdbdomkh": DUALDOMH_SECOND, "pdbdualmh": DUALMH_SECOND}
# NCBISTDAA's letters by code, the rows of a PSSM column.
NCBISTDAA = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"


def profile_text(text, ids, letters_k):
    """psiblast's PSSM `text` (ASN.1 text, `-out_pssm`) of the letters `letters_k` with the query Seq-ids `ids`,
    without its scores (makeprofiledb computes them from the frequency ratios, as for `../../db_search/rps`'s) and
    with the delta columns that makeprofiledb -dbtype delta reads: each column's weighted frequency 1 at its letter
    and 10 independent observations."""
    text, count = re.subn(r'id \{\s*local str "[^"]*"\s*\}', "id {\n        " + ids + "\n      }", text, count=1)
    assert count == 1
    start = text.index(",\n    finalData {")
    text = text[:start] + text[text.index("\n    }", start) + len("\n    }"):]
    cells = ["{ 1, 10, 0 }" if NCBISTDAA[row] == letter else "{ 0, 10, 0 }"
             for letter in letters_k for row in range(len(NCBISTDAA))]
    weighted = "      weightedResFreqsPerPos {\n" + ",\n".join("        " + cell for cell in cells) + "\n      },\n"
    at = text.index("      freqRatios {")
    text = text[:at] + weighted + text[at:]
    end = text.index("\n      }", at + len(weighted)) + len("\n      }")
    observations = ",\n      numIndeptObsr {\n" + ",\n".join("        { 10, 10, 0 }" for _ in letters_k) + "\n      }"
    return text[:end] + observations + text[end:]


def make_dualdom(ncbi_bin, work, env, db, records):
    """The domain database `db` (DUALDOM_DATABASES) of `records` (DUALDOM's (title, letters, ids))."""
    plain = os.path.join(work, f"{db}_plain")
    with open(f"{plain}.faa", "w") as f:
        f.write("".join(f">{title}\n{letters_k}\n" for title, letters_k, _ in records))
    subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", f"{plain}.faa", "-dbtype", "prot", "-out", plain],
                   check=True, env=env, stdout=subprocess.DEVNULL)
    profiles = []
    for k, (title, letters_k, ids) in enumerate(records):
        query, pssm = os.path.join(work, f"{db}_{k}.faa"), os.path.join(work, f"{db}_{k}.smp")
        with open(query, "w") as f:
            f.write(f">{title}\n{letters_k}\n")
        subprocess.run([os.path.join(ncbi_bin, "psiblast"), "-query", query, "-db", plain, "-num_iterations", "1",
                        "-out_pssm", pssm, "-save_pssm_after_last_round", "-num_threads", "1"],
                       check=True, env=env, stdout=subprocess.DEVNULL)
        with open(pssm) as f:
            text = profile_text(f.read(), ids, letters_k)
        with open(pssm, "w") as f:
            f.write(text)
        profiles.append(os.path.abspath(pssm))
    listing = os.path.join(work, f"{db}.lst")
    with open(listing, "w") as f:
        f.write("\n".join(profiles) + "\n")
    base = os.path.join(HERE, db)
    subprocess.run([os.path.join(ncbi_bin, "makeprofiledb"), "-in", listing, "-out", base, "-title", db, "-dbtype",
                    "delta", "-blastdb_version", "4"], check=True, env=env, stdout=subprocess.DEVNULL)
    patch(base, db)


# The seed of the letters of `pdbnthrow`'s first record (`random.Random`, A C G T, three per query letter).
NOHIT_SEED = 20261128

# One codon per letter: the back-translation of `pdbn` and `q_pdb1ab1.fna`.
BACK = {"A": "GCT", "R": "CGT", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAG", "E": "GAA", "G": "GGC", "H": "CAC",
        "I": "ATC", "L": "CTG", "K": "AAA", "M": "ATG", "F": "TTC", "P": "CCG", "S": "TCT", "T": "ACC", "W": "TGG",
        "Y": "TAC", "V": "GTG"}

CODON = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
}


def back(protein):
    return "".join(BACK[c] for c in protein)


def revcomp(dna):
    return dna[::-1].translate(str.maketrans("ACGT", "TGCA"))


def translate_no_stop(dna):
    return "".join(CODON[dna[k:k + 3]] for k in range(0, len(dna) - 2, 3)).replace("*", "")


def ctx(tag, content):
    """A context-specific constructed value `[tag]` of indefinite length, as makeblastdb writes them."""
    return bytes([0xA0 + tag, 0x80]) + content + b"\x00\x00"


def visible(text):
    return b"\x1a" + bytes([len(text)]) + text.encode("latin-1")


def integer(value):
    content = ber_integer(value)
    return b"\x02" + bytes([len(content)]) + content


DATE_STD = ["year", "month", "day", "season", "hour", "minute", "second"]


def with_pdb(record, mol, chain, rel, chain_id):
    """`record` (a `Blast-def-line-set` of one line whose only Seq-id is `pdb`) with the pdb Seq-id
    `{ mol, chain, rel (Date std), chain-id }` (a None member left out)."""
    assert record[:4] == b"\x30\x80\x30\x80", record[:4].hex()
    at = 4
    while record[at] != 0xA1:
        at = tlv_end(record, at)
    assert record[at:at + 4] == b"\xa1\x80\x30\x80", record[at:at + 4].hex()
    at += 4
    assert record[at:at + 4] == b"\xae\x80\x30\x80", record[at:at + 4].hex()
    seq = at + 2
    end = tlv_end(record, seq)
    new = ctx(0, visible(mol))
    if chain is not None:
        new += ctx(1, integer(chain))
    if rel is not None:
        members = b"".join(ctx(tag, visible(rel[name]) if name == "season" else integer(rel[name]))
                           for tag, name in enumerate(DATE_STD) if name in rel)
        new += ctx(2, ctx(1, b"\x30\x80" + members + b"\x00\x00"))
    if chain_id is not None:
        new += ctx(3, visible(chain_id))
    return record[:seq + 2] + new + record[end - 2:]


def with_first_pdb(record, mol, chain):
    """`record` (a `Blast-def-line-set`) with its first pdb Seq-id `{ mol, chain }` (no chain-id)."""
    at = record.index(b"\xae\x80\x30\x80")
    end = tlv_end(record, at)
    new = ctx(0, visible(mol)) + ctx(1, integer(chain))
    return record[:at] + b"\xae\x80\x30\x80" + new + b"\x00\x00\x00\x00" + record[end:]


def with_pdbs(record, shapes):
    """`record` (a `Blast-def-line-set`) with its pdb Seq-ids, in their order, `{ mol, chain }` of `shapes`
    (no chain-id)."""
    at = 0
    for mol, chain in shapes:
        at = record.index(b"\xae\x80\x30\x80", at)
        end = tlv_end(record, at)
        new = b"\xae\x80\x30\x80" + ctx(0, visible(mol)) + ctx(1, integer(chain)) + b"\x00\x00\x00\x00"
        record = record[:at] + new + record[end:]
        at += len(new)
    return record


def with_second_line(record, title, mol):
    """`record` (a `Blast-def-line-set` of one line of two Seq-ids, a genbank or pdb one, then a pdb one) with its last
    Seq-id, of the molecule `mol`, in a second definition line of the title `title`."""
    pdb = record.rindex(b"\xae\x80\x30\x80")
    gb = min(at for at in (record.find(b"\xa4\x80\x30\x80"), record.find(b"\xae\x80\x30\x80")) if at >= 0)
    end = tlv_end(record, pdb)
    assert tlv_end(record, gb) == pdb and record[:4] == b"\x30\x80\x30\x80", record.hex()
    old = record.index(b"\xa0\x80")
    own = record[pdb:end]
    at = own.index(b"\xa0\x80")
    own = own[:at] + ctx(0, visible(mol)) + own[tlv_end(own, at):]
    second = record[2:old] + ctx(0, visible(title)) + record[tlv_end(record, old):gb] + own + record[end:-2]
    return record[:pdb] + record[end:-2] + second + record[-2:]


def alt_letters(n=220, seed=12345):
    """Letters unrelated to `pdup.faa` (a linear congruential walk over the 20 amino acids from `seed`), which hit
    no other record of `pdbdual`."""
    x, out = seed, []
    for _ in range(n):
        x = (1103515245 * x + 12345) % (1 << 31)
        out.append("ACDEFGHIKLMNPQRSTVWY"[(x >> 16) % 20])
    return "".join(out)


def patch(base, db, nucl=False):
    """Rewrites the stored deflines of the version 4 database `base` (one record each of CHAINS, or
    of NORMALIZED for NORM_DATABASES, of TWO_LINES for `pdbtwo`, of CHAINS[:1] for `pdbnonly`, the second
    record of two for `pdbnthrow`, of DUAL for `pdbdual` and `pdbndual`, of DUALX for `pdbdualx` and
    `pdbndualx`, of TAGDUAL for `pdbtagdual` and `pdbntagdual`, of TAGDUALX for `pdbtagdualx` and
    `pdbntagdualx`, of DUAL2X for `pdbdual2x`, of DUALY for `pdbdualy`, of DUAL for `pdbdualdom` and `pdbdualdoms`, of DUALDOMN for
    `pdbdualdomn` and `pdbdualdomh`, of DUALDOMOK for `pdbdualdomok` and `pdbdualdomt`, of DUALNORM for `pdbdualnorm`, of DUALMH for
    `pdbdualmh`, of DUAL for `pdbdomkh`, of BLANK
    for `pdbblank`, of BLANKB for `pdbblankb`) and the header offsets of its index file."""
    rows = {"pdbnorm": NORMALIZED, "pdbnself": NORMALIZED, "pdbnnorm": NORMALIZED, "pdbnnself": NORMALIZED,
            "pdbtwo": TWO_LINES, "pdbnonly": CHAINS[:1],
            "pdbnthrow": [None, None], "pdbdual": DUAL, "pdbndual": DUAL, "pdbdualx": DUALX,
            "pdbndualx": DUALX, "pdbtagdual": TAGDUAL, "pdbntagdual": TAGDUAL,
            "pdbtagdualx": TAGDUALX, "pdbntagdualx": TAGDUALX, "pdbdual2x": DUAL2X,
            "pdbdualy": DUALY, "pdbdualnorm": DUALNORM, "pdbdualdom": DUAL, "pdbdualdoms": DUAL,
            "pdbdualdomn": DUALDOMN, "pdbdualdomok": DUALDOMOK, "pdbdualdomt": DUALDOMOK, "pdbdualdomh": DUALDOMN,
            "pdbdualmh": DUALMH, "pdbdomkh": DUAL, "pdbblank": BLANK, "pdbblankb": BLANKB}.get(db, CHAINS)
    idx_ext, hdr_ext = ("nin", "nhr") if nucl else ("pin", "phr")
    index = bytearray(open(f"{base}.{idx_ext}", "rb").read())
    version, = struct.unpack(">I", index[0:4])
    assert version == 4, version
    at = 8
    for _ in range(2):  # title, date
        at += 4 + struct.unpack(">I", index[at:at + 4])[0]
    count, = struct.unpack(">I", index[at:at + 4])
    assert count == len(rows), count
    at += 4 + 8 + 4  # count, total length, longest sequence
    offsets = list(struct.unpack(f">{count + 1}I", index[at:at + 4 * (count + 1)]))
    headers = open(f"{base}.{hdr_ext}", "rb").read()
    records = [headers[offsets[k]:offsets[k + 1]] for k in range(count)]
    if db in NORM_DATABASES:
        records = [with_pdb(record, mol, chain, rel, chain_id)
                   for record, (mol, _, chain, rel, chain_id) in zip(records, rows)]
    elif db == "pdbtwo":
        records = [with_first_pdb(record, mol, 321) for record, (mol, _) in zip(records, rows)]
    elif db == "pdbnthrow":
        records = [records[0], with_first_pdb(records[1], "1AB1", 321)]
    elif db in DUAL_DATABASES + DUALDOM_DATABASES:
        records = [with_pdbs(record, shapes) for record, (_, _, shapes) in zip(records, rows)]
        if db in SECOND_LINES:
            records[2] = with_second_line(records[2], SECOND_LINES[db], "1AB1")
        if db == "pdbdualdomt":
            records[0] = with_second_line(records[0], DUALDOMH_SECOND, "1AC1")
    else:
        records = [with_chain(record, chain) for record, (_, _, chain) in zip(records, rows)]
    offsets = [0]
    for record in records:
        offsets.append(offsets[-1] + len(record))
    index[at:at + 4 * (count + 1)] = struct.pack(f">{count + 1}I", *offsets)
    open(f"{base}.{hdr_ext}", "wb").write(b"".join(records))
    open(f"{base}.{idx_ext}", "wb").write(bytes(index))


def copy_with_utf8_title(db):
    """The database `db` of UTF8_TITLES: its source's files, the title's VisibleString tag (0x1A) made UTF8String's
    (0x0C)."""
    source, title = UTF8_TITLES[db]
    for name in sorted(os.listdir(HERE)):
        stem, ext = os.path.splitext(name)
        if stem != source or ext == ".pjs":
            continue
        with open(os.path.join(HERE, name), "rb") as f:
            data = f.read()
        if ext == ".phr":
            tail = bytes([len(title)]) + title
            assert data.count(b"\x1a" + tail) == 1
            data = data.replace(b"\x1a" + tail, b"\x0c" + tail)
        with open(os.path.join(HERE, db + ext), "wb") as f:
            f.write(data)


def patch_keys(base, db, nucl=False):
    """Rewrites the chain letter that ends the keys of the sequence index `base.psd`/`base.nsd`
    (`1ab1 a`, `1ab1|a`, `pdb|1ab1|a`; text lines `key\\x02oid\\n`) to the low byte of the stored
    chain, for the records without a chain-id (those of NORM_DATABASES with one keep the keys of their chain-id,
    the FASTA letter)."""
    sd_ext = "nsd" if nucl else "psd"
    lines = open(f"{base}.{sd_ext}", "rb").read().split(b"\n")
    assert lines[-1] == b"", lines[-1]
    out = []
    for line in lines[:-1]:
        key, oid = line.rsplit(b"\x02", 1)
        if db in NORM_DATABASES:
            _, letter, chain, _, chain_id = NORMALIZED[int(oid)]
            if chain_id is not None:
                out.append(line)
                continue
            letter = letter.lower().encode()
        else:
            letter = CHAINS[int(oid)][1].lower().encode()
            chain = CHAINS[int(oid)][2]
        low = bytes([32 if chain is None else chain & 0xFF]).lower()  # keys are lower case
        if key[-2:] in (b" " + letter, b"|" + letter):
            key = key[:-1] + low
        out.append(key + b"\x02" + oid)
    open(f"{base}.{sd_ext}", "wb").write(b"\n".join(out) + b"\n")


def patch_holder_keys(base):
    """Rewrites the keys of the third record (of SECOND_LINES) of 1AC1 to 1AB1 in the sequence index `base.psd`, and sorts its
    lines again (its first key, `.psi`'s, stays)."""
    lines = open(f"{base}.psd", "rb").read().split(b"\n")
    assert lines[-1] == b"", lines[-1]
    keys = sorted(line.replace(b"1ac1", b"1ab1") for line in lines[:-1])
    assert keys[0] == lines[0], keys[0]
    open(f"{base}.psd", "wb").write(b"\n".join(keys) + b"\n")


# `q_tagdual.faa`'s queries after `qd` (qa hits the record with the text tag, qb the accessions).
TAG_QUERIES = os.path.join("tests", "db_search", "ids", "nordtag_q.faa")


def fasta_records(path):
    """The (FASTA line, letters) of each record of the FASTA file `path`."""
    records = []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            records.append((line[1:], ""))
        else:
            records[-1] = (records[-1][0], records[-1][1] + line.strip())
    return records


def record_letters(seq, k):
    """The letters of the database records' k-th record: `seq` with one letter changed."""
    changed = list(seq)
    at = 10 * (k + 1)
    changed[at] = "Y" if changed[at] == "W" else "W"
    return "".join(changed)


def swapped_letters(seq):
    """`q_norm0.faa`'s letters in two parts, the second before the first with 40 unrelated letters between: two
    alignments that no gap joins, so two Seq-aligns of one subject."""
    query = record_letters(seq, 0)
    return query[110:] + alt_letters(40, 4343) + query[:105]


def weak_letters(seq):
    """`seq` with the letters of `record_letters` for k = 2 to 9 changed, one after another: letters that score below
    those of `record_letters(seq, 1)` against the duplicated record's."""
    for k in range(2, 10):
        seq = record_letters(seq, k)
    return seq


def main(ncbi_bin, names):
    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": os.path.abspath(work), "BLAST_USAGE_REPORT": "false"}
    seq = letters(PDUP)
    with open(os.path.join(HERE, "q_norm0.faa"), "w") as f:
        f.write(">qn0 the letters of pdbnorm's first record\n" + record_letters(seq, 0) + "\n")
    with open(os.path.join(HERE, "q_pdb1ab6.faa"), "w") as f:
        f.write(">pdb|1ab6|A the letters of pdbnorm's first record\n" + record_letters(seq, 0) + "\n")
    self_letters = fasta_records(SELFSEG3)[0][1]
    with open(os.path.join(HERE, "q_pdb1ab6s.faa"), "w") as f:
        f.write(">pdb|1ab6|A the letters of pdbnself's first record\n" + self_letters + "\n")
    with open(os.path.join(HERE, "q_pdb1ab6.fna"), "w") as f:
        f.write(">pdb|1ab6|A the letters of pdbnnorm's first record\n" + back(record_letters(seq, 0)) + "\n")
    bself_letters = fasta_records(BSELF81)[0][1]
    with open(os.path.join(HERE, "q_pdb1ab6s.fna"), "w") as f:
        f.write(">pdb|1ab6|A the letters before pdbnnself's first record\n" + fasta_records(BSELF81_Q)[0][1] + "\n")
    with open(os.path.join(HERE, "q_pdb1ab1.faa"), "w") as f:
        f.write(">pdb|1AB1|A query title\n" + seq + "\n")
    with open(os.path.join(HERE, "q_gbpdb1ab1.faa"), "w") as f:
        f.write(">gb|AB999999.1|ABNAME|pdb|1AB1|A query title\n" + seq + "\n")
    with open(os.path.join(HERE, "q_gbpdb1ab1_n0.faa"), "w") as f:
        f.write(">gb|AB999999.1|ABNAME|pdb|1AB1|A query title\n" + seq + "\n")
        f.write(">qn0 the letters of pdbnorm's first record\n" + record_letters(seq, 0) + "\n")
    pdb_query = ">pdb|1AB1|A query title\n" + seq + "\n"
    qdn = ">qdn the letters of pdbdualdomn's dual record\n" + alt_letters(DUALDOMN_LETTERS, DUALDOMN_SEED) + "\n"
    for name, other in (("n0", ">qn0 the letters of pdbnorm's first record\n" + record_letters(seq, 0) + "\n"),
                        ("z", ">qz a query of no hit\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n"),
                        ("dn", qdn)):
        for query_file, records in ((f"q_pdb1ab1_{name}.faa", pdb_query + other),
                                    (f"q_{name}_pdb1ab1.faa", other + pdb_query)):
            with open(os.path.join(HERE, query_file), "w") as f:
                f.write(records)
    with open(os.path.join(HERE, "q_dn.faa"), "w") as f:
        f.write(qdn)
    titles_own = alt_letters(TITLES_OWN, TITLES_OWN_SEED)
    with open(os.path.join(HERE, "q_dn_own.faa"), "w") as f:
        f.write(qdn + ">gb|AB700001.1| the letters of pdbtitlea's record\n" + titles_own + "\n")
    with open(os.path.join(HERE, "q_domh_dn.faa"), "w") as f:
        f.write(">qh1 the letters of pdbdualdomh's holder record\n" + alt_letters(seed=DUALDOMH_SEED) + "\n" + qdn)
    held = alt_letters(seed=DUALDOMH_SEED)[:HOLDER_PART] + record_letters(seq, 1)
    with open(os.path.join(HERE, "q_dnhdual.faa"), "w") as f:
        f.write(">qc the letters of dom notkept, 120 of the holder's, the dual record's\n"
                + alt_letters(DUALDOMN_LETTERS, DUALDOMN_SEED) + held + "\n")
    with open(os.path.join(HERE, "q_hdual.faa"), "w") as f:
        f.write(">qh 120 of the holder's letters, then the dual record's\n" + held + "\n")
    with open(os.path.join(HERE, "q_n_own.faa"), "w") as f:
        f.write(">qn the normal record's letters\n" + record_letters(seq, 1) + "\n"
                + f">{DUALNORM[1][0]}\n" + record_letters(seq, 1) + "\n")
    with open(os.path.join(HERE, "q_pdb1ab1_gbn0.faa"), "w") as f:
        f.write(pdb_query + ">gb|AB600001.1| the letters of pdbnorm's first record, named by a -db Hit of the first"
                " query\n" + record_letters(seq, 0) + "\n")
    with open(os.path.join(HERE, "q_pdb1ab1.fna"), "w") as f:
        f.write(">pdb|1AB1|A query title\n" + back(seq) + "\n")
    with open(os.path.join(HERE, "q_pdbn_minus.faa"), "w") as f:
        f.write(">qminus minus frame of pdbnonly\n" + translate_no_stop(revcomp(back(record_letters(seq, 0)))) + "\n")
    with open(os.path.join(HERE, "q_pdbonly_two.faa"), "w") as f:
        f.write(">qd4 the letters of pdbonly's 1AB4 record\n" + record_letters(seq, 3) + "\n"
                + ">pdq the duplicated record's letters\n" + seq + "\n")
    with open(os.path.join(HERE, "q_pdb1ab1_tail.fna"), "w") as f:
        f.write(">pdb|1AB1|A short tail query\n" + back(seq)[360:660] + "\n")
    with open(os.path.join(HERE, "q_pdb1ab1_straddle.fna"), "w") as f:
        f.write(">pdb|1AB1|A straddle query\n" + back(seq)[150:451] + "\n")
    alt = alt_letters()
    with open(os.path.join(HERE, "q_dual2.faa"), "w") as f:
        f.write(">qalt the letters of pdbdual's alt record\n" + alt + "\n>qdual the duplicated record's letters\n"
                + seq + "\n")
    with open(os.path.join(HERE, "q_dual.fna"), "w") as f:
        f.write(">qndual the duplicated record's letters back-translated\n" + back(seq) + "\n")
    with open(os.path.join(HERE, "q_dualfirst.fna"), "w") as f:
        f.write(">gb|AB600001.1| q1\n" + back(seq) + "\n")
    with open(os.path.join(HERE, "q_dual2.fna"), "w") as f:
        f.write(">qnalt pdbndual's alt record\n" + back(alt) + "\n>qndual the duplicated record's letters "
                "back-translated\n" + back(seq) + "\n")
    alt_x = alt_letters(ALT_X)
    with open(os.path.join(HERE, "q_dualx.faa"), "w") as f:
        f.write(">qx the letters of pdbdualx's X record\n" + alt_x + "\n")
    with open(os.path.join(HERE, "q_dualx.fna"), "w") as f:
        f.write(">qnx the letters of pdbdualx's X record back-translated\n" + back(alt_x) + "\n")
    alt_x2 = alt_letters(ALT_X2, ALT_X2_SEED)
    for name, line, letters_q in (
            ("q_dualxb.faa", "gb|AB999999.1|ABNAME|pdb|1AB1|A query title", alt_x),
            ("q_dualxd.faa", "gb|AB999997.1|ABNAMG|pdb|1AB1|A query three", record_letters(seq, 1) + alt_x),
            ("q_dual2x.faa", "gb|AB999999.1|ABNAME|pdb|1AB1|A|pdb|1AB2|A query title", alt_x + alt_x2),
            ("q_pdb1ab1_x.faa", "pdb|1AB1|A query of X's letters", alt_x)):
        with open(os.path.join(HERE, name), "w") as f:
            f.write(f">{line}\n{letters_q}\n")
    tags = fasta_records(TAGC)
    queries = [("qd the duplicated record's letters", seq)] + fasta_records(TAG_QUERIES)
    for name, translate in (("q_tagdual.faa", str), ("q_tagdual.fna", back)):
        with open(os.path.join(HERE, name), "w") as f:
            f.write("".join(f">{line}\n{translate(letters_q)}\n" for line, letters_q in queries))
    with open(os.path.join(HERE, "q_tagdualdt.faa"), "w") as f:
        f.write(">qdt the dual record letters then the text tag letters\n" + seq + queries[1][1] + "\n")
    stop_queries = [("qad tag letters then the dual record's", queries[1][1] + record_letters(seq, DUAL[1][1])),
                    ("qx X letters", alt_x)]
    for name, translate in (("q_tagdualx.faa", str), ("q_tagdualx.fna", back)):
        with open(os.path.join(HERE, name), "w") as f:
            f.write("".join(f">{line}\n{translate(letters_q)}\n" for line, letters_q in stop_queries))
    for db in names:
        fasta = os.path.join(work, f"{db}.faa")
        if db in UTF8_TITLES:
            copy_with_utf8_title(db)
            continue
        if db in TITLES:
            line, kind = TITLES[db]
            hit = alt_letters(DUALDOMN_LETTERS, DUALDOMN_SEED)
            near = hit + alt_letters(TITLES_TAIL, TITLES_SEED)
            less = hit[:-TITLES_LESS] + alt_letters(TITLES_LESS, TITLES_LESS_SEED)
            with open(fasta, "w") as f:
                f.write(f">{line}\n" + {"DN": near, "OWN": titles_own, "LESS": less}[kind] + "\n")
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "prot", "-parse_seqids",
                            "-blastdb_version", "4", "-title", db, "-out", os.path.join(HERE, db)],
                           check=True, env=env, stdout=subprocess.DEVNULL)
            continue
        if db == "pdbtitlev":
            rng = random.Random(TITLEV_FAR_SEED)
            far, filler = ("".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(n))
                           for n in (TITLEV_FAR, TITLEV_FILLER))
            own = alt_letters(DUALDOMN_LETTERS, DUALDOMN_SEED) + TITLEV_TAIL
            with open(fasta, "w") as f:
                f.write(f">gb|AB610001.1| filler\n{filler}\n>gb|AB700001| own\n{own}\n>{TITLEV_SECOND}\n{far}\n")
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "prot", "-parse_seqids",
                            "-blastdb_version", "4", "-title", db, "-out", os.path.join(HERE, db)],
                           check=True, env=env, stdout=subprocess.DEVNULL)
            continue
        if db in V5_DATABASES:
            with open(fasta, "w") as f:
                for line, k in V5_DATABASES[db]:
                    f.write(f">{line}\n" + (alt_x if k is None else swapped_letters(seq) if k == "swap"
                                            else record_letters(seq, k)) + "\n")
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "prot", "-title", db, "-out",
                            os.path.join(HERE, db)] + (["-parse_seqids"] if db != "pdbv5noids" else []),
                           check=True, env=env, stdout=subprocess.DEVNULL)
            continue
        if db in DUALDOM_DATABASES:
            records = [(title, alt if k is None else record_letters(seq, k), ids) for title, k, ids in DUALDOM]
            if db == "pdbdualdoms":
                title, letters_k, ids = records[1]
                records[1] = (title, letters_k[:DUALDOM_SHORT], ids)
            if db in ("pdbdualdomn", "pdbdualdomh"):
                title, ids = DUALDOMN_DUAL
                records[1] = (title, alt_letters(DUALDOMN_LETTERS, DUALDOMN_SEED), ids)
            if db == "pdbdomkh":
                records[1] = (DOMKH_TITLE, alt_letters(DUALDOMN_LETTERS, DUALDOMN_SEED), records[1][2])
            if db in ("pdbdualdomok", "pdbdualdomt"):
                title, ids = DUALDOMOK_RECORD if db == "pdbdualdomok" else DUALDOMT_RECORD
                records = [(title, alt_letters(DUALDOMOK_LETTERS, DUALDOMOK_SEED), ids)]
            if db in SECOND_LINES:
                title, ids = DUALDOMH_HOLDER
                records[2] = (title, alt_letters(seed=DUALDOMH_SEED), ids)
            make_dualdom(ncbi_bin, work, env, db, records)
            if db in SECOND_LINES:
                patch_holder_keys(os.path.join(HERE, db))
            continue
        if db in DUAL_DATABASES:
            nucl = db in ("pdbndual", "pdbndualx", "pdbntagdual", "pdbntagdualx")
            rows, other = {"pdbdualx": (DUALX, alt_x), "pdbndualx": (DUALX, alt_x), "pdbdual2x": (DUAL2X, alt_x),
                           "pdbdualy": (DUALY, alt_x), "pdbdualnorm": (DUALNORM, alt),
                           "pdbdualmh": (DUALMH, alt), "pdbblank": (BLANK, alt),
                           "pdbblankb": (BLANKB, alt)}.get(db, (DUAL, alt))
            others = {None: other, "X2": alt_x2, "MH": alt_letters(seed=DUALDOMH_SEED), "W": weak_letters(seq)}
            records = [(line, record_letters(seq, k) if isinstance(k, int) else others[k])
                       for line, k, _ in rows]
            if db in ("pdbtagdual", "pdbntagdual"):
                records = tags + [(line, record_letters(seq, k)) for line, k, _ in TAGDUAL[3:]]
            if db in ("pdbtagdualx", "pdbntagdualx"):
                records = tags + [(line, alt_x if k is None else record_letters(seq, k))
                                  for line, k, _ in TAGDUALX[3:]]
            with open(fasta, "w") as f:
                for line, letters_k in records:
                    f.write(f">{line}\n" + (back(letters_k) if nucl else letters_k) + "\n")
            base = os.path.join(HERE, db)
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype",
                            "nucl" if nucl else "prot", "-parse_seqids", "-blastdb_version", "4", "-title", db,
                            "-out", base], check=True, env=env, stdout=subprocess.DEVNULL)
            patch(base, db, nucl=nucl)
            if db in SECOND_LINES:
                patch_holder_keys(base)
            continue
        if db in NUCL_NORM_DATABASES:
            with open(fasta, "w") as f:
                for k, (mol, letter, *_) in enumerate(NORMALIZED):
                    letters_k = bself_letters if db == "pdbnnself" and k == 0 else back(record_letters(seq, k))
                    f.write(f">pdb|{mol.upper()}|{letter}\n" + letters_k + "\n")
            base = os.path.join(HERE, db)
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "nucl", "-parse_seqids",
                            "-blastdb_version", "4", "-title", db, "-out", base],
                           check=True, env=env, stdout=subprocess.DEVNULL)
            patch(base, db, nucl=True)
            patch_keys(base, db, nucl=True)
            continue
        if db == "pdbn":
            with open(fasta, "w") as f:
                for k, (name, _, _) in enumerate(CHAINS[:2]):
                    f.write(f">pdb|{name}|A\n" + back(record_letters(seq, k)) + "\n")
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "nucl", "-parse_seqids",
                            "-blastdb_version", "4", "-title", db, "-out", os.path.join(HERE, db)],
                           check=True, env=env, stdout=subprocess.DEVNULL)
            continue
        if db == "pdbnthrow":
            rng = random.Random(NOHIT_SEED)
            with open(fasta, "w") as f:
                f.write(">lcl|nohit0 no hit\n" + "".join(rng.choice("ACGT") for _ in range(3 * len(seq))) + "\n")
                f.write(">pdb|1AB1|B|pdb|1AB1|A t1\n" + back(record_letters(seq, 0)) + "\n")
            base = os.path.join(HERE, db)
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "nucl", "-parse_seqids",
                            "-blastdb_version", "4", "-title", db, "-out", base],
                           check=True, env=env, stdout=subprocess.DEVNULL)
            patch(base, db, nucl=True)
            continue
        if db == "pdbnonly":
            name, letter, _ = CHAINS[0]
            with open(fasta, "w") as f:
                f.write(f">pdb|{name}|{letter}\n" + back(record_letters(seq, 0)) + "\n")
            base = os.path.join(HERE, db)
            subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "nucl", "-parse_seqids",
                            "-blastdb_version", "4", "-title", db, "-out", base],
                           check=True, env=env, stdout=subprocess.DEVNULL)
            patch(base, db, nucl=True)
            patch_keys(base, db, nucl=True)
            continue
        if db == "pdbtwo":
            lines = [f"pdb|{mol}|B{'' if title is None else ' ' + title}\x01pdb|{mol}|A t1"
                     for mol, title in TWO_LINES]
        else:
            ids = [(mol.upper(), letter) for mol, letter, *_ in NORMALIZED] if db in NORM_DATABASES else \
                [(name, letter) for name, letter, _ in CHAINS]
            lines = [(f"gb|AB60000{k + 1}.1|" if DATABASES[db] else "") + f"pdb|{name}|{letter}"
                     for k, (name, letter) in enumerate(ids)]
        with open(fasta, "w") as f:
            for k, line in enumerate(lines):
                f.write(f">{line}\n" + (self_letters if db == "pdbnself" and k == 0 else record_letters(seq, k)) + "\n")
        base = os.path.join(HERE, db)
        taxids = []
        if db in NORM_DATABASES + ("pdbtwo",):
            taxid_map = os.path.join(work, f"{db}.taxids")
            with open(taxid_map, "w") as f:
                if db in NORM_DATABASES:
                    for (name, letter), taxid in zip(ids, TAXIDS):
                        f.write(f"pdb|{name}|{letter} {taxid}\n")
                else:
                    for mol, _ in TWO_LINES:
                        f.write(f"pdb|{mol}|B 100001\npdb|{mol}|A 100002\n")
            taxids = ["-taxid_map", taxid_map]
        subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", fasta, "-dbtype", "prot", "-parse_seqids",
                        "-blastdb_version", "4", "-title", db, "-out", base] + taxids,
                       check=True, env=env, stdout=subprocess.DEVNULL)
        patch(base, db)
        if db != "pdbtwo":
            patch_keys(base, db)
    for name in os.listdir(work):
        os.remove(os.path.join(work, name))
    os.rmdir(work)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:] or list(DATABASES))
