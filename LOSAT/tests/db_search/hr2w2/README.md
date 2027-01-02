# psiblast, tblastx, blastn: a display lookup's answer that a later load or lookup reads in the query's scope (line DBID hr2w2)

Rows `db.hr2.ps.w2d.*` of `../../db_search_manifest/psiblast.hr2.tsv` run `psiblast -num_iterations 2` with
`PRE_FETCH_SEQS_LIMIT=1` and the query `q1.fa` on `-db "tests/db_search/hr2w2/vb tests/db_search/hr2w2/va"`.

- `vb`: S1, `gi|9101|ref|NP_900001.1|`, the query's own letters (its Seq-align id is its GI, its display id the
  accession).
- `va`: S2, `ref|NP_900001.1|`, other letters (its Seq-align id is S1's display id).

The volumes are taken in the order of their names: S2 is database sequence 0, S1 database sequence 1.

Each round describes S1 first: the description table's second lookup of S1's title by `ref|NP_900001.1|` puts
S1's Bioseq in the query's scope for that id, and S2's load by it then gets S1's Bioseq. NCBI 2.17.0 writes S1's
record for both hits in both rounds; LOSAT refused the second round of outfmt 0 before line DBID hr2w2 (its
record of the batch's scope held S2's own blob for the id).

Rows `db.hr2.ps.w2f.*` run the same search on `-db "tests/db_search/hr2w2/vb tests/db_search/hr2w2/vz"`
(`.0.l0` with `PRE_FETCH_SEQS_LIMIT=0`):

- `vz`: Z, `gi|9102|gb|ZZZ00001.1|ref|NP_900001.1|`, other letters: its line also holds S1's display id, and its
  own display id is `ZZZ00001.1`.

S1 is database sequence 0, Z database sequence 1. Round 1's description of S1 looks S1 up by `ref|NP_900001.1|`
and puts S1's Bioseq in the query's scope for that id, although no load of the round read it; round 2's lookup of
that id gets it from the scope, and NCBI 2.17.0 writes S1's record in both rounds. LOSAT refused round 2 before
line DBID hr2w2's F3 fix (its record of the scope did not hold that answer, and its lookup found Z).

Rows `db.hr2.tx.w2d.*`, `db.hr2.tx.w2f.*` (`../../db_search_manifest/tblastx.hr2.tsv`) and `db.hr2.bn.w2d.*`
(`blastn.hr2.tsv`) put the same shapes in nucleotide databases and run two query batches (`BATCH_SIZE=1`; `q2.fna`:
S1's letters and a variant of one letter), as psiblast's two rounds:

- `vbn`: S1, `gi|9101|ref|NM_900001.1|`; `van`: S2, `ref|NM_900001.1|` (shape w2d); `vzn`: Z,
  `gi|9102|gb|ZZ000001.1|ref|NM_900001.1|` (shape w2f).

In shape w2d each batch's load of S2's hit by `ref|NM_900001.1|` gets S1's Bioseq: NCBI writes S1's record for both
hits of both batches. LOSAT's TBLASTX refused the second batch of outfmt 0 before line DBID hr2w2's F6 fix (its record
of the first batch was noted before the walk of the batch's reports, without the walk's held loads and order).

Built with NCBI BLAST+ 2.17.0 in this directory (the `.fa` files are the sources):

    makeblastdb -in va.fa -dbtype prot -parse_seqids -out va
    makeblastdb -in vb.fa -dbtype prot -parse_seqids -out vb
    makeblastdb -in vz.fa -dbtype prot -parse_seqids -out vz
    makeblastdb -in vbn.fa -dbtype nucl -parse_seqids -out vbn
    makeblastdb -in van.fa -dbtype nucl -parse_seqids -out van
    makeblastdb -in vzn.fa -dbtype nucl -parse_seqids -out vzn

From line DBID hr2w2's probes (`R/ad50/hr2w2/p1` and, for `vz`, `R/ad52/hr2w2s4/f3p`; the nucleotide ones `R/ad53/hr2w2s6/f6p`, 2026-11-30).

# blastx: a later query batch reads the record NCBI registered in the first batch (line DBID hr2w2, review 2 S1)

Rows `db.hr2.bx.w2a.*` and `db.hr2.bx.w2c.0` of `../../db_search_manifest/blastx.hr2.tsv` run `blastx -query qbx.fna`
with `BATCH_SIZE=1` (one query per batch; `qbx.fna`: `q1` and `q2`, both the back-translation of A's 150 letters)
on protein databases whose records hold the Seq-align id `ref|NP_800001.1|`:

- `xa_a`: A, `ref|NP_800001.1|`, the query's exact letters.
- `xb_a`: B, `gb|BBB00001.1|` with `ref|NP_800001.1|` on its second definition line; its letters differ from A's at
  position 61 (S to W).
- `xc`: C, `gb|CCC00001.1|` with `ref|NP_800001.1|` on its second line; A's letters with W at positions 31 and 101.

Row `db.hr2.bx.w2a.7` uses `-db "xa_a xb_a"` with `PRE_FETCH_SEQS_LIMIT=0` (outfmt
`7 qseqid sseqid sallseqid stitle bitscore`); row `db.hr2.bx.w2c.0` uses `-db "xa_a xb_a xc"` with
`PRE_FETCH_SEQS_LIMIT=1`, outfmt 0. NCBI 2.17.0 exits 0: the first batch's report registers a record for
`ref|NP_800001.1|` and the later batch's report reads that record, whichever of the holders it came from (since line
OWN-BX LOSAT writes each holder as itself, and the rows hold NCBI's run with ids that do not meet). LOSAT
refused these (rc 1, "database sequence 0 has the Seq-align id ref|NP_800001.1|, for which LOSAT cannot list whether
database sequence 1, which also holds it, is loaded before it") until BLASTX's note of a batch took the walk's order,
as the nucleotide programs' did (the first batch has no held load, so these rows pin the order only).

The `.fa` files are the sources (from `R/ad54/hr2w2rv2/work2/gen.py`; `xc.fa` is A's letters with W at 31 and 101).
Built with NCBI BLAST+ 2.17.0 from a directory that holds the `.fa` files in `in/bx/` (the DB title is the `-in`
path, so the frozen outfmt 0 `Database:` lines read `in/bx/xa_a.fa; in/bx/xb_a.fa`):

    makeblastdb -in in/bx/xa_a.fa -dbtype prot -parse_seqids -out xa_a
    makeblastdb -in in/bx/xb_a.fa -dbtype prot -parse_seqids -out xb_a
    makeblastdb -in in/bx/xc.fa -dbtype prot -parse_seqids -out xc

From review 2's probes (`R/ad54/hr2w2rv2/work2/pr/in/bx`, 2026-11-30).
