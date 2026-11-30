# psiblast: a display lookup's answer that a later load or lookup reads in the query's scope (line DBID hr2w2)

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

Built with NCBI BLAST+ 2.17.0 in this directory (the `.fa` files are the sources):

    makeblastdb -in va.fa -dbtype prot -parse_seqids -out va
    makeblastdb -in vb.fa -dbtype prot -parse_seqids -out vb
    makeblastdb -in vz.fa -dbtype prot -parse_seqids -out vz

From line DBID hr2w2's probes (`R/ad50/hr2w2/p1` and, for `vz`, `R/ad52/hr2w2s4/f3p`, 2026-11-30).
